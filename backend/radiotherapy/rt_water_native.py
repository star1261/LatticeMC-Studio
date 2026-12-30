"""Small standard-library-only contract shared by the desktop and WSL driver."""
from __future__ import annotations

import hashlib
import re

import settings as st

FORMAT = "linac-water-source-1"
PHOTONS = (96_000, 480_000, 960_000, 1_920_000, 4_800_000)
ENGINES = {"cpu": ("cpu",), "gpu": ("gpu",), "both": ("cpu", "gpu")}
BINS = 120
PACKET = 9600


def validate(cfg):
    st.check(type(cfg) is dict and set(cfg) == {
        "format", "seed", "engine", "photons", "spectrum", "rays_sha256"}
        and cfg["format"] == FORMAT and type(cfg["seed"]) is int and 1 <= cfg["seed"] <= 10**9
        and type(cfg["photons"]) is int and cfg["photons"] in PHOTONS
        and type(cfg["engine"]) is str and cfg["engine"] in ENGINES
        and cfg["spectrum"] in ("6mv", "6fff")
        and type(cfg["rays_sha256"]) is str and re.fullmatch("[0-9a-f]{64}", cfg["rays_sha256"]),
        "水箱模拟的输入不完整或超出范围。")
    return ENGINES[cfg["engine"]]


def flags(arm):
    # SIDE=2 selects the existing 9600-history accounting unit. The native
    # source replaces every primary and no lattice tally is used as output.
    opts = dict(RT_WATER=1, PHANTOM="water", EM_ONLY=1, EM_BINS=7, CUT_UM=700,
                SIDE=2, SOURCE_ENGINE=1, SPECTRUM=1, ENERGY_KEV=0, THREADS=10,
                PACKET=1, SITE_BP=-1, MID_BP=-1)
    if arm == "gpu":
        opts.update(PACKET=5, SLOTS=65536, SHARDS=256, CACHE_REGIONS=1,
                    SCHEDULE=6, PHOTON_SPEED=7, KN_PORT=1, PAIR_PORT=1, URBAN_PORT=1,
                    GAMMA_EXPORT=1, GAMMA_PORT=1, CHECK_LOSS=1)
    return {"LAB_"+k: str(v) for k, v in opts.items()}


def runtime_signature(driver):
    # Same for a pinned legacy installation and for a source build. Only
    # hashed library receipts and the executable enter the local signature.
    files = dict(driver.verified)
    files[driver.exe] = st.sha(driver.exe)
    return hashlib.sha256(st.canonical(sorted(files.values()))).hexdigest()


def execute(driver, read_json, regular, progress):
    root = driver.root
    st.check(root.parent.name == "linac", "水箱任务需要独立的本地目录。")
    request = regular(root/"request.json", "缺少水箱请求。")
    st.check(request.stat().st_size <= 1024, "水箱请求过大。")
    cfg = read_json(request, "水箱请求")
    arms = validate(cfg)
    rays = regular(root/"water.rays", "缺少水箱入射文件。")
    st.check(rays.stat().st_size == 48*cfg["photons"] and st.sha(rays) == cfg["rays_sha256"],
             "水箱入射文件与任务不一致。")
    driver.doctor(require_gpu="gpu" in arms, include_nav=True)
    driver.compile()
    st.write(root/"runtime.json", dict(signature=runtime_signature(driver)))
    for i, arm in enumerate(arms):
        driver.check_cancel()
        gpu = arm == "gpu"
        label = "GPU" if gpu else "Geant4"
        progress(24+int(48*i/len(arms)), f"正在准备 {label} 水箱模拟。")
        folder = root/arm
        folder.mkdir()
        st.write(folder/"spectrum.csv", st.spectrum_bytes(cfg["spectrum"]))
        driver.links(driver.exe, arm, folder, False)
        env = driver.library_env(arm, False)
        args = flags(arm)
        env.update(args)
        events = cfg["photons"]//(PACKET*int(args["LAB_PACKET"]))
        cmd = [driver.exe, "pipeline" if gpu else "mt", str(BINS), str(events),
               str(cfg["seed"]), str(st.seed2(cfg["seed"])), "grid"]
        driver.note("WATER "+str(args))
        progress(26+int(48*i/len(arms)), f"{label} 正在计算 {cfg['photons']:,} 个透射光子。")
        with (folder/"run.log").open("xb", buffering=0) as log:
            driver.step(cmd, folder, env, log, f"{label} 水箱模拟中断，详情见 {arm}/run.log。")
        grid = regular(folder/"energy.f64", "未读到完整水箱计分。")
        st.check(grid.stat().st_size == 8*BINS**3, "水箱输出尺寸错误。")
    driver.check_cancel()
    st.check(st.sha(rays) == cfg["rays_sha256"], "计算期间水箱入射记录发生改变。")
    progress(76, "已输出水箱三维能量沉积。")
