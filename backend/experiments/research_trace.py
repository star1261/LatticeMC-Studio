"""Replayable source, normalization and history conventions. No additional dose grids."""
from __future__ import annotations
from hashlib import sha256
from itertools import groupby
import math

import beam_model
import settings as st

SCHEMA="lattice-source-ledger-1"


def digest(data):
    return sha256(st.canonical(data)).hexdigest()


def compute_version(version):
    # Same projection as the resident worker. UI comments and research
    # notebooks can't change an existing trajectory. Physics resources can.
    return digest(dict(version=version["version"],python=version["python"],
                       data_order=version["data_order"],
                       components={k:v for k,v in version["components"].items()
                                   if not k.startswith(("ui/","research/"))}))


def history(cfg,packets):
    """Contiguous half-open indices per engine, grouped by equal segment size."""
    sizes=st.segment_plan(cfg)
    step=st.photons_per_packet(cfg["points"])
    start=0
    lengths=[]
    for n in sizes:
        if start==packets:break
        start+=n
        lengths.append(n)
    st.check(start==packets and packets>0,"已核验光子数没有落在完整的计算段边界。")
    return dict(first_seed=cfg["seed"],stride=st.SEGMENT_STRIDE,seed_modulus=10**9,
                packets_per_segment_rle=[[n,sum(1 for _ in rows)] for n,rows in groupby(lengths)],
                photons_per_packet=step,range_per_engine=[0,step*start],segments=len(lengths))


def lattice(cfg,status):
    """A descriptive receipt, recomputed on replay from the actual stopped run."""
    trace=history(cfg,status["packets"])
    n=trace["range_per_engine"][1]
    st.check(n==status["photons"] and trace["segments"]==status["segments"],
             "入射光子、分段数与剂量归一化分母不一致。")
    plan=cfg.get("plan")
    beam=plan["beam"] if plan else beam_model.default()
    mode=beam["mode"]
    if mode=="sweep":
        angles=[dict(arc=i,sector=j,relative=row[-1]) for i,j,row in beam_model.compiled_arcs(beam)]
    elif mode=="vectors":
        angles=beam_model.weights([r[3] for r in beam["directions"]])
    else:
        angles=[1]*beam_model.directions(beam)
    spots=beam_model.spot_weights(plan) if plan else [1]*len(cfg["points"])
    spectrum=(dict(mono_keV=6000) if cfg["spectrum"]=="mono" else
              dict(sha256=sha256(st.incident_spectrum(cfg)).hexdigest()))
    return dict(schema=SCHEMA,kind="ideal-circular",component=None,source_plane="incident",
                history=trace,spectrum=spectrum,directions=mode,
                source_sha256=digest([cfg["points"],cfg.get("plan_sha256"),spectrum]),
                physical_fluence=dict(balls=spots,beams=angles,basis="relative-photon-number"),
                sampling=dict(method="analog",primary_weight=1,descendants="same-history"),
                per_engine=dict(incident=n,transmitted=None,normalizer=n),monitor_units=None,
                control_points=None,quantity="dose-to-medium",units="µGy / 10⁶ incident photons")


def water(cfg,delivery,counts):
    """Only photons after the modeled aperture are sampled in the water study."""
    n=cfg["photons"]
    segments=delivery["segments"]
    st.check(type(n) is int and n>0 and len(counts)==len(segments)>0 and
             all(type(c) is int and c>=0 for c in counts) and sum(counts)==n,
             "动态开口透射计数与水箱记录不一致。")
    keys=set()
    accounted=[]
    for s,c in zip(segments,counts,strict=True):
        key=s["beam"],s["cp"]
        st.check(key not in keys and all(type(i) is int and i>=0 for i in key),
                 "控制点区间重复或编号错误。")
        keys.add(key)
        mu,area,fluence=s["mu"],s["area_mm2"],s["mu_mm2"]
        st.check(all(math.isfinite(v) and v>=0 for v in (mu,area,fluence))
                 and math.isclose(mu*area,fluence,rel_tol=1e-12)
                 and (fluence>0 or not c),"控制点跳数、开口或光子数不一致。")
        accounted.append(mu)
    st.check(math.isclose(math.fsum(accounted),delivery["mu"],rel_tol=1e-9,abs_tol=1e-9)
             and math.isclose(math.fsum(s["mu_mm2"] for s in segments),delivery["mu_mm2"],
                              rel_tol=1e-12) and delivery["mu_mm2"]>0,
             "控制点合计与所选射束不一致。")
    return dict(schema=SCHEMA,kind="dynamic-water",component=None,source_plane="post-aperture",
                spectrum=cfg["spectrum"],source_sha256=cfg["rays_sha256"],
                history=dict(first_seed=cfg["seed"],range_per_engine=[0,n]),
                physical_fluence=dict(basis="MU-mm2",total=delivery["mu_mm2"]),
                sampling=dict(method="transmitted-only",primary_weight=1,descendants="same-history"),
                per_engine=dict(incident=None,transmitted=n,normalizer=n),
                control_points=dict(intervals=len(counts),sha256=digest([segments,counts])),
                monitor_units=delivery["mu"],quantity="deposited-energy-in-water",units="MeV",
                absolute_gy_per_mu=None)
