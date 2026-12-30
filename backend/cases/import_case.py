"""Local Windows picker. The browser never receives a source path or DICOM file."""
from __future__ import annotations

import json
import os
from pathlib import Path
from queue import Queue, Empty
import re
import sys
import tempfile
import threading
import warnings

import anatomy
import structures
import records
import roi_picker
import rt_store
import settings as st
from settings import check


def checked_location(path, kind):
    check(path is not None and str(path).strip() and Path(path).is_absolute(),
          "请选择本机文件或目录。")
    p = Path(path).resolve(strict=True)
    if os.name == "nt":
        check(re.fullmatch("[A-Za-z]:", p.drive), "请选择本机磁盘上的文件。")
    check((p.is_file() if kind == "file" else p.is_dir()), "输入文件或目录不可用。")
    return p


def equivalent(meta, other):
    keys = ("ct-material.u8", "scan.i16", "gtv.bits")
    if meta.get("schema") == 2 or other.get("schema") == 2:
        return (meta.get("schema") == other.get("schema") == 2
                and meta.get("points") == other.get("points")
                and meta.get("geometry") == other.get("geometry")
                and meta.get("ct") == other.get("ct")
                and meta.get("structures") == other.get("structures")
                and meta.get("calibration") == other.get("calibration")
                and all(meta.get("hashes", {}).get(k) == other.get("hashes", {}).get(k)
                        for k in keys))
    return (meta["points"] == other["points"] and meta["grid_mm"] == other["grid_mm"]
            and meta["ct"] == other["ct"]
            and all(meta["hashes"][k] == other["hashes"][k] for k in keys))


def _view_ct(new, selection):
    """Publish pixels only. No case.json, transport inputs, ROI or layout."""
    import numpy as np
    import ct_viewer
    import geometry
    selection.verify()
    scan = anatomy.Scan(selection.root, files=tuple(f.path for f in selection.images))
    ct_viewer._bounds(scan.shape)
    for axis, step in zip(scan.axes, scan.step):
        check(np.max(np.abs(axis-axis[0]-np.arange(len(axis))*step)) <= .020000001,
              "切片位置不符合等间距三视图要求。")
    pixels, unit = ct_viewer._read_pixels(scan)
    selection.verify()
    check(pixels.min() >= -32768 and pixels.max() <= 32767, "影像值超出支持范围。")
    g = geometry.make_native(list(scan.shape), list(map(float, scan.step)),
                             [float(a[0]) for a in scan.axes], unit=unit or "未标注")
    new.mkdir()
    image = new / "scan.i16"
    np.rint(pixels).astype("<i2", copy=False).transpose(2,1,0).tofile(image)
    meta = dict(schema=1, geometry=g, hashes={"scan.i16": st.sha(image)})
    anatomy.put_json(new / "view.json", meta)
    return meta


def prepare(root, *, image, landmarks="", reference="", structure="", mask="",
            roi="GTV", pitch=None, virtual=False, targets=(), organs=(),
            calibration_csv="", density_width=None, selection=None):
    """Stage within the data volume and publish a verified case in a fresh folder."""
    root = records.initialize(root)
    path = checked_location(image, "dir")
    ref = checked_location(reference, "dir") if reference else path
    rs = checked_location(structure, "file") if structure else None
    image_files = None
    view = selection is not None and selection.structure is None
    if view:
        check(path == ref == selection.root and pitch is None and
              not (rs or targets or organs or mask or virtual or landmarks or calibration_csv or density_width),
              "纯 CT 仅支持浏览，不能附加球心、轮廓或材料参数。")
    elif selection is not None:
        check(path == ref == selection.root and rs == selection.structure.path and pitch is None,
              "导入选项和扫描记录不一致，请重新扫描。")
        selection.verify()
        allowed = {e.name for e in selection.entries if not e.issue}
        check(all(name in allowed for name in (roi, *targets, *organs)),
              "所选轮廓与这套影像不匹配。")
        image_files = tuple(item.path for item in selection.images)
    fc = checked_location(landmarks, "file") if landmarks else None
    previous = checked_location(mask, "file") if mask else None
    curve = checked_location(calibration_csv,"file") if calibration_csv else None
    if curve is not None:
        check(curve.suffix.lower()==".csv","请选择 CSV 标定文件。")
        try:
            density_width = float(density_width)
        except (TypeError,ValueError) as exc:
            raise ValueError("请填写密度分档宽度，单位 g/cm³。") from exc
    elif density_width in ("",None):
        density_width = None
    check(view or (bool(roi.strip()) and len(roi) <= 64), "请输入结构集里的靶区名称。")
    check(fc is None or fc.suffix.lower() == ".fcsv", "请选择以 .fcsv 结尾的 LPS 球心文件。")
    check(previous is None or previous.suffix.lower() == ".npz", "历史掩膜需为本研究的 NPZ 格式。")
    cases = root / "cases"
    with tempfile.TemporaryDirectory(dir=cases, prefix=".preparing-") as stage:
        new = Path(stage) / "ctstage"
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            if view:
                meta = _view_ct(new, selection)
            else:
                anatomy.extract(path, ref, fc, new, mask=previous, structure=rs, roi=roi.strip(),
                                pitch=pitch, virtual=virtual, targets=targets, organs=organs,
                                calibration_csv=curve, density_width=density_width, image_files=image_files)
        if selection is not None:
            selection.verify()
        if not view:
            meta = anatomy.verify(new)
            if not meta.get("layout_pending"):
                st.validated(st.example(new.parent, new.name), new.parent)
        bundle = rt_store.stage(selection, Path(stage) / "linked")
        for child in sorted(cases.iterdir()):
            if not re.fullmatch(st.CASE_ID, child.name):
                continue
            try:
                current = records.folder(cases, child.name, st.CASE_ID)
                if view:
                    if (current / "view.json").exists() and st.read(records.regular(current / "view.json")) == meta:
                        records.view_entry(cases, child.name)
                        return child.name, False, 0
                    continue
                other = st.read(records.regular(current / "case.json"))
                if not equivalent(meta, other) or not rt_store.compatible(current, bundle):
                    continue
                anatomy.verify(current)
            except (OSError, KeyError, ValueError, TypeError, IndexError):
                continue
            rt_store.publish(current, bundle)
            return child.name, False, len(meta["points"])
        rt_store.publish(new, bundle)
        check(new.resolve().parent.parent == cases.resolve() and not new.is_symlink(),
              "暂存位置异常。")
        for n in range(1, 1_000_000):
            key = f"ct{n:02d}"
            dest = cases / key
            if os.path.lexists(dest):
                continue
            check(dest.resolve().parent == cases.resolve(), "保存位置异常。")
            try:
                new.rename(dest)
                return key, True, 0 if view else len(meta["points"])
            except FileExistsError:
                continue
        raise ValueError("无法为本机项目分配新编号。")


def safe_reason(exc):
    text = str(exc)
    if isinstance(exc, ValueError) and re.fullmatch(r"[A-Za-z0-9 .，、。，～\u4e00-\u9fff]+", text) and re.search("[一-鿿]", text):
        return text
    if isinstance(exc, FileNotFoundError):
        return "未找到文件，请重新选择病例文件夹。"
    if isinstance(exc, PermissionError):
        return "无法读取输入或保存结果，请检查本机目录权限。"
    if isinstance(exc, MemoryError):
        return "读取影像时内存不足。请关闭不使用的程序后重试。"
    return "请检查轴位 CT、结构集及所选轮廓的格式与坐标。"


class Picker:
    """Only the foreground picker can pass file selections to prepare()."""
    def __init__(self, window, root):
        import tkinter as tk
        from tkinter import ttk
        self.window, self.root = window, root
        self.busy = False
        self.finished = False
        self.roles_applied = False
        self.result = None
        self.queue = Queue()
        window.title("导入人体影像 · 晶格放疗工作台")
        window.minsize(712, 552)
        window.resizable(True, True)
        window.configure(bg="#eef4f6")
        window.columnconfigure(0, weight=1)
        window.rowconfigure(1, weight=1)
        window.protocol("WM_DELETE_WINDOW", self.close)
        style = ttk.Style(window)
        if "clam" in style.theme_names():
            style.theme_use("clam")
        base = ("Microsoft YaHei UI", 10)
        window.option_add("*Font", base)
        style.configure(".", font=base, foreground="#12324b", background="#ffffff")
        style.configure("TEntry", fieldbackground="#f7fafb", padding=6, bordercolor="#c3d3de")
        style.configure("TButton", background="#f0f6f7", padding=(12, 6), bordercolor="#c7dbe0")
        style.configure("Action.TButton", background="#076f67", foreground="#ffffff", padding=(22, 8))
        style.map("Action.TButton", background=[("active", "#045c57"), ("disabled", "#739694")])
        style.configure("TCheckbutton", background="white")
        style.map("TCheckbutton", background=[("active", "#edf8f7")])
        style.configure("TCombobox", padding=5)
        banner = tk.Frame(window, bg="#0e2b42")
        banner.grid(row=0, column=0, sticky="ew")
        tk.Label(banner, text="导入人体影像与晶格", font=("Microsoft YaHei UI", 15, "bold"),
                 bg="#0e2b42", fg="white").pack(side="left", padx=20, pady=13)
        tk.Label(banner, text="文件在本机处理", bg="#0e2b42", fg="#a7e1d8").pack(side="right", padx=20)
        form = ttk.Frame(window, padding=(22, 15))
        form.grid(row=1, column=0, sticky="nsew", padx=12, pady=12)
        form.columnconfigure(1, weight=1)
        self.inputs, self.controls = {}, []
        self.virtual = tk.BooleanVar()
        self.roi = tk.StringVar(value="GTV")
        self.mode = tk.StringVar(value="自动沿用 CT 原始网格")

        def label(row, text, parent=form):
            ttk.Label(parent, text=text, foreground="#516d7f", wraplength=640).grid(
                row=row, column=0, columnspan=3, sticky="w", pady=(3, 6))

        def field(row, key, caption, kind, parent=form):
            self.inputs[key] = var = tk.StringVar()
            ttk.Label(parent, text=caption, width=16).grid(row=row, column=0, sticky="w", pady=5)
            e = ttk.Entry(parent, textvariable=var, width=48)
            e.grid(row=row, column=1, sticky="ew", pady=5)
            button = ttk.Button(parent, text="浏览", width=6,
                                command=lambda: self.browse(key, caption, kind))
            button.grid(row=row, column=2, padx=(10, 0), pady=5)
            self.controls.extend([e, button])

        heading = ttk.Frame(form)
        heading.grid(row=0, column=0, columnspan=3, sticky="ew", pady=(0, 5))
        ttk.Label(heading, text="原生 CT 可先不选球心表，导入后在工作台布球。",
                  foreground="#516d7f").pack(side="left")
        self.select = ttk.Button(heading, text="从结构集选靶区和器官", command=self.read_rois)
        self.select.pack(side="right")
        self.controls.append(self.select)
        field(1, "image", "CT 文件夹", "dir")
        field(2, "landmarks", "球心 .fcsv（可选）", "fcsv")
        opt = ttk.Frame(form)
        opt.grid(row=3, column=0, columnspan=3, sticky="w", pady=9)
        cb = ttk.Checkbutton(opt, text="使用虚拟平扫", variable=self.virtual)
        cb.pack(side="left", padx=(0, 22))
        ttk.Label(opt, text="靶区名称").pack(side="left")
        target = ttk.Entry(opt, textvariable=self.roi, width=14)
        target.pack(side="left", padx=(8, 20))
        ttk.Label(opt, text="网格模式").pack(side="left")
        self.combo = ttk.Combobox(opt, values=["自动沿用 CT 原始网格", "旧版 300 mm · 1 mm"],
                                  width=24, textvariable=self.mode, state="readonly")
        self.combo.pack(side="left", padx=(6, 0))
        self.controls.extend([cb, target])
        self.pages=pages=ttk.Notebook(form)
        pages.grid(row=4,column=0,columnspan=3,sticky="nsew",pady=(5,3))
        form.rowconfigure(4,weight=1)

        def tab(caption):
            pane=ttk.Frame(pages,padding=(12,9))
            pane.columnconfigure(1,weight=1)
            pages.add(pane,text="  "+caption+"  ")
            return pane

        extra=tab("轮廓来源")
        self.rois=rois=tab("多靶区和器官")
        materials=tab("密度标定")
        label(0, "轮廓与建模 CT 在同一目录且使用同一序列时，可全部留空。",extra)
        field(1, "structure", "轮廓 RTSTRUCT", "rt",extra)
        field(2, "reference", "轮廓引用的原图", "dir",extra)
        field(3, "mask", "旧掩膜 .npz", "npz",extra)
        label(0, "原生 CT 可从结构集勾选，也可手填名称，用分号分隔。",rois)
        for row, key, title in ((1,"targets","其他靶区名称"),(2,"organs","器官名称")):
            self.inputs[key] = field_value = tk.StringVar()
            ttk.Label(rois, text=title, width=16).grid(row=row,column=0,sticky="w",pady=4)
            box=ttk.Entry(rois,textvariable=field_value,width=48)
            box.grid(row=row,column=1,columnspan=2,sticky="ew",pady=4)
            self.controls.append(box)
        label(3, "重叠时请在球心表 desc 列填写 GTV=靶区名称。只接受标准轴位 CT 和 LPS 球心。",rois)
        label(0, "只用于原生 CT。两项均留空时，沿用五类固定密度。",materials)
        field(1, "calibration_csv", "密度标定 .csv", "csv",materials)
        ttk.Label(materials, text="分档宽度 g/cm³").grid(row=2,column=0,sticky="w")
        self.inputs["density_width"]=tk.StringVar()
        width=ttk.Entry(materials,textvariable=self.inputs["density_width"],width=13)
        width.grid(row=2,column=1,sticky="w")
        self.controls.append(width)
        label(3, "CSV 首行为 HU,density_g_cm3。按 HU 插值，表格要覆盖本次输入的全部 CT 值。"
              "宽度越小，材料种类和所需资源通常越多。",materials)
        self.text = tk.StringVar(value="新项目存放在本机，仅限研究。")
        self.note = tk.Label(form, textvariable=self.text, fg="#066b63", bg="#e9f6f5", padx=10,
                             pady=9, anchor="w", justify="left", wraplength=640)
        self.note.grid(row=5, column=0, columnspan=3, sticky="ew", pady=8)
        buttons = ttk.Frame(form)
        buttons.grid(row=6, column=0, columnspan=3, sticky="e", pady=(7, 0))
        self.cancel = ttk.Button(buttons, text="取消", command=self.close)
        self.cancel.pack(side="left", padx=10)
        self.run = ttk.Button(buttons, text="核对并导入", style="Action.TButton", command=self.submit)
        self.run.pack(side="left")
        self.controls.extend([self.cancel, self.run])
        window.bind("<Escape>", lambda event: self.close())

    def browse(self, key, caption, kind):
        from tkinter import filedialog
        if self.busy:
            return
        if kind == "dir":
            choice = filedialog.askdirectory(parent=self.window, title=caption, mustexist=True)
        else:
            pattern = {"csv": "*.csv", "fcsv": "*.fcsv", "rt": "*.dcm *.ima", "npz": "*.npz"}[kind]
            choice = filedialog.askopenfilename(parent=self.window, title=caption,
                        filetypes=[(caption, pattern), ("所有文件", "*")])
        if choice:
            self.inputs[key].set(choice)
            self.text.set("选好文件后，点击“核对并导入”。")

    def close(self):
        if not self.busy:
            self.window.destroy()

    def set_busy(self, flag):
        self.busy = flag
        for w in self.controls:
            w.configure(state="disabled" if flag else "normal")
        self.combo.configure(state="disabled" if flag else "readonly")

    def read_rois(self):
        if self.busy or self.finished:
            return
        if not self.mode.get().startswith("自动"):
            self.text.set("多轮廓选择需要原生 CT 网格。")
            return
        cfg = {k: v.get().strip().strip('"') for k, v in self.inputs.items()}
        if not any(cfg[k] for k in ("structure", "reference", "image")):
            self.text.set("请先选 CT 文件夹，或在轮廓来源中指定 RTSTRUCT 文件。")
            return
        self.set_busy(True)
        self.note.configure(fg="#066b63", bg="#e9f6f5")
        self.text.set("正在本机读取结构集的轮廓列表…")

        def worker():
            try:
                if cfg["structure"]:
                    entries = roi_picker.discover(file=checked_location(cfg["structure"], "file"))
                else:
                    ref = checked_location(cfg["reference"] or cfg["image"], "dir")
                    entries = roi_picker.discover(folder=ref)
                self.queue.put((True, entries))
            except Exception as exc:
                self.queue.put((False, safe_reason(exc)))
        threading.Thread(target=worker, name="structure-list", daemon=False).start()
        self.window.after(80, self.poll_rois)

    def poll_rois(self):
        try:
            ok, detail = self.queue.get_nowait()
        except Empty:
            self.window.after(80, self.poll_rois)
            return
        self.set_busy(False)
        if not ok:
            self.note.configure(fg="#8c310d", bg="#fff0e7")
            self.text.set(detail)
            return
        fields = [structures.names(self.inputs[k].get()) for k in ("targets", "organs")]
        current = self.roi.get().strip()
        if not self.roles_applied and not any(fields) and current.upper() in ("", "GTV"):
            roles = roi_picker.Roles(detail, *roi_picker.suggest(detail))
        else:
            roles = roi_picker.Roles(detail, current, *fields)
        self.text.set("已读取轮廓列表，点击应用后再核对并导入。")
        self.roi_dialog = roi_picker.Dialog(self.window, roles, self.apply_rois)

    def apply_rois(self, primary, targets, organs):
        self.roles_applied = True
        self.roi.set(primary)
        self.inputs["targets"].set("；".join(targets))
        self.inputs["organs"].set("；".join(organs))
        self.pages.select(self.rois)
        self.text.set(f"已选择 {1+len(targets)} 个靶区、{len(organs)} 个器官。请核对后导入。")

    def submit(self):
        if self.busy:
            return
        if self.finished:
            self.close()
            return
        cfg = {k: v.get().strip().strip('"') for k, v in self.inputs.items()}
        pitch = None if self.mode.get().startswith("自动") else 1
        for key in ("targets","organs"):
            cfg[key]=structures.names(cfg[key])
        cfg.update(roi=self.roi.get(), virtual=bool(self.virtual.get()), pitch=pitch)
        self.set_busy(True)
        self.note.configure(fg="#066b63", bg="#e9f6f5")
        self.text.set("正在核对影像空间位置，生成材料、轮廓和晶格。请稍候。")

        def worker():
            try:
                output = prepare(self.root, **cfg)
            except Exception as exc:
                self.queue.put((False, safe_reason(exc)))
            else:
                self.queue.put((True, output))

        threading.Thread(target=worker, name="ct-import", daemon=False).start()
        self.window.after(140, self.poll)

    def poll(self):
        try:
            ok, detail = self.queue.get_nowait()
        except Empty:
            self.window.after(140, self.poll)
            return
        if not ok:
            self.set_busy(False)
            self.note.configure(fg="#8c310d", bg="#fff0e7")
            self.text.set(detail)
            return
        self.result = detail
        self.busy, self.finished = False, True
        key, created, n = detail
        desc = "核对通过，已导入" if created else "本机已有相同项目，已定位到"
        self.text.set(f"{desc} {n} 个球心。返回工作台即可查看。" if n else "已核对影像及轮廓。请返回工作台新建布球方案。")
        self.run.configure(state="normal", text="返回工作台")
        self.run.focus_set()


def main():
    import tkinter as tk
    from folder_picker import FolderPicker
    window = tk.Tk()
    instance = FolderPicker(window, records.initialize(records.private_dir()),
                            prepare=prepare, manual=Picker, safe_reason=safe_reason)
    window.after(100, window.lift)
    window.after(150, instance.choose)
    window.mainloop()
    if instance.result:
        key, created, n = instance.result
        print(json.dumps(dict(id=key, created=created, count=n)), flush=True)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception:
        print("影像导入窗口未能正常打开，请检查本机 Python 和 Tk 组件。", file=sys.stderr)
        sys.exit(1)
