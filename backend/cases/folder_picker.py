"""Native, foreground-only DICOM folder picker. File selections never cross HTTP."""
from __future__ import annotations

from pathlib import Path
from queue import Empty, Queue
import threading
import tkinter as tk
from tkinter import filedialog, ttk

import dicom_folder
import roi_picker


class FolderPicker:
    def __init__(self, window, root, *, prepare, manual, safe_reason):
        self.window = window
        self.root = root
        self.prepare, self.manual, self.safe_reason = prepare, manual, safe_reason
        self.result = self.inventory = self.choice = None
        self.busy = ""
        self.stop = threading.Event()
        self.queue = Queue()
        self.targets = self.organs = ()
        self.folder = tk.StringVar(value="选择包含 CT 和放疗文件的上级目录，子文件夹会一起扫描。")
        self.summary = tk.StringVar(value="可以混放不同序列，文件名和扩展名无需整理。")
        self.note = tk.StringVar()
        self.status = tk.StringVar(value="选择文件夹后核对配对和主靶区。可以导入后再布球。")
        self.roi = tk.StringVar()
        self.last_primary = ""
        self.assignment = tk.StringVar()
        self.roles = tk.StringVar()
        self.virtual = tk.BooleanVar()
        self.point_path = ""
        window.title("导入病例文件夹 · LatticeMC Studio")
        window.minsize(780, 565)
        window.geometry(f"960x{min(730, max(565, window.winfo_screenheight()-115))}")
        window.protocol("WM_DELETE_WINDOW", self.close)
        window.bind("<Escape>", lambda _: self.close())
        window.configure(bg="#edf3f6")
        window.columnconfigure(0, weight=1)
        window.rowconfigure(1, weight=1)
        style = ttk.Style(window)
        if "clam" in style.theme_names():
            style.theme_use("clam")
        font = ("Microsoft YaHei UI", 10)
        window.option_add("*Font", font)
        style.configure(".", font=font, background="white", foreground="#19364a")
        style.configure("TButton", padding=(12, 6), background="#f1f6f8", bordercolor="#c9d9e2")
        style.configure("Action.TButton", foreground="white", background="#087b72", borderwidth=0)
        style.map("Action.TButton", background=[("disabled", "#74959b"), ("active", "#04675e")])
        style.configure("TCombobox", padding=5, fieldbackground="#f8fbfc")
        style.map("TCombobox", fieldbackground=[("readonly", "#f2f8fa")])
        style.configure("Treeview", rowheight=max(29, int(21*window.winfo_fpixels("1p"))),
                        bordercolor="#d3e0e6", background="white", fieldbackground="white")
        style.configure("Treeview.Heading", padding=(4, 6), foreground="#425f73", background="#edf4f7")
        style.map("Treeview", background=[("selected", "#d6efed")], foreground=[("selected", "#075854")])
        banner = tk.Frame(window, bg="#112434")
        banner.grid(row=0, column=0, sticky="ew")
        tk.Label(banner, text="导入病例文件夹", font=("Microsoft YaHei UI", 14, "bold"),
                 fg="white", bg="#112434").pack(side="left", padx=20, pady=12)
        tk.Label(banner, text="仅在本机读取", fg="#8de8d6", bg="#112434").pack(side="right", padx=20)
        page = ttk.Frame(window, padding=(18, 13))
        page.grid(row=1, column=0, sticky="nsew", padx=12, pady=12)
        page.columnconfigure(0, weight=1)
        page.rowconfigure(3, weight=1)
        head = ttk.Frame(page)
        head.grid(row=0, column=0, sticky="ew")
        self.choose_button = ttk.Button(head, text="选择文件夹", command=self.choose, style="Action.TButton")
        self.choose_button.pack(side="left", padx=(0, 13))
        self.advanced = ttk.Button(head, text="手动导入 / 高级", command=self.open_manual)
        self.advanced.pack(side="right")
        ttk.Label(head, textvariable=self.folder, foreground="#4c6879").pack(side="left", fill="x", expand=True)
        summary = ttk.Label(page, textvariable=self.summary, font=("Microsoft YaHei UI", 10, "bold"),
                            foreground="#076d69", wraplength=890)
        summary.grid(row=1, column=0, sticky="ew", pady=(12, 3))
        summary.bind("<Configure>", lambda event: summary.configure(wraplength=max(500, event.width-5)))
        ttk.Label(page, textvariable=self.note, foreground="#845427").grid(row=2, column=0, sticky="w")
        table = ttk.Frame(page)
        table.grid(row=3, column=0, sticky="nsew", pady=(3, 6))
        table.columnconfigure(0, weight=1)
        table.rowconfigure(0, weight=1)
        columns = [("id", "编号", 77), ("type", "对象类型", 106), ("title", "序列 / 对象信息", 255),
                   ("parent", "直接引用", 119), ("state", "状态", 190)]
        self.tree = ttk.Treeview(table, show="headings", columns=[c[0] for c in columns],
                                 height=7, selectmode="browse")
        self.tree.grid(row=0, column=0, sticky="nsew")
        for key, label, width in columns:
            self.tree.heading(key, text=label, anchor="w")
            self.tree.column(key, width=width, minwidth=60, stretch=key in ("title", "state"))
        self.tree.tag_configure("bad", foreground="#9d4b17")
        self.tree.tag_configure("active", background="#e7f6f3", foreground="#0a635e")
        self.tree.bind("<<TreeviewSelect>>", self.describe)
        scroll = ttk.Scrollbar(table, orient="vertical", command=self.tree.yview)
        scroll.grid(row=0, column=1, sticky="ns")
        self.tree.configure(yscrollcommand=scroll.set)
        self.detail = tk.StringVar()
        ttk.Label(page, textvariable=self.detail, foreground="#385d74",
                  wraplength=725).grid(row=4, column=0, sticky="w")
        ttk.Label(page, text="自动关联所选结构集的 RTPLAN 和 RTDOSE，核验通过后可回放射束、叠加原始剂量。",
                  foreground="#526e7b", wraplength=720).grid(row=5, column=0, sticky="w", pady=(3, 9))

        fields = ttk.Frame(page)
        fields.grid(row=6, column=0, sticky="ew")
        fields.columnconfigure(1, weight=1)
        ttk.Label(fields, text="影像配对").grid(row=0, column=0, sticky="w", padx=(0, 14))
        self.pair = ttk.Combobox(fields, state="disabled", width=26)
        self.pair.grid(row=0, column=1, columnspan=3, sticky="ew", pady=4)
        self.pair.bind("<<ComboboxSelected>>", lambda _: self.select_pair(self.pair.current()))
        ttk.Label(fields, text="主靶区").grid(row=1, column=0, sticky="w")
        self.primary = ttk.Combobox(fields, textvariable=self.roi, state="disabled", width=20)
        self.primary.grid(row=1, column=1, sticky="ew", pady=4)
        self.primary.bind("<<ComboboxSelected>>", self.change_primary)
        self.select = ttk.Button(fields, text="核对与调整", command=self.select_rois)
        self.select.grid(row=1, column=2, padx=10)
        ttk.Label(fields, textvariable=self.roles, foreground="#076d69").grid(row=1, column=3, sticky="w")
        ttk.Label(fields, textvariable=self.assignment, foreground="#385d74",
                  wraplength=705).grid(row=2, column=0, columnspan=4, sticky="w", pady=(1, 3))
        extras = ttk.Frame(page)
        extras.grid(row=7, column=0, sticky="ew", pady=(5, 0))
        self.points = ttk.Button(extras, text="附加球心表（可选）", command=self.choose_points)
        self.points.pack(side="left")
        self.vnc = ttk.Checkbutton(extras, text="虚拟平扫", variable=self.virtual)
        self.vnc.pack(side="left", padx=15)
        ttk.Label(extras, text="材料网格沿用原始 CT", foreground="#567184").pack(side="right")
        foot = ttk.Frame(page)
        foot.grid(row=8, column=0, sticky="ew", pady=(12, 0))
        self.run = ttk.Button(foot, text="确认导入", command=self.submit, style="Action.TButton")
        self.run.pack(side="right")
        self.cancel = ttk.Button(foot, text="取消", command=self.close)
        self.cancel.pack(side="right", padx=9)
        self.message = tk.Label(foot, textvariable=self.status, bg="white", fg="#0b6c63",
                                anchor="w", justify="left", wraplength=490)
        self.message.pack(side="left", fill="x", expand=True)
        self.update_controls()

    def update_controls(self):
        view = self.choice is not None and self.choice.structure is None
        ready = self.choice is not None and not self.busy and not view
        for btn in (self.advanced, self.choose_button):
            btn.configure(state="disabled" if self.busy else "normal")
        for btn in (self.select, self.points, self.vnc):
            btn.configure(state="normal" if ready else "disabled")
        self.cancel.configure(state="disabled" if self.busy == "import" else "normal",
                              text="停止扫描" if self.busy == "scan" else "取消")
        enabled = self.inventory and self.inventory.choices and not self.busy
        self.pair.configure(state="readonly" if enabled else "disabled")
        self.primary.configure(state="readonly" if ready else "disabled")
        self.run.configure(state="normal" if (ready and self.roi.get()) or (view and not self.busy)
                           else "disabled", text="浏览 CT" if view else "确认导入")
        self.roles.set(f"靶区 {int(bool(self.roi.get()))+len(self.targets)}    器官 {len(self.organs)}")

    def info(self, text, error=False):
        self.message.configure(fg="#9d471c" if error else "#0b6c63")
        self.status.set(text)

    def choose(self):
        if self.busy:
            return
        path = filedialog.askdirectory(parent=self.window, title="选择包含 CT 和放疗文件的病例文件夹",
                                       mustexist=True)
        if path:
            self.scan(Path(path))

    def _work(self, action, job):
        self.busy = action
        self.stop.clear()
        self.update_controls()

        def worker():
            try:
                value = job()
            except InterruptedError:
                self.queue.put(("stopped", None))
            except Exception as exc:
                self.queue.put(("error", self.safe_reason(exc)))
            else:
                self.queue.put((action, value))
        threading.Thread(target=worker, name="folder-"+action, daemon=False).start()
        self.window.after(60, self.poll)

    def poll(self):
        while True:
            try:
                action, value = self.queue.get_nowait()
            except Empty:
                self.window.after(70, self.poll)
                return
            if action == "progress":
                self.summary.set(f"正在识别 DICOM 文件，已检查 {value} 个文件…")
                continue
            self.busy = ""
            if self.stop.is_set() or action == "stopped":
                self.summary.set("已停止扫描。")
                self.info("可以选择其他文件夹。")
            elif action == "error":
                if self.inventory is None:
                    self.summary.set("未完成扫描")
                self.info(value, True)
            elif action == "scan":
                self.show_inventory(value)
            else:
                self.result = value
                self.window.destroy()
                return
            self.update_controls()
            return

    def close(self):
        if self.busy == "scan":
            self.stop.set()
            self.info("正在停止扫描…")
        elif not self.busy:
            self.window.destroy()

    def scan(self, folder):
        if self.busy:
            return
        self.folder.set(folder.name or str(folder.anchor))
        self.inventory = None
        self.summary.set("正在扫描所选文件夹和子目录…")
        self.note.set("")
        self.tree.delete(*self.tree.get_children())
        self.detail.set("")
        self.pair.configure(values=())
        self.pair.set("")
        self.select_pair(-1)
        self.info("正在读取文件头，尚未写入病例。")
        self._work("scan", lambda: dicom_folder.discover(
            folder, progress=lambda n: self.queue.put(("progress", n)), cancelled=self.stop.is_set))

    def show_inventory(self, value):
        self.inventory = value
        self.summary.set(value.summary())
        self.note.set(value.notes())
        for i, row in enumerate(value.rows):
            self.tree.insert("", "end", iid=str(i), values=(
                row.key, row.kind, row.caption, "、".join(row.links) or "—", row.status),
                tags=("bad",) if row.issue else ())
        self.pair.configure(values=[c.title for c in value.choices])
        if len(value.choices) == 1:
            self.select_pair(0)
        elif value.choices and not value.counts["RTSTRUCT"]:
            self.pair.set("请选择一组 CT")
            self.info("未找到 RTSTRUCT，选择一组 CT 即可浏览。")
        elif value.choices:
            self.pair.set("请选择一组 CT 与 RTSTRUCT")
            self.info(f"发现 {len(value.choices)} 组配对。请选择本次要导入的组合。")
        elif not value.counts["CT"]:
            self.info("未找到 CT。请重新选择包含原始 CT 的上级文件夹。", True)
        elif not value.counts["RTSTRUCT"]:
            self.info("没有可浏览的完整 CT 序列，请检查列表中的问题。", True)
        else:
            self.info("未找到可用配对，请检查列表中的引用和缺失项，或选择手动导入。", True)

    def describe(self, _event):
        selected = self.tree.selection()
        if self.inventory and selected:
            r = self.inventory.rows[int(selected[0])]
            link = "引用 " + "、".join(r.links) if r.links else ""
            self.detail.set("    ".join(x for x in [r.key, r.caption, link, r.status] if x))

    def select_pair(self, index):
        if self.busy:
            return
        self.choice = None
        self.point_path = ""
        self.points.configure(text="附加球心表（可选）")
        self.virtual.set(False)
        self.roi.set("")
        self.last_primary = ""
        self.assignment.set("")
        self.targets = self.organs = ()
        self.primary.configure(values=())
        if self.inventory and 0 <= index < len(self.inventory.choices):
            self.pair.current(index)
            self.choice = c = self.inventory.choices[index]
            if c.structure is None:
                self.detail.set(f"{c.ct}    仅导入原始 CT，不生成靶区。")
                self.info("未找到 RTSTRUCT，当前仅可浏览 CT。")
                self.update_controls()
                return
            self.primary.configure(values=[e.name for e in c.entries if not e.issue])
            primary, targets, organs = roi_picker.suggest(c.entries)
            self.roi.set(primary)
            self.last_primary = primary
            self.targets, self.organs = tuple(targets), tuple(organs)
            self.describe_roles(automatic=True)
            matched = [item.key for item in c.attachments]
            for i, row in enumerate(self.inventory.rows):
                if row.key in (c.ct, c.rs, *matched):
                    self.tree.item(str(i), tags=("active",))
                else:
                    self.tree.item(str(i), tags=("bad",) if row.issue else ())
            self.detail.set("当前配对    " + "  +  ".join((c.ct, c.rs, *matched)))
            self.info("已按名称和结构类型预选，核对后可直接确认导入。" if primary
                      else "未识别到明确的靶区，请选择主靶区。")
            if primary and any(e.name == primary and e.kind.strip().upper() == "ORGAN"
                               for e in c.entries):
                self.info("文件把靶区标成了 ORGAN，已按靶区名称预选，请核对。")
        self.update_controls()

    def describe_roles(self, *, automatic=False):
        selected = [n for n in (self.roi.get(), *self.targets) if n]
        blocked = sum(bool(e.issue) for e in self.choice.entries)
        pending = len(self.choice.entries) - len(selected) - len(self.organs) - blocked
        parts = [("自动识别" if automatic else "当前选择") + "    " +
                 ("、".join(selected) if selected else "主靶区待指定")]
        if pending:
            parts.append(f"未选 {pending} 项")
        if blocked:
            parts.append(f"不可用 {blocked} 项")
        nested = [e.name for e in self.choice.entries if e.inner_hint and e.name in self.organs]
        if nested:
            parts.append("、".join(nested)+" 的反向内圈完全被包围时按孔洞处理")
        self.assignment.set("    ·    ".join(parts))

    def change_primary(self, _event=None):
        name = self.roi.get()
        if self.last_primary and self.last_primary != name:
            self.targets = (self.last_primary, *self.targets)
        self.last_primary = name
        self.targets = tuple(n for n in self.targets if n != name)
        self.organs = tuple(n for n in self.organs if n != name)
        self.describe_roles()
        self.info("核对主靶区和器官后，点击确认导入。")
        self.update_controls()

    def select_rois(self):
        if not self.busy and self.choice:
            roles = roi_picker.Roles(self.choice.entries, self.roi.get(), self.targets, self.organs)
            self.roi_dialog = roi_picker.Dialog(self.window, roles, self.apply_rois)

    def apply_rois(self, primary, targets, organs):
        self.last_primary = primary
        self.roi.set(primary)
        self.targets, self.organs = tuple(targets), tuple(organs)
        self.change_primary()

    def choose_points(self):
        if self.point_path:
            self.point_path = ""
            self.points.configure(text="附加球心表（可选）")
            return
        path = filedialog.askopenfilename(parent=self.window, title="选择 LPS 晶格球心文件",
                                          filetypes=[("球心表", "*.fcsv")])
        if path:
            self.point_path = path
            self.points.configure(text="移除球心表 "+Path(path).name[:24])

    def open_manual(self):
        if self.busy:
            return
        top = tk.Toplevel(self.window)
        self.window.withdraw()
        picker = self.manual(top, self.root)
        self.window.wait_window(top)
        if picker.result:
            self.result = picker.result
            self.window.destroy()
        else:
            self.window.deiconify()
            self.window.lift()

    def submit(self):
        c = self.choice
        if not self.busy and c and c.structure is None:
            self.info("正在核对 CT 并准备三视图…")
            self._work("import", lambda: self.prepare(self.root, image=c.root, selection=c, roi=""))
            return
        if self.busy or not c or not self.roi.get():
            return
        cfg = dict(image=c.root, structure=c.structure.path, selection=c,
                   roi=self.roi.get(), targets=self.targets, organs=self.organs,
                   virtual=self.virtual.get(), landmarks=self.point_path)
        self.info("正在核对序列、切片位置和所选轮廓。完成后自动返回工作台。")
        self._work("import", lambda: self.prepare(self.root, **cfg))
