"""Exercise the native local import UI on a synthetic two-target study, without showing a window."""
from __future__ import annotations

from pathlib import Path
import sys
import tempfile
import time
import tkinter as tk

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
import anatomy
import import_case
import roi_picker as rp
import synthetic_rois
from settings import check


def run(folder):
    sample = synthetic_rois.create(folder/"input")
    root = folder/"private"
    window = tk.Tk()
    window.withdraw()
    picker = import_case.Picker(window, root)
    errors = []
    window.report_callback_exception = lambda _t, v, _tb: errors.append(v)

    def wait():
        deadline = time.monotonic()+45
        while picker.busy and time.monotonic() < deadline and not errors:
            window.update()
            time.sleep(.03)
        if errors:
            raise errors[0]
        check(not picker.busy, "选择器未完成。")
    try:
        picker.inputs["image"].set(str(sample["image"]))
        picker.select.invoke()
        wait()
        dlg = picker.roi_dialog
        check(len(dlg.tree.get_children()) == 5, "遗漏了结构集中的轮廓。")
        dlg.query.set("gtv")
        check(len(dlg.tree.get_children()) == 2, "按类型筛选无效。")
        dlg.tree.selection_set("0")
        dlg.assign(rp.PRIMARY)
        dlg.tree.selection_set("1")
        dlg.assign(rp.TARGET)
        dlg.query.set("org")
        dlg.tree.selection_set(*dlg.tree.get_children())
        dlg.assign(rp.ORGAN)
        dlg.query.set("")
        check(dlg.roles.output() == (sample["roi"], sample["targets"], sample["organs"]), "列表角色错误。")
        dlg.accept()
        check(picker.pages.select() == str(picker.rois), "没有返回多轮廓页。")
        picker.select.invoke()
        wait()
        check(picker.roi_dialog.roles.output() == dlg.roles.output(), "再次打开未恢复选择。")
        picker.roi_dialog.top.destroy()
        picker.run.invoke()
        wait()
        check(picker.finished, picker.text.get())
        key, created, count = picker.result
        case = anatomy.verify(root/"cases"/key)
        check(created and not count and case["layout_pending"], "没有按待布球工作流导入。")
        items = case["structures"]["items"]
        check([r["role"] for r in items] == ["GTV"]*2+["OAR"]*3, "导入后轮廓角色有误。")
        check([r["name"] for r in items] == [sample["roi"], *sample["targets"], *sample["organs"]],
              "导入后轮廓顺序有误。")
        print("PASS picker, RTSTRUCT, two targets, three organs, native CT without landmarks")
    finally:
        window.destroy()


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        run(Path(tmp))
