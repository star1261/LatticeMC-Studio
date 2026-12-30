"""Exercise the actual native import dialog using a temporary synthetic export."""
from pathlib import Path
import argparse
import sys
import tempfile
import time
import tkinter as tk
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
import pydicom
import anatomy
import folder_picker
import import_case
from dicom_folder_test import objects
import roi_picker as rp
import synthetic_ct
import synthetic_rois
from settings import check


def run(folder, screenshot=None):
    source = folder/"合成放疗病例"
    synthetic_ct.create(source)
    rt = objects(source)
    multi = folder/"双靶区"
    sample = synthetic_rois.create(multi)
    edges = folder/"合成病例 · 名称识别"
    synthetic_rois.at_scan_edges(edges)
    objects(edges)
    data = folder/"synthetic-data"
    window = tk.Tk()
    if screenshot:
        window.geometry("+120+90")
        window.attributes("-alpha", 0.01)
    else:
        window.withdraw()
    picker = folder_picker.FolderPicker(window, data, prepare=import_case.prepare,
                                        manual=import_case.Picker, safe_reason=import_case.safe_reason)
    errors = []
    window.report_callback_exception = lambda _t, v, _tb: errors.append(v)

    def wait():
        deadline = time.monotonic()+45
        while picker.busy and time.monotonic() < deadline and not errors:
            window.update()
            time.sleep(.03)
        if errors:
            raise errors[0]
        check(not picker.busy, "文件夹选择器超时。")

    def enabled(widget):
        return widget.instate(["!disabled"])

    try:
        with patch("folder_picker.filedialog.askdirectory", return_value=str(source)):
            picker.choose_button.invoke()
            check(not enabled(picker.run), "扫描期间允许提交。")
            wait()
        check(picker.choice and picker.roi.get()=="GTV" and enabled(picker.run), picker.status.get())
        check("RTPLAN 2" in picker.summary.get() and "RTDOSE 1" in picker.summary.get(), "未显示计划和剂量。")
        check(not data.exists(), "扫描阶段不应发布病例。")
        picker.scan(edges)
        wait()
        check(picker.roi.get()=="PTV" and picker.targets==("CTV",) and enabled(picker.run),
              "缺少类型的靶区未按名称预选。")
        check(picker.organs==("Body", "Esophagus", "BowelBag") and
              "BowelBag" in picker.assignment.get(), "遗漏器官或内圈提示。")
        if screenshot:
            from PIL import ImageGrab
            for _ in range(10):
                window.update()
                time.sleep(.02)
            hwnd = int(window.wm_frame(), 0)
            check(hwnd > 0, "无法识别本机窗口。")
            img = ImageGrab.grab(window=hwnd)
            check(abs(img.width-window.winfo_width()) < 80, "图片不是所选窗口。")
            img.save(screenshot)
            print("Window", window.winfo_geometry(), "table height", picker.tree.winfo_height())
            window.withdraw()
        picker.scan(rt)
        wait()
        check(not picker.choice and not enabled(picker.run), "无 CT 时不应保留先前的配对。")
        extra = pydicom.dcmread(rt/"strange.raw")
        extra.SOPInstanceUID = synthetic_ct.uid("alt")
        extra.StructureSetLabel = "ALTERNATE"
        extra.save_as(rt/"other", enforce_file_format=True)
        picker.scan(source)
        wait()
        check(len(picker.inventory.choices)==2 and not picker.choice and not enabled(picker.run),
              "有两份结构集时不应自行选择。")
        picker.select_pair(0)
        picker.virtual.set(True)
        picker.point_path = "previous.fcsv"
        picker.select_pair(1)
        check(not picker.virtual.get() and not picker.point_path, "切换配对时应重置关联输入。")
        picker.scan(multi)
        wait()
        check(picker.roi.get()==sample["roi"] and enabled(picker.run), "未预选可调整的主靶区。")
        check(picker.targets==tuple(sample["targets"]) and picker.organs==tuple(sample["organs"]),
              "未自动识别其他靶区和器官。")
        picker.roi.set("GTV-B")
        picker.change_primary()
        check(picker.targets==("GTV-A",), "切换主靶区后不应遗漏原主靶区。")
        picker.select.invoke()
        dlg = picker.roi_dialog
        dlg.tree.selection_set("2")
        dlg.assign(rp.NONE)
        check(len(dlg.roles.names(rp.ORGAN))==2, "无法手动取消预选器官。")
        dlg.automatic()
        check(dlg.roles.output()==(sample["roi"],sample["targets"],sample["organs"]), "未恢复自动识别。")
        dlg.accept()
        check(picker.roi.get()==sample["roi"] and enabled(picker.run), "未确认角色。")
        picker.run.invoke()
        wait()
        check(picker.result, "导入未完成。")
        key, created, count = picker.result
        meta = anatomy.verify(data/"cases"/key)
        check(created and count==0 and meta["layout_pending"], "导入内容错误。")
        check(len(meta["structures"]["items"])==5, "遗漏轮廓。")
        print("PASS folder, CT/RS selection, plan + dose recognition, two targets, three organs, no transport")
    finally:
        if not picker.result:
            window.destroy()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--screenshot", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        run(Path(tmp), args.screenshot)
