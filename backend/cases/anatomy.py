"""Local preparation of a native or legacy CT phantom and a referenced GTV.

Only axial, non-tilted LPS CT image series are supported. In this workflow the
RT structure may reference a different series in the SAME validated geometry.
Do not extrapolate the scan. A virtual noncontrast series is accepted only by
explicit request. Material intervals are study surrogates, not scanner calibration.
"""
from __future__ import annotations
import argparse
import csv
from decimal import Decimal
from statistics import median
import hashlib
import json
import math
import os
from pathlib import Path
import re
import sys
from typing import NamedTuple
import warnings

import numpy as np
from PIL import Image, ImageDraw
import pydicom
from pydicom.uid import CTImageStorage, RTStructureSetStorage
from scipy import ndimage
import geometry as geo
import structures
import calibration

LABELS=("空气","水等效","低密度肺等效","软组织等效","皮质骨等效")
NAMES=("G4_AIR","G4_WATER","StudioLung030","G4_TISSUE_SOFT_ICRP","G4_BONE_CORTICAL_ICRP")
RHO=(.00120479,1.,.30,1.03,1.92)
CUTS=(-850.,-300.,0.,300.)
INDEX=np.array([0,2,1,3,4],dtype=np.uint8)
SIZE=300
FILES=("ct-material.u8","scan.i16","gtv.bits","preview.png","audit.json")
TAGS="""Modality FrameOfReferenceUID SeriesInstanceUID SOPInstanceUID StudyInstanceUID
SOPClassUID PixelSpacing Rows Columns RescaleIntercept RescaleSlope RescaleType MultienergyCTAcquisition
ImageOrientationPatient ImagePositionPatient SeriesDescription ImageType SamplesPerPixel
BurnedInAnnotation PhotometricInterpretation PixelPaddingValue PixelPaddingRangeLimit NumberOfFrames
ReferencedFrameOfReferenceSequence StructureSetROISequence ROIContourSequence""".split()

# DICOM PS3.3 C.8.2.1.1.1, Image Type value 4. Do not infer HU if a
# spectral image contradicts an absent or negative multi-energy flag.
SPECTRAL_TYPES = frozenset("""VMI MAT_SPECIFIC MAT_REMOVED MAT_FRACTIONAL EFF_ATOMIC_NUM
ELECTRON_DENSITY MAT_MODIFIED MAT_VALUE_BASED BASIS NOISE_MAP""".split())


def check(flag,message):
    if not flag:raise ValueError(message)


def digest_file(p):
    value=hashlib.sha256()
    with p.open("rb") as stream:
        for b in iter(lambda:stream.read(1024*1024),b""):value.update(b)
    return value.hexdigest()


def put_json(path,value):
    with path.open("x",encoding="utf-8",newline="\n") as stream:
        json.dump(value,stream,indent=2,ensure_ascii=False,sort_keys=True,allow_nan=False)
        stream.write("\n")


def path_list(folder):
    check(folder.is_dir() and not folder.is_symlink(),"影像目录不可用。")
    files=sorted(p for p in folder.iterdir() if p.is_file() and not p.is_symlink() and
                 p.suffix.lower() in (".dcm",".ima",""))
    check(1<len(files)<=6000,"影像目录未找到完整的单套序列。")
    return files


class CTValueInfo(NamedTuple):
    unit: str
    virtual: bool
    iodine: bool


def ct_value_info(record):
    """Resolve one classic CT slice without changing its DICOM attributes."""
    unit = str(record.get("RescaleType") or "").strip().upper()
    image_type = record.get("ImageType") or ()
    if isinstance(image_type, str):
        image_type = image_type.split("\\")
    parts = tuple(str(v).strip().upper() for v in image_type)
    text = str(record.get("SeriesDescription", "")).upper() + " " + " ".join(parts)
    virtual = "VNC" in text or bool(re.search(r"VIRTUAL[ _-]*NON", text))
    iodine = "IODINE" in text or "MG/ML" in unit

    # PS3.3 Table C.8-3: Rescale Type is conditional. For the axial CT
    # supported here, only an omitted tag can use the standard HU default.
    if ("RescaleType" not in record and record.get("SOPClassUID") == CTImageStorage
            and len(parts) >= 3 and parts[0] == "ORIGINAL" and parts[2] == "AXIAL"
            and str(record.get("MultienergyCTAcquisition", "NO")).strip().upper() == "NO"
            and SPECTRAL_TYPES.isdisjoint(parts[3:]) and not virtual and not iodine):
        unit = "HU"
    return CTValueInfo(unit, virtual, iodine)


def ct_rescale(record, *, virtual):
    """Validate a slice for material conversion before reading its pixels."""
    info = ct_value_info(record)
    check(not info.iodine, "不能把碘浓度图当作 CT 值。")
    if virtual:
        check(info.virtual and info.unit in ("HU*", "HU"), "未确认虚拟平扫序列类型。")
    else:
        check(not info.virtual, "该序列标为虚拟平扫，不能按常规 CT 值单位导入。虚拟平扫请单独选择。")
        check(info.unit, "缺少 CT 单位，无法确认 HU。请核对原始轴位图像和多能量标记。")
        check(info.unit == "HU", "该序列的 CT 单位不是 HU，请检查所选序列。")
    try:
        slope = float(record.get("RescaleSlope"))
        intercept = float(record.get("RescaleIntercept"))
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError("CT 值换算失败，请检查斜率和截距。") from exc
    check(math.isfinite(slope) and math.isfinite(intercept) and slope > 0, "CT 值换算失败。")
    return slope, intercept


class Scan:
    def __init__(self,folder,*,files=None):
        self.planes=[]
        self.rois=[]
        if files is not None:
            check(3 <= len(files) <= 6000 and all(
                p.is_relative_to(folder) and p.is_file() and not p.is_symlink() for p in files),
                "扫描文件已失效，请重新选择病例文件夹。")
        for path in (path_list(folder) if files is None else files):
            item=pydicom.dcmread(path,stop_before_pixels=True,specific_tags=TAGS)
            if files is not None:
                check(item.Modality=="CT","选中的序列已变化，请重新扫描。")
            if item.Modality=="CT":
                check(item.SOPClassUID==CTImageStorage and int(item.get("NumberOfFrames",1))==1,
                      "目前仅支持经典单帧 CT。")
                check(int(item.SamplesPerPixel)==1 and item.PhotometricInterpretation=="MONOCHROME2"
                      and str(item.get("BurnedInAnnotation","")).upper()!="YES","该影像含有标注或格式不支持。")
                self.planes.append((item,path))
            elif item.Modality=="RTSTRUCT":
                check(item.SOPClassUID==RTStructureSetStorage,"结构集类型不符。")
                self.rois.append(item)
        self.planes.sort(key=lambda p:float(p[0].ImagePositionPatient[2]))
        check(len(self.planes)>2,"序列切片不足。")
        self.items=[q for q,_ in self.planes]
        self.base=h=self.items[0]
        self.ids=[q.SOPInstanceUID for q in self.items]
        check(len(set(self.ids))==len(self.items) and all(self.ids),"发现重复或空切片标记。")
        keys=("FrameOfReferenceUID","SeriesInstanceUID","StudyInstanceUID","Rows","Columns")
        check(all(getattr(h,k) and all(getattr(q,k)==getattr(h,k) for q in self.items) for k in keys),
              "目录中混有不同序列，或空间参考不完整。")
        position=np.array([q.ImagePositionPatient for q in self.items],dtype="f8")
        spacing=np.array([q.PixelSpacing for q in self.items],dtype="f8")
        directions=np.array([q.ImageOrientationPatient for q in self.items],dtype="f8")
        check(np.isfinite(position).all() and np.max(np.ptp(position[:,:2],axis=0))<.001 and
              np.allclose(directions,[1,0,0,0,1,0],atol=1.e-6,rtol=0),
              "当前仅支持无倾斜的标准轴位 CT。")
        check(np.allclose(spacing,spacing[0],rtol=0,atol=1.e-6) and np.all(spacing>0),"像素间距不一致。")
        self.z=position[:,2]
        d=np.diff(self.z)
        check(d.min()>.05 and np.max(abs(d-np.median(d)))<=.02,"发现重复、漏层或不等距切片。")
        self.x=position[0,0]+spacing[0,1]*np.arange(h.Columns)
        self.y=position[0,1]+spacing[0,0]*np.arange(h.Rows)
        self.axes=(self.x,self.y,self.z)
        self.shape=tuple(len(axis) for axis in self.axes)
        # PixelSpacing already specifies X and Y directly. Recover Z spacing
        # from decimal DICOM positions before converting to binary floating
        # point. Subtracting large float coordinates can turn 0.1 into
        # 0.09999999999999432 and even change the shape of a requested crop.
        levels=[Decimal(str(item.ImagePositionPatient[2])) for item in self.items]
        dz=float(median(b-a for a,b in zip(levels,levels[1:])))
        self.step=(float(spacing[0,1]),float(spacing[0,0]),dz)
        self.frame=h.FrameOfReferenceUID

    def check_frame(self,other):
        # A reconstruction can be a contiguous, physically identical subset
        # of a longer scan. Prove pointwise agreement, never assume equal indices.
        check(self.frame==other.frame and self.base.StudyInstanceUID==other.base.StudyInstanceUID,
              "结构参考与建模影像不是同次检查的同一坐标系。")
        check(np.allclose(self.step,other.step,atol=1.e-6,rtol=0),
              "建模影像与参考影像的体素间距不一致。")
        views=[]
        for reference,image in zip(self.axes,other.axes):
            start=int(np.argmin(abs(reference-image[0])))
            aligned=reference[start:start+len(image)]
            check(len(aligned)==len(image) and np.max(abs(image-aligned))<.001,
                  "建模影像需要与参考 CT 的网格逐点对齐。")
            views.append(slice(start,start+len(image)))
        return tuple(views)

    def select_structure(self,path):
        """Select an explicit RT structure even when stored away from its images."""
        check(path.is_file() and not path.is_symlink(),"未找到所选轮廓文件。")
        item=pydicom.dcmread(path,stop_before_pixels=True,specific_tags=TAGS)
        check(item.get("Modality")=="RTSTRUCT" and item.get("SOPClassUID")==RTStructureSetStorage,
              "请选择放疗结构集文件。")
        self.rois=[item]

    def intensities(self,virtual):
        scales=[ct_rescale(record, virtual=virtual) for record in self.items]
        volume=np.empty(self.shape[::-1],dtype="f4")
        for i,(record,path) in enumerate(self.planes):
            slope,intercept=scales[i]
            item=pydicom.dcmread(path)
            check(all(item.get(k)==record.get(k) for k in TAGS if k not in (
                    "ReferencedFrameOfReferenceSequence","StructureSetROISequence","ROIContourSequence")),
                  "读取期间影像发生变化。")
            raw=item.pixel_array
            v=volume[i]
            v[:]=raw
            v*=slope
            v+=intercept
            check("PixelPaddingValue" in item or "PixelPaddingRangeLimit" not in item,
                  "影像填充范围缺少起始值。")
            if "PixelPaddingValue" in item:
                low,high=sorted((int(item.PixelPaddingValue),int(item.get("PixelPaddingRangeLimit",item.PixelPaddingValue))))
                v[(raw>=low)&(raw<=high)]=-1024
        self.check_hu_range(volume)
        return volume

    @staticmethod
    def check_hu_range(volume):
        check(np.isfinite(volume).all() and -5000<volume.min()<-500 and 100<volume.max()<20000,
              "体素值超出该研究入口的支持范围，需检查影像单位。")

    def contours(self,roi="GTV",native=False,*,role="GTV"):
        """Use the selected role, never the DICOM label, for the target margin."""
        check(role in ("GTV", "OAR", "view"), "轮廓用途无效。")
        candidates=[(s,t) for s in self.rois for t in s.StructureSetROISequence
                    if t.ROIName.strip().upper()==roi.upper()]
        check(len(candidates)==1,"没有找到唯一的目标轮廓。")
        structure,target=candidates[0]
        check(target.ReferencedFrameOfReferenceUID==self.frame,"结构集坐标参考不一致。")
        series=[series for frame in structure.ReferencedFrameOfReferenceSequence
                if frame.FrameOfReferenceUID==self.frame for study in frame.RTReferencedStudySequence
                for series in study.RTReferencedSeriesSequence
                if series.SeriesInstanceUID==self.base.SeriesInstanceUID]
        check(len(series)==1,"结构集未唯一指向所选 CT 序列。")
        entries=[v for v in structure.ROIContourSequence if v.ReferencedROINumber==target.ROINumber]
        check(len(entries)==1,"未找到匹配的轮廓数据。")
        records=entries[0].ContourSequence
        check(len(records)>=2 and len({e.ContourGeometricType for e in records})==1,
              "轮廓几何不完整或类型混杂。")
        polygons=[]
        for v in records:
            check(v.ContourGeometricType in ("CLOSED_PLANAR","CLOSEDPLANAR_XOR")
                  and len(v.ContourImageSequence)==1,"仅支持明确引用单张图像的闭合平面轮廓。")
            ref=v.ContourImageSequence[0]
            check(ref.ReferencedSOPClassUID==CTImageStorage and ref.ReferencedSOPInstanceUID in self.ids,
                  "轮廓引用的原图缺失。")
            iz=self.ids.index(ref.ReferencedSOPInstanceUID)
            coords=np.asarray(v.ContourData,dtype=float).reshape(-1,3)
            check(len(coords)==int(v.NumberOfContourPoints) and len(coords)>=3 and np.isfinite(coords).all()
                  and np.max(abs(coords[:,2]-self.z[iz]))<.02,"轮廓坐标与对应切片不符。")
            # Pixel positions are centres. The first and last slices are valid
            # planes, and the outer half of each edge pixel is inside the CT.
            if role == "GTV":
                check(0<iz<len(self.z)-1 and all(a[0]<c.min()<=c.max()<a[-1]
                      for c,a in zip(coords[:,:2].T,self.axes[:2])),
                      f"所选靶区触及或超出原扫描边界，请核对第 {iz+1} 层及靶区角色。")
            else:
                check(all(a[0]-s/2 <= c.min() and c.max() <= a[-1]+s/2
                          for c,a,s in zip(coords[:,:2].T,self.axes[:2],self.step[:2])),
                      f"第 {iz+1} 层的轮廓超出原扫描边界，请核对原始 CT 和轮廓坐标。")
            polygons.append((iz,coords))
        self.roi_type=str(records[0].ContourGeometricType)
        return polygons


def merge_polygon(plane,img,kind):
    inside=np.asarray(img)
    if kind=="CLOSEDPLANAR_XOR":
        plane^=inside
    else:
        check(kind=="CLOSED_PLANAR","不支持的闭合轮廓类型。")
        check(not (plane & inside).any(),
              "同层普通闭合轮廓有重叠，请核对轮廓定义后导入。")
        plane|=inside


def signed_area2(xyz):
    x, y = (xyz[:, :2] - xyz[0, :2]).T
    return float(x @ np.roll(y, -1) - y @ np.roll(x, -1))


def _draw_outline(scan, xyz):
    img = Image.new("1", (scan.shape[0], scan.shape[1]))
    # The caller has checked the physical bounds. Handle the outer half-pixel tie.
    ij = [(min(scan.shape[0]-1, max(0, round((x-scan.x[0])/scan.step[0]))),
           min(scan.shape[1]-1, max(0, round((y-scan.y[0])/scan.step[1])))) for x,y,_ in xyz]
    ImageDraw.Draw(img).polygon(ij, fill=1)
    return img


def _organ_plane(scan, plane, paths, iz):
    """Compatibility for separate, counter-wound inner rings in older RT exports.

    Only subtract a strictly enclosed mask with a clear one-pixel border.
    Reject crossings, duplicate loops and ambiguous nesting. Explicit XOR and
    target masks use their own unchanged rules.
    """
    labels = np.zeros(plane.shape, dtype="i1")
    holes = False
    for area, xyz in sorted(((signed_area2(p), p) for p in paths), key=lambda pair: -abs(pair[0])):
        inside = np.asarray(_draw_outline(scan, xyz))
        direction = int(np.sign(area))
        if not labels[inside].any():
            labels[inside] = direction or 3
            continue
        rim = ndimage.binary_dilation(inside, structure=np.ones((3, 3), dtype=bool))
        check(direction and not (inside[0].any() or inside[-1].any() or
              inside[:, 0].any() or inside[:, -1].any()) and np.all(labels[rim] == -direction),
              f"第 {iz+1} 层的器官轮廓有不明确的重叠，请核对勾画。")
        labels[inside] = 2
        holes = True
    plane[:] = (labels != 0) & (labels != 2)
    return holes


def check_roi(scan,polygons,mask=None,*,inner_slices=None):
    reference=np.zeros(scan.shape[::-1],dtype=bool)
    planes={}
    for iz,xyz in polygons:
        planes.setdefault(iz, []).append(xyz)
    for iz, paths in planes.items():
        if inner_slices is not None and scan.roi_type == "CLOSED_PLANAR" and len(paths)>1:
            if _organ_plane(scan, reference[iz], paths, iz):
                inner_slices.append(iz+1)
        else:
            for xyz in paths:
                merge_polygon(reference[iz], _draw_outline(scan, xyz), scan.roi_type)
    check(np.count_nonzero(reference)>0,"轮廓内没有可用的体素。")
    if mask is not None:
        with np.load(mask,allow_pickle=False) as cache:
            index=[]
            for key,axis in zip("xyz",scan.axes):
                old=cache[key+"_mm"]
                loc=np.argmin(abs(axis[:,None]-old[None,:]),axis=0)
                check(np.allclose(axis[loc],old,atol=.001,rtol=0) and (np.diff(loc)==1).all(),
                      "以往肿瘤分区和原图未能对齐。")
                index.append(slice(loc[0],loc[-1]+1))
            original=cache["gtv"]
            check(np.isin(original,(0,1)).all(),"原肿瘤分区需要二值掩膜。")
            cached=original.astype(bool)
            # The earlier masks rounded half-pixel ties to an even index in
            # their cropped grid. The origin of that grid may be an odd
            # integer offset in the full CT. Reproduce the original convention.
            x,y,z=[np.array(cache[k+"_mm"]) for k in "xyz"]
            check(cached.shape==(len(z),len(y),len(x)),"历史掩膜和坐标维度不匹配。")
            reconstructed=np.zeros_like(cached)
            for iz,xyz in polygons:
                j=iz-index[2].start
                check(0<=j<len(z) and np.max(abs(xyz[:,2]-z[j]))<.02,
                      "历史掩膜缺少轮廓层。")
                img=Image.new("1",(len(x),len(y)))
                ij=[(round((px-x[0])/(x[1]-x[0])),round((py-y[0])/(y[1]-y[0]))) for px,py,_ in xyz]
                check(all(0<=u<len(x) and 0<=v<len(y) for u,v in ij),"轮廓超出历史掩膜。")
                ImageDraw.Draw(img).polygon(ij,fill=1)
                merge_polygon(reconstructed[j],img,scan.roi_type)
            check(np.array_equal(reconstructed,cached),"从原始轮廓重建的肿瘤与历史掩膜不一致。")
            reference.fill(False)
            reference[tuple(index[::-1])]=reconstructed
    return reference


def validate_points(pts):
    check(pts.ndim==2 and pts.shape[1]==3 and 2<=len(pts)<=64 and np.isfinite(pts).all(),
          "晶格需要 2 至 64 个有效球心。")
    delta=pts[:,None,:]-pts[None,:,:]
    dist=np.sqrt(np.sum(delta*delta,axis=-1))
    np.fill_diagonal(dist,np.inf)
    check(float(dist.min())>=25.9-1.e-12,"球心间距不足 25.9 毫米。")


def read_points(path):
    check(path.is_file() and path.stat().st_size<1000000,"球心坐标文件缺失或过大。")
    text=path.read_text(encoding="utf-8-sig")
    systems=re.findall(r"(?im)^#[ \t]*CoordinateSystem[ \t]*=[ \t]*([^\r\n]*)",text)
    headers=re.findall(r"(?im)^#[ \t]*columns[ \t]*=[ \t]*([^\r\n]*)",text)
    check(len(systems)==1 and systems[0].strip()=="LPS" and len(headers)==1 and
          headers[0].startswith("id,x,y,z,"),"请提供明确标注 LPS 的晶格坐标表。")
    pts=np.array([[float(v) for v in row[1:4]] for row in csv.reader(text.splitlines())
                  if row and not row[0].startswith("#")],dtype="f8")
    validate_points(pts)
    return pts


def project(scan,gtv,points,polygons):
    # Keep the CT inside the measured image extent without moving anything
    # relative to anything else. One translation is used for every object.
    bounds=np.array([a[[0,-1]] for a in scan.axes])
    xyz=np.concatenate([q for _,q in polygons],axis=0)
    low=np.maximum(bounds[:,0]+149.5,xyz.max(axis=0)-146.)
    high=np.minimum(bounds[:,1]-149.5,xyz.min(axis=0)+146.)
    low=np.maximum(low,points.max(axis=0)-130.)
    high=np.minimum(high,points.min(axis=0)+130.)
    check((low<=high).all(),"影像无法覆盖含全部晶格和靶区的 300 毫米立方体。")
    center=np.clip((xyz.min(axis=0)+xyz.max(axis=0))*.5,low,high)
    index=np.asarray([[np.argmin(abs(a-u)) for a,u in zip(scan.axes,row)] for row in points]).T
    check(np.all(gtv[tuple(index[::-1])]),"有球心不在原始肿瘤轮廓内。")
    distance=np.linalg.norm(np.column_stack([axis[ix] for axis,ix in zip(scan.axes,index)])-points,axis=1)
    relative=points-center
    validate_points(relative)
    check(np.max(abs(relative))<=130.,"无法将晶格完整放进体模。")
    target=np.arange(300)-149.5
    grid=[np.interp(target+offset,src,np.arange(len(src),dtype=float))
          for src,offset in zip(scan.axes,center)]
    return center,relative,grid,distance


def interpolate(volume,grid):
    # Input storage DICOM [z,y,x], output [x,y,z]. Z is contiguous on disk.
    out=np.empty((300,300,300),dtype="f4")
    raw=volume.transpose(2,1,0)
    for i in range(0,300,10):
        coords=np.ix_(grid[0][i:i+10],grid[1],grid[2])
        ndimage.map_coordinates(raw,np.broadcast_arrays(*coords),output=out[i:i+10],
                                order=1,prefilter=False,mode="nearest")
    return out


def make_labels(intensity,pitch):
    check(type(pitch)==int and pitch in (1,3,6),"材料体素边长可选 1、3 或 6 毫米。")
    cells=300//pitch
    block=intensity.reshape(cells,pitch,cells,pitch,cells,pitch)
    hu=np.mean(block,axis=(1,3,5),dtype="f8")
    result=INDEX[np.searchsorted(CUTS,hu,side="right")]
    check(len(np.unique(result))>=3,"CT 的材料分布异常。")
    return np.ascontiguousarray(result)


def preview(out,voxels,region,points):
    # Index the central slice of the point nearest the mean of the point cloud.
    choice=int(np.argmin(np.linalg.norm(points-points.mean(axis=0),axis=1)))
    iz=int(np.clip(np.rint(149.5+points[choice,2]),0,SIZE-1))
    return axial_png(out,voxels[:,:,iz],region[:,:,iz],points,iz)


def axial_png(out,section,plane,points,iz,geom=None):
    if geom is not None:
        return _axial_png_native(out,section,plane,points,iz,geom)[0]
    check(0<=iz<SIZE and section.shape==plane.shape==(SIZE,SIZE),"切面尺寸或层数不符合要求。")
    z=iz-149.5
    img=np.clip((section.T.astype("f4")+230.)*255./530.,0,255)
    mask=plane.T.astype(bool,copy=False)
    rgb=np.repeat(img[:,:,None],3,axis=2).astype("u1")
    rgb[mask^ndimage.binary_erosion(mask)]=[66,237,211]
    picture=Image.fromarray(rgb).resize((900,900),Image.Resampling.NEAREST)
    draw=ImageDraw.Draw(picture)
    for px,py,pz in points:
        if abs(pz-z)>=5:continue
        radius=math.sqrt(25-(pz-z)**2)*3
        x=(150.+px)*3
        y=(150.+py)*3
        draw.ellipse((x-radius,y-radius,x+radius,y+radius),outline=(255,163,41),width=4)
    picture.save(out,format="PNG")
    return z


def _axial_png_native(out,section,plane,points,iz,geom,radii=None):
    """Render one axial slice at the physical aspect ratio of ``geom``."""
    shape=tuple(geom["shape"])
    check(type(iz) is int and 0<=iz<shape[2],"切片索引超出范围。")
    check(np.shape(section)==(shape[0],shape[1]) and np.shape(plane)==(shape[0],shape[1]),
          "切面尺寸不符合要求。")
    hx,hy=float(geom["half_mm"][0]),float(geom["half_mm"][1])
    z=float(geom["first_center_rel_mm"][2]+iz*geom["spacing_mm"][2])
    width=900
    height=max(1,int(round(width*hy/hx)))
    img=np.clip((np.asarray(section).T.astype("f4")+230.)*255./530.,0,255)
    mask=np.asarray(plane).T.astype(bool,copy=False)
    rgb=np.repeat(img[:,:,None],3,axis=2).astype("u1")
    rgb[mask^ndimage.binary_erosion(mask)]=[66,237,211]
    picture=Image.fromarray(rgb).resize((width,height),Image.Resampling.NEAREST)
    draw=ImageDraw.Draw(picture)
    sx=width/(2.*hx); sy=height/(2.*hy)
    for i,(px,py,pz) in enumerate(points):
        r=radii[i] if radii is not None else 5.
        depth=abs(float(pz)-z)
        if depth>=r: continue
        radius=math.sqrt(r*r-depth*depth)
        x=(float(px)+hx)*sx
        y=(float(py)+hy)*sy
        draw.ellipse((x-radius*sx,y-radius*sy,x+radius*sx,y+radius*sy),
                     outline=(255,163,41),width=4)
    picture.save(out,format="PNG")
    meta=dict(axis="xy",index=int(iz),z_mm=z,width=width,height=height,
              mm_per_pixel=[2.*hx/width,2.*hy/height],
              bounds_rel_mm=[[-hx,hx],[-hy,hy]])
    return z,meta


def preview_native(out,voxels,region,points,geom):
    if len(points):
        choice=int(np.argmin(np.linalg.norm(points-points.mean(axis=0),axis=1)))
        iz=int(geo.index_of(geom,points[choice])[2])
    else:
        areas=region.sum(axis=(0,1))
        widest=np.flatnonzero(areas==areas.max())
        iz=int(widest[len(widest)//2])
    iz=int(np.clip(iz,0,geom["shape"][2]-1))
    return _axial_png_native(out,voxels[:,:,iz],region[:,:,iz],points,iz,geom)


def extract(image,reference,landmarks,destination,*,mask=None,virtual=False,pitch=None,roi="GTV",
            structure=None,targets=(),organs=(),calibration_csv=None,density_width=None,image_files=None):
    curve=None
    if calibration_csv is not None or density_width is not None:
        check(pitch is None and calibration_csv is not None and density_width is not None,
              "密度标定需选择原生 CT，并同时指定标定文件和分档宽度。")
        curve=calibration.read_csv(calibration_csv,density_width)
    if targets or organs:
        check(pitch is None,"多轮廓分析需要原生 CT 网格。")
        structures.selection(roi,targets,organs)
    check(not destination.exists(),"病例目录已存在，不能覆盖。")
    check(pitch is None or (type(pitch) is int and pitch in (1,3,6)),
          "网格模式应为自动原生网格、旧版 1 毫米或内部旧版 3/6 毫米。")
    check(landmarks is not None or pitch is None,"旧版网格导入需要 LPS 球心表。")
    if image_files is not None:
        check(pitch is None and image==reference and structure is not None,
              "自动匹配只支持同套原生 CT 和明确的结构集。")
    if pitch in (3,6):
        return _extract_legacy(image,reference,landmarks,destination,mask=mask,virtual=virtual,
                               pitch=pitch,roi=roi,structure=structure)
    return _extract_grid(image,reference,landmarks,destination,mask=mask,virtual=virtual,
                         pitch=pitch,roi=roi,structure=structure,targets=targets,organs=organs,curve=curve,
                         image_files=image_files)


def _extract_grid(image,reference,landmarks,destination,*,mask,virtual,pitch,roi,structure,scan_cls=Scan,
                  targets=(),organs=(),curve=None,image_files=None):
    check(not destination.exists(),"病例目录已存在，不能覆盖。")
    original=scan_cls(reference) if image_files is None else scan_cls(reference, files=image_files)
    if structure is not None:original.select_structure(structure)
    model=original if image.resolve()==reference.resolve() else scan_cls(image)
    views=original.check_frame(model)
    native=pitch is None
    contours=original.contours(roi,native=native)
    target=check_roi(original,contours,mask)
    points=read_points(landmarks) if landmarks is not None else np.empty((0,3),dtype="f8")
    selected=target[views[::-1]]
    check(np.count_nonzero(selected)==np.count_nonzero(target) and
          all(model.z[0]<=p[:,2].min() and p[:,2].max()<=model.z[-1] for _,p in contours),
          "建模影像未覆盖完整靶区。")
    max_dev=max(float(np.max(abs(a-(a[0]+np.arange(len(a))*st))))
                for a,st in zip(model.axes,model.step))
    if native:
        # A sequence of individually acceptable gaps can still drift off the uniform grid.
        check(max_dev<=.02+1.e-9, f"原生网格切片坐标累计偏差 {max_dev:.6g} mm，超过 0.02 mm。")
    raw=model.intensities(virtual)
    gtv_ml=float(np.count_nonzero(target)*np.prod(original.step)*.001)
    rng=np.random.default_rng(20261218)
    group,buffers=None,[]
    if native:
        first=[float(model.axes[a][0]) for a in range(3)]
        offset=[int(s.start) for s in views] if model is not original else [0,0,0]
        g=geo.make_native(model.shape,model.step,first,source_shape=list(original.shape),
                          crop_offset=offset,virtual=virtual,unit="HU*" if virtual else "HU")
        hu=np.ascontiguousarray(raw.transpose(2,1,0))
        if targets or organs:
            primary_type=original.roi_type
            target,group,buffers=structures.build(
                original,model,views,g,[geo.lps_to_rel(g,p) for p in points],
                landmarks,target,contours,roi,targets,organs)
            original.roi_type=primary_type
            selected=target[views[::-1]]
            gtv_ml=float(np.count_nonzero(target)*np.prod(original.step)*.001)
        region=np.ascontiguousarray(selected.transpose(2,1,0)).astype(bool)
        labels=INDEX[np.searchsorted(CUTS,hu,side="right")].astype(np.uint8)
        relative=geo.lps_to_rel(g,points)
        if len(points):geo.validate_points(g,relative,structures.point_groups(group))
        idx=geo.index_of(g,relative)
        check(np.all(region[tuple(idx.T)]),"球心未能落在建模影像的靶区内。")
        reference_index=np.asarray([[int(np.argmin(abs(a-u))) for a,u in zip(original.axes,row)]
                                    for row in points],dtype=int).reshape(-1,3).T
        check(np.all(target[tuple(reference_index[::-1])]),"有球心不在原始肿瘤轮廓内。")
        snap=np.linalg.norm(geo.center_of(g,idx)-relative,axis=1)
        checks=labels[tuple(idx.T)]
        counts=np.bincount(labels.ravel(),minlength=5)
        overlay_voxels=int(np.count_nonzero(region))
        V=float(g["voxel_volume_mm3"]); overlay_ml=overlay_voxels*V/1000.
        sample=np.array([rng.integers(0,int(model.shape[a]),4096) for a in range(3)])
        check(np.allclose(hu[tuple(sample)],raw[sample[2],sample[1],sample[0]],rtol=1.e-6,atol=1.e-4)
              and np.array_equal(region[tuple(sample)],selected[sample[2],sample[1],sample[0]]),
              "三维数据的轴顺序核对失败。")
    else:
        origin,relative,grid,snap=project(model,selected,points,contours)
        relative=np.asarray(relative,dtype="f8")
        hu=interpolate(raw,grid)
        region=np.ascontiguousarray(selected.transpose(2,1,0)[np.ix_(*[np.rint(v).astype(int) for v in grid])])
        check(region.any() and np.all(region[tuple(np.floor(relative.T+150).astype(int))]),
              "球心未能落在重采样后的靶区。")
        labels=make_labels(hu,1).astype(np.uint8)
        g=geo.make_legacy(1,source_shape=list(model.shape),virtual=virtual,center_mm=origin.tolist(),
                          unit="HU*" if virtual else "HU")
        geo.validate_points(g,relative)
        idx=geo.index_of(g,relative)
        checks=labels[tuple(idx.T)]
        counts=np.bincount(labels.ravel(),minlength=5)
        overlay_voxels=int(np.count_nonzero(region))
        V=1.0; overlay_ml=overlay_voxels/1000.
        sample=rng.integers(0,SIZE,(3,4096))
        rev=np.array([v[i] for v,i in zip(grid,sample)])[::-1]
        cross=ndimage.map_coordinates(raw,rev,order=1,prefilter=False,mode="nearest")
        check(np.allclose(cross,hu[tuple(sample)],rtol=1.e-6,atol=1.e-4) and
              np.array_equal(selected[tuple(np.rint(rev).astype(int))],region[tuple(sample)]),
              "三维数据的轴顺序核对失败。")
    records=dict(schema=2,unit="HU*" if virtual else "HU",virtual=bool(virtual),
        geometry=g,geometry_sha256=geo.sha256(g),
        ref_shape=list(original.shape),model_shape=list(model.shape),scan_spacing=list(model.step),
        reference_first=[int(s.start) for s in views],contours=len(contours),
        contiguous_slices=len(set(i for i,_ in contours)),contour_type=original.roi_type,
        same_frame=True,same_grid=True,referenced_slices=True,reference_mask_checked=mask is not None,
        max_center_distance_to_reference_voxel_mm=float(np.max(snap)) if len(snap) else None,
        original_gtv_voxels=int(np.count_nonzero(target)),gtv_ml=gtv_ml,
        overlay_ml=overlay_ml,overlay_voxels=overlay_voxels,
        ct_cells=int(labels.size),voxel_volume_mm3=V,
        material_counts=counts.tolist(),material_at_centers=[int(v) for v in checks],
        cuts=list(CUTS),material_order=INDEX.tolist(),densities=list(RHO),model=list(NAMES),
        axes="LPS",order="xyz-z-fastest",crosscheck_zyx=True,
        same_series=model.base.SeriesInstanceUID==original.base.SeriesInstanceUID,
        sampled_grid_checks=int(len(sample[0])),max_axis_deviation_mm=max_dev)
    rounded=np.rint(hu).astype("<i2")
    if not destination.parent.is_dir():destination.parent.mkdir(parents=True,exist_ok=True)
    destination.mkdir()
    labels.tofile(destination/"ct-material.u8")
    rounded.tofile(destination/"scan.i16")
    bits=np.packbits(region.ravel(),bitorder="little")
    check(bits.size==geo.mask_bytes(g),"靶区掩膜长度不符合要求。")
    bits.tofile(destination/"gtv.bits")
    shown,meta=preview_native(destination/"preview.png",hu,region,relative,g)
    if curve is not None:
        records["calibration"]=calibration.save(destination,hu,labels,curve)
    if group:
        structures.write(destination,buffers)
        records["structures"]=group
    if not len(relative):records["layout_pending"]=True
    _write_audit(destination, records, model)
    manifest=dict(schema=2,points=relative.tolist(),geometry=g,geometry_sha256=geo.sha256(g),
                  ct=list(model.shape),z_mm=float(shown),z_index=int(meta["index"]),preview=meta,
                  gtv_ml=gtv_ml,hashes={name:digest_file(destination/name) for name in FILES})
    if not len(relative):manifest["layout_pending"]=True
    if curve is not None:
        manifest["calibration"]=records["calibration"]
    if group:
        manifest["structures"]=group
    put_json(destination/"case.json",manifest)
    verify(destination)
    return records


def _extract_legacy(image,reference,landmarks,destination,*,mask=None,virtual=False,pitch=3,roi="GTV",structure=None):
    check(not destination.exists(),"病例目录已存在，不能覆盖。")
    check(type(pitch) is int and pitch in (3,6),"材料网格边长应为 3 或 6 毫米。")
    original=Scan(reference)
    if structure is not None:original.select_structure(structure)
    model=original if image.resolve()==reference.resolve() else Scan(image)
    views=original.check_frame(model)
    contours=original.contours(roi)
    target=check_roi(original,contours,mask)
    points=read_points(landmarks)
    selected=target[views[::-1]]
    check(np.count_nonzero(selected)==np.count_nonzero(target) and
          all(model.z[0]<=p[:,2].min() and p[:,2].max()<=model.z[-1] for _,p in contours),
          "建模影像未覆盖完整靶区。")
    origin,relative,grid,snap=project(model,selected,points,contours)
    raw=model.intensities(virtual)
    hu=interpolate(raw,grid)
    region=np.ascontiguousarray(selected.transpose(2,1,0)[np.ix_(*[np.rint(g).astype(int) for g in grid])])
    check(region.any() and np.all(region[tuple(np.floor(relative.T+150).astype(int))]),
          "球心未能落在重采样后的靶区。")
    slots=make_labels(hu,pitch)
    checks=np.array([slots[tuple(v)] for v in np.floor((relative+150.)/pitch).astype(int)])
    n=slots.shape[0]
    gtv_ml=float(np.count_nonzero(target)*np.prod(original.step)*.001)
    counts=np.bincount(slots.ravel(),minlength=5)
    records=dict(schema=1,unit="HU*" if virtual else "HU",virtual=bool(virtual),grid_mm=pitch,
         ref_shape=list(original.shape),model_shape=list(model.shape),scan_spacing=model.step,
         reference_first=[s.start for s in views],contours=len(contours),
         contiguous_slices=len(set(i for i,_ in contours)),contour_type=original.roi_type,
         same_frame=True,same_grid=True,referenced_slices=True,reference_mask_checked=mask is not None,
         max_center_distance_to_reference_voxel_mm=float(np.max(snap)),
         original_gtv_voxels=int(np.count_nonzero(target)),gtv_ml=gtv_ml,
         overlay_ml=float(np.count_nonzero(region)/1000),ct_cells=n**3,
         material_counts=counts.tolist(),material_at_centers=checks.tolist(),cuts=list(CUTS),
         material_order=INDEX.tolist(),densities=list(RHO),model=list(NAMES),
         axes="LPS",order="xyz-z-fastest",crosscheck_zyx=True,
         same_series=model.base.SeriesInstanceUID==original.base.SeriesInstanceUID)
    # Independent order check after projecting the physical voxel centres.
    rng=np.random.default_rng(20261218)
    idx=rng.integers(0,SIZE,(3,4096))
    rev=np.array([g[i] for g,i in zip(grid,idx)])[::-1]
    cross=ndimage.map_coordinates(raw,rev,order=1,prefilter=False,mode="nearest")
    check(np.allclose(cross,hu[tuple(idx)],rtol=1.e-6,atol=1.e-4) and
          np.array_equal(selected[tuple(np.rint(rev).astype(int))],region[tuple(idx)]),
          "三维数据的轴顺序核对失败。")
    records["sampled_grid_checks"]=int(len(cross))
    rounded=np.rint(hu).astype("<i2")
    if not destination.parent.is_dir():destination.parent.mkdir(parents=True,exist_ok=True)
    destination.mkdir()
    slots.tofile(destination/"ct-material.u8")
    rounded.tofile(destination/"scan.i16")
    np.packbits(region.ravel(),bitorder="little").tofile(destination/"gtv.bits")
    shown=preview(destination/"preview.png",hu,region,relative)
    _write_audit(destination, records, model)
    manifest=dict(schema=1,points=relative.tolist(),grid_mm=pitch,ct=list(model.shape),
                 z_mm=shown,gtv_ml=gtv_ml,hashes={name:digest_file(destination/name) for name in FILES})
    put_json(destination/"case.json",manifest)
    verify(destination)
    return records


def _write_audit(destination, records, model):
    # Only successful conversions reach this point. Keep existing explicit-HU
    # cases byte-compatible and record use of the standard default when needed.
    implicit = sum("RescaleType" not in item for item in model.items)
    if implicit:
        records["implicit_hu_slices"] = implicit
    put_json(destination/"audit.json", records)


def verify(directory):
    summary=json.loads((directory/"case.json").read_bytes())
    if summary.get("schema")==2:
        return _verify_grid(directory,summary)
    return _verify_legacy(directory,summary)


def _verify_grid(directory,summary):
    g=geo.validate(summary.get("geometry"))
    check(summary.get("geometry_sha256")==geo.sha256(g),"病例几何摘要不一致。")
    check(set(summary["hashes"])==set(FILES),"病例摘要与支持格式不符。")
    for k in FILES:
        f=directory/k
        check(not f.is_symlink() and f.is_file() and digest_file(f)==summary["hashes"][k],
              "病例输入已发生变化，请重新导入。")
    details=json.loads((directory/"audit.json").read_bytes())
    check(details.get("schema")==2 and details.get("geometry")==g and
          details.get("geometry_sha256")==summary["geometry_sha256"] and
          details.get("same_frame") and details.get("same_grid") and details.get("referenced_slices") and
          details.get("model")==list(NAMES) and details.get("cuts")==list(CUTS) and
          details.get("gtv_ml")==summary.get("gtv_ml") and
          details.get("overlay_voxels")==summary.get("overlay_voxels",details.get("overlay_voxels")),
          "影像或材料配置不一致。")
    n=geo.count(g); m=geo.material_count(g); V=geo.voxel_volume(g)
    check((directory/"scan.i16").stat().st_size==n*2 and
          (directory/"ct-material.u8").stat().st_size==m and
          (directory/"gtv.bits").stat().st_size==geo.mask_bytes(g),
          "影像尺寸或材料分布不一致。")
    data=np.fromfile(directory/"ct-material.u8",dtype="u1")
    check(len(data)==m and int(data.max())<=4 and
          np.bincount(data,minlength=5).tolist()==details.get("material_counts"),
          "材料分布不一致。")
    bits=np.fromfile(directory/"gtv.bits",dtype="u1")
    check(len(bits)==geo.mask_bytes(g),"靶区掩膜大小不一致。")
    if n%8:
        check((int(bits[-1])>>(n%8))==0,"靶区掩膜填充位不为零。")
    region=np.unpackbits(bits,bitorder="little")[:n].astype(bool).reshape(geo.shape(g))
    overlay=int(np.count_nonzero(region))
    check(overlay==details.get("overlay_voxels") and
          abs(overlay*V/1000.-details.get("overlay_ml"))<1.e-9,"靶区体积不一致。")
    pending=summary.get("layout_pending",False)
    check(type(pending) is bool and pending is details.get("layout_pending",False),
          "影像布球状态与导入记录不一致。")
    points=np.asarray(summary["points"],dtype="f8")
    if pending:
        check(g["kind"]==geo.KIND_NATIVE and summary["points"]==[] and
              details["max_center_distance_to_reference_voxel_mm"] is None,
              "待布球病例需要空球心表和原生 CT。")
        points=points.reshape(0,3)
    model=summary.get("calibration")
    check(model==details.get("calibration"),"密度标定摘要不一致。")
    if model is not None:
        check(g["kind"]==geo.KIND_NATIVE and tuple(RHO)==calibration.BASE,
              "密度标定与原生 CT 基础材料不一致。")
        preview=np.memmap(directory/"scan.i16",mode="r",dtype="<i2",shape=geo.shape(g))
        calibration.verify(directory,model,data.reshape(geo.shape(g)),preview,CUTS,INDEX)
    group=summary.get("structures")
    check(group==details.get("structures"),"多轮廓摘要不一致。")
    if group is not None:
        structures.verify(directory,g,group,points,region)
    if not pending:geo.validate_points(g,points,structures.point_groups(group))
    idx=geo.index_of(g,points)
    check(np.all(region[tuple(idx.T)]),"靶区与晶格球心不一致。")
    check([int(data[geo.bit_index(g,i)]) for i in idx]==details.get("material_at_centers"),
          "球心处材料不一致。")
    check(abs(float(overlay*V/1000.)-float(details.get("overlay_ml")))<1.e-9,"靶区体积不一致。")
    check(0<=int(summary.get("z_index",0))<g["shape"][2],"预览层索引无效。")
    return summary


def _verify_legacy(directory,summary):
    pitch=summary["grid_mm"]
    check(summary["schema"]==1 and type(pitch) is int and pitch in (3,6) and
          set(summary["hashes"])==set(FILES),"病例摘要与支持格式不符。")
    for k in FILES:
        f=directory/k
        check(not f.is_symlink() and f.is_file() and digest_file(f)==summary["hashes"][k],
              "病例输入已发生变化，请重新导入。")
    details=json.loads((directory/"audit.json").read_bytes())
    check(details["same_frame"] and details["same_grid"] and details["referenced_slices"] and
          details["model"]==list(NAMES) and details["grid_mm"]==pitch and
          details["gtv_ml"]==summary["gtv_ml"] and details["cuts"]==list(CUTS),
          "影像或材料配置不一致。")
    data=np.fromfile(directory/"ct-material.u8",dtype="u1")
    n=SIZE//pitch
    check(len(data)==n**3 and data.max()<=4 and np.bincount(data,minlength=5).tolist()==
          details["material_counts"] and (directory/"scan.i16").stat().st_size==SIZE**3*2
          and (directory/"gtv.bits").stat().st_size==SIZE**3//8,"影像尺寸或材料分布不一致。")
    points=np.asarray(summary["points"],dtype="f8")
    validate_points(points)
    check(np.max(abs(points))<=130.,"球心超出网格范围。")
    region=np.unpackbits(np.fromfile(directory/"gtv.bits",dtype="u1"),bitorder="little").reshape((SIZE,)*3)
    check(np.all(region[tuple(np.floor(points.T+150.).astype(int))]) and
          float(region.sum()/1000)==details["overlay_ml"],"靶区和晶格球心不一致。")
    return summary


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--image",type=Path,required=True)
    p.add_argument("--reference",type=Path,required=True)
    p.add_argument("--points",type=Path,help="原生 CT 可省略，在工作台新建方案")
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--mask",type=Path)
    p.add_argument("--structure",type=Path)
    p.add_argument("--virtual",action="store_true")
    p.add_argument("--pitch",type=int,default=None,choices=(1,3,6),
                   help="省略时自动沿用 CT 原始网格；1 为旧版 300 mm/1 mm；3、6 仅内部旧回归")
    p.add_argument("--roi",default="GTV")
    p.add_argument("--calibration",type=Path,help="本机标定 CSV，列为 HU,density_g_cm3")
    p.add_argument("--density-width",type=float,help="密度分档宽度，单位 g/cm³")
    p.add_argument("--target",action="append",default=[],help="其他靶区名称，可重复")
    p.add_argument("--organ",action="append",default=[],help="器官名称，可重复")
    a=p.parse_args()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",UserWarning)
        try:
            r=extract(a.image,a.reference,a.points,a.output,mask=a.mask,virtual=a.virtual,pitch=a.pitch,roi=a.roi,structure=a.structure,
                      targets=a.target,organs=a.organ,calibration_csv=a.calibration,
                      density_width=a.density_width)
        except (ValueError,RuntimeError) as err:
            if str(err) and re.fullmatch(r"[\u4e00-\u9fffA-Za-z 0-9，。.]+",str(err)):
                print(str(err),file=sys.stderr)
            else:print("输入文件的几何或数据格式不受支持。",file=sys.stderr)
            return 2
        except Exception:
            print("未能读取所需影像、轮廓或坐标文件。",file=sys.stderr)
            return 2
    print("完成导入，核对",r["contours"],"条轮廓和",len(r["material_at_centers"]),"个球心。")
    return 0


if __name__=="__main__":sys.exit(main())
