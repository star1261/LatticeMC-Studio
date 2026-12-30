"""Generate a v1-specific header overlay without editing the installed tree."""
import hashlib
import os
from pathlib import Path

from rect import rect_input, rect_input_native

HERE = Path(__file__).resolve().parent
# The original build workspace lived one level below the project root on C:.
# Native-grid rebuilds on the D: mainline pass their own C: scratch directory
# through STUDIO_CT_TMP; the default and the archived v1 records are untouched.
TMP = Path(os.environ["STUDIO_CT_TMP"]) if os.environ.get("STUDIO_CT_TMP") else HERE.parents[2] / "tmp"
LAB = Path(os.environ.get("G4LAB", "/opt/g4lab"))
BASE = LAB / "install/lattice-03"
SRC = BASE / "tree/src"
MARKER = 0x5A10
GENERIC = 0x100
HEADER_SHA = "b2e96eb1258591a494dbf882f96848bfa279a9b1aa764b40f650c7f98ca19174"
WRITER_SHA = "1024b8aa00a3e24e3d3c6de438d21448ac1bba5260d94458d6b48f7f65ec8736"
NATIVE_WRITER_SHA = "ad9a6db3a0a2081d204d3e3621aee74ce712f97115a790d7f044da894b2c339c"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def geometry_bytes(labels, n):
    """Opt in only when the caller deliberately uses the canonical CT writer."""
    require(sha(Path(rect_input.__file__)) == WRITER_SHA, "unsupported CT writer")
    body = rect_input.geometry_bytes(labels, n)
    root = rect_input._world()
    old = rect_input._json(root)
    root["volumes"][0]["flags"] |= MARKER
    tagged = rect_input._json(root)
    require(body.count(old) == 1, "unknown world structure")
    return body.replace(old, tagged, 1)


def geometry_bytes_native(labels, shape, spacing_mm):
    """Tag a native-grid ORANGE writer result for the exact Studio navigator.

    The extra GENERIC flag bit (0x100) is outside ORANGE's low four flag bits
    and selects the general axis-aware branch in StudioCtNav while keeping the
    historical 0x5a10 marker and old v1 bytes unchanged.
    """
    require(sha(Path(rect_input_native.__file__)) == NATIVE_WRITER_SHA,
            "unsupported native CT writer")
    body = rect_input_native.geometry_bytes_native(labels, shape, spacing_mm)
    root = rect_input_native._world(rect_input_native.native_half(shape, spacing_mm))
    old = rect_input_native._json(root)
    root["volumes"][0]["flags"] |= MARKER | GENERIC
    tagged = rect_input_native._json(root)
    require(body.count(old) == 1, "unknown native world structure")
    return body.replace(old, tagged, 1)


def stage(directory):
    """Create a private header tree for -I before the Celeritas source root."""
    directory = Path(directory)
    require(TMP.resolve(strict=True) == TMP and directory.resolve() == directory
            and TMP in directory.parents and TMP.is_relative_to("/mnt/c"),
            "overlay must be under the existing C: workspace tmp")
    original = SRC / "orange/OrangeTrackView.hh"
    require(sha(original) == HEADER_SHA, "unsupported OrangeTrackView")
    require(sha(SRC / "orange/OrangeData.hh") ==
            "512894d32f2eda008ec802e73e3d910d9fda1d408d0acc9deca941c3c1663cfd",
            "unsupported ORANGE layout")
    code = original.read_text()

    def patch(mark, new):
        nonlocal code
        require(code.count(mark) == 1, "ambiguous ORANGE hook: " + mark)
        code = code.replace(mark, new)

    # All quoted sibling includes of OrangeTrackView must still select the
    # upstream definitions when this one header is staged outside the tree.
    for path in ("LevelStateAccessor.hh", "OrangeData.hh", "OrangeTypes.hh",
                 "transform/TransformVisitor.hh", "univ/TrackerVisitor.hh",
                 "univ/detail/Types.hh", "detail/UniverseIndexer.hh"):
        patch(f'#include "{path}"', f'#include "orange/{path}"')
    patch("class OrangeTrackView\n{", """namespace detail { struct StudioCtNav; }
class OrangeTrackView
{
    friend struct detail::StudioCtNav;""")
    patch("    //// STATE ACCESSORS ////", """    // CT extension: true only for deliberately tagged Studio CT geometries
    inline CELER_FUNCTION bool studio_ct_exact() const;

    //// STATE ACCESSORS ////""")
    mark = "    inline CELER_FUNCTION Real3 geo_normal() const;\n};"
    patch(mark, mark + """

#include "StudioCtNav.i.hh"

CELER_FUNCTION bool OrangeTrackView::studio_ct_exact() const
{
    return detail::StudioCtNav::active(params_);
}""")
    branches = {
        "    if (init.parent)": "return detail::StudioCtNav{*this}.initialize(init);",
        "    // The level with minimum distance to intersection":
            "return detail::StudioCtNav{*this}.next(next_step);",
        "    TrackerVisitor visit_tracker{params_};\n    real_type min_safety_dist = max_step;":
            "return detail::StudioCtNav{*this}.safety(max_step);",
        "    // Physically move next step": "return detail::StudioCtNav{*this}.move_to_boundary();",
        "    if (this->geo_status() == GeoStatus::boundary_out)":
            "return detail::StudioCtNav{*this}.place(this->pos(),this->dir());",
        "    if (this->is_on_boundary())\n    {\n        // Changing direction on a boundary":
            "return detail::StudioCtNav{*this}.change_direction(newdir);",
    }
    for mark, action in branches.items():
        patch(mark, "    if (this->studio_ct_exact())\n        " + action + "\n\n" + mark)
    # The stock rect tracker has no local_parent/local_vol_level support.
    # Canonical Studio paths are World, World/Water and World/Water/Insert.
    mark = "    vol_level_uint result = 0;"
    patch(mark, """    if (this->studio_ct_exact())
    {
        if (this->univ_level()==UnivLevelId{0}) return VolumeLevelId{0};
        VolumeInstanceId water=params_.volume_instance_ids[ImplVolumeId{1}];
        return VolumeLevelId{this->volume_instance_id()==water ? 1u : 2u};
    }
""" + mark)
    mark = "    VolumeLevelId next_vlev = this->volume_level() + 1;"
    patch(mark, """    if (this->studio_ct_exact())
    {
        auto depth=this->volume_level();
        if (depth==VolumeLevelId{2}) visit(depth,this->volume_instance_id());
        if (depth!=VolumeLevelId{0})
        {
            VolumeInstanceId water=params_.volume_instance_ids[ImplVolumeId{1}];
            visit(VolumeLevelId{1},water);
        }
        VolumeInstanceId world=params_.volume_instance_ids[ImplVolumeId{2}];
        visit(VolumeLevelId{0},world);
        return;
    }
""" + mark)
    out = directory / "orange"
    out.mkdir(parents=True, exist_ok=False)
    (out / "OrangeTrackView.hh").write_text(code)
    (out / "StudioCtNav.i.hh").write_bytes((HERE / "StudioCtNav.i.hh").read_bytes())
    return directory
