"""Build a portable copy of the reviewed ORANGE header extension.

rect/nav/overlay.py is part of the byte-locked fast CT input manifest. Its
historical stage() writes only to C:. Keep that runtime contract intact.
This construction-only variant uses an explicit source and private work tree.
Both generated files must match the existing CT-v2 and CT-v3 header pins.
"""
import os
from pathlib import Path

from rect.nav.overlay import HEADER_SHA, HERE, require, sha


def generate(directory, *, source, workspace):
    """Build verified headers in a private, new directory on any local volume."""
    directory, source, workspace = map(Path, (directory, source, workspace))
    require(workspace.is_absolute() and workspace.resolve(strict=True) == workspace
            and workspace.parent != workspace and workspace.is_dir()
            and directory.resolve() == directory and workspace in directory.parents
            and (not os.path.lexists(directory) or directory.is_dir() and not any(directory.iterdir()))
            and source.resolve(strict=True) == source and not directory.is_relative_to(source),
            "require a new private overlay directory outside the source tree")
    original = source / "orange/OrangeTrackView.hh"
    require(sha(original) == HEADER_SHA, "unsupported OrangeTrackView")
    require(sha(source / "orange/OrangeData.hh") ==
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
