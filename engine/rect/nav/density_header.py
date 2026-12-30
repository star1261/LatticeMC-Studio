"""Generate the CT-v3 layout discriminator and exact exterior planes.

The v2 header is immutable. For the generic branch use the actual box
surface at both ends. Multiplying half extent by the axis length and then
dividing can move the exterior plane by one ULP, yielding a negative cell.
"""
from .overlay import require, sha, stage

ABI = 0x5A100003
SOURCE_SHA = "16845ceb8c7d8ea7c0566219ef36005861ccffae9da18ff8f3ae9d155f55173d"


def generate(directory):
    root = stage(directory)
    path = root / "orange/StudioCtNav.i.hh"
    require(sha(path) == SOURCE_SHA, "unknown CT-v2 source")
    code = path.read_text(encoding="utf-8")

    def change(old, new):
        nonlocal code
        require(code.count(old)==1, "unexpected CT navigation header")
        code = code.replace(old, new)

    change("namespace detail {", "#define STUDIO_CT_DENSITY_NAV 1\nnamespace detail {")
    change("static constexpr logic_int generic_marker = 0x100;",
           "static constexpr logic_int generic_marker = 0x100;\n"
           "    static constexpr logic_int density_marker = 0x400;")
    change("""if (p.rect_arrays.size()!=1 || p.simple_units.size()!=6
            || p.volume_records.size()!=13 || p.scalars.num_univ_levels!=3) return false;""",
           """if (p.rect_arrays.size()!=1 || p.simple_units.size()<6
            || p.simple_units.size()>257 || p.scalars.num_univ_levels!=3) return false;
        const auto records=3u+2u*(p.simple_units.size()-1u);
        if (p.volume_records.size()!=records) return false;""")
    change("if (flags==(marker|0x5)) {",
           """bool density=flags==(marker|generic_marker|density_marker|0x5);
        if (!density && p.simple_units.size()!=6) return false;
        if (flags==(marker|0x5)) {""")
    change("if (flags==(marker|generic_marker|0x5)) {",
           "if (density || flags==(marker|generic_marker|0x5)) {")
    change("p.volume_instance_ids.size()==total+13", "p.volume_instance_ids.size()==total+records")
    change("p.volume_ids.size()==total+13", "p.volume_ids.size()==total+records")
    change("        return real_type(2*k-dims_[a])*half_[a]/dims_[a];",
           """        if (k==0) return -half_[a];
        if (k==dims_[a]) return half_[a];
        return real_type(2*k-dims_[a])*half_[a]/dims_[a];""")
    path.write_text(code,encoding="utf-8",newline="\n")
    return root
