"""In-memory subset of the original LatticeGPU 0.3–0.9 experiments.

Adapted from tools/{element_experiment,material_experiment,photon_control}.py.
Original experiments prepared with OpenAI Codex (GPT-6). See README.md for
source digests and licenses/Celeritas.txt for Celeritas contributor credits.
The original copyright and SPDX headers survive every transformation.
"""
from hashlib import sha256
from pathlib import Path


IMPORTER = Path("src/celeritas/ext/GeantImporter.cc")
MICRO = Path("src/celeritas/ext/detail/GeantMicroXsCalculator.cc")
MAT = Path("src/celeritas/mat/MaterialParams.cc")
LOSS = Path("src/celeritas/ext/detail/GeantProcessImporter.cc")
UNIVERSE = Path("src/orange/detail/UniverseInserter.cc")


def replace_once(code, old, new):
    if code.count(old) != 1:
        raise ValueError("补丁位置不唯一或已改变。")
    return code.replace(old, new)


def align_elements(code):
    code = replace_once(code, "#include <G4Material.hh>",
                        "#include <algorithm>\n#include <G4Element.hh>\n#include <G4Material.hh>")
    return replace_once(code, "    auto const& elements = *material_.GetElementVector();",
                        """    // GeantImporter sorts material components by the global element
    // index. Associate each microscopic grid with that same component.
    // Work on a local copy of the pointers, leaving Geant4 unchanged.
    auto elements = *material_.GetElementVector();
    std::sort(elements.begin(),
              elements.end(),
              [](G4Element const* a, G4Element const* b) {
                  return a->GetIndex() < b->GetIndex();
              });""")


def mixture(code):
    code = replace_once(code, "double rad_coeff = 0;", "double rad_cross_section = 0;")
    code = replace_once(code, "        rad_coeff += comp.fraction * el.mass_radiation_coeff;",
                        """        // Convert the mass coefficient to an area per atom before
        // averaging with atom fractions (PDG, Passage of Particles).
        rad_cross_section += comp.fraction * el.atomic_mass.value()
                             * constants::atomic_mass * el.mass_radiation_coeff;""")
    return replace_once(code, "result.rad_length = 1 / (rad_coeff * result.density);",
                        "result.rad_length = 1 / (rad_cross_section * result.number_density);")


def stopping(code):
    start = code.index("        assign_table(process.DEDXTable(),")
    end = code.index("interpolation_);", start) + len("interpolation_);")
    part = code[start:end]
    if part.count("assign_table(") != 1 or "LambdaTable" in part:
        raise ValueError("无法单独识别阻止本领表。")
    prefix = """        // Only apply to the combined restricted stopping power of electrons
        // and positrons. This also selects interpolation for the derived range.
        auto chosen = interpolation_;
        if (result.particle_pdg == 11 || result.particle_pdg == -11)
            chosen.type = InterpolationType::cubic_spline;
"""
    return code[:start] + prefix + replace_once(part, "interpolation_);", "chosen);") + code[end:]


def generate(source, backend, rect):
    """Verify both sides of each change before supplying any bytes for a build."""
    if rect.SHA_SRC != backend.ORANGE["upstream"]:
        raise ValueError("几何库的原版文件摘要与 Studio 不同。")
    mark = "    VecLabel volume_labels)\n{"
    changes = {}
    for path, before, convert, after in (
        (IMPORTER, backend.IMPORTS[IMPORTER.name], None, None),
        (MICRO, "e8ec10e66e70f217017eecac031f212a0487fc6ff71df68cf459ec2425d5d9b5",
         align_elements, backend.IMPORTS[MICRO.name]),
        (MAT, "d6d0d1a62c0335e5363ff405d881c750341e3afc52532d8fab7ba7d432ae8cd8",
         mixture, backend.IMPORTS[MAT.name]),
        (LOSS, "8984d34a7d20c0a5dbdcc6798c5042e60d4e781617c04a0368bbe5dbad641964",
         stopping, backend.LOSS[LOSS.as_posix()]),
        (UNIVERSE, rect.SHA_SRC, lambda s: replace_once(s, mark, mark + rect.PATCH),
         backend.ORANGE["patched"]),
    ):
        raw = (source / path).read_bytes()
        if sha256(raw).hexdigest() != before:
            raise ValueError(f"{path.name} 与原版 0.7.1 不匹配。")
        if convert:
            data = convert(raw.decode("utf-8")).encode("utf-8")
            if sha256(data).hexdigest() != after:
                raise ValueError(f"{path.name} 补丁摘要与 Studio 不匹配。")
            changes[path] = data
    return changes
