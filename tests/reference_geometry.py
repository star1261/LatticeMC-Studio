"""Run synthetic CT geometry checks with Geant4, without particle transport.

Historical 50/100 cubed fixtures keep their old code path and expected counts.
A native rectangular anisotropic fixture (61 x 45 x 39 at 6/8/10 mm) exercises
the shared ct-geometry.json path and the generic CtReference geometry.
"""
import ast
import json
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile


HERE = Path(__file__).resolve().parent
SRC = HERE.parent / "src"

# Native fixture: deliberately non-cubic and anisotropic.  Its geometric
# centre is non-zero in patient LPS; G4 local coordinates are relative to it.
NATIVE_SHAPE = (61, 45, 39)
NATIVE_SPACING = (6.0, 8.0, 10.0)
NATIVE_CENTER = (37.5, -52.25, 68.75)


def check_material_contract():
    # Check the data preparation and mass conversion constants without importing
    # the DICOM, imaging, or numerical libraries used by the application.
    module = ast.parse((HERE.parent / "anatomy.py").read_text(encoding="utf-8"))
    names = ("G4_AIR", "G4_WATER", "StudioLung030", "G4_TISSUE_SOFT_ICRP",
             "G4_BONE_CORTICAL_ICRP")
    expected = {"NAMES": names, "RHO": (.00120479, 1., .30, 1.03, 1.92)}
    actual = {target.id: ast.literal_eval(node.value) for node in module.body
              if isinstance(node, ast.Assign) for target in node.targets
              if isinstance(target, ast.Name) and target.id in expected}
    if actual != expected:
        raise RuntimeError("Review CT material order and densities in anatomy.py")


def labels(n, kind):
    if kind == "water":
        return bytes([1]) * n**3
    if kind == "original":
        code = lambda x, y, z: (x // 2 + 2*y + 3*z) % 5
    else:
        # Same asymmetric grid as rect/safety_probe.cc, generated from scratch.
        code = lambda x, y, z: (2*x + 3*y + z + x//4 + y*z//13) % 5
    return bytes(code(x, y, z) for x in range(n) for y in range(n) for z in range(n))


def native_labels(shape, kind):
    nx, ny, nz = shape
    if kind == "water":
        return bytes([1]) * (nx * ny * nz)
    # Same material formula as the historical mixed fixture; it is evaluated
    # on native indices and therefore also checks the copy/flat permutation.
    code = lambda x, y, z: (2*x + 3*y + z + x//4 + y*z//13) % 5
    return bytes(code(x, y, z) for x in range(nx) for y in range(ny) for z in range(nz))


def native_geometry(shape, spacing, center):
    """Write the same derived fields as geometry.make_native (no numpy import)."""
    nx, ny, nz = shape
    dx, dy, dz = spacing
    half = [nx * dx / 2.0, ny * dy / 2.0, nz * dz / 2.0]
    first = [center[a] - half[a] + spacing[a] / 2.0 for a in range(3)]
    bounds = [[first[a] - spacing[a] / 2.0, first[a] - spacing[a] / 2.0 + shape[a] * spacing[a]]
              for a in range(3)]
    volume = dx * dy * dz
    g = {
        "schema": 1, "kind": "ct-native", "units": "mm", "coord": "LPS",
        "order": "xyz-z-fastest", "shape": list(shape), "spacing_mm": list(spacing),
        "first_center_mm": first, "source_shape": list(shape),
        "crop": {"offset": [0, 0, 0], "shape": list(shape), "source_shape": list(shape)},
        "material": {"shape": list(shape), "spacing_mm": list(spacing),
                     "repeat": [1, 1, 1], "first_center_mm": first},
        "dose": {"shape": list(shape), "spacing_mm": list(spacing),
                 "first_center_mm": first},
        "virtual": False, "unit": "HU",
        "half_mm": half, "origin_mm": [bounds[a][0] for a in range(3)],
        "bounds_mm": bounds, "center_mm": list(center),
        "first_center_rel_mm": [first[a] - center[a] for a in range(3)],
        "bounds_rel_mm": [[-half[a], half[a]] for a in range(3)],
        "voxel_volume_mm3": volume,
        "world_half_mm": [half[a] + 150.0 for a in range(3)],
        "source_square_half_mm": [half[0] + 75.0, half[2] + 75.0],
        "direction": {"axis_vectors": [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
                      "dicom_iop": [1.0, 0.0, 0.0, 0.0, 1.0, 0.0], "tilted": False},
    }
    g["material"].update(voxel_volume_mm3=volume,
                         first_center_rel_mm=[-half[a] + spacing[a] / 2.0 for a in range(3)])
    g["dose"].update(voxel_volume_mm3=volume,
                     first_center_rel_mm=[first[a] - center[a] for a in range(3)])
    return g


def main():
    check_material_contract()
    with tempfile.TemporaryDirectory(prefix="studio-ct-reference-") as work:
        build = Path(work).resolve()
        env = dict(os.environ, TMPDIR=str(build), LAB_PHANTOM="ct", CCACHE_DISABLE="1",
                   OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", CUDA_VISIBLE_DEVICES="-1")
        env.pop("LAB_CT_GEOMETRY", None)

        def geant4(flag):
            return subprocess.check_output(["geant4-config", flag], text=True, env=env,
                                           cwd=build).strip()

        print("Geant4", geant4("--version"), "CPU geometry only", flush=True)
        flags = shlex.split(geant4("--cflags"))
        libs = shlex.split(geant4("--libs"))
        exes = {}
        for source in (SRC / "check_ct_reference.cc", HERE / "reference_geometry.cc"):
            exe = build / source.stem
            exes[source.stem] = exe
            subprocess.run(["c++", *flags, "-std=c++17", "-O1", "-DNDEBUG", "-I", SRC,
                            source, "-o", exe, *libs], cwd=build, env=env, check=True)

        # Historical 50/100 cubed fixtures: no geometry file, old log keys.
        for n in (50, 100):
            for kind in ("original", "mixed", "water"):
                program = "check_ct_reference" if kind == "original" else "reference_geometry"
                case = build / f"{kind}-{n}"
                case.mkdir()
                with (case / "ct-material.u8").open("xb") as file:
                    file.write(labels(n, kind))
                args = [] if program == "check_ct_reference" else [str(n), kind]
                subprocess.run([exes[program], *args], cwd=case, env=env, check=True)

        # Native non-cubic anisotropic fixture: LAB_CT_GEOMETRY selects the
        # generic CtReference and reference_geometry paths.
        shape, spacing = NATIVE_SHAPE, NATIVE_SPACING
        geo = native_geometry(shape, spacing, NATIVE_CENTER)
        native_env = dict(env, LAB_CT_GEOMETRY="ct-geometry.json")
        for kind in ("mixed", "water"):
            case = build / f"native-{kind}"
            case.mkdir()
            with (case / "ct-material.u8").open("xb") as file:
                file.write(native_labels(shape, kind))
            (case / "ct-geometry.json").write_text(
                json.dumps({"schema": 1, "format": "studio-ct-geometry-1",
                            "geometry_sha256": "synthetic", "geometry": geo},
                           ensure_ascii=True, allow_nan=False) + "\n", encoding="ascii")
            subprocess.run([exes["check_ct_reference"]], cwd=case, env=native_env, check=True)
            subprocess.run([exes["reference_geometry"], kind], cwd=case, env=native_env, check=True)

    print("PASS synthetic CT geometry, both grid sizes and native anisotropic grid")


if __name__ == "__main__":
    main()
