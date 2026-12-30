"""Fast regression checks for the validation tools. No C++ compiler or GPU needed."""
import json
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_integration import ROOT, check_integration, check_source
from check_epics2017 import RECORD, SUCCESS, parse_host


def host_output(model):
    """Translate the public record back to the diagnostic program's text protocol."""
    def group(keys):
        return " ".join(f"{key}={model[key]}" for key in keys.split())
    rows = [group("elements shells jumps samples max_relative_error shell_samples "
                  "max_shell_relative_error")]
    for r in model["K_shell_eV"]:
        rows.append("Z={Z} old_K_eV={native} new_K_eV={studio}".format(**r))
    for r in model.get("bone_Ca_given_photoelectric", []):
        rows.append(("bone_keV={keV} P_Ca_given_photoelectric_G4={geant4} "
                     "native={native} candidate={studio}").format(**r))
    rows.extend((group("max_xs_relative_log_grid max_atom_tv max_sampled_shell_remainder"), SUCCESS))
    return "\n".join(rows)


class Integration(unittest.TestCase):
    def test_landmarks_and_recorded_sources(self):
        recorded = json.loads(RECORD.read_bytes())
        self.assertEqual(recorded["source_sha256"], check_integration(),
                         "源码与复核记录不同。请检查变化后重新运行主机核对。")

    def test_inactive_or_wrong_model(self):
        for name, token in (
            ("CMakeLists.txt", "physics/Epics2017.cc"),
            ("src/main.cc", "lattice_gamma::dispatch"),
            ("src/gamma_action.cu", "execution.insert(epics);"),
            ("src/gamma_action.cu", "epics_seen=true;"),
            ("src/post_queue.cu", "LivermorePEExecutor{"),
            ("src/PostQueue.cuh", "apply(track);"),
            ("src/device_loop.cu", "reaction.dispatch(*a,p,*state)"),
        ):
            source = (ROOT / name).read_text(encoding="utf-8")
            with self.subTest(name=name, removed=token), self.assertRaises(ValueError):
                check_source(name, source.replace(token, "/*" + token + "*/")
                             if name != "CMakeLists.txt" else source.replace(token, "#" + token))


class HostResults(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.models = json.loads(RECORD.read_bytes())["model_checks"]

    def test_coverage_and_sanitized_output(self):
        self.assertEqual(set(self.models), {"water", "ct"})
        for phantom, model in self.models.items():
            output = "extra diagnostic text\n" + host_output(model)
            self.assertEqual(parse_host(phantom, output),
                             {k: v for k, v in model.items() if k != "library_sha256"})
        for lib in ("libceleritas.so", "liborange.so"):
            self.assertNotEqual(self.models["water"]["library_sha256"][lib],
                                self.models["ct"]["library_sha256"][lib])

    def test_missing_or_swapped_host_results(self):
        valid = host_output(self.models["ct"])
        edge = self.models["ct"]["bone_Ca_given_photoelectric"][0]
        cases = [
            valid.replace(SUCCESS, ""), valid + "\n" + SUCCESS,
            valid.replace("Z=1 ", "Z=6 "), valid.replace("shells=67 ", "shells=66 "),
            valid.replace("new_K_eV=4041", "new_K_eV=4015"),
            valid.replace("max_atom_tv=", "max_atom_tv=nan ignored="),
            valid.replace(f"candidate={edge['studio']}", f"candidate={edge['native']}"),
            valid.replace(f"native={edge['native']}", f"native={edge['studio']}"),
            host_output(self.models["water"]),
        ]
        for i, broken in enumerate(cases):
            with self.subTest(case=i), self.assertRaises(ValueError):
                parse_host("ct", broken)

    def test_nonfinite_or_excessive_errors(self):
        valid = host_output(self.models["water"])
        key = "max_relative_error"
        for value in ("nan", "inf", "-1", "1e-6"):
            bad = valid.replace(f"{key}={self.models['water'][key]}", f"{key}={value}")
            with self.subTest(value=value), self.assertRaises(ValueError):
                parse_host("water", bad)


if __name__ == "__main__":
    unittest.main()
