"""Fast structural regressions. No clinical files or running services are needed."""
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch
from urllib.parse import unquote
import json
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from tools import workspace as w, desktop


class Paths(TestCase):
    def test_guard(self):
        for part in ("", ".", "./bad", "..", "../bad", "name//f", "a/../b",
                     "/network/path", "X:/dest", "name:stream", "output\\file", "测试/aux.txt",
                     "a/dir.", "b/con", "name /a","x\ny", "trailing/"):
            with self.subTest(name=part), self.assertRaises(w.BuildError):
                w.validate_name(part)
        w.validate_name("ui/home/index.html")
        w.validate_name("docs/合成影像测试.md")

    def test_refuse_an_unowned_directory(self):
        with TemporaryDirectory() as root:
            path = Path(root)/"untouched"
            path.write_bytes(b"keep")
            with self.assertRaises(w.BuildError):
                w.prepare(Path(root))
            self.assertEqual(path.read_bytes(), b"keep")
            self.assertEqual(list(Path(root).iterdir()),[path])

    def test_duplicate_names(self):
        with TemporaryDirectory() as temp:
            f = Path(temp)/"bad.json"
            f.write_text('{"x":"first", "x":"second"}', "utf8")
            with self.assertRaises(w.BuildError):
                w.read_json(f)

    def test_no_overwrite_of_edited_generated_files(self):
        with TemporaryDirectory() as temp, patch.object(w, "inventory", return_value={"NOTICE.md":"NOTICE.md"}):
            base = Path(temp)
            source = w.stage(base)
            (source/"NOTICE.md").write_text("keep me", "utf8")
            with self.assertRaises(w.BuildError):
                w.stage(base)
            self.assertEqual((source/"NOTICE.md").read_text("utf8"), "keep me")


class Contract(TestCase):
    @classmethod
    def setUpClass(cls):
        cls.index = w.inventory()
        cls.desktop = set(w.read_json(w.PACK/"desktop-files.json"))

    def test_legacy_backend_names(self):
        names = {k: v for k,v in self.index.items() if k.endswith(".py") and "/" not in k}
        self.assertGreaterEqual(len(names), 80)
        self.assertEqual(len(names),len({Path(v).name.casefold() for v in names.values()}))
        self.assertGreaterEqual(len({Path(v).parent for v in names.values()}),10)
        self.assertTrue(all(k in self.desktop for k in names))
        self.assertFalse([p for p in w.ROOT.glob("*.py") if p.name!="studio.py"])

    def test_no_lost_frontend_modules(self):
        for key in ("home","layout","viewer","hospital","eval","experiments","reports","review","shared"):
            self.assertTrue(any(k.startswith("ui/"+key+"/") for k in self.desktop))
        self.assertTrue(all(k in self.desktop for k in self.index
                            if k.startswith(("ui/","resources/","research/"))))

    def test_no_test_or_personal_data_in_desktop(self):
        for entry in self.desktop:
            self.assertNotRegex(entry.lower(),r"(^|/)(tests?|tmp|qa|cases|results|private|plans|temporary)/")
            self.assertNotIn(Path(entry).suffix.lower(), {".dcm",".dicom",".bits",".raw",".npz",".f32",".nii"})
            if entry.endswith(".csv"):
                self.assertIn(entry,("resources/6mv.csv","resources/6fff.csv"))

    def test_do_not_package_probe(self):
        self.assertNotIn("UITest.cs", desktop.DESKTOP_SOURCES)
        self.assertFalse((w.ROOT/"desktop/UITest.cs").exists())
        self.assertTrue((w.ROOT/"tests/desktop/UITest.cs").is_file())

    def test_compiled_inventory(self):
        locked = w.read_json(w.PACK/"compiled.lock.json")
        self.assertEqual({k for k in locked if k.startswith("src/")},
                         {k for k in self.index if k.startswith("src/")})
        for name,h in locked.items():
            self.assertEqual(w.sha(w.ROOT/self.index[name]),h, name)

    def test_native_change_requires_revalidation(self):
        with TemporaryDirectory() as temp:
            base = Path(temp)
            (base/"CMakeLists.txt").write_text("# changed", "utf8")
            with self.assertRaisesRegex(w.BuildError,"Native input changed"):
                w.profile(base,base/"release")
            self.assertFalse((base/"release").exists())

    def test_missing_dependencies_fail_closed(self):
        with TemporaryDirectory() as temp:
            with self.assertRaises(w.BuildError):
                desktop.dependencies(temp)

    def test_source_document_links(self):
        for folder in ("docs","engine/support","engine/physics","engine/rect"):
            for md in (w.ROOT/folder).glob("*.md"):
                for link in re.findall(r"\]\(([^)]+)\)",md.read_text("utf8")):
                    if link.startswith(("https://","http://","#")):
                        continue
                    dest=(md.parent/unquote(link.split("#")[0])).resolve()
                    self.assertTrue(dest.is_relative_to(w.ROOT) and dest.exists(),f"{md.name} -> {link}")

    def test_document_mapping(self):
        raw = b"[source](docs/example.md) [sdk](support/README.md#tip) [x](https://example.org)"
        remap = {"README.md":"docs/source-usage.md","support/README.md":"engine/support/README.md"}
        changed = w.markdown_links(raw,"README.md",remap["README.md"],remap)
        self.assertIn(b"(example.md)",changed)
        self.assertIn(b"(../engine/support/README.md#tip)",changed)
        self.assertEqual(w.markdown_links(changed,remap["README.md"],"README.md",
                         {v:k for k,v in remap.items()}),raw)
