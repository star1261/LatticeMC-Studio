"""Redistribution regressions. Fixtures are synthetic, upstream archives are optional."""
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from tools import desktop, installer, license_sources, notices, workspace as w


class Notices(TestCase):
    def test_checked_legal_inputs_and_rendered_notices(self):
        lock = notices.inputs()
        self.assertIn("LICENSE", lock["documents"])
        for name in ("CC-BY-4.0", "MIT-PTL", "MIT-nlohmann-json", "GPL-3.0", "LGPL-3.0",
                     "Geant4", "MIT-Celeritas", "Windows-NOTICES", "Native-NOTICES"):
            self.assertIn("licenses/" + name + ".txt", lock["documents"])
        self.assertEqual(w.sha(w.ROOT / "LICENSE"), lock["documents"]["LICENSE"])
        notes = w.release_notice("NOTICE.md")
        self.assertIn((w.ROOT / "NOTICE.md").read_text("utf8").strip(), notes)
        for text in (notes, w.release_notice("ThirdParty-README.txt")):
            self.assertNotIn("@RELEASE@", text)
            self.assertNotIn("@COMMON_NOTICE@", text)
            self.assertNotIn("未授予对外发布许可", text)
            self.assertNotIn("尚未指定对外发布许可", text)
            self.assertIn(license_sources.CREDIT, text)
            self.assertIn("CLHEP", text)
            self.assertIn("商用须事先取得著作权人的书面授权", text)
        self.assertIn("[MIT](licenses/MIT-Celeritas.txt)", notes)
        self.assertTrue(set(notices.EXTRA) <= lock["runtime"].keys())
        self.assertIn(license_sources.ARCHIVE, w.read_json(w.PACK / "dependencies.lock.json"))
        self.assertIn("ThirdParty/WebView2-NOTICE.txt", lock["runtime"])
        self.assertIn("Desktop/LICENSE.txt", lock["runtime"])
        self.assertIn("lib/libG4clhep.so", w.read_json(w.PACK / "engine.lock.json")["files"])

    def test_original_license_and_upstream_rights_are_distinct(self):
        terms = (w.ROOT / "LICENSE").read_text("utf8")
        self.assertIn("学习与非商业科研许可", terms)
        self.assertIn("须事先取得相应著作权人的书面授权", terms)
        self.assertIn("重新链接", terms)
        self.assertIn("逆向工程", terms)
        for name in ("README.md", "docs/source-usage.md", "NOTICE.md",
                     "installer/guide.html", "desktop/guide.html"):
            with self.subTest(name=name):
                body = (w.ROOT / name).read_text("utf8")
                self.assertIn("商用须事先取得著作权人的书面授权", body)
                self.assertNotRegex(body, r"原创(?:代码|部分)[^。\n]*MIT")
                if name.endswith(".html"):
                    self.assertIn(terms, body)
        self.assertIn("MIT License", (w.ROOT / "licenses/MIT-Celeritas.txt").read_text("utf8"))
        self.assertEqual(notices.inputs()["runtime"]["ThirdParty/relink_clhep.py"],
                         w.sha(w.ROOT / "tools/relink_clhep.py"))

    def test_all_legal_links_resolve_for_source_and_installed_tree(self):
        docs = set(notices.inputs()["documents"])
        source = w.read_json(w.PACK / "source-map.json")
        reverse = {source[key]: key for key in docs}
        for key in docs:
            if not key.endswith(".md"):
                continue
            origin = w.ROOT / source[key]
            body = origin.read_bytes()
            # Delivered documents must still match their reviewed digest.
            self.assertEqual(w.markdown_links(body, source[key], key, reverse), body, key)
            for path, text, available in (
                (origin, body.decode("utf8"), reverse),
                (w.ROOT / key, w.release_notice(key) if key == "NOTICE.md"
                 else body.decode("utf8"), docs),
            ):
                for url in re.findall(r"\]\(([^)]+)\)", text):
                    if url.startswith(("https://", "http://", "#")):
                        continue
                    relative = (path.parent / url.split("#")[0]).resolve().relative_to(w.ROOT)
                    self.assertIn(relative.as_posix(), available, key)

    def test_desktop_notices_keep_installed_paths_only(self):
        source = w.read_json(w.PACK / "source-map.json")
        for key in ("THIRD_PARTY.md", "licenses/CLHEP.md",
                    "licenses/Python-NOTICES.txt", "licenses/Windows-NOTICES.txt"):
            self.assertEqual(source[key], "packaging/desktop/notices/" + key)
            self.assertFalse((w.ROOT / key).exists())
        common = (w.ROOT / "NOTICE.md").read_text("utf8")
        self.assertIn(license_sources.CREDIT, common)
        self.assertNotIn("ThirdParty/", common)
        self.assertIn("(licenses/CLHEP.md)", w.release_notice("NOTICE.md"))
        source["licenses/CLHEP.md"] = "licenses/CLHEP.md"
        original = notices.read_json
        with patch.object(notices, "read_json",
                          side_effect=lambda p: source if p.name == "source-map.json" else original(p)):
            with self.assertRaisesRegex(w.BuildError, "Incomplete license"):
                notices.inputs()

    def test_missing_text_and_unreviewed_input_rejected(self):
        lock = notices.inputs()
        for field, error in (("documents", "Incomplete license"), ("dependencies", "Dependencies changed")):
            broken = dict(lock)
            broken[field] = {} if field == "documents" else "0" * 64
            original = notices.read_json
            def damaged(p):
                return broken if p.name == "notices.lock.json" else original(p)
            with patch.object(notices, "read_json", side_effect=damaged):
                with self.assertRaisesRegex(w.BuildError, error):
                    notices.inputs()

    def test_no_unrelated_data_in_corresponding_source(self):
        with TemporaryDirectory() as tmp:
            p = Path(tmp).resolve()
            target = p / license_sources.CLHEP / "src"
            target.mkdir(parents=True)
            (target / "unexpected.dcm").write_bytes(b"synthetic")
            with self.assertRaisesRegex(w.BuildError, "Unexpected CLHEP input"):
                license_sources.contents(p)
            with self.assertRaisesRegex(w.BuildError, "Changed CLHEP source"):
                notices.corresponding_source(target / "unexpected.dcm")

    def test_generated_installer_and_profile_share_file_counts(self):
        components = {tag: {"size": 1, "sha256": "a" * 64} for tag in installer.COUNTS}
        definition = installer._identity(components, 60, "b" * 64).decode()
        self.assertIn(f"ExpectedFiles={sum(installer.COUNTS.values())};", definition)
        self.assertEqual(installer.COUNTS["App"], w.WINDOWS["application_files"])
        self.assertEqual(len(desktop.RUNTIME_FILES), 4)

    def test_included_python_packages_keep_their_notices(self):
        for package in ("pydicom", "numpy", "scipy", "pillow"):
            self.assertTrue(any("/" + package + "-" in p
                                for p in notices.inputs()["runtime"]), package)
