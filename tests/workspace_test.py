"""Offline checks of Studio's resource inventory and public links."""
import re
import sys
import unittest
from html.parser import HTMLParser
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import records
import ui


class Page(HTMLParser):
    def __init__(self, source):
        super().__init__()
        self.ids = []
        self.links = []
        self.feed(source)

    def handle_starttag(self, tag, attrs):
        fields = dict(attrs)
        if fields.get("id"):
            self.ids.append(fields["id"])
        for key in ("src", "href"):
            if fields.get(key):
                self.links.append(fields[key])


class Workspace(unittest.TestCase):
    def test_complete_assets_and_provenance(self):
        files = {path for path in ui.ROOT.rglob("*") if path.suffix in {".js", ".css", ".html"}}
        self.assertEqual(files, set(ui.FILES.values()))
        components = records.provenance()["components"]
        for path in files | {ui.ROOT / "__init__.py"}:
            key = path.relative_to(ROOT).as_posix()
            self.assertEqual(components[key], records.sha(path))

    def test_public_aliases_and_local_navigation(self):
        self.assertEqual({route for route, (p, _) in ui.ASSETS.items() if p.suffix == ".html"},
                         {"", "review.html", "experiments.html"})
        types = {".css": "text/css", ".js": "text/javascript", ".html": "text/html"}
        for route, (path, mime) in ui.ASSETS.items():
            self.assertEqual(route or "index.html", path.name)
            self.assertTrue(path.is_file())
            self.assertTrue(path.resolve().is_relative_to(ui.ROOT))
            self.assertNotIn(path.parent.name, {"viewer", "reports"})
            self.assertEqual(mime, types[path.suffix] + "; charset=utf-8")
            if path.suffix == ".html":
                page = Page(ui.read(path.name))
                self.assertEqual(len(page.ids), len(set(page.ids)), path.name)
                for href in page.links:
                    if href.startswith("#"):
                        self.assertIn(href[1:], page.ids)
                    else:
                        self.assertIn(href.split("#", 1)[0].removeprefix("./"), ui.ASSETS, href)
        with self.assertRaises(KeyError):
            ui.read("../server.py")

    def test_document_links(self):
        for path in (ROOT / "README.md", ROOT / "docs" / "README.md"):
            for url in re.findall(r"\]\(([^)]+)\)", path.read_text("utf8")):
                if not url.startswith(("http:", "https:", "#")):
                    self.assertTrue((path.parent / url.split("#")[0]).exists(), url)


if __name__ == "__main__":
    unittest.main()
