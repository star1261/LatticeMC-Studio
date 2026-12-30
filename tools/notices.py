"""Keep reviewed legal inputs, runtime components and delivered notices together."""
from html import escape
from zipfile import ZipFile

from .license_sources import ARCHIVE, CLHEP, CREDIT, FIXED
from .workspace import PACK, ROOT, child, read_json, release_notice, require, sha

HELPER = "relink_clhep.py"
EXTRA = ("ThirdParty/" + ARCHIVE, "ThirdParty/" + HELPER)


def inputs():
    """Fail closed on an unreviewed upstream change, even if the main lock was updated."""
    lock = read_json(PACK / "notices.lock.json")
    require(sha(PACK / "dependencies.lock.json") == lock["dependencies"],
            "Dependencies changed. Review third-party terms and corresponding source.")
    source = read_json(PACK / "source-map.json")
    desktop = set(read_json(PACK / "desktop-files.json"))
    # The lock is keyed by installed name. The source-only checkout keeps
    # runtime notices under packaging, with the same relative layout.
    bundle = PACK / "desktop/notices"
    legal = {"LICENSE": "LICENSE", "NOTICE.md": "NOTICE.md"}
    for folder, base in ((ROOT / "licenses", ROOT), (bundle, bundle)):
        for path in folder.rglob("*"):
            if not path.is_file():
                continue
            key = path.relative_to(base).as_posix()
            require(key not in legal, "Duplicate license input: " + key)
            legal[key] = path.relative_to(ROOT).as_posix()
    require(set(legal) == set(lock["documents"]) and legal.keys() <= desktop and
            all(source.get(k) == v for k, v in legal.items()), "Incomplete license inventory")
    for key, checksum in lock["documents"].items():
        require(sha(child(ROOT, legal[key])) == checksum, "Unreviewed license or notice: " + key)
    require(sha(child(ROOT, "tools/" + HELPER)) == lock["relink"],
            "Re-check CLHEP rebuild and relink instructions after changing the helper")
    for guide in ("desktop/guide.html", "installer/guide.html"):
        text = child(ROOT, guide).read_text("utf-8")
        require(CREDIT in text and ARCHIVE in text and "LGPL-3.0.txt" in text and
                all(escape(child(ROOT, name).read_text("utf-8"), quote=False) in text
                    for name in ("LICENSE", "licenses/Geant4.txt")), "Missing notices in " + guide)
    return lock


def corresponding_source(path):
    lock = inputs()
    require(sha(path) == lock["runtime"][EXTRA[0]], "Changed CLHEP source archive")
    with ZipFile(path) as archive:
        names = set(archive.namelist())
        require(len(names) == len(archive.infolist()) == 191 and
                names - {n for n in names if n.startswith(CLHEP)} == FIXED | {"NOTICE.txt"},
                "Incomplete CLHEP and VDT sources")
        require(archive.read("NOTICE.txt").decode("ascii").strip() == CREDIT,
                "Missing Geant4 acknowledgement in source archive")
        for name, file in (("LICENSE", "Geant4.txt"), (CLHEP + "COPYING", "GPL-3.0.txt"),
                           (CLHEP + "COPYING.LESSER", "LGPL-3.0.txt")):
            require(archive.read(name) == child(ROOT, "licenses/" + file).read_bytes(),
                    "License mismatch in source archive: " + name)


def delivered(app):
    """Check the actual staging area, including licenses inside third-party runtimes."""
    lock = inputs()
    for key, expected in lock["runtime"].items():
        path = child(app, key)
        require(path.is_file() and sha(path) == expected, "Missing or changed runtime notice: " + key)
    for key, expected in lock["documents"].items():
        if key != "NOTICE.md":
            require(sha(child(app, "Studio/" + key)) == expected, "Missing or changed document: " + key)
    for key, template in (("Studio/NOTICE.md", "NOTICE.md"), ("ThirdParty/README.txt", "ThirdParty-README.txt")):
        body = child(app, key).read_text("utf-8")
        require(body == release_notice(template) and CREDIT in body and "CLHEP" in body,
                "Release notice missing or incomplete: " + key)
