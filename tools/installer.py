"""Assemble a Windows installer from two already approved, local ZIP files.

The CLI owns the output lock and validates the input sources.  Only generated
files under the dedicated build root are touched.  Verification uses the
assembled file and its receipt, so the original archives can be offline.
"""
from __future__ import annotations

import hashlib
import os
from pathlib import Path
import re
import shutil
import stat
import subprocess
import tempfile
from zipfile import ZIP_DEFLATED, ZIP_STORED, ZipFile

from .workspace import (ROOT, WINDOWS, canonical, child, digest, prepare,
                        read_json, record, require, sha, validate_name, write)

SOURCE = ROOT / "installer"
ICON = ROOT / "desktop/LatticeMC.ico"
CS = tuple(SOURCE / (name + ".cs") for name in ("Archive", "Compute", "Install", "Window", "Program"))
SOURCES = (*CS, SOURCE / "app.manifest", SOURCE / "guide.html", ICON, ROOT / "packaging/windows.json")
REFERENCES = ("System", "System.Core", "System.Drawing", "System.Windows.Forms",
              "System.IO.Compression", "System.Management", "Microsoft.CSharp")
COUNTS = {"App": WINDOWS["application_files"], "Resources": WINDOWS["resource_files"]}
GUIDE = "安装说明.html"
SETUP = f"LatticeMC-Studio-{WINDOWS['version']}-{WINDOWS['target']}-Setup.exe"
BLOCK = 2 * 1024 * 1024


def _paths(out: Path):
    out = canonical(out)
    require(os.name == "nt", "Windows x64 and .NET Framework 4.8 are required")
    require(not ROOT.is_relative_to(out) and
            (not out.is_relative_to(ROOT) or out == ROOT / "out"), "Use a dedicated build directory")
    prepare(out)
    dirs = tuple(child(out, key) for key in ("installer", "verify/setup", "dist"))
    for folder in dirs:
        folder.mkdir(parents=True, exist_ok=True)
    return dirs


def _sources():
    version = WINDOWS["version"]
    require(WINDOWS["platform"] == "x64" and WINDOWS["target"] == "win-x64" and
            f'Build="{version}"' in (SOURCE / "Install.cs").read_text("utf8") and
            f'AssemblyInformationalVersion("{version}")' in (SOURCE / "Program.cs").read_text("utf8") and
            SETUP in (SOURCE / "guide.html").read_text("utf8"),
            "Installer, guide and packaging/windows.json must describe the same release")
    return {path.relative_to(ROOT).as_posix(): sha(path) for path in SOURCES}


def _entry(item, tag: str) -> str:
    """Use Windows naming and grouping rules before creating a manifest."""
    prefix = "LatticeMC-Studio/"
    require(item.filename == item.orig_filename and item.filename.startswith(prefix) and
            not item.is_dir() and not (item.external_attr & (stat.FILE_ATTRIBUTE_DIRECTORY |
                                                           stat.FILE_ATTRIBUTE_REPARSE_POINT)) and
            stat.S_IFMT(item.external_attr >> 16) in (0, stat.S_IFREG) and
            item.compress_type in (ZIP_STORED, ZIP_DEFLATED) and not item.flag_bits & 1,
            f"Unsupported installer ZIP entry: {item.orig_filename!r}")
    name = item.filename[len(prefix):]
    validate_name(name)
    for part in name.split("/"):
        require(part == part.strip() and
                not re.match(r"^(conin\$|conout\$|com[0-9¹²³]|lpt[0-9¹²³])(\.|$)", part, re.I),
                f"Invalid Windows name: {part!r}")
    first = name.split("/")[0].casefold()
    require((name.startswith("Physics/") if tag == "Resources" else first != "physics") and
            first not in {GUIDE.casefold(), "安装助手.exe"}, f"Wrong payload group: {name!r}")
    return name


def _catalogue(archives):
    parts, rows, dirs = {}, {}, set()
    for tag, path in archives.items():
        with ZipFile(path) as archive:
            files = archive.infolist()
            require(len(files) == COUNTS[tag], f"Expected {COUNTS[tag]} files in {tag}")
            for item in files:
                name = _entry(item, tag)
                key = name.casefold()
                dirs.update(key[:i] for i, c in enumerate(key) if c == "/")
                require(key not in rows, f"Duplicate installer file: {name}")
                with archive.open(item) as fp:
                    checksum = hashlib.file_digest(fp, "sha256").hexdigest()
                rows[key] = f"{tag}\t{checksum}\t{item.file_size}\t{name}\n"
        parts[tag] = {"name": path.name, "size": path.stat().st_size, "sha256": sha(path),
                      "files": len(files), "uncompressed": sum(f.file_size for f in files)}
    require(not rows.keys() & dirs and "latticemc studio.exe" in rows,
            "File/folder collision or missing LatticeMC Studio launcher")
    return parts, "".join(rows[key] for key in sorted(rows)).encode("utf8")


def _identity(parts, size, guide_hash):
    lines = ["internal static class Identity {", f"  public const int ExpectedFiles={sum(COUNTS.values())};"]
    for tag in COUNTS:
        lines += [f'  public const long {tag}Size={parts[tag]["size"]}L;',
                  f'  public const string {tag}Hash="{parts[tag]["sha256"]}";']
    lines += [f'  public const int Stub={size};', f'  public const string Guide="{guide_hash}";', "}"]
    return ("\r\n".join(lines) + "\r\n").encode("utf8")


def _compile(folder: Path, name="Helper", tests=()):
    compiler = Path(os.environ["SystemRoot"]) / "Microsoft.NET/Framework64/v4.0.30319/csc.exe"
    require(compiler.is_file(), "Missing .NET Framework x64 C# compiler")
    args = [compiler, "/nologo", "/platform:x64", "/debug-", "/optimize+", "/utf8output",
            "/codepage:65001", "/warnaserror+", "/out:" + name + ".exe",
            *(f"/r:{dll}.dll" for dll in REFERENCES)]
    if name == "Helper":
        args.append("/target:winexe")
    else:
        args += ["/target:exe", "/main:" + name]
    if name != "Journey":  # Journey uses reflection on the actual distribution.
        args += ["/win32icon:" + str(ICON), "/win32manifest:" + str(SOURCE / "app.manifest"),
                 "/resource:Payload.tsv,Payload", "/resource:guide.html,Guide", *CS, "Identity.cs"]
    subprocess.run([*args, *tests], check=True, cwd=folder, timeout=120)
    return folder / (name + ".exe")


def _transfer(reader, length: int, *, writer=None, total=None):
    checksum = hashlib.sha256()
    while length > 0:
        block = reader.read(min(BLOCK, length))
        require(block, "Truncated installer segment")
        checksum.update(block)
        if total is not None:
            total.update(block)
        if writer is not None:
            writer.write(block)
        length -= len(block)
    return checksum.hexdigest()


def _sums(receipt):
    return (f"{receipt['sha256']}  {SETUP}\n{receipt['guide_sha256']}  {GUIDE}\n").encode("utf8")


def _guard_dist(dist: Path, proof: Path):
    # Never replace an unrelated file, even inside an otherwise managed build.
    last = child(proof, "build.json")
    previous = read_json(last) if last.is_file() else {}
    for name in (SETUP, GUIDE, "SHA256SUMS.txt"):
        path = child(dist, name)
        if not path.exists():
            continue
        require(previous.get("setup") == SETUP, f"Unowned output: {path}")
        expected = {SETUP: previous["sha256"], GUIDE: previous["guide_sha256"],
                    "SHA256SUMS.txt": digest(_sums(previous))}
        require(sha(path) == expected[name], f"Modified output: {path}. Use a new build directory.")


def build(app: Path, physics: Path, out: Path) -> Path:
    """Compile the unchanged GUI and append the two approved ZIPs in order."""
    work, proof, dist = _paths(out)
    sources = _sources()
    _guard_dist(dist, proof)
    archives = {"App": canonical(app), "Resources": canonical(physics)}
    for path in archives.values():
        require(path.is_file() and path.suffix.lower() == ".zip", f"Expected ZIP: {path}")
    size = sum(p.stat().st_size for p in archives.values())
    require(shutil.disk_usage(work).free > size + 16 * 1024**2, "Insufficient space for Setup")
    parts, payload = _catalogue(archives)
    guide = (SOURCE / "guide.html").read_bytes()
    target = child(dist, SETUP)
    with tempfile.TemporaryDirectory(dir=work) as tmp:
        stage = Path(tmp)
        write(stage / "guide.html", guide)
        write(stage / "Payload.tsv", payload)
        # The executable length determines the offsets of both ZIP segments.
        def compile_size(length):
            write(stage / "Identity.cs", _identity(parts, length, digest(guide)))
            return _compile(stage).stat().st_size

        n = compile_size(310000)
        require(compile_size(n) == n, "Installer executable size did not stabilize")
        stub = (stage / "Helper.exe").read_bytes()
        total = hashlib.sha256(stub)
        partial = stage / "Setup.partial"
        with partial.open("xb") as dest:
            dest.write(stub)
            for tag, path in archives.items():
                with path.open("rb") as src:
                    copied = _transfer(src, parts[tag]["size"], writer=dest, total=total)
                    require(copied == parts[tag]["sha256"] and not src.read(1),
                            f"Archive changed while packaging: {path.name}")
        require(partial.stat().st_size == n + size and sources == _sources(),
                "Installer inputs changed while packaging")
        receipt = {"setup": SETUP, "version": WINDOWS["version"], "size": n + size,
                   "sha256": total.hexdigest(), "stub": n, "stub_sha256": digest(stub),
                   "catalogue_sha256": digest(payload), "guide_sha256": digest(guide),
                   "inputs": parts, "sources": sources}
        for name in ("Identity.cs", "Payload.tsv", "Helper.exe"):
            write(child(work, name), (stage / name).read_bytes())
        partial.replace(target)
        write(child(dist, GUIDE), guide)
        write(child(dist, "SHA256SUMS.txt"), _sums(receipt))
        record(child(proof, "build.json"), receipt)
    print(f"Setup: {receipt['size']} bytes, SHA-256 {receipt['sha256']}", flush=True)
    return target


def _run(cwd, *args, expected=0, timeout=240, env=None):
    result = subprocess.run(args, cwd=cwd, env=env, capture_output=True, timeout=timeout,
                            creationflags=subprocess.CREATE_NO_WINDOW)
    text = (result.stdout + result.stderr).decode("utf-8-sig", errors="replace").replace("\r", "")
    require(result.returncode == expected,
            f"{Path(args[0]).name} {args[1]} returned {result.returncode}: {text[-1200:]}")
    return text


def _check_stub(stub: bytes, payload: bytes, guide: bytes):
    require(stub.startswith(b"MZ") and payload in stub and guide in stub,
            "Installer missing its embedded manifest or guide")
    for pattern in (str(ROOT), str(Path.home()), "Journey.exe", "QA.exe", "LatticeMC_Studio_QA_",
                    "LATTICE_TEST_BROWSER", ".studio-session", ".pdb", "api_key=",
                    "BEGIN PRIVATE KEY", "BEGIN RSA PRIVATE KEY", "DICM", "1.2.840.113619."):
        for encoding in ("utf8", "utf-16-le"):
            require(pattern.lower().encode(encoding) not in stub.lower(),
                    "Local, private or development content in installer helper")


def verify(out: Path) -> None:
    """Check provenance, exact segments, the standalone verifier and path guards."""
    work, proof, dist = _paths(out)
    info = read_json(child(proof, "build.json"))
    target = child(dist, SETUP)
    require(info["setup"] == SETUP and info["version"] == WINDOWS["version"] and
            info["sources"] == _sources() and info["size"] == target.stat().st_size,
            "Setup does not match this release and its sources")
    parts = info["inputs"]
    require(set(parts) == COUNTS.keys() and all(
        parts[tag]["files"] == count and parts[tag]["size"] > 0 for tag, count in COUNTS.items()),
        "Wrong installer segment inventory")
    guide = child(dist, GUIDE).read_bytes()
    payload = child(work, "Payload.tsv").read_bytes()
    stub = child(work, "Helper.exe").read_bytes()
    require(len(stub) == info["stub"] and digest(stub) == info["stub_sha256"] and
            guide == (SOURCE / "guide.html").read_bytes() and digest(guide) == info["guide_sha256"] and
            digest(payload) == info["catalogue_sha256"] and
            child(work, "Identity.cs").read_bytes() == _identity(parts, len(stub), digest(guide)) and
            child(dist, "SHA256SUMS.txt").read_bytes() == _sums(info),
            "Installer helper, catalogue, guide or checksums changed")
    _check_stub(stub, payload, guide)
    total = hashlib.sha256(stub)
    with target.open("rb") as source:
        require(source.read(len(stub)) == stub, "Installer helper mismatch")
        for tag in COUNTS:
            checksum = _transfer(source, parts[tag]["size"], total=total)
            require(checksum == parts[tag]["sha256"], f"{tag} segment mismatch")
        require(not source.read(1) and total.hexdigest() == info["sha256"],
                "Unexpected trailing content or incorrect SHA-256")
    _run(work, target, "--verify")
    with tempfile.TemporaryDirectory(dir=work) as tmp:
        root = Path(tmp)
        _run(root, target, "--extract", root, expected=1)
        _run(root, target, "--extract", "relative", expected=1)
        require(not any(root.iterdir()), "Invalid destinations were modified")
    record(child(proof, "integrity.json"), {
        "size": info["size"], "sha256": info["sha256"], "helper_bytes": len(stub),
        "archive_bytes": info["size"] - len(stub), "additional_unlisted_bytes": 0,
        "standalone_verify": True, "negative": ["existing directory", "relative directory"]})
    print("Setup verification passed", flush=True)


def verify_full(out: Path) -> None:
    """Run integrity checks plus the isolated Windows installation tests."""
    from .installer_qa import run
    verify(out)
    run(canonical(out))
