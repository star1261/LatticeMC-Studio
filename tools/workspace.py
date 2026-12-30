"""Single source layout and deterministic compatibility tree for both launchers."""
from __future__ import annotations

from contextlib import contextmanager
import hashlib
import json
import os
import posixpath
from pathlib import Path, PurePosixPath
import re
import stat
import subprocess
import shutil
import tempfile

ROOT = Path(__file__).resolve().parents[1]
PACK = ROOT / "packaging"
WINDOWS = json.loads((PACK/"windows.json").read_bytes())


class BuildError(RuntimeError):
    pass


def require(ok, message):
    if not ok:
        raise BuildError(message)


def sha(file):
    with file.open("rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read_json(file):
    def unique(items):
        result = dict(items)
        require(len(result) == len(items), f"Duplicate JSON key in {file.name}")
        return result
    return json.loads(file.read_bytes(), object_pairs_hook=unique)


def validate_name(key):
    p = PurePosixPath(key)
    require(bool(key) and not p.is_absolute() and str(p) == key and
            not re.search(r'[\x00-\x1f\\:*?"<>|]', key) and
            all(part not in ("", ".", "..") and not part.endswith((" ", ".")) and
                part.split(".")[0].upper() not in {"CON", "AUX", "PRN", "NUL",
                      *("COM"+str(i) for i in range(1,10)), *("LPT"+str(i) for i in range(1,10))}
                for part in p.parts) and bool(p.parts), f"Invalid relative file name: {key!r}")


def child(parent, key):
    validate_name(key)
    p = parent.joinpath(*key.split("/"))
    require(p.resolve() == p and p.is_relative_to(parent), f"Redirected path: {key}")
    return p


def canonical(p):
    p = Path(p).expanduser().absolute()
    require(p == p.resolve() and p.parent != p, f"Expected ordinary local directory: {p}")
    return p


def write(file, data):
    """Update a generated file atomically, without touching it if unchanged."""
    require(file.resolve() == file, f"Redirected output: {file}")
    if isinstance(data, str):
        data = data.encode("utf8")
    if file.is_file() and file.read_bytes() == data:
        return
    file.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=file.parent, delete=False) as tmp:
        tmp.write(data)
    try:
        Path(tmp.name).replace(file)
    finally:
        Path(tmp.name).unlink(missing_ok=True)


def record(file, payload):
    write(file, json.dumps(payload, ensure_ascii=False, sort_keys=True, indent=2)+"\n")


def defaults():
    target = canonical(os.environ.get("LATTICEMC_OUT") or ROOT/"out")
    require(not ROOT.is_relative_to(target) and
            (not target.is_relative_to(ROOT) or target == ROOT/"out"),
            "Use the default out directory or an external dedicated build folder")
    return target


def prepare(out):
    tag = child(out, ".studio-build")
    marker = b"LatticeMC Studio build directory v1\n"
    out.mkdir(parents=True, exist_ok=True)
    if not tag.exists():
        require(not any(out.iterdir()), f"Refusing a nonempty unowned directory: {out}")
        with tag.open("xb") as file:
            file.write(marker)
    require(tag.is_file() and tag.read_bytes() == marker, "Invalid build directory marker")
    for name in ("tmp","verify","obj"):
        child(out,name).mkdir(exist_ok=True)
    for key in ("TEMP","TMP","TMPDIR"):
        os.environ[key] = str(out/"tmp")
    tempfile.tempdir = str(out/"tmp")


@contextmanager
def locked(out):
    prepare(out)
    p = child(out, ".builder.lock")
    # Locks are released by the OS, including when a build is interrupted.
    with p.open("a+b") as fd:
        try:
            fd.seek(0)
            if os.name == "nt":
                import msvcrt
                msvcrt.locking(fd.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl
                fcntl.flock(fd.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as exc:
            raise BuildError("A second build is using this output directory") from exc
        yield


def inventory():
    files = read_json(PACK/"source-map.json")
    for label, names in (("legacy", list(files)), ("workspace", list(files.values()))):
        for name in names:
            validate_name(name)
        require(len({n.casefold() for n in names}) == len(names), f"Path collision in {label}")
    for dest, name in files.items():
        src = child(ROOT, name)
        require(src.is_file(), f"Missing source: {name}")
        require(Path(dest).suffix.lower() not in {".dcm",".dicom",".npz",".npy",".exe",".dll",
                ".so",".zip",".f32",".f64",".bits",".nii",".log",".bin",".sqlite",".db",".hdr"},
                f"Not a source file: {name}")
        require(not any(x.casefold() in {"cases","results","temporary","private","outputs"}
                        for x in PurePosixPath(dest).parts), f"Data in source list: {dest}")
        if dest.endswith(".py") and "/" not in dest:
            require(src.parent.parent == ROOT/"backend" and src.name == dest,
                    f"Incorrect Python mapping for {dest}")
    # Fail rather than silently omitting newly added production code.
    registered = set(files.values())
    for folder in ("backend", "frontend", "engine", "research", "resources", "tests"):
        for p in (ROOT/folder).rglob("*"):
            if not p.is_file() or "__pycache__" in p.parts:
                continue
            name = p.relative_to(ROOT).as_posix()
            if name.startswith(("tests/desktop/", "tests/installer/", "tests/repository/")):
                continue
            if name in ("backend/runtime/"+k for k in RUNTIME):
                continue
            require(name in registered, f"Add to packaging/source-map.json: {name}")
    public = read_json(PACK/"desktop-files.json")
    necessary = {k for k in files if ("/" not in k and k.endswith(".py"))
                 or k.startswith(("ui/","research/","resources/"))}
    require(necessary <= set(public),
            f"Review packaging/desktop-files.json: {sorted(necessary-set(public))}")
    return files


RUNTIME = ("compute_access.py","engine_start.py","runtime_backend.py")


def tree(path):
    result = {}
    for item in path.rglob("*"):
        require(not item.is_symlink() and not (
            getattr(item.lstat(), "st_file_attributes", 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT
        ), "Redirected item in build directory")
        if item.is_file():
            result[item.relative_to(path).as_posix()] = sha(item)
    return result


def markdown_links(data, origin, dest, mapping):
    """Keep relative documentation links usable in the repository AND at runtime."""
    def rewrite(match):
        text, sep, anchor = match[1].partition("#")
        if not text or ":" in text or text.startswith("/"):
            return match[0]
        target = posixpath.normpath(posixpath.join(posixpath.dirname(origin), text))
        mapped = mapping.get(target)
        if mapped is None:
            # Directories such as licenses/ and docs/ retain their root names.
            mapped = target
        return "]("+posixpath.relpath(mapped, posixpath.dirname(dest) or ".")+sep+anchor+")"
    return re.sub(r"\]\(([^)\s]+)\)",rewrite,data.decode("utf8")).encode("utf8")


def stage(out):
    files = inventory()
    root = child(out, "source/Studio")
    receipt = child(out, "verify/source.json")
    old = read_json(receipt) if receipt.exists() else {}
    contents = {d: (ROOT/n).read_bytes() for d,n in files.items()}
    reverse = {v:k for k,v in files.items()}
    for dest, src in files.items():
        if dest.endswith(".md"):
            contents[dest] = markdown_links(contents[dest],src,dest,reverse)
    hashes = {d:digest(v) for d,v in contents.items()}
    if root.exists():
        current = tree(root)
        # Do not erase work done inadvertently in a generated directory.
        for k, v in current.items():
            require(k in hashes and (v == hashes[k] or v == old.get(k)),
                    f"Unexpected or edited output: {k}. Save it and use a new LATTICEMC_OUT.")
    for key, data in contents.items():
        write(child(root, key), data)
    if os.name != "nt":
        for p in root.rglob("*.sh"):
            p.chmod(p.stat().st_mode | stat.S_IXUSR)
    require(tree(root) == hashes, "Source compatibility tree mismatch")
    record(receipt, hashes)
    print(f"Source: {len(files)} files -> {root}", flush=True)
    return root


def check_native_paths(name, data):
    """Enforce the same path policy when sealing and when building from a pinned archive."""
    require(not any(item in data for item in (b"/home/", b"/Users/", b"\\Users\\",
                                             b"/root/.config/", b"/mnt/", b"G4LatticeGPU")),
            f"Local path embedded in engine file: {name}")
    if name.endswith((".json", ".hh")):
        require(b"/tmp/" not in data, f"Local build path in metadata: {name}")


def release_notice(name):
    template = child(PACK/"desktop", name+".in").read_text("utf8")
    require(template.count("@RELEASE@") == 1, f"Invalid version marker in {name}")
    if name == "NOTICE.md":
        require(template.count("@COMMON_NOTICE@") == 1, "Missing common notice")
        template = template.replace("@COMMON_NOTICE@", child(ROOT, "NOTICE.md").read_text("utf8").rstrip())
    return template.replace("@RELEASE@", WINDOWS["version"])


def profile(source, target):
    """Assemble the desktop variant. No source edits, network or user data."""
    dev = read_json(PACK/"source-map.json")
    names = read_json(PACK/"desktop-files.json")
    require(set(names) <= dev.keys() and len(set(names)) == len(names),
            "Desktop inventory must select unique source files")
    compiled = read_json(PACK/"compiled.lock.json")
    require({k for k in dev if k.startswith("src/")} == {k for k in compiled if k.startswith("src/")},
            "Native source list changed. Rebuild the engine and refresh the compiled inventory.")
    for k,h in compiled.items():
        require(k in dev and sha(child(source,k)) == h,
                f"Native input changed ({k}). Rebuild and verify the engine before desktop packaging.")
    require(not target.exists(), f"Refusing to build over {target}")
    for name in names:
        write(child(target,name),child(source,name).read_bytes())
    # These transparent unified diffs preserve the validated source and RC3
    # behaviours. Conflicts are fatal, never fall back to an earlier build.
    variant = PACK/"desktop"
    git = shutil.which("git")
    require(git, "Git is required to apply local desktop profile patches")
    env = {k:v for k,v in os.environ.items() if not k.startswith("GIT_")}
    env.update(GIT_CONFIG_NOSYSTEM="1",GIT_CONFIG_GLOBAL=os.devnull,
               GIT_CEILING_DIRECTORIES=str(target.parent))
    patches = [variant/(k+".patch") for k in ("compute","distribution","clinical-templates")]
    for patch in patches:
        require(patch.resolve()==patch, "Redirected desktop patch")
        args = [git,"-c","core.autocrlf=false","apply","--no-index","--whitespace=nowarn"]
        subprocess.run(args+["--check",str(patch)], cwd=target, env=env, check=True)
        subprocess.run(args+[str(patch)], cwd=target, env=env, check=True)
    write(target/"NOTICE.md", release_notice("NOTICE.md"))
    for key in RUNTIME:
        write(target/key, child(ROOT, "backend/runtime/"+key).read_bytes())
    write(target/"compiled_inputs.py", "# Pinned source digests. Compilation takes place before packaging.\nHASHES="
          +repr(dict(sorted(compiled.items())))+"\n")
    catalog = read_json(PACK/"engine.lock.json")
    catalog["source"] = {k:sha(child(target,k)) for k in catalog["source"]}
    body = (json.dumps(catalog, indent=1, sort_keys=True)+"\n").encode()
    write(target/"engine_manifest.json", body)
    write(target/"engine_identity.py", "CATALOG_SHA = "+repr(digest(body))+"\n")
    result = tree(target)
    require(set(result) == set(names) | set(RUNTIME) |
            {"compiled_inputs.py","engine_identity.py","engine_manifest.json"},
            "Desktop profile changed inventory")
    for p in target.rglob("*.py"):
        compile(p.read_bytes(), p.name, "exec")
    return result
