"""Run the staged source engine through its existing Bash entry point."""
from __future__ import annotations

import os
from pathlib import Path, PureWindowsPath
import re
import subprocess

from .workspace import require


def _linux_path(value: str) -> str:
    """Map a local drive or keep an explicit WSL path. Never dereference job links."""
    require(value and not re.search(r"[\r\n\x00]", value), "Invalid path for WSL")
    if value.startswith("/") and not value.startswith("//"):
        return value
    path = PureWindowsPath(value)
    require(path.is_absolute() and re.fullmatch("[A-Za-z]:", path.drive),
            f"Expected an absolute local drive or WSL path: {value}")
    return "/mnt/" + path.drive[0].lower() + "/" + "/".join(path.parts[1:])


def distribution(value=None):
    name = value or os.environ.get("LATTICE_WSL") or "G4-Ubuntu"
    require(re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9._-]{0,127}", name), "请检查 WSL 发行版名称。")
    return name


def run(source: Path, args: list[str]) -> int:
    """Forward argv, standard streams and exit status, including session commands."""
    source = source.resolve(strict=True)
    require((source / "run.sh").is_file() and (source / "transport.py").is_file(),
            f"Incomplete Studio source directory: {source}")
    argv = list(args)
    # Every two-argument run.sh mode takes an existing job directory. Make a
    # relative path absolute before changing cwd. Keep empty arguments invalid.
    if len(argv) == 2 and argv[1]:
        if os.name == "nt" and argv[1].startswith("/"):
            argv[1] = _linux_path(argv[1])
        else:
            argv[1] = str(Path(argv[1]).absolute())
            if os.name == "nt":
                argv[1] = _linux_path(argv[1])

    command = ["bash", "run.sh", *argv]
    env = os.environ.copy()
    if os.name == "nt":
        wsl = Path(os.environ["SystemRoot"]) / "System32" / "wsl.exe"
        require(wsl.is_file(), "找不到 Windows 的 WSL 组件。")
        env["WSL_UTF8"] = "1"
        exports = [key + "=" + _linux_path(env[key])
                   for key in ("LATTICE_RUNTIME", "TMPDIR", "TMP", "TEMP") if env.get(key)]
        command = [str(wsl), "-d", distribution(), "-u", "root",
                   "--cd", _linux_path(str(source)), "--exec", "env", *exports, *command]
    return subprocess.run(command, cwd=source, env=env).returncode
