#!/usr/bin/env bash
# Run from any directory. Configuration is a trusted local shell file.
set -eo pipefail
umask 077
ulimit -c 0
src=$(cd -- "$(dirname -- "$0")/.." && pwd -P)
config="${HOME}/.config/latticegpu/studio.sh"
if [[ ! -r "$config" ]]; then config="${HOME}/.config/latticegpu/0.3.sh"; fi
if [[ -r "$config" ]]; then
  trap 'echo "ERROR 加载 WSL 环境失败，请检查本机 ~/.config/latticegpu 下的配置。"' ERR
  source "$config"
  trap - ERR
fi
set -euo pipefail
export LATTICE_RUNTIME="${LATTICE_RUNTIME:-$(dirname -- "$(dirname -- "$src")")/LatticeGPURuntime}"
if [[ -f "$LATTICE_RUNTIME/fresh-v1/ready.json" ]]; then
  G4LAB="$LATTICE_RUNTIME"
  CELERPREFIX="$LATTICE_RUNTIME/fresh-v1/prefix"
fi
if [[ -z "${G4LAB:-}" || -z "${Geant4_DIR:-}" || -z "${CELERPREFIX:-}" ]]; then
  echo 'ERROR 未找到完整的 WSL 计算环境，请检查 ~/.config/latticegpu 下的配置和 LATTICE_RUNTIME。'
  exit 2
fi
if ! command -v python3 >/dev/null; then
  echo 'ERROR 未找到 WSL 端 Python 3。'
  exit 2
fi
unset PYTHONPATH PYTHONHOME LD_PRELOAD LD_AUDIT
export G4LAB Geant4_DIR CELERPREFIX PYTHONUTF8=1 PYTHONDONTWRITEBYTECODE=1
exec python3 -B -S -X utf8 -u "$src/tests/archive_flights.py"
