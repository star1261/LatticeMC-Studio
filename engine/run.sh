#!/usr/bin/env bash
# Run from any directory. Configuration is a trusted local shell file.
set -eo pipefail
umask 077
ulimit -c 0
src=$(cd -- "$(dirname -- "$0")" && pwd -P)
case "${1:-}" in
  --doctor|--build|--build-media|--rt-water-check) [[ $# == 1 ]] || { echo 'ERROR 此选项不接受其他参数。'; exit 2; } ;;
  --rt-water|--job|--influence|--session|--session-cache-verify|--session-cache-reuse|--session-history|--session-pool|--session-positron|--session-fixed|--session-combined|--session-walk|--session-major|--session-fast|--session-fast-walk|--session-fast-major|--session-fast-hybrid|--session-fast-grouped)
    [[ $# == 2 && -n "$2" ]] || { echo 'ERROR 请指定已有任务目录。'; exit 2; } ;;
  *) echo 'ERROR 请选择 --doctor、--build 或 --job 任务目录。'; exit 2 ;;
esac
# A managed source installation has its own Geant4 tree. Do not read old
# user shell configuration or carry over an unrelated Celeritas search path.
if [[ -n "${LATTICE_RUNTIME:-}" && -f "$LATTICE_RUNTIME/../.latticemc-source" ]]; then
  prefix=$(cd -- "$LATTICE_RUNTIME/.." && pwd -P)
  [[ "$LATTICE_RUNTIME" == "$prefix/runtime" && -f "$LATTICE_RUNTIME/fresh-v1/ready.json" ]] ||
    { echo 'ERROR 源码构建尚未完成，请重新运行 studio.py bootstrap。'; exit 2; }
  export G4PREFIX="$prefix/geant4" Geant4_DIR="$prefix/geant4/lib/cmake/Geant4"
  export CUDA_HOME=/usr/local/cuda-12.9 GEANT4_DATA_DIR="$prefix/data"
  export PATH="$G4PREFIX/bin:$CUDA_HOME/bin:/usr/lib/wsl/lib:/usr/local/bin:/usr/bin:/bin"
  export LD_LIBRARY_PATH="$G4PREFIX/lib:$CUDA_HOME/lib64:/usr/lib/wsl/lib"
  export TMPDIR="$prefix/tmp" TMP="$prefix/tmp" TEMP="$prefix/tmp"
  while read -r dataset key folder; do
    [[ "$key" =~ ^G4[A-Z0-9_]+$ && "$folder" == "$GEANT4_DATA_DIR/"* ]] ||
      { echo 'ERROR Geant4 数据路径不符。'; exit 2; }
    export "$key=$folder"
  done < <(geant4-config --datasets)
else
  config="${HOME}/.config/latticegpu/studio.sh"
  if [[ ! -r "$config" ]]; then config="${HOME}/.config/latticegpu/0.3.sh"; fi
  if [[ -r "$config" ]]; then
    trap 'echo "ERROR 加载 WSL 环境失败，请检查本机 ~/.config/latticegpu 下的配置。"' ERR
    source "$config"
    trap - ERR
  fi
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
exec python3 -B -S -X utf8 -u "$src/transport.py" "$@"
