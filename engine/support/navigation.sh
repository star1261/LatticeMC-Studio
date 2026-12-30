#!/usr/bin/env bash
# Launch from either Studio copy. All paths are passed as separate arguments.
set -eo pipefail
umask 077
ulimit -c 0
src=$(cd -- "$(dirname -- "$0")/.." && pwd -P)
requested_runtime="${LATTICE_RUNTIME:-$(dirname -- "$(dirname -- "$src")")/LatticeGPURuntime}"
config="$HOME/.config/latticegpu/studio.sh"
if [[ ! -r "$config" ]]; then config="$HOME/.config/latticegpu/0.3.sh"; fi
if [[ -r "$config" ]]; then
    source "$config"
fi
if [[ -n "$requested_runtime" ]]; then
    export LATTICE_RUNTIME="$requested_runtime"
fi
unset PYTHONPATH PYTHONHOME LD_PRELOAD LD_AUDIT
export G4LAB Geant4_DIR CELERPREFIX LATTICE_RUNTIME PYTHONUTF8=1 PYTHONDONTWRITEBYTECODE=1
exec python3 -B -S -X utf8 -u "$src/support/navigation.py" "$@"
