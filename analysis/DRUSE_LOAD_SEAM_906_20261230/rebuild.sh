#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export UCX_TLS=self HWLOC_COMPONENTS=-linux,stop HWLOC_SYNTHETIC="core:1 pu:1"
export PYTHONDONTWRITEBYTECODE=1 JOBS="${JOBS:-4}"
unset PYTHONOPTIMIZE
[[ "$JOBS" =~ ^[1-9][0-9]*$ ]] || { echo "JOBS must be a positive integer" >&2; exit 2; }
case "${1:-check}" in
  load|stop|calibrate)
    export LD_LIBRARY_PATH="$(python3 -c 'import sys,sysconfig;print(sys.prefix+"/lib:"+sysconfig.get_paths()["purelib"]+"/lammps")'):${LD_LIBRARY_PATH:-}"
    ;;
esac
if grep -qw avx512f /proc/cpuinfo; then
  export OPENBLAS_CORETYPE=SkylakeX
else
  unset OPENBLAS_CORETYPE
fi
exec python3 -u rebuild.py "$@"
