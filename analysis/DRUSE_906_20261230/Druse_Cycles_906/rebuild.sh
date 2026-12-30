#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 UCX_TLS=self HWLOC_COMPONENTS=-linux,stop HWLOC_SYNTHETIC="core:1 pu:1"
if [[ -n "${VIRTUAL_ENV:-}" ]]; then
  export LD_LIBRARY_PATH="$VIRTUAL_ENV/lib:$(python3 -c 'import sysconfig; print(sysconfig.get_paths()["purelib"])')/lammps:${LD_LIBRARY_PATH:-}"
fi
sha256sum --quiet --check PLAN.sha256
case "${1:-all}" in
  tables|check) python3 code/check_summary.py; exit ;;
  smoke)
    python3 code/inputs.py "${DRUSE_SOURCE:-../Druse_906}"
    python3 code/run.py one 0p
    python3 code/run.py one 0p0
    python3 code/probe.py 0p
    python3 code/check_sample.py
    exit ;;
  all) source_dir="${DRUSE_SOURCE:-../Druse_906}" ;;
  *) source_dir=$1 ;;
esac
python3 code/inputs.py "$source_dir"
bash replay.sh run
python3 code/check_summary.py
