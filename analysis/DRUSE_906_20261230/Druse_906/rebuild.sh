#!/usr/bin/env bash
# Run from this directory, with requirements.txt installed.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 UCX_TLS=self HWLOC_COMPONENTS=-linux,stop HWLOC_SYNTHETIC="core:1 pu:1"
export PYTHONDONTWRITEBYTECODE=1
if [[ -n "${VIRTUAL_ENV:-}" ]]; then
  export LD_LIBRARY_PATH="$VIRTUAL_ENV/lib:$(python3 -c 'import sysconfig;print(sysconfig.get_paths()["purelib"])')/lammps:${LD_LIBRARY_PATH:-}"
fi
case "${1:-all}" in
  tables) python3 tables.py ;;
  smoke) python3 tables.py; python3 code/smoke.py ;;
  pilots) bash pilots.sh ;;
  analyze) bash reproduce.sh analyze; python3 tables.py; python3 check.py ;;
  all)
    bash reproduce.sh simulate
    python3 check.py
    python3 tables.py
    bash pilots.sh
    ;;
  *) echo "Expected all, tables, smoke, pilots or analyze" >&2; exit 2 ;;
esac
