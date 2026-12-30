#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 UCX_TLS=self HWLOC_COMPONENTS=-linux,stop HWLOC_SYNTHETIC="core:1 pu:1"
if [[ -n "${VIRTUAL_ENV:-}" ]]; then
  export LD_LIBRARY_PATH="$VIRTUAL_ENV/lib:$(python3 -c 'import sysconfig;print(sysconfig.get_paths()["purelib"])')/lammps:${LD_LIBRARY_PATH:-}"
fi
export PYTHONDONTWRITEBYTECODE=1
JOBS=${JOBS:-4}
case "${1:-check}" in
check)
  sha256sum --check --quiet SHA256SUMS
  python3 code/validate.py
  python3 code/echo.py check >/dev/null
  python3 code/returning.py check >/dev/null
  python3 code/check.py
  sha256sum --check --quiet SHA256SUMS
  ;;
analyze)
  mkdir -p tables analyzed cache_half
  find paths -type f -name '*.npz' -printf '%f\n' |cut -d. -f1 |sort |xargs -n1 -P "$JOBS" python3 code/episodes.py paths
  python3 code/episodes.py paths merge
  if [[ "${SIMULATE_REFINE:-0}" = 1 ]];then
    python3 code/refine.py |xargs -r -n1 -P "$JOBS" python3 code/refine.py
    python3 code/returning.py all
  fi
  find half -type f -name '*.npz' -printf '%f\n' |cut -d. -f1 |sort |xargs -n1 -P "$JOBS" python3 code/episodes.py half
  python3 code/episodes.py half merge
  mkdir -p cache_refine
  python3 code/refine.py |xargs -r -n1 -P "$JOBS" python3 code/episodes.py refine
  python3 code/refine.py merge
  python3 code/seam.py
  python3 code/meeting.py
  python3 code/both.py
  python3 code/validate.py
  python3 code/echo.py check >/dev/null
  python3 code/returning.py check >/dev/null
  python3 code/check.py
  python3 code/view.py
  ;;
run)
  mkdir -p paths half tables echo
  python3 code/observe.py |xargs -n1 -P "$JOBS" python3 code/observe.py
  printf '%s\n' {free,box}_3m000_{p,m} |xargs -I{} -P "$JOBS" python3 code/observe.py {} half
  python3 code/boundary.py |xargs -r -n1 -P "$JOBS" python3 code/boundary.py
  python3 code/echo.py all
  SIMULATE_REFINE=1 bash replay.sh analyze
  ;;
*) exit 2;;
esac
