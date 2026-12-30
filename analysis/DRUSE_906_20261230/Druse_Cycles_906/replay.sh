#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 UCX_TLS=self HWLOC_COMPONENTS=-linux,stop HWLOC_SYNTHETIC="core:1 pu:1"
if [[ -n "${VIRTUAL_ENV:-}" ]]; then
  export LD_LIBRARY_PATH="$VIRTUAL_ENV/lib:$(python3 -c 'import sysconfig;print(sysconfig.get_paths()["purelib"])')/lammps:${LD_LIBRARY_PATH:-}"
fi
case "${1:-check}" in
check)
  sha256sum --quiet --check PLAN.sha256
  python3 code/check_summary.py
  if [[ ! -f reverse/0p/packet/end.npz || ! -f reverse/0m/packet/end.npz ]]; then
    printf '%s\n' 'Проверены опубликованные таблицы. Для проверки всех физических состояний запустите bash rebuild.sh.'
    exit 0
  fi
  python3 code/refine.py
  python3 code/audit.py --compare
  for root in 0p 0m; do python3 code/backward.py "$root" check; done
  python3 code/back_edges.py
  ;;
analyze)
  python3 code/measure.py
  python3 code/extra.py
  python3 code/paths.py
  python3 code/refine.py
  python3 code/audit.py --compare
  for root in 0p 0m; do python3 code/backward.py "$root" check; done
  python3 code/back_edges.py
  python3 code/report.py
  ;;
run)
  printf "%s\n" 0p 0m 1p 1m 2p 2m 3p 3m | xargs -n1 -P "${JOBS:-4}" python3 code/run.py
  find data -name run.npz -printf '%h\n' | cut -d/ -f2 | sort | xargs -n1 -P "${JOBS:-4}" python3 code/probe.py
  printf "%s\n" 2p 2p0 2p01 2p010 | xargs -n1 -P "${JOBS:-4}" python3 code/refine.py
  for root in 0p 0m; do python3 code/backward.py "$root" all; done
  bash replay.sh analyze
  ;;
*) exit 2;;
esac
