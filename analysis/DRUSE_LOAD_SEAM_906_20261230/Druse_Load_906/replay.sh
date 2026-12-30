#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 UCX_TLS=self HWLOC_COMPONENTS=-linux,stop HWLOC_SYNTHETIC="core:1 pu:1"
if [[ -n "${VIRTUAL_ENV:-}" ]]; then
  export LD_LIBRARY_PATH="$VIRTUAL_ENV/lib:$(python3 -c 'import sysconfig;print(sysconfig.get_paths()["purelib"])')/lammps:${LD_LIBRARY_PATH:-}"
fi
export PYTHONDONTWRITEBYTECODE=1
JOBS=${JOBS:-4}
export JOBS
tags=(01_p_090 04_p_090 3m011_p_090 06_p_075 06_p_090)
extra=(3m011_p_090 06_p_075 06_p_090)
case "${1:-check}" in
check)
  sha256sum --quiet --check SHA256SUMS
  python3 code/flux.py verify
  for t in "${extra[@]}";do python3 code/flux.py verify "$t";done
  for t in "${tags[@]}";do
    python3 code/invert.py "$t" check >/dev/null
    python3 code/invert.py "$t" freecheck >/dev/null
    echo "$t inverse OK"
  done
  python3 code/contacts.py
  python3 code/check.py
  sha256sum --quiet --check SHA256SUMS
  ;;
analyze)
  python3 code/score.py
  python3 code/direction.py summary
  python3 code/pure.py summary
  python3 code/contacts.py
  python3 code/check.py
  python3 code/report.py
  ;;
run)
  if [[ -d cases || -d pilot || -d alternative ]]; then
    echo 'Для пересчёта нужна чистая копия по инструкции README.md.'
    exit 1
  fi
  mkdir -p pilot cases alternative tables frames
  for d in 0.45 0.60 0.75 0.90 1.05 1.20 1.35 1.50;do
    for a in 3m011 3m111 2p010 0m000 0m00;do echo "$a $d";done
  done | xargs -n2 -P "$JOBS" python3 code/pilot.py
  seq 0 23 | xargs -n1 -P "$JOBS" python3 code/assemble.py
  for s in p m;do for k in $(seq -w 0 23);do echo "${k}_${s}_090";done;done | xargs -n1 -P "$JOBS" python3 code/load.py
  python3 code/load.py choose 090
  python3 code/secondary.py | xargs -n2 -P "$JOBS" python3 code/secondary.py
  { printf '%s\n' w{0..7}; find starts -name '3*.npz' -printf '%f\n' | cut -d. -f1 | sort; } | xargs -n1 -P "$JOBS" python3 code/multigrain.py
  bash code/druse_check.sh
  python3 code/repeat.py | xargs -n1 -P "$JOBS" python3 code/repeat.py
  python3 code/direction.py | xargs -n1 -P "$JOBS" python3 code/direction.py
  python3 code/pure.py | xargs -n1 -P "$JOBS" python3 code/pure.py
  python3 code/flux.py
  for t in "${extra[@]}";do python3 code/flux.py one "$t";done
  printf '%s\n' "${tags[@]}" | xargs -P "$JOBS" -I{} python3 code/invert.py {} all
  bash replay.sh analyze
  ;;
*) exit 2;;
esac
