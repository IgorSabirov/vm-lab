#!/usr/bin/env bash
set -euo pipefail
D="$(cd "$(dirname "$0")" && pwd)"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export WORKERS="${WORKERS:-4}"
case "${1:-check}" in
  check)
    cd "$D"
    export S2OUT="$D"
    sha256sum --quiet -c SHA256SUMS
    python3 area.py
    python3 validate_raw.py
    python3 audit.py
    python3 check_dry.py
    python3 check_history.py
    python3 check_energy.py
    python3 check_counter.py
    exit 0 ;;
  full|observe) ;;
  *) echo "bash replay.sh check | full|observe PARENT OUT"; exit 2 ;;
esac
P="$(cd "${2:?freshly unpacked Druse_Relay_906 directory}" && pwd)"
mkdir "${3:?new output directory}"
export S2OUT="$(cd "$3" && pwd)"
cd "$P"
sha256sum --quiet -c SHA256SUMS
bash replay.sh build
cd contact
export PYTHONPATH="$PWD"
if [ "$1" = full ]; then
  python3 "$D/run.py"
  python3 "$D/dry.py"
  python3 "$D/history.py"
  python3 "$D/balance.py"
  python3 "$D/counter.py"
else
  python3 "$D/run.py" prep
  ln -s "$D/state" "$S2OUT/state"
  ln -s "$D/dry" "$S2OUT/dry"
  ln -s "$D/history" "$S2OUT/history"
  cp "$D/results/history.csv" "$S2OUT/results/"
  cp "$D/results/energy.csv" "$D/results/energy_path.csv" "$S2OUT/results/"
  python3 "$D/dry.py" --measure
  ln -s "$D/counter" "$S2OUT/counter"
  python3 "$D/counter.py" --measure
fi
python3 "$D/baseline.py"
python3 "$D/trace.py"
python3 "$D/observe.py"
python3 "$D/stats.py"
python3 "$D/validate_raw.py"
python3 "$D/audit.py"
python3 "$D/check_dry.py"
python3 "$D/check_history.py"
python3 "$D/check_energy.py"
python3 "$D/check_counter.py"
