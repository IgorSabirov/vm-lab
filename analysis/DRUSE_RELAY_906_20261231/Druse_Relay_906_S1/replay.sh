#!/usr/bin/env bash
set -euo pipefail
D="$(cd "$(dirname "$0")" && pwd)"
P="$(cd "${1:?Provide a fresh unpacked Druse_Relay_906 path}" && pwd)"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd "$P"
bash replay.sh build
cd contact
export PYTHONPATH=.
python3 "$D/inputs.py"
python3 "$D/run.py" "${WORKERS:-4}"
python3 "$D/pair.py" large largeH S1
python3 "$D/release.py"
python3 "$D/decomposition.py"
python3 "$D/fixed.py" large largeH S1
python3 "$D/early.py" large largeH S1
cd "$D"
mkdir -p repeat
cd repeat
python3 "$D/stats.py" "$P/contact"
python3 "$D/pair_stats.py" "$P/contact"
python3 "$D/timing.py" "$P/contact"
python3 "$D/overlap.py" "$P/contact"
cp "$P"/contact/results/{release,paired_large,paired_largeH,paired_S1}.csv results/
python3 "$D/release_check.py"
