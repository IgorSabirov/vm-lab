#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
base=$PWD
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 UCX_TLS=self
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
cp -r . "$d/"
cd "$d"
python3 -B verify.py
python3 -B freeze.py
python3 -B -c 'from design import lock;lock()'
bash lag/reproduce.sh
python3 -B proof/check.py
python3 -B independent/audit.py
diff -r "$base/independent" independent
diff -r "$base/proof" proof
if [[ "${1:-cached}" == full ]]; then
    rm -r study
    bash run_md.sh
elif [[ "${1:-cached}" != cached ]];then
    echo 'Use cached or full'; exit 2
fi
python3 -B score.py
python3 -B transfer.py
if [[ "${1:-cached}" == full ]];then
    python3 -B sensitivity.py
fi
python3 -B verify.py
for d in 1024 2048; do
  for f in coverage.csv forecasts.csv paths.csv matched.csv pairs.csv pair_forecasts.csv visible.csv visible_counts.csv by_replacement.csv distribution.csv contrast.csv paired_coverage.csv;do
    cmp "$base/out/$d/$f" "out/$d/$f"
  done
done
echo 'Original and reproduced categorical results agree.'
