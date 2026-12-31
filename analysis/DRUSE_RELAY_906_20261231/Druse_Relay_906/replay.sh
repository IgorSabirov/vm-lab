#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export WORKERS="${WORKERS:-2}"
case "${1:-full}" in
  check) sha256sum -c --quiet SHA256SUMS; python3 verify.py; (cd renewal; python3 verify.py); (cd genealogy; python3 verify.py); (cd seam; python3 check.py); exit 0;;
  full|build) ;;
  *) echo "bash replay.sh [check|build|full]";exit 2;;
esac
function build_lj(){
   sh contact/LJfast/build.sh
   (cd seam; g++ -std=c++17 -O3 -march=native -ffp-contract=off -fno-math-errno -shared -fPIC md.cpp -o lj_core.so)
}
build_lj
[[ "${1:-full}" == build ]] && exit 0
bash renewal/replay.sh
(cd routes; python3 analyze.py)
bash genealogy/replay.sh
bash seam/replay.sh --growth
build_lj
(
cd contact
python3 experiment.py prep
python3 larger.py prep
python3 experiment.py base "$WORKERS"
python3 larger.py large "$WORKERS"
python3 larger.py largeH "$WORKERS"
python3 stack.py base large
python3 five.py large largeH
python3 lab.py large largeH
python3 final.py
for s in base large; do python3 contrast.py "$s" > "results/analysis_$s.txt"; done
)
(
cd cavity
for m in fill local gas switch common two; do python3 "$m.py"; done
python3 certify.py
python3 certify.py full
for m in refine peel split flip; do python3 "$m.py"; done
python3 triangles.py > out/triangles.txt
python3 newset.py
python3 validation.py
python3 field.py > out/field.txt
python3 fatigue.py > out/fatigue.log
python3 metrics.py > out/metrics.txt
python3 metrics.py two > out/two_metrics.txt
)
(cd blind; python3 verify.py)
(cd ablate; python3 ablate.py; python3 extra.py run; python3 extra.py collect; python3 recover.py)
python3 verify.py
python3 report.py
