#!/usr/bin/env bash
# Run from a clean checkout. Each job writes to exactly one package.
set -euo pipefail
cd "$(dirname "$0")"
root=$PWD
name=${1:?choose Lead_906, Trace_906, Origin_906 or Passage_906}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export UCX_TLS=self PYTHONDONTWRITEBYTECODE=1 JOBS="${JOBS:-3}"
unset PYTHONOPTIMIZE
if [[ -n ${VIRTUAL_ENV:-} ]]; then export LD_LIBRARY_PATH="$VIRTUAL_ENV/lib:${LD_LIBRARY_PATH:-}"; fi
python3 -B validate.py "$name"
cd "$name"
case "$name" in
  Lead_906)
    python3 -B freeze.py
    python3 -B -c 'from design import lock; lock()'
    python3 -B "$root/recover.py" "$name"
    python3 -B lag/replay.py lag/data
    python3 -B lag/summarize.py lag/data
    python3 -B proof/check.py
    python3 -B independent/audit.py
    bash run_md.sh
    python3 -B score.py
    python3 -B transfer.py
    python3 -B sensitivity.py
    python3 -B verify.py
    ;;
  Trace_906)
    python3 -B blind/reproduce.py
    bash trial.sh
    python3 -B assess.py
    ;;
  Origin_906)
    (cd free && sha256sum --check PLAN.sha256)
    (cd traces && sha256sum --check FIXED.sha256)
    (cd history && sha256sum --check TRANSFER.sha256)
    python3 -B "$root/recover.py" "$name"
    for rate in 512 1024 2048; do python3 -B free/bilateral.py "$rate"; done
    python3 -B contact/audit.py
    python3 -B history/direct.py
    python3 -B history/longest.py
    python3 -B history/transfer.py
    python3 -B history/selected.py
    bash legacy_control/reproduce.sh
    (cd persistence
     sha256sum --check --quiet sources.sha256
     python3 -B extend.py data
     python3 -B audit.py data data)
    bash persistence/reproduce.sh --cached
    python3 -B free/rings.py
    python3 -B free/summarize.py
    python3 -B history/twins.py
    python3 -B "$root/recover.py" verify-origin
    ;;
  Passage_906)
    for file in PLAN COLD LINEAR SCALE; do sha256sum --check "$file.sha256"; done
    grep -v '  forecast.csv$' FORECAST.sha256 | sha256sum --check -
    python3 -B probe.py
    python3 -B ordered.py
    python3 -B independent/audit.py
    python3 -B cold.py
    python3 -B linear.py
    python3 -B validation.py predict
    python3 -B "$root/validate.py" "$name" --file forecast.csv
    python3 -B validation.py run
    python3 -B validation.py compare
    python3 -B scale.py
    python3 -B summarize.py
    ;;
esac
python3 -B "$root/validate.py" "$name" --complete
