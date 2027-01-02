#!/usr/bin/env bash
# One entry for the classical study. No files are modified in the checkout.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 LC_ALL=C
unset PYTHONOPTIMIZE
src=$(cd "$(dirname "$0")" && pwd -P)
mode=${1:-check}
case "$mode" in check|full|long|ring4) ;; *) echo 'Use check, full, long or ring4' >&2; exit 2 ;; esac
if (( $# > 2 )); then exit 2; fi
if [[ -n ${2:-} ]]; then
    out=$(realpath -m -- "$2")
    case "$out/" in "$src/"*) echo 'Choose an output path outside the sources.' >&2; exit 2 ;; esac
    mkdir -- "$out"
else
    out=$(mktemp -d)
fi
echo "Mode $mode, output $out"
cd "$src"
sha256sum --quiet -c SHA256SUMS
python3 verify_sources.py
case "$mode" in
    long) bash long/replay.sh "$out/series"; exit ;;
    ring4) bash third/replay.sh ring4; FOURTH_DIRECT4=1 bash fourth/replay.sh full "$out/fourth"; exit ;;
esac
python3 tables.py "$out"
python3 detector/test.py | tee "$out/detector.log"
bash second/replay.sh "$mode" "$out/second"
bash third/replay.sh "$mode"
bash fourth/replay.sh "$mode" "$out/fourth"
if [[ $mode == full ]]; then
    (cd "$out/fourth" && sha256sum --quiet -c "$src/fourth/WORDS.sha256")
    cp -R ../R130_ZERO_906_20270101 "$out/zero"
    bash "$out/zero/rebuild.sh"
    python3 zero_cross.py "$out/zero/Zero906/results/words.csv" | tee "$out/zero_cross.log"
    bash sectors/replay.sh "$out/strata"
    bash n2/replay.sh "$out/n2"
    bash detector/calibration/replay.sh "$out/calibration"
fi
echo "Classical 906 $mode passed."
