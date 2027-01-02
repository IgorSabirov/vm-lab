#!/usr/bin/env bash
# bash replay.sh [check|full] [NEW_DIR]
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
unset PYTHONOPTIMIZE
src="$(cd "$(dirname "$0")" && pwd -P)"
mode=${1:-check}
case "$mode" in check|full) ;; *) echo 'Usage: bash replay.sh [check|full] [NEW_DIR]' >&2; exit 2 ;; esac
if (( $# > 2 )); then echo 'Too many arguments' >&2; exit 2; fi
if [[ -n ${2:-} ]]; then
    work=$(realpath -m -- "$2")
    case "$work/" in "$src/"*) echo 'Choose a new directory outside the sources.' >&2; exit 2 ;; esac
    mkdir -- "$work"
else
    work=$(mktemp -d)
    trap 'rm -rf -- "$work"' EXIT
fi
echo "Fourth increment, $mode in $work"
cd "$work"
if [[ $mode == check ]]; then
    cp "$src"/{full[GS]*.log,margin*.log,direct.log,third.log} .
else
    g++ -std=c++17 -O3 -DSCALAR "$src/direct.cpp" -o direct
    g++ -std=c++17 -O3 "$src/fourth.cpp" -o solve
    g++ -std=c++17 -O3 "$src/seam_brute.cpp" -o seam
    ./direct > direct.log
    cmp direct.log "$src/direct.log"
    echo 'Direct sums for n=2,3 agree'
    python3 -B "$src/third.py" > third.log
    cmp third.log "$src/third.log"
    echo 'Third increment agrees'
    replay_ray() {
        local law=$1 sign=$2 name
        name="$law$sign"
        echo "Rebuilding $name"
        python3 -B "$src/form.py" "$law" "$sign" > "words$name.txt"
        ./solve "$law" "$sign" 2 < "words$name.txt" > "full$name.log"
        cmp "full$name.log" "$src/full$name.log"
        ./seam "$law" "$sign" 14 < "words$name.txt" > "seam$name.log"
        awk '$1>=14' "full$name.log" > "large$name.log"
        awk '$1>=14' "seam$name.log" | cmp "large$name.log" -
        python3 -B "$src/marginal.py" "$law" "$sign" "words$name.txt" > "margin$name.log"
        cmp "margin$name.log" "$src/margin$name.log"
        echo "Rebuilt $name"
    }
    jobs=${FOURTH_JOBS:-1}
    case "$jobs" in 1|2|3|4) ;; *) echo 'FOURTH_JOBS must be 1..4' >&2; exit 2 ;; esac
    workers=()
    wait_rays() {
        local pid failures=0
        for pid in "${workers[@]}"; do wait "$pid" || failures=1; done
        workers=()
        return "$failures"
    }
    for law in G S; do
        for sign in 1 -1; do
            replay_ray "$law" "$sign" &
            workers+=("$!")
            if (( ${#workers[@]} >= jobs )); then wait_rays; fi
        done
    done
    wait_rays
    if [[ ${FOURTH_DIRECT4:-0} == 1 ]]; then
        g++ -O3 -fopenmp -std=c++17 "$src/direct4.cc" -o direct4
        OMP_NUM_THREADS=${OMP_NUM_THREADS:-3} ./direct4 > direct4.log
        cmp direct4.log "$src/direct4.log"
    fi
fi
python3 -B "$src/combine.py" direct.log > full.log
cmp full.log "$src/full.log"
if [[ ! -f direct4.log ]]; then cp "$src/direct4.log" .; fi
python3 -B "$src/summarize.py" > counts.csv
cmp counts.csv "$src/counts.csv"
grep -E '^(gap |. -?1 stable from)' full.log
echo 'Fourth increment checks passed.'
