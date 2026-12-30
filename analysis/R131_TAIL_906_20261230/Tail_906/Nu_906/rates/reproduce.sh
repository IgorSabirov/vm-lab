#!/bin/sh
set -eu
cd "$(dirname "$0")"
root=$(pwd)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export JOBS=${JOBS:-2} HOT_JOBS=${HOT_JOBS:-2} PAIRED_JOBS=${PAIRED_JOBS:-2} KICK_WORKERS=${KICK_WORKERS:-3}
if test -f SHA256SUMS.json;then python3 -B check_manifest.py verify .; fi
python3 -B refcheck.py
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp -R ref paired ./*.py ./*.hpp "$tmp/"
mkdir "$tmp/results"
cd "$tmp/ref/echo/base"
sh build.sh
python3 -B ../../instrument.py
python3 -B ../../../build.py
python3 -B ../../../build.py radau
series(){
    for item in "$@";do
        echo "Running $item"
        python3 -B "../../../$item.py" || return 1
    done
}
if test "${SERIAL:-0}" = 1;then
    series kick kick_scale paired_replay paired_refine paired_check bridge compare clock after hot bands fine donor counter splice
else
    series kick kick_scale & a=$!
    series paired_replay paired_refine paired_check fine & b=$!
    series bridge compare after & c=$!
    series clock hot bands donor counter splice & d=$!
    status=0
    for task in "$a" "$b" "$c" "$d";do wait "$task" || status=1;done
    test "$status" = 0
fi
series join
cd "$tmp"
diff -rq "$root/results" results
echo "Identical results: $(find results -type f | wc -l)"
