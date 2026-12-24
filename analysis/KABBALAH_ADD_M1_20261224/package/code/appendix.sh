#!/usr/bin/env bash
set -euo pipefail
base=$(cd "$(dirname "$0")/.." && pwd)
out=$1;mkdir "$out";out=$(realpath "$out")
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 TMPDIR="$work"
for t in ADD_Six ADD_Expression ADD_SelfLink ADD_Participation ADD_Atlas;do
 (
    mkdir "$work/$t"
    cd "$work/$t";unzip -q "$base/inputs/$t.zip";if [ -d "$t" ];then cd "$t";fi
    date -u
    case "$t" in
       ADD_Six) bash reproduce.sh "$work/six";;
       ADD_Expression) bash reproduce.sh;;
       ADD_SelfLink) bash reproduce.sh "$work/selflink" short;;
       ADD_Participation) bash reproduce.sh --analysis;;
       ADD_Atlas) python3 src/check_manifest.py verify .;python3 verify_data.py;;
    esac
    echo "$t passed";date -u
 ) > "$out/$t.log" 2>&1
done
