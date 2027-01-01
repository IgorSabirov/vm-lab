#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
dest=${1:-$(mktemp -d)}
mkdir -p "$dest"
dest=$(cd "$dest" && pwd)
test -z "$(ls -A "$dest")" || { echo 'Use an empty output directory outside the package.';exit 2; }
echo "Output: $dest"
exec > >(tee "$dest/session.log") 2>&1
trap 'echo "exit=$? seconds=$SECONDS"' EXIT
if [ -f SHA256SUMS.json ];then python3 check_manifest.py verify .;fi
for t in independent probe extension certificates;do
    echo "$t"; python3 -B code/$t.py "$dest/$t";diff -qr "runs/$t" "$dest/$t"
done
echo 'Independent tables matched.'
if [ "${2:-}" = --data ];then exit 0;fi
for name in ADD_Hexagram ADD_C3 ADD_6plus1 M1_R130 M1_Rhythm ADD_Common ADD_Nash;do
    python3 -B code/launch.py "$name" "$dest/author"
    diff -qr --exclude=launch.log --exclude=job.json "runs/author/$name" "$dest/author/$name"
done
bash code/cross.sh "$dest/cross"
bash ringcheck/rerun.sh "$dest/ring"
(cd ghphase; bash verify.sh; bash symmetry.sh)
bash ghpack/reproduce.sh "$dest/mechanics"
echo "Replay complete."
