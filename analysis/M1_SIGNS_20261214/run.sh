#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
root="$(cd "$(dirname "$0")" && pwd)"
dest="$(realpath -m "$1")"
if [ -e "$dest" ]; then echo "Use an unused path as the first argument" >&2; exit 2; fi
mkdir -p "$dest"
cd "$root"
sha256sum -c freeze/FORECAST.sha256
sha256sum -c freeze/EXTRA.sha256
sha256sum -c freeze/MAJORITY.sha256
cp -r *.py input analyze.sh "$dest/"
cd "$dest"
mkdir -p log
if [ "$(printenv REBUILD || true)" = 1 ]; then
  python3 -m zipfile -e "$root/previous/M1_phase_test.zip" original
  (cd original && python3 check_manifest.py verify . && ORIGINAL=1 bash reproduce.sh ../again) > log/rebuild.log 2>&1
  for f in loaded.npy moments.npy plane.npz;do cmp "again/model7/out/$f" "again/old/out/$f";done
  cmp input/all7.npz again/results/all7.npz
  cp again/results/all7.npz input/
  cp extra_channel.py refine_channel.py local_channel.py again/model7/
  (cd again/model7; python3 extra_channel.py; python3 refine_channel.py; python3 local_channel.py; cp extra128.npz uniform.npz local.npz ../../input/) >log/additional.log
fi
cp "$root"/visualize.py "$root"/viewer.html.in .
bash analyze.sh
python3 compare.py "$root" >comparison.csv

