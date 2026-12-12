#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-7} PYTHONDONTWRITEBYTECODE=1
base=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
dst=$1
mkdir "$dst"
cp -R "$base/code" "$base/"*.sh "$base/M1_SELF_PREDICTION.md" "$base/PROTOCOL_DOP853.md" "$dst/"
cd "$dst"
mkdir data freeze results
sh build.sh
python3 code/simulate.py train
python3 code/learner.py
python3 code/stream.py
sha256sum code/active.cpp code/learner.py code/simulate.py code/step.cpp build.sh data/*.npz freeze/rules.json freeze/*csv M1_SELF_PREDICTION.md code/stream.py freeze/sums.npz > freeze/locked.sha256
python3 code/simulate.py test
python3 code/score.py
sh adaptive.sh
python3 code/adaptive.py fit
sha256sum code/adaptive.cpp code/adaptive.py code/active.cpp code/learner.py code/simulate.py PROTOCOL_DOP853.md refined/freeze/rules.json refined/freeze/B_learning.csv refined/data/near_fit_250.npz refined/data/near_select_250.npz refined/data/wide_fit_250.npz refined/data/wide_select_250.npz > refined/freeze/locked.sha256
python3 code/adaptive.py old
python3 code/adaptive.py new
python3 code/precise_scores.py
sh guarded.sh
python3 code/guarded_run.py
python3 code/analyze_guard.py
python3 code/extra.py
python3 code/compare.py "$base"
