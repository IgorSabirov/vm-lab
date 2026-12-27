#!/usr/bin/env bash
# Linux, Python 3.12, GCC/G++, make, curl, unzip. Use an empty destination.
set -euo pipefail
base=$(cd "$(dirname "$0")" && pwd)
dest=$(realpath -m "$1")
mkdir "$dest"
cd "$dest"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export OUT="$dest/runs"
mkdir "$OUT"
python3.12 "$base/check_manifest.py" verify "$base"
python3.12 "$base/inputs/arrighi_open_escape.py" --reference "$base/inputs/arrighi_radiation.py" > "$OUT/cuts.json"
cmp "$OUT/cuts.json" "$base/inputs/arrighi_open_escape_results.json"
curl -fsSL --retry 3 https://codeload.github.com/lesgourg/class_public/tar.gz/refs/tags/v3.3.4 -o class.tar.gz
echo "35f2599f0eaa680d2f8198ddb7f70099df7c00a6c04f239c142cd8f3c420545c  class.tar.gz" | sha256sum -c -
python3.12 "$base/code/verify_class.py" class.tar.gz "$base/inputs/class_tree.json"
tar -xzf class.tar.gz
make -C class_public-3.3.4 -j2 class > make.log 2>&1
export CLASS="$PWD/class_public-3.3.4/class"
bash "$base/bbn/reproduce.sh" "$dest/bbn"
(
  cd "$dest/bbn"
  export PYTHONPATH="$PWD:$PWD/LINX-bfba07c77a5fcba1cc772d42f2d9e9be8a542df8:$PWD/primat-6f7e5680614fb119d65a6c9c65a292240b27c61e"
  export JAX_COMPILATION_CACHE_DIR="$PWD/cache"
  venv/bin/python "$base/code/plasma.py" "$PWD/validation/check_thermal.py" "$OUT/plasma.npz" > "$OUT/plasma.log"
  venv/bin/python "$base/code/scan.py" "$OUT/plasma.npz" "$OUT/scan" > "$OUT/scan.log"
)
python3.12 -m venv "$dest/like-env"
source "$dest/like-env/bin/activate"
python -m pip install -r "$base/likelihood/requirements.txt" >pip.log 2>&1
bash "$base/likelihood/fetch.sh" "$dest/vendor"
source "$base/likelihood/env.sh" "$dest/vendor"
export PROF="$base/inputs/cmb_sixfit/results/profile_minima.csv"
python "$base/likelihood/orig/verify_saved.py" --planck "$PLANCK/data" --lowe "$LOWE"
python "$base/code/replay.py" "$CLASS" "$PROF" "$OUT/replay" --workers 2 > "$OUT/replay.log"
python "$base/likelihood/evaluate.py" "$OUT/replay" "$PROF" "$OUT/likelihood" > "$OUT/like.log"
python "$base/code/conditional.py" "$OUT/likelihood" >> "$OUT/like.log"
bash "$base/code/grid.sh" > "$OUT/grid.log" 2>&1
bash "$base/code/fixed.sh" "$dest/bbn/results" > "$OUT/fixed.log" 2>&1
python "$base/code/response.py" "$dest/bbn/results" "$CLASS" "$OUT/response" > "$OUT/response.log"
python "$base/code/amplitudes.py" "$dest/bbn/results" "$CLASS" "$PLANCK" "$OUT/amplitudes" > "$OUT/amplitudes.log" 2>&1
python "$base/code/check.py" "$dest"
