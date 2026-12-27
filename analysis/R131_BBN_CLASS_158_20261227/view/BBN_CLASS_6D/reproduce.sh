#!/usr/bin/env bash
# Linux x86_64, Python 3.12, g++, GNU Make, curl and unzip. New destination.
set -euo pipefail
root=$(cd "$(dirname "$0")" && pwd)
dest=$(realpath -m "$1")
mkdir "$dest"
cd "$dest"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3.12 "$root/env/check_manifest.py" verify "$root"
python3.12 "$root/src/inputcheck.py" >inputs.log
python3.12 -m venv ven
source ven/bin/activate
python -m pip install -r "$root/env/requirements.txt" >pip.log 2>&1
bash "$root/env/fetch.sh" "$dest/vendor"
source "$root/env/env.sh" "$dest/vendor"
export PYTHONPATH="$root/src:$PLANCK:$ACT"
export BBN="$root/data/bbn.csv"
curl -fsSL --retry 3 https://codeload.github.com/lesgourg/class_public/tar.gz/refs/tags/v3.3.4 -o class.tar.gz
echo "35f2599f0eaa680d2f8198ddb7f70099df7c00a6c04f239c142cd8f3c420545c  class.tar.gz" | sha256sum -c -
python "$root/env/verify_class.py" class.tar.gz "$root/env/class_tree.json"
tar -xzf class.tar.gz
make -C class_public-3.3.4 -j2 class >make.log 2>&1
export CLASS="$dest/class_public-3.3.4/class"
export FIT_OUT="$dest/out"
mkdir "$FIT_OUT"
workers=${WORKERS:-3}
python "$root/src/search.py" "$workers" |tee "$FIT_OUT/primary.log"
python "$root/src/secondary.py" "$workers" 1 |tee "$FIT_OUT/secondary.log"
python "$root/src/polish.py" "$workers" |tee "$FIT_OUT/polish.log"
python "$root/src/summary.py" "$FIT_OUT/summary" |tee "$FIT_OUT/summary.log"
python "$root/src/direct.py" "$FIT_OUT" "$FIT_OUT/direct.csv" |tee "$FIT_OUT/direct.log"
bash "$root/linx/reproduce.sh" "$dest/bbn" "$FIT_OUT"
python "$root/src/follow.py" |tee "$FIT_OUT/followup.log"
if [ -f "$FIT_OUT/followup/test.csv" ]; then
    python "$root/src/direct.py" "$FIT_OUT/followup" "$FIT_OUT/followup/check.csv" |tee "$FIT_OUT/followup/check.log"
fi
python "$root/src/verify.py" "$FIT_OUT" |tee "$FIT_OUT/verify.log"
