#!/usr/bin/env bash
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
mkdir "$1"
cd "$1"
cp -R "$src/original" .
cp "$src/"{sources.json,versions.txt,plasma.py,assemble.py,scale.py,validate_histories.py,independent.py,linx.files.jsonl,verify_linx.py,extras.py,knots.py,checks.py,plan.json} .
cp -r original/bbn_158kev/validation .
cp original/bbn_158kev/{run.py,collect.py} .
mkdir logs
python3.12 -m venv venv
export PATH="$PWD/venv/bin:$PATH"
python -m pip install -r versions.txt >logs/pip.log 2>&1
python - <<'PY'
import hashlib,json,subprocess
from pathlib import Path
for item in json.loads(Path('sources.json').read_text()):
    s=Path(item['file'])
    if item.get('external'):
        subprocess.run(['curl','-fsSL',item['url'],'-o',str(s)],check=True)
    if hashlib.sha256(s.read_bytes()).hexdigest()!=item['sha256']:
        raise SystemExit(f'Input hash mismatch: {s}')
    if item.get('external'):
        subprocess.run(['tar','-xzf',str(s)],check=True)
PY
python verify_linx.py LINX-* >logs/linx_blobs.log
export PYTHONPATH="$PWD/LINX-bfba07c77a5fcba1cc772d42f2d9e9be8a542df8:$PWD/primat-6f7e5680614fb119d65a6c9c65a292240b27c61e"
export JAX_COMPILATION_CACHE_DIR="$PWD/cache" OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python original/bbn_158kev/run.py --archive original/bbn_158kev/reference --bridge-dir original/bbn_158kev/reference --out results --case control pulse >logs/author.log 2>&1
python independent.py >logs/independent.log 2>&1
python independent.py --extra >logs/threshold.log 2>&1
mkdir archived
python original/cmb_sixfit/bbn.py original/bbn_158kev/histories archived/bbn.csv >logs/archived.log 2>&1
python validate_histories.py >logs/history_check.log
python validation/check_thermal.py >logs/thermal.log 2>&1
python plasma.py validation/check_thermal.py validation/plasma.npz >logs/plasma.log 2>&1
python knots.py >logs/knots.log 2>&1
for folder in results tabulated; do
  cases=(control_control pulse_A pulse_B)
  if [[ "$folder" = tabulated ]]; then cases+=(half_A half_B equal_B dust_A dust_B radiation_A radiation_B); fi
  for case in "${cases[@]}"; do
    flag=""
    if [[ "$case" = radiation_* ]]; then flag="--radiation-x"; fi
    python original/bbn_158kev/native_primat.py "$folder/$case.csv" "$folder/${case}_weak.csv" $flag >>logs/native.log 2>&1
  done
done
python assemble.py --all-tabulated >logs/collect_tabulated.log 2>&1
python assemble.py >logs/collect.log 2>&1
python checks.py --all-tabulated |tee logs/checks_tabulated.log
python checks.py |tee logs/checks.log
