#!/usr/bin/env bash
set -euo pipefail
if [[ $# != 1 || -z "$1" ]]; then echo "Usage: bash n2/replay.sh NEW_DIR" >&2; exit 2; fi
src=$(cd "$(dirname "$0")" && pwd)
mkdir -- "$1"
cd -- "$1"
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
g++ -O3 -DSCALAR -std=c++17 "$src/scan.cpp" -o "$tmp/scan"
"$tmp/scan" > scan.csv
python3 -B "$src/growth.py" 1800 | tee growth.log
python3 -B "$src/direct.py" | tee direct.log
python3 -B "$src/bound.py" | tee bound.log
python3 -B - <<'PY'
import hashlib
from pathlib import Path
# Asymptote906, exact scan and two kinds of certificates.
for file,sha in [
    ('scan.csv','9adadcf672ba1a734b59642a4218c513712aa5f138e4c3aa59576042b1eb53e6'),
    ('cert.csv','a78d15d7b95519facba69dabda9574c65d474db5af39aa0cd56fc9b4af239f66'),
    ('periodic.csv','d5b8228659a9d82b84dacdffdc5fe1ee7f1358021c0b07b8c9c9728b9a477678'),
]:
    assert hashlib.sha256(Path(file).read_bytes()).hexdigest()==sha,file
print("n=2: all three certificate files match historical SHA-256.")
PY
