#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
D="$(mktemp -d)"
echo "$D"
python3 -B check_manifest.py verify .
python3 -B native_a/audit.py --verify
python3 -B native_a/same.py "$D/same.csv"
diff -u native_a/same.csv "$D/same.csv"
python3 -B native_a/isolated.py "$D/isolated.csv"
diff -u native_a/isolated.csv "$D/isolated.csv"
python3 -B native_v/native_v.py "$D/sparse"
diff -r native_v/data "$D/sparse"
python3 -B native_v/branches.py "$D/rows"
diff -r native_v/data2 "$D/rows"
python3 -B native_v/two_rays.py "$D/rays"
diff -r native_v/data3 "$D/rays"
python3 -B native_v/check_frames.py
python3 -B - "$D" <<'PY'
import sys,zipfile
with zipfile.ZipFile(sys.argv[1]+'/reference.zip','w') as z:z.write('inputs/rule.py')
PY
python3 -E -B inputs/Control_906.py "$D/reference.zip" > "$D/qd.txt"
diff -u inputs/qd.txt "$D/qd.txt"
python3 -B binary/certify.py "$D/enumeration"
diff -r binary/data "$D/enumeration"
echo PASS
