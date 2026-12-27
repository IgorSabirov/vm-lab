#!/bin/sh
set -eu
cd "$(dirname "$0")"
D="$(mktemp -d)"
echo "Output $D"
export PYTHONDONTWRITEBYTECODE=1
cp inputs/r130_reference.py "$D"
python3 "$D/r130_reference.py" > "$D/r130.log"
python3 - "$D" <<'PY'
import json,sys
def load(f):
    x=json.load(open(f))
    for k in ['elapsed_seconds','python']: x.pop(k)
    return x
assert load(sys.argv[1]+'/CHECKS.json')==load('runs/original/CHECKS.json')
PY
python3 code/test.py "$D/calculation" > "$D/calculation.log"
python3 code/bridge.py "$D/calculation" > "$D/bridge.log"
diff -r runs/calculation "$D/calculation"
diff runs/calculation.log "$D/calculation.log"
diff runs/bridge.log "$D/bridge.log"
cat "$D/calculation.log" "$D/bridge.log"
echo 'PASS'
