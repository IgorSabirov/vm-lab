#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
python3 -E -B - <<'PY'
import hashlib
import zipfile
from pathlib import Path
for row in Path("SHA256SUMS").read_text().splitlines():
    expected, filename = row.split("  ", 1)
    if hashlib.sha256(Path(filename).read_bytes()).hexdigest() != expected:
        raise SystemExit("SHA-256 mismatch: " + filename)
with zipfile.ZipFile("Vlasov_ADD.zip") as z:
    names = [f.filename for f in z.infolist() if not f.is_dir()]
    if len(set(names)) != len(names) or len(names) != 37:
        raise SystemExit("Archive member mismatch")
    for name in names:
        if z.read(name) != (Path("vlasov") / name).read_bytes():
            raise SystemExit("Archive bytes mismatch: " + name)
print("PASS: SHA-256 and all 37 archived files")
PY
python3 -E -B vlasov/check_manifest.py verify vlasov
sh vlasov/reproduce.sh
out="$(mktemp -d)"
python3 -E -B control/Control_906.py Vlasov_ADD.zip > "$out/verification.txt"
diff -u control/verification.txt "$out/verification.txt"
python3 -E -B control/table.py > "$out/trajectories.csv"
diff -u control/trajectories.csv "$out/trajectories.csv"
cat "$out/verification.txt"
echo "PASS: control tables and trajectories. Output $out"
