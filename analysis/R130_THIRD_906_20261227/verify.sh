#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
python3 -E -B - <<'PY'
from pathlib import Path
from hashlib import sha256
from zipfile import ZipFile
expected={}
for row in Path("SHA256SUMS").read_text().splitlines():
    digest,name=row.split("  ",1)
    if name in expected or sha256(Path(name).read_bytes()).hexdigest()!=digest:
        raise SystemExit("duplicate or wrong SHA-256: "+name)
    expected[name]=digest
with ZipFile("Third_906.zip") as z:
    files=[x.filename for x in z.infolist() if not x.is_dir()]
    if len(files)!=46 or len(set(files))!=46 or set(files)!={s[6:] for s in expected if s.startswith("third/")}:
        raise SystemExit("archive inventory mismatch")
    for name in files:
        if z.read(name)!=(Path("third")/name).read_bytes():
            raise SystemExit("archive content mismatch: "+name)
print("PASS: SHA-256 of",len(expected),"files and all 46 original ZIP entries")
PY
sh third/check.sh
d="$(mktemp -d)"
python3 -E -B links/check.py > "$d/limit906.csv"
diff -u links/limit906.csv "$d/limit906.csv"
python3 -E -B third/native_a/exploratory/isolated.py > "$d/search.txt"
diff -u links/search.txt "$d/search.txt"
echo "PASS: two Limit906 events, source identities, isolated pair search. Output $d"
