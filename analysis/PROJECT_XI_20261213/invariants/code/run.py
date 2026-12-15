"""Rebuild both calculations in fresh output directories, then check all rows."""
from collections import Counter
import csv
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time

root = Path(__file__).resolve().parents[1]
if not __debug__:
    raise SystemExit("Use standard Python without -O.")
for item in json.loads((root/"sources.json").read_text()):
    content = (root/item["path"]).read_bytes()
    assert len(content) == item["bytes"]
    assert hashlib.sha256(content).hexdigest() == item["sha256"]
dest = Path(sys.argv[1]).resolve()
dest.mkdir()
for name in ["from_table", "from_partitions"]:
    start = datetime.now(timezone.utc).isoformat()
    begin = time.monotonic()
    with (dest/(name+".log")).open("w") as log, (dest/(name+".err")).open("w") as err:
        proc = subprocess.run([sys.executable, "-I", "-B", "code/"+name+".py", str(dest/name)],
                              cwd=root, stdout=log, stderr=err)
    rec = dict(command="python3 -I -B code/"+name+".py OUT/"+name, started_utc=start,
               elapsed_s=time.monotonic()-begin, exit_code=proc.returncode)
    with (dest/"execution.jsonl").open("a") as f:
        print(json.dumps(rec), file=f)
    proc.check_returncode()

def read(name):
    with (dest/name/"rules.csv").open() as f:
        rows = list(csv.DictReader(f))
    result = {r["images"]:r for r in rows}
    assert len(result)==len(rows)==16
    return result

x = read("from_table")
y = read("from_partitions")
assert set(x)==set(y)
fields = ["sites","moved","rank","common","lost","stabilizer"]
with (dest/"comparison.csv").open("w",newline="") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow("mask images field from_table from_partitions absolute_error tolerance status".split())
    for key in sorted(x):
        assert x[key]["mask"]==y[key]["mask"]
        for field in fields:
            a,b = int(x[key][field]),int(y[key][field])
            w.writerow([x[key]["mask"],key,field,a,b,abs(a-b),0,"ok" if a==b else "mismatch"])
assert x == y
summary = Counter(tuple(int(r[k]) for k in fields) for r in x.values())
with (dest/"summary.csv").open("w",newline="") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(fields+["count"])
    w.writerows([*k,v] for k,v in sorted(summary.items()))
assert Counter(int(r["sites"]) for r in x.values())=={0:1,1:4,2:6,3:4,4:1}
assert {r["mask"] for r in x.values() if r["stabilizer"]=="8"}=={"0000","1111"}
for sites,moved,rk,common,lost,stab in summary:
    assert rk==sites and moved==2*sites and lost==int(sites>0) and common==2-lost
print("PASS. 16 masks, 96 exact numerical comparisons, two symmetric lifts.")
