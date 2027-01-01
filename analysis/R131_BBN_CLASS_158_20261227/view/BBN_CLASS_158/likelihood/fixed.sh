#!/bin/bash
# bash fixed.sh CLASS_binary fresh_bbn_input.csv directory_with_fixed_and_angle out
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
FIX="$HERE/fixed_orig"
CLASS_BIN="$(realpath "$1")"
BBN_FIXED="$(realpath "$2")"
RUNS="$(realpath "$3")"
OUTDIR="$4"
mkdir -p "$OUTDIR"
for mode in fixed angle; do
  for case in control_control pulse_A pulse_B; do
    test -s "$RUNS/$mode/${case}_00_cl_lensed.dat" || ls "$RUNS/$mode/${case}_"*cl_lensed.dat
    if [[ "$mode" == "angle" ]]; then grep -q "found 'h = " "$RUNS/$mode/${case}.log"; fi
  done
done
python "$FIX/compare.py" "$CLASS_BIN" "$BBN_FIXED" "$OUTDIR/projection.csv"
for mode in fixed angle; do
  python "$FIX/act_dr4.py" "$RUNS/$mode" "$OUTDIR/act_$mode.csv"
  python "$FIX/joint.py" "$RUNS/$mode" "$OUTDIR/act_$mode.csv" "$OUTDIR/projection.csv" "$PLANCK/data" "$CLASS_BIN" "$OUTDIR/joint_$mode.csv"
done
python - "$FIX" "$OUTDIR" <<'PY'
from pathlib import Path
import sys,csv
old,new=map(Path,sys.argv[1:])
def read(file):
 with file.open(newline="") as f: return {r.pop("case"):r for r in csv.DictReader(f)}
diff=[]
for mode,label in (("fixed","H0"), ("angle","theta")):
 before=read(old/("joint_fixed_"+label+".csv"))
 now=read(new/("joint_"+mode+".csv"))
 assert before.keys()==now.keys() and len(now)==3
 for k,row in now.items():
  for col,v in row.items():
   ref=float(before[k][col])
   diff.append(dict(mode=mode,case=k,quantity=col,archived=ref,replayed=float(v),error=float(v)-ref))
with (new/"comparison.csv").open("w",newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(diff[0]))
 w.writeheader()
 w.writerows(diff)
print("Max abs difference in total delta chi-square:",max(abs(d["error"]) for d in diff if d["quantity"]=="delta_chi2_CMB_Lya"))
PY
