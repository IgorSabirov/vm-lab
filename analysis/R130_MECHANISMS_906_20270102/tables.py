"""Reconcile signed event counts on the same initial-site scale for t=2..4."""
import ast
import csv
import io
import re
import sys
from fractions import Fraction as F
from pathlib import Path

root = Path(__file__).resolve().parent
if not __debug__:
    sys.exit("Run without -O")

def table(path):
    with (root/path).open(newline="") as f:
        yield from csv.DictReader(f)

def save(name, lines):
    buf = io.StringIO(newline="")
    csv.writer(buf, lineterminator="\n").writerows(lines)
    data = buf.getvalue().encode()
    if len(sys.argv) > 1:
        (Path(sys.argv[1])/name).write_bytes(data)
    assert (root/name).read_bytes() == data, name

series = {}
def record(t, law, s, n, denominator, pieces, value):
    assert denominator == 256**n and sum(pieces) == value
    assert min(pieces[:2]) >= 0 and max(pieces[2:]) <= 0
    key = t, law, s, n
    assert key not in series
    series[key] = tuple(F(x, denominator) for x in pieces)

for t, folder in [(2, "second"), (3, "third")]:
    for row in table(folder+"/counts.csv"):
        ev = [int(row[k]) for k in ("split_3","split_C","minus_merge_12","minus_merge_84")]
        record(t,row["law"],int(row["sign"]),int(row["n"]),int(row["denominator"]),ev,int(row[f"d{t}"]))
for row in table("fourth/counts.csv"):
    for s, prefix in [(1,"plus"),(-1,"minus")]:
        ev = [int(row[prefix+"_"+event])*sign for event,sign in zip(["3","C","12","84"],(1,1,-1,-1))]
        record(4,row["law"],s,int(row["n"]),int(row["denominator"]),ev,int(row["mean_"+prefix+"_numerator"]))

for line in (root/"reference/anchors.log").read_text().splitlines():
    v = ast.literal_eval(re.search(r"\[.*?\]",line)[0])
    assert tuple(F(x*a,2**48) for x,a in zip(v,(1,1,-1,-1))) == series[2,line[0],1 if line[1]=="+" else -1,6]

def diff(b,a):
    return tuple(x-y for x,y in zip(b,a))
def scaled(x, bits):
    y = x*2**bits
    assert y.denominator == 1
    return y.numerator

out = [["t","law","ray","denominator","split_3","split_C","minus_merge_12","minus_merge_84","total"]]
finite = [["t","law","n","denominator","a_plus","a_minus","delta","delta_minus_plateau"]]
for t, end, bits, threshold, expected in [(2,10,48,6,1090389204225),(3,14,72,9,18652197646934510625),(4,31,108,14,1273724664497772373110247783425)]:
    for law in "SG":
        p, m = (series[t,law,s,end] for s in (1,-1))
        gap = diff(m,p)
        assert scaled(sum(gap),bits) == (expected if law=="G" else 0)
        for label,vector in [("plus",p),("minus",m),("minus-plus",gap)]:
            out.append([t,law,label,2**bits,*(scaled(x,bits) for x in vector),scaled(sum(vector),bits)])
        last = 1
        for n in range(2,end+1):
            a,b = (series[t,law,s,n] for s in (1,-1))
            delta = sum(b)-sum(a)
            if law == "S":
                assert b == (a[1],a[0],a[3],a[2]) and delta==0
            else:
                assert delta>0
                if delta!=sum(gap): last=n
            finite.append([t,law,n,256**n,scaled(sum(a),8*n),scaled(sum(b),8*n),scaled(delta,8*n),str(delta-sum(gap))])
        if law == "G":
            assert last+1==threshold
            print(f"t={t}   delta(G) = {sum(gap)}   last correction n={last}")
assert len(series)==4*(9+13+30)
save("contributions.csv",out)
save("finite.csv",finite)
