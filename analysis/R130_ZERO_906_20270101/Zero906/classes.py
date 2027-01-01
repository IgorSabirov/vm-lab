"""Count distinct cyclic memories, independently of the decoding procedure."""
import csv,math,sys
from pathlib import Path
from collections import Counter
if not __debug__: raise RuntimeError("Enable assertions")
def canon(w):
    return min(w[k:]+w[:k] for k in range(len(w)))
def cycles(n):
    return sum(4**math.gcd(k,n) for k in range(n))//n
by_input={}
by_output={}
cases=Counter()
records=Counter()
with (Path(sys.argv[1])/'words.csv').open() as f:
    for row in csv.DictReader(f):
        a,b,d,e=(row[k] for k in ('p','x_next_G','p_decoded','x_next_marked'))
        p,x=canon(a),canon(b)
        assert by_output.setdefault(x,p)==p==canon(d)
        assert by_input.setdefault(p,x)==x
        if e!='NA':
            assert canon(e)==x and len(b)==len(a)+int(row['S'])-int(row['J'])
        if len(a)==4 and sum(t in '13' for t in a)==sum(t in '23' for t in a)==1:
            cases[len(b)]+=1
        records[len(a)]+=1
assert all(records[n]==4**n for n in range(1,9))
assert len(by_output)==len(by_input)==sum(cycles(n) for n in range(1,9))==11590
assert cases=={3:4,4:8,5:4}
print("Distinct input necklaces:",len(by_input),"distinct cyclic outputs:",len(by_output))
print("N=4, one A and one B, indexed inputs by final length:",dict(sorted(cases.items())))
