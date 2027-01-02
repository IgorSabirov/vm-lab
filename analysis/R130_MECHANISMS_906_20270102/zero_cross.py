"""Zero906, forward only, x=0, lower row zero. Cross the frozen table with 906.3."""
from pathlib import Path
from itertools import product
import sys
import csv
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from hybrid906 import Engine, VERSION
from analysis.R130_UNIFIED_906_20270101 import crystal

def cyclic(x):
    return min(x[i:]+x[:i] for i in range(len(x)))

def read(b):
    assert not any(v&3 for v in b)
    return "".join(str((v>>2)&3) for v in b)

def test(filename):
    seen=set()
    missing=0
    count=0
    with open(filename,newline="") as stream:
        rows=csv.DictReader(stream)
        for n in range(1,9):
            for letters in product("0123",repeat=n):
                p="".join(letters)
                row=next(rows)
                assert p==row["p"] and cyclic(p)==cyclic(row["p_decoded"])
                H=Engine(p)
                (_,b,w),_=H.classical(H.init(),1,"G")
                x=read(b)
                assert not any(w) and cyclic(x)==cyclic(row["x_next_G"])
                assert bool(x.strip("0"))==bool(p.strip("0"))
                seen.add(cyclic(x))
                (_,b,w),e=H.structure(*H.init(cut=0),1)
                [(b,a)]=H.mix(b,"minus",1)
                assert a==1 and not any(w) and cyclic(read(b))==cyclic(x)
                j,active=crystal.active(b)
                assert not active and (j is None)==(row["x_next_marked"]=="NA")
                if j is None:
                    missing+=1
                else:
                    assert cyclic(read(b))==cyclic(row["x_next_marked"])
                    assert e[1:3]==(int(row["S"]),int(row["J"]))
                count+=1
                H.names_move.cache_clear()
        assert next(rows,None) is None
    assert (count,len(seen),missing)==(87380,11590,510)
    print(VERSION,"G and marked upper output",count,"classes",len(seen),"without A",missing,"contacts 0")

if __name__=="__main__":
    if not __debug__:sys.exit("Run without -O")
    test(sys.argv[1])
