"""Cross-check the historical detector on the current public classical adapter."""
import itertools
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]))
from hybrid906 import deterministic, VERSION
from read import first, pulse

def event(g,w,s):
    return first(deterministic(g,w,s,7,"G"))[0]

def run():
    assert pulse("000000") is None
    assert pulse("3939")["status"]=="ambiguous"
    assert first(deterministic("2C2000","101112",1,3,"G"))[0]["status"]=="censored"
    total=0
    for v in itertools.product("15","0","15","159D","15","26AE"):
        w="".join(v)
        for g in ("2C2000","2D2000","2C2200","2D2200"):
            for s in (1,-1):
                e=event(g,w,s)
                expected=(s==1)==(g[1]=="C")
                t=4 if not expected else 5
                if g=="2D2200" and s==-1 and not (int(w[3],16)&8): t=7
                assert (e["status"],e["sigma"],e["Z"],e["step"])==("pulse",s,int(expected),t),(g,w,s,e)
                for k in range(len(e["lower"])):
                    z=e["lower"]
                    u=pulse(z[k:]+z[:k])
                    assert (u["Z"],u["sigma"])==(e["Z"],e["sigma"])
                if w=="101112" and g[3]=="0":print(g,w,s,e)
                total+=1
    assert total==1024
    a,b=(event(g,"101112",1) for g in ("2C2000","AD2000"))
    assert a==b and a["step"]==5 and a["lower"]=="9010013"
    assert [next(deterministic(g,"101112",1,1,"G"))["splits"] for g in ("2C2000","AD2000")]==[1,0]
    print(VERSION,total,"calibrated trajectories, rotations, ambiguity and off-family counterexample OK")

if __name__=="__main__":
    if not __debug__: sys.exit("Run without -O")
    run()
