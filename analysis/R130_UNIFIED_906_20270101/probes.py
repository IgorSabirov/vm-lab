"""Specific interventions are scored by external observers only."""
import csv
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path
from .kernel import Engine, WORDS, paths, run, probability, collide, FULL

def write(path,rows):
    with open(path,"w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

def timing(mask):
    off={i+1:"D" for i in range(8) if not mask>>i&1}
    rows=[]
    for cut in range(24):
        pair=[list(run(WORDS["B"],lo,-1,cut=cut,omit=off)) for lo in ("328","B20")]
        delta=[b["length"]-a["length"] for a,b in zip(*pair)]
        prediction=[0]*7+[int(mask&3==3),2*int(mask&3==3)]
        err=max(abs(x-y) for x,y in zip(delta,prediction))
        assert err<1e-10
        rows.append(dict(mask=mask,cut=cut,delta8=delta[7],delta9=delta[8],max_error=err))
    return rows

def schedules(outdir,jobs):
    from . import crystal
    with ProcessPoolExecutor(jobs) as pool:
        rows=[r for group in pool.map(timing,range(256)) for r in group]
    write(Path(outdir)/"timing.csv",rows)
    return dict(pairs=len(rows),max_error=max(r["max_error"] for r in rows))

def probe(case):
    upper,lo,s,n=case
    result=[]
    for off in (False,True) if upper=="221" else (False,):
        H=Engine(upper)
        weights={}
        def register(t,states):
            if upper!="221" or t!=12:return
            # Same forward-defined pattern on both reached slices.
            # Only on + is this the next D substep along the ray.
            weights[t]=sum(probability(s,a)[1] for (_,_,w,_),a in states.items()
                           if (1,9) in zip(w,collide(w,1)))
        for j,f,k,norm,hit,sp,mg,J,c13,c31,L,rad,writes,*_ in paths(
                H,H.init(0,lo),s,FULL,n,omit={6:"R"} if off else None,observer=register):
            result.append(dict(upper=upper,lower=lo,sign=s,step=j+1,omit_R6=int(off),field=f,
                               nodes=k,norm=norm,trigger=hit,length=L,rad=rad,
                               P_forward_1to9=weights.get(j+1,"") if f else ""))
        if upper=="221" and s==1:
            assert abs(weights[12]-(.5 if off else .375))<1e-10
        H.names_move.cache_clear()
    return result

def verify(outdir,jobs):
    from . import echo
    dest=Path(outdir)
    trips=[(g,l,s,r,n) for g,l,n in ((WORDS["A"],"328",9),(WORDS["B"],"B20",9),
           ("221","328",12),("906","20B",6)) for s,r in product((1,-1),(1024,2048))]
    cases=[(w,l,s,n) for w,l,n in (("221","328",12),("906","000",9),("906","20B",13),
           ("C24050582000","048C8C844CCC",9),("F004A","00036",9)) for s in (1,-1)]
    with ProcessPoolExecutor(jobs) as pool:
        rows=list(pool.map(echo.execute,trips))
        write(dest/"echo.csv",rows)
        obs=[r for group in pool.map(probe,cases) for r in group]
    write(dest/"probes.csv",obs)
    def field_delta(lo,s):
        u,v=[r["length"] for r in obs if r["upper"]=="906" and r["lower"]==lo and r["sign"]==s][-2:]
        return v-u
    assert 3.78e-5<field_delta("000",-1)<3.80e-5
    assert .00109<field_delta("20B",1)<.00110
    return dict(echoes=len(rows),echo_errors={c:max(float(r[c]) for r in rows) for c in
                ("dx","dv","field","amplitude","discarded_l1")},
                delta_field_906_000_minus9=field_delta("000",-1),
                delta_field_906_20B_plus13=field_delta("20B",1),
                p_forward_1to9_221_plus12=[r["P_forward_1to9"] for r in obs
                    if r["sign"]==1 and r["P_forward_1to9"]!=""])

def comparison(outdir):
    """Project the same starts onto N, E and the split/merge means on each ray."""
    from .tagged import XY
    rows=[]
    for upper,lo in [(u,"") for u in XY]+[("C24050582000","048C8C844CCC"),("F004A","00036")]:
        for s in (1,-1):
            H=Engine(upper)
            z=H.init(lower=lo)
            for r in run(upper,lo,s,steps=9):
                z,evt=H.classical(z,s)
                rows.append(dict(upper=upper,lower=lo,sign=s,step=r["step"],nodes=r["nodes"],
                      classical_N=len(z[0]),full_N=r["length"],classical_E=evt[3],full_E=r["J"],
                      classical_S=evt[1],full_S=r["splits"],classical_M=evt[2],full_M=r["M"]))
    write(Path(outdir)/"comparison.csv",rows)
    return dict(pairs=len(rows),N_changed=sum(abs(r["full_N"]-r["classical_N"])>1e-10 for r in rows),
                E_changed=sum(abs(r["full_E"]-r["classical_E"])>1e-10 for r in rows))
