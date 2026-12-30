"""Growing, uncoloured geometry. No feedback. Run with python3 -B proof.py."""
import json, csv, itertools
from pathlib import Path
import dense, induct
if not __debug__:
    raise RuntimeError('Assertions must be enabled')
induct.setlaw('G')
root=Path(__file__).resolve().parent

def words(n):
    return ['1'+x+y+'7'+'00'*n+'B' for x in '15' for y in '145']

def enc(z):
    return ''.join('%X'%m for m,*_ in z)

def proj(z):
    return ''.join(str(bool(m&5)+2*bool(m&10)) for m,*_ in z)

def match(u,v):
    return len(u)==len(v) and u in v+v

def member(u):
    if len(u)%5: return False
    return any(all(w[j:j+5] in words(0) for j in range(0,len(u),5)) for w in (u[i:]+u[:i] for i in range(5)))

def check():
    outputs={}
    for n in range(5):
        baseline=[]
        for w in words(n):
            z=dense.parse(w)
            flow=[]
            for t in range(2*n+6):
                # Colours of B, unchanged A and the entire label geometry
                flow.append([(a,b,m & 10,m & 5 if a not in (1,2) else None) for m,a,b in z])
                z=dense.step(z,1)[1]
            if baseline: assert flow==baseline
            else: baseline=flow
            assert enc(z)==w[:-1]+'00B'
            if n<4:continue
            # Every transition for n=4+k, k>=0. Integral affine decisions, no fitting.
            p,u=induct.start(w,1)
            v=u
            for _ in range(12):
                _,v,_=induct.tick(v,p,1)
            assert (p,v)==induct.start(w[:-1]+'00B',1)
            proof=induct.prove(u,v,12,p,1)
            assert proof['counts']==[1,1,0,0] and proof['duration0']==14 and proof['duration_slope']==2
            assert proof['durations']==[[1,0]]*5+[[3,2]]+[[1,0]]*6
            assert proof['contacts'][6:]==[[[0,0,'7']],[[4,0,'3']],[[9,2,'C'],[10,2,'F']],[[0,0,'B']]]
            assert proof['contacts'][:2]==[[[11,2,'6']],[[1,0,'6']]]
            assert proof['contacts'][3][0][:2]==[2,0] and proof['contacts'][3][0][2] in ('9','D')
            # At every collision slice there is a unique longest gap, up to repeating fragments.
            # Check slope of every occupied-to-occupied gap over the entire ray.
            N,X,C=u
            form=(induct.Aff(N,2),tuple(induct.Aff(a,b)for a,b in zip(X,proof['delta_x'])),C)
            gaps=[]
            for _ in range(12):
                size,x,_=form
                if any(i==j for i in x[:p] for j in x[p:]):
                    sites=[]
                    for coord in sorted(x):
                        if not sites or coord!=sites[-1]:sites.append(coord)
                    runs=[r-l-1 for l,r in zip(sites,sites[1:]+[size+sites[0]])]
                    best=max(runs)
                    assert sum(g==best for g in runs)==1 and 0<best.a
                    gaps.append([best.a,best.b])
                _,form,_=induct.tick(form,p,1)
            assert len(gaps)==10
            outputs[w]=dict(proof=proof,longest_gaps=gaps)
    # At time 1 the A0 carrier must avoid colour 1 twice: tau(sigma(c)) at 2n+3.
    assert [c for c in (1,2,3) if c!=1 and induct.V[1][induct.S[c]]!=1]==[2]
    return outputs

P='151960'
Q='151D120'
A=P+P+Q+Q
B=P+Q+P+Q
def hit(w):
    return w[:6]+w[12:19]+w[6:12]+w[19:]

def run(limit=4096):
    from collections import Counter
    W=[A,hit(A),B,hit(B)]
    assert all(Counter(w)==Counter(W[0]) for w in W)
    result={}
    with (root/'branches.csv').open('w',newline='') as f:
        write=csv.writer(f,lineterminator='\n').writerow
        write(['sign','t','u_A','u_hitA','u_B','u_hitB','A_geom','B_geom','A_clocks','B_clocks'])
        for sign in (1,-1):
            X=list(map(dense.parse,W))
            counts=[0]*4
            for t in range(limit+1):
                U=list(map(len,X))
                G=list(map(proj,X))
                if t in (0,1,2):
                    result[str((sign,t))]=list(map(enc,X))
                if t==2 and sign==1:assert [member(enc(x)) for x in X]==[True,True,True,False]
                nxt=[dense.step(z,sign) for z in X]
                H=[]
                for z,_ in nxt:
                    T=[];E=[]
                    for j,(m,a,b) in enumerate(z):
                        if a!=None and b!=None:
                            T.append((a,b))
                            if m!=(12 if sign==1 else 3):E.append((a,b))
                        mm,aa,bb=z[(j+1)%len(z)]
                        if (m,mm)==((8,4)if sign==1 else (1,2)):
                            E.append((aa,b)if sign==1 else (a,bb))
                    H.append((sorted(T),sorted(E)))
                g=[match(G[i],G[i+1]) for i in [0,2]]
                h=[H[i]==H[i+1] for i in [0,2]]
                if not t:assert g==[False,False]
                if sign==1 and t>=1:assert g[0] and h[0]
                flags=list(map(int,g+h))
                counts=[u+v for u,v in zip(counts,flags)]
                write([sign,t]+U+flags)
                X=[zz for _,zz in nxt]
            result[str(sign)]=dict(counts=counts,final=U)
    return result
if __name__=='__main__':
    proof=check()
    stats=run()
    print(stats)
    (root/'certificate.json').write_text(json.dumps(dict(stats=stats,affine=proof),sort_keys=True,indent=2)+'\n')
