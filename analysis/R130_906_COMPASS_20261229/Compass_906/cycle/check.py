"""Exact cycle, external-isometry and interference tests. Python >= 3.10."""
from pathlib import Path
import sys
root=Path(__file__).resolve().parent
sys.path[:0]=[str(root/'alt'),str(root/'engine')]
from blocks import Kernel, F, add, mul, conj, neg, O, E, word, norm, rot, save, counts, combinations, product
import internal as m
r=m.r
out=Path(sys.argv[1]) if len(sys.argv)>1 else root/'data'
out.mkdir(exist_ok=True,parents=True)
laws=('joint','plus','minus')
def D(z):
    return any(q in (3,12) or (q,z[(i+1)%len(z)][1]) in ((1,2),(8,4)) for i,(_,q) in enumerate(z))
def active(p,j):
    v=[O]*3
    anchors=set()
    for z,a in p.items():
        pos,= [i for i,(_,q) in enumerate(z) if r.colors(q)[j]]
        anchors.add((pos,tuple((u,q&~(5<<j))for u,q in z)))
        k=r.colors(z[pos][1])[j]-1
        assert v[k]==O
        v[k]=a
    assert len(anchors)==1
    return tuple(v)
def cycles():
    vv={};rows=[];dist=[]
    for law in laws:
        for u,v,j in [('18','1A',1),('90','D0',0)]:
            for d in (1,-1):
                col=[];raw={}
                for w,other in [(u,v),(v,u)]:
                    K=Kernel(2,1,law)
                    p={K.name(w):E};q={r.initial(w):E};sequence=[]
                    for t in range(9):
                        assert {rot(K.state(z)):a for z,a in p.items()}==q
                        assert sum(norm(a)for a in q.values())==16**t
                        assert all(not D(z) and counts(z)==(1,1) for z in q)
                        if t in (4,8): assert q=={r.initial(other if t==4 else w):(4**t,0)}
                        raw[w,t]=q
                        vq=active(q,j)
                        vv[law,w,d*t]=vq
                        sequence.append({z:F(norm(a),16**t)for z,a in q.items()})
                        for z,(x,y) in sorted(q.items()):
                            c,=[r.colors(mask)[j] for _,mask in z if r.colors(mask)[j]]
                            rows.append((law,w,d,d*t,word(z),'AB'[j],c,F(x,4**t),F(y,4**t),int(D(z))))
                        if t<8:
                            q=m.step(q,law,True,d<0,False,1)
                            p=K.power(p,d)
                    assert all(sequence[t]!=sequence[0]for t in range(1,8))
                    col.append(sequence)
                tv=[]
                for t,(a,b) in enumerate(zip(*col)):
                    val=sum(abs(a.get(z,0)-b.get(z,0)) for z in a.keys()|b.keys())/2
                    # Probability difference for the +/- superpositions vanishes pointwise.
                    a1,b1=raw[u,t],raw[v,t]
                    assert all(mul(conj(a1[z]),b1[z])[0]==0 for z in a1.keys() & b1.keys())
                    tv.append(val);dist.append((law,u,v,d,t*d,val))
                assert tv[4:]==tv[:5] and tv[2:]!=tv[:-2]
    save(out/'cycle.csv','law input direction time masks active colour Re Im D',rows)
    save(out/'distance.csv','law first second direction time TV',dist)
    return vv
def overlap(a,b,proj):
    s=O
    for z in a.keys()&b.keys():
        if proj(z):s=add(s,mul(conj(a[z]),b[z]))
    return s
def mix(V,v):
    q={}
    for a,branch in zip(v,V):
        for z,x in branch.items():q[z]=add(q.get(z,O),mul(a,x))
    return q
def tomography(vv):
    effects=[];reads=[];real=[]
    for law in (*laws,'G'):
        K=Kernel(54,1,law)
        V=[]
        for c in [1,4,5]:
            z=tuple((u,{27:4,0:10,39:c,21:8}.get(u,0))for u in range(54))
            V.append({z:E})
        end=75 if law in ('plus','minus') else 19
        for h in range(end+1):
            den=256**h
            eff={}
            for i,j in product(range(3),repeat=2):
                assert overlap(V[i],V[j],lambda _:True)==(den*int(i==j),0)
                x,y=overlap(V[i],V[j],D)
                eff[i,j]=F(x,den),F(y,den)
                effects.append((law,h,i+1,j+1,*eff[i,j]))
            if h<75 and law in ('plus','minus'):assert eff[1,2][0]==0
            if h==19 and law in ('plus','minus'):assert eff[1,2]==(0,F(-1,16))
            def probability(v):
                q=mix(V,v)
                return F(sum(norm(x) for z,x in q.items()if D(z)),den*sum(map(norm,v)))
            if h in (18,19,75):
                for (source,w,t),v in vv.items():
                    if source!=law:continue
                    p=probability(v)
                    flip=probability(tuple(map(neg,v)))
                    assert p==flip
                    inc=sum(norm(a)*eff[i,i][0]for i,a in enumerate(v))/sum(map(norm,v))
                    reads.append((law,w,t,h,p,flip,inc,p-inc))
                    if h==19 and law in ('plus','minus') and (w,t) in [('18',2),('90',3),('1A',2),('D0',3)]:
                        assert p==F(5 if w in ('18','90') else 7,16)
                a,b=[probability((O,E,(sgn,0)))for sgn in (1,-1)]
                real.append((law,h,a,b,a-b))
                if h==75:assert a-b==F(1 if law=='plus' else -1,256)
            if h<end:V=[K.power(v,1) for v in V]
    save(out/'effects.csv','law t i j Re Im',effects)
    save(out/'transfer.csv','law input t_cycle t_D p p_global_minus incoherent shift',reads)
    save(out/'real_phase.csv','law t_D plus_state minus_state difference',real)
def interference():
    parts=[];totals=[];times=[]
    for law in laws:
        K=Kernel(1,1,law)
        V=K.power({K.name('F'):E},1)
        vv={word(z):{z:v} for z,v in sorted(V.items())}
        for t in range(1,10):
            for (i,a),(j,b) in combinations(vv.items(),2):
                shared=a.keys()&b.keys()
                real=sum(mul(conj(a[z]),b[z])[0]!=0 for z in shared)
                times.append((law,t,i,j,len(shared),real))
                assert bool(real)==(t>=(9 if i=='3' else 3))
            if t<9:vv={k:K.power(v,1)for k,v in vv.items()}
        def split(z):return len(K.R.geom(z))>len(z)
        def prob(p):return F(overlap(p,p,split)[0],16**9)
        den=16**9
        inc=sum(map(prob,vv.values()))
        c3=rest=F(0)
        for i,j in combinations(vv,2):
            x,y=overlap(vv[i],vv[j],split);contribution=F(2*x,den)
            parts.append((law,i,j,F(x,den),F(y,den),contribution,2048*contribution))
            if i=='3':c3+=contribution
            else:rest+=contribution
        p=prob(K.power({K.name('F'):E},9))
        flip=prob(mix(vv.values(),[neg(E) if name=='3' else E for name in vv]))
        assert p==inc+c3+rest and flip==inc-c3+rest
        assert c3==dict(joint=F(1,32),plus=F(-27,2048),minus=F(13,2048))[law]
        totals.append((law,p,inc+rest,flip,inc,c3,rest,c3+rest))
    save(out/'times.csv','law t i j shared nonzero_real',times)
    save(out/'cross.csv','law i j Re_overlap Im_overlap contribution times_2048',parts)
    save(out/'sum.csv','law full dephase_3 flip_3 dephase_all shift_3 shift_rest shift_all',totals)
if __name__=='__main__':
    tomography(cycles());interference()
    print('OK')
