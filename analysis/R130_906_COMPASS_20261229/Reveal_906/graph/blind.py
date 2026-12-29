"""Find roots from graph support only. Compute exact phase sensitivity in both orientations."""
from blocks import *
sys.path.insert(0,str(Path(__file__).resolve().parent/'engine'))
import internal as ref
if not __debug__:raise RuntimeError('assertions required')
out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
check_local()
rows=[];traces=[];witness=[];interf=[];twins=[];decisions=[]
def roots(law):
    good=[]
    for n in (1,2):
        K=Kernel(n,1,law)
        def col(x,d):return K.power({x:E},d)
        for w in words(n):
            x=K.name(w)
            f,b=col(x,1),col(x,-1)
            if not (len(f)==len(b)>1 and len(f)<=4 and f.keys()&b.keys()):continue
            degrees=[sorted(len(col(z,d))for z in S)for d,S in [(1,f),(-1,b)]]
            flag=all(q.count(1)==1 for q in degrees)
            rows.append([law,w,len(f),*[' '.join(map(str,q)) for q in degrees],int(flag)])
            if flag:good.append((len(f),w))
    if law=='G':assert not good;return []
    return [w for n,w in good if n==min(x[0]for x in good)]
def plus(A,B):return {k:x for k in A.keys()|B.keys()if (x:=add(A.get(k,O),B.get(k,O)))!=O}
def check(P,h):
    assert sum(map(norm,P.values()))==16**h
def tv(v,w,den):
    return F(sum(abs(norm(v.get(x,O))-norm(w.get(x,O)))for x in v.keys()|w.keys()),2*den)
def experiment(law,w,d,H=13):
    K=Kernel(1,1,law);x=K.name(w)
    step=lambda V:K.power(V,d)
    col=lambda z:step({z:E})
    orig=col(x)
    A={k:v for k,v in orig.items() if len(col(k))==1}
    B={k:v for k,v in orig.items() if k not in A}
    assert len(A)==1 and B
    raw=lambda V:{rot(K.state(z)):v for z,v in V.items()}
    advance=lambda q: ref.step(q,law,True,d<0,False,1)
    RA,RB=raw(A),raw(B);P=orig
    assert advance({ref.r.initial(w):E})==raw(P)
    y=next(iter(A))
    if law=='joint':
        twin,=set(K.power({y:E},-d))-{x}
        Q=col(twin)
        assert Q.keys()==P.keys()
    first=None
    for h in range(1,H+1):
        den=16**h
        assert P==plus(A,B) and raw(A)==RA and raw(B)==RB
        check(P,h)
        assert K.power(P,-d)==({x:(16,0)}if h==1 else {z:(16*a,16*b)for z,(a,b)in prev.items()})
        shared=A.keys()&B.keys()
        if d<0:assert len(A)==1 and not shared and len(col(next(iter(A))))==1
        if law=='joint':
            check(Q,h)
            twins.append([law,d,w,word(twin),h,tv(P,Q,den)])
        over=O;cross=0;act=Counter();L=Counter()
        for z in sorted(shared,key=lambda z:rot(K.state(z))):
            c=mul(A[z],conj(B[z]))
            over=add(over,c)
            dc=2*c[0]
            assert dc==norm(P.get(z,O))-norm(A[z])-norm(B[z])
            cross+=abs(dc)
            L[len(z)]+=dc
            g=K.R.geom(z)
            act[len(g)-len(z)]+=dc
            if h<=9:
                witness.append([law,d,h,word(rot(K.state(z))),repr(rot(K.state(z))),F(norm(P.get(z,O)),den),F(norm(A[z])+norm(B[z]),den),F(dc,den),F(c[1],den)])
        assert over==O and sum(act.values())==0
        val=F(cross,2*den)
        action=F(sum(map(abs,act.values())),2*den)
        length=F(sum(map(abs,L.values())),2*den)
        if h<=10:
            def delta(z):return len(K.R.geom(z))-len(z)
            for event in [-1,0,1]:
                def mass(v):return F(sum(norm(b)for z,b in v.items()if delta(z)==event),den)
                pure=mass(P);mixed=mass(A)+mass(B)
                assert pure-mixed==F(act[event],den)
                decisions.append([law,d,h+1 if d>0 else h,event,pure,mixed,pure-mixed,mass(Q)if law=='joint'else ''])
        traces.append([law,d,w,word(y),h,len(A),len(B),len(shared),val,length,h+1 if d>0 else h,action])
        if val and first is None:first=h;interf.append([law,d,h,val,length,action])
        if h==H:break
        prev=P
        A,B,P=step(A),step(B),step(P);RA,RB=advance(RA),advance(RB)
        if law=='joint':Q=step(Q)
    assert first==(9 if d>0 else None)
    if first is None:interf.append([law,d,'',0,0,0])
for law in ['G','joint','plus','minus']:
    X=roots(law)
    print(law,X)
    for w in X:
        for d in (1,-1):experiment(law,w,d)
save(out/'roots.csv','law root degree forward_degrees reverse_degrees selected_before_min',rows)
save(out/'trace.csv','law sign root forced h support_a support_b shared TV_basis TV_length I_h TV_I_dN',traces)
save(out/'first.csv','law sign h TV_basis TV_length TV_I_dN',interf)
save(out/'witness.csv','law sign h word full_names pure mixture delta imag_cross',witness)
save(out/'twins.csv','law sign root other h TV_basis',twins)
save(out/'operations.csv','law sign h delta_N pure mixture difference twin',decisions)
