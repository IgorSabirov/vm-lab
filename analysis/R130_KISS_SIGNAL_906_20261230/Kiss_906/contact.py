"""Exhaustive one-step enumeration, independent dense walks and pointwise controls."""
from certify import D,M,BASE,tab,txt,tagged,fixed_skeleton
from source import Hybrid_906 as H
import itertools,json,csv
from collections import Counter

def rot(x):return min(x[k:]+x[:k]for k in range(len(x)))
def by_name(w):return H.named(tuple(int(i,16)for i in w))
def layers(z):return ''.join(str(m&3)for m,_,_ in z),''.join(str(m>>2)for m,_,_ in z)
def rowstep(x):
    return M.L(M.Q(M.I(x),1),1)
def full():
    rows=[];origins=[];syms=[]
    for law in 'FGS':
        D.setlaw(law)
        for a,b,c in itertools.product('3679BCDEF',repeat=3):
            w='0'+a+c+b;z=M.parse(w);z0=z
            pre=M.L(z,-1);before=M.step(z,-1)[1]
            assert rot(rowstep(before))==rot(z0)
            n=by_name(w);n0=n;short=[]
            for t in range(1,4):
                z=rowstep(z)
                if law=='G':n=H.step(n)
                elif law=='S':n=H.step(n,False)
                else:n=H.forward(n,H.EPS)
                assert rot(txt(z))==rot(H.hx(n))
                if rot(z)==rot(z0):short.append(t)
            rt=short[0]if short else ''
            rows.append(dict(law=law,word=w,previous=txt(before),pre_L=txt(pre),P=layers(pre)[0],X=layers(pre)[1],
                         t3=txt(z),first_tagged_le3=rt,mask_return_t3=int(rot(txt(z))==rot(w))))
            if c=='F'and law=='G':
                assert txt(pre)[2]=='C'
                origins.append(dict(word=w,pre_L=txt(pre),previous=txt(before),prior_F=txt(before).count('F')))
            if rt:syms.append((law,w,rt))
    assert {w for l,w,t in syms if l=='G'}=={'09'+c+'6' for c in '679BDEF'}
    assert {w for l,w,t in syms if l=='F'}=={'06F9'}
    assert not any(l=='S' for l,w,t in syms)
    tab('three_step.csv',rows);tab('precursors.csv',origins)
    print('729 x 3 tagged returns up to three steps',syms,'81 precursors',Counter(r['prior_F']for r in origins))
    D.setlaw('G')
    # enumerate the local contact rule on all 16 inputs
    tab('local.csv',[dict(in_hex='%X'%m,P=m&3,X=m>>2,hit=int(bool(m&5)and bool(m&10)),out_hex='%X'%H.local(m),free_hex='%X'%H.local(m,False))for m in range(16)])

def variants():
    # turn off only the contact XOR on chosen sites for a single collision in 07CB
    rows=[];traj={}
    classified={r['word']:r for r in csv.DictReader(open(BASE/'runs/data/classification.csv')) if r['sign']=='1'}
    from search import hunt
    for mask in itertools.product([0,1],repeat=3):
        fl=(0,)+mask
        w=''.join('%X'%H.local(int(m,16),bool(e)) for m,e in zip('07CB',fl))
        z=M.parse(w);proto=M.L(z,-1);u=M.step(z,-1)[1]
        assert layers(proto)[1]=='0132' and (not mask[1] or 'F' not in txt(u))
        if w in classified:r=classified[w]
        else:
            r=hunt(w,1,20000)
            assert 'delta_L' in r
            traj[w]=r
        assert (str(r['kappa'])=='0')==(mask==(1,1,1))
        rows.append(dict(XOR_LCR=''.join(map(str,mask)),out=w,natural_input=txt(u),natural_preL=txt(proto),P=layers(proto)[0],X=layers(proto)[1],
                         word_after_one=txt(rowstep(z)),kappa=r['kappa']))
    tab('controls.csv',rows)
    (BASE/'runs/data/extra_controls.json').write_text(json.dumps(traj,separators=(',',':'))+'\n')
    print('counterfactual',len(rows),'natural predecessors',len(set(q['natural_input']for q in rows)))

def dfe(s):
    def st(j):
        d=26*j+1 if s>0 else 20*j
        n=3*d+(1 if s>0 else 2)
        return (n,tuple((s*k)%n for k in [0,d,2*d])*2,(3,3,2,2,3,3))
    r=629 if s>0 else 451
    result=D.prove(st(1),st(2),r,3,s)
    assert (result['duration0'],result['duration_slope'])==((4348,2886) if s>0 else (2126,1380))
    assert not any(b%2 for a,b in result['durations'])
    # every compressed event relates the same tagged pairs. Nontrivial translations have even length.
    C=Counter(b for a,b in result['durations'])
    assert C==({0:518,26:111} if s>0 else {0:382,20:69}),C
    print('DFE',s,r,dict(C),result['counts'])
    return result

def walks():
    D.setlaw('G')
    (BASE/'runs/data/DFE_proof.json').write_text(json.dumps({s:dfe(s)for s in (1,-1)},separators=(',',':'))+'\n')
    frames=[];matches=[];guards=[]
    for w in ('09F6','06F9','0DFE','0DF6','09FE','0936','0D36','093E','0D3E'):
        for s in (1,-1):
            z0=M.parse(w);z=z0;named=by_name(w);hits=[]
            stop= (13046 if s==1 else 6378) if w=='0DFE' else 32
            anchor=[int(x,16)for x in w]
            for t in range(stop+1):
                ok=tagged(z,z0)
                if ok:
                    coord=[next(i for i,(_,a,_) in enumerate(z) if a==j) for j in range(3)]
                    gaps=[(coord[(i+1)%3]-coord[i])%len(z)-1 for i in range(3)]
                    matches.append(dict(word=w,sign=s,elapsed=t,length=len(z),gap01=gaps[0],gap12=gaps[1],gap20=gaps[2],masks=txt(z)))
                    if t:hits.append((t,len(z),gaps))
                if t<=32:
                    assert rot(txt(z))==rot(H.hx(named))
                    q=M.I(z);r=M.Q(q,1);y=M.L(r,1)
                    frames.append(dict(word=w,t=s*t,state=txt(z),length=len(z),after_I=txt(q),after_Q=txt(r),
                                       next_plus=txt(y),tagged_R=int(ok),pairs_F=' '.join('%s/%s'%(i,j)for m,i,j in z if m==15),
                                       mask_return=int(rot(txt(z))==rot(w)),name_return=int(H.equal(named,by_name(w)))))
                    named=(H.step if s==1 else H.undo)(named)
                if t<stop:z=M.step(z,s)[1]
            if w=='0DFE':
                expect=[(1443*j*j+19*j+2,78*j+4,[26*j,26*j,26*j+1]) if s>0 else
                        (690*j*j+56*j,60*j+2,[20*j-1,20*j-1,20*j+1]) for j in range(1,4)]
                assert hits==expect,(hits,expect)
                print('independent dense DFE',s,hits)
            if w=='06F9':assert hits==([(5,5,[0,0,2])] if s==1 else [])
            if w=='09F6':assert hits==[(t,4,[0,0,1])for t in range(3,33,3)]
            guards.append(dict(word=w,sign=s,steps=stop,dense_matches=len(hits),named_checks=33,first_return=hits[0][0] if hits else ''))
    tab('walk.csv',frames);tab('observed_returns.csv',matches);tab('direct_checks.csv',guards)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    full();variants();walks()
