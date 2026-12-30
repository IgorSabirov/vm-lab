"""History-free readout tests and bidirectional search. Labels are passive."""
from pathlib import Path
import csv,sys,itertools,json
from collections import defaultdict,Counter
from source import dense as D,Hybrid_906 as H
D.law='G'
BASE=Path(__file__).resolve().parent
out=BASE/'data'
def save(name,rr):
    with open(out/(name+'.csv'),'w')as f:
        w=csv.DictWriter(f,fieldnames=rr[0],lineterminator='\n');w.writeheader();w.writerows(rr)
def flat(x):return ''.join(map(str,x))
def text(z):return ''.join('%X'%m for m,i,j in z)
def start(w):return D.parse('09'+w[0]+'609'+w[1]+'6')
def mask(z):return H.cyclic(flat(int(bool(m&5))+2*bool(m&10)for m,i,j in z))
def split(z):
    y={};c={}
    for k,(m,i,j) in enumerate(z):
        if i!=None:y[i]=k;c[i]=(m&1)+2*bool(m&4)
        if j!=None:y[j+6]=k;c[j+6]=(m>>1&1)+2*bool(m&8)
    return (len(z),tuple((y[l]-y[6])%len(z) for l in range(12))),tuple(c[l]for l in range(12))
def diff(c,d):return tuple(i for i,(a,b)in enumerate(zip(c,d)) if a!=b)
def tags(v):return ' '.join(('A' if i<6 else 'B')+str(i%6) for i in v)
def tagged_mask(z):return str(split(z)[0][1])
def go(z,s):return D.step(z,s)[1]
def paint(z,j,val):
    ans=[]
    for m,a,b in z:
        if a==j and j<6:m=m&10|(0,1,4,5)[val]
        if j>=6 and b==j-6:m=m&5|(0,2,8,10)[val]
        ans.append((m,a,b))
    return ans
def triplet(z,j,s):
    return flat(split(go(paint(z,j,k),s))[1][j] for k in (1,2,3))
def gate(z,s,who):
    # Only in a control, reverse the XOR bit on the two tracked carriers for one update.
    mid=D.Q(D.I(z),1) if s>0 else z
    y=D.L(mid,s);new=[]
    for (m,a,b),(k,_,_) in zip(mid,y):
        if a is not None and a in who:k^=m&(4 if s>0 else 1)
        if b is not None and b+6 in who:k^=m&(8 if s>0 else 2)
        new.append((k,a,b))
    return new if s>0 else D.I(D.Q(new,-1))
def build(T=48):
    rows=[];cand=[];evol={};stats=[]
    W=[''.join(v)for v in itertools.product('679BDEF',repeat=2)]
    for s in (1,-1):
        history={}
        for w in W:
            z=start(w);y=H.named(tuple(m for m,a,b in z));history[w]=[]
            for t in range(T+1):
                assert H.cyclic(H.hx(y))==H.cyclic(text(z))
                g,c=split(z)
                rows.append(dict(centres=w,sign=s,t=t*s,length=len(z),word=text(z),colours=flat(c),positions=str(g[1]),Gamma=mask(z)))
                history[w].append((g,c,z));evol[w,s,t]=z
                y=(H.step if s>0 else H.undo)(y);z=go(z,s)
        for t in range(1,T):
            for a,b in itertools.combinations(W,2):
                u,v=history[a],history[b]
                if u[t][1]!=v[t][1]:continue
                assert u[t][0]!=v[t][0]
                old=diff(u[0][1],v[0][1]);new=diff(u[t+1][1],v[t+1][1])
                if not new:continue
                common=set(old)&set(new)
                cand.append(dict(sign=s,t=t*s,a=a,b=b,inputs=tags(old),outputs=tags(new),overlap=len(common),nin=len(old),
                                 full_feedback=int(len(common)==len(old)),same_rotation=int(H.cyclic(text(u[0][2]))==H.cyclic(text(v[0][2]))),
                                 same_occupancy=int(mask(u[t][2])==mask(v[t][2]))))
        valid=[r for r in cand if r['sign']==s and r['full_feedback'] and not r['same_rotation']]
        top=min(valid,key=lambda r:(r['nin'],abs(r['t']),r['a'],r['b']))
        stats.append(top)
    save('matches',cand);save('traces',rows)
    print('Matched by all 12 colours, separate geometry, differing outcomes',len(cand),'top',stats)
    assert [(q['t'],q['a'],q['b'])for q in stats]==[(18,'7B','FF'),(-22,'7B','DE')]
    return evol,stats,W
def controls(evol,stats,W):
    path=[];tests=[];responses=[];effect=[];truth=[]
    for r in stats:
        t=abs(r['t']);s=r['sign'];u,v=r['a'],r['b']
        ids=diff(split(start(u))[1],split(start(v))[1])
        assert ids==(4,7)
        for w in W:
            z=evol[w,s,t]; c=split(z)[1]
            responses.append(dict(centres=w,time=s*t,geometry=mask(z),ell=len(z),a4=c[4],b1=c[7],a_response=triplet(z,4,s),b_response=triplet(z,7,s)))
        for w in (u,v):
            z=evol[w,s,t]
            for a,b in itertools.product((1,2,3),repeat=2):
                temp=paint(paint(z,4,a),7,b)
                q=go(temp,s);o=split(q)[1]
                assert (o[4],o[7])==tuple(int(triplet(z,k,s)[x-1])for k,x in zip(ids,(a,b)))
                tests.append(dict(centres=w,time=s*t,input_pair=str(a)+str(b),output_pair=str(o[4])+str(o[7]),test_word=text(temp),result=text(q)))
            orig=go(z,s);ctrl=gate(z,s,ids)
            for j in range(1,17):
                g,c=split(orig);h,k=split(ctrl)
                path.append(dict(centres=w,time=s*t,elapsed=j,step=s*(t+j),baseline=text(orig),control=text(ctrl),
                                changed=tags(diff(c,k)),diff_tagged=int(g!=h),diff_Gamma=int(mask(orig)!=mask(ctrl))))
                if j==1:assert diff(c,k)==ids
                if mask(orig)!=mask(ctrl):break
                orig,ctrl=go(orig,s),go(ctrl,s)
            assert mask(orig)!=mask(ctrl)
            effect.append(dict(centres=w,t=s*t,next=s*(t+1),reentry=s*(t+j),real=len(orig),control=len(ctrl)))
            g,c=split(z);y=go(z,s)
            truth.append(dict(centres=w,time=s*t,word=text(z),n=len(z),colour=flat(c),
                             input_pair=flat(c[k]for k in ids),output_pair=flat(split(y)[1][k]for k in ids),
                             images=triplet(z,4,s),next_word=text(y),coords=' '.join(map(str,g[1]))))
    for name,rr in [('readout',truth),('controls',path),('gate_effect',effect),('probe',tests),('all_response',responses)]:save(name,rr)
    print(truth,effect)
    for row in csv.DictReader(open(out/'snapshots.csv')):
        t=int(row['t']);k=row['centres'];v=evol[k,1 if t>=0 else -1,abs(t)]
        assert row['occupancy']==mask(v)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('do not use -O')
    controls(*build())
