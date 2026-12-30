"""Matched starts, exact trajectories and controls. Readers see outputs only."""
from pathlib import Path
import sys,csv
from itertools import product
from collections import Counter
from patch import cols,actual,D,mask,diff,B
from tables import save,read
import Hybrid_906 as model
def text(z):return ''.join('%X'%m for m,_,_ in z)
def cyc(w):return min(w[i:]+w[:i] for i in range(len(w)))
def geo(z):return cyc(''.join(str(int(bool(m&5))+2*int(bool(m&10)))for m,_,_ in z))
def route(z):return tuple((a,b) for _,a,b in z)
def timepath(w,s,steps,original=False):
    z=D.parse(w)
    if original:y=model.named(tuple(int(c,16) for c in w))
    yield 0,'0',z
    for h in range(1,steps+1):
        for op in ('IQL' if s==1 else 'LQI'):
            z=D.I(z) if op=='I' else D.Q(z,s) if op=='Q' else D.L(z,s)
            yield s*h,op,z
        if original:
            y=(model.step if s==1 else model.undo)(y)
            assert cyc(model.hx(y))==cyc(text(z))
def hit(x,p):
    a=0 if p[0]=='A' else 1
    m=next(v[0] for v in x if v[a+1]==p[1])
    return int(bool(m&5) and bool(m&10))
def board(w):return ''.join('09'+z+'6' for z in w)
def H(z):
    rows=[((m&1)+((m>>1)&2),((m>>1)&1)+((m>>2)&2)) for m,_,_ in z]
    n=len(rows);tot=0
    for i,(a,b) in enumerate(rows):
        if not a or not b:continue
        left,r=rows[(i+1)%n]
        if not r or len({a,b,r})!=2:continue
        for k in [2,3]:
            ok=(left==r) if k==2 else (not left and rows[(i+2)%n]==(r,0))
            tot+=int(ok and rows[(i+k)%n]==(b,a))
    return tot
def factorial():
    rows=[]
    for d in [*range(2,11),16,32]:
        for s,j in product([-1,1],range(1,d)):
            a=('A',3*((s*j)%d)+1);b=('B',1)
            edge=3*j+(s==1);warn=3*j-2
            base=None
            for ac,bc in product(range(1,4),repeat=2):
                w=['F']*d;w[0]=mask(3,bc);w[(s*j)%d]=mask(ac,3)
                win=''.join(w); gate=ac==bc and ac!=3
                path=[];alarms=[];together=[]
                for t,op,z in timepath(board(win),s,edge):
                    if abs(t)==edge and op=='I':
                        assert (('S',a[1],b[1]) in set(actual(prev,True)))==gate
                        assert len(z)==4*d+gate
                        break
                    if op=='Q' and (a[1],b[1]) in route(z):together.append(t)
                    if op==('L' if s>0 else 'I') and H(z):alarms.append(t)
                    path.append(route(z));prev=z
                assert together==[s*3*j]
                if base is None:base=path
                assert base==path
                assert alarms[:1]==([s*warn] if gate else []),(s,j,win,alarms)
                rows.append([d,s,j,win,ac,bc,s*warn if gate else 0,together[0],s*edge,len(alarms),int(gate)])
    save('results/factorial.csv','d sign shift centers A B first_H first_common_Q I_time nonzero_H_frames split',rows)
    print('3x3 tests',len(rows),sum(x[-1] for x in rows))
def hidden():
    rows=[];summary=[]
    for s,words in [(1,['1B4124','1B4184','5B4124','5B4184']),(-1,['960F1','960D1','C60F1','C60D1'])]:
        final=5 if s>0 else 4
        log=[list(timepath(w,s,final,True)) for w in words]
        event=next(i for i,(t,op,z) in enumerate(log[0]) if t==s*final and op=='I')
        tr=['']*4
        for i in range(event+1):
            z=[q[i][2] for q in log];t,op=log[0][i][:2]
            if i<event:assert len({geo(v) for v in z})==1
            assert all(H(v)==0 for v in z)
            if op=='L':
                for k,v in enumerate(z):tr[k]+=str(hit(v,('A',0)))
            for k,v in enumerate(z):
                rows.append([s,words[k],t,op,text(v),geo(v),len(v),cols(v)['A',0],cols(v)['B',0],tr[k],H(v)])
        for k,q in enumerate(log):
            pre=q[event-1][2];post=q[event][2]
            assert (0,0) in route(pre) and cols(pre)['B',0]==1
            gate=('S',0,0) in set(actual(pre,True))
            assert gate==(k==(0 if s>0 else 3))
            assert len(post)==len(pre)+int(gate)
            summary.append([s,words[k],tr[k],text(pre),cols(pre)['A',0],cols(pre)['B',0],int(gate),text(post),text(q[-1][2]),len(q[-1][2])])
    save('results/hidden.csv','sign word contacts pre_I A0 B0 split after_I full_step length',summary)
    save('results/hidden_paths.csv','sign word t op state Gamma length A0 B0 contacts H',rows)
    print('unequal populations',len(summary))
def controls():
    # Use each original named event, retaining the other active events.
    out=[];raw=[]
    for r in read('control/events.csv'):
        s=int(r['sign']);tau=abs(int(r['exit']));d=int(r['d'])
        a=('A',int(r['A']));b=('B',int(r['B']));r0=int(r['initial'])
        w=r['w'];src=cols(D.parse(board(w)));group=[]
        for ac,bc in [(r0,r0),(3,r0),(r0,3),(3,3)]:
            tmp=dict(src);tmp[a]=ac;tmp[b]=bc
            w1=''.join(mask(tmp['A',i],tmp['B',i])for i in range(1,d*3,3))
            assert set(w1)<=set('679BDEF')
            group.append(w1)
        log=[list(timepath(board(word),s,tau+4)) for word in group]
        first=None;use=None;opgate=None;newids='';useids=''
        for i,stage in enumerate(zip(*log)):
            t,op=stage[0][:2];z=[x[2] for x in stage]
            detailed=d==2
            if op=='I' and abs(t)>=tau:
                hits=list(actual(prev[0],True))
                if abs(t)==tau:
                    flags=[int(('S',a[1],b[1]) in set(actual(y,True)))for y in prev]
                    assert flags==[1,0,0,0]
                    opgate=True
                elif use is None:
                    q=diff(prev,{a,b})
                    active=[(m,j,k)for m,j,k in hits if ('A',j) in q or ('B',k) in q]
                    if active:
                        use=t
                        useids=' '.join(f'{m}A{j}B{k}'for m,j,k in active)
            if not opgate:
                assert len(set(route(y) for y in z))==1 and not diff(z,{a,b})
            if op==('I' if s<0 else 'L') and first is None:
                q=diff(z,{a,b})
                if q:
                    first=t; assert len(q)==2
                    newids=' '.join(f'{p}{i}' for p,i in sorted(q))
            if detailed:
                raw.append([s,w,a[1],b[1],t,op,*map(text,z),geo(z[0]),geo(z[3]),H(z[0]),H(z[3]),
                            ' '.join(f'{p}{k}={u}/{v}'for (p,k),(u,v)in sorted(diff(z,{a,b}).items()))])
            prev=z
        assert first==s*(tau+{(1,1):1,(1,2):0,(-1,1):2,(-1,2):4}[s,r0])
        assert use==s*(tau+(3 if s==1 else 4))
        out.append([d,s,*group,a[1],b[1],r0,s*tau,first,newids,use,useids])
    save('results/matched.csv','d sign w A3 B3 both3 A B colour exit first_other other_ids first_use acting_pairs',out)
    save('results/paths49.csv','sign w A B t op original A3 B3 both3 Gamma0 Gamma33 H0 H33 exact_colours',raw)
    print('matched trajectories',len(out))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('use assertions')
    hidden();controls();factorial()
