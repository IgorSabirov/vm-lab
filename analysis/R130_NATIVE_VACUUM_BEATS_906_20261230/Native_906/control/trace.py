#!/usr/bin/env python3
"""Passive audit of original named Hybrid_906. No carrier ID enters a state update."""
import csv,hashlib,importlib.util,sys
from itertools import product
from pathlib import Path
from collections import Counter
HERE=Path(__file__).resolve().parent
sys.dont_write_bytecode=True
src=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else HERE.parent/'source'/'Hybrid_906.py'
loader=importlib.util.spec_from_file_location('hybrid_control_source',src)
H=importlib.util.module_from_spec(loader)
loader.loader.exec_module(H)
def init(w):
    x=H.named(tuple(int(m,16) for z in w for m in '09'+z+'6'))
    d=len(w)
    ids=tuple(t for i in range(d) for t in ((-1,-1),(3*i,3*(d+i)),(3*i+1,3*(d+i)+1),(3*i+2,3*(d+i)+2)))
    return x,ids

def colour(m,k):
    m>>=k
    return (m&1)+2*bool(m&4)

def traceI(x,y,ids):
    # The original H.interact has already computed y. Follow only the
    # addresses. Each port goes to one unsplit, child or joined address.
    loc={u:i for i,(u,m) in enumerate(y)}
    assert len(loc)==len(y)
    z=[[-1,-1]for _ in y]
    for i,(u,m)in enumerate(x):
        if u in loc:
            z[loc[u]]=list(ids[i]);continue
        if m in (3,12):
            for k,a in enumerate(ids[i]):
                h=H.left(u) if k==(m==12) else H.right(u)
                z[loc[h]][k]=a
        else:
            assert m in (1,2,4,8)
            h=H.join(u,x[(i+1)%len(x)][0]) if m in (1,8) else H.join(x[i-1][0],u)
            k=int(m in (2,8))
            z[loc[h]][k]=ids[i][k]
    return tuple(map(tuple,z))

def capture(x,ids,d):
    assert len(x)==len(ids)
    positions=[-1]*(6*d);c=[0]*(6*d)
    for i,(pair,(u,m))in enumerate(zip(ids,x)):
        for k,a in enumerate(pair):
            v=colour(m,k)
            assert (a>=0)==bool(v)
            if a>=0:
                assert a//(3*d)==k and positions[a]<0
                positions[a]=i;c[a]=v
    assert min(c)>0
    return x,ids,tuple(positions),tuple(c)

def advance(current,s,t,d):
    x,ids,_,_=current
    for tag in ('IQL' if s==1 else 'LQI'):
        if tag=='I':
            y=H.interact(x,H.EPS)
            ids=traceI(x,y,ids)
        elif tag=='Q':
            y=H.transport(x,2,inverse=(s<0))
            ids=tuple((ids[i][0],ids[(i+1)%len(ids)][1]) if s<0
                      else (ids[(i+1)%len(ids)][0],ids[i][1])for i in range(len(ids)))
        else:
            y=H.layer(x,inverse=(s<0))
        x=y
        yield (t,tag,capture(x,ids,d))

def trajectory(w,s):
    d=len(w);x,ids=init(w)
    u=capture(x,ids,d)
    frames=[(0,'0',u)]
    for i in range(1,3*d+1):
        t=i*s
        frames.extend(advance(u,s,t,d))
        v=frames[-1][2]
        # Independent direct call of the same original public API.
        assert v[0]==(H.step if s>0 else H.undo)(u[0])
        u=v
        if len(u[0])!=d*(3 if t%3==2 else 4):
            return frames,t
    return frames,0

def crossing(w,s,controls,events):
    d=len(w); f,exit=trajectory(w,s)
    # Identify the first nonstandard interaction before inspecting colours.
    stop=next((i for i,(t,o,v)in enumerate(f)if t==exit and o=='I'),len(f)) if exit else len(f)
    ordinary=controls['F']
    # Compare names and every labelled route to the fully stable control.
    # For arithmetic use the homogeneous word z_i^d for each original block i.
    ctrl=[controls[w[(k//3)%d]] for k in range(6*d)]
    nL=0
    for i,(t,o,(x,tags,pos,cols))in enumerate(f[:stop]):
        bt,bo,(bx,btags,bpos,bcols)=ordinary[i]
        assert (t,o)==(bt,bo)
        assert tags==btags and pos==bpos
        assert tuple(a for a,b in x)==tuple(a for a,b in bx)
        assert all(cols[k]==ref[i][2][3][k] for k,ref in enumerate(ctrl))
        if o=='L':
            nL+=1
            prev=f[i-1][2][3]
            for k in range(1,6*d,3):
                assert -1 not in tags[pos[k]]
                assert cols[k]==1+(prev[k]-1+s)%3
    if exit:
        assert stop<len(f)
        pre=f[stop-1][2]
        initial=f[0][2][3]
        # Read the extra splits from actual carrier identities at the first changed I.
        causes=[]
        for k,(a,b)in enumerate(pre[1]):
            if min(a,b)>=0 and a%3==b%3==1 and pre[0][k][1] in (3,12):
                causes.append((a,b,k))
        assert len(causes)==len(f[-1][2][0])-4*d
        for a,b,k in causes:
            i=next(i for i,(_,_,v)in enumerate(f[:stop]) if v[2][a]==v[2][b])
            t,op,(x,ids,pos,c)=f[i]
            assert op=='Q'
            px,pi,pp,pc=f[i-1][2]
            # Distance +1 means A is one place to the right of B.
            assert (pp[a]-pp[b])%len(px)==s%len(px)
            left,right=(pp[b],pp[a])if s==1 else (pp[a],pp[b])
            edge='%X|%X'%(px[left][1],px[right][1])
            hit=x[pos[a]][1]; before=pre[0][k][1]
            after=f[stop][2];out='|'.join('%X'%after[0][j][1]for j in sorted((after[2][a],after[2][b])))
            assert after[2][a]!=after[2][b]
            q=initial[a];shift=(exit-(s==1))//3
            assert q==initial[b] and q in (1,2)
            assert (a//3-(b-3*d)//3)%d==shift%d
            assert t==3*shift and before==(3 if q==1 else 12)
            assert hit==((15 if q==1 else 3) if s==1 else before)
            assert out==('1|2' if q==1 else '8|4')
            joint_L=sum(o=='L' and z[2][a]==z[2][b] for _,o,z in f[:stop])
            assert joint_L==int(s==1)
            complete=next((f[j][0]for j in range(0,stop,3)if f[j][2][2][a]==f[j][2][2][b]),0)
            assert complete==(t if s==1 else 0)
            events.append([w,d,s,exit,a,b-3*d,q,t,op,edge,'%X'%hit,joint_L,complete,'%X'%before,out])
    return [w,d,s,exit,stop-1,nL,2*d*nL,6*d*nL,len(causes)if exit else 0]

def save(name,names,rows):
    with (HERE/name).open('w',encoding='utf8',newline='')as fp:
        w=csv.writer(fp,lineterminator='\n');w.writerow(names.split());w.writerows(rows)
def main():
    if not __debug__:raise RuntimeError('Run without -O')
    sources='679BDEF';runs=[];events=[]
    for d in range(2,5):
        for s in (-1,1):
            ref={}
            for z in sources:
                control,t=trajectory(z*d,s)
                assert not t
                ref[z]=control
            for w in product(sources,repeat=d):
                runs.append(crossing(''.join(w),s,ref,events))
            print(d,s,len(runs),len(events),flush=True)
    assert len(runs)==2*sum(7**d for d in (2,3,4))
    for d in (2,3,4):
        for s in (-1,1):
            r=[v for v in runs if v[1:3]==[d,s]]
            assert len(r)==7**d and len({v[0] for v in r})==7**d
            assert sum(v[3]==0 for v in r)==2*4**d+2*3**d-4*2**d+1
    assert Counter((v[2],v[6],v[9]) for v in events)=={
        (1,1,'F|F'):1215,(1,2,'7|B'):1215,(-1,1,'9|6'):1215,(-1,2,'C|C'):1215}
    save('runs.csv','w d sign exit prior_substeps L_layers central_updates all_updates extra_splits',runs)
    save('events.csv','w d sign exit A B initial first_step first_substep edge_before_Q at_Q joint_L full_slice pre_I post_I',events)
    count=Counter((r[1],r[2],r[3],r[6],r[7],r[9],r[10],r[11],r[12],r[13],r[14])for r in events)
    save('stages.csv','d sign exit initial first_step edge_before_Q at_Q joint_L full_slice pre_I post_I count',[list(k)+[v]for k,v in sorted(count.items())])
    print('Inputs, exits, splits',len(runs),sum(r[3]!=0 for r in runs),len(events))
    print('Substeps, layers, central and all colour updates',*[sum(r[i]for r in runs)for i in range(4,8)])
    print('Source SHA-256',hashlib.sha256(src.read_bytes()).hexdigest())
if __name__=='__main__':main()
