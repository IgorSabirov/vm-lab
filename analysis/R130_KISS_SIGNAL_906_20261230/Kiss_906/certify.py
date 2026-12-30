"""Verify exact affine infinite tails and projection hits, both signs, without using a time cutoff."""
from pathlib import Path
import json, sys, csv, itertools, multiprocessing as mp
from collections import Counter
from search import D, family
import dense as M
BASE=Path(__file__).resolve().parent

def txt(z):return ''.join('%X'%m for m,_,_ in z)
def tab(name,rows):
    with (BASE/'runs/data'/name).open('w') as f:
        wr=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n')
        wr.writeheader();wr.writerows(rows)
def ix(z):return ''.join(str((m&1)+2*bool(m&4)) for m,i,j in z if i is not None)+''.join(str((m>>1&1)+2*bool(m&8))for m,i,j in z if j is not None)
def fixed_skeleton(y,s,c0):
    # At a reverse pre-I slice y of time t we check I(y), the state at -(t+1).
    # The target has three co-occupied positions with their original port tags and colours.
    # I(target) separates only masks 3 and C. It cannot merge two co-occupied vertices.
    n,x,c=y
    if c!=c0:return False
    for i in range(3):
        j=3+i
        split=s<0 and c[i]==c[j]!=3
        if not split:
            if not x[i]==x[j]:return False
        else:
            # x increases in the reverse reading direction. A follows B in reversed 12.
            a,b=(i,j) if c[i]==1 else (j,i)
            if not D.mod(x[a]-x[b],n)==1:return False
            if any(x[i]==x[l] for l in range(3,6)) or any(x[j]==x[l] for l in range(3)):return False
    # The A and B orders are separately preserved by the law. The three pairs keep their order.
    return True

def tagged(z,z0):
    v=[q for q in z if q[0]];u=[q for q in z0 if q[0]]
    return len(v)==len(u) and any(u==v[k:]+v[:k] for k in range(len(v)))
def project(z,s):
    n=len(z);pos={};col={}
    for i,(m,a,b) in enumerate(z):
        if a!=None:pos[a]=s*i;col[a]=(m&1)+2*bool(m&4)
        if b!=None:pos[b+3]=s*i;col[b+3]=(m>>1&1)+2*bool(m&8)
    return n,tuple((pos[i]-pos[3])%n for i in range(6)),tuple(col[i] for i in range(6))
def fpair(y):
    n,x,c=y
    return {(i,j)for i in range(3) for j in range(3)if c[i]==c[j+3]==3 and x[i]==x[j+3]}
def control(w,s,steps=96):
    z=z0=M.parse(w);_,y=D.start(w,s)
    seen=0
    for t in range(steps):
        pre,z1=M.step(z,s)
        want=z if s>0 else z1
        assert y==project(pre,s)
        assert fixed_skeleton(y,s,project(z0,1)[2])==tagged(want,z0)
        assert fpair(y)=={(a,b) for m,a,b in want if m==15}
        z=z1
        dt,y,_=D.tick(y,3,s);seen+=1
        if dt>1:
            for k in range(1,dt):
                pre,z1=M.step(z,s);want=z if s>0 else z1
                assert not tagged(want,z0) and not any(m==15 for m,a,b in want)
                z=z1;seen+=1
    return seen

def run(a):
    D.setlaw('G')
    w,s=a['word'],a['sign']
    p,y=D.start(w,s);assert p==3
    c0=D.start(w,1)[1][2];t=0;ini=y
    cnt=control(w,s);hits=[]
    z=M.parse(w);pre=M.L(z,-1)
    row=dict(word=w,sign=s,pre_L=txt(pre),P=''.join(str(m&3)for m,_,_ in pre),X=''.join(str(m>>2)for m,_,_ in pre),dense_ticks=cnt)
    while t<a['anchor']:
        if (t or s<0) and fixed_skeleton(y,s,c0):hits.append([t+(s<0),y[0]])
        dt,y,_=D.tick(y,3,s);t+=dt
    assert t==a['anchor']
    if 'bounded_period' in a:
        assert t==0
        for k in range(1,a['bounded_period']+1):
            dt,y,_=D.tick(y,p,s);assert dt==1 and (y==ini)==(k==3)
        row.update(kind='cycle',period=3,kappa='0',anchor=0,n0=4,dL=0,duration=3,dduration=0,
                   events='',F_pairs='',F11_per_block='',prefix_R='[]',block_R='cycle',first_R=3)
        return row,a
    r=a['period_blocks'];z=y;dtot=0
    for k in range(r):
        dt,y,_=D.tick(y,p,s);dtot+=dt
    cert=D.prove(z,y,r,p,s)
    assert cert['duration0']==dtot and cert['duration_slope']>0
    # A second symbolic pass along the block tests the tagged projection R.
    aff=D.Aff
    q=(aff(z[0],y[0]-z[0]),tuple(aff(i,j-i)for i,j in zip(z[1],y[1])),z[2])
    dt=aff(0);bh=[];fx=Counter()
    for j in range(r):
        if fixed_skeleton(q,s,c0):
            bh.append([dt.a+(s<0),dt.b,q[0].a,q[0].b])
        fx.update(fpair(q))
        u,q,_=D.tick(q,p,s);dt+=u
    assert dt.a==dtot and dt.b==cert['duration_slope']
    assert list(fx[i,j]for i in range(3)for j in range(3))==[sum(e[2]=='F' for e in ar) for ar in cert['contacts']]
    first=hits[0][0] if hits else (t+bh[0][0] if bh else '')
    row.update(kind='growth',period='',kappa=cert['kappa'],anchor=t,n0=z[0],dL=cert['delta_L'],duration=dt.a,dduration=dt.b,
               events=sum(fx.values()),F_pairs=len(fx),F11_per_block=fx[1,1],prefix_R=json.dumps(hits),block_R=json.dumps(bh),first_R=first)
    return row,dict(**a,state=z,**{k:v for k,v in cert.items() if k!='period_blocks'})
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    a=json.loads((BASE/'anchors.json').read_text())
    assert [(d['word'],d['sign'])for d in a]==family() and len(set(family()))==194
    with mp.Pool(4)as pool:
        results=pool.map(run,a,chunksize=1)
    rows,cert=zip(*results)
    tab('classification.csv',rows)
    (BASE/'runs/data/affine.json').write_text(json.dumps(cert,separators=(',',':'))+'\n')
    u={}
    for s in (1,-1):
        batch=[r for r in rows[:162] if r['sign']==s];gr=[r for r in batch if r['kind']=='growth']
        assert len(gr)==80 and len(batch)==81
        assert all((r['kind']=='cycle')==(r['P']=='0303' and r['X']=='0132')==(r['word']=='09F6')for r in batch)
        u[s]={'growth':len(gr),'cycle':len(batch)-len(gr),'F_any_infinite':sum(r['events']>0 for r in gr),'F_center_infinite':sum(r['F11_per_block']>0 for r in gr),
              'R_ever':sum(r['first_R']!='' for r in gr),'R_infinite':sum(r['block_R']!='[]' for r in gr),
              'R_ever_words':[r['word']for r in gr if r['first_R']!=''],'P_only':sum(r['P']=='0303' for r in batch),'X_only':sum(r['X']=='0132'for r in batch)}
    u['total_dense_ticks']=sum(r['dense_ticks']for r in rows)
    print(json.dumps(u,indent=2))
    (BASE/'runs/data/summary.json').write_text(json.dumps(u,indent=2)+'\n')
