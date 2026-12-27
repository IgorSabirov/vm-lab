"""Full torus recheck of discovered maps. No outputs or cell transitions as input."""
from pathlib import Path
import numpy as np
import json,csv
assert __debug__
P=Path(__file__).resolve().parent
M=16
Y,X=np.mgrid[-M:M,-M:M]
mask=(abs(Y)>1)|(abs(X)>1)
wall=np.maximum(abs(Y),abs(X))==2
ext=(X!=0)|(Y!=0)

def make(s,phase=0):
    grid=np.zeros((32,32),np.uint8)
    grid[mask]=1+(((X[mask]//2)^(Y[mask]//2))&1)
    if phase: grid[mask]=3-grid[mask]
    grid[wall]=0
    grid[M-1:M+2,M-1:M+2]=np.array([int(v)for v in s.replace('*','0')]).reshape(3,3)
    a=np.stack([grid]*4)
    a[:,M,M]=np.arange(4)
    return a

def swap(z):
    return (z>>1)+2*(z&1)

def V(z,d=1,m=2):
    if d==-1:return swap(V(swap(z),1,m))
    x=z>>1
    n,s=(np.roll(x,k,axis=-2) for k in (-1,1))
    w,e=(np.roll(x,k,axis=-1) for k in (-1,1))
    diag=np.roll(n|s,1,axis=-1)|np.roll(n|s,-1,axis=-1)
    a=n+s+w+e
    q=(a>=1)&(a<=m)&(diag==0)
    return x+2*((z&1)^q)

def listed(z):
    return ''.join(map(str,z[:,M,M]))

def core(z):
    return ''.join(str(c)for c in z[M-1:M+2,M-1:M+2].ravel())

def trace(start,d,N,name):
    arr=make(start,int(name=="B"))
    all0=arr.copy()
    codes={}
    rows=[]
    no3=[[] for _ in range(4)]
    for t in range(N+1):
        if t:
            prev=arr
            arr=V(arr,d)
            assert np.array_equal(V(arr,-d),prev)
        assert np.array_equal(arr[:,mask],(swap(all0) if t%2 else all0)[:,mask])
        for c in range(4):
            if not np.any(arr[c]==3) and not arr[c,M,M]:
                no3[c].append(t)
        n=int(np.any(arr[:,ext]!=arr[0,ext],axis=0).sum())
        if not n:
            assert sorted(listed(arr))==list('0123')
            bg=core(arr[0])
            bg=bg[:4]+'*'+bg[5:]
            codes[t]={'word':listed(arr),'core':bg,'outside_back':bool(np.array_equal(arr[0,ext],all0[0,ext]))}
        rows.append([name,d,t,listed(arr),n]+list(map(core,arr)))
    assert np.array_equal(arr,all0)
    back=[min((N-t for t in ts if t!=N),default=None) for ts in no3]
    return {'key':name,'grid':start,'direction':d,'common':codes,'prior_blank_no3':back},rows

def compose(a,b):
    return ''.join(a[int(i)] for i in b)

def Jnum(w):
    assert '0' not in w
    return sum((0,1,-1)[(int(y)-int(x))%3] for x,y in zip(w,w[1:]+w[:1]))

def main():
    raw=next(r for r in json.loads((P/'all_times.json').read_text()) if r['mode']==2 and not r['periodic'])
    candidates=raw['multiple_clean_times']
    k=max(len(v['events'])for v in candidates)
    seq=min((v for v in candidates if len(v['events'])==k),key=lambda v:(v['events'][0][0],v['start']))
    A=seq['start']
    B=seq['events'][0][-1]
    assert A!=B
    N=seq['period']
    ret=[]
    with (P/'full_trajectory.csv').open('w') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(['start','dir','t','centre','different_external_sites','core0','core1','core2','core3'])
        for name,g in [('A',A),('B',B)]:
            for d in (1,-1):
                data,rows=trace(g,d,N,name)
                writer.writerows(rows)
                words=[''.join(info['word'][j]for t,info in data['common'].items() if t<N)for j in range(1,4)]
                data.update(words=words,J_scaled=[Jnum(w)for w in words])
                ret.append(data)
    ap,am,bp,bm=[r['common'] for r in ret]
    assert [[t,e['word'],e['core']] for t,e in ap.items() if t]==seq['events']
    assert all(am[t]==ap[N-t] for t in am) and all(bm[t]==bp[N-t] for t in bm)
    for f in (ap,bp):
        assert all(e['outside_back']==(e['core']==f[0]['core'] and t%2==0) for t,e in f.items())
    a,b=list(ap)[1],list(bp)[1]
    r=a+b
    C,D=ap[a]['word'],bp[b]['word']
    assert a%2==b%2==1 and N==2*r
    assert np.array_equal(swap(make(A)),make(B,1)[[0,2,1,3]])
    for src,t,target,p in ((make(A),a,make(B,1),C),(make(B,1),b,make(A),D)):
        for _ in range(t):src=V(src)
        assert np.array_equal(src,target[list(map(int,p))])
    U,W=ap[r]['word'],bp[r]['word']
    assert U==compose(D,C) and W==compose(C,D)
    assert D==''.join(str((c>>1)+2*(c&1))for c in range(4))
    assert compose(compose(D,U),D)==W
    assert compose(U,W)!=compose(W,U)
    assert all(e['core']==B for e in [ap[a],ap[N-b]])
    assert all(e['core']==A for e in [bp[b],bp[N-a]])
    short=[]
    for entry in raw['counts']:
        if entry['direction']==1 and entry.get('returns_to_same_background') and entry['word'][-1]!='3':
            t,ctx,ctx1,p=entry['first']
            assert ctx1==ctx
            for d in [1,-1]:
                data,_=trace(ctx,d,p,'short')
                assert data['common'][t]['word']==entry['word'] and data['common'][t]['outside_back']
                short.append(data)
    data=dict(A=A,B=B,full=ret,C=C,D=D,U=U,W=W,a=a,b=b,return_time=r,period=N,short=short)
    (P/'verified.json').write_text(json.dumps(data,indent=2)+'\n')
    print(A,B,N,a,b,C,D,U,W)
    for r in ret+short:print(r['key'],r['direction'],r['grid'],r['prior_blank_no3'],r.get('words'),r.get('J_scaled'))
if __name__=='__main__': main()
