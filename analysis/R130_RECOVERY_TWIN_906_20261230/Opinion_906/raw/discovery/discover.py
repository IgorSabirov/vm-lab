"""Blind discovery of affine candidates using only the step, labels and carrier colours.
Search trace is generated from scratch. Tables of old certificates are not loaded here.
"""
from pathlib import Path
import csv,gzip,sys,collections,itertools
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root/'split_release'/'laws'))
from induct import start, tick, prove, setlaw
def discover(w,s,law,cap=131072):
    setlaw(law)
    p,x=start(w,s);hist=[x];ts=[0];memo={x:0};attempts=0
    t=0
    for i in range(1,cap+1):
        dt,x,_=tick(x,p,s);t+=dt
        if x in memo:
            a=memo[x];return (i,attempts,a,ts[a],i-a,0,t-ts[a],0,0,'period',0)
        memo[x]=i
        hist.append(x);ts.append(t)
        if i<8 or i&(i-1):continue
        n,pos,c=x
        for r in range(1,i//2+1):
            v=hist[i-r]
            if v[2]!=c or n<=v[0]:continue
            a=i-2*r;u=hist[a]
            if u[2]!=c or u[0]+n!=2*v[0] or ts[a]+t<2*ts[i-r]:continue
            if any(z+y!=2*m for z,m,y in zip(pos,v[1],u[1])):continue
            attempts+=1
            try:res=prove(u,v,r,p,s)
            except AssertionError:continue
            assert res['duration0']==ts[i-r]-ts[a] and res['duration_slope']==ts[i]+ts[a]-2*ts[i-r]
            if res['duration_slope']==0:
                from fractions import Fraction
                cls,k='linear',str(Fraction(res['delta_L'],res['duration0']))
            else:cls,k='root',res['kappa']
            return (i,attempts,a,ts[a],r,res['delta_L'],res['duration0'],res['duration_slope'],res['passages_per_pair'],cls,k)
    return (cap,attempts,*['']*7,'unresolved','')
def tasks():
    for l in 'FYVXSG':
        for s in (1,-1):
            for w in ('3','33','2330','2303','23302330','906','906834'):
                yield ('main',l,w,s)
    for n in range(1,5):
        for c in itertools.product('0123',repeat=n):
            w=''.join(c)
            if not set(w)&set('13') or not set(w)&set('23'):continue
            if any(w[i:]+w[:i]<w for i in range(1,n)):continue
            if any(w in (z+z) and len(w)==len(z) for z in ['3','33','2330','2303']):continue
            for s in (1,-1):yield ('extra','G',w,s)
def run(trials,f,limit=131072):
    with open(f,'w') as dst:
        o=csv.writer(dst);o.writerow('batch law word sign search_steps attempts anchor_step anchor_t block_steps g b d h mode value'.split())
        for group,l,w,s in trials:
            ans=discover(w,s,l,limit)
            print(group,l,w,s,ans,flush=True)
            o.writerow((group,l,w,s,*ans));dst.flush()
if __name__=='__main__':run(tasks(),sys.argv[1])
