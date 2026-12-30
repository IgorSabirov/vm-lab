"""Additional numerical diagnostic. Keep both original grids and refine every close call."""
from design import *
def select():
    keys={(int(r['seed']),int(r['sign']),r['pair'],int(r['prefix']))for r in read(ROOT/'out/2048/paths.csv')if r['contact']=='1'}
    data=[]
    for p,seed,s in it.product(range(4),range(90600,90604),(1,-1)):
        a,b=[{int(r['prefix']):float(r['d'])for r in read(ROOT/'study'/str(q)/f'{p}_{seed}_{s}.csv')}for q in [1024,2048]]
        assert set(a)==set(b)
        for k in a:
            if (seed,s,'%d/%d'%PAIRS[p],k)in keys:
                data.append([p,seed,s,k,a[k],b[k]])
    assert len(data)==len(keys)
    return [z for z in data if abs(z[-1])<=max(.001,abs(z[-1]-z[-2]))]
def main():
    lock()
    import loop
    from sim import MD,wrap,init
    import numpy as np
    out=[];md=MD(1/4096)
    for p,seed,s,key,c,f in select():
        i,j=PAIRS[p];x,v=init(seed,1,1)
        bits=bin(key)[3:]+'0'
        for bit in bits:
            if s==1:x,v,_=loop.free(md,x,v,s)
            vec=wrap(x[i]-x[j]);e=vec/np.linalg.norm(vec)
            d=float((v[i]-v[j])@e)
            if bit=='1':
                v[i]-=d*e;v[j]+=d*e
            if s==-1:x,v,_=loop.free(md,x,v,s)
        out.append(['%d/%d'%PAIRS[p],seed,s,key,len(bits),c,f,d,int(d*f>0)])
    md.close()
    save(ROOT/'out/thresholds.csv','pair seed sign prefix k d1024 d2048 d4096 same_sign',out)
    print(len(out),sum(r[-1]for r in out))
if __name__=='__main__':main()
