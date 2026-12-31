from extra import *
from itertools import combinations
sys.path.insert(0,'../cavity')
from fill import backfill
def recover():
    x,v,ids,masks,_,centers,R,C=initial()
    x=x[:794];ids=ids[:794]
    sites=[set(map(int,(r['center']+' '+r['sites']).split())) for r in csv.DictReader(open('../renewal/intact_sites.csv')) if r['s']=='half' and r['tag']=='2p' and r['j']=='13']
    s=sorted(set.union(*sites))
    c={a:sum((1<<i) for i,r in enumerate(sites) if a in r) for a in s}
    assert not any(c[i]|c[j]==8191 for i,j in combinations(s,2))
    w=[(i,j,k) for i,j,k in combinations(s,3) if c[i]|c[j]|c[k]==8191]
    assert len(w)==5
    w.append(tuple(ids[readm()['mincontrol']]))
    rr=[];details=[]
    for number,mask in enumerate(w):
        rm=np.isin(ids,mask)
        left=x[~rm]
        y,log=backfill(left.copy(),3)
        assert len(y)==794
        dis=cdist(y[-3:],x[rm])
        assignment=linear_sum_assignment(dis)[1]
        err=dis[np.arange(3),assignment]
        for i,row in enumerate(log):details.append(dict(n=number,id=ids[rm][assignment[i]],error=err[i],**row))
        ref=(left,left)
        a=score(left,ids[~rm],ref,centers,R,C)
        b=score(y,np.r_[ids[~rm],80000:80003],ref,centers,R,C)
        out=dict(n=number,names=' '.join(map(str,mask)),before=a['like'],after=b['like'],within=sum(err<=.3),worst=max(err),converged=sum(r['ok'] for r in log))
        rr.append(out)
        print(out,flush=True)
    save('out/recovery.csv',rr);save('out/added.csv',details)
if __name__=='__main__':recover()
