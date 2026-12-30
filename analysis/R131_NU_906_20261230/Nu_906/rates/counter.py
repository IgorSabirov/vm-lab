"""A matched-N comparison changes F. Separate the direct H switch and change of F."""
from base import *
def run(key):
    w,s,q=key
    d={r['sector']:r for r in read('donor')if r['word']==w and int(r['sign'])==s and int(r['q'])==q and r['mode']=='neff'}
    F={k:float(r['F']) for k,r in d.items()}
    xy=[]
    for i,j in [('off','H'),('H','earlier')]:
        C={}
        for a,b in product([i,j],repeat=2):
            y=e.solve(w,w=.02230,q=q,table='L',F=F[b],lam=1.,law=c.series(w,s,7)[:2],birth=float(d[a]['birth']),details=True)[0]
            ref=np.array([float(d[a]['src_'+k])for k in CH]+[float(d[a]['Neff_ref'])])
            C[a,b]=1e6*np.log(y[:4]/ref)
            if a==b:assert abs(C[a,b][3])<1e-6 and max(abs(C[a,b][:3]-[float(d[a][k]) for k in CH]))<1e-5
        for ii,k in enumerate(CH+['Neff']):
            u,x,y,z=[C[a,b][ii]for a,b in [(i,i),(j,i),(i,j),(j,j)]]
            direct=.5*((x-u)+(z-y));tuning=.5*((y-u)+(z-x))
            assert abs(direct+tuning-z+u)<1.e-8
            xy.append(dict(word=w,sign=s,q=q,start=i,stop=j,channel=k,F0=F[i],F1=F[j],C00=u,C10=x,C01=y,C11=z,direct_F0=x-u,direct_F1=z-y,retune_H0=y-u,retune_H1=z-x,direct_mean=direct,retune_mean=tuning,mixed=z-x-y+u,net=z-u))
    return xy
if __name__=='__main__':
    write('counter',(x for t in product('AB',[1,-1],[1600,3200]) for x in run(t)))
