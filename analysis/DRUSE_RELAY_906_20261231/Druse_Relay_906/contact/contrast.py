import numpy as np,csv
from collections import defaultdict
from pathlib import Path
def load(name):
    with open('results/'+name+'.csv') as f:return list(csv.DictReader(f))
def save(name,rr):
    with open('results/'+name+'.csv','w') as f:
        w=csv.DictWriter(f,fieldnames=list(rr[0]));w.writeheader();w.writerows(rr)
def summarize(s,n):
    data=load(s);psi=load('psi_'+s);blind=load('blind_'+s)
    assert len(data)==8*n*4*7 and len(psi)==8*n*4*17 and len(blind)==8*n*4
    roots=sorted(set(r['root'] for r in data))
    assert len(roots)==8
    D=lambda rec:{(r['root'],int(r['b']),int(r['j'])):r for r in rec}
    def table(dd,f):
        assert len(dd)==8*n*4
        return np.array([[[f(dd[t,b,j])for j in range(4)] for b in range(n)] for t in roots],float)
    def field(dd,x):return table(dd,lambda r:float(r[x]))
    rng=np.random.default_rng(902631)
    k=np.arange(8)[None,:,None];h=rng.integers(n,size=(20000,8,n))
    stats=[];tags=[];blocks=[]
    def row(p,label,v,mode='int'):
        if mode=='int':a=v[:,:,0]-v[:,:,1]; b=v[:,:,3]-v[:,:,2]
        if mode=='top':a=v[:,:,0]-v[:,:,1]; b=v[:,:,2]-v[:,:,3]
        if mode=='low':a=v[:,:,0]-v[:,:,2]; b=v[:,:,1]-v[:,:,3]
        if mode=='acc':a=v[:,:,0]+v[:,:,1]-1;b=v[:,:,2]+v[:,:,3]-1;a=a*.5;b=b*.5
        m=(a+b)*.5
        lo,hi=np.percentile(m[k,h].mean((1,2)),[2.5,97.5])
        u=dict(series=s,phase=p,name=label)
        stats.append(dict(**u,contrast=mode,**{'avg'+str(j):v[:,:,j].mean() for j in range(4)},**{'sum'+str(j):v[:,:,j].sum() for j in range(4)},diff=m.mean(),lo=lo,hi=hi,first=a.mean(),second=b.mean(),positive=(m>0).sum(),ties=(m==0).sum(),negative=(m<0).sum(),n=m.size))
        if (p=='final' and label in ('Y','event','links3','allD','sheet','sheet3','P','read','ok_top','ok_low')) or label=='Y' and p=='cut':
            for i,tag in enumerate(roots):
                tags.append(dict(**u,root=tag,**{'avg'+str(j):v[i,:,j].mean() for j in range(4)},diff=m[i].mean()))
                for q in range(n):
                    blocks.append(dict(**u,root=tag,b=q,**{'j'+str(j):v[i,q,j] for j in range(4)},diff=m[i,q]))
    for p in ['pre','cut','r1','r2','r3','r4','final']:
        dd=D(r for r in data if r['phase']==p)
        for name in ['Y','event','Y8','Y16','thin','broad','d3','d12','offsetM','offsetP','anyD','fcc','hcp','body','links','rms','rms2']+(['far','fresh','oldD'] if p=='pre' else []):
            row(p,name,field(dd,name))
        row(p,'links3',(field(dd,'links')>=3)*1.)
        if p=='final':
            assert np.max(np.ptp(field(dd,'E0'),axis=2))<1.e-9
            print(s,'deltaE',np.max(np.ptp(field(dd,'E0'),axis=2)),'post max abs drift per particle',np.max(field(dd,'drift')))
            print('seed KE',np.min(field(dd,'Kseed')),np.max(field(dd,'Kseed')))
            assert (field(dd,'anyD')==field(D(blind),'allD')).all()
            for name in ['allD','sheet','sheet3']:row(p,name,field(D(blind),name))
    for stage,t in sorted(set((r['stage'],float(r['t'])) for r in psi)):
        p=f'{stage}_{t}' if t!=66 else 'final'
        dd=D(r for r in psi if r['stage']==stage and float(r['t'])==t)
        if t==0:
            for name in ['top','low','P']:assert np.max(np.ptp(field(dd,name),axis=2))==0
        row(p,'topOwn',field(dd,'top'),'top');row(p,'topOther',field(dd,'top'),'low')
        row(p,'lowOwn',field(dd,'low'),'low');row(p,'lowOther',field(dd,'low'),'top')
        row(p,'P',field(dd,'P'))
        for name in ['ok_top','ok_low','ok_rel']:row(p,name if name!='ok_rel' else 'read',field(dd,name),'acc')
    save('contrast_'+s,stats);save('tags_'+s,tags);save('blocks_'+s,blocks)
    for r in stats:
        if r['phase'] in ('pre','cut','final') and r['name'] in ('Y','event','links3','allD','sheet','P','read','ok_top','ok_low'):
            print(r['phase'],r['name'],'sums',*[round(float(r[f'sum{j}']),2) for j in range(4)],'diff95',*[round(float(r[key]),5) for key in ('diff','lo','hi')])
if __name__=='__main__':
    import sys
    for s in (sys.argv[1:] or ('base','large')):summarize(s,6 if s=='base' else 4)
