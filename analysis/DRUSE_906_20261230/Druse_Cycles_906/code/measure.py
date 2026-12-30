"""Endpoint measurements, including paired parent/daughter contrasts and family weights."""
from pathlib import Path
import numpy as np
import csv,sys,json
from scipy.spatial import cKDTree
from scipy.sparse.csgraph import connected_components
from scipy.sparse import coo_matrix
from grains import analyze
ROOT=Path(__file__).resolve().parents[1]
out=ROOT/'tables'
modes=['main','same','cross','zero','half','quarter']
def save(name,rows):
    if not rows:return
    with open(out/(name+'.csv'),'w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=rows[0])
        wr.writeheader();wr.writerows(rows)
def components(x,r=2.3):
    i,j=cKDTree(x).query_pairs(r,output_type='ndarray').T
    k,c=connected_components(coo_matrix((np.ones(len(i)),(i,j)),shape=(len(x),len(x))),directed=False)
    return c,np.sort(np.bincount(c))[::-1]
def prep(tag):
    with np.load(ROOT/'data'/tag/'run.npz') as d:
        x,v,keep=d['x'],d['v'],d['keep']
        z=analyze(x)
        k=z['class_id']
        f=z['summary']
        ni=len(d['ix']) if len(tag)>2 else int(np.load(ROOT/'input'/f'p{tag[0]}m_vac.npz')['old'])
        old=keep<ni
        i,j=cKDTree(x).query_pairs(1.40,output_type='ndarray').T
        r=np.linalg.norm(x[i]-x[j],axis=1)
        T=np.sum((v-v.mean(0))**2)/(3*len(v)-3)
        return (x,v,i,j,r,k,old),dict(n=len(x),seed=ni,old_alive=int(sum(old)),T=float(T),
            fcc=f['fcc'],hcp=f['hcp'],order=float(np.mean(k>0)),grains=f['n_grains'],exposed=f['n_distinct_exposed'],
            density_edges=float(2*sum(r<=1.35)/len(x)))
def measure(inp,d,full):
    x,v,i,j,r,k,old=inp
    n=len(x);b=d['bx'];dv=d['dv']
    u=np.linalg.norm(b[i]-b[j],axis=1)
    sel=r<=1.35;lost=sel&(u>1.35)
    changes=np.bincount(np.r_[i[lost],j[lost]],minlength=n)
    c,s=components(b)
    delta=.5*np.sum(dv*(2*v+dv))/n
    z=dict(dose=float(delta),pairs=int(sel.sum()),retained=int(sel.sum()-lost.sum()),S=float(1-lost.sum()/sel.sum()),
       S130=float(np.mean(u[r<=1.30]<=1.30)),S140=float(np.mean(u<=1.40)),all_old_neighbors=float(np.mean(changes==0)),
       top=int(s[0]),second=int(s[1]) if len(s)>1 else 0,L=float(s[0]/n),C=float(s@(s-1)/(n*(n-1))),
       n40=int(sum(s>=40)),debris=int(sum(s[s<40])),mass40=float(sum(s[s>=40])/n),
       across=int(np.sum(sel&(c[i]!=c[j]))),within=int(np.sum(lost&(c[i]==c[j]))),
       old_old=float(np.mean(u[sel&old[i]&old[j]]<=1.35)),new_new=float(np.mean(u[sel&~old[i]&~old[j]]<=1.35)),
       mixed=float(np.mean(u[sel&(old[i]!=old[j])]<=1.35)))
    assert z['pairs']-z['retained']==z['across']+z['within']
    z['broken_inside']=z['within']/z['pairs']
    z['separated']=z['across']/z['pairs']
    if full:
        kb=analyze(b)['class_id']
        z.update(order_after=float(np.mean(kb>0)),same_type=float(np.mean(kb[k>0]==k[k>0])),
              intact_order=float(np.mean(((kb==k)&(changes==0))[k>0])))
    return z
def main(partial=False):
    out.mkdir(exist_ok=True)
    paths=sorted((ROOT/'data').glob('*/run.npz'),key=lambda p:(len(p.parent.name),p.parent.name))
    alltags={p.parent.name for p in paths}
    if not partial:assert {f'{k}{s}'for k in range(4) for s in 'pm'}<=alltags
    rows=[];weights={};mweights={}; expected={};source={}
    for p in paths:
        tag=p.parent.name;g=len(tag)-1
        inp,meta=prep(tag)
        if g==1:weights[tag]=mweights[tag]=1/8
        else:
            weights[tag]=weights[tag[:-1]]/expected[tag[:-1]]
            mweights[tag]=mweights[tag[:-1]]*meta['seed']/source[tag[:-1]]['n']
        for mode in modes:
            file=p if mode=='main' else ROOT/'probes'/tag/(mode+'.npz')
            if mode in ('half','quarter') and (tag[0]!='0' or tag[2:].strip('0')):continue
            if not file.exists() and partial:continue
            with np.load(file) as d:
                m=measure(inp,d,mode=='main')
                if mode=='main':
                    expected[tag]=m['n40'];source[tag]=meta
                    assert d['sizes'].sum()==meta['n']
                    if not partial and g<4:
                        assert {tag+str(r) for r in range(m['n40'])}=={q for q in alltags if q[:-1]==tag}
            rows.append(dict(tag=tag,g=g,founder=int(tag[0]),sign=tag[1],mode=mode,weight=weights[tag],mass_weight=mweights[tag],**meta,**m))
    save('main',[z for z in rows if z['mode']=='main'])
    save('probes',[z for z in rows if z['mode']!='main'])
    by={(z['tag'],z['mode']):z for z in rows}
    pairs=[];chains=[];stats=[];means=[]
    metrics=['S','L','C','S130','S140','all_old_neighbors','mass40','broken_inside','separated','old_old','new_new','mixed','n','T','dose','order','grains','exposed','density_edges']
    for mode in modes:
        fields=metrics+(['order_after','same_type','intact_order'] if mode=='main' else [])
        for z in rows:
            if z['mode']!=mode:continue
            if z['g']>1:
                prev=by.get((z['tag'][:-1],mode))
                if prev:
                    pairs.append(dict(mode=mode,g=z['g'],parent=prev['tag'],child=z['tag'],**{f'd_{k}':z[k]-prev[k] for k in metrics}))
            if z['g']==4 and all((z['tag'][:l],mode) in by for l in range(2,6)):
                path=[by[(z['tag'][:l],mode)] for l in range(2,6)]
                vals=[f['S'] for f in path]
                chains.append(dict(mode=mode,tag=z['tag'],**dict(zip(('S1','S2','S3','S4'),vals)),
                  net=vals[-1]-vals[0],rising=int(all(np.diff(vals)>0)),falling=int(all(np.diff(vals)<0)),
                  L_rising=int(all(np.diff([q['L'] for q in path])>0)),C_rising=int(all(np.diff([q['C'] for q in path])>0))))
        for g in range(1,5):
            block=[z for z in rows if z['g']==g and z['mode']==mode]
            if not block:continue
            for code in ['all','p','m']+list('0123')+[f'{i}{s}' for i in range(4) for s in 'pm']:
                sub=[z for z in block if code=='all' or code in [z['sign'],str(z['founder']),z['tag'][:2]]]
                if not sub:continue
                w=[z['weight'] for z in sub]
                r=dict(mode=mode,group=code,g=g,count=len(sub),**{k:float(np.average([z[k] for z in sub],weights=w)) for k in fields})
                r.update(Smin=min(z['S'] for z in sub),Smax=max(z['S'] for z in sub),
                    S_mass=float(np.average([z['S']for z in sub],weights=[z['mass_weight'] for z in sub])),
                    S_pooled=sum(z['retained']for z in sub)/sum(z['pairs']for z in sub))
                means.append(r)
            if g>=2:
                sel=[a for a in pairs if a['g']==g and a['mode']==mode]
                stats.append(dict(mode=mode,g=g,n=len(sel),**{k+'_up':sum(a['d_'+k]>0 for a in sel) for k in metrics},
                   ties=sum(a['d_S']==0 for a in sel),min_dS=min([z['d_S'] for z in sel],default=None),max_dS=max([z['d_S']for z in sel],default=None)))
        if mode=='main':print(mode,[(z['g'],z['count'],round(z['S'],5),round(z['L'],5),round(z['order'],5))for z in means if z['mode']==mode and z['group']=='all'])
    save('contrasts',pairs);save('paths',chains);save('signs',stats)
    save('means',[z for z in means if z['mode']=='main'])
    save('control_means',[z for z in means if z['mode']!='main'])
    obj=dict(means=means,signs=stats,paths=chains,main=[z for z in rows if z['mode']=='main'])
    (out/'summary.json').write_text(json.dumps(obj,ensure_ascii=False,allow_nan=False,indent=1))
if __name__=='__main__':main('--partial' in sys.argv)
