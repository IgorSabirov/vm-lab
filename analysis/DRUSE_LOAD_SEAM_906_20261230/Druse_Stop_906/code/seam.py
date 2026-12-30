"""Measure actual short-distance contacts and stable crystalline material after joining."""
import numpy as np,json
from episodes import ROOT,write,unwrap,analyze,t
from scipy.spatial import cKDTree
def inspect(tag,event,folder):
    with np.load(ROOT/folder/(tag+'.npz'))as z:
        lab=z['lab'][:,0];x=z['x'];idx=np.rint(z['k']*float(z['dt'])/.24).astype(int);L=float(z['cell'])
    s=round(event['start']/.24);j=round(event['join']/.24);n=x.shape[1]
    left=np.flatnonzero(lab[s]==0);right=np.flatnonzero(lab[s]==1)
    before=max(i for i in idx if i%20==0 and i<j)
    history=[];links={};core={};crystals={}
    for i,pos in zip(idx,x):
        if i%20 or (i<before and i>0):continue
        u,v=pos[left],pos[right]
        e=cKDTree(u%L if L else u,boxsize=L or None).sparse_distance_matrix(cKDTree(v%L if L else v,boxsize=L or None),2.30,output_type='coo_matrix')
        ii=left[e.row];jj=right[e.col];q=e.data<=1.35
        keys=set((ii[q]*n+jj[q]).tolist());links[i]=keys
        sites=set(ii[q].tolist())|set(jj[q].tolist())
        if not i:links[0]=keys
        records=np.zeros(n,dtype=int)
        for rank in np.flatnonzero(np.bincount(lab[i])>=40):
            ids=np.flatnonzero(lab[i]==rank)
            y,wrap=unwrap(pos[ids],L)
            if not wrap:records[ids]=analyze(y)['class_id']
        core[i]=set(np.flatnonzero(records==1).tolist());crystals[i]=set(np.flatnonzero(records>0).tolist())
        history.append(dict(series=folder,tag=tag,cycle=event['cycle'],t=t(i),main=int((lab[i]==0).sum()),long_pairs=e.nnz,
             close_pairs=len(keys),new_pairs=len(keys-links[0]),distinct_sites=len(sites),fcc=len(core[i]),fcc_hcp=len(crystals[i]),
             fcc_on_seam=len(core[i]&sites),ordered_on_seam=len(crystals[i]&sites)))
    late=[k for k in links if k>=480 and k>=j]
    frequent=set.intersection(*(links[k]for k in late))if late else set()
    durable=set.intersection(*(core[k]for k in late))if late else set()
    ordered=set.intersection(*(crystals[k]for k in late))if late else set()
    summary=dict(series=folder,tag=tag,cycle=event['cycle'],first_D=event['start'],first_G=event['join'],last_before=t(before),late_frames=len(late),
        initial_pairs=len(links[0]),before_pairs=len(links[before]),final_pairs=len(links[640]),final_new=len(links[640]-links[0]),
        persistent=len(frequent),persistent_new=len(frequent-links[0]),initial_fcc=len(core[0]),before_fcc=len(core[before]),
        final_fcc=len(core[640]),late_fcc=len(durable),late_fcc_not_before=len(durable-core[before]),
        late_order=len(ordered),late_order_not_before=len(ordered-crystals[before]))
    return summary,history
def main():
    descriptions=[];times=[]
    for cache,folder in [('analyzed','paths'),('cache_refine','refine')]:
        for file in sorted((ROOT/cache).glob('*.json')):
            events=json.loads(file.read_text())['events']
            for e in events:
                if e['join'] is None:continue
                row,q=inspect(file.stem,e,folder);descriptions.append(row);times+=q;print(row,flush=True)
    if descriptions:
        write(ROOT/'tables/seam.csv',descriptions);write(ROOT/'tables/seam_history.csv',times)
if __name__=='__main__':main()
