"""Audit returns of material from both original pieces at every sampling time."""
import csv,sys,json
import numpy as np
from scipy.spatial import cKDTree
from episodes import ROOT,t,spans,write
def records(tag,events,folder='paths'):
    with np.load(ROOT/folder/(tag+'.npz'))as z:
        lab=z['lab'][:,0].astype(int);x=z['x'];v=z['v'];idx=np.rint(z['k']*float(z['dt'])/.24).astype(int);L=float(z['cell'])
    out=[];pieces=[]
    for p,r in enumerate(events):
        s=round(float(r['start'])/.24)
        end=round(float(events[p+1]['start'])/.24) if p+1<len(events)else len(lab)
        mask1=lab[s]==0;mask2=lab[s]==1
        # Maximum minimum retention in ANY common component.
        score=[]
        for row in lab[s:end]:
            a,b=[np.bincount(row[g],minlength=len(row))/int(g.sum())for g in [mask1,mask2]]
            score.append(np.minimum(a,b).max())
        score=np.array(score)
        hit=spans(score>=.90)
        item=dict(tag=tag,cycle=p+1,start=t(s),until=t(end-1),mass1=int(mask1.sum()),mass2=int(mask2.sum()),
            peak_overlap=float(score.max()),last_overlap=float(score[-1]),
            first_common=t(s+hit[0][0]) if hit else None,max_duration=max([t(j-i) for i,j in hit],default=0.))
        track=[]
        for j,pos,vel in zip(idx,x,v):
            if not s<=j<end:continue
            left=pos[mask1];right=pos[mask2]
            dec=left.mean(0)-right.mean(0)
            rel=vel[mask1].mean(0)-vel[mask2].mean(0)
            ul=left%L if L else left;ur=right%L if L else right
            tr=cKDTree(ul,boxsize=L or None)
            dist=tr.query(ur)[0].min()
            edge=tr.sparse_distance_matrix(cKDTree(ur,boxsize=L or None),2.3,output_type='coo_matrix')
            thru=int((np.linalg.norm(left[edge.row]-right[edge.col],axis=1)>2.3+1.e-9).sum())
            track.append(dict(tag=tag,cycle=p+1,t=t(j),common=score[j-s],
                center_distance_unwrapped=np.linalg.norm(dec),radial_speed_unwrapped=dec@rel/max(1.e-15,np.linalg.norm(dec)),
                closest=dist,pairs=edge.nnz,via_image=thru))
        if track:
            item.update(final_dist=track[-1]['center_distance_unwrapped'],final_radial=track[-1]['radial_speed_unwrapped'],
                peak_pairs=max(a['pairs'] for a in track),peak_image=max(a['via_image']for a in track),
                nearest=min(a['closest']for a in track))
        else:item.update(final_dist=None,final_radial=None,peak_pairs=None,peak_image=None,nearest=None)
        out.append(item);pieces.extend(track)
    return out,pieces
def main():
    info=[];pieces=[]
    for file in sorted((ROOT/'analyzed').glob('*.json')):
        data=json.loads(file.read_text())
        if not data['events']:continue
        a,b=records(file.stem,data['events'])
        info+=a;pieces+=b
    if info:write(ROOT/'tables/meetings.csv',info)
    if pieces:write(ROOT/'tables/distances.csv',pieces)
    print('Episodes',len(info),'sharing a component (90% from each)',sum(r['first_common'] is not None for r in info))
if __name__=='__main__':main()
