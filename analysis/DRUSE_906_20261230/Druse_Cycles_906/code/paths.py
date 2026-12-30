"""Post-hoc robustness of increasing paths and split siblings. Endpoint data only."""
from measure import *
from itertools import groupby
def assess():
    def get(f):return list(csv.DictReader((out/(f+'.csv')).open()))
    d=get('main');extra=get('paired');probe=get('probes')
    by={v['tag']:v for v in d}
    def chart(V,k):
        return {z['tag']:float(z[k]) for z in V}
    maps={k:chart(d,k) for k in ['S','S130','S140','L','C','same_type','intact_order']}
    maps.update({k:chart(extra,k)for k in ['J','survival_if_stable','survival_fixed_if_stable']})
    maps.update({k:chart([a for a in probe if a['mode']==k],'S')for k in ['same','cross','zero']})
    paths=[];siblings=[]
    for leaf in sorted(by):
        if len(leaf)==5:
            row=dict(tag=leaf)
            for key,m in maps.items():
                vec=[m[leaf[:k]] for k in (2,3,4,5)]
                row[key]=''.join('+' if a>0 else ('-' if a<0 else '=') for a in np.diff(vec))
                row[key+'_net']=vec[-1]-vec[0]
                row[key+'_min_delta']=min(np.diff(vec))
            paths.append(row)
        else:
            z0,z1=leaf+'0',leaf+'1'
            assert z0 in by and z1 in by and int(by[leaf]['n40'])==2
            siblings.append(dict(parent=leaf,G=len(leaf)-1,S=maps['S'][leaf],S_rank0=maps['S'][z0],S_rank1=maps['S'][z1],
            frag0=int(by[z0]['seed']),frag1=int(by[z1]['seed']),delta_S=maps['S'][z0]-maps['S'][z1],
            delta_equal=maps['same'][z0]-maps['same'][z1]))
    save('robust_paths',paths);save('sisters',siblings)
    assert len(paths)==64 and len(siblings)==56
    print('Rising',[(k,sum(r[k]=='+++'for r in paths))for k in maps])
    for r in paths:
        if r['S']=='+++':print(r['tag'],[round(maps['S'][r['tag'][:i]],5) for i in range(2,6)],{k:r[k]for k in maps})
    for g in [1,2,3]:
        s=[p for p in siblings if p['G']==g]
        print('Siblings G',g,len(s),sum(q['delta_S']>0 for q in s),np.mean([q['delta_S']for q in s]))
if __name__=='__main__':assess()
