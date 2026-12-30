"""Retrospective decomposition. IDs are zero-based."""
from audit import BASE,write,np,cKDTree
import csv
rows=[]
for name in ['paths','refine','free']:
    z=np.load(BASE/'input'/(name+'.npz'));a=np.load(BASE/'tables'/(name+'.npz'))
    L=float(z['cell']);x=z['x'];k=a['classes'];t=a['t'];late=a['late'];pre=a['pre']
    if name=='refine':pre=pre&(t<52.56)
    label=k[-1]
    same_type=(k[late]==label).all(0)
    prior_same=(k[pre]==label).any(0)
    idx=np.where(a['mixed_total'])[0]
    neigh={}
    for j in np.where(pre|late)[0]:
        y=x[j]%L if L else x[j]
        d,nn=cKDTree(y,boxsize=L or None).query(y[idx],k=13)
        for atom,d0,n0 in zip(idx,d,nn):
            neigh[j,atom]=set(int(i)for i,r in zip(n0,d0) if i!=atom and r<=1.35)
    for i in idx:
        fixed=set.intersection(*(neigh[j,i]for j in np.where(late)[0]))
        final=neigh[len(k)-1,i];past=neigh[np.where(pre)[0][-1],i]
        earlier=set.union(*(neigh[j,i]for j in np.where(pre)[0]))
        other={b for b in fixed if int(a['side'][i])+int(a['side'][b])==1}
        rows.append(dict(series=name,id0=i,side=int(a['side'][i]),t0=k[0,i],before=k[pre][-1,i],final=label[i],
            fixed_type=int(same_type[i]),seen_same_type=int(prior_same[i]),seen_order=int(k[pre,i].any()),
            fixed_neighbors=len(fixed),fixed_from_other=len(other),fixed_other_not_in_past=len(other-earlier),
            final_already_t0=len(final&neigh[0,i]),final_already_before=len(final&past),final_never_before=len(final-earlier),
            mixed_gain=int(a['gain_mixed'][i])))
    sub=[r for r in rows if r['series']==name and r['mixed_gain']]
    print(name,'stable gain',len(sub),'same type seen',sum(r['seen_same_type']for r in sub),'prior order',sum(r['seen_order']for r in sub))
    print(name,'global count under strict pre',sum(a['ordered']&(k[pre][-1]==0)), 'seam',sum(a['mixed_total']&(k[pre][-1]==0)))
write(BASE/'tables/identity.csv',rows)
