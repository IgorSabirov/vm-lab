from parallel import *
from inspect_graph import support
def main():
    q=dict(np.load(I/'start.npz'));x=np.load(I/'H9.npz')['x'][3]
    official=list(csv.DictReader((O/'layer.csv').open()))
    def selected(name):return next(r for r in official if r['case']==name and r['eps']=='5' and r['axis']=='N0' and r['tol']=='12')
    sel=np.array([int(v)-512 for v in selected('source-1')['ids'].split()])
    old=support(data['neighbors9'][1800]-512)[0]
    assert len(sel)==14
    assert set(selected('foreign-1')['ids'].split())<set(selected('source-1')['ids'].split())
    rows=[]
    for case in ['initial_B','zero0','source-1','source1','foreign-1','foreign1']:
        y=x if case=='initial_B' else np.load(O/f'branch9_{case}.npz')['x'][-1]
        ids,n,p,k=measure(y,q)
        nbr=np.unique(cKDTree(y).query(y[sel],k=13)[1])
        branch=k[sel];angles=angle(n[np.isin(ids,sel)]@q['N'][0])
        rows.append(dict(case=case,N=len(sel),FCC=(branch==1).sum(),HCP=(branch==2).sum(),U=(branch==0).sum(),
           D5=len(angles),D5N0=sum(angles<=12),n_with_neighbors=len(nbr),old=len(np.intersect1d(old,nbr)),
           labels=''.join('UFH'[j] for j in branch),ids=' '.join(map(str,sel+512))))
    write('cohort',rows)
if __name__=='__main__':main()
