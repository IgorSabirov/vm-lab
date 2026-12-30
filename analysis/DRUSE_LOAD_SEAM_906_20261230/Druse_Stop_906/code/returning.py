"""Velocity reversal from every primary path with at least one confirmed merger."""
import numpy as np,json,sys,csv
from episodes import ROOT,write,record,contact,t
from observe import classify
def branches():
    for p in sorted((ROOT/'analyzed').glob('*.json')):
        if json.loads(p.read_text())['res']['G']>0:yield p.stem
def check(tag,run=False):
    dest=ROOT/'returning';dest.mkdir(exist_ok=True)
    with np.load(ROOT/'paths'/(tag+'.npz'))as q:
        x=q['x'];v=q['v'];off=q['offset'];L=float(q['cell']);idx=q['k']//60;lab=q['lab'];E=q['energy']
    data=dest/(tag+'.npz')
    if run and not data.exists():
        from engine import MD
        p=x[-1]-off
        if L:p=(p+L/2)%L-L/2
        m=MD(p,-v[-1],cell=L)
        ref=[];vel=[];ene=[];group=[]
        for j in range(641):
            if j:m.run(60)
            r=m.get('x')
            group.append(classify(r,L));ene.append(m.E()/len(r))
            if 640-j in idx:ref.append(r+off);vel.append(m.get('v'))
        m.close()
        np.savez_compressed(data,x=ref,v=vel,lab=group,energy=ene)
    with np.load(data)as q:
        X=q['x'];V=q['v'];C=q['lab'];ener=q['energy']
    assert np.array_equal(C[0],lab[-1]) and np.max(abs(ener-E[-1]))<.002
    samples=[]
    for j,i in enumerate(reversed(idx)):
        d=X[j]-x[-j-1]
        if L:d-=L*np.rint(d/L)
        z=contact(X[j],L);orig=contact(x[-j-1],L)
        rms=float(np.sqrt(np.sum(d*d)/len(d)))
        if not j:assert rms<1e-12 and np.array_equal(V[0],-v[-1])
        assert np.array_equal(classify(X[j],L),C[640-i])
        samples.append(dict(tag=tag,elapsed=t(640-i),target=t(i),rms=rms,retained=len(np.intersect1d(z,orig))/len(orig),
                      actual=int((C[640-i,0]==0).sum()),original=int((lab[i,0]==0).sum())))
    write(dest/(tag+'.csv'),samples)
    outcome,_=record(C[:,0])
    return dict(tag=tag,D=outcome['D'],G=outcome['G'],min1=outcome['min1'],max2=outcome['max2'],
        first_over=next((s['elapsed'] for s in samples if s['rms']>.1),None),end_rms=samples[-1]['rms'],
        end_retained=samples[-1]['retained'],end1=samples[-1]['actual'],max_drift=float(max(abs(ener-E[-1]))))
if __name__=='__main__':
    if sys.argv[1]=='one':print(check(sys.argv[2],True))
    else:
        if sys.argv[1]=='all':keys=list(branches())
        else:
            with (ROOT/'tables/cases.csv').open()as records:
                keys=[r['tag']for r in csv.DictReader(records)if int(r['G'])]
        rows=[check(k,sys.argv[1]=='all')for k in sorted(keys)]
        if rows:write(ROOT/'tables/returning.csv',rows)
        print(rows)
