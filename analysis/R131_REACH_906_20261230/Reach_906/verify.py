"""Check the numerical certificates, then compare a clean replay with the frozen data."""
from pathlib import Path
import sys,csv,math,numpy as np
ref=Path(__file__).resolve().parent/'results'
new=Path(sys.argv[1])if len(sys.argv)==2 else ref
def rows(name):
    with (new/name).open(newline='')as f:return list(csv.DictReader(f))
def inventory(d):return sorted(p.relative_to(d)for p in d.rglob('*')if p.is_file())
def same(a,b):
    if a==b:return True
    try:return math.isclose(float(a),float(b),rel_tol=1e-8,abs_tol=2e-10)
    except ValueError:return False
assert inventory(ref)==inventory(new)
exact=0
for name in inventory(ref):
    a=ref/name;b=new/name
    if a.read_bytes()==b.read_bytes():exact+=1;continue
    if name.suffix=='.npz':
        with np.load(a)as x,np.load(b)as y:
            assert set(x.files)==set(y.files)
            for key in x.files:np.testing.assert_allclose(x[key],y[key],rtol=1e-9,atol=1e-20)
    else:
        assert name.suffix=='.csv' and name.stem in ('histories','additional','radau','fine','dose','dose_runs','fit_grid','refined_F','convergence','prepost','spectra','directions','envelope','clock'),name
        for j,(u,v)in enumerate(zip(csv.reader(a.open()),csv.reader(b.open()),strict=True)):
            assert all(same(p,q)for p,q in zip(u,v,strict=True)),(name,j,u,v)
d=rows('directions.csv');env=rows('envelope.csv')
assert len(d)==121 and [r['ID']for r in d if r['ker_B']=='1']==['M08','M14','M17','M18','M22','M30']
assert [r['ID']for r in d if r['ker_B']=='1'and r['ker_C']=='0']==['M14']
assert [r['ID']for r in d if r['first_pass']=='32.0' and r['sign']=='-1']==['M02','M07','M10','M23']
assert all(abs(float(r['rel_exact']))<.012 for r in env if r['sign']=='-1')
assert all(float(r['box'])<.012 for r in env if float(r['F'])<=2)
assert len(rows('histories.csv'))==1846
for file in ('histories.csv','additional.csv','fine.csv','radau.csv','dose_runs.csv'):
    for r in rows(file):
        assert abs(float(r['D5'])/(1e5*float(r['nD'])/float(r['nH']))-1)<1e-12
        assert float(r['jump'])<1e-12 and float(r['mis'])<3e-13 and float(r['mass'])<1e-8
chi=rows('fit_grid.csv')
assert all((float(r['chi2'])>float(chi[0]['chi2']))==(float(r['F'])>0)for r in chi)
q=rows('refined_F.csv')
assert float(q[1]['rel'])<0.012<float(q[2]['rel'])and abs(float(q[3]['vs_MH32']))<1e-8
for r in rows('convergence.csv'):
    if r['ID']=='M14'and float(r['F'])==1:assert abs(float(r['rel'])-4.24936e-6)<3e-11
    if r['ID']=='M23'and float(r['F'])==32:assert abs(float(r['rel'])-.018134445)<2e-8
dos=rows('dose.csv')
assert len(dos)==15 and all(abs(float(r['original']))>=.012 and abs(float(r['matched']))<.00175 for r in dos)
assert all(abs(float(r['F_control'])*341-float(r['F_matched'])*int(r['dose_units']))<1e-9 for r in dos)
box=rows('box/box_summary.csv')
assert abs(max(float(r['continuous_abs']) for r in box)-.00274184145)<1e-10
print('OK. Files identical:',exact,'of',len(inventory(ref)),'. All certificates verified.')
