"""Initial gaps and selected parent centres. Observations only."""
from run import *
import csv
rows=[]
for root in ex.ROOTS:
    x,n,ix,c,r=geom(root)
    orig=ex.read(root)
    old=int(np.load('inputs/'+root+'.npz')['central'])
    b=orig[ix]-orig[c]
    ring=b[(abs(b@n)<.45)&(r>.5)&(r<1.35)]
    assert len(ring)==6 and np.array_equal(b-ring.mean(0),x[0])
    rows.append(dict(root=root,old_base_center=old,large_and_S2_center=c,shift_sigma=np.linalg.norm(orig[c]-orig[old])))
ex.savecsv(OUT/'results'/'centers.csv',rows)
records=[]
with open(OUT/'results'/'input.csv') as f:
    for row in csv.DictReader(f):
        root=row['root'];b=int(row['b']);s=row['setting'];j=int(row['j']);m=int(row['m'])
        if file((root,b,j,4,s)).exists():
            with np.load(file((root,b,j,4,s))) as data:x=data['x'][0]
        else:
            x=initial(root,b,j,s)[0]
        pairs=cKDTree(x[:m]).sparse_distance_matrix(cKDTree(x[m:]),2.30,output_type='coo_matrix')
        v=pairs.data
        a=2.30
        energy=np.sum(4*(v**(-12)-v**(-6))-4*(a**(-12)-a**(-6))-24*(v-a)*(a**(-7)-2*a**(-13)))
        assert np.isclose(ex.energy(x[:m])+ex.energy(x[m:])+energy,float(row['PE']),rtol=0,atol=1.e-9)
        records.append(dict(root=root,b=b,j=j,setting=s,sep=row['sep'],ljpairs=len(v),cross_PE=energy,
            donor_T=2*float(row['Kdon'])/(3*m-3),donor_N=m))
ex.savecsv(OUT/'results'/'initial_contact.csv',records)
for s in SETUPS:
    subset=[r for r in records if r['setting']==s]
    print(s,len(subset),np.mean([float(r['sep']) for r in subset]),np.mean([r['ljpairs'] for r in subset]),np.mean([r['cross_PE'] for r in subset]))
