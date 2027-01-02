"""Compare the control S with the actual S-or-J sensor on the same histories."""
from pathlib import Path
import numpy as np,csv,sys
root=Path(__file__).resolve().parent
def get(mode):return np.load(root/'build'/mode/'counts.npz')
a,b=get('conditional'),get('conditional_split')
assert np.array_equal(a['W'],b['W'])
table=[]
for win,total in [('early',29),('cycle',6052)]:
    A,B=a[win],b[win]
    assert A.shape==B.shape==(9972,24)
    assert np.array_equal(A.any(axis=1),B.any(axis=1))
    na=(A>0).sum(axis=1);nb=(B>0).sum(axis=1)
    assert np.count_nonzero(na!=nb)==total
    for g in [0,1]:
        m=a['W']==g
        table.append([win,g,int(m.sum()),int((na[m]>0).sum()),int((na[m]!=nb[m]).sum()),int(np.any(A[m]!=B[m],axis=1).sum())])
out=root/'build'/'sensors.csv'
with out.open('w') as f:
    w=csv.writer(f,lineterminator='\n');w.writerow(['window','W_changed','cases','visible_both','n_cuts_changed','vector_changed']);w.writerows(table)
if len(sys.argv)==1: assert out.read_bytes()==(root/'results'/'sensors.csv').read_bytes()
print(out.read_text())
