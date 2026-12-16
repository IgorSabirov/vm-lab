"""Verify aggregate counts and compute assignment ranks and test the projection metric on synthetic signals."""
from pathlib import Path
import csv, math
from decimal import Decimal
import numpy as np
base = Path(__file__).resolve().parent
def table(file):
    with (base/file).open() as stream:
        return list(csv.DictReader(stream))

rows = table('summary.csv')
assert len(rows) == 5
for case in rows:
    n = int(case['n'])
    lower, equal, higher = (int(case[k]) for k in ('below', 'equal', 'above'))
    assert min(lower, higher) >= 0 and equal >= 1
    total = int(case['permutations'])
    assert lower + equal + higher == total == math.factorial(n)
    rank = equal + higher
    observed = Decimal(case['r_observed'])
    alternative = Decimal(case['r_alternative'])
    mean = Decimal(case['r_permutation_mean'])
    assert abs((observed + (n-1)*alternative)/n - mean) <= Decimal('0.0001')
    print(case['sample'], rank, total, f'{rank/total:.6f}')

def basis(arr):
    a=arr-arr.mean(axis=-2,keepdims=True)
    q,s,v=np.linalg.svd(a,full_matrices=False)
    assert np.all(s[:,-1]>s[:,0]*1e-10)
    return q
def projdist(a,b):
    u=basis(a)
    v=basis(b)
    cos2=np.sum((u.swapaxes(-2,-1)@v)**2,axis=(-2,-1))
    return np.sqrt(np.clip(1-cos2/3,0,1))

# A synthetic check with a different change of coordinates on each side.
t=np.linspace(-1,1,25)
left=np.column_stack([t,t**2,np.sin(6*t)])[None,:,:]
right=np.column_stack([t**3,t**2,np.cos(5*t)])[None,:,:]
M=np.array([[1,2,1],[0,2,3],[0,0,1]])
N=np.array([[2,-2,2],[0,1,3],[1,1,1]])
assert abs(np.linalg.det(M)*np.linalg.det(N))>1.e-6
d=projdist(left,right)
e=projdist(left@M+[1,2,3],right@N-[3,2,1])
np.testing.assert_allclose(d,e,rtol=0,atol=1.e-12)
print('Synthetic affine control:',d[0],e[0])
