"""Independent energy and grid checks. Argument is Nu_906/transport/. No network."""
from pathlib import Path
import csv,sys
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.integrate import simpson
from scipy.interpolate import PchipInterpolator
src=Path(sys.argv[1]);out=Path(sys.argv[2])if len(sys.argv)>2 else Path(__file__).resolve().parent
out.mkdir(parents=True,exist_ok=True)
d=np.loadtxt(src/'NEVOPRIMAT.csv',delimiter=',')
n=np.loadtxt(src/'NEVOGrid.csv',delimiter=',')
assert d.shape==(600,86) and n.shape==(80,)
# Jacobi matrix for ordinary Laguerre polynomials. Retain y <= 36.
a=np.arange(439.)
all_nodes=eigh_tridiagonal(2*a+1,a[1:],eigvals_only=True)
x,u=eigh_tridiagonal(2*a+1,a[1:],select='i',select_range=(0,79),lapack_driver='stebz')
assert np.count_nonzero(all_nodes<=36)==80 and max(abs(all_nodes[:80]-n))<1e-10
w=u[0]**2*n**3/(1+np.exp(-n))
eps=(w@(1+d[:,6:]).T)/(7*np.pi**4/120*d[:,2]**4)-1
assert np.max(abs(eps))<1e-9
lg=np.log(d[:,0]);z=d[:,1];T=z*.51099895/d[:,0]
E=(7*np.pi**2/120)*(d[:,2:5]**4).sum(axis=1)
N=d[:,5]
e=E[-1]-E[0]
def integral(a):return simpson(a*z**4,x=lg)
# Standard transport, never a calculation for a modified Hubble rate.
m=[('order',439),('nodes',len(n)),('largest_node',n[-1]),('node_max_error',max(abs(all_nodes[:80]-n))),('energy_max_rel_error',np.max(abs(eps))),('relative_comoving_gain',e/E[0]),('gain_in_Tcm4',e),('integral_raw',integral(N)),('integral_positive',integral(np.maximum(N,0.))),('negative_nodes',np.sum(N<0))]
for key,value in m:print(key,value)
with (out/'grid_check.csv').open('w',newline='')as f:
 w=csv.writer(f,lineterminator='\n');w.writerow(['key','value']);w.writerows(m)
with (out/'heating.csv').open('w',newline='')as f:
 w=csv.writer(f,lineterminator='\n');w.writerow(['T_gamma_MeV','fraction_of_net_gain_remaining','rel_energy_still_to_gain'])
 for t in [8.617333,3.,1.,.8,.4,.2,.1,.083989657,.082763536,.08,.05,.02]:
    energy=PchipInterpolator(np.log(T[::-1]),E[::-1])(np.log(t))
    w.writerow([t,(E[-1]-energy)/e,(E[-1]-energy)/energy])
