"""Independent finite-field check using the full L=12 spin Hamiltonian in one symmetry sector."""
import numpy as np
from scipy.sparse import coo_matrix

L=12
m=1
eta=1
kappa=1.04
size=1<<L
mask=size-1
k=2*np.pi*m/L
seen=set()
rows=[]; cols=[]; data=[]
orbit_count=0
for rep in range(size):
    if rep in seen:
        continue
    phases={}
    for inv in (0,1):
        y=rep^(inv*mask)
        for shift in range(L):
            phases[y]=phases.get(y,0)+eta**inv*np.exp(-1j*k*shift)
            y=((y<<1)&mask)|(y>>(L-1))
    seen.update(phases)
    norm=np.linalg.norm(list(phases.values()))
    if norm<1e-8:
        continue
    for y,amplitude in phases.items():
        rows.append(y)
        cols.append(orbit_count)
        data.append(amplitude/norm)
    orbit_count+=1
U=coo_matrix((data,(rows,cols)),shape=(size,orbit_count)).tocsr()
states=np.arange(size,dtype=np.int64)
# Direct Ising energy including the same additive constant as the defect counts.
def bond_energy(shift):
    rolled=((states<<shift)&mask)|(states>>(L-shift))
    return L-2*np.bitwise_count(states^rolled).astype(int)
diagonal=-bond_energy(1)+kappa*bond_energy(2)+kappa*L
H0=(U.conj().T@U.multiply(diagonal[:,None])).toarray()
XU=sum(U[states^(1<<i)] for i in range(L))
X=(U.conj().T@XU).toarray()
assert np.max(np.abs(X-X.conj().T))<1e-10
for h in (0.004,0.002,0.001,0.0005,0.00025):
    ev=np.linalg.eigvalsh(H0-h*X)
    e=ev[np.argmin(abs(ev-4*kappa))]
    print(f'L={L} m={m} eta={eta} h={h:.5f} (E-4*kappa)/h^2={(e-4*kappa)/h**2:.8f}')
