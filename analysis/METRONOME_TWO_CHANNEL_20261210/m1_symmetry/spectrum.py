"""Compute parity blocks, eigenpair residuals, leakage amplitudes and control doublets."""
from itertools import permutations
import numpy as np
import pandas as pd
from scipy.linalg import svdvals
from model import EVEN, ODD, F0, FX, OUT, RHO, damped_poles, matrices, modes, transfer

def write(name, rows):
    pd.DataFrame(rows).to_csv(OUT/name,index=False)

def exponent(x,y):
    return np.polyfit(np.log(x),np.log(y),1)[0]

M,K=matrices()
assert np.linalg.eigvalsh(M)[0]>0 and np.linalg.norm(EVEN.T@M@ODD)<1e-14
assert np.linalg.norm(EVEN.T@K@ODD)<1e-12
spec=[]
for tag,block in [('even',EVEN),('odd',ODD)]:
    f,v=modes(M,K,block)
    for j,fj in enumerate(f):
        vec=v[:,j];res=K@vec-(2*np.pi*fj)**2*M@vec
        spec.append(dict(parity=tag,frequency_Hz=fj,abs_board=abs(vec[0]),residual=np.linalg.norm(res),
                         **{f'v_{key}':val for key,val in zip(('X','t','A1','A2','A3','B1','B2','B3'),vec)}))
assert np.allclose(sorted(r['frequency_Hz'] for r in spec),modes(M,K)[0],atol=2e-13,rtol=0)
write('modes.csv',sorted(spec,key=lambda x:x['frequency_Hz']))
write('damped_modes.csv',[dict(frequency_Hz=p.imag/(2*np.pi),amplitude_decay_per_s=-p.real,
    HWHM_Hz=-p.real/(2*np.pi)) for p in damped_poles(M,K)])

leak=[];ports=[]
deltas=np.r_[0,np.geomspace(1e-7,1e-3,17)]
for d in np.r_[-deltas[1:][::-1],deltas]:
    m,k=matrices(delta=d)
    f,v=modes(m,k)
    overlaps=ODD.T@v
    matching=max(permutations(range(8),3),key=lambda p:sum(abs(overlaps[i,p[i]]) for i in range(3)))
    for i,j in enumerate(matching):
        vec=v[:,j]*np.sign(overlaps[i,j])
        leak.append(dict(delta=d,pair=i+1,frequency_Hz=f[j],board_signed=vec[0],
                         odd_overlap=abs(overlaps[i,j]),board_loss_per_unit_energy_s=0.047*vec[0]**2))
    H=transfer(m,k)
    sig=svdvals(H)
    ports.append(dict(delta=d,sigma1=sig[0],sigma2=sig[1],sigma_ratio=sig[1]/sig[0],
                      instantaneous_rank=np.linalg.matrix_rank(m[0:1,2:]),
                      two_frequency_rank=np.linalg.matrix_rank(H,tol=1e-12*sig[0]),
                      **{f'H{a}{b}_{part}':getattr(H[a,b],part) for a in range(2)
                         for b in range(2) for part in ('real','imag')}))
write('leakage.csv',leak);write('ports.csv',ports)
fit=[]
def record_fit(label,x,y,expect):
    slope=exponent(np.asarray(x),np.asarray(y))
    fit.append(dict(quantity=label,slope=slope,x_min=min(x),x_max=max(x)))
    assert abs(slope-expect)<0.002, (label,slope)
for i in range(1,4):
    rows=[r for r in leak if r['pair']==i and 1e-7<=r['delta']<=1.01e-5]
    x=[r['delta'] for r in rows]
    record_fit(f'odd_{i}_amplitude',x,[abs(r['board_signed']) for r in rows],1)
    record_fit(f'odd_{i}_loss',x,[r['board_loss_per_unit_energy_s'] for r in rows],2)
    assert abs(rows[0]['board_signed']/x[0]/(np.sqrt(2)/RHO)-1)<1e-5
rows=[r for r in ports if 1e-7<=r['delta']<=1.01e-5]
record_fit('two_frequency_sigma_ratio',[r['delta'] for r in rows],[r['sigma_ratio'] for r in rows],1)
assert next(r for r in ports if r['delta']==0)['two_frequency_rank']==1
assert all(r['instantaneous_rank']==1 for r in ports)

doublets=[]
for g in np.geomspace(.001,1,25):
    for label,trio,board,n in [('dispersive',(1,1,1.04),FX,2),('resonant',(1,1,1.04),F0,3),
                              ('identical_triplet',(1,1,1),FX,2)]:
        m,k=matrices(gain=g,triplet=trio,board=board)
        all_f,_=modes(m,k,EVEN)
        # For detuned plate the protected and collective branches can be resolved by continuation.
        near=np.sort(all_f[np.argsort(abs(all_f-F0))[:n]])
        doublets.append(dict(gain=g,control=label,low_Hz=near[0],high_Hz=near[-1],gap_Hz=np.ptp(near),
                             middle_Hz=near[1] if n==3 else None))
for label,expected in [('dispersive',2),('resonant',1)]:
    rows=[r for r in doublets if r['control']==label and .001<=r['gain']<=.01001]
    record_fit(label,[r['gain'] for r in rows],[r['gap_Hz'] for r in rows],expected)
assert max(r['gap_Hz'] for r in doublets if r['control']=='identical_triplet')<1e-12
write('doublets.csv',doublets);write('slopes.csv',fit)
print(pd.DataFrame(fit).to_string(index=False))
