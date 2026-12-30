"""Odd perturbation of the spectral remainder only. Not lepton transport.
GPL-3.0-or-later. Reuse the spectral integrals saved by slice.py.
"""
from clock import C, np, emit, out
def test(m,q,sch):
    d=np.load(out/(m+'_rates.npz'))
    u=d['base']+d['live']
    a=d['nu']-d['anti_capture']-d['beta']
    def solve(r):return C.solve(m,q=q,scheme=sch,weak=np.maximum(r,1e-25))[:3]
    def mix(rate,fraction):
        return (rate.sum(axis=1)/fraction.sum(axis=1))[:,None]*fraction
    u=np.maximum(u,1e-25)
    base=solve(u)
    result=[]
    for eps in [-.01,-.005,-.001,0.,.001,.005,.01]:
        v=np.maximum(u+eps*a,1e-25)
        y=solve(v)
        full=C.delta(y,base)
        s=C.delta(solve(mix(v,u)),base)
        f=C.delta(solve(mix(u,v)),base)
        half=.5*(full-f-s)
        result.append(dict(name=m,q=q,scheme=sch,epsilon=eps,**C.vec(y,'end_'),**C.vec(full),**C.vec(s+half,'Gamma_'),**C.vec(f+half,'fraction_')))
    return result
if __name__=='__main__':
    rows=[r for m in ['H','QD'] for q,sch in [(1600,'A'),(3200,'A'),(3200,'R')] for r in test(m,q,sch)]
    emit('odd',rows)
    print('Signed perturbations',len(rows))
    for r in rows:
        if r['q']==3200 and r['scheme']=='A' and abs(r['epsilon'])==.01:
            print(r['name'],r['epsilon'],r['Y'],r['Gamma_Y'],r['fraction_Y'])
