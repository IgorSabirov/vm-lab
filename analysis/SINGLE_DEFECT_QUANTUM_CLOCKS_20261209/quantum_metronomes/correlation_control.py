"""Diagnostic intervention at the second population match; no conditioning on a measurement."""
import csv,json
import numpy as np
from scipy.linalg import expm
from clocks import Clocks,kron

def reduced_product(state,d):
    v=state.reshape(2,2,d)
    A=np.einsum("abk,cbk->ac",v,v.conj())
    B=np.einsum("abk,ack->bc",v,v.conj())
    mode=np.einsum("abk,abl->kl",v,v.conj())
    return kron(A,B,mode)

def run():
    # Up to two quanta in the marginal of the mode plus two in product clocks.
    m=Clocks(levels=5)
    row=next(x for x in csv.DictReader(open("signed_returns.csv")) if x['angle_deg']=='-30' and x['match']=='2')
    t=float(row["g_t"]); V=expm(-1j*m.H)
    future_B=V.conj().T@m.lowerB@V
    derivative=1j*(m.nA@future_B-future_B@m.nA)
    def response(r):
        readout=np.trace(r@future_B)
        change=np.trace(r@derivative)
        return float((change/readout).imag),float(2*abs(readout))
    items=[]
    for title,initial in [("control",m.psi0),("shift",m.pulse(m.psi0,-np.pi/6))]:
        p=m.step(initial,t);pure=np.outer(p,p.conj());uncorrelated=reduced_product(p,5)
        for tag,r in [("intact",pure),("product_of_marginals",uncorrelated)]:
            chi,C=response(r)
            eps=.0005;Q=np.diag(np.exp(-1j*eps*np.diag(m.nA)))
            zp=np.trace((Q@r@Q.conj().T)@future_B);zm=np.trace((Q.conj().T@r@Q)@future_B)
            assert abs(np.angle(zp/zm)/(2*eps)-chi)<5e-7
            items.append(dict(case=title,joint=tag,phase_response=chi,B_contrast=C))
        assert np.isclose(response(pure)[0],float(row["chi_B_control" if title=="control" else "chi_B_shift"]),atol=5e-7)
    print(json.dumps(items,indent=2));open("correlation_control.json","w").write(json.dumps(items,indent=2))
if __name__=="__main__":run()
