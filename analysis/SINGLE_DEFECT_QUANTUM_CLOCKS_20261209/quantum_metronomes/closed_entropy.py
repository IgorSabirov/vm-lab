"""Entropy of quantum clocks, plus a local unitary on the support at both population matches."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from clocks import Clocks

def marginal(psi,keep):
    dims=(2,2,psi.size//4)
    other=tuple(i for i in range(3) if i not in keep)
    v=psi.reshape(dims).transpose((*keep,*other)).reshape(int(np.prod([dims[i] for i in keep])), -1)
    return v@v.conj().T

def entropy(rho):
    w=np.linalg.eigvalsh(rho)
    assert w[0]>-1e-12 and abs(sum(w)-1)<1e-11
    w=w[w>1e-15]
    return float(-sum(w*np.log2(w)))

def record(p):
    subs={(0,):'A',(1,):'B',(2,):'b',(0,1):'AB',(0,2):'Ab',(1,2):'Bb'}
    s={name:entropy(marginal(p,idx)) for idx,name in subs.items()}
    for a,b in [('A','Bb'),('B','Ab'),('b','AB')]:
        assert abs(s[a]-s[b])<1e-11
    return {f'S_{k}':v for k,v in s.items()}|dict(S_global=0.,I_AB=s['A']+s['B']-s['AB'],I_AB_bus=2*s['b'],total_correlation=s['A']+s['B']+s['b'])

def save_csv(file,rows):
    with open(file,'w') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)

def support_test(m,state,stage):
    # Multiply the three nonzero Schmidt branches by independent phases on the bus.
    # Up to four total excitations can occur after the operation.
    bus=marginal(state,(2,))
    w,V=np.linalg.eigh(bus); V=V[:,np.argsort(w)[::-1][:3]]
    projectors=[np.outer(v,v.conj()) for v in V.T]
    components=np.stack([(state.reshape(4,m.levels)@P.T).ravel() for P in projectors])
    assert np.linalg.norm(components.sum(axis=0)-state)<1e-12
    U=expm(-1j*m.H)
    future=U.conj().T@m.lowerB@U
    derivative=1j*(m.nA@future-future@m.nA)
    def energy(p):return float(np.vdot(p,m.H@p).real)
    def chi(p):
        z=np.vdot(p,future@p)
        return float((np.vdot(p,derivative@p)/z).imag),float(2*abs(z))
    def make(x,y):
        return np.array([1.,np.exp(1j*x),np.exp(1j*y)])@components
    e0=energy(state)
    ref=record(state);rows=[]
    for j in range(73):
        x=j*np.pi/36
        e_0,e_pi,e_half=[energy(make(x,y)) for y in [0,np.pi,np.pi/2]]
        avg=(e_0+e_pi)/2
        a=e_0-avg;b=e_half-avg;r=np.hypot(a,b)
        if r<1e-13 or abs(e0-avg)>r+1e-13:continue
        angle=np.arccos(np.clip((e0-avg)/r,-1,1))
        for y in (np.arctan2(b,a)+angle,np.arctan2(b,a)-angle):
            p=make(x,y)
            err_marg=max(np.linalg.norm(marginal(p,inds)-marginal(state,inds)) for inds in [(0,1),(2,),(0,),(1,)])
            err_entropy=max(abs(record(p)[k]-ref[k]) for k in ref)
            err_energy=abs(energy(p)-e0)
            assert max(err_marg,err_entropy,err_energy)<2e-11
            ch,vis=chi(p)
            fd,_,_=m.probe(p,1,eps=.0001)
            assert abs(ch-fd)<2e-7
            rows.append(dict(phi_1=x,phi_2=y,chi=ch,B_contrast=vis,energy=energy(p),
                             max_marginal_error=err_marg,max_entropy_error=err_entropy,energy_error=err_energy))
    assert rows
    save_csv(f'entropy_preserving_{stage}.csv',rows)
    return dict(original_chi=chi(state)[0],original_contrast=chi(state)[1],original_energy=e0,
                bus_spectrum=sorted(w[w>1e-12],reverse=True),rows=len(rows),min_chi=min(rows,key=lambda a:a['chi']),max_chi=max(rows,key=lambda a:a['chi']),
                examples=[r for r in rows if np.isclose(r['phi_1'],np.pi/2) or np.isclose(r['phi_1'],np.pi)])
def main():
    m=Clocks(levels=5);initial=m.pulse(m.psi0,-np.pi/6)
    rowdata=list(csv.DictReader(open('signed_returns.csv')))
    match=[float(x['g_t']) for x in rowdata if x['angle_deg']=='-30' and int(x['match'])<=2]
    tb=next(i['g_t'] for i in json.loads(Path('signed_bell.json').read_text()) if i['angle_deg']==-30)
    key=[]
    for name,t in zip(['initial','match1','match2','max_CHSH'],[*match,tb]):
        for group,p0 in [('reference',m.psi0),('shift',initial)]:
            p=m.step(p0,t)
            key.append(dict(stage=name,case=group,gt=t,**record(p)))
    save_csv('closed_key.csv',key)
    ts=[]
    for t in np.linspace(0,12,241):
        for group,p in [('reference',m.psi0),('shift',initial)]:
            ts.append(dict(case=group,gt=t,**record(m.step(p,t))))
    save_csv('closed_series.csv',ts)
    result={f"match{i}":support_test(m,m.step(initial,match[i]),f"match{i}") for i in (1,2)}
    print(json.dumps(key,indent=1));print(json.dumps(result,indent=1))
    Path('support_result.json').write_text(json.dumps(result,indent=2))
if __name__=='__main__':main()
