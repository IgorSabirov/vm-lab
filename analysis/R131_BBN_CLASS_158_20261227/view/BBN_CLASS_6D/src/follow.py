"""Check all residual model improvements above 0.01 from the final local response
with a direct evaluation. The coordinates of these two checks are chosen after
the main study. The report records their actual effect separately.
"""
from search import *
import forward,threading
def test(pair):
    c,m=pair
    s0=next(r for r in csv.DictReader((out/'summary/fits.csv').open()) if r['case']==c and r['mode']==m)
    key=s0['key']
    x=np.array(json.loads((out/'runs'/key/'done.json').read_text())['x'])
    v=np.load(out/'runs'/key/'bins.npy')
    J=np.load(out/'polish'/(c+'_'+m+'.npz'))['J']
    u,d=modelstep(x,v,J,m,.75)
    if d['predicted_gain']<=.01:return
    w=solve(c,x+u)
    t=details(c,m,x+u,w)
    r=dict(case=c,mode=m,origin=key,proposed_key=t['key'],predicted_gain=d['predicted_gain'],actual_gain=chi(v,m)-chi(w,m),
        chi_before=chi(v,m),chi_after=chi(w,m),**{k:t[k] for k in ('omega_b','omega_c','H0','n_s','ln_1e10_As','tau','Yp','yp2')})
    log('control',r)
    return r
if __name__=='__main__':
    forward.out=out/'followup'
    forward.out.mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        rows=[r for r in pool.map(test,[(c,m) for c in CASES for m in modes]) if r]
    if rows:
        with (forward.out/'test.csv').open('x',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]))
            w.writeheader();w.writerows(rows)
