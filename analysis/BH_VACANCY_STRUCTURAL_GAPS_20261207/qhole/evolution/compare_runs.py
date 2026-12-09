"""Read the committed .tgz science records directly; make a compact JSON table."""
import argparse
import csv
import io
import json
from pathlib import Path
import tarfile
import numpy as np

def load_member(archive,name):
    for member in archive.getmembers():
        if Path(member.name).name==name and member.isfile(): return archive.extractfile(member).read()
    raise KeyError(name)

def summarize(folder):
    catalogue=json.loads((folder/'runs.json').read_text())
    rows=[]
    for r in catalogue:
        with tarfile.open(folder/(r['tag']+'.tgz'),'r:gz') as z:
            q=np.atleast_1d(np.genfromtxt(io.BytesIO(load_member(z,'radial-series.csv')),names=True,delimiter=','))
        es=r['events']
        first=es[0] if es else None
        both=[e for e in es if float(e.get('R_fd',-1))>0]
        agree=[e for e in both if abs(float(e['R_fd'])/float(e['R'])-1)<.05 and
               abs(float(e['integrated_twogm'])/float(e['R'])-1)<.05]
        summary={k:r[k] for k in ('tag','alpha','dx','separation','kind','smoothing','box','sign','exit_code','last_sample','outer_causal_label')}
        summary.update(first=first,records=len(es),both_methods=len(both),agreement_5pct_records=len(agree),
                       first_agreement=agree[0] if agree else None,last_agreement=agree[-1] if agree else None,
                       min_U_over_R=float(min(q['min_U_over_R'])) if 'min_U_over_R' in q.dtype.names else None,
                       min_future_margin_fd=float(min(q['min_future_margin_fd'])) if 'min_future_margin_fd' in q.dtype.names else None,
                       max_gamma_constraint=float(max(q['max_gamma_constraint'])),balance=r['balance'],
                       sampled_wall=float(q['wall_R'][-1]),final_phi0=float(q['f0'][-1]),final_nu0=float(q['nu0'][-1]) if np.isfinite(q['nu0'][-1]) else None,
                       min_first_finder=r['min_out_factor'],central_history={str(t):float(np.interp(t,q['t'],q['f0'])) for t in (0,1,2,3,4,5,6,8,10,12,16,20,24) if t<=q['t'][-1]+1e-9})
        rows.append(summary)
    return rows

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path)
    args=parser.parse_args()
    print(json.dumps(summarize(args.folder),indent=2,allow_nan=False))
