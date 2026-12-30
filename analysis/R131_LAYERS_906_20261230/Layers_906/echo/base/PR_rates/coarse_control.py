"""Disentangle grid and ordinate changes in the archived forward-rate comparison."""
from pathlib import Path
import csv, json, argparse
import numpy as np
root=Path(__file__).resolve().parent
p=argparse.ArgumentParser()
p.add_argument('canonical',type=Path)
args=p.parse_args()
rx=json.loads(args.canonical.read_text())['rates']['reactions']
files=[s.split(', ') for s in (root/'small.txt').read_text().splitlines()]
assert len(files)==len(rx)==12
rows=[]
for r,(channel,name) in zip(rx,files):
    u,v,err=np.loadtxt(root/name).T
    g=np.array(r['T9'])
    assert g[0]==u[0] and g[-1]==u[-1]
    projected=np.interp(g,u,v)
    for t in (0.2,0.4,0.7496782,0.8,1.0,1.3):
        L=np.interp(t,g,r['values'])
        C=np.interp(t,g,projected)
        P=np.interp(t,u,v)
        g0=100*(C-P)/P
        h0=100*(L-C)/P
        total=100*(L-P)/P
        assert abs(g0+h0-total)<1e-12
        rows.append([r['id'],channel,t,L,C,P,total,g0,h0])
with (root/'grid_control.csv').open('w') as f:
    out=csv.writer(f)
    out.writerow(['LINX_id','PRIMAT_id','T9','LINX_linear','PRIMAT_projected_to_LINX','PRIMAT_table_linear','100(L-P)/P','100(C-P)/P','100(L-C)/P'])
    out.writerows(rows)
