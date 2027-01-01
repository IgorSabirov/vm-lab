"""Fresh 4096-node LINX runs. F=0 is shared by both labels."""
from pathlib import Path
import csv,json,os
from fractions import Fraction
p=Path('tabulated')
out=Path('results')
def data(name):return json.loads((p/(name+'.json')).read_text())
base=data('control_control')['N_eff_rad']
rows=[]
for lab,R in [('A',Fraction(19,144)),('B',Fraction(5,36))]:
    for F in [Fraction(0),Fraction(1,2),Fraction(1)]+([Fraction(19,20)] if lab=='B' else []):
        name='control_control' if F==0 else 'half_'+lab if F==Fraction(1,2) else 'pulse_'+lab if F==1 else 'equal_B'
        j=data(name)
        rows.append(dict(case=lab,F=float(F),R=float(F*R),N_eff=j['N_eff_rad'],delta_N_eff=j['N_eff_rad']-base,
                         LINX_Yp=j['LINX']['Yp'],LINX_D_H=j['LINX']['D_H'],H_at_event=j['H_at_release_s_inv'],
                         baryon_error_PRIMAT=j['PRIMAT']['baryon_residual'],steps=j['LINX']['steps'],source='tabulated/'+name+'.json'))
with (out/'scale.tmp').open('w') as f:
    w=csv.DictWriter(f,fieldnames=rows[0].keys())
    w.writeheader();w.writerows(sorted(rows,key=lambda r:(float(r['F']),r['case'])))
os.replace(out/'scale.tmp',out/'scale.csv')
