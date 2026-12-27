"""Start the two CLASS series as each .02242 grid result becomes available.
The unmodified fixed.sh checks the completed input against direct BBN values.
"""
from pathlib import Path
import os,csv,sys,json,time,subprocess,math,datetime
R=Path(os.environ['OUT']);d=R/'early';d.mkdir()
root=Path(__file__).resolve().parents[1]
run=root/'inputs/cmb_fixed/spectra.py'
grid,history=map(Path,sys.argv[1:])
names=['control_control','pulse_A','pulse_B']
combined=[]
for name in names:
    while True:
        rows=list(csv.DictReader(grid.open()))
        row=next((q for q in rows if q['case']==name and float(q['omega_b'])==.02242),None)
        if row:break
        time.sleep(3)
    h=list(csv.DictReader((history/(name+'.csv')).open()))[-1]
    C=7/8*(4/11)**(4/3)
    neff=(3*float(h['rho_one_nu'])/float(h['rho_gamma'])/C+float(h['rho_dr'])/float(h['rho_gamma'])/C)
    values={'case':name,'N_eff':neff,'LINX_Yp':row['Yp']}
    combined.append(values)
    csvpath=d/(name+'.csv')
    with csvpath.open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(values));w.writeheader();w.writerow(values)
    for which,flags in [('fixed',[]),('angle',['--theta100','1.040301'])]:
        cmd=[sys.executable,str(run),os.environ['CLASS'],str(csvpath),str(d/which),*flags]
        start=datetime.datetime.now(datetime.timezone.utc).isoformat();tic=time.monotonic()
        p=subprocess.run(cmd)
        (d/(which+'_'+name+'.json')).write_text(json.dumps(dict(cmd=cmd,start=start,seconds=time.monotonic()-tic,exit=p.returncode)))
        p.check_returncode()
with (d/'bbn_input.tmp').open('w') as f:
    w=csv.DictWriter(f,fieldnames=list(combined[0]));w.writeheader();w.writerows(combined)
(d/'bbn_input.tmp').rename(d/'bbn_input.csv')
