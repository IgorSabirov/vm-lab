"""Use the PR266 bbn.py main entry point at all original profile densities."""
from pathlib import Path
import sys,csv,json
sys.path.insert(0,'original/cmb_sixfit')
import run,bbn
p=Path('results')
fits=list(csv.DictReader(open('original/cmb_sixfit/results/profile_minima.csv')))
Path('fitfiles').mkdir(exist_ok=True)
files=[]
for i,r in enumerate(fits):
    f={'case':r['case'],'omega_b':float(r['omega_b'])}
    path=Path('fitfiles/%02i.json'%i)
    path.write_text(json.dumps(f)+'\n')
    files.append(str(path))
print('Direct fits',flush=True)
sys.argv=['bbn.py','original/bbn_158kev/histories','results/bbn_at_fits.csv','--fit-files',*files]
bbn.main()
print('Direct fits complete',flush=True)
import extras
