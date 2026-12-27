"""Select a coherent primary triplet and the four separately recomputed reservoir controls."""
import csv,json,shutil,tempfile,subprocess,sys
from pathlib import Path
out=Path('results')
fast=Path('tabulated')
main=['control_control','pulse_A','pulse_B']
res=['dust_A','dust_B','radiation_A','radiation_B']
fine_only='--all-tabulated' in sys.argv
inputs={key:(out if key in main and not fine_only else fast) for key in main+res}
dest=fast if fine_only else out
with tempfile.TemporaryDirectory() as d:
    root=Path(d)
    (root/'results').mkdir()
    (root/'validation').mkdir()
    shutil.copy('original/bbn_158kev/collect.py',root/'collect.py')
    shutil.copy('validation/tabulated.json',root/'validation')
    for lab,source in inputs.items():
        for suffix in ['.csv','.json','.native.json']:
            shutil.copy(source/(lab+suffix),root/'results')
    subprocess.run([sys.executable,str(root/'collect.py')],check=True)
    for name in ('results.csv','release.csv','expansion.csv'):
        with (root/'results'/name).open() as f:items=list(csv.DictReader(f))
        for r in items:r['history_dir']=str(inputs[r['case']])
        with (dest/name).open('w') as f:
            wr=csv.DictWriter(f,fieldnames=items[0].keys())
            wr.writeheader();wr.writerows(items)
