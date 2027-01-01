"""Repeat the author's experiment and compare the source basin table on every row."""
import os,csv,io,zipfile,sys,tempfile,subprocess
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
def compare(actual):
    with zipfile.ZipFile('input/metronomes_moving_base.zip') as z:
        known=list(csv.DictReader(io.StringIO(z.read('data/basins.csv').decode())))
    got=list(csv.DictReader(actual.open()))
    assert len(known)==len(got)==480
    with open('comparison.csv','w') as f:
        w=csv.writer(f);w.writerow(['drag','id','expected','actual','abs_omega_error','abs_omega1_error','abs_omega2_error'])
        for a,b in zip(known,got):
            assert all(a[k]==b[k] for k in ('drag','id','branch'))
            dif=[abs(float(a[k])-float(b[k])) for k in ('omega_signal','omega1','omega2')]
            assert max(dif)<=1e-10
            w.writerow([a['drag'],a['id'],a['branch'],b['branch'],*dif])
if len(sys.argv)>1:
    compare(Path(sys.argv[1]))
else:
    with tempfile.TemporaryDirectory() as tmp:
        with zipfile.ZipFile('input/metronomes_moving_base.zip') as z:
            z.extractall(tmp,[n for n in z.namelist() if not n.startswith('data/')])
        subprocess.run([sys.executable,'experiment.py'],cwd=tmp,check=True)
        compare(Path(tmp)/'data/basins.csv')
