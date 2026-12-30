"""Compare archived and rerun discrete quantities exactly. Floating diagnostics permit roundoff."""
from pathlib import Path
import csv,math,sys
numerical=set('radial_test rel_energy_error momentum delta_radial_test rms_x rms_v max_x max_v max_rms_x max_rms_v common_rms_x common_rms_v min_active_d1024 min_active_d2048 max_energy1024 max_energy2048'.split())
def check(src,dst):
    files=lambda base:sorted(p.name for p in base.glob('*.csv'))
    assert files(src)==files(dst)
    for f in files(src):
        with (src/f).open() as a,(dst/f).open() as b:
            x,y=csv.DictReader(a),csv.DictReader(b)
            assert x.fieldnames==y.fieldnames
            for k,(p,q) in enumerate(zip(x,y,strict=True),2):
                if p==q:continue
                for col in p:
                    if p[col]==q[col]:continue
                    assert col in numerical and math.isclose(float(p[col]),float(q[col]),rel_tol=1e-6,abs_tol=1e-9),(f,k,col,p[col],q[col])
    print('Verified',len(files(src)),'CSV files.')
if __name__=='__main__':check(Path(sys.argv[1]),Path(sys.argv[2]))
