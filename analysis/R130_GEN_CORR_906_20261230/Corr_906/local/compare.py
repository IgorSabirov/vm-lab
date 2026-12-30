from pathlib import Path
import csv,sys,math
A=Path('results');B=Path(sys.argv[1])
for f in A.iterdir():
    if not f.is_file(): continue
    g=B/f.name
    if f.read_bytes()==g.read_bytes():continue
    assert f.name.startswith(('spectrum','trajectory','classify','convergence','decoder_check','phase_product')),f
    rows=list(csv.reader(open(f)));rerun=list(csv.reader(open(g)))
    assert len(rows)==len(rerun)
    for i,(q,z)in enumerate(zip(rows,rerun)):
        assert len(q)==len(z)
        for j,(a,b)in enumerate(zip(q,z)):
            if a==b: continue
            assert math.isclose(float(a),float(b),rel_tol=1.e-6,abs_tol=1.e-7),(f.name,i,j,a,b)
print('local: exact tables and numerical controls OK')
