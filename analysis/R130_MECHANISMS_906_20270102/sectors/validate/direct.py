import subprocess,tempfile, csv
from pathlib import Path
from itertools import product
p=Path(__file__).resolve().parent
def matrix(name):
    with name.open() as f:
        return [[int(x) for x in row[1:]] for row in list(csv.reader(f))[1:]]
with tempfile.TemporaryDirectory() as d,(p/'direct.csv').open('w') as f:
    f.write('r,n,m,k,'+','.join('d%d_%s'%(t,s) for t in (1,2,3) for s in ('Sp','Sm','Gp','Gm'))+'\n')
    exe=Path(d)/'check'
    subprocess.run(['g++','-DSCALAR','-std=c++17','-O3',str(p/'direct.cpp'),'-o',str(exe)],check=True)
    for r in (16,1):
        for n in range(2,4 if r==16 else 7):
            a,b=[matrix(p.parent/P/('N%d_r%d.csv'%(n,r))) for P in ('compare_finite','third_by_count')]
            text=subprocess.check_output([str(exe),str(n),str(r)],text=True)
            f.write(text)
            lines=text.splitlines()
            assert len(lines)==(n+1)**2
            for line in lines:
                rr,nn,i,j,*z=map(int,line.split(','))
                assert rr==r and nn==n and len(set(z[:4]))==1 and z[4]==z[5] and z[8]==z[9]
                assert z[7]-z[6]==n*a[i][j]
                assert z[11]-z[10]==n*b[i][j]
            print('r',r,'n',n,'all', (16*r)**n, 'words, four rays and three steps, all sectors match',flush=True)
