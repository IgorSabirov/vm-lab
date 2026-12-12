from pathlib import Path
import subprocess as sp
root=Path(__file__).parent
src=(root/'original/plant.cpp').read_text().split('struct Banks')[0]
src=src.replace('tau,feedback;', 'tau,feedback,jitter;').replace('p=x.q*s-x.angle;', 'p=x.q*s-x.angle-jitter;')
(root/'dynamics.h').write_text(src)
sp.run(['g++','-std=c++17','-O3','-fPIC','-shared','-ffp-contract=off',str(root/'cycle.cpp'),'-o',str(root/'cycle.so')],check=True)
