from common import *
import subprocess
sys.path.append(str(Path('local').resolve()))
import run
base=[run.seeded(t) for t in ('001110','101100')]
for name,h,states in [('pair',512,systems()),('main',256,base+[run.pulse(z)[0] for z in base])]:
 (out/(name+'_mirror.csv')).write_bytes(subprocess.check_output([sys.executable,'-B','mirror/probe.py',str(h),*map(word,states)]))
