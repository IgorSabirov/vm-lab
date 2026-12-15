import subprocess,sys,json,time,datetime
from pathlib import Path
k=sys.argv[1];a=Path('runs/'+k)
s=time.monotonic();dt=datetime.datetime.now(datetime.timezone.utc).isoformat()
cmd=['bash','reproduce.sh',sys.argv[2]]
with a.with_suffix('.log').open('x') as f:
 p=subprocess.run(cmd,stdout=f,stderr=-2)
a.with_suffix('.json').write_text(json.dumps(dict(cmd=cmd,start=dt,seconds=time.monotonic()-s,exit_code=p.returncode),indent=2))
print(a.with_suffix('.log').read_text())
sys.exit(p.returncode)
