from pathlib import Path
from subprocess import run
import sys,time,datetime,json
log=Path(sys.argv[1]); cmd=sys.argv[2:]
base=time.monotonic()
now=datetime.datetime.now(datetime.timezone.utc).isoformat()
with log.open('xb') as f:
    p=run(cmd,stdout=f,stderr=-2)
log.with_suffix('.json').write_text(json.dumps(dict(cwd='XiBirth',cmd=cmd,start_utc=now,seconds=time.monotonic()-base,exit=p.returncode),indent=2)+'\n')
print(log.read_text()[-1100:])
sys.exit(p.returncode)
