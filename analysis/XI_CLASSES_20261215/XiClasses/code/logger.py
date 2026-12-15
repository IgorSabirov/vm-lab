import sys,time,json,datetime,subprocess
from pathlib import Path
name=Path("runs",sys.argv[1]);cmd=sys.argv[2:];t=time.monotonic();now=datetime.datetime.now(datetime.timezone.utc).isoformat()
with name.with_suffix(".log").open("x") as f:
 p=subprocess.run(cmd,stdout=f,stderr=-2)
name.with_suffix(".json").write_text(json.dumps(dict(cmd=cmd,start=now,wall_seconds=time.monotonic()-t,exit_code=p.returncode),indent=2)+'\n')
print(name.with_suffix(".log").read_text()[-1600:])
sys.exit(p.returncode)
