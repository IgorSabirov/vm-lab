import os, subprocess, sys, time, pathlib, json, datetime
out=pathlib.Path(sys.argv[1]);stage=sys.argv[2];cmd=sys.argv[3:]
out.mkdir(parents=True,exist_ok=True)
t=time.monotonic(); utc=datetime.datetime.now(datetime.timezone.utc).isoformat()
with (out/(stage+'.stdout')).open('wb') as stdout, (out/(stage+'.stderr')).open('wb') as stderr:
    run=subprocess.run(cmd,stdout=stdout,stderr=stderr)
(out/(stage+'.json')).write_text(json.dumps(dict(command=cmd,cwd=os.getcwd(),started=utc,seconds=time.monotonic()-t,exit_code=run.returncode),indent=2)+'\n')
sys.exit(run.returncode)
