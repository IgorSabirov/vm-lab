from pathlib import Path
import sys,json,subprocess,datetime,time,hashlib,zipfile
root=Path(__file__).resolve().parents[1]
name=sys.argv[1];dest=Path(sys.argv[2]).resolve()/name
dest.mkdir(exist_ok=False,parents=True)
cmd=['bash','code/replay.sh',name,str(dest)]
t0=time.monotonic()
meta=dict(start_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),command='bash code/replay.sh '+name+' OUTPUT',cwd='package root')
with (dest/'launch.log').open('w') as out:
 r=subprocess.run(cmd,cwd=root,stdout=out,stderr=subprocess.STDOUT)
meta.update(seconds=time.monotonic()-t0,exit_code=r.returncode)
with zipfile.ZipFile(root/'inputs'/(name+'.zip')) as z:
 meta['files_vs_input']={n:hashlib.sha256(z.read(n)).digest()==hashlib.sha256((dest/Path(n).name).read_bytes()).digest() for n in z.namelist() if (dest/Path(n).name).is_file()}
(dest/'job.json').write_text(json.dumps(meta,indent=2))
print(name,meta['exit_code'],[n for n,b in meta['files_vs_input'].items() if not b])
sys.exit(r.returncode)
