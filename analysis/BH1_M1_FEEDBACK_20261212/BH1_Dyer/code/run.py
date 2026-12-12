import datetime,json,os,shutil,subprocess,sys,time
from pathlib import Path
out=Path(sys.argv[1]).resolve()
out.mkdir(parents=True,exist_ok=False)
def call(tag,cwd,script,*args):
    cmd=[sys.executable,'-B',str(script),*map(str,args)]
    start=datetime.datetime.now(datetime.timezone.utc).isoformat()
    t=time.perf_counter()
    c=subprocess.run(cmd,cwd=cwd,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    elapsed=time.perf_counter()-t
    a={'cmd':cmd,'cwd':str(cwd),'start':start,'seconds':elapsed,'exit_code':c.returncode}
    (out/f'{tag}.json').write_text(json.dumps(a,indent=2)+'\n')
    (out/f'{tag}.stdout').write_bytes(c.stdout)
    (out/f'{tag}.stderr').write_bytes(c.stderr)
    if c.returncode or tag in ['compare','geometry']:
        print(c.stdout.decode(), c.stderr.decode())
    c.check_returncode()
shutil.copy('inputs/bh1/verify_resolution.py',out)
call('bh1',out,'verify_resolution.py')
call('dyer','inputs/dyer',Path('code/author.py').resolve())
call('compare','.','code/compare.py',out)
if Path('code/geometry.py').exists():
    call('geometry','.','code/geometry.py',out)
