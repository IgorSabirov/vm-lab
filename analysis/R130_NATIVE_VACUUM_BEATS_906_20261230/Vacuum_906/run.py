"""Complete offline repeat from inputs in an empty directory."""
from pathlib import Path
import argparse,sys,subprocess,tempfile,shutil,platform,time,hashlib,json,datetime
base=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--log',type=Path)
    opts=parser.parse_args()
    if not __debug__:raise RuntimeError('Assertions required')
    info=dict(python=platform.python_version(),platform=platform.system(),commands=[])
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp)
        for f in ('sources.json','plan.json','vacuum.py','vacuum_cross.py','compare.py','render.py','base.html.in',*json.loads((base/'sources.json').read_text())['files']):
            (p/f).parent.mkdir(exist_ok=True);shutil.copyfile(base/f,p/f)
        for script in ('vacuum.py','vacuum_cross.py','compare.py','render.py'):
            start=time.monotonic()
            when=datetime.datetime.now(datetime.timezone.utc).isoformat()
            r=subprocess.run([sys.executable,'-B',script],cwd=p,capture_output=True,text=True)
            info['commands'].append(dict(cmd='python3 -B '+script,start_utc=when,exit_code=r.returncode,seconds=round(time.monotonic()-start,3),stdout=r.stdout,stderr=r.stderr,script_sha256=sha(p/script)))
            print(r.stdout,r.stderr,end='',flush=True)
            r.check_returncode()
        files=lambda d:{f.relative_to(d) for f in d.rglob('*.csv')}|{Path('REPORT.html')}
        assert files(p)==files(base) and len(files(p))==8
        info['matches']={}
        for f in sorted(files(p)):
            assert (p/f).read_bytes()==(base/f).read_bytes(),f
            info['matches'][str(f)]=sha(p/f)
        print('Identical: 7 CSV and REPORT.html')
        if opts.log:opts.log.write_text(json.dumps(info,indent=2,ensure_ascii=False)+'\n')
if __name__=='__main__':main()
