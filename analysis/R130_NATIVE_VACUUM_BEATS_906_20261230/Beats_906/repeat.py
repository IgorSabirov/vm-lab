"""Fresh replay. Outputs are computed before reading the reference results."""
from pathlib import Path
import sys,shutil,tempfile,subprocess,time,platform,hashlib,json,datetime,argparse,concurrent.futures as cf
base=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def repeat():
    ap=argparse.ArgumentParser();ap.add_argument('--log',type=Path)
    opt=ap.parse_args()
    if not __debug__:raise RuntimeError('Assertions required')
    info={'python':platform.python_version(),'platform':platform.system()}
    src=json.loads((base/'sources.json').read_text())['files']
    for file,stat in src.items():assert sha(base/file)==stat['sha256']
    for row in (base/'runs/plan.sha256').read_text().splitlines():
        expected,f=row.split();assert sha(base/f)==expected
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp)
        (p/'data').mkdir()
        builds=['laws.py','named.py','census.py','clocks.py','rhythm_cross/check.py','verify.py','sharp.py']
        for file in [*builds,*src,'rhythm_cross/input/names.csv','rhythm_cross/input/runs.csv']:
            (p/file).parent.mkdir(exist_ok=True,parents=True)
            shutil.copyfile(base/file,p/file)
        info['code_sha256']={f:sha(p/f)for f in builds}
        def call(script):
            stamp=datetime.datetime.now(datetime.timezone.utc).isoformat()
            clk=time.perf_counter()
            res=subprocess.run([sys.executable,'-B',script],cwd=p,capture_output=True,text=True)
            print(script,res.stdout,res.stderr,flush=True)
            res.check_returncode()
            return dict(command='python3 -B '+script,start_utc=stamp,seconds=round(time.perf_counter()-clk,3),exit_code=res.returncode,stdout=res.stdout,stderr=res.stderr)
        with cf.ThreadPoolExecutor(2)as pool:
            first=pool.submit(call,'named.py')
            controls=[call(f)for f in ('census.py','rhythm_cross/check.py','clocks.py')]
            info['runs']=[first.result(),*controls,call('verify.py'),call('sharp.py')]
        files=lambda loc:{i.relative_to(loc)for folder in ['data','rhythm_cross']for i in (loc/folder).glob('*.csv')}
        assert files(p)==files(base)
        info['byte_matches']={}
        for f in sorted(files(p)):
            assert (p/f).read_bytes()==(base/f).read_bytes(),str(f)
            info['byte_matches'][str(f)]=sha(p/f)
        if opt.log:opt.log.write_text(json.dumps(info,indent=2,ensure_ascii=False)+'\n')
        print('Byte-identical CSV files:',len(info['byte_matches']))
if __name__=='__main__':repeat()
