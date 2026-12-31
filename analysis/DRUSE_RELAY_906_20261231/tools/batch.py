"""One independent block of S0, S1 and S2, without saved trajectories."""
import os,sys,subprocess,tempfile,time,csv,shutil,itertools,json,platform,hashlib
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
os.environ['PYTHONDONTWRITEBYTECODE']='1'
sys.dont_write_bytecode=True
import numpy as np
import base,s1
D=Path(__file__).resolve().parents[1]
A,B,C=[a['package'] for a in json.loads((D/'packages.json').read_text())]
workers=int(os.environ.get('WORKERS',4))

def first(t):
    kind,b,j=t
    name=f'{root}_{b}_{j}'
    if kind=='S1':
        ex.init=big_init
        os.environ['STATE']=str(out/B/'state')
        ex.process((root,b,j,.002,kind))
        src=out/B/'state'/kind/(name+'.npz')
    else:
        p=Path('state')/kind/(name+'.npz')
        base.contact(p)
        src=out/A/'contact'/p
        src.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(p,src)
    if kind!='base':
        dest=out/B/'state'/'paired'/(kind+'_'+src.name)
        s1.reverse((src,.004 if kind=='large' else .002,dest,work/'reverse'))
    return t

def second(t):
    os.environ['STATE']=str(out/C/'state')
    run.launch(t)
    info=observe.analyze(t)
    if t[3]==4 and t[-1].startswith('C') and t[1]==4:
        dryrows=dry.series(t)
        hrows=history.simulate(t)
        e=balance.one(t) if t[2] in (0,3) else None
        return info,dryrows,hrows,e
    return info,None,None,None

def save(path,rows):
    if rows:ex.savecsv(path,rows)
def runall(fn,jobs):
    with ProcessPoolExecutor(workers) as pool:
        a=[]
        for i,z in enumerate(pool.map(fn,jobs),1):
            a.append(z)
            if i%10==0 or i==len(jobs):print(fn.__name__,i,'/',len(jobs),round(time.monotonic()-start,1),flush=True)
        return a

if __name__=='__main__':
    if not __debug__:raise SystemExit('Python -O disables validation')
    k=int(sys.argv[1]);assert 0<=k<16
    out=Path(sys.argv[2]).resolve()
    smoke='--smoke' in sys.argv
    start=time.monotonic()
    out.mkdir(parents=True,exist_ok=True)
    workctx=tempfile.TemporaryDirectory(dir=out)
    work=Path(workctx.name)
    R=work/'parent'
    shutil.copytree(D/A,R)
    os.chdir(R/'contact')
    if 'avx512f' not in Path('/proc/cpuinfo').read_text():
        subprocess.run([sys.executable,str(D/'tools/portable.py'),'LJfast/md.cpp','--force'],check=True)
    subprocess.run(['bash','LJfast/build.sh'],check=True)
    (work/'reverse').mkdir()
    (out/B/'state'/'paired').mkdir(parents=True,exist_ok=True)
    os.environ['S2OUT']=str(out/C)
    sys.path[:0]=[str(D/C),os.getcwd()]
    import run,experiment as ex,observe,dry,history,balance
    from larger import big_init
    history.driver=history.build(work)
    root=ex.ROOTS[k//2]; js=[k%2,k%2+2]
    items=[(s,b,j) for s,bs in [('base',range(6)),('large',range(4)),('largeH',[0]),('S1',[1,2,3])] for b in bs for j in js]
    tasks=[t for t in run.jobs() if t[0]==root and t[2] in js]
    if smoke:
        items=[('large',1,js[0]),('S1',1,js[0])]
        tasks=[tasks[0]]
    for s in ['base','large','largeH']:(Path('state')/s).mkdir(parents=True,exist_ok=True)
    part=out/'parts'/str(k)
    part.mkdir(parents=True,exist_ok=False)
    print(root,js,len(items),len(tasks),flush=True)
    runall(first,items)
    v=runall(second,tasks)
    for i,name in enumerate(['cases','growth','orientation','sites']):
        save(part/(name+'.csv'), [a[0][i] for a in v] if i==0 else [z for a in v for z in a[0][i]])
    for i,name in [(1,'dry'),(2,'history')]:save(part/(name+'.csv'),[z for a in v if a[i] for z in a[i]])
    save(part/'energy.csv',[a[3][0] for a in v if a[3]])
    save(part/'energy_path.csv',[z for a in v if a[3] for z in a[3][1]])
    info=dict(root=root,j=js,seconds=round(time.monotonic()-start,3),python=sys.version,numpy=np.__version__,machine=platform.machine(),
              cpu=next((x for x in Path('/proc/cpuinfo').read_text().splitlines() if x.startswith('model name')),'unknown'),
              compiler=subprocess.check_output(['g++','--version'],text=True).splitlines()[0],workers=workers)
    (part/'time.json').write_text(json.dumps(info,indent=2)+'\n')
    print(info)
    workctx.cleanup()
