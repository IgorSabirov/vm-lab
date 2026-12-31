import time
from stack import file,Path,os,savecsv
def collect():
 data={}
 counts={'base':192,'large':128}
 checkpoint=set()
 while sum(len(v) for v in data.values())<sum(counts.values()):
    changed=False
    for s,num in counts.items():
        z=data.setdefault(s,{})
        if len(z)==num:continue
        dest=Path(os.environ.get('STATE','state'))/s
        todo=[p for p in sorted(dest.glob('*.npz')) if p.stem not in z and p.with_suffix('.csv').exists()]
        for p in todo:
            z[p.stem]=file(p);changed=True
            if len(z)%16==0 or len(z)==num:
                savecsv('results/psi_'+s+'.csv',[r for k in sorted(z) for r in z[k][0]])
                savecsv('results/blind_'+s+'.csv',[z[k][1] for k in sorted(z)])
                print(s,len(z),flush=True)
    if not changed:time.sleep(12)
if __name__=='__main__':collect()
