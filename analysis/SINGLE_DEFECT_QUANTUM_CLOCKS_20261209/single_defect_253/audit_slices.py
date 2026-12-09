"""Check that reconstructing the unforced constraints changes the local slice only by discretization error."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess,csv
import numpy as np
from run import ROOT,OUT,CENTER,EPS
from run import events
source=(ROOT/"probe.cpp").read_text()
mark="    const Z axis=Z(0,1)*bg.y[j].f/std::abs(bg.y[j].f);"
audit=r"""
    if(mode=="audit"){
        auto s=defect.distances(centerX);Stepper projected=defect;projected.constrain();
        double da=0,dd=0,dg=0,minRp=1e30,spacing=0;
        for(int i=1;i<n-1;i++){
            minRp=std::min(minRp,((i+1)*defect.y[i+1].b-(i-1)*defect.y[i-1].b)/2.);
            if(std::abs(s[i])>1.65) continue;
            da=std::max(da,std::abs(projected.y[i].A/defect.y[i].A-1));
            dd=std::max(dd,std::abs(projected.y[i].dA-defect.y[i].dA)/defect.y[i].A);
            dg=std::max(dg,std::abs((projected.y[i].B-defect.y[i].B)*defect.g.x[i]*defect.g.x[i]));
            spacing=std::max(spacing,dx*defect.y[i].A);
        }
        out<<"rel_A,abs_rate,Gamma_error,min_Rprime,max_proper_grid_spacing\n";
        out<<da<<','<<dd<<','<<dg<<','<<minRp<<','<<spacing<<'\n';return 0;
    }
"""
assert mark in source
(ROOT/"audit_tmp.cpp").write_text(source.replace(mark,audit+mark))
subprocess.run(["g++","-O3","-std=c++17",str(ROOT/"audit_tmp.cpp"),"-o",str(ROOT/"audit_bin")],check=True)
def task(z):
    d,dx,e,t=z
    fn=OUT/f"audit_d{d}_x{dx}_{e}.csv"
    subprocess.run(list(map(str,[ROOT/"audit_bin","audit",d,dx,0,t,EPS,fn,CENTER,0,24])),check=True)
    return dict(depth=d,dx=dx,event=e,t=t,**next(csv.DictReader(fn.open())))
if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument("--dx",default=".01,.005")
    args=parser.parse_args();tasks=[]
    for dx in map(float,args.dx.split(',')):
        for d in (.39,.43):
            a=np.genfromtxt(OUT/f"scan_d{d}_x{dx}_s0.csv",names=True,delimiter=",")
            tasks.extend((d,dx,e,t) for e,t in events(a).items())
    with ThreadPoolExecutor(3) as pool:
        items=list(pool.map(task,tasks))
    with (OUT/"slice_audit.csv").open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=items[0]);w.writeheader();w.writerows(items)
