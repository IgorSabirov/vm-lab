"""Independent geometrical horizon finder and matched fine-grid checks on a reduced matrix."""
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import numpy as np
import scipy
from run_matrix import ANNULAR_MODELS, OUT,BOX,TEND,MODE_AMP,eigenmode,integrate,write_json
def main():
    OUT.mkdir(exist_ok=True)
    if (OUT/'forecast.json').exists():raise FileExistsError('fresh output required')
    subprocess.run(['g++','-O3','-std=c++17','-Wall','-Wextra','evolve.cpp','-o','evolve'],check=True)
    s,get=eigenmode()
    cal=integrate(('calibration',.1,'homogeneous',0,.02,BOX,1.,0.,0.),s,get)
    specs=[]
    def add(a,kind,sign,dx,sep=0.,box=BOX,eps=0.,end=TEND):
        key=f'{kind}-a{a:g}-s{sign}-dx{dx:g}-d{sep:g}-b{box:g}-e{eps:g}'
        if key not in [x[0] for x in specs]:
            specs.append((key,a,kind,sign,dx,box,end,eps,sep))
    # Selection below is tied to the earlier exploratory datasets; validation uses
    # additional refinements, both optical estimators, and matched constituents.
    for a,sep in TARGETS:
        for kind in ('pair','layer'):
            for dx in (.04,.02,.01,.005):add(a,kind,0,dx,sep)
            add(a,kind,0,.01,sep,box=52.)
            add(a,kind,0,.01,sep,eps=.01)
        for dx in (.02,.01,.005):add(a,'single',0,dx)
    for a in (.1,.23):
        for sign in (0,1,-1):
            for dx in (.04,.02,.01):add(a,'single',sign,dx)
        add(a,'homogeneous',0,.04)
    for dx in (.04,.02,.01):
        add(1.,'pulse',0,dx,end=5.)
        for sign in (0,1,-1):add(0.,'single',sign,dx,end=12.)
    # Two genuine radial minima in the common initial modulus. Each component
    # has its own control with exactly the same position, width and depth.
    for a in (.1,.23):
        for inner,outer in ((4.6,7.3),(5.3,8.0),(5.4,7.6)):
            for depth in (.35,.55,.75,.9):
                left=(inner,1.6,depth);right=(outer,1.6,depth)
                for label,layers in [('inner',[left]),('outer',[right]),('both',[left,right])]:
                    key=f'annuli_{label}_{inner:g}_{outer:g}_{depth:g}'
                    ANNULAR_MODELS[key]=layers
                    for dx in (.04,.02):add(a,key,0,dx)
    estimate=sum(cal['elapsed_seconds']*(case[5]/BOX)*(.02/case[4])**2*case[6] for case in specs)
    write_json(OUT/'forecast.json',dict(cases=specs,source=os.getenv('GITHUB_SHA'),calibration=cal['elapsed_seconds'],
               forecast_seconds=estimate,range_seconds=[.2*estimate,3*estimate],python=sys.version,
               platform=platform.platform(),numpy=np.__version__,scipy=scipy.__version__,amplitude=MODE_AMP,mode_s=s,
               compiler=subprocess.check_output(['g++','--version'],text=True).splitlines()[0]))
    rows=[]
    for case in specs:
        rows.append(integrate(case,s,get))
        write_json(OUT/'runs.json',rows)
    elapsed=sum(r['elapsed_seconds'] for r in rows)
    write_json(OUT/'timing.json',dict(actual_seconds=elapsed,estimated_seconds=estimate,actual_over_forecast=elapsed/estimate))
    if any(r['exit_code'] not in (0,3) for r in rows):raise RuntimeError('unexpected simulator exit code')

TARGETS=[(.1,6.5),(.1,8.)]
if __name__=='__main__':main()
