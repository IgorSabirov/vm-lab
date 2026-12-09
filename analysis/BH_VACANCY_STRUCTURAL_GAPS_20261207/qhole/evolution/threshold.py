"""Predeclared threshold search with matched constituent controls and selective refinement."""
import json
import os
import platform
import subprocess
import sys
from pathlib import Path
import numpy as np
import scipy
from run_matrix import OUT, ANNULAR_MODELS, integrate, eigenmode, write_json

def main():
    if OUT.exists():raise RuntimeError('use fresh output')
    OUT.mkdir()
    subprocess.run(['g++','-O3','-std=c++17','-Wall','-Wextra','evolve.cpp','-o','evolve'],check=True)
    s,get=eigenmode()
    cal=integrate(('calibration',.1,'homogeneous',0,.02,40.,1.,0.,0.),s,get)
    configs=[(i,o,di,do) for i,o in ((4.6,6.75),(5.4,7.55),(5.4,7.6),(4.,6.15))
             for di in (.39,.43,.47,.51) for do in (.42,.55,.65)]
    benchmark=(5.4,7.6,.55,.55)
    configs.append(benchmark)
    rows={}
    def run(cfg,role,dx,box=40.,eps=0.):
        i,o,di,do=cfg
        layers={'both':[(i,1.6,di),(o,1.6,do)],'inner':[(i,1.6,di)],'outer':[(o,1.6,do)]}[role]
        # Identical isolated layers are run once and referenced by all comparisons.
        kind='layers_'+'_'.join(f'{c:g}w{w:g}h{d:g}' for c,w,d in layers)
        ANNULAR_MODELS[kind]=layers
        tag=f'{kind}-dx{dx:g}-b{box:g}-e{eps:g}'
        if tag not in rows:
            rows[tag]=integrate((tag,.1,kind,0,dx,box,24.,eps,0.),s,get)
            write_json(OUT/'runs.json',list(rows.values()))
        return rows[tag]
    def score(b,ii,oo):
        good=[e for e in b['events'] if float(e['R_fd'])>0 and abs(float(e['R_fd'])/float(e['R'])-1)<.05
              and abs(float(e['integrated_twogm'])/float(e['R'])-1)<.05 and int(e['interior_nodes'])>=3]
        if len(good)<2 or float(good[-1]['t'])-float(good[0]['t'])<.04:return None
        t=float(good[0]['t'])
        until=[float(r['events'][0]['t']) if r['events'] else r['last_sample'] for r in (ii,oo)]
        if min(until)<=t:return None
        complete=all(not r['events'] and r['last_sample']>=24 and r['exit_code']==0 for r in (ii,oo))
        return (int(complete),min(until)-t)
    def evaluate(cfg,dx,box=40.,eps=0.):
        selected=[run(cfg,role,dx,box,eps) for role in ('both','inner','outer')]
        return dict(parameters=cfg,dx=dx,box=box,smoothing=eps,tags=[r['tag'] for r in selected],score=score(*selected))
    write_json(OUT/'forecast.json',dict(calibration=cal['elapsed_seconds'],parameters=configs,
               alpha=.1,source=os.getenv('GITHUB_SHA'),platform=platform.platform(),python=sys.version,
               numpy=np.__version__,scipy=scipy.__version__,compiler=subprocess.check_output(['g++','--version'],text=True).splitlines()[0],
               selection='Coarse rank favors absent horizon in both completed controls, then greater measured time lead. Up to six plus benchmark on dx=.02. Up to two plus benchmark on finer, wider, smoothed runs.',
               estimate_seconds=cal['elapsed_seconds']*24*(len(configs)*.8+100),
               range_seconds=[cal['elapsed_seconds']*24*25,cal['elapsed_seconds']*24*500]))
    comparisons=[evaluate(c,.04) for c in configs]
    def choose(comp,n):
        good=sorted((t for t in comp if t['score'] is not None),key=lambda x:x['score'],reverse=True)
        return list(dict.fromkeys([tuple(t['parameters']) for t in good[:n]]+[benchmark]))
    picked=choose(comparisons,6)
    write_json(OUT/'coarse_selection.json',dict(comparisons=comparisons,selected=picked))
    medium=[evaluate(c,.02) for c in picked]
    fine=choose(medium,2)
    write_json(OUT/'medium_selection.json',dict(comparisons=medium,selected=fine))
    controls=[]
    for c in fine:
        for dx,box,eps in ((.01,40.,0.),(.005,40.,0.),(.01,52.,0.),(.01,40.,.01)):
            controls.append(evaluate(c,dx,box,eps))
    write_json(OUT/'confirmations.json',controls)
    elapsed=sum(r['elapsed_seconds'] for r in rows.values())
    forecast=json.loads((OUT/'forecast.json').read_text())['estimate_seconds']
    write_json(OUT/'timing.json',dict(actual_seconds=elapsed,estimated_seconds=forecast,actual_over_forecast=elapsed/forecast))
    if any(r['exit_code'] not in (0,3) for r in rows.values()):raise RuntimeError('unexpected simulator exit code')
if __name__=='__main__':main()
