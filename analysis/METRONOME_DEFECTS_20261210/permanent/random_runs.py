import argparse
from time import perf_counter
import numpy as np
from dynamics import DATA, simulate_full, strobe, wrap

def run(seed,delta,duration,step):
    start=perf_counter()
    events,last=simulate_full(seed,delta,duration,step)
    t,p=strobe(events,0)
    assert len(t)>100
    # Mean across unmodified B oscillators, excluding label 300 in both arms.
    phasors=np.exp(2j*np.pi*p)
    a=phasors[:300].mean(axis=0)
    b=phasors[301:].mean(axis=0)
    selected=p[300]-p[301]
    name=f'random_{seed}_{delta:g}_{duration:g}_{step:g}'
    counts=np.array([len(e) for e in events])
    np.savez_compressed(DATA/(name+'.npz'),t=t,selected=selected,b_rel_a=p[301],
                        order_a=a,order_b=b,final=last,counts=counts,ticks=np.concatenate(events))
    print(name,len(t), 'order',abs(a[-1]),abs(b[-1]),'D-B, B-A',wrap(selected[-1]),wrap(p[301,-1]),'elapsed',round(perf_counter()-start,1),flush=True)

if __name__=='__main__':
    args=argparse.ArgumentParser()
    args.add_argument('seed',type=int)
    args.add_argument('delta',type=float)
    args.add_argument('--duration',type=float,default=12000.)
    args.add_argument('--step',type=float,default=.025)
    a=args.parse_args()
    run(a.seed,a.delta,a.duration,a.step)
