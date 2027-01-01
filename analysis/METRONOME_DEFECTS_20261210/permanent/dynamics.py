"""Event times are crossings of +0.25 while the motor still pushes right."""
import ctypes as ct
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent
DATA = ROOT / 'data'
D = np.ctypeslib.ndpointer(np.float64, flags='C_CONTIGUOUS')
I = np.ctypeslib.ndpointer(np.int32, flags='C_CONTIGUOUS')
ci, cd = ct.c_int, ct.c_double
full = ct.CDLL(str(ROOT / 'full.so')).particles
full.argtypes = [ci,ci,ci,cd,D,I,ci,cd,cd,ci,D,I,D,D,ci]
cluster = ct.CDLL(str(ROOT / 'cluster.so')).evolve
cluster.argtypes = [D,I,ci,ci,cd,ci,cd,cd,D,I,D,I,ci]

def initial(seed):
    rng = np.random.default_rng(seed)
    q = rng.uniform(-.24,.24,1000)
    v = rng.uniform(-.9,.9,1000)
    signs = rng.choice([-1,1],1000).astype(np.int32)
    return np.r_[0.,q,v], signs

def simulate_full(seed, delta, duration, step=.025, tail=1000., defect=300):
    state, signs = initial(seed)
    steps = round(duration/step)
    cap = int(min(duration,tail)) + 8
    times = np.empty((1000,cap))
    counts = np.zeros(1000,np.int32)
    diag = np.zeros(2)
    last = np.empty(3001)
    status = full(1000,700,defect,delta,state,signs,steps,step,max(0.,duration-tail),
                  cap,times,counts,diag,last,1)
    if status: raise RuntimeError(status)
    return [t[:n] for t,n in zip(times,counts)], last

def simulate_cluster(state, signs, delta, duration, step=.05):
    steps=int(duration/step)
    last=np.empty(8)
    dirs=np.empty(3,np.int32)
    cap=int(duration*2)+20
    times=np.empty(cap)
    ids=np.empty(cap,np.int32)
    n=cluster(state,signs,1,0,delta,steps,step,duration-steps*step,last,dirs,times,ids,cap)
    if n<0: raise RuntimeError('event buffer full')
    return last,dirs,[times[:n][ids[:n]==i] for i in range(3)]

def prepare_cluster(step):
    d=np.load(DATA/'captured_initial.npz')
    last,dirs,events=simulate_cluster(d['y'],d['s'],0.,600.,step)
    period = np.median(np.diff(events[1][-50:]))
    return last, dirs, period

def wrap(phi):
    return (np.asarray(phi)+.5)%1.-.5

def strobe(events, ref):
    """Use only the common interior of all tick records. Never extrapolate."""
    start = max(t[0] for t in events)
    stop = min(t[-1] for t in events)
    t = events[ref]
    grid=t[(t>start)&(t<stop)]
    p=np.asarray([np.interp(grid,e,np.arange(len(e))) for e in events])
    return grid,p-p[ref]
