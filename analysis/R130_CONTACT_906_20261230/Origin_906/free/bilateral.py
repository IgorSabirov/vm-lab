"""Two independent native steps. No feedback or shared variable. Tests compare completed histories."""
from pathlib import Path
import os,sys,itertools,csv,hashlib,json
import numpy as np
here=Path(__file__).resolve().parent
os.chdir(here)
sys.path[:0]=[str(here.parent/'traces'/p) for p in ('md','loop')]
import dense
from sim import MD,wrap,init,ws
dense.law='G'
words=('7BC','46980')
def canonical(z):
    j=next(k for k,(_,_,b)in enumerate(z) if b==0)
    return tuple(z[j:]+z[:j])
def run(rate,seed,defect,s,word):
    x,v=init(seed,defect,1)
    md=MD(1/rate)
    md.reset(x,s*v)
    z=dense.parse(word)
    states=[]; energy=[]; rings=[]
    for k in range(17):
        if k:
            md.run(.125)
            z=dense.step(z,s)[1]
        rings.append(canonical(z))
        states.append(np.stack([md.field('x'),s*md.field('v')]))
        energy.append(md.l.get_thermo('etotal'))
    states=np.array(states)
    md.reset(states[-1,0],-s*states[-1,1])
    echo=[]
    for k in reversed(range(16)):
        md.run(.125)
        z=dense.step(z,-s)[1]
        assert canonical(z)==rings[k]
        echo.append([np.max(np.abs(wrap(md.field('x')-states[k,0]))),
                     np.max(np.abs(-s*md.field('v')-states[k,1]))])
    md.close()
    return rings,states,energy,np.array(echo)
def one(rate):
    stats=[]; fields={}; ringref={}; summary=[]; saved={}
    for seed,defect,s in itertools.product([90801,90802],[0,1],[1,-1]):
        key=(seed,defect,s)
        for word in words:
            rings,states,en,echo=run(rate,*key,word)
            assert rings==ringref.setdefault((word,s),rings)
            x0=fields.setdefault(key,states)
            assert x0.tobytes()==states.tobytes()
            assert np.any(states[-1]!=states[0]) and len(set(rings))>1
            summary.append([rate,*key,word,len(set(rings)),max(abs(np.array(en)/en[0]-1)),*echo.max(axis=0),
                            np.max(abs(x0-states)),hashlib.sha256(states.tobytes()).hexdigest()])
            for k,(z,(x,v),e) in enumerate(zip(rings,states,en)):
                w=ws(x); stats.append([rate,*key,word,k,''.join('%X'%a for a,b,c in z),len(z),e,
                    np.max(abs(wrap(x-states[0,0]))),np.linalg.norm(v.sum(axis=0)),sum(w==0),
                    ' '.join(f'{i}={n}' for i,n in enumerate(w) if n!=1),
                    *([None,None] if k==16 else echo[15-k])])
        saved['s%d_d%d_b%d'%key]=fields[key]
    np.savez_compressed('states%d.npz'%rate,**saved)
    for f,h,rows in [('runs','rate seed defect sign word unique_z drift max_echo_x max_echo_v cross_MD sha256_xv',summary),
                     ('path','rate seed defect sign start k word length E dx_from_start momentum vacancies nonunit_WS echo_x echo_v',stats)]:
        with open(f+str(rate)+'.csv','w')as o:
            c=csv.writer(o,lineterminator='\n');c.writerow(h.split());c.writerows(rows)
    print(rate,len(summary),'maxima',np.max(np.array([r[6:10]for r in summary]),axis=0),flush=True)
if __name__=='__main__':one(int(sys.argv[1]))
