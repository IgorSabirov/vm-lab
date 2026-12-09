"""Finite-time survival after removing all driving, and matched g comparison at two masses."""
from pathlib import Path
import csv,gzip,hashlib,json,math,os,time
import numpy as np
from fields import evolve,CUT
from run import write,OUT


def inspect(tag,s,g,mu,end):
    hist=s['rows'];times=np.array([r['t'] for r in hist])
    def array(k):return np.array([r[k] for r in hist])
    x=s['x']; late=times>=end-24;v=float(np.polyfit(times[late],array('wall')[late],1)[0])
    width=math.sqrt(1-v*v)/mu
    last=s['profiles'][float(end)][2]; X=hist[-1]['wall']
    charge=[];res=[]
    for center,sign in ((-X,1),(X,-1)):
        lo,hi=np.interp([center-5*width,center+5*width],x,last)
        charge.append(float((hi-lo)/(2*np.pi)))
        mask=abs(x-center)<5*width
        model=4*np.arctan(np.exp(sign*(x[mask]-center)/width))
        res.append(float(np.sqrt(np.mean((last[mask]-model)**2))/(2*np.pi)))
    energies=array('E')
    return dict(tag=tag,end=end,g=g,mu=mu,dt=s['dt'],v=v,measured_rest_width=float(np.median(2/array('slope')[late])/math.sqrt(1-v*v)),
                wall_end=X,min_count=int(min(array('walls')[late])),max_count=int(max(array('walls')[late])),
                max_center_turn_error=float(max(abs(array('center_turns')[late]-1))),local_Q=charge,profile_rms_over_turn=res,
                E_B=hist[-1]['EB'],E0=hist[0]['E'],max_relative_energy_drift=float(max(abs(energies/energies[0]-1))),
                source_late=float(max(array('overlap')[times>=CUT])),max_postcut_abs_work=float(np.trapezoid(abs(array('power')[times>=CUT]),times[times>=CUT])))


def save(tag,sol):
    with gzip.open(OUT/(tag+'.csv.gz'),'wt') as f:
        w=csv.DictWriter(f,fieldnames=sol['rows'][0]);w.writeheader();w.writerows(sol['rows'])
    keep=[t for t in sol['profiles'] if t%10==0 or t in (36,80,200)]
    np.savez_compressed(OUT/(tag+'.npz'),t=keep,x=sol['x'],fields=np.array([sol['profiles'][t] for t in keep],dtype=np.float32))


def main():
    OUT.mkdir()
    t0=time.perf_counter();evolve(.08,248,20.,.4,'full',4);cal=time.perf_counter()-t0
    write('forecast.json',dict(calibration_seconds=cal,source=os.getenv('GITHUB_SHA'),expected_seconds=cal*350,
           range_seconds=[cal*110,cal*1000],cases='g=20, mu=0.4 to t=200 at two resolutions; g=28, mu=0.4 and 0.55 to t=100, matched fixed g, same parents'))
    begin=time.perf_counter();catalog=[];comparisons=[]
    for dx,g,mu,end,box in ((.08,20.,.4,200.,248),(.04,20.,.4,200.,248),(.08,28.,.4,100.,144),(.08,28.,.55,100.,144)):
        prefix=f'dx{dx:g}-g{g:g}-mu{mu:g}'
        full=evolve(dx,box,g,mu,'full',end,True)
        free=evolve(dx,box,g,mu,'fork',end,True,full['checkpoint'])
        for name,sol in (('full',full),('free',free)):
            tag=prefix+'-'+name;save(tag,sol);catalog.append(dict(dx=dx,box=box,**inspect(tag,sol,g,mu,end)))
        rows=full['rows'];rf=free['rows']
        offset=round(4*CUT)
        shift=max(abs(r['wall']-f['wall']) for r,f in zip(rows[offset:],rf))
        diffs=[np.max(abs(full['profiles'][t][2]-free['profiles'][t][2])) for t in free['profiles']]
        comparisons.append(dict(prefix=prefix,walls_at_end=[rows[-1]['wall'],rf[-1]['wall']],max_wall_separation_difference=float(shift),
                                max_field_difference=float(max(diffs)),field_end_diff=float(diffs[-1]),
                                parent_centers_at_end=[rows[-1]['parent_a'],rows[-1]['parent_b']]))
        write('catalog.json',catalog);write('comparisons.json',comparisons)
        del full,free,sol
        print(prefix,catalog[-1],flush=True)
    write('timing.json',dict(integrations=len(catalog),total_seconds=time.perf_counter()-begin,forecast_seconds=cal*350))
    (OUT/'SHA256SUMS').write_text(''.join(f'{hashlib.sha256(f.read_bytes()).hexdigest()}  {f.name}\n' for f in sorted(OUT.iterdir())))


if __name__=='__main__':
    main()
