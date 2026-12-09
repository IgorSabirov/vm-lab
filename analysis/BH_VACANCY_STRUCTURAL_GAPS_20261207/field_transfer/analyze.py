"""Recompute relative charges, overlap, wall widths and spacetime comparisons from archived outputs."""
from pathlib import Path
import argparse,json,math,gzip
import numpy as np


def data(root,tag):
    a=np.genfromtxt(root/(tag+'.csv.gz'),names=True,delimiter=',')
    return a


def analyze(root):
    cat=json.loads((root/'catalog.json').read_text())
    sel=json.loads((root/'selection.json').read_text())
    result={'selected':sel,'comparisons':[],'controls':{},'scale_scan':[]}
    for r in cat:
        if r['tag'].startswith('control-'):
            result['controls'][r['mode']]={k:r[k] for k in ('energy_initial','EB_end','max_overlap','late_max_walls')}
        if r['tag'].startswith('scan') and r['tag'] in sel['qualified']:
            result['scale_scan'].append({k:r[k] for k in ('mu','g','wall_width_rest','wall_velocity','plateau_error')})
    for co in json.loads((root/'comparisons.json').read_text()):
        dx,box=co['dx'],co['box']; tag=f'dx{dx:g}-L{box}'
        hist=data(root,tag+'-full')
        passive=data(root,tag+'-oneway')
        fork=data(root,tag+'-fork')
        t=hist['t']; i=np.argmin(abs(t-36));late=t>=64
        vf=float(np.polyfit(t[late],hist['wall'][late],1)[0])
        xs=hist['wall']; mu=sel['mu']
        fac=math.sqrt(max(0.,1-vf**2))
        good=np.isfinite(xs)
        walls=np.flatnonzero(hist['walls']>=2)
        q0=np.load(root/(tag+'-full.npz'));x=q0['x']; y=q0['fields'][-1,2].astype(float)
        width=(fac/mu) if fac>0 else None
        fit={}; 
        if width is not None and good[-1]:
            for side,center,sign in [('left',-xs[-1],1),('right',xs[-1],-1)]:
                # The two plateau samples are five boosted kink widths to either side of the wall.
                d=5*width
                ll,rr=np.interp([center-d,center+d],x,y)
                mask=abs(x-center)<d
                model=4*np.arctan(np.exp(sign*(x[mask]-center)/width))
                fit[side]=dict(charge=float((rr-ll)/(2*np.pi)),profile_rms_over_turn=float(np.sqrt(np.mean((model-y[mask])**2))/(2*np.pi)))
        latest=hist[-1];delta=latest['EB']-hist[0]['EB']
        # Feedback effect is evaluated both while the original defects overlap and at the final time.
        overlap_mask=hist['overlap']>=.01*max(hist['overlap'])
        def maximum(v):
            return float(np.max(v))
        result['comparisons'].append(dict(dx=dx,box=box,
           collision_t=float(t[np.argmax(hist['overlap'])]),Opeak=maximum(hist['overlap']),
           O_after_cut=maximum(hist['overlap'][i:]),first_two_walls=float(t[walls[0]]) if len(walls) else None,
           min_late_parent_wall_counts=[int(np.min(hist['parent_a_count'][i:])),int(np.min(hist['parent_b_count'][i:]))],
           parent_positions_at_end=[float(latest['parent_a']),float(latest['parent_b'])],
           parent_positions_passive_end=[float(passive[-1]['parent_a']),float(passive[-1]['parent_b'])],
           max_parent_shift_during_overlap=maximum(abs(hist['parent_a'][overlap_mask]-passive['parent_a'][overlap_mask])),
           last_parent_shift=float(latest['parent_a']-passive[-1]['parent_a']),
           E0=float(hist[0]['E']),EB=float(latest['EB']),EA_drop=float(hist[0]['EA']-latest['EA']),
           total_energy_drift=maximum(abs(hist['E']/hist[0]['E']-1)),
           work=float(np.trapezoid(hist['power'],t)),remainder_work=float(np.trapezoid(hist['power'][i:],t[i:])),
           wall_at_cut=float(xs[i]) if good[i] else None,wall_at_end=float(xs[-1]) if good[-1] else None,
           late_v=vf if math.isfinite(vf) else None,
           median_rest_width=float(np.median(2/hist['slope'][late])/fac) if fac and np.all(good[late]) else None,
           max_late_plateau_error=maximum(abs(hist['center_turns'][late]-1)),profile=fit,
           fork_max_difference=co['fork_max_field_difference'],fork_max_wall_shift=maximum(abs(xs[i:]-fork['wall'])) if np.all(good[i:]) and np.all(np.isfinite(fork['wall'])) else None,
           EB_fork_end=float(fork[-1]['EB']),cut_parent_distance=co['parent_separation_at_cut']))
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('folder',type=Path)
    args=p.parse_args()
    print(json.dumps(analyze(args.folder),ensure_ascii=False,indent=2,allow_nan=False))
