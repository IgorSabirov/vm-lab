"""Time of first change in W for paired source trajectories. Dimensionless period units."""
from pathlib import Path
import sys
import csv
import json
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'analysis/METRONOME_INVERSE_DEFECT_20261209/moving_base/bh1_sequence'))
import run

def calculate(j,letters,h):
    tr=run.Track(h)
    P=tr.period
    start=((j/8-run.PH)%1)*P
    for k,c in enumerate(letters):
        tr.until(start+k*P)
        dv=-.01 if c=='1' else .01
        run.kick(tr.y,dv)
        tr.until(start+(k+run.WIDTH)*P)
        run.kick(tr.y,-dv)
    traces,loss,err=run.release(tr)
    # W rounds the difference of two phases linearly interpolated between observed
    # relay switches. On the sorted union of the two tick lists it is piecewise
    # affine before rounding. Resolve every threshold crossing exactly on each piece.
    a,b=traces
    stop=min(a[-1],b[-1])
    points=np.unique(np.r_[0.,a[(a>0)&(a<=stop)],b[(b>0)&(b<=stop)]])
    lags=np.interp(points,b,np.arange(len(b)))-np.interp(points,a,np.arange(len(a)))
    assert lags.min()>-.5 and lags.max()<1.5
    crossings=np.where(np.diff(lags>.5))[0]
    x=available=None
    if len(crossings):
        i=crossings[0]
        x=points[i]+(.5-lags[i])*(points[i+1]-points[i])/(lags[i+1]-lags[i])
        available=max(z[np.searchsorted(z,x,side='right')] for z in traces)
    return dict(h=h,j=j,letters=letters,loss=loss,period=P,changes=len(crossings),first_W_P=x/P if x else None,recordable_P=available/P if x else None,lagmax=max(lags))

def main():
    out=HERE/'timing'
    out.mkdir(exist_ok=True)
    cuts=list(csv.DictReader((HERE/'paired_cuts.csv').open()))
    summary={}
    for h in (*run.STEPS, 0.00625):
        rows={}
        for j in range(8):
            for s in run.INPUTS: rows[j,s]=calculate(j,s,h)
        with (out/f'markers_{h}.csv').open('w') as f:
            w=csv.DictWriter(f,fieldnames=list(next(iter(rows.values()))))
            w.writeheader()
            w.writerows(rows.values())
        print('h=',h,len(rows),'paths,',sum(x['loss'] for x in rows.values()),'losses; changes',np.unique([x['changes'] for x in rows.values()],return_counts=True),flush=True)
        d=summary[str(h)]={}
        full=[]
        for name in ('A','B'):
            x=[];t=[];ell=[]
            for r in cuts:
                if r['word']!=name:continue
                q=[rows[j,r['first_four']] for j in range(8)]
                assert sum(i['loss'] for i in q)==int(r['late_slips'])
                for i in q:
                    assert i['changes']==i['loss']
                    full.append(dict(word=name,cut=int(r['cut']),escaped_bits=int(r['escaped_bits']),**i))
                    if not i['loss']: continue
                    x.append(int(r['escaped_bits']))
                    t.append(i['first_W_P'])
                    ell.append(i['recordable_P'])
            t=np.array(t)
            xm=np.average(t,weights=x)
            d[name]=dict(start_count=192,loss_count=len(t),all_weight=sum(x),R_gated=sum(x)/(24*192),mean_P=t.mean(),weighted_mean_P=xm,weighted_sd_P=np.sqrt(np.average((t-xm)**2,weights=x)),weighted_recordable_P=np.average(ell,weights=x),min_P=min(t),max_P=max(t),nonzero_weight_range_P=[min(t[np.array(x)>0]),max(t[np.array(x)>0])])
        print(d,flush=True)
        with (out/f'expanded_{h}.csv').open('w') as f:
            w=csv.DictWriter(f,fieldnames=list(full[0]))
            w.writeheader()
            w.writerows(full)
    (out/'summary.json').write_text(json.dumps(summary,indent=2))
if __name__=='__main__':main()
