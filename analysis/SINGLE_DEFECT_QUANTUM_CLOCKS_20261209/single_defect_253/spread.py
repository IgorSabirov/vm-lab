"""Recompute neighbor phase spread without interpreting a common phase shift as dispersion."""
import csv
from pathlib import Path
import numpy as np
from run import OUT
def main():
    tables=[OUT/k for k in ("summary.csv","refined.csv","other_densities.csv")]
    rows=[]
    for table in tables:
        for item in csv.DictReader(table.open()):
            d=float(item['depth']);h=float(item['dx']);w=float(item['smooth'])
            e=item['event'];amp=float(item['epsilon']);axis=int(item['local_axis']);box=int(item['box'])
            alt="alt_" if table.stem=="other_densities" else ""
            stem=f"probe_{alt}d{d:g}_x{h:g}_s{w:g}_{e}_eps{amp:g}_axis{axis}_L{box}"
            a=np.genfromtxt(OUT/(stem+'.csv'),names=True,delimiter=",")
            spreads=[]; diffs=[]; raw=[]
            for site in (0,1):
                sub=a[a['site']==site]
                minus,base,plus=(sub[sub['perturbation']==k] for k in (-1,0,1))
                def field(t):return t['re']+1j*t['im']
                phase=(np.angle(field(plus)*np.conj(field(base)))-np.angle(field(minus)*np.conj(field(base))))/(2*amp)
                phase=phase.reshape(len(np.unique(base['lag'])),-1)
                spreads.append(np.sqrt(np.mean((phase-phase.mean(axis=1)[:,None])**2)))
                diffs.append(np.sqrt(np.mean((phase[:,6:]-phase[:,:6])**2)))
                raw.append(np.sqrt(np.mean(phase**2)))
            assert abs(raw[1]/raw[0]-float(item['phase_both_ratio']))<1e-8
            rows.append(dict(name=stem,depth=d,dx=h,event=e,axis=axis,eps=amp,box=box,phase_spread_ratio=spreads[1]/spreads[0],two_sides_difference_ratio=diffs[1]/diffs[0]))
    with (OUT/'phase_spread.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
if __name__=='__main__':main()
