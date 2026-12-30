"""Rebuild contrasts using only printed percentages and roundoff intervals.

Source https://arxiv.org/pdf/2008.01074#page=24 (table 3) and
https://arxiv.org/pdf/1912.09378#page=11 (table V).
"""
from pathlib import Path
import math, csv, sys
P=Path(__file__).resolve().parent
out=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else P
out.mkdir(parents=True,exist_ok=True)
rows=list(csv.DictReader((P/'published.csv').open()))
scales={('FP' if r['table']=='V' else 'FPV')+'_'+r['osc']+'_'+r['mode']:r for r in rows}
def num(a):
    p=float(a);width=0.5*10**-len(a.split('.')[1])
    return [1e6*math.log1p(x/100)for x in (p,p-width,p+width)]
def diff(terms):
    center=low=high=0.
    for k,s in terms:
        c,l,h=num(k)
        center+=c*s;low+=min(l*s,h*s);high+=max(l*s,h*s)
    return [round(a,6)for a in (center,low,high)]
tests=[
 ('FPV_shape_osc','FPV_1_spec','FPV_1_el'),
 ('FPV_flavour_osc','FPV_1_el','FPV_1_avg'),
 ('FPV_combined_osc','FPV_1_spec','FPV_1_avg'),
 ('FPV_combined_no_osc','FPV_0_spec','FPV_0_avg'),
 ('FPV_osc_full','FPV_1_spec','FPV_0_spec'),
 ('FPV_osc_avg','FPV_1_avg','FPV_0_avg'),
 ('FPV_interaction_full_avg_osc','FPV_1_spec','FPV_1_avg','FPV_0_avg','FPV_0_spec'),
 ('FP_no_osc_shape','FP_0_spec','FP_0_el'),
 ('FP_no_osc_flavour','FP_0_el','FP_0_avg'),
 ('FP_no_osc_combined','FP_0_spec','FP_0_avg')]
dst=[]
for label,*keys in tests:
    for a in ['D','Y','Li','He3']:
        vals=[(scales[k][a+'_pct'],(-1)**i)for i,k in enumerate(keys)]
        if all(v for v,s in vals):dst.append([label,a,*diff(vals)])
with open(out/'contrasts.csv','w',newline='')as f:
    w=csv.writer(f,lineterminator='\n');w.writerow(['test','species','central_log_ppm','min_rounding','max_rounding']);w.writerows(dst)
d={(name,c):v for name,c,v,*_ in dst}
for c in ['D','Y','Li','He3']:
    assert abs(d['FPV_combined_osc',c]-d['FPV_flavour_osc',c]-d['FPV_shape_osc',c])<2e-6
    assert abs(d['FPV_osc_full',c]-d['FPV_osc_avg',c]-d['FPV_interaction_full_avg_osc',c])<2e-6
for c in ['Y','D']:
    assert abs(d['FP_no_osc_combined',c]-d['FP_no_osc_flavour',c]-d['FP_no_osc_shape',c])<2e-6
# Interval for the uncorrected printed mean and distorted Yp in FP Table VI.
assert 12 < 1.e6*math.log(.247093/.247090)<12.2
print('PASS',len(dst),'comparisons and 10 identities at printed central values')
