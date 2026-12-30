"""Postprocess and check paired data. Requires no scientific dependencies."""
import csv,math,sys
from pathlib import Path
root=Path(__file__).resolve().parent
out=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else root/'results'
def read(p):
 with p.open()as f:return list(csv.DictReader(f))
def write(name,r):
 with (out/(name+'.csv')).open('w',newline='')as f:
    w=csv.DictWriter(f,list(r[0]),lineterminator='\n');w.writeheader();w.writerows(r)
def chk(a,b,eps=1e-6):
 assert abs(a-b)<eps,(a,b)
ch=['D','Y','Li','He3late'];modes=['zero','QD','H','H_equal','M','MH','VQMH','VQMH_dose','VQMH_neff','VQM_neff']
cs=read(out/'control.csv');cuts=read(out/'cuts.csv')
u=read(out/'refine_late.csv')
for r in cs:
 assert float(r['dx_Neff'])==0 and float(r['max_mass'])<1e-9 and float(r['mesh_error'])<2e-9
 for k in ch[:3]:chk(float(r['delta_'+k]),0)
 if r['mode']=='null':assert all(float(r[k])==0 for k in ch)
sig=[];dec=[]
for m in modes:
    def collect(a):return [x for x in a if x['name']==m and x['mode']=='shape' and x['table']=='L']
    def prim(r):return r['q']=='3200'and r['scheme']=='A'
    r=next(v for v in collect(cs)if prim(v))
    h=-float(r['H_num'])
    for c,n in [('D','D_num'),('Li','A7_num'),('He3late',None)]:
        nval=float(r[n])if n else float(r[c])-h
        chk(float(r[c]),nval+h)
        dec.append(dict(name=m,channel=c,numerator=nval,minus_logH=h,ratio=float(r[c]),denom_pct=100*h/float(r[c]),hydrogen_approx=-float(r['H_from_Y'])))
    for k in ['800','400','200','150','100','first','last','80','64','46']:
        part=[x for x in collect(cuts)if x['at']==k];ref=next(x for x in part if prim(x))
        for c in ch:
            ck='tail_'+c
            y=float(ref[ck]);num=[abs(float(x[ck])-y)for x in part]
            num.extend(abs(float(x[ck])-y)for x in u if x['name']==m and x['cut']==k and x['method']=='cubic')
            bound=max(1e-6,10*max(num))
            lin=next((x[ck]for x in u if x['name']==m and x['cut']==k and x['method']=='linear'),'')
            sig.append(dict(name=m,cut=k,keV=ref['keV'],channel=c,below=y,max_num_change=max(num),threshold=bound,resolved=int(abs(y)>bound),linear_no_projection=lin))
write('precision',sig);write('denominator',dec)
keys=['hot','2000','1200','1000','800','600','400','300','200','150','122','100','80','64','46','30','20','end']
def primary(r):return r['mode']=='shape'and r['scheme']=='A'and r['q']=='3200'and r['table']=='L'
allrow={r['name']:r for r in cs if primary(r)}
z={(r['name'],r['at']):r for r in cuts if primary(r)}
def resp(name,i,c):return float(allrow[name][c]) if i=='hot'else float(z[name,i]['tail_'+c])
pairs=[('QD','H'),('QD','H_equal'),('MH','VQMH'),('MH','VQMH_neff'),('MH','VQMH_dose'),('M','VQM_neff')]
pairlog=[]
for a,b in pairs:
 for i,j in zip(keys,keys[1:]):
    d={c:resp(b,i,c)-resp(b,j,c)-resp(a,i,c)+resp(a,j,c) for c in ch}
    pairlog.append(dict(src=a,dst=b,high=i,low=j,**d))
 for c in ch:
    chk(sum(x[c]for x in pairlog if x['src']==a and x['dst']==b),float(allrow[b][c])-float(allrow[a][c]))
write('pair_windows',pairlog)
s=read(out/'flavors.csv')
for r in s:
 assert float(r['rate_rel_max'])<1.e-9
 for c in ch[:3]:
    chk(float(r['sym_nu_'+c])+float(r['sym_bar_'+c]),float(r['shape_'+c]))
    if r['scheme']=='A'and r['q']=='3200':chk(float(r['shape_'+c]),float(allrow[r['name']][c]))
clocks=[]
for r in read(root/'Nu_906/rates/results/clock_weak.csv'):
 if r['src']=='QD'and r['dst']in ('H','H_equal')and r['table']=='L'and r['q']=='3200'and r['word']=='A'and r['sign']=='1' and r['src_period']=='1.0'and r['dst_period']=='1.0'and (r['start'],r['stop']) in [('T800','T200'),('T200','T162'),('T162','T122'),('T200','He10'),('T90','T80')]:
    clocks.append({k:r[k]for k in ['mode','src','dst','src_F','dst_F','start','stop','total_ppm','vacuum','bound_credit','np_extra','pn','closure']}|{'nonvac_weak':float(r['np_extra'])+float(r['pn'])})
write('earlier_weak',clocks)
print('Control max',max(abs(float(r['delta_'+k]))for r in cs for k in ch[:3]),'max initial level change',max(float(r['max_abs_error_a'])for r in cs))
print('Switch controls',len(cs),'cuts',len(cuts),'signed tests',len(sig),'common temperature pairs',len(pairlog))
