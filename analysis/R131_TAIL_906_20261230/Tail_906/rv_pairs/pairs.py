"""Decompose contrasts using only the frozen Nu_906 and weak-rate archive."""
from pathlib import Path
from tempfile import TemporaryDirectory
from functools import lru_cache
import argparse,sys,subprocess,os,csv,math
root=Path(__file__).resolve().parent
ap=argparse.ArgumentParser()
ap.add_argument('--source',type=Path,default=root.parent/'Nu_906')
ap.add_argument('--out',type=Path,default=root)
arg=ap.parse_args()
src=arg.source.resolve()
out=arg.out.resolve()
out.mkdir(exist_ok=True,parents=True)
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
os.environ['PYTHONDONTWRITEBYTECODE']='1'
def rd(f):
 with (src/(f+'.csv')).open()as h:return list(csv.DictReader(h))
def wr(f,rows):
 with (out/(f+'.csv')).open('w',newline='') as h:
  w=csv.DictWriter(h,list(rows[0]),lineterminator='\n')
  w.writeheader();w.writerows(rows)
def equal(x,y,tol=1e-6):assert abs(x-y)<tol,(x,y)
X={(r['src'],r['dst'],r['part']):r for r in rd('results/changes')}
W={(r['name'],r['mode']):r for r in rd('results/weak_split')}
pairs=[(a,b)for a,b,k in X if a and k=='shape']
order=['D','Y','Li']
def calc_cross():
 import numpy as np
 # Recompile a fresh copy of the numerical engine, original files remain intact.
 subprocess.run([sys.executable,'-B',src/'prepare.py',str(Path.cwd()/'work')],check=True)
 os.chdir('work')
 sys.path.insert(0,str(src))
 import core
 assert core.pairs==pairs
 with np.load(src/'results/weak.npz') as z: arr={k:z[k] for k in z.files}
 points=[];results=[]
 @lru_cache(None)
 def w(a,b,q,scheme):
  lo=core.solve(a,q=q,weak=arr[b+'__electron'],scheme=scheme)
  hi=core.solve(a,q=q,weak=arr[b+'__spec'],scheme=scheme)
  dif=core.delta(hi,lo)
  for i,c in enumerate(order):
   points.append(dict(history=a,rates=b,q=q,scheme=scheme,channel=c,electron=lo[i],spec=hi[i],shape=dif[i]))
   if a==b and scheme=='A'and q==3200:equal(dif[i],float(X['',a,'shape'][c]))
  return dif
 for q,s in [(1600,'A'),(3200,'A'),(3200,'R')]:
  for a,b in pairs:
   aa,ab,ba,bb=[w(i,j,q,s)for i,j in [(a,a),(a,b),(b,a),(b,b)]]
   clock=ba-aa
   rates=ab-aa
   interaction=bb-ab-ba+aa
   total=bb-aa
   for i,c in enumerate(order):
    if q==3200 and s=='A':equal(total[i],float(X[a,b,'shape'][c]))
    equal(clock[i]+rates[i]+interaction[i],total[i],1e-9)
    results.append(dict(src=a,dst=b,q=q,scheme=s,channel=c,aa=aa[i],ab=ab[i],ba=ba[i],bb=bb[i],history_first=clock[i],rates_first=rates[i],mixed=interaction[i],history_sym=clock[i]+interaction[i]/2,rates_sym=rates[i]+interaction[i]/2,shape=total[i]))
 wr('cross',results)
 wr('cross_runs',points)
 print('Crossed histories:',len(points)//3,'pairs of network solves,',len(results),'channels checked')
cwd=Path.cwd()
with TemporaryDirectory() as temp:
 try:
  os.chdir(temp)
  calc_cross()
 finally:os.chdir(cwd)
def postprocess():
 stress={(r['src'],r['dst'],r['channel']):r for r in rd('audit/stress_signed')}
 clock={(r['src'],r['dst'],int(r['lo']),int(r['hi'])):r for r in rd('rates/results/windows')if r['q']=='3200'}
 rematch={(r['src'],r['dst']):r for r in rd('results/rematch')}
 heat={(r['name'],r['term']):r for r in rd('results/cooling')if r['q']=='3200' and r['scheme']=='A'}
 alpha={(r['name'],r['ref'],float(r['alpha'])):r for r in rd('results/alpha')}
 n={(r['name']):r for r in rd('results/neff')if r['heat']=='1'}
 totals=[];scatter=[];spectra=[];freeze=[];windows=[];match=[];roots=[]
 for a,b in pairs:
  for c in order:
   tag=dict(src=a,dst=b,channel=c)
   def v(k):return float(X[a,b,k][c])
   def w(mode,k):return float(W[b,mode][k+c])-float(W[a,mode][k+c])
   def h(k):return float(heat[b,k][c])-float(heat[a,k][c])
   for mode,part in [('shape','shape'),('Tnu','direct'),('spectrum_response','direct_spec'),('nu_total',None)]:
    def partv(k):return w(mode,k)
    total=partv('')
    equal(partv('sym_sum_')+partv('sym_fraction_'),total)
    if part:equal(total,v(part))
    spectra.append(dict(**tag,mode=mode,Gamma=partv('sum_'),f=partv('fraction_'),mixed=partv('mixed_'),Gamma_sym=partv('sym_sum_'),f_sym=partv('sym_fraction_'),total=total))
   direct_total=v('at_spec')-v('at_linx')
   fixedavg=v('at_fixedavg')-v('at_linx')
   full_ratio=v('at_transfer')-v('at_linx')
   equal(direct_total,fixedavg+v('direct')+v('flavor')+v('shape'))
   equal(full_ratio,v('shared')+v('adapted'))
   equal(full_ratio,v('net'))
   equal(direct_total,v('at_fixedspec')-v('at_linx')+v('direct_spec'))
   totals.append(dict(**tag,LINX=v('at_linx'),argument=stress.get((a,b,c),{}).get('plus',''),ratio_mean=v('original'),ratio_common=v('shared'),ratio_local=v('adapted'),ratio_total=full_ratio,ratio_result=v('at_transfer'),direct_common_mean=fixedavg,direct_mean_change=v('direct'),flavor=v('flavor'),shape=v('shape'),direct_total=direct_total,direct_result=v('at_spec'),direct_minus_ratio=v('at_spec')-v('at_transfer'),alternative_minus_direct=v('conditional')))
   equal(v('heat'),sum(h(k)for k in ['nu','Q','source','rho_b','interaction']))
   equal(v('corrected'),sum(v(k)for k in ['heat','average','flavor','shape','ccr']))
   freeze.append(dict(**tag,rho_b=h('rho_b'),source=h('source'),rho_nu=h('nu'),exchange=h('Q'),interaction=h('interaction'),heat=v('heat'),average=v('average'),flavor=v('flavor'),ccrth=v('ccr'),shape=v('shape'),total=v('corrected')))
   if (a,b,0,10000)in clock:
    def box(l,u):return float(clock[a,b,l,u][c])
    allx=box(0,10000)
    pieces={(l,u):box(l,u)for l,u in [(122,10000),(100,122),(80,100),(64,80),(0,64)]}
    equal(sum(pieces.values()),allx,1.e-5)
    windows.append(dict(**tag,full_clock_table=allx,above_200_nested=box(200,10000),above_122=pieces[122,10000],from122to100=pieces[100,122],from100to80=pieces[80,100],from80to64=pieces[64,80],below64=pieces[0,64],network_minus_clock=v('at_linx')-allx,difference_direct_spec=v('at_spec')-allx))
   if (a,b)in rematch:
    r=rematch[a,b]
    def f(k):return float(r[k+c])
    equal(v('corrected'),f('change_fixed_'))
    match.append(dict(**tag,F1=r['F1'],F0=r['F0'],fixed=f('change_fixed_'),recalibration=f('id_fixed_')-f('id_rematch_'),matched=f('change_'),dN_fixed=r['dN_fixed'],dN_final=r['dN_rematch'],delta_age_s=float(n[b]['age_s'])-float(n[a]['age_s']),dN_neutrinos=float(n[b]['Neutrinos'])-float(n[a]['Neutrinos']),dN_other=float(n[b]['Source'])-float(n[a]['Source'])))
   for ref in ['selfid','id']:
    def ac(x):return float(alpha[b,ref,x][c])-float(alpha[a,ref,x][c])
    vals=[ac(x)for x in [0.,.25,.5,.75,1.]]
    equal(vals[-1]-vals[0],v('shape'))
    roots.append(dict(**tag,reference=ref,alpha0=vals[0],alpha25=vals[1],alpha50=vals[2],alpha75=vals[3],alpha100=vals[4],sign_change=int(min(vals)<0<max(vals))))
 for name,rows in [('decomposition',totals),('gamma',spectra),('thermal',freeze),('windows',windows),('matching',match),('alpha_pair',roots)]:wr(name,rows)
 print('Validated',len(totals),'contrasts,',len(spectra),'Gamma/f splits,',len(windows),'clock rows,',len(roots),'alpha series')
if __name__=='__main__':postprocess()
