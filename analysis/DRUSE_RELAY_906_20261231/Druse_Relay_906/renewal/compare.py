from overview import *
import numpy as np
def cmp(row):
 if row>1.e-12:return 1
 elif row<-1.e-12:return -1
 return 0
def rank(x):
 return {'wins':sum(cmp(t)==1 for t in x),'losses':sum(cmp(t)==-1 for t in x),'ties':sum(cmp(t)==0 for t in x)}
def summarize():
 out=[]
 for s in ['base','half','pooled']:
  ep=[r for r in load('endpoints') if s=='pooled' or r['s']==s]
  a=ep[::2];b=ep[1::2]
  assert all(x['own']=='1' and y['own']=='0' and x['tag']==y['tag'] and x['s']==y['s'] for x,y in zip(a,b))
  for metric in ['fraction','score']:
   ax=np.array([float(r[metric]) for r in a]);bx=np.array([float(r[metric]) for r in b])
   out.append(dict(s=s,metric=metric,n=len(ax),own=ax.mean(),other=bx.mean(),**rank(ax-bx)))
 save('endpoints_summary.csv',out)
 # Per root by contrast. Means preserve separate timestep as a single block per k and sign.
 out=[]
 for s in ['base','half','pooled']:
  for c in ['single19','young']:
   A=[r for r in load('phase_summary') if r['criterion']==c and r['start']=='all' and r['s']==s and r['tag']!='all']
   for left,right1,right2,total in [('plane','plus','minus','targets'),('A','B','C','plane')]:
    U=[int(r[left])/max(1,int(r[total])) for r in A];V=[(int(r[right1])+int(r[right2]))/(2*max(1,int(r[total]))) for r in A]
    out.append(dict(s=s,criterion=c,metric=left,n=len(A),own=np.mean(U),other=np.mean(V),**rank(np.array(U)-np.array(V))))
 save('phase_contrasts.csv',out)
 for p in ['paths_summary','support_summary','phase_summary','depth_summary','endpoints_summary','phase_contrasts','first']:
  print('\n',p)
  A=load(p)
  print(' '.join(A[0].keys()))
  for r in A:
   if p=='first' or (r.get('s','pooled')=='pooled' and r.get('tag','all')=='all' and r.get('mode','1')=='1' and r.get('bridge','3')=='3'):
    print(' '.join(r.values()))
if __name__=='__main__':summarize()
