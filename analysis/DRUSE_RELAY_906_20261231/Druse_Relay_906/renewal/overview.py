import csv
from pathlib import Path
from layers import save
def load(name):return list(csv.DictReader(open(name+'.csv')))
def number(r,col):return int(r[col]) if r[col] else 0
def ttl(A,key):return sum(number(r,key) for r in A)
def windows(name):
 out=[];pool=load(name)
 for filt in ['g1','all']:
  for rule in (['five','full','wide','three'] if name=='paths' else ['any','dual']):
   for mode in ['1','-1','0']:
    for s in ['base','half','pooled']:
     cond=lambda r:(s=='pooled' or r['s']==s) and (filt=='all' or r['g']=='1') and r['mode']==mode and (r.get('rule')==rule or r.get('dual')==str(int(rule=='dual')))
     A=[r for r in pool if cond(r)]
     if not A:continue
     B=[q for q in A if q['k']]
     out.append(dict(start=filt,rule=rule,mode=mode,s=s,n=len(A),eligible=len(B),detected=sum(number(r,'n_initial')>0 for r in B),continued=sum(number(r,'bottleneck')>0 for r in B),strict=sum(number(r,'bottleneck')>=3 for r in B),best=max([number(r,'bottleneck') for r in B],default=0)))
 save(name+'_summary.csv',out)
def phase():
 out=[];pool=load('phase')
 for criterion in ['single19','young','all19_far']:
  for filt in ['g1','all']:
   for s in ['base','half','pooled']:
    for tag in ['all']+[str(i)+j for i in range(4) for j in 'mp']:
     rows=[r for r in pool if r['criterion']==criterion and (r['g']=='1' or filt=='all') and (s=='pooled' or r['s']==s) and (r['tag']==tag or tag=='all')]
     z={c:ttl(rows,c) for c in ['targets','plane','plus','minus','A','B','C']}
     assert z['A']+z['B']+z['C']==z['plane']
     out.append(dict(criterion=criterion,start=filt,s=s,tag=tag,n=len(rows),with_target=sum(int(r['targets'])>0 for r in rows),with_hit=sum(int(r['plane'])>0 for r in rows),**z))
 save('phase_summary.csv',out)
def depth():
 out=[];pool=load('depth')
 for mode in ['1','-1']:
  for b in ['1','3']:
   for filt in ['g1','all','step']:
    for s in ['base','half','pooled']:
     rows=[r for r in pool if r['mode']==mode and r['min_bridge']==b and (r['g']=='1' and filt=='g1' or filt=='all' or filt=='step' and int(r['k'])-int(r['g'])==1) and (s=='pooled' or r['s']==s)]
     for v in ['n','young','young19','center_far','all_far','all19_far','single19','single19_far']:
      n=len(rows);hits=[r for r in rows if int(r[v])>0]
      out.append(dict(mode=mode,bridge=b,start=filt,s=s,metric=v,n=n,positive=len(hits),roots=len(set((r['s'],r['tag']) for r in hits)),total=ttl(rows,v)))
 save('depth_summary.csv',out)
def stages():
 A=load('paths');out=[]
 for r in A:
  if r['rule']!='five' or r['mode']!='1' or r['g']!='1':continue
  rec={t:r[t] for t in ['s','tag','k','n_initial','last_j','first_gap_j','end_centers','end_D','end_live']}
  for q in ['full','wide','three']:
   rec[q+'_last']=next(u['last_j'] for u in A if u['rule']==q and u['mode']=='1' and u['g']=='1' and u['tag']==r['tag'] and u['s']==r['s'])
  for q in ['0','1']:
   rec['support_'+q+'_last']=next(u['last'] for u in load('support') if u['dual']==q and u['mode']=='1' and u['g']=='1' and u['tag']==r['tag'] and u['s']==r['s'])
  out.append(rec)
 save('first.csv',out)
if __name__=='__main__':
 windows('paths');windows('support');phase();depth();stages()
