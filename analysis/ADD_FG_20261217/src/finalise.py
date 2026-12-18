from pathlib import Path
import sys, hashlib, csv, json, pandas as pd, numpy as np
from inputs import getsets
root=Path(sys.argv[1]).resolve()
out=root/'summary'
sets=getsets()
dirs={k:root/('read2' if (root/'read2'/k).is_dir() else 'read')/k for k in sets}
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def project(frame):
 f=frame.copy()
 f['F']=np.where(f.p>0,f.K/f.p,np.nan);f['G']=np.where(f.K>0,f.M/f.K,np.nan)
 return f
with (out/'raw_hashes.csv').open('w') as f:
 w=csv.writer(f,lineterminator='\n');w.writerow(['block','filename','size','sha256'])
 for k,d in sorted(dirs.items()):
    base=root/('base2' if (root/'base2'/k).is_dir() else 'base')/k
    for p in sorted(d.iterdir()):
        if not p.is_file(): continue
        digest=sha(p)
        if p.name in ('events.csv','frames.csv','rays.csv'):
            assert digest==sha(base/p.name)
        w.writerow((k,p.name,p.stat().st_size,digest))
    j=root/'stats'/(k+'.csv');w.writerow((k,'scored.csv',j.stat().st_size,sha(j)))
for k in ['extra','symm']:
    scores=pd.read_csv(root/'stats'/(k+'.csv'))
    parts=['id','t','n','p','q','K','M','T','wait','barrier_T','barrier_W']
    def of(ray):return scores[scores.ray==ray][parts].sort_values(parts).reset_index(drop=True)
    assert of(1).equals(of(-1))
    if k=='extra':
        project(scores[scores.id=='x62']).to_csv(out/'symmetric_ladder.csv',index=False,float_format='%.14g')
r=pd.read_csv(out/'runs.csv')
s=pd.read_csv(out/'ladders.csv');s=s[s.subset=='all']
c=s[s.law.isin(['A','D','X'])].groupby('law')[list(s)[3:]].sum().astype('int64')
c.loc['A+D+X']=c.sum()
c.to_csv(out/'totals.csv')
a=pd.read_csv(root/'stats'/'moreMatch.csv')
d=a[(a.ray==1)&(a.t==0)&(a.u==1)].copy()
d['pair']=d.id.str.slice(4).astype(int)//2
d['word']=d.id.map({r[0]:r[2] for r in map(str.split,sets['moreMatch'])})
d=project(d).sort_values(['pair','M'])
d.to_csv(out/'matched.csv',index=False,float_format='%.14g')
count=matches=equalt=0
for k,b in d.groupby('pair'):
 assert len(b)==2 and b.F.eq(1).all() and list(b.G)==[1.,2.]
 m,n=b.iloc[0],b.iloc[1]
 if m['T']>0 and n['T']>0:
    count+=1
    if m['T']==n['T']:
        equalt+=1
        if m.wait==0 and n.wait==1:matches+=1
h=pd.read_csv(out/'names.csv')
j=json.loads((out/'python.json').read_text())
info=dict(total_inputs=int(r.rays.sum()//2),named_checks=int(r.restored.sum()),total_x=int(r.loc[r.law=='X','rays'].sum()//2),event_rows=int(r.events.sum()),frames=int(h.frames.sum()),python_frames=sum(y['frames'] for y in j['name_check']),matched=dict(total=182,both_closed=count,equal_time=equalt,zero_vs_one=matches),symmetric_extra=8934,symmetric_design=25)
(out/'totals.json').write_text(json.dumps(info,indent=2)+'\n');print(info)
for k,select in [('moreMatch',['test6','test7']),('moreIso',['iso162','iso208']),('extra',['x62'])]:
 for nm in ['events','heights','tokens']:
    with (dirs[k]/(nm+'.csv')).open() as f,(out/(k+'_'+nm+'.csv')).open('w') as g:
       g.write(next(f))
       for line in f:
           if line.split(',',1)[0] in select:g.write(line)
for k in ['extend','r131','main1024A','moreX']:
 for nm in ['rays.csv','profiles.txt']:
    with (dirs[k]/nm).open() as f,(out/(k+'_'+nm)).open('w') as g:
        for line in f:
           if not line.startswith('fresh'):g.write(line)
