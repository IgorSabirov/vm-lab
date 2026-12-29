from fractions import Fraction as F
import csv,json,sys
from pathlib import Path
from collections import defaultdict,Counter
d=Path(sys.argv[1]);inputs=Path(__file__).parent/'input'
truth={}
for l,path in [('S','S_certificates.json'),('G','certificates.json')]:
    for a in json.load((inputs/path).open()):
        truth['main',a['word'],l,str(a['sign'])]=F(a['kappa'])
for a in map(json.loads,(d/'extra.jsonl').open()):
    if 'kappa' in a:truth['extra',a['word'],'G',str(a['sign'])]=F(a['kappa'])
for m in (4,8):truth['alias','906'*m,'G','-1']=F(m*m,4)
def key(r,*keys):return tuple(r[f] for f in keys)
def pq(w):return (sum(int(c,16)&5!=0 for c in w),sum(int(c,16)&10!=0 for c in w))
ag=defaultdict(Counter)
with (d/'scored.csv').open('w')as out:
 o=csv.writer(out)
 o.writerow('cohort word law sign A B channel prefix target first_ok last_ok gcd_ok index_ok q2index_ok predicted256'.split())
 for r in csv.DictReader((d/'blind.csv').open()):
    m=key(r,'cohort','word','law','sign','A','B','channel','prefix')
    group,w,law,sg,a,b,ch,n=m
    p,q=pq(w)
    tar=F(p*q) if law=='F' else truth.get(m[:4])
    c=ag[group,law,sg,ch,'any' if b=='*' else 'pair',n];c['records']+=1
    if tar!=None:c['target']+=1
    if r['elapsed']=='short':c['short']+=1
    if r['lag']:c['infer']+=1;c['valid']+=int(r['times_exact'])
    nums=[]
    for f,tag in [('first_d2','first'),('last_d2','last'),('k_gcd','gcd'),('k_index','index'),('k_index','q2index')]:
        if tar==None or not r[f]:nums.append('');continue
        ok=int(F(r[f])*(q*q if tag=='q2index' else 1)==tar)
        c[tag]+=ok;c[tag+'_false']+=1-ok
        nums.append(ok)
    o.writerow([*m,'' if tar==None else tar,*nums,r['times_exact']])
with (d/'readout_summary.csv').open('w') as f:
 o=csv.writer(f);hdr='records target short infer valid first last gcd gcd_false index index_false q2index q2index_false'.split()
 o.writerow('cohort law sign channel partners N'.split()+hdr)
 for k,c in sorted(ag.items()):o.writerow(list(k)+[c[v]for v in hdr])
