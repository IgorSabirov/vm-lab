import csv,hashlib,math,sys
from pathlib import Path
from itertools import islice
from collections import Counter,defaultdict
from statistics import median
from functools import lru_cache
root=Path(__file__).resolve().parent
dst=Path(sys.argv[1])
def histogram(path):
 return sorted(path.read_text().splitlines())
assert histogram(root/'geo_hist.csv')==histogram(dst/'geo.csv')
digest='499bd12cc12cd3867d23aaccff998073de99f09520b9505c53317a529fd3e750'
@lru_cache(None)
def entropy(L,m):return math.log2(math.comb(2*L,m))
summary=defaultdict(lambda:[0]*18)
pairs=defaultdict(lambda:[0]*10)
refs=[]
laws='FYVXSG'
count=0
with (dst/'first.csv').open() as cf,(dst/'per_start.csv').open() as f:
   first=csv.reader(cf);hdr=next(first)
   lines=csv.reader(f);next(lines)
   for word,s,T,*ts in first:
       count+=1
       firsts={k.replace('_',''):int(v) for k,v in zip(hdr[3:],ts)}
       x={}
       for row in islice(lines,18):
          assert row[0]==word and row[1]==s
          law=row[2];p,q,t,L,sp,mg,down,flat,e,good,trip,eq,neg,zero=map(int,row[3:])
          assert L==len(word)+sp-mg
          if t==256 and law in 'FG':
              refs.append(','.join([word,'C1' if law=='F' else 'G',s,*row[3:10],*row[11:]]))
          H=entropy(L,p+q)
          x[law,t]=(L,sp,mg,H)
          a=summary[s,t,law]
          for j,k in enumerate((1,p*q,L,H,sp,mg,down,flat,e,good,trip,eq,neg,zero,trip>eq,mg==0,L<len(word),e==p*q and good==e)):
              a[j]+=k
       assert len(x)==18
       for t in (64,128,256):
           for code,k in firsts.items():
               low,high=code
               a=pairs[s,t,high+'-'+low]
               d,sp,mg,H=[j-i for i,j in zip(x[low,t],x[high,t])]
               assert d==sp-mg and (0<k<=t or d==0)
               for j,v in enumerate((1,d,sp,mg,H,d<0,d==0,d>0,0<k<=t,abs(d))):
                   a[j]+=v
           for code in ('G-S-V+Y','G-X-V+F'):
               h1,l1,h0,l0=code[::2]
               d,sp,mg,H=[g-u-v+w for g,u,v,w in zip(x[h1,t],x[l1,t],x[h0,t],x[l0,t])]
               a=pairs[s,t,code]
               for j,v in enumerate((1,d,sp,mg,H,d<0,d==0,d>0,0,abs(d))):
                   a[j]+=v
   assert next(lines,None)==None and count==44402
assert hashlib.sha256(('\n'.join(sorted(refs))+'\n').encode()).hexdigest()==digest
print('C1 and G reference rows',len(refs),'and Geo bins',len(histogram(dst/'geo.csv'))-1,'matched exactly')
def fmt(x):return f'{x:.9f}'
with (dst/'summary.csv').open('w')as f:
 w=csv.writer(f)
 w.writerow('sign T law starts pairs sumL meanL meanS_B splits merges down flat pairs3 all_eq_P triples eqP neg zero runs_failed no_mergers final_shorter all_pairs_covered_and_ok pct_eqP'.split())
 for k,v in sorted(summary.items()):
    N=v[0]
    assert N==22201
    w.writerow([*k,*v[:3],fmt(v[2]/N),fmt(v[3]/N),*v[4:],fmt(v[11]*100/v[10]) if v[10] else ''])
with (dst/'paired.csv').open('w')as f:
 w=csv.writer(f)
 w.writerow('sign T contrast N sum_D_L mean_D_L sum_D_split sum_D_merge mean_D_S_B shorter same longer diverged_at_least_once mean_abs_D_L'.split())
 for k,v in sorted(pairs.items()):
    N=v[0]
    assert N==22201
    w.writerow([*k,N,v[1],fmt(v[1]/N),v[2],v[3],fmt(v[4]/N),*v[5:8],v[8] if len(k[2])==3 else '',fmt(v[9]/N)])
print('Tagged versus bare identical at every integer slice, including Geo controls')
with (dst/'phaseY.csv').open() as f:
 phase={r['word']:r for r in csv.DictReader(f)}
assert len(phase)==22201
with (dst/'per_start.csv').open() as f:
 for row in csv.reader(f):
    if row[1:3]==['1','Y'] and row[5]=='256':
       z=phase.pop(row[0]);assert z['endL']==row[6] and int(z['passes'])+int(z['holds'])==int(row[7]) and row[8]=='0'
assert not phase
