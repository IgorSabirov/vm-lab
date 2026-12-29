"""Validate each endpoint, all reference counts and derive finite-window diagnostics."""
from pathlib import Path
import csv,sys,gzip,math,collections
d=Path(sys.argv[1]); d.mkdir(exist_ok=True)
olds={}
ref=Path(__file__).parent/'../split_release/factorial/data/per_start.csv.gz'
with gzip.open(ref,'rt') as f:
 for k in csv.DictReader(f):
  if k['law'] in ('G','S'):olds[k['word'],k['law'],int(k['sign']),int(k['T'])]=tuple(int(k[u]) for u in ('L','splits','merges'))
assert len(olds)==266412
def make(name,fmt):
 f=(d/name).open('w');w=csv.writer(f,lineterminator='\n');w.writerow(fmt.split());return w
stat=make('windows.csv','law sign t n sum_L mean_L cv p10 p50 p90 central_10_90 min max alpha_octave alpha_from_64 split merge no_period_min count_below13 count_below13_period')
bins=make('by_n.csv','law sign t n0 cases typed_period mean_L alpha_octave min max')
hist=make('hist.csv','law sign t length count period_found')
diff=make('balance.csv','sign t GminusS_size GminusS_splits GminusS_merges')
floor=make('floor.csv','law sign horizon least_period_max found_256 found_final tier_t256_low tier_t256_low_returns tier_t256_low_no_returns tier_t256_high_returns low_no_returns_min_final low_no_returns_max_final')
returns=make('returns.csv','word law period L256_pos L256_neg L4096_pos L4096_neg Llast_pos Llast_neg')
delta={};horizon={};counts=collections.Counter()
for law,src in [('G',sys.argv[2]),('S',sys.argv[3])]:
 read=gzip.open if src.endswith('.gz') else open
 with read(src,'rt')as f:
  z=csv.reader(f);header=next(z);steps=list(map(lambda v:int(v[1:]),header[4::3]))
  assert steps==[1<<(6+i)for i in range(len(steps))]
  out={1:{},-1:{}}
  for w,l,s,h,*fields in z:
   s,h=int(s),int(h)
   assert law==l and w not in out[s] and 0<=h<=steps[-1] and len(fields)==len(steps)*3
   vals=list(map(int,fields));out[s][w]=h,vals
   for i,t in enumerate(steps):
    L,sp,mg=vals[3*i:3*i+3]
    assert L==len(w)+sp-mg and L>=max(w.count('1'),w.count('2'))+w.count('3')
    if t<=256:assert (L,sp,mg)==olds.pop((w,l,s,t))
    if i:assert sp>=vals[3*i-2] and mg>=vals[3*i-1]
 horizon[law]=steps[-1]
 assert len(out[1])==22201 and list(out[1])==list(out[-1])
 for w,(h,x) in out[1].items():
  k,y=out[-1][w];assert k==h
  if h:returns.writerow([w,l,h,x[6],y[6],x[18],y[18],x[-3],y[-3]])
 for sign,rows in out.items():
  n=len(rows)
  hs=[h for h,v in rows.values()if h]
  low=[(h,v[-3])for h,v in rows.values()if v[6]<=12]
  u=[y for h,y in low if not h]
  floor.writerow([law,sign,steps[-1],max(hs),sum(h<=256 for h in hs),len(hs),len(low),len(low)-len(u),len(u),len(hs)-len(low)+len(u),min(u,default=''),max(u,default='')])
  ctr0=collections.defaultdict(list)
  for w,(h,v) in rows.items():ctr0[len(w)].append((h,v))
  means=[]
  for i,t in enumerate(steps):
   q=3*i
   lens=sorted(v[q]for h,v in rows.values())
   tot=sum(lens);mean=tot/n;means.append(mean)
   cv=(sum(z*z for z in lens)/n/mean**2-1)**.5
   a,b,c=(lens[(n-1)*k//10]for k in (1,5,9))
   alpha=math.log2(mean/means[i-1]) if i else None
   broad=math.log2(mean/means[0])/i if i else None
   sp=sum(v[q+1]for h,v in rows.values())
   mg=sum(v[q+2]for h,v in rows.values())
   y=collections.Counter(lens)
   p=collections.Counter(v[q]for h,v in rows.values()if h)
   for j in sorted(y):hist.writerow([law,sign,t,j,y[j],p[j]])
   stat.writerow([law,sign,t,n,tot,mean,cv,a,b,c,sum(a<=v<=c for v in lens)/n,lens[0],lens[-1],alpha,broad,sp,mg,min(v[q]for h,v in rows.values()if not h),sum(z<=12 for z in lens),sum(p[z]for z in range(13))])
   delta[law,sign,t]=tot,sp,mg
   for n0,xx in sorted(ctr0.items()):
    yy=[v[q] for h,v in xx]
    bins.writerow([law,sign,t,n0,len(xx),sum(h>0 for h,v in xx),sum(yy)/len(xx),math.log2(sum(yy)/sum(v[q-3]for h,v in xx))if q else None,min(yy),max(yy)])
assert not olds
for s in (1,-1):
 for e in range(6,1+int(math.log2(min(horizon.values())))):
  t=1<<e
  a,b,c=[x-y for x,y in zip(delta['G',s,t],delta['S',s,t])]
  assert a==b-c
  diff.writerow([s,t,a,b,c])
print('Matched 266412 reference rows, each including length, splits and merges. Verified balances and equal +/- periods.')
