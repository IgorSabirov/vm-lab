"""Independent recount of the original tables. Fraction comparisons exact."""
from collections import defaultdict,Counter
from pathlib import Path
from fractions import Fraction as F
import sys,csv,json,gzip,math
D=Path(sys.argv[1]); R=Path(__file__).resolve().parent
raw=R/'split_release'
def wr(name,keys,rr):
    with open(D/(name+'.csv'),'w')as file:
        w=csv.writer(file);w.writerow(keys.split());w.writerows(rr)
def read(p):return csv.DictReader(open(p))
laws='FYVXSG'
def regime(v):
    if v.startswith('v='):return 'linear',F(v[2:])
    if v.startswith('T='):return 'period',F(0)
    return 'root',F(v)
base={};tall=defaultdict(Counter)
for r in read(raw/'laws/result/laws.csv'):
    for l in laws:
        m,k=regime(r[l]);tall[l][m]+=1;base['main',l,r['word'],r['sign']]=m,k
for r in map(json.loads,open(raw/'data/extra.jsonl')):
    base['extra','G',r['word'],str(r['sign'])]=('period' if 'bounded_period'in r else 'root',F(r['kappa']))
checks=Counter()
for r in read(D/'blindblocks.csv'):
    m,k=base.pop(tuple(r[a]for a in ('batch','law','word','sign')))
    assert m==r['mode'] and k==F(r['value']),r
    checks[m]+=1
    if m=='root':
        g,d,h=map(int,(r['g'],r['d'],r['h']))
        assert d==h*g and k==F(g,h)
assert not base and sum(checks.values())==240
print('independent search',checks)
syn=list(read(D/'sync.csv'));assert len(syn)==66
assert all(r['mode']=='root'and int(r['p'])==int(r['q']) and F(r['value'])==int(r['p'])*int(r['q']) for r in syn)
wr('modes','law root linear period',([l,*[tall[l][m]for m in ('root','linear','period')]]for l in laws))
First=defaultdict(Counter);Ns=Counter()
with gzip.open(raw/'factorial/data/first.csv.gz','rt')as f:
    for r in csv.DictReader(f):
        if r['sign']=='1':Ns[len(r['word'])]+=1
        for e in list(r)[3:]:First[e,r['sign']][int(r[e])]+=1
wr('edges','edge sign through3 first_max equal_all_256',([e,s,sum(c[v] for v in (1,2,3)),max(c),c[0]] for (e,s),c in First.items()))
print('initial sizes',sorted(Ns.items()))
lengths=defaultdict(list);M=defaultdict(Counter);hist=defaultdict(Counter)
with gzip.open(raw/'factorial/data/per_start.csv.gz','rt')as f:
    for r in csv.DictReader(f):
        l,s=r['law'],int(r['sign']);T=int(r['T']);L=int(r['L']);k=l,s
        lengths[l,s,T].append(L)
        if T!=256:continue
        assert L==len(r['word'])+int(r['splits'])-int(r['merges'])
        for a in ('splits','merges','eqP','triples'):M[k][a]+=int(r[a])
        hist[k][L]+=1
data=[]
for l in laws:
    for s in (1,-1):
        key=l,s;L=sorted(lengths[l,s,256]);n=len(L);tot=sum(L)
        assert n==22201
        a,b,c=[L[i*(n-1)//10]for i in (1,5,9)]
        cv=math.sqrt(n*sum(x*x for x in L)/tot**2-1)
        alpha=lambda u,v:math.log(sum(lengths[l,s,v])/sum(lengths[l,s,u]),v/u)
        data.append([l,s,tot/n,cv,a,b,c,sum(a<=x<=c for x in L),sum(x<=12 for x in L),sum(x>2*b for x in L),L[-1],alpha(64,256),alpha(64,128),alpha(128,256),*[M[key][a]for a in ('splits','merges','eqP','triples')]])
wr('stats','law sign mean cv p10 p50 p90 within_p10_p90 at_most_12 above_2med max alpha_64_256 alpha_64_128 alpha_128_256 splits merges eqP triples',data)
wr('size_histograms','law sign length count',([l,s,x,num]for l in laws for s in (1,-1) for x,num in sorted(hist[l,s].items())))
wr('initial','size count',sorted(Ns.items()))
# Compare with ballistic return map and actual slopes from the two last checkpoints.
sys.path.insert(0,str(R/'previous'));from ballistic import advance
slope=Counter()
for r in read(R/'previous/data/signed.csv'):
    if r['sign']!='1':continue
    z=r['word'];w=z
    for _ in range(38):
        if '3' not in w and not any('1'+'0'*i+'2' in w+w for i in range(1,len(w))):break
        w=advance(w)[0]
    else:raise ValueError(z)
    nxt=advance(w)[0];v=len(nxt)-len(w)
    assert v>0 and v<=min(z.count('1'),z.count('2'))+z.count('3')
    slope[v]+=1
assert all(a-b>0 and (a-b)%128==0 for a,b in zip(lengths['F',-1,256],lengths['F',-1,128]))
assert Counter((a-b)//128 for a,b in zip(lengths['F',-1,256],lengths['F',-1,128]))==slope
wr('back_speeds','speed count',sorted(slope.items()))
signed=defaultdict(Counter)
for r in read(R/'previous/data/signed.csv'):
    for a in ('cells','triples','eqP','neg','zero','pos','raw_triples','raw_eqP','splits','merges','exits','hold','in_merge','out_merge'):
        signed[int(r['sign'])][a]+=int(r[a])
    assert int(r['raw'])-int(r['hold'])+int(r['in_merge'])==int(r['exits'])
for s in (1,-1):
    for a in ('splits','merges'):assert signed[s][a]==M['G',s][a]
    for a in ('triples','eqP'):assert signed[s]['raw_'+a]==M['G',s][a]
wr('signed_summary','sign '+' '.join(signed[1].keys()),([s,*signed[s].values()]for s in (1,-1)))
