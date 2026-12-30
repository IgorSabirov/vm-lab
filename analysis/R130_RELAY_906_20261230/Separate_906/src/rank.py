"""Conditional information on the common 36 inputs. The M1 and G records are parallel readouts."""
from event import *
from ast import literal_eval
raw=list(csv.DictReader(open('ref/m1_full.csv')))
if (Path('m1')/'full.csv').exists():
    assert list(csv.DictReader(open('m1/full.csv')))==raw
assert len(raw)==72
m={r['seed']:r['orbit']for r in raw}
def compare(s):
    groups=defaultdict(list)
    for r in raw:
        if int(r['ray'])==s:groups[m[r['seed']]].append(float(r['shift_s']))
    error=max(abs(float(r['shift_s'])-float(r['direct_s']))for r in raw)
    gap=min(abs(x-y)for k in groups for z in groups if z!=k for x in groups[k]for y in groups[z])
    width=max(max(g)-min(g)for g in groups.values())
    print('direction',s,'groups',len(groups),'gap',gap,'width',width,'error',error)
    assert gap>1e-10 and width<1e-10 and error<1e-10
for s in [1,-1]:compare(s)
signals={}
for r in csv.DictReader(open(out/'observed.csv')):
    if r['word']not in m:continue
    e=literal_eval(r['full_E']);d=tuple(map(int,r['D'].split()))
    signals[r['word'],int(r['sign'])]=d,e
P={(r['word'],int(r['sign'])):tuple(r[f't{i}']for i in range(1,9))for r in csv.DictReader(open(out/'pulses.csv'))}
pi={}
for w in B:
    ab=verify.parse(w);pi[w]=''.join(str(b)for a,b in sorted(ab))
def report(arr,k,ss,channels):
    def key(w,j):
        if j=='M':return m[w]
        if j=='Pi':return pi[w]
        def single(s):
            d,e=signals[w,s]
            if j=='D':return d[:k]
            if j=='P':return P[w,s][:k]
            if j=='E':return e[:k]
            return tuple(tuple(map(int,j[1:]))in x for x in e[:k])
        return tuple(single(s)for s in ss)
    a={w:tuple(key(w,j)for j in channels)for w in arr}
    x=split(a,arr)
    h=sum(log2(sum(a[v]==a[w]for v in arr)/sum(a[v]==a[w]and pi[v]==pi[w]for v in arr))for w in arr)/len(arr)
    return [*x[:3],h,*x[3:]]
rows=[]
for n,arr in [('six',X),('36',B)]:
    for name,ss in [('+',[1]),('-' ,[-1]),('both',[1,-1])]:
        for k in range(1,9):
            for mr in [[],['M'],['D'],['M','D'],['P'],['M','P']]:
                for chan in ['','E',*['E'+str(i)+str(j)for i in range(3)for j in range(3)]]:
                    C=mr+([chan]if chan else [])
                    if not C:continue
                    rows.append([n,name,k,'+'.join(C),*report(arr,k,ss,C)])
writer('combined','pool sign ticks readout classes unique H_word H_pi class6BD classE79',rows)
