import dense as d,csv
from collections import defaultdict,Counter
d.law='G'
def word(x):return ''.join('%X'%m for m,i,j in x)
def canon(x):return min(x[i:]+x[:i] for i in range(len(x)))
def phase(x):return next(x[i:]+x[:i] for i,(_,a,b) in enumerate(x) if a==0)
def primitive(seq):
    n=len(seq)
    for i in range(1,n+1):
        if n%i==0 and seq[:i]*(n//i)==seq:return tuple(seq[:i])
def get(w,p):
    a=d.parse(w);init=phase(a)
    traj=[]
    for t in range(p):
        c=word(a)
        a=d.step(a,1)[1]
        assert (init==phase(a))==(t+1==p)
        traj.append((c,len(a)-len(c)))
    return traj
def characteristics(c,delta):
    y=sum(x in '67EF' for x in c)
    a,b=int('B' in c),int('7' in c)
    pair=c+c[0]
    def hist(k):return ''.join(sorted((c+c)[j:j+k] for j in range(len(c))))
    q=int('C8' in pair)
    return [(delta,bool(y)),(delta,y),(delta,bool(y),a),(delta,bool(y),b),(delta,bool(y),a-b),
    (delta,bool(y),a,b),(delta,bool(y),q),(delta,bool(y),a or q),
    (delta,hist(1)),(delta,hist(2)),(delta,hist(3)),(delta,hist(4))]
labels=['exist','sum','exist13','exist31','exist_signed','exist_both','exist_C8','exist_13orC8','vertices','edges','triples','quadruples']
groups=[defaultdict(list) for _ in labels]
for r in csv.DictReader(open('periodic.csv')):
    w=r['word'];p=int(r['period']);assert canon(w)==w
    for g,s in zip(groups,zip(*(characteristics(*v) for v in get(w,p)))):
        g[primitive(s)].append(w)
print('channel,distinct,ambiguous,largest,example1,example2')
for l,g in zip(labels,groups):
    pairs=[v for v in g.values() if len(v)>1]
    print(l,len(g),sum(map(len,pairs)),max(map(len,g.values())),*(pairs[0][:2] if pairs else ['','']),sep=',')
