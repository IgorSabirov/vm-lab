from event import *
m={r['seed']:r['orbit'] for r in csv.DictReader(open('ref/m1_full.csv'))}
data={(w,s):feed(w,s,40)for w in B for s in (1,-1)}
pi={w:''.join(str(b)for a,b in sorted(verify.parse(w))) for w in B}
r=[]
for label,ss in [('+',[1]),('-',[-1]),('both',[1,-1])]:
    for k in range(1,41):
        for channel in ['ME02','MDE02','E02','ME10','E','ME','DM','DME']:
            g=defaultdict(list)
            for w in B:
                a=[m[w]]if 'M'in channel else []
                for s in ss:
                    d,e,v=data[w,s]
                    if 'D'in channel:a.append(d[:k])
                    if channel.endswith('E'):a.append(e[:k])
                    if channel[-1].isdigit():a.append(tuple(tuple(map(int,channel[-2:]))in t for t in e[:k]))
                g[tuple(a)].append(w)
            p=sum(log2(len(u)/sum(pi[z]==pi[w]for w in u))for u in g.values()for z in u)/len(B)
            r.append([label,k,channel,len(g),sum(len(u)==1 for u in g.values()),p,' / '.join(' '.join(u)for u in g.values()if len(u)>1)])
writer('long','ray k readout classes unique H_pi remaining',r)
for ch in ['ME02','MDE02','ME10','E','ME','DME']:
    y=[x for x in r if x[2]==ch and x[0]=='both'];print(ch, next((x[1]for x in y if x[5]==0),None),next(x[1]for x in y if x[3]==y[-1][3]),y[-1][-1])
