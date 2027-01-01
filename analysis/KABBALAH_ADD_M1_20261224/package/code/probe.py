"""Exploratory modification of observation, separate from archived ADD_Nash."""
from independent import *
def ratios(s,h,d):
    return [F(len(a&b),len(a|b)) for a,b in map(groups,states(s,h,d))]
def brute(A,B,x):
    # Each possible order of the union has equal probability. 
    cnt=tot=0
    for order in itertools.permutations(sorted(A|B)):
        u=next(k for k in order if k in A);v=next(k for k in order if k in B)
        cnt+=int(u==v);tot+=1
    return F(cnt,tot)
def main():
    r=rows('ADD_Nash','refined.csv')[37]
    a,b,c=[float(r[k]) for k in ('m6','m3','m0')]
    def t(y): return (a+2*b+c+float(y)*(a-2*b+c))/4
    trace=[];D=collections.defaultdict(list)
    for r in rows('ADD_Nash','transfer.csv'):
        s,h=r['code'],int(r['h'])
        z=ratios(s,h,1);J=sum(z)/h
        assert J==sum(ratios(s,h,-1))/h
        if s in ('01060184','41024108','00609','04281'):
            assert z==[brute(*groups(x),x) for x in states(s,h,1)]
        row=dict(phase=r['phase'],d=r['d'],code=s,h=h,C=r['C'],J=str(J),trace=' '.join(map(str,z)),return_2h=r['return_2h'],T38_new_s=t(J),indep_s=t(0))
        trace.append(row);D[r['phase'],r['C']].append(row)
    table('jaccard.csv',trace)
    amb=[]
    for (key,C),g in D.items():
        if len(set(x['return_2h'] for x in g))<2:continue
        assert len(g)==2
        x,y=sorted(g,key=lambda x:x['return_2h'])
        amb.append(dict(phase=key,no=x['code'],yes=y['code'],J_no=x['J'],J_yes=y['J'],delta_yes_minus_no_ms=1000*(y['T38_new_s']-x['T38_new_s']),distinguished=int(x['J']!=y['J'])))
    table('jaccard_pairs.csv',amb)
    stats=[]
    for f in [('C',),('J',),('C','J'),('C','phase'),('C','J','phase')]:
        d=collections.defaultdict(collections.Counter)
        for r in trace:d[tuple(r[a] for a in f)][r['return_2h']]+=1
        stats.append(dict(fields='+'.join(f),groups=len(d),mixed=sum(len(x)>1 for x in d.values()),min_errors=sum(min(x['0'],x['1']) for x in d.values()),total=len(trace)))
    table('summary.csv',stats)
    table('example.csv',[dict(code=r['code'],J=str(z),T38_s=t(z)) for r in rows('ADD_Nash','example.csv') for z in [sum(ratios(r['code'],4,1))/4]])
    print(len(amb),'groups,',sum(z['distinguished'] for z in amb),'distinguished')
main()
