#!/usr/bin/env python3
"""Intersect each XOR history class with passive physical observations."""
from classify import *
def series(w,p):
    z=dense.parse(w);g=[];y=[];q=[];zh=[]
    for i in range(p):
        m=[a for a,_,_in in z]
        g.append(canon(geom(''.join('%X'%j for j in m))))
        y.append(int(any(a&4 and a&2 for a in m)))
        q.append(sum((1+a)*(1+b)*(1+c) for a,b,c in zip(m,rot(m,1),rot(m,2)))%7)
        zh.append(tuple(sorted(m)))
        z=dense.step(z,1)[1]
    def primitive(v):
        return next(tuple(v[:k])for k in range(1,p+1) if p%k==0 and v[:k]*(p//k)==v)
    G=primitive(g);H=primitive(zh)
    return (0,g[0],G,(G,H),H,(H,G,primitive(q)),q[0],primitive(q),primitive(list(zip(y,q))),w)
def main():
    F={};gr=defaultdict(list)
    for r in csv.DictReader((dest/'ambiguous.csv').open()):
        w=r['physical']
        if w not in F:F[w]=series(w,int(r['period']))
        gr[int(r['group_id'])].append(w)
    for gid,w,v in [(1301,'10A41800A','40A11800A'),(8695,'4A01600A0','1A04600A0')]:
        w,v=map(canon,(w,v))
        assert len(gr[gid])==352
        assert sorted(u for u in gr[gid] if F[u][3]==F[w][3])==sorted([w,v])
    stats=[]
    for i,n in enumerate(['none','Gamma0','Gamma','Gamma_H1','H1','Gamma_H1_Z7','Z7_0','Z7','Y_Z7','word']):
        cc=Counter();ex=None
        for k,rows in gr.items():
            group=defaultdict(list)
            for w in rows:group[F[w][i]].append(w)
            for X in group.values():
                if len(X)<2:continue
                cc['groups']+=1;cc['starts']+=len(X)
                N=len(set(X))
                if N>1:
                    cc['phys_groups']+=1;cc['phys_starts']+=len(X)
                    if not ex or len(X)<ex[0]:ex=(len(X),k,sorted(set(X))[:2])
        stats.append([n,cc['groups'],cc['starts'],cc['phys_groups'],cc['phys_starts'],*([ex[1],*ex[2]] if ex else ['','',''])])
    assert stats[-1][2]==4195 and stats[-2][2]==4195
    table('refined.csv','add ambiguous_groups ambiguous_starts with_distinct_word_groups with_distinct_word_starts example_group x y',stats)
    print(stats)
if __name__=='__main__':main()
