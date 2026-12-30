from link import *
B=[w for w in words(3) if weight(w)=='2222']
R={w:{s:list(data(w,s,28)) for s in S} for w in B}
out=[]
for delay in (0,1,4):
 for label,signs in [('+',(1,)),('-',(-1,)),('both',S)]:
    for k in range(3):
     for mask in range(1,8):
        def f(w,h):
           def key(r):
             u=r['D'],str(int(r['E'])%2),str(int(r['Y'])>>k&1)
             return ''.join(c for i,c in enumerate(u)if mask>>i&1)
           return tuple(''.join(key(r)for r in R[w][s][delay:delay+h])for s in signs)
        first=horizon(B,f,24)[2]
        g=group(B,lambda w:f(w,2))
        pi=sum(len(v)for v in g if len({tuple(sorted(verify.parse(w)))for w in v})==1)
        out.append([label,delay,k,''.join(c for i,c in enumerate('DEY')if mask>>i&1),len(g),sum(len(v)==1 for v in g),pi,first,' / '.join(' '.join(v)for v in g if len(v)>1)])
table('ablation','ray omit sensor available classes2 unique2 known_pi2 h_full_by24 ambiguous_at2',out)
