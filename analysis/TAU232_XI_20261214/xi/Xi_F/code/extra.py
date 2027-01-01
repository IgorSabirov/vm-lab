"""Exploratory. Direct four-node updates, then a two-part transport on an n-ring."""
from pathlib import Path
import sys,csv,json,itertools as it,collections
from decimal import Decimal
here=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(here/'inputs/base'))
import check as xi
od=Path(sys.argv[1])
od.mkdir(parents=True,exist_ok=True)
def save(name,header,rows):
    with (od/(name+'.csv')).open('w',newline='') as f:
        w=csv.writer(f);w.writerow(header.split());w.writerows(rows)
def sign(h):return ''.join('+' if x==1 else '-' for x in h)
def flip(b,j):
    r=list(b);r[j]=1-r[j];return tuple(r)
V=range(4)
P={a:xi.rule(a) for a in it.product((0,1),repeat=4)}
D={a:len(xi.cycles(p)) for a,p in P.items()}
def stop(h,p):
    g=h
    while True:
        g=xi.advance(g,p)
        if xi.end(g)!=xi.end(h):return False
        if g==h:return True
matrix=[];holds=[]
for base in [(0,)*4,(1,)*4]:
    for i in V:
        h=xi.hidden(P[base])
        u=flip(base,i);p=P[u]
        for t in range(1,xi.lcm(*map(len,xi.cycles(p)))+1):
            h=xi.advance(h,p)
            vis=int(any(xi.end(h)))
            for j in V:
                b=flip(u,j);r=P[b];same=int(xi.advance(h,r)==h)
                row=[xi.word(base),i,xi.word(u),t,j,xi.word(b),vis,same,int(stop(h,r)),int(xi.advance(h,p)==h),D[b],sign(h)]
                matrix.append(row)
                if vis and same:holds.append(row)
save('P6','base start initial t location modified visible stationary stationary_visible stationary_before cycles_after state',matrix)
print('P6',[(u[:6]) for u in holds])
print('P6 visible-only extra',len([r for r in matrix if r[6] and r[8] and not r[7]]))
assert all(not any(i==j for i,j in enumerate(p)) for p in P.values())
allh=[];types=collections.Counter()
for a in it.product((1,-1),repeat=8):
    seed=[item for v in a for item in (v,-v)]
    A=[]
    for i in V:
        p=P[flip((0,)*4,i)]
        h=seed
        loc=set()
        for t in range(1,17):
            h=xi.advance(h,p)
            if any(xi.end(h)):
                for j in V:
                    q=P[flip(flip((0,)*4,i),j)]
                    if xi.advance(h,q)==h:loc.add(j)
        A.append(sorted(loc))
    status='undefined' if any(not s for s in A) else 'ambiguous' if any(len(s)!=1 for s in A) else 'involution' if all(A[A[i][0]][0]==i for i in V) else 'not_involution'
    allh.append([sign(seed),*[' '.join(map(str,s)) for s in A],status]);types[status]+=1
save('P6h','contrast w0 w1 w2 w3 status',allh)
print('P6h',types)
# G[j,s] before vertex j and E[j,s] just after. Initial pair (+1,-1) everywhere.
def stream(g,e,cuts):
    E=[a[::-1] if i in cuts else a for i,a in enumerate(g)]
    G=[(e[i-1][0],e[(i+1)%len(e)][1]) for i in range(len(e))]
    return G,E
def mismatch(g,e,new_g,new_e):
    return sum((a[0]!=b[0])+(a[1]!=b[1]) for old,new in [(g,new_g),(e,new_e)] for a,b in zip(old,new))
def generic(n):
    out=[]
    for v in range(n):
        a=[(1,-1)]*n
        g,e=a,a
        best=4*n+1;winners=[];count=0
        for t in range(1,4*n+1):
            g,e=stream(g,e,{v})
            if not any(a==b for rows in (g,e) for a,b in rows):continue
            # One toggle changes only E[w], so all mismatches for all w can be evaluated in linear time.
            gn,en=stream(g,e,{v}); err=mismatch(g,e,gn,en)
            for w in range(n):
                d=err+sum((a!=c)-(b!=c) for a,b,c in zip(en[w][::-1],en[w],e[w]))
                if n<=8:assert d==mismatch(g,e,*stream(g,e,{v}^{w}))
                if d<best:best=d;winners=[]
                if d==best:winners.append((t,w))
                count+=1
        assert g==e==a
        if n%2==0:assert best==0 and winners==[(n,(v+n//2)%n),(3*n,(v+n//2)%n)]
        else:assert best>0
        unique=sorted({j for _,j in winners})
        out.append([n,v,4*n*n,count,best,4*n,len(unique),' '.join(map(str,unique)),len(winners),' '.join(f'{t}/{j}' for t,j in winners)])
    return out
rings=[r for n in range(3,33) for r in generic(n)]
save('P7','n vertex total visible_pairs minimum_mismatches components best_sites w count times_sites',rings)
print('P7',len(rings),sum(r[2] for r in rings),sum(r[3] for r in rings))
for r in rings:
    if r[1]==0 and r[0]<10:print(r[:9])
print('P7 odd patterns',collections.Counter((r[4],r[6]) for r in rings if r[0]%2))
# A minimal restriction: n=6 with no intervention at vertex 3. Edges still take one full hop.
rows=[]
for n,sites in [(6,[0,1,2,4,5]),(8,[0,1,2,4,5,6]),(4,[0,1,2,3])]:
    for v in sites:
        r=next(r for r in rings if r[:2]==[n,v])
        w=list(map(int,r[7].split()))
        rows.append([n,','.join(map(str,sites)),v,*w,int(w[0] in sites)])
save('P7restrict','n allowed v unrestricted_partner exists',rows)
