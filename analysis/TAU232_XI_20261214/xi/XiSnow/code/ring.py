"""Microscopic ring, local switching and analytic predictions. Integer signs."""
import csv,sys
from pathlib import Path
from collections import Counter
D=Path(sys.argv[1]);D.mkdir(exist_ok=True,parents=True)
def put(f,keys):
    fp=open(D/(f+'.csv'),'w',newline='');w=csv.writer(fp);w.writerow(keys.split());return fp,w
def flow(g,e,B):
    return [(e[i-1][0],e[(i+1)%len(g)][1]) for i in range(len(g))],[z[::-1] if i in B else z for i,z in enumerate(g)]
def run(n,B):
    q=set(B)
    g=e=[(1,-1)]*n
    events=[]
    for t in range(2*n+1):
        new=[i for i in range(n) if i not in q and g[i]==e[i][::-1] and g[i][0]!=g[i][1]]
        q.update(new);events.extend((t,i) for i in new)
        if t<2*n:g,e=flow(g,e,q)
    return events,flow(g,e,q)==(g,e),any(x==y for x,y in g+e),''.join('+' if z==1 else '-' for a in g+e for z in a)
def pack(a):return ' '.join(map(str,a))
def arcs(n,B):return [((b-a)%n or n) for a,b in zip(B,B[1:]+B[:1])]
def limit(n,B):return sorted((i+d//2)%n for i,d in zip(B,arcs(n,B)) if d%2==0)
f,w=put('X1','n mask start gaps events fixed projected_nonzero_at_2n fixed_and_visible state_at_2n')
p,ww=put('X2','n mask start F F2 defined_twice return D_before D_after four_times_drop laplacian')
t,u=put('Xsum','n tested fixed fixed_visible twice reciprocal reciprocal_visible no_switch_fixed')
C=Counter()
for n in range(3,13):
    c=Counter()
    for mask in range(1,1<<n):
        B=[i for i in range(n) if mask>>i&1];d=arcs(n,B);k=len(d)
        events,fixed,vis,labels=run(n,B)
        assert events==sorted((v,(i+v//2)%n) for i,v in zip(B,d) if v%2==0)
        assert fixed==all(v%2==0 for v in d)
        if fixed:assert vis==(max(d)>2)
        a=[(1,-1)]*n
        assert flow(a,a,B)!=(a,a) # U invertible so cannot subsequently become fixed under the same U.
        w.writerow([n,mask,pack(B),pack(d),pack(str(t)+':'+str(i) for t,i in events),int(fixed),int(vis),int(fixed and vis),labels])
        c['tested']+=1;c['fixed']+=fixed;c['fixed_visible']+=fixed and vis
        if not fixed:continue
        W=limit(n,B);e=arcs(n,W)
        assert len(W)==k
        before=sum(x*x for x in d);after=sum(x*x for x in e)
        four=4*(before-after);lap=[d[j]-d[j-1] for j in range(k)]
        assert four==sum(z*z for z in lap)
        twice=all(v%2==0 for v in e);U=limit(n,W) if twice else []
        if twice:
            assert U==sorted((x+h//4)%n for x,h in zip(B,lap)) and all(x%4==0 for x in lap)
        back=(U==B)
        assert back==(len(set(d))==1)
        ww.writerow([n,mask,pack(B),pack(W),pack(U),int(twice),int(back),before,after,four,pack(lap)])
        c['twice']+=twice;c['reciprocal']+=back;c['reciprocal_visible']+=back and vis
    assert c['fixed']==(0 if n%2 else 2*((1<<(n//2))-1))
    assert c['reciprocal']==sum(j for j in range(2,n+1,2) if n%j==0)
    u.writerow([n]+[c[k] for k in 'tested fixed fixed_visible twice reciprocal reciprocal_visible no_switch_fixed'.split()])
    C.update(c)
for fp in [f,t,p]:fp.close()
print(dict(C))
