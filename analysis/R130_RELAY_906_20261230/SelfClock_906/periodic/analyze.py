from collections import Counter,defaultdict
from itertools import combinations
import csv,sys,math
from pathlib import Path
import dense
dense.law='G'
def rot(z):return min(z[i:]+z[:i]for i in range(len(z)))
def mir(z):return tuple((m>>1&5)|(m<<1&10) for m in z[::-1])
def tags(z):
    return rot(tuple((m,a if a!=None else 9,b if b!=None else 9)for m,a,b in z))
def geo(z):
    return rot(tuple((a if a!=None else 9,b if b!=None else 9)for m,a,b in z))
def state(z):
    return tuple(c for j in range(2)for _,c in sorted((x[j+1],(x[0]>>j&1)+(x[0]>>(j+1)&2))for x in z if x[j+1]!=None))
def nprod(z):return math.prod(n**n for n in Counter(z).values())
def O(z):
    a,b=zip(*[(m&5,m&10)for m,i,j in z]);n=len(z)
    x=nprod(a)*nprod(b)
    def frac(v):g=math.gcd(v,x);return (v//g,x//g)
    return tuple(frac(nprod(zip(b,a[d:]+a[:d])))for d in range(n))
def key(z,s):
    E=[];act=[];T=[];ec=[]
    cols=state(z)
    for i,(m,a,b)in enumerate(z):
        u,c,d=z[(i+1)%len(z)]
        if a!=None and b!=None:
            T.append((a,b))
            if m!=(12 if s>0 else 3):E.append((a,b))
            if m in (3,12):act.append((a,b,'+' if m==3 else 'C'))
        if (m,u)==(1,2):
            act.append((a,d,'-'))
            if s<0:E.append((a,d))
        if (m,u)==(8,4):
            act.append((c,b,'M'))
            if s>0:E.append((c,b))
    return tuple(sorted(E)),tuple(sorted(T)),tuple(sorted(act))
def trace(w,P):
    z=dense.parse(w);first=tags(z)
    r=defaultdict(list);active=set();masks=[]
    for t in range(P):
        y,v=dense.step(z,1)
        E,T,A=key(y,1)
        u,x=dense.step(v,-1)
        em,tm,am=key(u,-1)
        assert (E,tags(z))==(em,tags(x))
        assert set(A)=={(a,b,{'+':'-','-':'+','M':'C','C':'M'}[c])for a,b,c in am}
        for a,b,c in A:active.update((a,b+3))
        c=state(z)
        f=tuple(m for m,i,j in z);masks.append(f)
        for name,value in dict(E=E,T=T,Q=tm,A=A,N=len(z),O=O(z),G=geo(z),
            K=tuple((i,j)for i,j in E if c[i]==c[j+3]==3),
            C=c).items():r[name].append(value)
        z=v
        assert (tags(z)==first)==(t+1==P)
    r={k:tuple(v)for k,v in r.items()}
    r.update(Rot=rot(masks[0]),Mir=min(rot(masks[0]),rot(mir(masks[0]))),Time=min(map(rot,masks)),Both=min(rot(x)for m in masks for x in [m,mir(m)]),active=tuple(sorted(active)))
    return r
modes={'E':'E','EN':'EN','ET':'ETQ','Eaction':'EA','Egeo':'EG','EO':'EO','ETO':'ETQO'}
targets=['Rot','Mir','Time','Both']
def main(d):
 rows=list(csv.DictReader(open(d/'ambiguous.csv')))
 assert sum(int(r['size'])for r in rows)==5430
 stats=Counter();pairs=Counter();kinds=Counter();details=[];classes=[];agg=Counter()
 for nr,row in enumerate(rows):
    w=row['words'].split();P,=set(map(int,row['periods'].split()))
    t={a:trace(a,P)for a in w}
    assert len({r['E']for r in t.values()})==1
    for a,b in combinations(w,2):
        r,s=t[a],t[b]
        eq=lambda k:r[k]==s[k]
        assert all(r['C'][i]!=s['C'][i]for i in range(P))
        assert (eq('T')and eq('Q'))==eq('A')==eq('G')
        diff={i for i,(x,y)in enumerate(zip(r['C'][0],s['C'][0]))if x!=y}
        if eq('A'):
            assert r['active']==s['active'] and not diff.intersection(r['active'])
            assert all(diff=={j for j in range(6)if x[j]!=y[j]}for x,y in zip(r['C'],s['C']))
        h=sum(map(len,r['A']));k=sum(map(len,s['A']))
        dr=any(i in diff for i in r['active']);ds=any(i in diff for i in s['active'])
        key=(eq('A'),eq('O'),bool(h+k),dr or ds,eq('K'),eq('Both'))
        kinds[key]+=1
        details.append([nr,a,b,P,h,k,''.join(map(str,sorted(diff))),int(dr),int(ds),*(int(eq(y))for y in ['A','O','K']+targets)])
        for m,keys in modes.items():pairs[m]+=int(all(map(eq,keys)))
    for mode,keys in modes.items():
       groups=defaultdict(list)
       for a in w:groups[tuple(t[a][k]for k in keys)].append(a)
       for u in groups.values():
           if len(u)==1:continue
           m=mode
           stats[m,'multi']+=1;stats[m,'amb']+=len(u);stats[m,'multi'+str(len(u))]+=1
           vals=[int(len({t[a][k]for a in u})>1)for k in targets]
           for k,f in zip(targets,vals):stats[m,k]+=f*len(u)
           alive=int(any(t[a]['active']for a in u));stats[m,'active']+=alive*len(u)
           every=int(all(t[a]['active']for a in u));stats[m,'allactive']+=every*len(u)
           if mode in ('E','ET','EO','ETO'):classes.append([nr,mode,P,len(u),' '.join(u),alive,every,*vals])
    for a in w:
        x=t[a]
        agg[len(a),P,sum(map(len,x['A'])),len(x['active']),sum(map(len,x['K']))]+=1
 def table(n,h,v):
    with (d/(n+'.csv')).open('w')as f:
      out=csv.writer(f,lineterminator='\n');out.writerow(h.split());out.writerows(v)
 table('pairs','family a b period acts_a acts_b different_carriers active_diff_a active_diff_b same_acts same_O same_33 same_Rot same_Mir same_Time same_Both',details)
 table('classes','family mode period size members any_active each_active several_Rot several_Mir several_Time several_Both',classes)
 table('counts','N period acts involved_carriers hits_33 starts',[( *a,k)for a,k in sorted(agg.items())])
 cols=['multi','amb','multi2','multi3','multi4','multi6','active','allactive']+targets
 table('summary','mode pairs '+' '.join(cols), [[m,pairs[m],*(stats[m,k]for k in cols)]for m in modes])
 print('kinds',kinds)
 print('aggregate',agg)
 print((d/'summary.csv').read_text())
if __name__=='__main__':main(Path(sys.argv[1]))
