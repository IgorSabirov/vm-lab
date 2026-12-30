"""No target enters the dynamics. Check the finite survey; then classify the selected tails."""
from permutations3 import *
from aliases import sig
from shake import generate
import json
def csvout(name,fields,items):
 with open(root/(name+'.csv'),'w')as f:
    c=csv.writer(f,lineterminator='\n');c.writerow(fields.split());c.writerows(items)
def read(k):return list(csv.DictReader(open(root/(k+'.csv'))))
def sample(z):
 a,b=map(list,zip(*(verify.decode(m)for m,i,k in z)))
 cc=counts(a),counts(b)
 return cc,tuple((R(c),J(c))for c in cc)
def raw(w,s,T):
 z=dense.parse(w);out=[]
 for t in range(T):
    y,u=dense.step(z,s)
    c,v=sample(z)
    a=marks(y,s);p=[{k:verify.decode(m)[0] for m,k,l in y if k!=None},{l:verify.decode(m)[1]for m,k,l in y if l!=None}]
    md=' '.join(str(i)+str(j)+'='+str(p[0][i])+str(p[1][j])for i,j,x,b in a)
    assert rot(tuple(dense.step(u,-s)[1]))==rot(tuple(z))
    out.append([w,s,t,len(z),weight(cut(z)),*c[0],*c[1],*v[0],*v[1],rot(cut(z)),rot(cut(y)),len(u)-len(z),md])
    z=u
 return out
def census():
 for n in range(1,7):
    pts=set(c for c in itertools.combinations_with_replacement(range(7),3)if sum(c)==n)
    assert len(pts)==len({J(c)for c in pts})
 out=[];census=[]
 for n in range(1,7):
    a=list(map(int,open(root/('pool%d.txt'%n)).read().strip().split(',')))
    assert a[0]==n and a[4]==(4**n-1)**2
    grow=Counter();cyc=Counter();got=Counter()
    for r in read('trial'+str(n)):
        w=r['word'];s=int(r['sign']);m=int(r['mass'])
        t=raw(w,s,257)
        assert all(r1[11:15]==t[-1][11:15]for r1 in t[128:])
        assert int(r['last_change'])==max([j for j in range(1,257)if t[j][11:15]!=t[j-1][11:15]]or [0])
        assert int(r['N0'])==t[128][3] and int(r['N'])==t[256][3]
        assert int(r['changes'])==sum(k[-2]!=0 for k in t[128:256])
        got[s]+=m;z=I.find(w,s,limit=300)
        if 'durations'in z:
            u,v,h=stats(z);assert u[7]==1 and u[9] and all(z1[11:15]==t[-1][11:15] for z1 in t[128:])
            grow[s]+=m;out.append([w,s,m,z['anchor'],z['period_blocks'],z['kappa'],z['delta_L'],t[-1][4]])
        else:
            assert 'bounded_period'in z
            cyc[s]+=m;out.append([w,s,m,0,z['bounded_period'],0,0,t[-1][4]])
    assert (a[9],a[10])==(got[-1],got[1])
    census.append(a+[cyc[-1],cyc[1],grow[-1],grow[1]])
 csvout('survivors','word sign mass anchor block_or_period kappa gain final_weight',out)
 csvout('census','N horizon width classes words flatM flatP varyingM varyingP upM upP upBoth cyclesM cyclesP growM growP',census)
 print('selection totals',list(map(sum,zip(*census)))[3:],flush=True)
def merge():
 tests=read('shocks');assert [list(r.values())for r in tests]==[list(map(str,x))for x in generate()]
 bank={}
 for phase in ['responses','long','deep']:
    for r in read(phase):
        k=r['canon'];assert k not in bank or bank[k]['status']=='open'
        bank[k]=r
 assert all(t['status']=='growth'for t in bank.values())
 result=[];counts=Counter();tally=Counter()
 for v in tests:
    w=v['canon'];s=bank[w];k=s['kappa'];h=v['kind']
    if h=='bit':
        assert not refl(w) and bin(int(v['word'],16)^int(v['base'],16)).count('1')==1
    if h=='move':assert not refl(w)
    good=s['strict_size']=='1'and s['fraction2222']=='1'
    if good:
        assert refl(w) and k=='6'
        x=dense.parse(w)
        for i in range(int(s['anchor'])+2):
            assert weight(cut(x))=='2222'
            _,x=dense.step(x,-1)
    if s['strict_size']=='1' and not good:assert k=='18'
    counts[h,'tested']+=1;counts[h,'sym']+=refl(w);counts[h,'all']+=good
    counts[h,'zero']+=k=='18';counts[h,'active']+=s['strict_size']!='1'
    tally[h,k]+=1
    result.append([*v.values(),int(refl(w)),s['anchor'],s['blocks_or_period'],k,s['gain'],s['strict_size'],s['density_size'],s['fraction2222'],int(good)])
 csvout('faults','tick base kind site value word canon mirror anchor blocks kappa gain RJ supportRJ mass2222 preserved',result)
 csvout('shock_counts','kind preparations mirror stable zero_RJ fluctuating',[[h]+[counts[h,k]for k in ('tested','sym','all','zero','active')]for h in ('bit','move','add','drop')])
 csvout('speed','kind kappa times',[[h,k,v]for (h,k),v in sorted(tally.items())])
 rename=read('rename')
 for r in rename:
    if r['status']=='open':
        assert r['sign']=='-1'
        a=bank[r['canonical']]
        for u,v in zip('status anchor period_or_blocks kappa RJ supportRJ mass2222'.split(),'status anchor blocks_or_period kappa strict_size density_size fraction2222'.split()):r[u]=a[v]
 assert len(rename)==216
 csvout('colours',' '.join(rename[0]),[r.values()for r in rename])
 print('successful continuation:',len(set(v['canon'] for v in tests)),counts,flush=True)
def trace():
 tr=[]
 for w in ['1233','7BC','B7C','3DE','6F9','750','705','814','8140','906834','13','17','53','3','7']:
    for s in [1,-1]:
        tr.extend(raw(w,s,92))
 csvout('trace','word sign t N weight a1 a2 a3 b1 b2 b3 rA jA rB jB full beforeI delta pairs_colours',tr)
 z=dense.parse('1233');a=[]
 for t in range(25+21+27+33+39):
    y,u=dense.step(z,-1)
    if t>=2:assert weight(cut(z))=='2222' and refl(cut(z))
    if t>=25:
        a.append((t,len(z),len(u)-len(z),marks(y,-1)))
    z=u
 for k in range(4):
    t0=25+21*k+3*k*(k-1)
    rows=[r for r in a if t0<=r[0]<t0+21+6*k]
    assert rows[0][1]==17+6*k and sum(i[2]for i in rows)==6
    assert sorted([(i,j)for t,n,g,h in rows for i,j,_,_ in h])==list(itertools.product(range(3),repeat=2))
 assert all(sig(dense.parse(a))==sig(dense.parse('7BC'))for a in ('B7C','3DE','6F9'))
 assert len(set(r['kappa']for r in read('colours') if r['base']=='7BC' and r['sign']=='-1'))>1
def compact():
 z=read('stability')
 assert sum(r['kappa']!='0'for r in z)==148
 for r in z:
    if r['kappa']!='0' and r['RJ']=='1' and r['strictlypositive']=='1':assert r['word']=='1233'and r['sign']=='-1'
 u=repro('1233',-1,25,17,0)
 with open(root/'example.json','w')as f:json.dump(u,f,indent=1)
if __name__=='__main__':
 root=Path(sys.argv[1]);census();merge();trace();compact();print('PASS')
