"""Independent full-torus verification of wide.cpp. Recheck representatives and both time signs."""
from time_unsupervised import *
from shuffle import infer, valid, inverse
from math import comb
sys.path.insert(0,str(base/'code'))
import vtorus as V
L=32
def ij(x,y):return (y+13)*L+x+13
def digit(z,i):return int(i in z[0])+2*int(i in z[1])
def rd(z):return frozenset(z[0]&z[1])
def sample(grid,u,v):
    C=grid.replace('u',str(u)).replace('v',str(v))
    return tuple(frozenset(ij(i%4,i//4)for i,c in enumerate(C)if int(c)&b)for b in (1,2))
def trace(z,s,m,T):
    a=V.toboard([(i%L,i//L,digit(z,i))for i in z[0]|z[1]],L)
    q=[z]
    for t in range(T):
        b=V.step(a,s,L,m)
        assert V.step(b,-s,L,m)==a
        z=step(z[::s],L,m)[::s]
        assert V.coloured(b)==frozenset((i%L,i//L,digit(z,i))for i in z[0]|z[1])
        q.append(z);a=b
    return q
def signal(q,i,s):
    old,new=q[-2][::s],q[-1][::s]
    a,d=[sum(j in old[1]for j in b) for b in [neighbors(L,i)[:4],neighbors(L,i)[4:]]]
    return a,d,int((i in old[0])^(i in new[1]))
def change(z,i,c):
    return tuple((s-{i})|({i}if c&b else set())for s,b in zip(z,(1,2)))
def digits(row):return ''.join(str(k)for k in row)
def load():
    rows=list(csv.DictReader((out.parent/'time/lifts.csv').open()))
    return {int(r['sign']):{i:int(d)for i,d in enumerate(r['word_000_to_111'])if d!='-'}for r in rows}
def run():
    tables=load()
    rows=[];charts=[];total=[];proof=[];stills=[]
    uid=0;trials=0
    for tag,m in it.product(('rect','sq'),(1,2)):
        orig=out.parent/'larger'
        stats=list(csv.DictReader((orig/(tag+'_stat'+str(m)+'.csv')).open()))
        samples=list(csv.DictReader((orig/(tag+str(m)+'.csv')).open()))
        n,a=(12,12)if tag=='rect'else(16,7)
        contexts=comb(n,2)*sum(comb(n-2,w)*2**w for w in range(a-1))
        assert all(int(o['contexts'])==contexts for o in stats)
        bytime=Counter()
        for r in samples:bytime[int(r['t'])]+=int(r['orbit'])
        assert [bytime[t]for t in range(1,7)]==[int(r['strict'])for r in stats]
        total.append([tag,m,contexts,len(samples),sum(bytime.values()),len({r['grid'] for r in samples}),sum({r['grid']:int(r['orbit'])for r in samples}.values())])
        for r in samples:
            uid+=1
            grid=r['grid'];s0=int(r['t']);lag=int(r['delay']);j=s0+lag
            M=ij(int(r['mx']),int(r['my']));R=ij(int(r['rx']),int(r['ry']))
            assert R!=M
            for direction in (1,-1):
                native=grid if direction==1 else grid.translate(str.maketrans('12','21'))
                rank=Counter();maskset=set();word=[];effects=[];positions=[];observations=[]
                for u,v in it.product((1,2),repeat=2):
                    start=sample(native,u,v)
                    assert not rd(start)
                    q=trace(start,direction,m,j)
                    z=q[s0];c=digit(z,M)
                    expected=int(r['states'][2*(u-1)+v-1 if direction==1 else 2*(2-u)+2-v])
                    assert c== (expected if direction==1 or expected==3 else 3-expected)
                    maskset.add(c);a,d,f=signal(q,R,direction)
                    word.append(c);effects.append(f)
                    ctrl=[signal(trace(change(z,M,h),direction,m,lag),R,direction)[2]for h in range(4)]
                    assert ctrl==[1-int(r['on3'])]*3+[int(r['on3'])] and ctrl[c]==f
                    assert f==int(1<=a<=m and not d)
                    # Does the old decoder recover the actual local distinction? No fitting to these fields.
                    U,B,W=[rd(o)for o in q[s0-1:s0+2]]
                    estimate=infer(U,B,W,tables[direction])
                    nt=digits([int(M in e) for e in (U,B,W)])
                    good=digit(estimate,M)==c
                    eq=estimate==z
                    choices=set()
                    for l,b,h in ((U,B,W),(U,W,B),(B,U,W)):
                        if valid(l,b,h,tables[1],L,m):choices.add(b)
                    localorder=int(B in choices and len(choices)==1)
                    rank.update(dict(middle_local=int(good),middle_full=int(eq),ordered=localorder,blank=int(all(not digit(o,R)for o in q[:-1]))))
                    # Swap with every alternate cell of a different nonzero type. Does any
                    # actual exchange preserve per-colour composition and total support, yet flip f?
                    found=0;bid=-1
                    for i in sorted(z[0]|z[1]):
                        h=digit(z,i)
                        if h==c or (h==3)==(c==3):continue
                        alt=change(change(z,M,h),i,c)
                        assert (alt[0]|alt[1])==(z[0]|z[1])
                        q1=[alt]
                        for _ in range(lag):q1.append(step(q1[-1][::direction],L,m)[::direction])
                        if signal(q1,R,direction)[2]!=f:
                            assert trace(alt,direction,m,lag)==q1
                            bid=i;found=1;break
                    rank['swap']+=found;trials+=1
                    rows.append([uid,tag,m,direction,native,s0,lag,u,v,c,nt,int(good),int(eq),localorder,a,d,f,digits(ctrl),digits(digit(o,R)for o in q),bid%L-13 if found else '',bid//L-13 if found else ''])
                    for l,o in enumerate(q):
                        stills.append([uid,direction,u,v,l,' '.join('%d.%d.%d'%(i%L-13,i//L-13,digit(o,i))for i in sorted(o[0]|o[1]))])
                assert maskset=={1,2,3} and digits(effects)in ('1001','0110')
                charts.append([uid,tag,m,direction,native,s0,lag,r['mx'],r['my'],r['rx'],r['ry'],digits(word),digits(effects),*(rank[k]for k in ('middle_local','middle_full','ordered','blank','swap'))])
    save('summary','series mode contexts representatives strict_weight distinct_grids distinct_grid_weight',total)
    save('trace','id series mode sign grid t delay u v mediator local_triple local_ok full_ok certify_middle axes diag flip controls response_path swap_x swap_y',rows)
    save('verified','id series mode sign grid t delay mx my rx ry med_colors native_flips local_correct full_correct ordered_and_correct blank_receiver swap_sensitive',charts)
    save('fields','id sign u v step sites_x_y_color',stills)
    print('representatives',uid,'natural',trials,'clamps',4*trials,'summary',total)
    for m in (1,2):
        print('local successes',m,[r[0]for r in charts if r[2:4]==[m,1] and r[-5]==4])
if __name__=='__main__':run()
