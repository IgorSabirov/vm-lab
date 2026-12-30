"""Infer a point map from each ensemble slice. No map is passed to the dynamics.
The criterion and the larger tests arose after the colour/geometry search."""
from memory import *
central=(1,4,7,10)
pair=(4,7)
def view(c,ids=central):return flat(c[i] for i in ids)
def apply(p,u):return ''.join(p[int(i)-1]for i in u)
def report():
    inputs={a+b:start(a+b) for a,b in itertools.product('679BDEF',repeat=2)}
    col0={w:split(q)[1]for w,q in inputs.items()}
    hist={(w,int(t['t'])):t['colours']for t in csv.DictReader(open(out/'traces.csv')) for w in [t['centres']]}
    sweep=[];restricted=[];states=[];gatecheck=[];collisions=[]
    # All admissible values of the two changed trits, keeping the other ten fixed.
    sub=[w for w in inputs if all(col0[w][j]==col0['7B'][j] for j in range(12) if j not in pair)]
    assert len({view(col0[w],pair)for w in sub})==9
    for sign in (1,-1):
        Z=inputs.copy()
        first=18 if sign==1 else 22
        spurs={}
        for h in range(1,701):
            before=Z
            Z={w:go(z,sign)for w,z in Z.items()}
            c={w:split(z)[1]for w,z in Z.items()}
            t=sign*h
            if h<=48:assert all(flat(c[w])==hist[w,t]for w in Z)
            # Recover any common output for each symbol. No bijection is imposed.
            possible=[set()for j in range(3)]
            for w in Z:
                for j in central:possible[col0[w][j]-1].add(c[w][j])
            common=flat(next(iter(u))for u in possible) if all(len(u)==1 for u in possible)else ''
            # A separate diagnostic compares to the accumulated phase of always meeting.
            phase=flat(1+(i+t)%3 for i in range(3))
            good=[w for w in Z if view(c[w])==apply(phase,view(col0[w]))]
            matched=[w for w in sub if view(c[w],pair)==apply(phase,view(col0[w],pair))]
            sweep.append(dict(t=t,common=common,images=' '.join(flat(sorted(x))for x in possible),phase=phase,
                  agree4=len(good),agree12=sum(flat(c[w])==apply(phase,flat(col0[w]))for w in Z),
                  distinct4=len({view(c[w])for w in Z}),distinct12=len(set(c.values())),agree_pair9=len(matched)))
            if h<=48 or h in (69,92):
                for w in Z:
                    states.append(dict(t=t,w=w,initial4=view(col0[w]),actual4=view(c[w]),phase4=apply(phase,view(col0[w])),length=len(Z[w])))
            if h==first+1:
                others=('7B','FF')if sign>0 else ('7B','DE')
                spurs={w:gate(before[w],sign,pair)for w in others}
            elif first+1<h<=48:spurs={w:go(q,sign)for w,q in spurs.items()}
            if first<=h<=48:
                for w in sub:
                    restricted.append(dict(t=t,w=w,initial2=view(col0[w],pair),actual2=view(c[w],pair),
                         phase2=apply(phase,view(col0[w],pair)),switched2=view(split(spurs[w])[1],pair) if w in spurs else ''))
            if t==-23:
                for w in Z:
                    g,b=split(before[w])
                    for j in central:
                        free=next(m for m,i,k in before[w]if (i==j if j<6 else k==j-6))
                        hit=bool(free&5) and bool(free&10)
                        contact='312'[b[j]-1];single='213'[b[j]-1]
                        target=phase[col0[w][j]-1]
                        assert str(c[w][j])==target==(contact if hit else single)
                        gatecheck.append(dict(w=w,tag=tags([j]),initial=col0[w][j],at_minus22=b[j],contact=int(hit),
                                              if_contact=contact,if_free=single,actual=c[w][j],needs_free=int(contact!=target)))
            if t==-46:
                dictionary={view(col0[w]):w for w in Z}
                for w in Z:
                    equal=view(hist[w,-23]); k=dictionary.get(equal)
                    if k and view(hist[k,-23])!=view(c[w]):
                        collisions.append(dict(w=w,other=k,same4=equal,w_minus46=view(c[w]),other_minus23=view(hist[k,-23])))
    found=[(r['t'],r['common'])for r in sweep if r['common']]
    print('All common maps',found)
    print('Free needed, rows, ambiguous continuations',sum(a['needs_free']for a in gatecheck),len(gatecheck),len(collisions))
    for sign,first in [(1,18),(-1,22)]:
        print('First 9/9 on pair after matching',next(r['t']for r in sweep if r['agree_pair9']==9 and sign*r['t']>first))
    assert len(collisions)==14 and sum(a['needs_free']for a in gatecheck)==16
    assert (-23,'231') in found
    for path,rr in [('ensemble',sweep),('pair9',restricted),('central',states),('minus23',gatecheck),('collision',collisions)]:save(path,rr)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('remove -O')
    report()
