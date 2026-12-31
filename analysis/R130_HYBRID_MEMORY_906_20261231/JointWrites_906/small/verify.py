"""Named-port check of a simultaneous two-write counterexample beyond G3."""
from itertools import combinations
from law import I, L, Q, MEET, FREE, locate, word, recolour, canonical, before_I, after_I, names, ZERO

def parse(w):
    count={'A':0,'B':0}
    def tag(a,c):
        if not c: return ZERO
        count[a]+=1
        return (a+str(count[a]), (0,1,0,0,2,3)[c])
    return tuple((tag('A',int(i,16)&5), tag('B',(int(i,16)>>1)&5))for i in w)

def rows(post,s):
    while True:
        t=before_I(post,s)
        u,ops=I(t)
        assert canonical(I(u)[0])==canonical(t)
        total=sum(bool(a[1] and b[1]) for a,b in t)
        split,join=('S2','J2') if s==1 else ('S1','J1')
        E=total+sum((o==join)-(o==split) for o,a,b in ops)
        w=word(t)
        assert E==total-w.count('C' if s==1 else '3')+(w+w[0]).count('84' if s==1 else '12')
        pre=after_I(u,s)
        yield post,t,ops,len(u),E,pre
        post=L(pre,s)
        assert L(post,-s)==pre

def alt(pre,s,tags):
    z=L(pre,s)
    for tag in tags:
        c,p=locate(pre,tag)
        assert p and (c==3)!=(MEET[s][c]==3)
        z=recolour(z,tag,FREE[c])
    return z

def check(w,s,tags):
    pre=parse(w)
    z=L(pre,s)
    if w in ('1C7A9','4F9AE'):
        v=parse('0EEEE')
        # At ordinary whole-step boundaries, use +7 or -3 from same initial word.
        for _ in range(7 if s>0 else 3):
            v=L(Q(I(v)[0],s),s) if s>0 else I(Q(L(v,s),s))[0]
        assert word(v)==(word(z) if s>0 else w)
        print('ordinary preparation 0EEEE',7 if s>0 else -3,'steps ->',word(v))
    y=alt(pre,s,tags)
    print('sign',s,'L',w,'->',word(z),'altered to',word(y),'actors',tags)
    print('writes',[(a,locate(pre,a),locate(z,a)[0],locate(y,a)[0]) for a in tags])
    seen=set()
    contacts={a:[] for a in tags}
    clock=[]
    # Undo the same step from the two possible post-L states.
    assert alt(z,-s,tags)==L(y,-s)
    assert alt(y,-s,tags)==pre
    assert len({j for j,cell in enumerate(pre) for a,c in cell if a in tags})==len(tags)
    kk=lambda a,b:(canonical(a),canonical(b))
    a0=kk(z,y)
    fI=fN=T=joint=None
    for i,(r,h) in enumerate(zip(rows(z,s),rows(y,s))):
        x1,x2,ops,N,e,p=r
        y1,y2,ops2,N2,ee,p2=h
        assert e==ee
        if i and T is None and (canonical(word(x1)),canonical(word(y1)))==(canonical(word(z)),canonical(word(y))):
            T=i
        if i and kk(x1,y1)==a0:
            period=i
            joint=any(x1[j:]+x1[:j]==z and y1[j:]+y1[:j]==y for j in range(len(x1)))
            assert x1==z and y1==y  # exact, no rotation
            break
        clock.append(e)
        if i<10:print(i,word(x2),word(y2),e,N,N2,names(ops) or '-', '|',names(ops2) or '-',word(p),word(p2))
        if fI is None and ops!=ops2:
            fI=i
            print('first difference',i,ops^ops2,'prior contacts',contacts)
        if fI is None:
            for a in tags:
                other=locate(p,a)[1]
                assert other==locate(p2,a)[1]
                if other:contacts[a].append(other)
        if fN is None and N!=N2:fN=i
        seen.add(canonical(word(x1)))
        assert i<10000
    assert fI is not None and fI==fN
    assert canonical(word(y)) not in seen
    assert joint and T==period
    assert len(set(clock))>1
    if w=='0AB91':assert not any(contacts.values())
    print('clock',''.join(map(str,clock)))
    print('returns',T,period,'same tagged rotation',joint,'alternate on same cycle?',canonical(word(y)) in seen)
    eligible=[a for cell in pre for a,c in cell if a and locate(pre,a)[1] and (c==3)!=(MEET[s][c]==3)]
    for a in eligible:
        if a in tags:continue
        for i,(r,h) in enumerate(zip(rows(z,s),rows(alt(pre,s,[a]),s))):
            assert i<500
            if r[4]!=h[4]:
                print('extra eligible single',a,'first dE',i,r[4],h[4]);break
    for k in range(1,len(tags)):
        for t in combinations(tags,k):
            for i,(r,h) in enumerate(zip(rows(z,s),rows(alt(pre,s,t),s))):
                assert i<500
                if r[4]!=h[4]:
                    print('subset',t,'first dE',i,r[4],h[4]);break
    print()
if __name__=='__main__':
    check('1C7A9',1,('A2','B4'))
    check('4F9AE',-1,('A2','B4'))
    check('2BC46',1,('B2','A2','A4'))
    check('86F1D',-1,('B2','A2','A4'))
    check('0AD74',1,('B2','A2'))
    check('0AB91',-1,('B2','A2'))
