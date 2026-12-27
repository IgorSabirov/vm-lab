"""Validate the lift with no access to source layers during choice of candidates.
A listing has no named time direction. Test the possible middle frames as well."""
from time_unsupervised import *
def load():
    r=list(csv.DictReader((out/'lifts.csv').open()))
    assert len(r)==2
    def table(d):
        k,=[w for w in r if int(w['sign'])==d]
        word=k['word_000_to_111']
        return {i:int(v) for i,v in enumerate(word) if v!='-'}
    return table(1),table(-1)
def inverse(z,L,m):
    return step(z[::-1],L,m)[::-1]
def infer(a,b,c,t):
    P=set();X=set()
    for p in a|b|c:
        v=t.get(4*(p in a)+2*(p in b)+(p in c))
        if v is None:return
        if v&1:P.add(p)
        if v&2:X.add(p)
    assert not t[0]
    return (frozenset(P),frozenset(X))
def N(z):return z[0]&z[1]
def valid(a,b,c,t,L,m):
    z=infer(a,b,c,t)
    return z and N(z)==b and N(inverse(z,L,m))==a and N(step(z,L,m))==c
def order():
    t,r=load()
    assert set(t)==set(range(8))-{5}
    assert all(r[i]==(v>>1)+(v&1)*2 for i,v in t.items())
    # Prove the reversed labelling also passes every center test by conjugacy.
    results=[];examples={};count=Counter()
    for m,L,d,seq in movies():
        h=Counter()
        for j,frame in enumerate(seq[1:-1],1):
            a,b,c=[e[3]for e in seq[j-1:j+2]]
            z=infer(a,b,c,t);w=infer(a,b,c,r)
            assert w==z[::-1] and w==infer(c,b,a,t)
            assert N(w)==N(z)==b
            past=inverse(z,L,m);fut=step(z,L,m)
            assert (N(past),N(fut))==(a,c)
            assert N(step(w,L,m))==a and N(inverse(w,L,m))==c
            # Compare to unmasked fields only after reconstruction.
            truth=lambda f:(f[1]|f[3],f[2]|f[3])
            assert z==truth(frame) and past==truth(seq[j-1]) and fut==truth(seq[j+1])
            assert z==(a|b,b|c)
            choices={b}
            for other,x,y in [(a,b,c),(c,a,b)]:
                if other not in choices and valid(x,other,y,t,L,m):choices.add(other)
            # Count distinct central maps, not artificial choices of identical records.
            h['frames']+=1;h['symmetric']+=int(a==c);h['equal_layers']+=int(z==w)
            h[len(choices)]+=1
            k=m,len(choices)
            if k not in examples:
                examples[k]=[m,L,d,j-2*L-1,len(choices),*(' '.join(str(p) for p in sorted(u))for u in(a,b,c))]
            # Verify recurrence using ONLY the three past or present N maps.
            # The endpoint is not fed to infer() as a full state.
            for direction,time in [(1,j+1),(-1,j-1)]:
                if time==0 or time==len(seq)-1:continue
                cand=step(infer(a,b,c,t) if direction==1 else infer(c,b,a,t),L,m)
                assert cand==truth(seq[time])[::direction]
                h['causal']+=1
                if 1<=time+direction<len(seq)-1:
                    assert N(step(cand,L,m))==seq[time+direction][3]
                    h['prediction']+=1
        part='fit' if L<=32 else 'holdout'
        count[part,m]+=h['frames']
        results.append([m,L,d,part,*(h[k]for k in ['frames',1,2,3,'symmetric','equal_layers','causal','prediction'])])
    save('orders','mode L input_phase sample centers unique_middle two_middles three_middles same_flanks equal_layers endpoint_from_past next_N',results)
    save('orders_examples','mode L phase t possible_middle_count first middle last',list(examples.values()))
    for p,m in count:
        bad=[r[4:]for r in results if r[0]==m and r[3]==p]
        print(p,m,list(map(sum,zip(*bad))))
    print('all',list(map(sum,zip(*(r[4:] for r in results)))))
if __name__=='__main__':order()
