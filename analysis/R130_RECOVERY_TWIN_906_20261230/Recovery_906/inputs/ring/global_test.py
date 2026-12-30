from run import *
assert __debug__
def ret(w,s):
    p,z=D.start(w,s);initial=z
    changes=0;t=0
    while t<256:
        dt,z,c=D.tick(z,p,s)
        t+=dt
        changes+=sum(c)
        if t<=256 and z==initial:return t,('A' if changes else 'S')
    return 0,'N'

def verify_marginals(B):
    for i in range(6):
        assert len({c[:i]+c[i+1:]for c,y in B})==len(B)==243

def evaluate(path):
    aux={(d['word'],int(d['sign'])):(int(d['T256']), ('A' if d['events256']!='0' else 'S') if int(d['T256']) else 'N') for d in csv.DictReader((path/'all.csv').open())}
    with (path/'global.csv').open('w') as f:
        tab=csv.writer(f,lineterminator='\n')
        tab.writerow('support sign pattern epsilon active silent no_return p_active p_silent p_no_return'.split())
        for pat,s in itertools.product(patterns[1:],(1,-1)):
            results=[]
            for w,c in words(pat):
                t,y=ret(w,s)
                assert (t,y)==aux[w,s]
                results.append((tuple(map(int,c)),y))
            U=Counter(y for c,y in results)
            assert sum(U.values())==729
            q=[]
            for signs in itertools.product((1,-1),repeat=6):
                if signs[0]!=1 or sum(signs)%3:continue
                B=[(c,y)for c,y in results if sum(x*t for x,t in zip(c,signs))%3==0]
                verify_marginals(B)
                S=Counter(y for c,y in B)
                sig=''.join('p' if x>0 else 'm' for x in signs)
                for e in map(F,['1','3/4','1/2','1/4','0']):
                    a=(1-e)**6
                    mass=[a*S[j]/243+(1-a)*U[j]/729 for j in 'ASN']
                    assert sum(mass)==1
                    tab.writerow([pat,s,sig,e,*(S[j] for j in 'ASN'),*mass])
                if sig in ['pppppp','pmpmpm']:q.append(S['A'])
            print(pat,s,U,q,flush=True)
            assert (U['A'],q)==((34,[16,10]) if pat=='7BC' else (29,[14,9]))
if __name__=='__main__':evaluate(Path(sys.argv[1]))
