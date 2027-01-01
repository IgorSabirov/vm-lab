from run import *
from itertools import combinations
assert __debug__
def packed(z):
    i=next(i for i,(_,a,b) in enumerate(z) if b==0)
    return z[i:]+z[:i]
def unpack(z,c):
    u=[0,1,4,5]
    return packed([((u[c[a]] if a!=None else 0)+(2*u[c[b]] if b!=None else 0),a,-b-1 if b!=None else None)for a,b in z])
def evaluate(w,s):
    a=packed(dense.parse(w));z=a; x,c=port.word([int(i,16) for i in w])
    first=0;n=0; T=0; lengths=[];cumulative=[]; series=[]
    for t in range(1,257):
        y,b=dense.step(z,s)
        h=y if s>0 else b
        action=sum(m in (3,12) for m,i,j in y)+sum(m in (3,12) for m,i,j in h) if s<0 else sum(m in (3,12) for m,i,j in y)+sum(m in (3,12) for m,i,j in dense.I(y))
        if action and first==0:first=t
        if t<=32:
            if s<0:c=port.colour(x,c,(port.S,port.R));x=port.shift(x,-1)
            x,_,cnt=port.rewrite(x,c,s)
            if s>0:x=port.shift(x,1);c=port.colour(x,c,(port.S,port.C))
            assert unpack(x,c)==packed(b) and sum(cnt)==action
        n+=action
        if not T and packed(b)==a:T=t
        z=b
        if t in (64,128,256):lengths.extend((len(z),n,T))
        if t<=12:series.append([t,''.join('%X'%m for m,i,j in packed(b)),action])
    for _ in range(256):z=dense.step(z,-s)[1]
    assert packed(z)==a
    return first,lengths,series

def mass(c,e):
    return sum((1-2*e/3)**c.count(i)*(e/3)**(len(c)-c.count(i)) for i in '123')/3
def mode(d):
    if 'bounded_period' in d:return 'T'+str(d['bounded_period'])+('A' if sum(d['counts']) else 'S')
    if 'delta_L' in d:return 'k='+d['kappa'] if d['duration_slope'] else 'v='+str(F(d['delta_L'],d['duration0']))
    return '?'
def csvfile(name,header,rows):
    with (out/name).open('w') as g:
        t=csv.writer(g,lineterminator='\n')
        t.writerow(header.split())
        t.writerows(rows)
def main(file):
    all0=json.load(open(file))
    assert len(all0)==3078
    known={(d['word'],int(d['sign'])):d['G'] for d in csv.DictReader((base/'source/main.csv').open())}
    all1={(d['word'],d['sign']):d for d in all0}
    assert len(all1)==3078
    obs=[];freq=[];summary=[];counter=[];short=[];checks=[];certs=[]; controls=[]
    for pattern in patterns:
        for s in (1,-1):
            obs_p=[]
            for w,c in words(pattern):
                d=all1[w,s]
                if 'checked_blocks' in d and (pattern=='906' or len(set(c))==1 or pattern==w):d=identify(w,s,1024)
                if (w,s) in known:
                    assert known[w,s]==d['kappa']
                    checks.append([w,s,known[w,s],d['kappa'],0])
                if len(set(c))==1 or pattern==w or pattern=='906':assert mode(d)!='?'
                if mode(d)!='?':
                    certs.append({k:v for k,v in d.items() if k not in ('contacts','durations')})
                first,ls,series=evaluate(w,s)
                T=ls[-1]
                assert T==d.get('bounded_period',0),(s,w,T,d)
                obs_n=[pattern,s,w,c,first,*ls,mode(d)]
                obs.append(obs_n)
                obs_p.append((w,c,mode(d),first,ls))
                if len(set(c))==1 or pattern==w:
                    controls.append(obs_n)
                    short.extend([[pattern,s,w,c,*r] for r in series])
            print(pattern,s,Counter(x[2] for x in obs_p),flush=True)
            for name,test in [('one_port',lambda x,y:sum(a!=b for a,b in zip(x,y))==1),('permutation',lambda x,y:sorted(x)==sorted(y))]:
                for a,b in combinations(obs_p,2):
                    if test(a[1],b[1]) and a[2]!='?' and b[2]!='?' and bool(a[4][-1])!=bool(b[4][-1]) and (a[3] if a[4][-1] else b[3]):
                        counter.append([pattern,s,name,*a[:3],*b[:3]])
                        break
            for e in map(F,['1','3/4','1/2','1/4','0']):
                weights=[mass(x[1],e) for x in obs_p]
                assert sum(weights)==1
                for i in range(len(obs_p[0][1])):
                    for j in '123':assert sum(p for p,x in zip(weights,obs_p)if x[1][i]==j)==F(1,3)
                f=Counter()
                for p,x in zip(weights,obs_p):f[x[2]]+=p
                for k in sorted(f):freq.append([pattern,s,e,k,f[k]])
                for j,h in enumerate((64,128,256)):
                    a=b=z=L=F(0)
                    for wt,(w,c,m,first,ls) in zip(weights,obs_p):
                        length,N,period=ls[3*j:3*j+3]
                        if period:
                            if N:a+=wt
                            else:b+=wt
                        if 1<first<=h:z+=wt
                        L+=length*wt
                    match=sum(v*v for k,v in f.items() if k!='?') if not f.get('?') else ''
                    summary.append([pattern,s,e,h,a,b,1-a-b,z,L,f.get('?',0),match])
    header='support sign word colors first_action L64 events64 T64 L128 events128 T128 L256 events256 T256 class'
    csvfile('all.csv',header,obs); csvfile('uniform_plus_original.csv',header,controls)
    csvfile('summary.csv','support sign epsilon t active_return silent_return no_return delayed_start mean_L unclassified_infinite class_match_if_complete',summary)
    csvfile('distribution.csv','support sign epsilon class mass',freq)
    csvfile('counterexamples.csv','support sign control word_A colors_A class_A word_B colors_B class_B',counter)
    csvfile('steps.csv','support sign word colors step mask_origin_B0 events',short)
    csvfile('comparison.csv','word sign reference recalculated abs_error',checks)
    json.dump(certs,open(out/'certificates.json','w'),separators=(',',':'))
if __name__=='__main__':
    out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
    main(sys.argv[1])
