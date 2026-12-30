"""Independent colour checks. C++ outputs are never used to evolve states."""
from sector import *
from collections import defaultdict
def read(path):
    with (BASE/path).open()as f: return list(csv.DictReader(f))
def check():
    cases=read('data/relax.csv')
    census=read('data/length_pairs.csv')
    assert sum(int(r['n'])for r in census)==531441
    hist=[]
    for radius in range(7):
        def n(p,m):
            return sum(int(r['n'])for r in census if int(r['forward_prefix'])>=p and int(r['reverse_prefix'])>=m)
        hist.append(dict(r=radius,plus=n(radius,0),minus=n(0,radius),both=n(radius,radius)))
    assert [r['both']for r in hist[:4]]==[531441,289,49,35]
    save('threshold',hist)
    print(hist)
    aliases=set();sets={}
    for s in (1,-1):
        sample=[r for r in cases if int(r['sign'])==s]
        assert sum(int(r['n']) for r in sample)==531441
        for e in (0,1):
            count=sum(int(r['n'])for r in sample if int(r['stable'])==e)
            assert count==(35 if e else 531406)
        sets[s]={r['word']for r in read('data/extra.csv')if int(r['sign'])==s and int(r['both'])}
        assert len(sets[s])==sum(int(r['n'])for r in sample if int(r['both']))
    both=sets[1]&sets[-1]
    aliases={w for w in both if sector([int(c,16)for c in w])<0}
    print('two hits at both signs',len(sets[1]),len(sets[-1]),len(both),sorted(aliases))
    assert len(both)==37 and aliases=={'09BD0E76','0E7609BD'}
    for r in read('data/extra.csv'):
        s=int(r['sign']);z=D.parse(r['word']);pre=0
        assert (sector([m for m,*_ in z])==0)==bool(int(r['stable']))
        assert center(z)==r['initial']
        for h in range(1,47):
            z=D.step(z,s)[1]
            if pre==h-1 and len(z)==(6 if h*s%3==2 else 8):pre+=1
            if h==23:assert center(z)==r['mid']
        assert center(z)==r['final'] and pre==int(r['len_prefix'])
        assert int(r['both'])==(r['mid']==shift(r['initial'],23*s) and r['final']==shift(r['initial'],46*s))
    def norm(z):
        a=[(m,-1 if i is None else i,-1 if j is None else j)for m,i,j in z]
        return min(a[h:]+a[:h] for h in range(len(a)))
    examples=[]
    for w in sorted(aliases):
        for s in (1,-1):
            z=x=D.parse(w)
            for j in range(0,93):
                assert (norm(z)==norm(x))==(j%8==0)
                if j<=8 or j%23==0:
                    expected=shift(center(x),s*j)
                    examples.append(dict(word=w,sign=s,t=s*j,mask=''.join('%X'%m for m,a,b in z),length=len(z),initial=center(x),observed=center(z),expected=expected,match=int(expected==center(z))))
                z=D.step(z,s)[1]
    save('period8',examples)
    rows=read('data/rhythm49.csv')
    stats=Counter((int(r['sign']),int(r['excess']),r['first'],r['second']) for r in rows)
    assert len(rows)==98
    p={(r['word'][2]+r['word'][6],r['sign']):r for r in read('periods/periods.csv')}
    loc={(r['centres'],r['sign']):r for r in read('local/trials.csv')if r['d']=='2'}
    for r in rows:
        key=(r['w'],r['sign'])
        assert r['excess']==loc[key]['sensor'] and (p[key]['period_port']=='6')==(r['member']=='1')
        assert (p[key]['period_mask']=='0')==(r['member']=='0')
    old=read('transfer/extended.csv')
    assert all(int(r['both_hits'])==(0 if int(r['exit']) else int(r['words']))for r in old)
    for s in ('1','-1'):
        assert sum(int(r['words'])for r in old if r['sign']==s)==6725593
        assert sum(int(r['both_hits'])for r in old if r['sign']==s)==192401
    print(stats)
if __name__=='__main__':
    if not __debug__:raise RuntimeError()
    check()
