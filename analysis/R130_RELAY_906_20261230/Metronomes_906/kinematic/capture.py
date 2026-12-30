"""Finite controls for the five branches permitting permanent delay."""
from verify import Rule,parse,act,product,Counter,DictWriter,sys
keys=['words','with_capture','late','max_post_E','max_lag','zero_net_final']
wr=DictWriter(sys.stdout,fieldnames=['rule','direction']+keys,lineterminator='\n');wr.writeheader()
for r,s in [('F',1),('F',-1),('X',1),('Y',-1),('V',-1)]:
    R=Rule(r,s);c=Counter()
    for n in range(1,4):
        for w in product(range(16),repeat=n):
            z,p,q=parse(w)
            if p*q==0:continue
            c['words']+=1
            locked=set(); after=set();prev={}
            for t in range(30):
                y,e=act(z,s)
                z=R.transform(y)
                holds={ab for ab,v in e.items() if v=='H'}
                assert locked <= holds
                if r=='F' and t:
                    assert all(prev.get(ab)=='m' for ab,v in e.items() if v=='m')
                if r!='F' and t:
                    assert all(prev.get(ab) in ('n','M') for ab,v in e.items() if v=='m')
                if holds:
                    if not locked:
                        c['with_capture']+=1
                        c['late']+=int(t>0)
                        c['max_lag']=max(t,c['max_lag'])
                    crosses={ab for ab,v in e.items() if v in 'noM'}
                    assert not (crosses&after)
                    after.update(crosses)
                    assert len(after)<=(p-1)*(q-1)
                    c['max_post_E']=max(len(after),c['max_post_E'])
                locked=holds;prev=e
            c['zero_net_final']+=int(bool(locked) and len(locked)==sum(v=='m' for v in e.values()))
    wr.writerow(dict(rule=r,direction=s,**{k:c[k] for k in keys}))
