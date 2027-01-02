"""Reconstruct the masks and amplitude recurrence using only the two input tables and CSV."""
from pathlib import Path
import math,csv,gzip,collections,cmath,json
from functools import lru_cache
root=Path(__file__).resolve().parent
def read(p):
    with open(root/p) as f:return list(csv.DictReader(f))
cases=read('JointWrites_906/synch/witness_pair.csv')
targets=read('build/projection.csv')
assert len(cases)==len(targets)==9972
n=0;first=0;summary=[collections.Counter(),collections.Counter()];aerr=0.
rot=cmath.exp(1j)
with gzip.open(root/'build/raw.csv.gz','rt') as stream:
    records=csv.DictReader(stream)
    for i,(r,t) in enumerate(zip(cases,targets,strict=True),1):
        # Build explicit sets of physical identities in each window.
        count=collections.Counter();names=[]
        for c in r['start']:
            if c=='0':names.append(None);continue
            u={'5':'A','A':'B'}[c];count[u]+=1;names.append(u+str(count[u]))
        assert count=={'A':6,'B':4}
        groups=[set((names*2)[j:j+4]) for j in range(24)]
        @lru_cache(None)
        def mask(commands):
            ops=commands.split() if commands!='-' else []
            sp=set();allops=set();nS=0
            for op in ops:
                typ,a,b=op.split('/')
                assert a in names and b in names
                allops.update([a,b])
                if typ in ('S1','S2'):sp.update([a,b]);nS+=1
                else: assert typ in ('J1','J2')
            def encode(v):return sum(2**j for j,c in enumerate(groups) if c&v)
            return encode(sp),encode(allops),nS,len(ops)-nS
        x=[0j,0j];size=[24,24];seen=[0,0];early=[0,0];detect=[None,None]
        firstI=firstW=None;last=int(r['l'])
        for k in range(last+72):
            rows=[next(records),next(records)];n+=2
            assert rows[0]['E']==rows[1]['E']
            if firstI is None and rows[0]['I']!=rows[1]['I']:firstI=k
            if firstW is None and rows[0]['W_A1']!=rows[1]['W_A1']:firstW=k
            for h,z in enumerate(rows):
                assert int(z['id'])==i and int(z['k'])==k and z['branch']==('00','11')[h]
                sm,tm,S,J=mask(z['I'])
                assert (sm,tm,S,J)==(int(z['split_cuts'],16),int(z['trigger_cuts'],16),int(z['S']),int(z['J']))
                assert int(z['N_before'])==size[h] and int(z['d'])==J-S
                size[h]+=S-J
                assert int(z['N_after'])==size[h] and int(z['W_A1'])==int(z['active_A_mask'])%2
                assert abs(x[h]-complex(float(z['alpha_before_re']),float(z['alpha_before_im'])))<1e-10
                x[h]=(x[h]+(J-S)/2)*rot-(J-S)/2
                aerr=max(aerr,abs(x[h]-complex(float(z['alpha_re']),float(z['alpha_im']))))
                assert aerr<1e-10
            for h,col in enumerate(('split_cuts','trigger_cuts')):
                diff=int(rows[0][col],16)^int(rows[1][col],16)
                if diff and detect[h] is None:detect[h]=k
                if 1<=k<=8:early[h]|=diff
                if k>=last:seen[h]|=diff
        assert firstI==int(t['first_I']) and firstW==(int(t['first_W']) if t['first_W'] else None)
        assert [early[1].bit_count(),seen[1].bit_count()]==[int(t['early_cuts']),int(t['cuts72'])]
        for h in (0,1):
            summary[h][('changed' if firstW is not None else 'equal',int(bool(early[h])),int(bool(seen[h])),int(detect[h]==firstI))]+=1
    assert next(records,None) is None
for h,name in enumerate(('gates_split','gates')):
    table=read('results/'+name+'.csv')
    assert summary[h]=={(r['W_A1'],int(r['differs_in_steps_2_9']),int(r['differs_in_72']),int(r['same_first_time'])):int(r['count']) for r in table}
assert n==2241660
print('CSV replay',n,'maximum amplitude error',aerr)
