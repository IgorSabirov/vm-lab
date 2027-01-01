"""Post-lock checks. Timing and active vs passive identifiability."""
from learner import BASE
import numpy as np
from score import write
from collections import Counter
import json
def full(events):
    lo=0;ans=[];margins=[]
    for n,hi in enumerate(events[0,:7],1):
        block=[]
        for j,c in enumerate(events):
            length=hi-lo
            times=c[(c>lo)&(c<=hi)]
            unrounded=(times-lo)*100/length
            block.append(tuple((np.floor(.5+unrounded)+100*(n-1)).astype(int).tolist()))
            if j==1 and n==6:
                margins.extend((abs(unrounded%1-.5)*length/100*1e6).tolist())
        ans.append(tuple(block))
        lo=hi
    return tuple(ans),margins
def run():
    y=np.load(BASE/'guard/data/near_test_250.npz')
    out=[]
    for a in range(6):
        logs=[];margins=[]
        for events in y['events'][a]:
            q,m=full(events);logs.append(q);margins+=m
        q={'action':a,'distinct_prefixes':[len(set(log[:k] for log in logs)) for k in range(1,8)],
           'A1_6':dict(Counter(str(row[5][1]) for row in logs)),
           'A1_7':dict(Counter(str(row[6][1]) for row in logs)),
           'min_A1_rounding_margin6_us':min(margins)}
        out.append(q)
    assert out[0]['distinct_prefixes']==[1]*6+[2]
    assert out[1]['distinct_prefixes']==[1]*5+[2,2]
    (BASE/'results/phase.json').write_text(json.dumps(out,indent=2))
    t=np.load(BASE/'results/guard_A_test_predictions.npz')
    table=[['n','forecast','currentPv_us','Pv_us','P_us','k7_us','k14_us']]
    for i in range(24):
        table.append([i+1,i+2]+[np.sqrt(np.mean((t[k][:,i]-t['target'][:,i])**2))*1e6 for k in ('currentPv','Pv','P','k7','k14')])
    write('guard_ticks.csv',table)
    # A finite empirical lower bound is zero on this exact sensor too, for a different reason.
    unique=[len(np.unique(t['target'][:,i])) for i in range(24)]
    z=np.load(BASE/'guard/data/old_A_test_250.npz')
    p=np.diff(z['events'][0,:,0,:25],axis=1,prepend=0.)
    assert all(len(np.unique(p[:,i]))==len(p) for i in range(24))
    # No overlap between fit, selection and held-out starting conditions.
    for family in ['A','near','wide']:
        for folder in ['data'] + ([] if family=='A' else ['refined/data']):
            union=np.vstack([np.load(BASE/folder/f'{family}_{s}_250.npz')['x'] for s in ['fit','select','test']])
            assert len(np.unique(union,axis=0))==len(union)
    for family in ['near','wide']:
        S=np.concatenate([np.load(BASE/folder/f'{family}_{s}_250.npz')['x'][:,1] for folder in ['data','refined/data'] for s in ['fit','select','test']])
        assert len(np.unique(S))==len(S)
    print('Held-out inputs unique. All 256 current periods distinct at every position.')
if __name__=='__main__':run()
