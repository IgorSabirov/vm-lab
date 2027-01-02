"""External phase diagnostics only. Input: DeepG906/data/increments.npz."""
from pathlib import Path
import csv, hashlib, sys
from itertools import combinations
import numpy as np
from scipy.stats import t as student

src, out = map(Path, sys.argv[1:])
out.mkdir(exist_ok=True, parents=True)
with np.load(src,allow_pickle=False) as data:
    raw=data['increments']
assert raw.shape==(256,4,4,8192) and hashlib.sha256(raw.tobytes()).hexdigest()=='1e85f0b153c915ba371a3f81a01725b6c70a8e87ddc593f141d9886656dd1f55'
R,n,T=1024,16384,8192
d=raw.reshape(R,4,T).astype('i4') # S+, S-, G+, G-
del raw
xs=d[:,1]-d[:,0]
xg=d[:,3]-d[:,2]
laws={'G':xg,'S':xs,'K':xg-xs}
q=student.isf(.005/1024,255)
windows=[(7,252),(259,1020),(1027,8190)]
blocks=[(1,256),(257,1024),(1025,8192)]
def reps(v):
    """Per-ring totals -> full sample, then remove each group of four."""
    g=v.reshape(256,4,*v.shape[1:]).sum(axis=1)
    total=g.sum(axis=0,keepdims=True)
    return np.concatenate([total,total-g])
samples=reps(np.ones(R,dtype='i8'))
def interval(a):
    assert a.shape==(257,) and np.all(np.isfinite(a))
    se=a[1:].std()*np.sqrt(255)
    return a[0],se,a[0]-q*se,a[0]+q*se
def save(name,headers,rows):
    with open(out/(name+'.csv'),'w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(headers.split())
        writer.writerows(rows)

phases=[]
def contrasts(key,law,l,h,p,arr):
    for i,v in enumerate(arr):
        phases.append((key,law,l,h,p,i,'',*interval(v)))
    for i,j in combinations(range(p),2):
        phases.append((key,law,l,h,p,i,j,*interval(arr[i]-arr[j])))

for law,x in laws.items():
    for key,v in [('time_delta',x),('time_B',x.cumsum(axis=-1,dtype='i8'))]:
        overall=reps(v)/(samples[:,None]*n)
        for l,h in windows:
            for p in (2,3,6):
                assert (h-l+1)%p==0
                a=[overall[:,l-1+(i-l)%p:h:p].mean(axis=1) for i in range(p)]
                np.testing.assert_allclose(np.mean(a,axis=0),overall[:,l-1:h].mean(axis=1),atol=1.e-14)
                contrasts(key,law,l,h,p,a)
        del overall
del v

# Before-step length on each ray. Contributions are unconditional.
before=d.cumsum(axis=2,dtype='i4')+n-d
assert before.min()>0
def differences(v):
    s=v[:,1]-v[:,0]
    g=v[:,3]-v[:,2]
    return {'S':s,'G':g,'K':g-s}
for l,h in windows:
    src_steps=d[:,:,l-1:h]
    for p in (2,3):
        residue=before[:,:,l-1:h]%p
        contributions,conditional=[],[]
        for i in range(p):
            valid=(residue==i)
            amount=reps((src_steps*valid).sum(axis=2))
            counts=reps(valid.sum(axis=2))
            contributions.append(differences(amount/(n*samples[:,None]*(h-l+1))))
            conditional.append(differences(amount/(n*counts)))
        for law,x in laws.items():
            a=[v[law] for v in contributions]
            np.testing.assert_allclose(sum(a),reps(x[:,l-1:h].sum(axis=1))/(n*samples*(h-l+1)),atol=1.e-14)
            contrasts('length_contribution',law,l,h,p,a)
            contrasts('length_conditional',law,l,h,p,[v[law] for v in conditional])
del before,valid,residue
save('phases','metric law start end p i minus_j estimate se lo hi',phases)
flips,rings,dyadic=[],[],[]
for law,x in laws.items():
    for l,h in blocks:
        s=np.sign(x[:,l-1:h]).astype('i1').reshape(R,-1,256)
        pos,neg=(s>0).sum(axis=-1),(s<0).sum(axis=-1)
        nz=pos+neg
        exp=2*pos*neg/np.maximum(nz*(nz-1),1)
        for lag in (1,2,3,6):
            product=s[:,:,:-lag]*s[:,:,lag:]
            pairs=(product!=0).sum(axis=-1)
            changes=(product<0).sum(axis=-1)
            available=reps(pairs.sum(axis=1))
            obs=reps(changes.sum(axis=1))/available
            null=reps((exp*pairs).sum(axis=1))/available
            for key,arr in [('observed',obs),('shuffled',null),('excess',obs-null)]:
                flips.append((law,l,h,lag,key,available[0],*interval(arr)))
            if lag==1:
                rings.append((law,l,h,int((changes.sum(axis=1)>0).sum()),int(((pairs-changes).sum(axis=1)>0).sum()),int((x[:,l-1:h].sum(axis=0)>0).sum()),int((x[:,l-1:h].sum(axis=0)<0).sum())))
    for l in [256,512,1024,2048,4096]:
        v=x[:,l:2*l].sum(axis=1)
        dyadic.append((law,l+1,2*l,int((v>0).sum()),int((v<0).sum()),int((v==0).sum()),v.mean()/(n*l),x[:,:2*l].sum()/(n*R)))
save('flips','law start end lag metric valid_pairs estimate se lo hi',flips)
save('rings','law start end rings_with_flip rings_with_repeat ticks_positive_mean ticks_negative_mean',rings)
save('dyadic','law start end positive_rings negative_rings zero_rings delta_mean B_end',dyadic)
assert len(phases)+len(flips)==810
print('intervals',len(phases)+len(flips),'critical',q)
