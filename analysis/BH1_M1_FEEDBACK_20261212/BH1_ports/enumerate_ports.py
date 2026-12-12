"""Exact verification of 24-site masks using previously calculated mechanical readouts."""
import csv, json, sys, itertools
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
root = Path(__file__).resolve().parent
out = Path(sys.argv[1])
out.mkdir(parents=True,exist_ok=False)
words = ["111111221212222222112121","111112111121222221222212"]
def read(n):
    with open(root/'inputs'/n) as f:
        return list(csv.DictReader(f))
hist = read('H.csv')
cuts = read('cuts.csv')
s4 = [''.join(s) for s in itertools.product('12',repeat=4)]
sign = {s:(-1)**s.count('2') for s in s4}
def seq(word,i,mask):
    return ''.join(word[(i+j)%24] for j in mask)
def counts(mask):
    return [Counter(seq(w,i,mask) for i in range(24)) for w in words]
def late(key):
    return key=='0001'
channels={}
for mode in ['one_period','final_settled']:
    obs={}
    part=[t for t in cuts if t['readout']==mode]
    assert len(part)==384
    assert len({(t['word'],t['cut'],t['j']) for t in part})==384
    for t in part:
        w=words['AB'.index(t['word'])]
        assert seq(w,int(t['cut']),range(4))==t['input']
        key=(t['input'],int(t['j']))
        assert t['output'] in ('0000','0001')
        assert obs.setdefault(key,t['output'])==t['output']
    assert len(obs)==128
    if mode=='one_period': assert set(obs.values())=={'0000'}
    h={s:sum(int(t['count']) for t in hist if t['readout']==mode and t['input']==s and late(t['output'])) for s in s4}
    for t in hist:
        if t['readout']==mode:
            assert int(t['denominator'])==8
            assert sum(obs[t['input'],j]==t['output'] for j in range(8))==int(t['count'])
    channels[mode]=(h,obs)
for k in (1,2,3):
    assert all(a==b for a,b in map(counts,itertools.combinations(range(24),k)))
h,obs=channels['final_settled']
S=sum(sign[s]*h[s] for s in s4)
assert F(S,8*16)==F(9,64)
masks=[(0,1,2,3),(0,1,2,4),(0,5,6,11),(0,1,6,7)]
dist=Counter()
with open(out/'all.csv','w',newline='') as of:
    wr=csv.writer(of)
    wr.writerow(['offset0','offset1','offset2','offset3','parity_count_multiplier','A_of_192','B_of_192','difference','input_TV'])
    for mask in itertools.combinations(range(24),4):
        a,b=counts(mask)
        c=a['1111']-b['1111']
        assert all(a[s]-b[s]==c*sign[s] for s in s4)
        A,B=[sum(d[s]*h[s] for s in s4) for d in (a,b)]
        assert A-B==c*S
        dist[c]+=1
        wr.writerow([*mask,c,A,B,str(F(A-B,192)),str(F(abs(c),3))])
assert sum(dist.values())==10626 and max(map(abs,dist))==2
assert counts(masks[2])==counts(masks[3])[::-1]
print('Multipliers and mask counts:',sorted(dist.items()))
print('Walsh order 4, late bit:',F(S,8*16))
with open(out/'ports.csv','w',newline='') as of:
    wr=csv.writer(of)
    wr.writerow(['offsets','phase_index','A_late','B_late','per_word','delta'])
    for mask in masks:
        total=[]
        for j in range(8):
            a,b=[sum(late(obs[seq(w,i,mask),j]) for i in range(24)) for w in words]
            wr.writerow([' '.join(map(str,mask)),j,a,b,24,str(F(a-b,24))])
            total.append((a,b))
        A,B=map(sum,zip(*total))
        wr.writerow([' '.join(map(str,mask)),'all',A,B,192,str(F(A-B,192))])
        print(mask,A,B,F(A-B,192))
