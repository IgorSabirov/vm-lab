"""Independent prefix-free verification from recorded shocks, including actual execution of the two queues."""
import csv,sys
from pathlib import Path
from collections import Counter
D=Path(sys.argv[1])
def read(f):
    with open(D/(f+'.csv')) as g:yield from csv.DictReader(g)
def vec(s):return list(map(int,s.split()))
S={r['case']:r for r in read('Minputs')}
Q={(r['case'],r['plan']):r for r in read('Mresults')}
Q.update({(r['case'],'r2'):r for r in read('MR') if r['r']=='2'})
def actual(r,plan):
    src=S[r['case']];y=vec(src['y']);order=Q[r['case'],plan]
    T=[]
    for letter,at in [('A',0),('B',4)]:
        dur=vec(src['work'+letter]);err=vec(r['error'+letter]);Y=0;clock=0;ts=[None]*5
        for i in vec(order['order'+letter]):
            clock+=abs(at-i)+abs(Y-y[i])+dur[i]+err[i]
            ts[i]=clock;at=i;Y=y[i]
        T.append(ts)
    return [max(i,j) for i,j in zip(*T)],(T[0][0],T[1][0]),sum(max(0,20-abs(i-j)) for i,j in zip(*T))
cnt=Counter()
for r in read('Mshock'):
    x,a,w=actual(r,'base');y,b,z=actual(r,r['plan'])
    val=[sum(x),sum(y),sum(x)-sum(y),int(any(i>j for i,j in zip(y,x))),int(any(i>j for i,j in zip(b,a))),z-w]
    assert val==[int(r[k]) for k in 'base_total new_total gain any_later critical_later sum_access20_change'.split()]
    cnt[r['plan']]+=1
assert len(cnt)==5 and set(cnt.values())=={10240}
print('M3, direct replays',sum(cnt.values()))
