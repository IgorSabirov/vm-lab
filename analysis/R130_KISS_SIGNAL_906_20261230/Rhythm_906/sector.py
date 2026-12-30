"""Pure, clock-free recognition from one oriented cyclic word. No call to G in sector()."""
import csv,itertools,sys
from pathlib import Path
from collections import Counter
BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE/'source'))
import dense as D
D.law="G"
def unpack(m):return ((m&1)+((m>>1)&2),((m>>1)&1)+((m>>2)&2))
def sector(mask):
    # Three possible phases up to arbitrary displacement. A test reads only one snapshot.
    if not mask:return -1
    colours=[unpack(m)for m in mask]
    for phi,(header,width)in enumerate([((0,0),4),((2,0),4),((1,1),3)]):
        if len(mask)%width or header not in colours:continue
        i=colours.index(header)
        z=colours[i:]+colours[:i];U=set();V=set()
        for j in range(0,len(mask),width):
            x=z[j:j+width]
            if x[0]!=header:break
            if phi==0:
                if x[1]!=(1,2)or x[3]!=(2,1):break
                a,b=x[2]
            elif phi==1:
                if x[1][1]!=3 or x[2][0]!=3 or x[3]!=(0,2):break
                a,b=x[1][0],x[2][1]
            else:
                if x[1][0]!=3 or x[2][1]!=3:break
                a,b=x[2][0],x[1][1]
            if not a or not b:break
            U.add(1+(a-1-phi)%3);V.add(1+(b-1-phi)%3)
        else:
            if not (U&V&{1,2}):return phi
    return -1
def start(w):return D.parse(''.join('09'+c+'6'for c in w))
def center(z):
    a={};b={}
    for m,j,k in z:
        u,v=unpack(m)
        if j is not None and j%3==1:a[j]=u
        if k is not None and k%3==1:b[k]=v
    return ''.join(str(q[i])for q in (a,b)for i in sorted(q))
def shift(c,t):return ''.join(str(1+(int(u)-1+t)%3) for u in c)
def save(name,rows):
    with (BASE/'data'/(name+'.csv')).open('w') as f:
        wr=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n')
        wr.writeheader();wr.writerows(rows)
def test():
    rec=[];counts=[];limits=[]
    for d in (1,2,3,4):
        n=ro=st=0
        for cols in itertools.product('679BDEF',repeat=d):
            w=''.join(cols)
            x=start(w);a=center(x);length=len(x)
            member=sector([m for m,i,j in x])>=0;st+=member
            for s in [1,-1]:
                z=x;lengths=[];bad=[];eqs={};atoms=[];defects=[]
                for h in range(47):
                    t=s*h
                    m=[v[0]for v in z]
                    ans=t%3 if member else -1
                    assert sector(m)==ans
                    if d<=2:
                        for j in range(len(z)):
                            assert sector(m[j:]+m[:j])==ans
                            ro+=1
                    n+=1
                    lengths.append(len(z));c=center(z)
                    if h in (23,46):eqs[h]=c
                    if h>23 and c!=shift(a,t):bad.append(t)
                    if h>23 and c!=shift(previous,s):
                        defects.append(str(t))
                    if d==2 and h in (3,4):
                        before=z if s>0 else D.step(previous_z,s)[0]
                        if s==1 and h==4:before=previous_z
                        if h==(4 if s>0 else 3):
                            atoms=[format(v,'X')for v,_,_ in before if v in (3,12)]
                    previous_z=z;previous=c
                    z=D.step(z,s)[1]
                if d==2:
                    excess=lengths[4 if s>0 else 3]-length
                    first=eqs[23]==shift(a,23*s);second=eqs[46]==shift(eqs[23],23*s)
                    assert (not excess)==member==(first and second) and excess==len(atoms)
                    rec.append(dict(w=w,sign=s,lengths=' '.join(map(str,lengths[:5])),excess=excess,atom=' '.join(atoms)or '-',
                                    member=int(member),original=a,at23=eqs[23],at46=eqs[46],first=int(first),second=int(second),
                                    first_phase_miss_after23=bad[0]if bad else '',mismatch_times=' '.join(map(str,bad)),bad_steps=' '.join(defects)))
        counts.append(dict(d=d,words=7**d,in_sector=st,frames=n,rotated_frames=ro))
    for s in (1,-1):
        for d in (9,12,14,15,16,17,31,32,33,50,64):
            for k in sorted({1,d-1,d//2}):
                # b_0=1, a_k=1 and all remaining colour ports 3.
                w='7'+'F'*(k-1)+'B'+'F'*(d-k-1)
                z=start(w);c0=center(z);exit_step=0
                for j in range(1,3*d+1):
                    z=D.step(z,s)[1]
                    if not exit_step and len(z)>4*d:exit_step=s*j
                    assert sector([p for p,i,l in z])==-1
                    if j==23:one=center(z)==shift(c0,s*j)
                    if j==46:two=center(z)==shift(c0,s*j)
                assert exit_step==s*3*((s*k)%d)+(s==1)
                if 3*d>=46:limits.append(dict(d=d,k=k,sign=s,exit=exit_step,first=int(one),both=int(one and two),word=w))
    save('sector',counts);save('rhythm49',rec);save('delay',limits)
    print(counts)
    print(Counter((r['sign'],r['excess'],r['first'],r['second'])for r in rec))
    print('first misses',Counter(r['first_phase_miss_after23']for r in rec if r['sign']==-1))
    print('delayed d=32',[q for q in limits if q['d']==32 and q['k']==16])
if __name__=='__main__':
    if not __debug__:raise RuntimeError('remove -O')
    test()
