"""Signed classical controls for 24-carrier words; run python -B full_ring.py.

dense.py is unmodified Roles_906/src/dense.py. The two local lists use that
branch's src/aliases.py:marks and src/confirm.py:dense_data conventions.
For both signs preI denotes the actual input of I in the direction taken.
D = sign * (next length - current length) is in chronological orientation.
E counts passages, including the hidden ones, T counts co-location.
Y sums all high-A/low-B products at preI. The cut-specific flag monitors any
split or merge touching at least one of the four carriers originally at
cut,cut+1,cut+2,cut+3 mod 24. Mask bit k corresponds to carrier k in that
tetramer (0 <= k < 4). Carrier names persist across the entire trajectory.
Geometric flags ignore the sign of local length changes.
"""
import csv
from pathlib import Path
from collections import defaultdict
import dense
from arrighi_open_escape import WORDS

def events(z,s):
    hits=set()
    work=[]
    for (m,a,b),(t,c,d) in zip(z,z[1:]+z[:1]):
        if a is not None and b is not None and m!=(12 if s==1 else 3):
            hits.add((a,b))
        if m in (3,12):
            work.append((a,b,'3' if m==3 else 'C'))
        if (m,t)==(1,2):
            work.append((a,d,'12'))
            if s<0: hits.add((a,d))
        if (m,t)==(8,4):
            work.append((c,b,'84'))
            if s>0: hits.add((c,b))
    assert len({a for a,b,op in work})==len({b for a,b,op in work})==len(work)
    return hits,work

def canonical(z):
    i=next(k for k,(_,a,b) in enumerate(z) if a==0)
    return z[i:]+z[:i]

def path(w,s,law,n):
    dense.law=law
    z=dense.parse(w)
    start=canonical(z)
    for step in range(1,n+1):
        pre,v=dense.step(z,s)
        assert canonical(dense.step(v,-s)[1])==canonical(z)
        hits,work=events(pre,s)
        d=len(v)-len(z)
        assert d==sum(1 if len(op)==1 else -1 for a,b,op in work)
        yield step,pre,v,d*s,hits,work
        z=v
    for _ in range(n):
        z=dense.step(z,-s)[1]
    assert canonical(z)==start

def flags(work,ids):
    active={(p,i)for a,b,op in work for p,i in enumerate((a,b))}
    assert len(active)==2*len(work)
    return sum(1<<j for j,x in enumerate(ids)if x in active)

def name_list(w):
    return [(0,a) if a is not None else (1,b) for m,a,b in dense.parse(w)]

def ring_rows():
    for name,w in WORDS.items():
        for s in (1,-1):
            for law in ('G','S','F'):
                whole=list(path(w,s,law,24))
                labels=name_list(w)
                for i in range(24):
                    cut=w[i:]+w[:i]
                    ids=(labels[i:]+labels[:i])[:4]
                    # Freshly renamed rotated ring; independently check cut covariance.
                    alt=list(path(cut,s,law,24))
                    for old,new in zip(whole,alt):
                        t,pre,v,d,hits,work=old
                        mask=flags(work,ids)
                        assert mask==flags(new[5],name_list(cut)[:4])
                        assert (t,len(v),d,len(hits))==(new[0],len(new[2]),new[3],len(new[4]))
                        co=sum(a is not None and b is not None for m,a,b in pre)
                        y=sum((m&6)==6 for m,a,b in pre)
                        yield dict(word=name,sign=s,cut=i,step=t,law=law,flag=int(mask!=0),
                                   letters=cut[:4],length=len(v),D=d,T=co,E=len(hits),Y=y,
                                   active_count=mask.bit_count(),active_mask=mask,
                                   E02=int((0,2) in new[4]),
                                   Y2=int(any(a==2 and (m&6)==6 for m,a,b in new[1])),
                                   splits=sum(len(op)==1 for a,b,op in work),
                                   merges=sum(len(op)==2 for a,b,op in work))

def roles_rows():
    histories=[]
    for x,w in zip((1,3,5),('41020000884','40010200884','40000102884')):
        # Recover role labels from the reverse block's work only.
        back=list(path(w,-1,'G',13))
        tasks=defaultdict(list)
        for t,pre,v,d,hits,work in back:
            for a,b,op in work: tasks[(a,b)].append((t-1,op))
        assert len(tasks)==3
        (am,bm),=[pair for pair,tasks0 in tasks.items()if tasks0==[(8,'12')]]
        (av,bv),=[pair for pair,tasks0 in tasks.items()if tasks0==[(1,'3'),(2,'C')]]
        (au,bu),=[pair for pair,tasks0 in tasks.items()if tasks0==[(10,'C')]]
        assert len({am,av,au})==len({bm,bv,bu})==3
        for s,rows in ((-1,back),(1,list(path(w,1,'G',13)))):
            hist=[]
            for t,pre,v,d,hits,work in rows:
                q=t-1
                mv=int((am,bv) in hits)
                vm=int((av,bm) in hits)
                y=int(any(a==au and m&6==6 for m,a,b in pre))
                count6=sum(m==6 for m,a,b in pre)
                if s<0:
                    assert int(q==x+2)==mv==count6
                    assert vm==int(q==8-x)
                    assert sum(a==am for a,b in hits)==int(d==1)+mv+y
                    hist.append((d,y))
                yield dict(word=w,sign=s,step=t,q=q,x=x,y=6-x,length=len(v),D=d,Y_U=y,
                           E_MV=mv,E_VM=vm,count6=count6,A_M=am,B_M=bm,A_V=av,B_V=bv,
                           A_U=au,B_U=bu,preI=''.join(format(m,'X')for m,a,b in pre),
                           operation=' '.join(op for a,b,op in work))
            if s<0: histories.append(hist)
    assert histories[0]==histories[1]==histories[2]

def write(path,rows):
    with open(path,'w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(path,len(rows))

def main():
    Path('out').mkdir(exist_ok=True)
    ring=list(ring_rows())
    roles=list(roles_rows())
    assert len(ring)==2*2*3*24*24 and len(roles)==3*2*13
    write('out/full_ring.csv',ring)
    write('out/roles.csv',roles)
    print('Reverse E_MV q=',[r['q'] for r in roles if r['sign']==-1 and r['E_MV']])
    for name in WORDS:
        for s in (1,-1):
            bylaw={law:[r for r in ring if r['word']==name and r['sign']==s and r['law']==law]
                   for law in ('G','S','F')}
            print(name,s,'flags G XOR S within 8, 24 steps:',
                  [sum(a['flag']^b['flag']for a,b in zip(bylaw['G'],bylaw['S'])if a['step']<=n)
                   for n in (8,24)])

if __name__=='__main__':
    main()
