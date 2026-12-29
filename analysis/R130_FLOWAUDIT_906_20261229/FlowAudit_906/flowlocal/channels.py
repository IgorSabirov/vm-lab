"""Exact E and T indistinguishability and small-alphabet prefix test."""
from pathlib import Path
from collections import Counter,defaultdict
from fractions import Fraction as F
import sys, csv, json
here=Path(__file__).resolve().parent
root=here.parent/'review'
sys.path.insert(0,str(root))
from discover import discover
sys.path.insert(0,str(root/'auditdiv'))
from proof import trace
from covers import step,parse
def at(l,ch,i):
    pre=l['pre'+ch];C=l[ch]
    if i<len(pre):return pre[i][0],pre[i][2]
    if not C:return None
    k,j=divmod(i-len(pre),len(C));t,r,color=C[j]
    return (l['anchor']+k*l['b']+k*(k-1)//2*l['d']+t+r*k,color)

def certify(w,s):
    a=discover(w,s,'G',16384)
    assert a[-2]=='root'
    t0,r=a[3],a[4]
    pre,block,g,b,d=trace(w,s,t0,r,0)
    assert F(g*g,d)==F(a[-1])
    allpairs={k:dict(anchor=t0,g=g,b=b,d=d,preE=pre[k][1],preT=pre[k][0],E=B[1],T=B[0])for k,B in block.items()}
    assert all(len(l['E'])*g==d for l in allpairs.values())
    return [w,s,t0,r,g,b,d,len(block),F(g*g,d)],allpairs

def equal(l,r,ch):
    assert len(l[ch])==len(r[ch])>0
    m=len(l[ch]);last=max(len(v['pre'+ch]) for v in [l,r])+3*m
    # Once both calendars have reached their blocks, every residue is a quadratic in the block index with fixed mask.
    return all(at(l,ch,i)==at(r,ch,i) for i in range(last))

def dense(w,s,n=80):
    z=parse(w);logs=defaultdict(list);sizes=[];J=0;counts=[]
    for t in range(n):
        y,z=step(z,s);sizes.append(len(y));counts.append(J)
        for i,(m,a,b) in enumerate(y):
            r,aa,bb=y[(i+1)%len(y)]
            if a!=None and b!=None:
                logs[a,b,'T'].append((t,format(m,'X')))
                if m!=(12 if s==1 else 3):
                    logs[a,b,'E'].append((t,format(m,'X')));J+=1
            if s==1 and (m,r)==(8,4):logs[aa,b,'E'].append((t,'84'));J+=1
            if s==-1 and (m,r)==(1,2):logs[a,bb,'E'].append((t,'12'));J+=1
    return sizes,counts,logs

def firstdiff(x,y):
    return next(((j,a,b)for j,(a,b)in enumerate(zip(x,y)) if a!=b),None)

def run(out):
    assert __debug__
    out.mkdir(exist_ok=True,parents=True)
    groups=[['310013','311003','311300'],['302100','302001'],['3001','3100']]
    sols={};sizes={};counts={};maps={}
    with (out/'geometry.csv').open('w')as f,(out/'clocks.jsonl').open('w') as js:
        o=csv.writer(f);o.writerow('word sign t0 blocks g b d P kappa'.split())
        for w in [w for group in groups for w in group]:
            for s in (1,-1):
                g,Q=certify(w,s);o.writerow(g);sols[w,s]=g[-1];maps[w,s]=Q
                sizes[w,s],counts[w,s],logs=dense(w,s)
                for (a,b),l in Q.items():
                    print(json.dumps(dict(word=w,sign=s,A=a,B=b,**l),separators=(',',':')),file=js)
                    for ch in ('E','T'):
                        denseLog=logs[a,b,ch]
                        assert [at(l,ch,i)for i in range(len(denseLog))]==denseLog
                        nxt=at(l,ch,len(denseLog))
                        assert not nxt or nxt[0]>=80
    with (out/'asymmetry.csv').open('w')as f:
        o=csv.writer(f);o.writerow('word P kappa_plus kappa_minus delta_per_pass E0_minus E1_minus E2_minus'.split())
        for group in groups:
            assert len(set(tuple(sorted(w))for w in group))==1
            for w in group:
                P=len(maps[w,1]);kp,km=sols[w,1],sols[w,-1]
                o.writerow([w,P,kp,km,(kp-km)/P,*[at(maps[w,-1][0,0],'E',j)[0]for j in range(3)]])
                for c in 'ET':
                    assert equal(maps[w,1][0,0],maps[group[0],1][0,0],c)
    x,y=groups[0][:2]
    assert firstdiff(sizes[x,1],sizes[y,1])==(18,11,12)
    L=maps[x,1][0,0]
    S=[0,9,21,35,52,72,94,118,145,176,209,245,282,323,366]
    for j in range(len(L['preE'])+3*15):
        k,r=divmod(j,15)
        assert at(L,'E',j)==(S[r]+(412+40*r)*k+300*k*(k-1),'3BF7F6396B9FD7E'[r])
    for j in range(len(L['preT'])+3*18):
        t,c=at(L,'T',j)
        k,r=divmod(j,18)
        e=[0,1,2,2,3,4,4,5,6,7,8,9,10,11,11,12,13,14][r]
        assert (t,c)==(at(L,'E',15*k+e)[0]-int(r in (2,5,13)),'3BCF7CF6396B9CFD7E'[r])
    with (out/'all_markers.csv').open('w')as f:
        o=csv.writer(f);o.writerow(['A','B','sameE','sameT','first_E_difference','first_T_difference'])
        for p,l in maps[x,1].items():
            m=maps[y,1][p]
            assert [l[k] for k in ('anchor','g','b','d')]==[m[k]for k in ('anchor','g','b','d')]
            same=l==m
            assert same==(p[0]!=2)
            delta=[]
            for c in 'ET':
                v=next((str((at(l,c,j),at(m,c,j)))for j in range(128)if at(l,c,j)!=at(m,c,j)),'')
                assert bool(v)!=same
                delta.append(v)
            o.writerow([*p,int(same),int(same),*delta])
    with (out/'before.csv').open('w')as f:
        o=csv.writer(f);o.writerow('word t L J'.split())
        for w in [x,y]:
            for t,(u,j)in enumerate(zip(sizes[w,1],counts[w,1])):o.writerow([w,t,u,j])
    assert firstdiff(counts[x,1],counts[y,1])==(4,4,5)
    with (out/'covers.csv').open('w') as f:
        o=csv.writer(f);o.writerow(['copies','same_pairs','different_pairs','tested_ticks'])
        for d in range(1,8):
            L=[];J=[];cal=[]
            for w in [x,y]:
                a,b,c=dense(w*d,1,256)
                L.append(a);J.append(b);cal.append(c)
                assert a[:80]==[d*n for n in sizes[w,1]]
                assert b[:80]==[d*n for n in counts[w,1]]
            n=0
            for aa in range(4*d):
                for bb in range(2*d):
                    same=all(cal[0][aa,bb,z]==cal[1][aa,bb,z]for z in 'ET')
                    if aa%4!=2:assert same
                    n+=int(same)
            o.writerow([d,n,8*d*d-n,256])
    # Compare forward and backward with both clocks initialized at a chosen later slice.
    with (root/'auditdiv/out/calendars.jsonl').open()as f:olds=list(map(json.loads,f))
    for w,s,A,B,t0,v,baseindex in [('3',1,0,0,9,'00F00',3),('132',-1,1,0,3,'012084',0)]:
        z=parse(w)
        for i in range(t0):_,z=step(z,s)
        assert ''.join(format(m,'X')for m,a,b in z)==v
        assert next(a for m,a,b in z if a!=None)==A and next(b for m,a,b in z if b!=None)==B
        l=next(l for l in olds if l['key'][1:]==[w,s,A,B])
        for j in range(len(l['preE'])+3*len(l['E'])):
            assert at(l,'E',j+baseindex)[0]-t0==(j*j+9*j)//2
    small=[v for v in olds if len(v['key'][1])<=4 and set(v['key'][1])<=set('0123')]
    assert len(small)==690
    with (out/'prefix.csv').open('w')as f:
        o=csv.writer(f);o.writerow('initial_set masks n mixed_prefixes ambiguous_records'.split())
        for label,group in [('small',small),('all',olds)]:
            for mask in (0,1):
                for n in range(1,10):
                    bins=defaultdict(list)
                    for l in group:
                        key=tuple(at(l,'E',j) if mask else at(l,'E',j)[0] for j in range(n))
                        bins[key].append(l['key'][2])
                    both=[len(x) for x in bins.values() if len(set(x))==2]
                    o.writerow([label,mask,n,len(both),sum(both)])
                    if not both:break
                assert n==(3 if mask else 8)
if __name__=='__main__':run(Path(sys.argv[1])if len(sys.argv)>1 else here/'data')
