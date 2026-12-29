"""Compare G branches at fixed input. No estimation from finite growth slopes."""
from search import review,discover,csv,Path,sync,sys
from fractions import Fraction as F
from collections import defaultdict,Counter
from itertools import product
import dense
sys.path.insert(0,str(review/'auditdiv'))
from proof import trace
def canonical(w):return min(w[i:]+w[:i] for i in range(len(w)))
def pq(w):return w.count('1')+w.count('3'),w.count('2')+w.count('3')
def read(p):return list(csv.DictReader(p.open()))
def minus(x):return int(x<0)
def write(d,name,h,rows):
    with (d/name).open('w') as f:
        o=csv.writer(f,lineterminator='\n');o.writerow(h.split());o.writerows(rows)
def paired(d):
    A,B=sync()
    assert not A&B and len(A)==66 and len(B)==79
    sectors=defaultdict(dict);lower=defaultdict(dict)
    for r in read(review/'result/blindblocks.csv'):
        z=r['word']
        if r['law']=='G' and not(set(z)-set('0123')) and len(z)<=4:
            assert r['mode']in ('root','period')
            lower[canonical(z)][int(r['sign'])]=F(r['value'])
    assert set(lower)=={canonical(''.join(c))for m in range(1,5)for c in product('0123',repeat=m) if min(pq(''.join(c)))>0}
    for name,sg in [('sync.csv',1),('syncback.csv',-1)]:
        for r in read(review/'result'/name):
            if r.get('laws')=='FY':continue
            assert r['mode']=='root'
            sectors[r['word']][sg]=F(r['value'])
    for r in read(d/'other.csv'):
        assert r['mode']=='root'
        sectors[r['word']][int(r['sign'])]=F(r['value'])
    assert set(sectors)==A|B
    for w,k in sectors.items():
        if w in lower:assert lower[w]==k
    rows=[];C=defaultdict(Counter)
    for table in [lower,sectors]:
        for w in sorted(table,key=lambda z:(len(z),z)):
            p,q=pq(w);P=p*q
            u,v=table[w][1],table[w][-1];a=(u-v)/P
            assert 0<=u<=P and 0<=v<=2*P and bool(u)==bool(v)
            if table==sectors:
                if w in A:assert u==P
                if w in B:assert v==2*P and a<=-1
            group='small' if table==lower else 'VG+' if w in A else 'XSG-'
            labels=[group]+(['small_no12']if group=='small' and '12' not in w+w else [])
            kind='period' if not u else 'positive' if u>v else 'negative' if u<v else 'neutral'
            for label in labels:C[label][kind]+=1
            rows.append([group,w,len(w),int('12' not in w+w),p,q,u,v,u/P,v/P,a,kind])
    write(d,'paired.csv','cohort word n no12 p q k_plus k_minus ratio_plus ratio_minus A class',rows)
    fields=['positive','negative','neutral','period']
    output=[[k,*[v[c]for c in fields]]for k,v in C.items()]
    assert output==[['small',21,48,2,11],['small_no12',17,38,0,6],['VG+',23,43,0,0],['XSG-',0,79,0,0]]
    write(d,'summary.csv','cohort '+' '.join(fields),output)
    print(output)
def witnesses(d):
    sameU=['000002103','000210003']
    short=['003003','000033']
    words=sameU+short+['01023']
    states={};summary=[];branches={};rows=[]
    for w in words:
        for s in [1,-1]:
            R=discover(w,s,'G',4096);assert R[-2]=='root'
            i,attempt,idx,a,n,g,b,dur,h,kind,k=R
            pre,cal,G,B,D=trace(w,s,a,n,None)
            assert (G,B,D)==(g,b,dur) and F(k)==F(g,h)
            summary.append((w,s,*R));branches[w,s]=F(k)
            if s==1 and w in sameU:
                # All operations of I occur exactly at the split masks shown below.
                assert (a,g,b,dur,h)==(8,2,12,2,1)
                assert pre[0,0]==([(1,0,'C'),(2,0,'F')],[(2,0,'F')])
                assert pre[1,1]==([(0,0,'3')],[(0,0,'3')])
                assert cal[0,0]==([(5,2,'C'),(6,2,'F')],[(6,2,'F')])
                assert cal[1,1]==([(2,0,'3')],[(2,0,'3')])
                for pair in [(0,1),(1,0)]:
                    for group in pre,cal:
                        assert group[pair][0]==group[pair][1]
                        assert all(mask in ('B','7')for _,_,mask in group[pair][0])
                # Exclude outgoing mergers, invisible in T and E, by the net length.
                from induct import start,tick,setlaw,prove
                setlaw('G');p,state=start(w,s);n0=state[0];hist=[]
                for j in range(idx+n):
                    if j==idx:ref=state
                    dt,state,y=tick(state,p,s);hist.append(y)
                assert ref[0]-n0==2 and sum(sum(x[2:])for x in hist[:idx])==0
                certificate=prove(ref,state,n,p,s)
                assert certificate['counts']==[1,1,0,0]
            if s==1 and w in short:
                if w==short[0]:
                    assert (a,g,b,dur,h)==(0,4,9,4,1)
                    assert pre[0,0]==([],[]) and cal[0,0]==([(0,0,'3')],[(0,0,'3')])
                else:
                    assert (a,g,b,dur,h)==(8,4,13,4,1)
                    assert pre[0,0]==([(0,0,'3')],[(0,0,'3')]) and cal[0,0]==([(1,0,'3')],[(1,0,'3')])
            # Additional dense implementation, count J on [0,t) and show the first difference.
            dense.law='G';z=dense.parse(w);U=[];J=[];J0=0
            for t in range(256):
                U.append(len(z));J.append(J0)
                y,z=dense.step(z,s)
                e=0
                for r,(m,tagA,tagB) in enumerate(y):
                    if tagA!=None and tagB!=None and m!=(12 if s>0 else 3):e+=1
                    if (m,y[(r+1)%len(y)][0])==((8,4)if s>0 else (1,2)):e+=1
                rows.append([w,s,t,len(y),J0,e]);J0+=e
            states[w,s]=U,J
    assert [[branches[w,1],branches[w,-1]]for w in words]==[[2,F(1,4)],[2,8],[4,8],[4,F(1,4)],[F(4,5),F(4,5)]]
    def first(a,b):return next((i for i,(x,y) in enumerate(zip(a,b))if x!=y),None)
    z,w=sameU
    assert states[z,1][0]==states[w,1][0]
    assert first(states[z,1][1],states[w,1][1])==5
    assert first(states[z,-1][0],states[w,-1][0])==14
    assert first(states['01023',1][0],states['01023',-1][0])==1
    write(d,'certificates.csv','word sign search_steps attempts anchor_step anchor_t block_steps g b d h mode kappa',summary)
    write(d,'trace.csv','word sign t u J_before passes',rows)
    print('Exact one-sided alias and control 01023 certified')
if __name__=='__main__':
    dst=Path(sys.argv[1]);paired(dst);witnesses(dst)
