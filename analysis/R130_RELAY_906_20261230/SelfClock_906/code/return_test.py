"""Reconstruct every E, T, action I and length on fixed windows from the event engine.
Only use the literal space-time masks afterwards to check the result."""
from layers import *
from clock import records
import itertools
def save(name,keys,rows):
    with (target/(name+'.csv')).open('w') as o:
        f=csv.writer(o,lineterminator='\n');f.writerow(keys.split());f.writerows(rows)
def check(w,s,h):
    # Need one extra event per particle to classify R and at least one extra tick for H.
    m=4
    while True:
        data=sorted(records(w,s,m))
        if min(t for t,i,j,k,*_ in data if k==m-1)>h:break
        m*=2
    actions=defaultdict(set);co=defaultdict(set);passes=defaultdict(set)
    split_in,split_out=(12,3) if s>0 else (3,12)
    # The sole possible boundary term is an initially outgoing merger.
    from clock import initial,color
    a0,b0=initial(w,s);aa={x:(i,color(c))for i,(x,c)in enumerate(a0)};bb={x:(j,color(c))for j,(x,c)in enumerate(b0)}
    for x,(i,a)in aa.items():
        xp=(x+1)%len(w)
        if xp in bb and xp not in aa and x not in bb:
            j,b=bb[xp]
            if a==b==(1 if s>0 else 2):actions[0].add(('-',i,j,split_out))
    na={};nb={}
    for row in reversed(data):
        t,i,j,k,a,b,base,x,y,H,*rest=row
        if t<=h:
            passes[t].add((i,j,a,b))
            if H>=0:co[t].add((i,j))
            if H==1:
                co[t-1].add((i,j));actions[t-1].add(('+',i,j,split_in))
            if H==-1:actions[t].add(('-',i,j,split_in))
            if a==b==(1 if s>0 else 2):actions[t].add(('+',i,j,split_out))
            if a==b==(2 if s>0 else 3) and min(na[i],nb[j])>t+1:
                actions[t+1].add(('-',i,j,split_out))
        na[i]=nb[j]=t
    n=len(w);z=dense.parse(w);e_total=t_total=n_total=0;L=[n]
    for t in range(h):
        u,z=dense.step(z,s);aa,bb=tagged(u)
        assert n==len(u)
        assert {(i,j,int(aa[i]),int(bb[j]))for i,j,_,_ in marks(u,s)}==passes[t],(w,s,t)
        assert set(simultaneous(u))==co[t],(w,s,t,co[t])
        ops=set()
        for k,(v,a,b)in enumerate(u):
            m,i,j=u[(k+1)%len(u)]
            if v in [3,12]:ops.add(('+',a,b,v))
            if (v,m)==(1,2):ops.add(('-',a,j,3))
            if (v,m)==(8,4):ops.add(('-',i,b,12))
        assert ops==actions[t],(w,s,t,ops,actions[t])
        n+=sum(1 if r=='+' else -1 for r,*_ in actions[t])
        assert n==len(z);L.append(n)
        e_total+=len(passes[t]);t_total+=len(co[t]);n_total+=len(ops)
    controls.append((w,s,h,e_total,t_total,n_total,n))
    return [r for r in data if r[0]<h],passes,co,actions,L
def prefix(z):
    for k in range(1,len(z[0])+1):
        if len({tuple(r[:k]) for r in z})==len(z):return k,max(r[k-1]for r in z)
    return -1,-1
if __name__=='__main__':
    target=Path(sys.argv[1]);controls=[];evt=[];runs={};channels=[];letters=[];single=[];rr=[]
    for x in ['UUVVV','UVUVV','UUVVW','UVUVW']:
        for s in (1,-1):
            data,p,c,a,L=check(word(x),s,400)
            runs[x,s]=[p,c,a,L]
            for row in data:
                t,i,j,k,ac,bc,*rest=row
                ops=''.join(o+format(v,'X')for o,i1,j1,v in a[t] if i==i1 and j==j1)
                evt.append((x,s,*row,L[t],L[t+1],ops))
                if (i,j)==(22,4):rr.append((x,s,t,k,ac,bc,L[t],L[t+1],ops))
    for x,y in [('UUVVV','UVUVV'),('UUVVW','UVUVW')]:
        for s in (1,-1):
            def blind(x):return {(i,j) for i,j,a,b in x}
            def diff(r,m):
                a=runs[x,s][r];b=runs[y,s][r]
                return next((j for j in range(400) if m(a[j])!=m(b[j])),-1)
            r=[diff(0,blind),*[diff(i,lambda v:v)for i in (1,2,3)]]
            assert r[0]==(37 if x.endswith('W')and s==1 else -1)
            channels.append([x,y,s,*r])
    for w in ('7BC','B7C','3DE','6F9','18052E','1A042D','42DB0','6EC','3CF','3ED','1A0','C','3','84','12','135A54BC2'):
        for s in (1,-1):check(w,s,260 if len(w)>2 else 70)
    for z in itertools.product('UV',repeat=4):
        x='W'+''.join(z)
        for s in (1,-1):
            data=sorted(records(word(x),s,10))
            seq=[t for t,i,j,*_ in data if (i,j)==(2,0)]
            letters.append((x,s,*seq))
    for s in (1,-1):
        seq=[r[2:]for r in letters if r[1]==s]
        for k in range(1,11):
            hist=Counter(z[:k]for z in seq)
            end=max(z[k-1]for z in seq)
            gap=Counter(tuple(b-a for a,b in zip(z[:k],z[1:k]))for z in seq)
            second=Counter(tuple(c-2*b+a for a,b,c in zip(z[:k],z[1:k],z[2:k]))for z in seq)
            single.append([s,k,len(hist),sum(u==1 for u in hist.values()),len(gap),len(second),end])
        if s==1:assert prefix(seq)[0]>0
        else:assert len(hist)==1
    save('windows','word sign ticks E T actions final_length',controls)
    save('echo','letters sign t i j k a b base trial_a trial_b H R_prev ta tb diagonal N Nnext op_here',evt)
    save('pair224','letters sign t k a b N Nnext op_here',rr)
    save('onset','x y sign E T I N',channels)
    save('single','letters sign '+' '.join('t'+str(i) for i in range(10)),letters)
    save('single_counts','sign k classes unique gap_classes second_classes last_arrival',single)
    print('Exact match for E, T, I, N',len(controls),'runs')
