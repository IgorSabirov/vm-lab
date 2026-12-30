from aliases import *
from itertools import product
W=[''.join(u) for u in product('3679BCDEF',repeat=3)]
B=[w for w in W if weight(w)=='2222']
names=['%s%d%d'%(kind,i,j) for kind in 'ET' for i in range(3) for j in range(3)]+['N']
def orbit(x):
 z=dense.parse(x)
 return z
def cyc(z):
 i=next(i for i,(_,a,b)in enumerate(z)if a==0)
 return tuple(z[i:]+z[:i])
def sim(w,s,h):
 z=orbit(w);z0=cyc(z)
 his=[];p=0
 for t in range(h):
    y,u=dense.step(z,s)
    es=sum(1<<(3*i+j)for i,j,*_ in marks(y,s))
    ts=sum(1<<(3*i+j+9)for _,i,j in y if i!=None and j!=None)
    delta=len(u)-len(z)
    ops=[]
    for i,(v,a,b)in enumerate(y):
        m,c,d=y[(i+1)%len(y)]
        if v in (3,12):ops.append((v,a,b))
        if (v,m)==(1,2):ops.append((-3,a,d))
        if (v,m)==(8,4):ops.append((-12,c,b))
    assert sum(1 if v>0 else -1 for v,i,j in ops)==delta
    his.append((es+ts,delta,tuple(sorted(ops)),tuple((a,b)for m,a,b in cyc(u))))
    z=u
    if not p and len(z)==3 and cyc(z)==z0:p=t+1
 return his,p
def group(his,keys):
 classes=defaultdict(list)
 for w in W:classes[tuple(keys(his[w,s][0])for s in (1,-1))].append(w)
 return list(classes.values())
H=72
BOTH=(1,-1)
def save(n,labels,data):
 with (out/(n+'.csv')).open('w')as f:
    cw=csv.writer(f,lineterminator='\n');cw.writerow(labels.split());cw.writerows(data)
def pack(x,j):
 return x[1]+3 if j==18 else (x[0]>>j)&1
def data_for(ss):
 return {w:[bytes(pack(his[w,s][0][i],j)for i in range(H)for s in ss)for j in range(19)]for w in W}
def cls(A,key):
 d=defaultdict(list)
 for w in A:d[key(w)].append(w)
 return sorted(sorted(g)for g in d.values())
def label(js):return ' '.join(names[j]for j in js)
def full(A):
 src=lambda w:tuple(tuple(u[:2]for u in his[w,s][0])for s in BOTH)
 geom=lambda w:tuple(tuple(u[2:]for u in his[w,s][0])for s in BOTH)
 acts=lambda w:tuple(tuple(u[2]for u in his[w,s][0])for s in BOTH)
 g=cls(A,geom)
 assert g==cls(A,acts)==cls(A,src)
 for group in g:
    if len(group)>1:
        assert all(his[w,s][1]==3 for w in group for s in BOTH)
        assert all(his[w,s][0]==his[group[0],s][0]for w in group for s in BOTH)
 save('groups'+str(len(A)),'representative size words',[(z[0],len(z),' '.join(z))for z in g])
 return [z[0]for z in g]
def witness(ss,x,js,w,u):
 # period existence, full words incl. fixed tags return
 p,q=his[w,1][1],his[u,1][1]
 assert p and q
 L=math.lcm(p,q)
 for s in ss:
    assert his[w,s][1]==p and his[u,s][1]==q
    for i in range(L):
        a,b=his[w,s][0][i%p],his[u,s][0][i%q]
        assert all(pack(a,j)==pack(b,j)for j in js)
 return L
def key(s):return 'both'if len(s)==2 else '+'if s[0]==1 else '-'
def search(reps,ss,x):
 n=36 if len(reps)==34 else 729
 for k in (1,2,3):
    res=Counter()
    for js in combinations(range(19),k):
        a={};bad=[]
        for w in reps:
            val=tuple(x[w][j]for j in js)
            if val in a:
                if his[w,1][1] and his[a[val],1][1]:bad=[a[val],w];break
                if his[w,1][1]:a[val]=w
            else:a[val]=w
        if bad:
            w,u=bad;p=witness(ss,x,js,w,u)
            # Genuine hidden difference of the physical geometry
            t=next(i for i in range(p)if his[w,1][0][i][2]!=his[u,1][0][i][2])
            rows.append([n,key(ss),label(js),'obstruction','',w,u,p,t]);res['obstruction']+=1
        elif len(a)<len(reps):
            assert n==729 and ss==(-1,)and k==3
            rows.append([n,key(ss),label(js),'unresolved','','','','','']);res['unresolved']+=1
        else:
            l=0;r=H;pair=None
            while l+1<r:
                i=(l+r)//2
                b={}
                for v,u in a.items():
                    z=tuple(v1[:i*len(ss)]for v1 in v)
                    if z in b:
                        pair=(b[z],u);l=i;break
                    b[z]=u
                else:r=i
            rows.append([n,key(ss),label(js),'complete',r,*pair,'','']);res['complete']+=1
    print(n,key(ss),k,dict(res))
def extra(A,ss,x):
 for task,z in [('Pi',{w:tuple(sorted(verify.parse(w))) for w in A}),('rotation',{w:rot(w)for w in A})]:
    for k in range(1,4):
        complete=[];n0=0
        for js in combinations(range(19),k):
            g=cls(A,lambda w:tuple(x[w][j]for j in js))
            bad=[(u,v)for b in g for u,v in combinations(b,2)if z[u]!=z[v]]
            if not bad:
                i,j=0,H
                while i+1<j:
                    h=(i+j)//2
                    h0=cls(A,lambda w:tuple(x[w][l][:h*len(ss)] for l in js))
                    if all(len({z[u]for u in b})==1 for b in h0):j=h
                    else:i=h
                complete.append((j,label(js)))
            else:
                t=next(((u,v)for u,v in bad if his[u,1][1]and his[v,1][1]),None)
                if t:witness(ss,x,js,*t)
                else:
                    offset={(j%9//3+j%3)%3 for j in js if j<18}
                    assert len(offset)<=1
                    c=next(iter(offset),0)
                    w='6BD'
                    mirror=lambda v:format(((v&5)<<1)|((v&10)>>1),'X')
                    u=''.join(mirror(int(w[(c-i)%3],16)) for i in range(3))
                    assert z[u]!=z[w] and all(x[u][j]==x[w][j]for j in js)
                    n0+=1
        best=min(complete)[0]if complete else None
        pirot.append([task,key(ss),k,len(complete),n0,best,' / '.join(f for t,f in complete if t==best)])
if __name__=='__main__':
 out=Path(sys.argv[1]);out.mkdir(exist_ok=True)
 his={(w,s):sim(w,s,H)for w in W for s in BOTH}
 reps=list(map(full,(B,W)))
 rows=[];pirot=[];blocks=[];fixed=(9,13,17)
 for ss in [BOTH,(1,),(-1,)]:
    x=data_for(ss)
    for r in reps:search(r,ss,x)
    extra(B,ss,x)
    for i,A in enumerate((B,W)):
        for h in range(1,H+1):
            g=cls(A,lambda w:tuple(x[w][j][:h*len(ss)]for j in fixed))
            n=cls(reps[i],lambda w:tuple(x[w][j][:h*len(ss)]for j in fixed))
            U={w:z[0]for z in cls(A,lambda w:tuple(x[w][j]for j in range(19)))for w in z}
            blocks.append((len(A),key(ss),h,len(g),sum(len(z)==1 for z in g),sum(len(z)for z in g if len({U[w]for w in z})==1)if ss==BOTH else ''))
 save('designs','words ray sensors status ticks x y lcm plus_action_diff_j',rows)
 save('PiRot','target ray n complete mirror_witness best_ticks fastest',pirot)
 save('diagonal','words ray ticks classes unique geometry_known_both',blocks)
