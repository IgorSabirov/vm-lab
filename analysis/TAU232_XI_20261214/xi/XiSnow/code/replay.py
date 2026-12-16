"""Independent scalar enumeration, a robust certificate and paired duration shocks."""
import csv,random,sys,statistics,math,json
from itertools import permutations,product
from pathlib import Path
from collections import defaultdict
D=Path(sys.argv[1])
def read(name):
    with open(D/(name+'.csv')) as f:return list(csv.DictReader(f))
def show(seq):return ' '.join(map(str,seq))
def vector(s):return list(map(int,s.split()))
def writer(name,head):
    f=open(D/(name+'.csv'),'w',newline='');w=csv.writer(f);w.writerow(head.split());return f,w
P=list(permutations(range(5)));Q=range(5)
pre=[]
for seq in P:
    pre.append([set(seq[:seq.index(i)+1]) for i in Q])
def build(y,p,base):
    def stamp(seq):
        t=0;res=[0]*5;l=base;h=0
        for j in seq:
            t+=p[j]+abs(j-l)+abs(y[j]-h)
            res[j]=t;l=j;h=y[j]
        return tuple(res)
    return list(map(stamp,P))
def rank(A):return min(range(len(A)),key=lambda i:(sum(A[i]),max(A[i]),P[i]))
def calc(x,y):
    t=tuple(map(max,x,y))
    return (sum(t),*tuple(sum(max(0,min(a+L,b+L)-max(a,b)) for a,b in zip(x,y)) for L in (10,20,40)))
def gains(x,y,L=20):return [max(0,min(a+L,b+L)-max(a,b)) for a,b in zip(x,y)]
def safe(i,j,a,b,r):
    for u,p,q,U,V in [(i,a,b,A,B),(j,b,a,B,A)]:
        for k in Q:
            now,old=pre[u][k],pre[p][k]
            if U[u][k]-U[p][k]+r*len(now^old)<=0:continue
            if k==0 or U[u][k]-V[q][k]+r*(len(now)+len(pre[q][k]))>0:return False
    return True
def obs(x,i,z):
    return tuple(x[k]+sum(z[l] for l in pre[i][k]) for k in Q)
def valid(u,v,x,y):
    return u[0]<=x[0] and v[0]<=y[0] and all(max(s,t)<=max(a,b) for s,t,a,b in zip(u,v,x,y))
def corners(i,j,a,b):
    for z in product((-2,2),repeat=10):
        if not valid(obs(A[i],i,z),obs(B[j],j,z[5:]),obs(A[a],a,z),obs(B[b],b,z[5:])):return False
    return True
def optimal(tag):
    cand=options[tag]
    low=min(z[0] for z in cand);ties=sum(u[0]==low for u in cand)
    best=min(cand);i,j=best[2:]
    if any(x[0]==low and x[2:]==(a,b) for x in cand):i,j=a,b
    return i,j,ties
def stat(l):
    return dict(n=len(l),net=sum(l),better=sum(i>0 for i in l),zero=l.count(0),worse=sum(i<0 for i in l),mean=sum(l)/len(l),median=statistics.median(l),p95=sorted(l)[math.ceil(.95*len(l))-1],maximum=max(l),minimum=min(l),se=statistics.stdev(l)/math.sqrt(len(l)))
M={(int(z['case']),z['plan']):z for z in read('Mresults')}
F,W=writer('comparison','claim_id case plan reference independent abs_error tolerance status')
J,R=writer('MR','case r orderA orderB readyA readyB route_ready sum_open endA endB ties')
G,E=writer('Mshock','case rep errorA errorB plan base_total new_total gain any_later critical_later sum_access20_change')
L,H=writer('Mcorners','case plan formula vertex_test abs_error tolerance status')
groups=defaultdict(lambda:defaultdict(list));total=0
for row in read('Minputs'):
    id=int(row['case']);y=vector(row['y'])
    A,B=build(y,vector(row['workA']),0),build(y,vector(row['workB']),4)
    a,b=rank(A),rank(B);x,y=A[a],B[b]
    limits=gains(x,y)
    options=defaultdict(list)
    for i,u in enumerate(A):
        if max(u)>max(x) or u[0]>x[0]:continue
        for j,v in enumerate(B):
            if max(v)>max(y) or not valid(u,v,x,y):continue
            total+=1
            cost,_,v20,_=calc(u,v);c=(cost,max(u)+max(v),i,j)
            options['joint'].append(c)
            if (i,j)==(a,b):options['base'].append(c)
            if i==j or (i,j)==(a,b):options['common'].append(c)
            if sum(l!=m for l,m in zip(P[i]+P[j],P[a]+P[b]))<=2:options['swap'].append(c)
            if all(s>=t for s,t in zip(gains(u,v),limits)):options['win20'].append((-v20,*c[1:]))
            for r in [1,2,3]:
                if safe(i,j,a,b,r):options['r'+str(r)].append(c)
    chosen={key:optimal(key) for key in options}
    base=calc(x,y)
    for tag,(i,j,ties) in chosen.items():
        u,v=A[i],B[j];meas=calc(u,v)
        if tag[0]=='r':
            R.writerow([id,tag[1],show(P[i]),show(P[j]),show(u),show(v),show(map(max,u,v)),meas[0],max(u),max(v),ties])
        else:
            ref=M[id,tag]
            ag=[ref[z] for z in 'ai bi orderA orderB readyA readyB route_ready sum_open endA endB mismatch optimal_count access10 access20 access40'.split()]
            bg=list(map(str,[i,j,show(P[i]),show(P[j]),show(u),show(v),show(map(max,u,v)),meas[0],max(u),max(v),sum(abs(h-k) for h,k in zip(u,v)),ties,*meas[1:]]))
            assert ag==bg,(ag,bg)
            W.writerow(['M1-M2',id,tag,'|'.join(ag),'|'.join(bg),0,0,'pass'])
        if tag in ['joint','r2'] and (i,j)!=(a,b):
            actual=corners(i,j,a,b);pr=safe(i,j,a,b,2)
            assert actual==pr
            H.writerow([id,tag,int(pr),int(actual),0,0,'pass'])
        h=groups[tag];h['total'].append(meas[0]);h['gain'].append(base[0]-meas[0])
        h['ties'].append(ties)
        for k,m in enumerate((10,20,40),1):
            h['access'+str(m)].append(meas[k]-base[k])
    gen=random.Random(410000+id)
    for rep in range(20):
        e,f=([gen.randint(-2,2) for _ in Q] for _ in (0,1))
        xx=obs(x,a,e);yy=obs(y,b,f);tot,_,win,_=calc(xx,yy)
        for tag in ['common','swap','joint','win20','r2']:
            i,j,_=chosen[tag];u,v=obs(A[i],i,e),obs(B[j],j,f)
            t,_,w,_=calc(u,v)
            later=int(any(max(k,l)>max(p,q) for k,l,p,q in zip(u,v,xx,yy)))
            lag=int(u[0]>xx[0] or v[0]>yy[0])
            if tag=='r2':assert not (later or lag)
            E.writerow([id,rep,show(e),show(f),tag,tot,t,tot-t,later,lag,w-win])
            sg=groups[tag];sg['actual'].append(tot-t);sg['late'].append(later);sg['critical'].append(lag)
for file in [F,J,G,L]:file.close()
print('accepted schedule pairs',total)
res={}
for tag in sorted(groups):
    d=groups[tag];res[tag]={name:stat(seq) for name,seq in d.items() if name!='ties'}
    v=res[tag];v['unique']=d['ties'].count(1);v['strict_unique']=sum(t==1 and g>0 for t,g in zip(d['ties'],d['gain']))
    if 'actual' in d:v['cluster_se']=statistics.stdev([sum(d['actual'][i:i+20])/20 for i in range(0,len(d['actual']),20)])/math.sqrt(512)
    print(tag,'tot',v['total']['net'],'gain',v['gain'],'unique',v['strict_unique'],'late',v.get('late',{}).get('net'),'worse',v.get('actual',{}).get('worse'),'critical',v.get('critical',{}).get('net'))
(D/'summary.json').write_text(json.dumps(res,sort_keys=True,indent=2)+'\n')
