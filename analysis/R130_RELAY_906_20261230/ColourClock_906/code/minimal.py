from measure import *
def table(d,m,meas):
 f=meas.split('/')[0];O='/O'in meas;records=[]
 for a,b in combinations(pool,2):
    dist=lambda w,s,t,i,u:q[i] in d[w,s][0][t][u]
    h=[next((i+1 for i in range(64)if any(dist(a,s,i,j,k)!=dist(b,s,i,j,k)for s in sgn[m] for k in f)),99)for j in range(9)]
    if O:
      n=next((i+1 for i in range(3)if any(d[a,s][0][i]['O']!=d[b,s][0][i]['O'] for s in sgn[m])),99)
      h=[min(x,n)for x in h]
    mask=sum((x==99)<<i for i,x in enumerate(h))
    if mask:
      pa,pb=d[a,1][1],d[b,1][1]
      if pa and pb:
         assert lcm(pa,pb)<=64
         if O:assert all(d[a,s][0][j%pa]['O']==d[b,s][0][j%pb]['O']for j in range(lcm(pa,pb))for s in sgn[m])
         method='period'
      else:
         method='mirror'
         assert any(mirror(a,i)==b and all(sum(q[j])%3==i for j in range(9)if mask>>j&1)for i in range(3)),(m,meas,a,b,mask)
    else:method='-'
    records.append((a,b,h,mask,method))
 return records
def run(d,D):
 options=[];proof=[];cover=[]
 for k in ['E','T','ET','E/O']:
    m='±'
    rows=table(d,m,k)
    for a,b,h,mask,kind in rows:
        if mask:proof.append([k,a,b,kind,' '.join(str(q[j][0])+str(q[j][1])for j in range(9) if mask>>j&1)])
    for goal in ['all','phi','rotation']:
        valid=lambda a,b:goal=='all' or (phi(a)!=phi(b) if goal=='phi'else rot(a)!=rot(b))
        rr=[r for r in rows if valid(*r[:2])and r[3]<511]
        full=max(min(r[2])for r in rr)
        for n in range(1,10):
            test=[]
            for js in combinations(range(9),n):
                pairs=' '.join('%d%d'%q[j]for j in js)
                best=max(min(r[2][j]for j in js) for r in rr)
                if best==99:
                   a,b,h,mask,kind=next(r for r in rr if all(r[2][j]==99 for j in js))
                   if n<=2:cover.append([k,goal,pairs,a,b,kind])
                else:test.append((best,pairs))
            if test:
                h,s=min(test)
                options.append([k,goal,n,h,s,len(test),sum(t[0]==h for t in test)])
                if h==full:break
 write(D,'optimum','channel goal pairs min_depth example valid_sets optimal_sets',options)
 write(D,'indistinguishable','channel a b proof equal_pairs',proof)
 write(D,'impossible','channel goal subset a b proof',cover)
if __name__=='__main__':
 run({(w,s):tape(w,s,64,8)for w,s in product(pool,[1,-1])},Path(sys.argv[1]))
