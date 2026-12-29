from witness import *
out=Path(sys.argv[1])
res=[]; waves=[]
for law,d in product(('joint','plus','minus'),(1,-1)):
 for pair in [('18','1A'),('90','D0'),('90C','D0C')]:
  n=len(pair[0])
  if n==3 and d==1:continue
  h=8 if n==2 else H
  tr=chk(pair,law,d,h);res.extend(tr)
  if n==2:
   k=Kernel(n,1,law)
   for w,x in zip(pair,pair[::-1]):
    p={r.initial(w):r.ONE};q={k.name(w):E}
    for j in range(1,h+1):
     p=step(p,law,d);q=k.power(q,d)
     assert {rot(k.state(z)):(a*4**j,b*4**j)for z,(a,b) in q.items()}==p
     for z,(a,b) in sorted(p.items()):waves.append([law,d*j,w,m.word(z),str(z),F(a,16**j),F(b,16**j)])
     if j==4:assert set(p)=={r.initial(x)}
     if j==8:assert p=={r.initial(w):(16**8,0)}
   assert all(x[5]==0 for x in tr)
   print(law,d,pair,''.join(str(y[4])for y in tr))
  else:print(law,d,pair,*[y[4]for y in tr])
save(out/'periodic.csv','law t a b '+' '.join(tags),res)
save(out/'waves.csv','law t w mask state real imag',waves)
