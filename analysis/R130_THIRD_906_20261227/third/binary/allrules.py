from binary import inj,run
def rot(w,n,s):
 return ((w<<s)|(w>>(n-s)))&((1<<n)-1)
def cycles(n):
 return [tuple(rot(w,n,s) for s in range(n)) for w in range(1,(1<<n)-1) if w==min(rot(w,n,s) for s in range(n))]
def candidates(n):
 c=cycles(n)
 pat=[[[sum(1<<x for x,y in zip(src,image) if (y>>(n-1-k))&1) for k in range(n)] for image in c]for src in c]
 tests=[]
 for m in (2,3,4,6,7,8,9,10):
  wins=[tuple(sum(((v>>((i+j)%m))&1)<<(n-1-j) for j in range(n)) for i in range(m)) for v in range(1<<m)]
  tests.append([(w,sum(1<<x for x in set(w))) for w in wins])
 groups=[]
 a=(1<<(2**n-1))|1
 for src in c:
  b=a+sum(1<<x for x in src)
  groups.append([[w for w,k in t if not(k&~b)] for t in tests])
  a=b
 def gen(i,f,p):
  if i==len(c):yield f;return
  for j in p:
   for u in pat[i][j]:
    g=f|u
    for words in groups[i]:
     known=set()
     for w in words:
      s=0
      for x in w:s=(s<<1)|((g>>x)&1)
      if s in known:break
      known.add(s)
     else:continue
     break
    else:yield from gen(i+1,g,p-{j})
 yield from gen(0,1<<(2**n-1),set(range(len(c))))
if __name__=='__main__':
 cs=list(candidates(5));print('cand',len(cs))
 for u in cs:
  f=tuple((u>>i)&1 for i in range(32))
  if not inj(f,2):continue
  w=(0,)*6+(1,)+(0,)*6
  v=w
  for t in range(1,21):
   v=run(v,f,2)
   if sum(v)==1:break
  print('%08x'%u, t,v.index(1)-6 if sum(v)==1 else 'more',sum(v))
