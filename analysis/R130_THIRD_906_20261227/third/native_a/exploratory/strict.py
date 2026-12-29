from search import *
def neighbors(w):
  for i in range(len(w)):
   if w[i]=='0':
    for j in [i-1,(i+1)%len(w)]:
     a=list(w);a[i],a[j]=a[j],a[i];yield canon(''.join(a))
def gap_hist(w):
  w=w.lstrip('0')+w[:len(w)-len(w.lstrip('0'))]
  from re import sub
  return tuple(sorted(len(s) for s in sub('[^0]',' ',w).split(' ')[1:]))
def strict(letter='1248',s=1,nmax=8,tmax=10,gh=True,qu=True,exact=True,near=True,delay=1):
 for n in range(3,nmax+1):
  cache={}
  for tup in product(letter,repeat=n):
   if not all(i in tup for i in letter) or tup[0]!='1': continue
   w=''.join(tup)
   if w!=canon(w) or (qu and e(w)):continue
   tr=traces(w,s,tmax)
   tags=tuple(map(e,tr))
   for t in range(1,tmax-delay):
    if not any(tags[:t]) or any(tags[t:t+delay]):continue
    x=tr[t];k=tuple(sorted(w)),t,len(x),empty(x),gap_hist(x) if gh else None,tags[:t] if exact else None
    if k in cache:
     for z,p in cache[k].items():
      if z==x or (near and z not in neighbors(x)):continue
      if tags[t+delay]==e(p[t+delay]):continue
      print(n,letter,s,t,gh,qu,exact,near,delay,p[:t+delay+2],tr[:t+delay+2]);return
    cache.setdefault(k,{})[x]=tr
 print('none for',letter,s,gh,qu,exact,near,delay)
if __name__=='__main__':
 for d in [1,0]:
  for l,sg in [('12',1),('12',-1),('1248',1)]:
   strict(l,sg,nmax=9 if l=='1248' else 12,tmax=9,gh=True,qu=l!='12',exact=True,near=True,delay=d)
