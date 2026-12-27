from search import *
def better(n=8,tmax=8,quiet=True):
 book={}
 for tup in product('1248',repeat=n):
   if tup[0]!='1' or not all(i in tup for i in '1248'):continue
   w=''.join(tup)
   if w!=canon(w) or (quiet and e(w)):continue
   tr=traces(w,1,tmax)
   for t in range(1,tmax-2):
     y=tr[t]; z=y+y
     if '96' not in z and '906' not in z:continue
     for l in range(len(y)):
       if z[l:l+2]=='96': m=False; p=canon(z[l:l+len(y)])
       elif z[l:l+3]=='906': m=True;p=canon('96'+z[l+3:l+len(y)])
       else:continue
       key=t,p
       if (key,not m) in book:
         print(n,quiet,key,book[key,not m],tr);return True
       book[key,m]=tr
 return False
if __name__=='__main__':
 for quiet in [True,False]:
  for n in range(4,10):
   if better(n,8,quiet):break
  else:print('none')
