from itertools import product
from collections import defaultdict
def canon(w):
    return min(w[i:]+w[:i] for i in range(len(w))) if w else ''
def empty(w):return canon(w.replace('0',''))
def Q(w,sg):
    a,b=(5,10) if sg>0 else (10,5)
    return canon(''.join(format((int(x,16)&b)+(int(y,16)&a),'X') for x,y in zip(w,w[1:]+w[:1])))
def I(w):
    if (w[-1]+w[0]) in ['12','84']:w=w[-1]+w[:-1]
    return canon(w.replace('3','!').replace('C','?').replace('12','3').replace('84','C').replace('!','12').replace('?','84'))
def e(w):
    return ''.join('3' for x in w if x=='3')+''.join('C' for x in w if x=='C')+'a'*(w+w[0]).count('12')+'b'*(w+w[0]).count('84')
def traces(w,sg,steps):
    out=[w]
    for k in range(steps):
        w=Q(I(w),sg);out.append(w)
    return out
def search(letter,sign,startmax=9,quiet=True,nofuture=0):
 for n in range(3,startmax+1):
    book=defaultdict(list)
    for tup in product(letter,repeat=n):
        if not all(i in tup for i in letter):continue
        w=''.join(tup)
        if w!=canon(w) or quiet and e(w):continue
        sig=tuple(w.count(i) for i in letter)
        tr=traces(w,sign,8)
        for t in range(1,7-nofuture):
            if '0' not in tr[t] or not any(e(x) for x in tr[:t]): continue
            if any(e(x) for x in tr[t:t+nofuture]):continue
            key=(sig,t,len(tr[t]),empty(tr[t]))
            for h in book[key]:
                if tr[t]==h[t] or e(h[t+nofuture])==e(tr[t+nofuture]):continue
                if e(h[t+nofuture])=='' or e(tr[t+nofuture])=='':continue
                print(n,letter,sign,quiet,nofuture,t,h, tr);return
            book[key].append(tr)
 print('no result',letter,sign,quiet,nofuture)
if __name__=='__main__':
 for x in ['12','1248']:
  for sign in [1,-1]:
   for quiet in [True,False]:
    if x=='12' and quiet:continue
    for gap in range(3):
     search(x,sign,10 if x=='12' else 7,quiet,gap)
