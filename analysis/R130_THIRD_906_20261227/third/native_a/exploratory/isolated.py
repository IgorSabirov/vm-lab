"""Seek opposite actions of the second channel with all other actions absent."""
from search import *
def seek(n):
    book={}
    for tup in product('1248',repeat=n):
        if tup[0]!='1' or len(set(tup))!=4:continue
        w=''.join(tup)
        if w!=canon(w):continue
        tr=traces(w,1,10)
        for t in range(1,9):
            y=tr[t]
            if e(y) or y.count('0')!=1 or y.count('9')!=1:continue
            a=y.index('9');z=y[a:]+y[:a]
            if z.startswith('906') and e(tr[t+1])=='b':b=1
            elif z.startswith('96') and e(tr[t+1])=='C':b=0
            else:continue
            key=t,z.replace('0','')
            if (key,1-b) in book:
                return (key,book[key,1-b],(tr,z,b))
            book[key,b]=tr,z,b
if __name__=='__main__':
 for n in range(5,11):
    ans=seek(n);print(n,ans,flush=True)
    if ans:break
