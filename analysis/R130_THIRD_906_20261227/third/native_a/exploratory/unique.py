from search import *
def find(n,tmax=7):
    pool={}
    for u in product("1248",repeat=n):
        if u[0]!='1' or len(set(u))!=4:continue
        w=''.join(u)
        if w!=canon(w):continue
        t=traces(w,1,tmax)
        for k,y in enumerate(t[1:tmax-1],1):
            if e(y) or y.count("6")!=1 or y.count("9")!=1:continue
            for j in range(len(y)):
                z=y[j:]+y[:j]
                if z.startswith('96'):
                    for h in range(2,len(z)):
                        if z[h]!='0': continue
                        key=(k,z[:h]+z[h+1:])
                        if (key,1) in pool:return w,pool[key,1],k,(z,'90'+key[1][1:]),t
                        pool[key,0]=(w,z,t)
                if z.startswith('906'):
                    key=(k,'96'+z[3:])
                    if (key,0) in pool:return w,pool[key,0],k,(z,pool[key,0][1]),t
                    pool[key,1]=(w,z,t)
for n in range(4,10):
    pair=find(n)
    print(n,pair)
    if pair:break
