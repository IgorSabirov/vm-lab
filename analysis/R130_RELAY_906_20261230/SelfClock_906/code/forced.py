"""A sufficient, partial decoder using E timestamps alone. No T, length, colour, or composition after initialization."""
from layers import *
from clock import move,code,color,free
def read(positions,s,logs):
    # opposite side initially present? Known from initial occupancy only
    joint={(k,i):int(z==3)for k in (0,1)for i,z in enumerate(v for v in positions if v&(k+1))}
    prev={};top={};forced={};diamonds=[]
    def advance(f,r):return tuple(color(move(code(a),r,s))for a in f)
    for t,m in enumerate(logs):
        for i,j in m:
            a,b=(0,i),(1,j)
            u=prev.get(a);v=prev.get(b)
            for k,l in enumerate((a,b)):
                if l in prev:
                    top[l]=advance(top[l],t-prev[l][0])
                else:
                    f=(1,2,3)
                    if s==1:top[l]=advance(f,t) if t else f
                    else:
                        g=advance(f,1)if joint[l]else (2,1,3)
                        top[l]=tuple(color(free(code(r)))for r in g) if t%2 else g
            w=t,a,b,top[a],top[b],u,v
            if u and v:
                # e must be the same event on both sides of the lifted cell.
                e=u[6]
                assert e is v[5]
                if e:
                    D=t-u[0]-v[0]+e[0];assert abs(D)<=2
                    if abs(D)==2:
                        x,y=({2:(1,3),-2:(2,2)} if s==1 else {2:(2,2),-2:(3,1)})[D]
                        for ref,c in ((e,x),(w,y)):
                            for k in (1,2):
                                name=ref[k]
                                initial=ref[k+2].index(c)+1
                                assert forced.setdefault(name,(initial,t))[0]==initial
                        diamonds.append((t,e[0],e[1][1],e[2][1],u[0],v[0],i,j,D,x,y,len(forced)))
            prev[a]=prev[b]=w
    return forced,diamonds
def run(w,s,h):
    z=dense.parse(w);tags=tagged(z);logs=[];truth={}
    for t in range(h):
        y,z=dense.step(z,s)
        logs.append(tuple((i,j)for i,j,*_ in marks(y,s)))
        c,d=tagged(y)
        for i,j in logs[-1]:truth[t,i,j]=int(c[i]),int(d[j])
    forced,ds=read(list(map(int,geom(dense.parse(w)))),s,logs)
    for (i,j),(c,t)in forced.items():assert c==int(tags[i][j])
    for t,te,ai,bj,tu,tv,i,j,D,x,y,n in ds:
        assert truth[te,ai,bj]==(x,x)and truth[t,i,j]==(y,y)
    return forced,ds,logs
if __name__=='__main__':
    dest=Path(sys.argv[1]);ds=[];ss=[]
    for w in balanced+['42DB0','6EC','18052E','1A042D','B45140','B45410']+[word(a)for a in ('UUVVV','UVUVV','UUVVW','UVUVW')]:
        a=set()
        for s in (1,-1):
            f,d,l=run(w,s,260)
            a|=set(f)
            ds.extend([[w,s,*r]for r in d])
            ss.append((w,s,len(f),len([r for r in d if r[8]==2]),len([r for r in d if r[8]==-2]),max([t for c,t in f.values()],default=-1),len(a)if s<0 else ''))
    for name,fields,rows in [('forced','word sign known plus2 minus2 last_new known_both',ss),('extremes','word sign tw te ai bj tu tv i j D colour_e colour_w known',ds)]:
        with (dest/(name+'.csv')).open('w')as o:
            f=csv.writer(o,lineterminator='\n');f.writerow(fields.split());f.writerows(rows)
    print('extreme diamonds checked',len(ds))
