from analyze import *
def trace2(w,s,m):
    z=dense.parse(w)
    raw=[]
    for j in range(m):
        y,z=dense.step(z,s)
        t=j if s>0 else -j-1
        E,T,A=key(y,s)
        c=state(y)
        for i,k in E:
            raw.append((t,i,k,10*c[i]+c[k+3]))
    return raw
def model(w,M=48):
    raw=sorted(trace2(w,1,M)+trace2(w,-1,M))
    succ={};last={}
    for t,i,j,c in raw[::-1]:
        e=t,i,j,c
        succ[e]=last.get(i),last.get(j+3)
        last[i]=last[j+3]=e
    def diag(e):
        u,v=succ[e]
        if u==None or v==None:return
        d=succ[u][1];assert d==succ[v][0]
        return d
    def tri(e):
        return e[0],str(e[1])+str(e[2]),e[3]
    for e in raw:
        if e[-1]!=33:continue
        d=diag(e)
        if not d or d[-1]!=11:continue
        a=diag(d)
        if not a:continue
        u,v=succ[e];b,c=succ[d]
        assert u[-1]==13 and v[-1]==31
        assert b[0]>d[0]and c[0]>d[0]
        delta=a[0]-b[0]-c[0]+d[0]
        assert delta in (0,1,2) and (delta==0)==(a[3]==22)
        yield [w,*tri(e),*tri(u),*tri(v),*tri(d),*tri(b),*tri(c),*tri(a),delta]
if __name__=='__main__':
    with (Path(sys.argv[1])/'diamonds.csv').open('w')as file:
        writer=csv.writer(file,lineterminator='\n')
        writer.writerow(['word']+[p+'_'+k for p in 'euvdbcz'for k in ('t','pair','colours')]+['D'])
        for w in ('42DB0','6EC','7BC','B7C','3DE','F4128','DE12','96F','18052E','1A042D','3CF','3ED'):
            z=list(model(w,260))
            if w=='42DB0':assert {r[-1]for r in z if r[2]=='21'and r[-4]<0}=={0,1,2}
            if w=='6EC':assert {r[-1]for r in z if r[2]=='01'and r[1]>=0}=={0,1,2}
            writer.writerows(z)
