"""Read each sharp mask delay with the first compatible pair of upper ports."""
from delay import R,here,counts,pi5,bits,itertools,json,support,F
def find(s,T,x,y):
    if s==1:step=F
    else:step=lambda w:R.D(R.Q(w,-1),-1)
    u,v=R.read(x),R.read(y)
    states=[]
    for t in range(T+1):
        assert (support(u)==support(v))==(t<T)
        states.append([s*t,R.out(u),R.out(v),format(support(u),'05b')[::-1],format(support(v),'05b')[::-1]])
        u,v=step(u),step(v)
    for check,(a,b,i,j) in enumerate(itertools.product((1,4,5),(2,8,10),range(5),range(5)),start=1):
        g=tuple(a*(k==i)+b*(k==j) for k in range(5))
        u,v=(g,R.read(x)),(g,R.read(y))
        trace=[[0,*map(R.out,(*u,*v))]]
        for t in range(1,T+2):
            u,v=R.step(u,s),R.step(v,s)
            trace.append([s*t,*map(R.out,(*u,*v))])
            if len(u[0])!=5 or len(v[0])!=5:
                if t==T+(s>0) and len(u[0])!=len(v[0]):
                    return dict(upper=R.out(g),trial=check,lengths=[s*t,len(u[0]),len(v[0])],free=states,joint=trace)
                break
    raise RuntimeError('No upper found')
out={}
for section in json.load(open(here/'results/delay.json'))['n5']:
    s=section['sign']
    out[s]={k:find(s,T,x,y) for k,(T,x,y,*_) in section['max_with_witness'].items()
            if k not in ('none','MCRHPi_rail_totals')}
print(json.dumps(out,indent=2))
