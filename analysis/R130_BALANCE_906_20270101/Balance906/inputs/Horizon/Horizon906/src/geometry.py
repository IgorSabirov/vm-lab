"""Read out the lower differences in the unmodified joint geometry."""
from proof import R, F, H, supp, json
from delays import initial

def experience(g,x,y,T,sign,short=False):
    a=R.read(g),R.read(x)
    b=a[0],R.read(y)
    assert initial(a[1])==initial(b[1])
    n=len(g)
    log=[]
    for t in range(T+1):
        m,k=len(a[0]),len(b[0])
        if t<T:assert m==k==n and a[0]==b[0]
        if t==T:assert sorted((m,k))==[n,n+1]
        if not short or t in (0,T-1,T):
            log.append([t*sign,m,k,*map(R.out,(*a,*b))])
        if t==T:break
        c,d=R.step(a,sign),R.step(b,sign)
        assert R.canonical(R.step(c,-sign))==R.canonical(a)
        assert R.canonical(R.step(d,-sign))==R.canonical(b)
        a,b=c,d
    return log

def delay(L):
    g='2'+'0'*(L-1)+'1'
    x='4'+'6'*(L-1)+'8'
    y=x[:-1]+'4'
    T=(L+1)*(1 if L%2 else 2)
    plus=experience(g,x,y,T,1,True)
    minus=experience(g,x,y,1,-1,True)
    assert plus[-1][1:3]==minus[-1][1:3]==[L+2,L+1]
    assert plus[-2][3]==('C' if L%2 else '3')+'0'*L
    if not L%2:
        a=(R.read(g),R.read(x))
        for _ in range(L):a=R.step(a)
        assert R.out(a[0])=="F"+"0"*L and not a[1][0]
    return dict(L=L,plus=plus,minus=minus)

if __name__=='__main__':
    data=dict(columns=['time','n1','n2','g1','w1','g2','w2'],
              static_control=experience('20010','12386','11199',19,1),
              both_moving=experience('30000','16219','21926',46,1),
              arbitrary=[delay(L) for L in [*range(1,33),64,128,256]])
    print(json.dumps(data,indent=2))
