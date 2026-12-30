from family import *
def anchor(s,m,j):
    if s==1:
        return (22+2*m+4*j,(18+2*m+2*j,6,0,2,5),(1,1,1,2,2))
    return (137+2*m+90*j,(93+2*m+60*j,30+2*m+18*j,0,92+2*m+60*j,43+2*m+30*j),(2,1,1,1,2))
def entry(s,m):
    _,x=I.start('233',s);_,x1=I.start('23300',s)
    X=formal((x[0]+2*m,tuple(a+(b-a)*m for a,b in zip(x[1],x1[1])),x[2]))
    a=1637+250*m if s==1 else 3682+112*m
    R,counts,h,e=advance(s,X,a)
    assert R==formal(anchor(s,m,0))
    print('entry',s,m,a,counts,h,e)
def block(s,m,j):
    duration=718+62*m+124*j if s==1 else 6270+68*m+3060*j
    Y=anchor(s,m,j)
    R,counts,h,e=advance(s,formal(Y),duration)
    assert R==formal(anchor(s,m,j+1)),(R,anchor(s,m,j+1))
    print('block',s,m,j,duration,counts,h,e)
    g=sum(counts[:2])-sum(counts[2:])
    assert g==R[0]-Y[0] and len(set(h))==1 and g*h[0]==(124 if s==1 else 3060)
def compose(f,x,y):
    return f.a+f.b*x+f.c*y
def cover(test,*args,depth=0):
    assert depth<100
    try:test(*args)
    except AssertionError as error:
        if not error.args or not isinstance(error.args[0],Linear):raise
        d=error.args[0]
        a,b,c=d.a,d.b,d.c
        x=Linear(0,1,0);y=Linear(0,0,1)
        if b*c<0:
            # Partition x>=y and y>x. Determinants are one.
            parts=[(x+y,y),(x,x+y+1)]
        elif b and (not c or abs(b)>=abs(c)):
            parts=[(0,y),(x+1,y)]
        elif c:
            parts=[(x,0),(x,y+1)]
        else:raise
        for u,v in parts:
            cover(test,*(compose(q,u,v) if isinstance(q,Linear) else q for q in args),depth=depth+1)
if __name__=='__main__':
    for s in (1,-1):
        m=Linear(int(s==-1),1,0)
        cover(entry,s,m)
        cover(block,s,m,Linear(0,0,1))
