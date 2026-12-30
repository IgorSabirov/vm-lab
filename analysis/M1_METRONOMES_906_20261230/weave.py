"""Only state, with no adjacency, number of copies or time variable."""
from math import sin,cos,atan2,hypot,pi,fsum
def field(u):
    n=len(u)
    c,s=[cos(t) for t in u],[sin(t) for t in u]
    x,y=fsum(c)/n,fsum(s)/n
    return hypot(x,y),[y*a-x*b for a,b in zip(c,s)]

def T(history,k):
    u,v=history
    return v,[x+k*a for x,a in zip(v,field(u)[1])]

def orbit(history,k):
    while True:
        yield history
        history=T(history,k)
