"""One polynomial for the centered third moment and the second-step mean."""
import numpy as np
from sympy import symbols, expand, factor, Rational, cancel
t,x=symbols('t x')

def triplets(law,q):
    # q=256 all lower words; q=16 empty lower word.
    k=64 if q==256 else 16
    v=np.arange(k,dtype=np.int64)
    w=np.array([3**(int(j)>>4).bit_count() for j in v],dtype=np.int64)
    def recol(s,sign):
        # lookup in the three occupied colours for each port
        out=s.copy()
        for j in range(len(s)):
            a,b=j&5,j&10
            if law=='G' and a and b:
                a=(1,4,5)[((1,4,5).index(a)+sign)%3]
                b=(2,8,10)[((2,8,10).index(b)+sign)%3]
            else:
                a={1:4,4:1}.get(a,a)
                b={2:8,8:2}.get(b,b)
            out[j]=a+b+(j&48)
        return out
    def split(y): return ((y==3)|(y==12)).astype(np.int64)
    def join(y,z): return (((y==1)&(z==2))|((y==8)&(z==4))).astype(np.int64)
    def L(y):return ((y==1)|(y==8)).astype(np.int64)
    def R(y):return ((y==2)|(y==4)).astype(np.int64)
    def sc(y,z):return split(y)-join(y,z)
    a,b,c=v[:,None,None],v[None,:,None],v[None,None,:]
    u=recol(v,-1)
    h=(u[:,None]&21)|(u[None,:]&42) # incoming A from left
    g=recol(v,1)[(v[:,None]&42)|(v[None,:]&21)] # A from right
    psi=sc(h[:,:,None],h[None,:,:])-sc(g[:,:,None],g[None,:,:])
    weight=psi*w[a]*w[b]*w[c]
    exp=split(a)+split(b)+split(c)-join(a,b)-join(b,c)
    B=[]
    for y in (1,L(c)+R(a),L(c)*R(a),join(c,a)):
        d=weight*y
        B.append(sum(int(d[exp==j].sum())*t**j for j in range(-1,4)))
    exp2=split(a)+split(b)-join(a,b)-join(b,a)
    psi2=psi[v[:,None],v[None,:],v[:,None]]
    d2=psi2*w[:,None]*w[None,:]
    W2=sum(int(d2[exp2[:,:,0]==j].sum())*t**j for j in range(-1,3))
    return W2,B

def analytics(law,q):
    W2,(b0,b1,b2,b3)=triplets(law,q)
    a=q+2*(t-1)
    d=1/t-1
    print('law',law,'alphabet',q,'W2',factor(W2))
    print('B',*[factor(i) for i in [b0,b1,b2,b3]])
    den=1-x*a-2*d*x*x
    W=cancel(x**2*W2+x**3*(d*b3+(b0+d*x*b1+d*d*x*x*b2)/den))
    print('W(x,t)',factor(W))
    print('D2 generating function',factor(W.subs(t,x)))
    print('C3 generating function',factor(3*W.diff(t,2).subs(t,1)))
    print('D2 limit',factor(((1-q*x)*W.subs(t,x)).cancel().subs(x,Rational(1,q))))
    return W
if __name__=='__main__':
    for q in (256,16):
        for law in 'GS': analytics(law,q)
