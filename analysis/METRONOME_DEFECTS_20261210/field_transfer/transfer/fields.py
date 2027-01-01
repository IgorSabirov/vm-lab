"""Hamiltonian evolution of two labeled sine-Gordon parent kinks and a daughter field."""
import math
import numpy as np

PARENT_WEIGHT=24.
OFFSET=7.5
SPEED=.65
CUT=36.
TAU=2*np.pi


def initial(x, mode):
    fields=np.zeros((3,len(x)))
    momenta=np.zeros_like(fields)
    for i, center in enumerate((-OFFSET,OFFSET)):
        if (mode=='left' and i==1) or (mode=='right' and i==0):
            continue
        vel=SPEED*(1 if i==0 else -1)*(-1 if mode=='recede' else 1)
        gamma=1/math.sqrt(1-vel**2)
        z=gamma*(x-center)
        fields[i]=4*np.arctan(np.exp(z))
        momenta[i]=-2*vel*gamma/np.cosh(z)
        fields[i,[0,-1]]=[0.,TAU]
        momenta[i,[0,-1]]=0
    return fields,momenta


def accelerations(y,dx,g,mu,feedback):
    a,b,c=y
    Pa=np.sin(a/2)**2
    Pb=np.sin(b/2)**2
    lap=np.zeros_like(y)
    lap[:,1:-1]=(y[:,2:]+y[:,:-2]-2*y[:,1:-1])/dx**2
    sa,sb=np.sin(a),np.sin(b)
    factor=.5*g/PARENT_WEIGHT*np.sin(c/4) if feedback else 0.
    lap[0]+=sa*(-1+factor*Pb)
    lap[1]+=sb*(-1+factor*Pa)
    lap[2]+=-mu**2*np.sin(c)+.25*g*Pa*Pb*np.cos(c/4)
    lap[:,[0,-1]]=0
    return lap


def roots(x,y,value):
    u=y-value
    indices=np.flatnonzero((u[:-1]>=0)!=(u[1:]>=0))
    return x[indices]-u[indices]*(x[indices+1]-x[indices])/(u[indices+1]-u[indices])


def observables(x,y,p,g,mu):
    dx=x[1]-x[0]
    a,b,c=y
    Pa,Pb=np.sin(a/2)**2,np.sin(b/2)**2
    overlap=Pa*Pb
    E=dx*(.5*np.sum(p*p,axis=1)+.5*np.sum((np.diff(y,axis=1)/dx)**2,axis=1))
    E+=dx*np.sum(1-np.cos(y),axis=1)*[1.,1.,mu**2]
    Ea,Eb,Ec=E*np.array([PARENT_WEIGHT,PARENT_WEIGHT,1.])
    interaction=-g*dx*np.sum(overlap*np.sin(c/4))
    massflux=dx*np.sum(p[2]*.25*g*overlap*np.cos(c/4))
    w=roots(x,c,np.pi)
    # Rightmost pi crossing is meaningful for the symmetric positive pair; count crossings separately.
    right=float(w[-1]) if len(w) else np.nan
    grad=np.gradient(c,dx)
    proper_slope=abs(np.interp(right,x,grad)) if len(w) else np.nan
    qa=roots(x,a,np.pi)
    qb=roots(x,b,np.pi)
    return dict(E=float(Ea+Eb+Ec+interaction),EA=float(Ea+Eb),EB=float(Ec),Eint=float(interaction),
                overlap=float(max(overlap)),O_integral=float(dx*np.sum(overlap)),power=float(massflux),
                center_turns=float(c[len(x)//2]/TAU),max_B=float(max(c)),min_B=float(min(c)),
                walls=int(len(w)),wall=right,slope=float(proper_slope),
                parent_a=float(qa[0]) if len(qa) else np.nan,parent_b=float(qb[0]) if len(qb) else np.nan,
                parent_a_count=len(qa),parent_b_count=len(qb))



def evolve(dx,box,g,mu,mode,end,save_profiles=False,checkpoint=None):
    n=round(2*box/dx)
    x=np.linspace(-box,box,n+1)
    if mode=='fork':
        y,p=tuple(z.copy() for z in checkpoint)
        start=CUT
    else:
        y,p=initial(x,mode)
        start=0.
    coupling=0. if mode in ('fork','zero') else g
    nsub=math.ceil(.25/(.24*dx))
    dt=.25/nsub
    accel=accelerations(y,dx,coupling,mu,mode!='oneway')
    rows=[]
    snaps={}
    seed=None
    for i in range(round((end-start)/dt)+1):
        t=start+i*dt
        if i%nsub==0:
            t=start+.25*(i//nsub)
            rows.append(dict(t=t,**observables(x,y,p,coupling,mu)))
            if t==CUT:
                seed=(y.copy(),p.copy())
            if save_profiles and (i%(4*nsub)==0 or t in (CUT,end)):
                snaps[round(t,8)]=y.copy()
        if i==round((end-start)/dt):
            break
        p+=.5*dt*accel
        y+=dt*p
        accel=accelerations(y,dx,coupling,mu,mode!='oneway')
        p+=.5*dt*accel
    return dict(rows=rows,profiles=snaps,checkpoint=seed,x=x,dt=dt)
