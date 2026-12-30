"""Charged-current phase space and tabulated electron neutrino spectrum."""
from core import *
from scipy.special import expit
from scipy.interpolate import interp1d
from primat.constants import CONST
from primat.weak_rates import corrections as W
class Config:
    def __init__(self,corr):
        self.radiative_corrections=self.finite_mass_corrections=corr
        self.xi_nu_e=0.;self.use_numba=False;self.resolved_data_dir='.'
    def __getattr__(self,k):return getattr(CONST,k)
ME=CONST.me;K=CONST.MeV_to_Kelvin;TAU=879.4
sd=ROOT/'transport'
nt=np.loadtxt(sd/'NEVOPRIMAT.csv',delimiter=',')
Y=np.loadtxt(sd/'NEVOGrid.csv',delimiter=',')
XX=np.log(nt[:,0]); TT=ME*nt[:,1]/nt[:,0]
assert nt.shape==(600,86) and len(Y)==80
fi=CubicSpline(np.log(TT[::-1]),nt[::-1,:5])
fd=CubicSpline(XX,nt[:,6:])
@lru_cache(None)
def fn(corr=True):return W.ComputeFn(Config(corr))
def cache(T,typ):
    tag,th={'std':('aa316','47bc2'),'hi':('7e3a','cfdb'),'id':('c517','919d')}[typ]
    a,b,c=np.loadtxt(next(sd.glob('nTOp_'+tag+'*.txt'))).T
    def f(r):
        i=r>0
        return np.where(T*K>=min(a[i]),np.exp(CubicSpline(np.log(a[i]),np.log(r[i]))(np.log(np.maximum(T*K,min(a[i]))))),0.)
    return np.stack([f(b),f(c)],axis=1)
def thermal(T,typ='hi'):
    th={'std':'47bc2','hi':'cfdb','id':'919d'}[typ]
    h=np.loadtxt(next(sd.glob('nTOp_thermal_'+th+'*.txt')))
    return np.where((T*K>=10**8.2)[:,None],interp1d(h[:,0],h[:,1:],kind='cubic',axis=0,fill_value='extrapolate')(T*K),0.)/fn()
def neutrino(T):
    x,z,ze,mu,tau=fi(np.log(np.clip(T,TT[-1],TT[0]))).T
    return x,z,ze,((ze**4+mu**4+tau**4)/3)**.25
def getshape(T,linear=False):
    x,z,ze,bar=neutrino(T)
    y=np.log(np.clip(x,nt[0,0],nt[-1,0]))
    df=fd(y)
    if linear:df=interp1d(XX,nt[:,6:],axis=0)(y)
    cubic=CubicSpline(Y,df,axis=1).c.transpose(0,2,1)
    # Represent f(y)=(1+df(y))*FD(y). Compute energy on the support of the data.
    def interp(y):
        j=np.clip(np.searchsorted(Y,y)-1,0,len(Y)-2);dx=y-Y[j];row=np.arange(len(T))[:,None]
        if linear:return df[row,j]+dx*(df[row,j+1]-df[row,j])/(Y[j+1]-Y[j])
        aa=cubic[:,row,j]
        return ((aa[0]*dx+aa[1])*dx+aa[2])*dx+aa[3]
    u,w=np.polynomial.legendre.leggauss(8);a=np.diff(Y)/2
    knots=(Y[:-1,None]+a[:,None]*(1+u)).ravel();weights=(a[:,None]*w).ravel()*knots**3
    vals=interp(knots[None,:])
    I=7*np.pi**4/120*ze**4
    # Project the residual onto zero energy by a small FD temperature tangent.
    uz=knots[None,:]/ze[:,None];fg=expit(-uz)
    un=(vals+1)*expit(-knots)-fg
    coeff=(un@weights)/((fg*(1-fg)*uz)@weights)
    return ze,bar,interp,coeff,((un-coeff[:,None]*(fg*(1-fg)*uz))@weights)/I
def physics(T,ratio,nodes=160,dist=False,corr=True,style='cubic',amplitude=1.,parts=False):
    cfg=Config(corr)
    ctx=W._build_rate_context([T,T*ratio],cfg)
    W._GL_NODES,W._GL_WEIGHTS=np.polynomial.legendre.leggauss(nodes)
    dfd=None
    mom=np.zeros_like(T)
    if dist:
        ze,bar,interp,coeff,mom=getshape(T,style=='linear')
        def dfd(en,x,znu,sgn):
            u=np.abs(en)*znu;y=u*ze[:,None];fg=expit(-u)
            raw=(1+interp(y))*expit(-y)-fg
            if style!='linear':raw-=coeff[:,None]*u*fg*(1.-fg)
            allowed=(y>=Y[0])&(y<=Y[-1])&(T[:,None]>=TT[-1])
            return np.where(allowed,np.sign(en)*raw*np.broadcast_to(amplitude,T.shape)[:,None],0.)
        dfd.vectorized=True
    data={}
    for j,sign in enumerate([1,-1]):
        cs=W._correction_terms(ctx,T*K,sign,dfd,None)
        for name,v in cs:
            if name not in data:data[name]=np.empty((len(T),2))
            data[name][:,j]=v/fn(corr)
    if parts:return data
    return sum(data.values())
def safeweak(a,th):
    # At very low T a cubic spline on tiny positive CCRTh_pn knots can undershoot.
    s=(a+th)/TAU
    assert np.all(s[:,0]>0) and s[:,1].min()>-1.e-18
    return np.maximum(s,1.e-25)
