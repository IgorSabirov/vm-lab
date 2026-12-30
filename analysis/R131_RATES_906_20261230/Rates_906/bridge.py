"""Original PRIMAT network kernel on R131's fixed background. No native background solve."""
from base import *
from paired.kernel import get_kernel
from scipy.integrate import solve_ivp
k=get_kernel()
rho0,T0=np.fromstring(Path('inputs.dat').open().readline(),sep=' ')[:2]
y0=np.load('data/linx.npz')['Y'][0]
Wgrid,wn,wp=np.loadtxt('data/control_control_weak.csv',skiprows=1,delimiter=',').T.copy()
coeff=rho0*(.02230/.02242)/4.5425e-8**3
def run(job):
    name,table,q,tol,method,key,shift=job
    tb,rscale,wscale=vary(table,key,shift)
    m,f=scenarios(q)[name]
    ref,hist=call(m,q,tb,f,trace=True,r=rscale,lo=0,hi=10000,W=wscale)
    xgrid=hist[:,0].copy()
    forward,abc=e.variants[tb] if isinstance(tb,str) else tb;r=np.empty(26)
    def evaluate(x):
        i=min(len(xgrid)-1,max(0,int(xgrid.searchsorted(x,side='right'))-1))
        u,v,tl,tr,al,ar,dtl,dtr,dal,dar,A,_=hist[i]
        z=(x-u)/(v-u)
        # Use the two one-sided expansion derivatives of THIS element.
        a=(1-z)**2*((1+2*z)*al+z*(v-u)*dal)+z*z*((3-2*z)*ar+(z-1)*(v-u)*dar)
        rho=coeff*math.exp(3*(A-a))
        # dt/dx has nonzero slope. Use the derivative of the Hermite time cubic.
        dt=6*z*(1-z)*((tr-tl)/(v-u))+(1-z)*(1-3*z)*dtl+z*(3*z-2)*dtr
        t=math.exp(-x)
        r[0]=np.interp(t*T0,Wgrid,wn);r[1]=np.interp(t*T0,Wgrid,wp)
        r[:2]*=wscale
        if not nuc:r[2:]=0.
        else:
            T=t*100;j=int(e.grid.searchsorted(T))-1
            u=e.grid[j];v=e.grid[j+1]
            r[2::2]=forward[:,j]+((T-u)/(v-u))*(forward[:,j+1]-forward[:,j])
            r[3::2]=r[2::2]*abc[0]*T**abc[1]*np.exp(abc[2]/T)
            r[3]*=rscale
        return dt,rho
    def rhs(x,y):
        dt,rho=evaluate(x)
        return dt*k.rhs(y,rho,r)
    def jac(x,y):
        dt,rho=evaluate(x)
        return dt*k.jacobian(y,rho,r)
    agebreaks=[0.,xgrid[np.argmax(hist[:,11]>0)],hist[-1,1]]
    # QD is discontinuous when the external pulse is released.
    if m==0:agebreaks.insert(-1,hist[np.argmin(abs(hist[:,3]-c.ref)),1])
    nfev=0;mass=0.;y=y0
    for i,(x1,x2)in enumerate(zip(agebreaks,agebreaks[1:])):
        nuc=i>0
        sol=solve_ivp(lambda t,y:rhs(x1+t,y),(0.,x2-x1),y,method=method,rtol=tol,atol=tol*np.array([1e-10,1e-8,1e-11,1e-12,1e-12,1e-10,1e-17,1e-17]),jac=lambda t,y:jac(x1+t,y))
        assert sol.success,(sol.message,i,x1,sol.t[-1],sol.y[:,-1])
        y=sol.y[:,-1];mass=max(mass,float(np.max(abs(np.array([1,1,2,3,3,4,7,7])@sol.y-1))))
        nfev+=sol.nfev
    alt=np.array([1e5*y[2]/y[1],4*y[5],1e10*(y[6]+y[7])/y[1]])
    z=delta(alt,ref)
    print(job,nfev,z,mass,flush=True)
    return dict(name=name,mask=m,F=f,table=table,key=key,shift=shift,q=q,method=method,rtol=tol,nfev=nfev,mass=mass,**vec(alt,pre='PR_'),**vec(ref[:3],pre='A_'),**vec(z))
if __name__=='__main__':
    if len(sys.argv)>1:run(('QD','L',3200,float(sys.argv[1]),sys.argv[2],'base',0.))
    else:
        jobs=list(product(['QD','H','M','MH','VQMH','VQMH_dose','VQMH_neff'],'L',[3200],[1.e-9,3.e-11],['BDF']))
        jobs+=list(product(['QD','MH','VQMH_neff'],'R',[3200],[3.e-11],['BDF']))
        jobs=[j+('base',0.) for j in jobs]
        for key in ['ddHe3n','ddtp','photo','tau']:
            for h in ([.25,.125] if key.startswith('dd') else [.001,.0005]):
                for sign in [1,-1]:jobs.append(('QD','L',3200,3.e-11,'BDF',key,h*sign))
        with ProcessPoolExecutor(int(os.getenv('JOBS','2')))as pool:write('bridge',pool.map(run,jobs))
