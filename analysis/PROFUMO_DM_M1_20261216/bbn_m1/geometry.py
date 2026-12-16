from wall import *
from scipy.integrate import cumulative_trapezoid
# Physical separations in light-seconds. Gamma converted to natural c=1 seconds^-4.
rows=[]
for tag in ('base','scaled'):
    data=np.genfromtxt(out/('dense_'+tag+'.csv'),delimiter=',',names=True)
    target=next(r for r in csv.DictReader(open(out/'crossings.csv')) if r['tag']==tag and float(r['target'])==.5)
    t0=float(target['time_s']); u=float(target['fdot'])
    speed=float(target['v']); A=float(target['area_c_per_s'])
    for stride in (4,2,1):
        a0=data[data['time_s']<t0][::stride]
        def expand(k):
            return np.r_[a0[k],float(target[k])]
        t,a,v,G=map(expand,['time_s','a','v','Gamma_MeV4'])
        chi=cumulative_trapezoid(v/a,t,initial=0.)
        R=a[-1]*(chi[-1]-chi)
        intensity=(G/hb**4)*(a/a[-1])**3
        V=4*np.pi/3*R**3
        P0=np.exp(-np.trapezoid(intensity*V,t))
        for d in (0.02,.01,.005,.002,.001,.0005,.0002,.0001):
            extra=np.where(d<2*R,np.pi*d*(R**2-d*d/12),V)
            J=np.trapezoid(intensity*extra,t)
            P2=P0*np.exp(-J)
            surface=4*P0*(-np.expm1(-J))/d
            log_surface=4*P0*J/d
            rows.append(dict(tag=tag,stride=stride,r_light_s=d,P0=P0,P00=P2,surface_truth=A,surface_secant=surface,surface_log=log_surface,
                v_true=speed,v_secant=u/surface,v_log=u/log_surface,relative_error=u/log_surface/speed-1))
save('two_point.csv',rows)
r=1-.2928/1.471
print('isolated coexistence: d f/d log(a) at 1/2',3/r-1.5)
for row in rows:
    if row['stride']==1 and row['r_light_s'] in (.01,.0001): print(row)
