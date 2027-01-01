"""Stationary global SAdS5 only. Unit of time and radius is the AdS radius R."""
import csv,json,sys
from pathlib import Path
import sympy as s
from mpmath import mp
out=Path(sys.argv[1])
z,x,b=s.symbols('z x b', positive=True)
checks={}
def check(label,expr):
    d=s.factor(s.simplify(expr))
    assert d==0,(label,d)
    checks[label]=str(d)
f0=1+z*z-b/z**2
u=s.solve(f0.subs(z,x),b)[0]
f=f0.subs(b,u)
k=s.factor(f.diff(z).subs(z,x)/2)
T=k/(2*s.pi) # T R
check('surface gravity',k-2*x-1/x)
S=s.pi*x**3 # S/N^2
E=s.Rational(3,4)*u # (E-E_AdS)R/N^2
F=s.factor(E-T*S)
check('first law',E.diff(x)-T*S.diff(x))
check('free energy',F-x*x*(1-x*x)/4)
check('HP strong density',E.subs(x,1)/(2*s.pi**2)-s.Rational(3,4)/s.pi**2)
H=f0/z**2
zc=s.solve(H.diff(z),z)[0]
check('null orbit',zc**2-2*b)
check('negative curvature',H.diff(z,2).subs(z,zc)+1/b**2)
check('thermal AdS has no finite light ring',H.subs(b,0).diff(z)+2/z**3)
w2=s.factor(H.subs(z,zc).subs(b,u))
check('orbital frequency',w2-1-1/(4*u))
check('K vs Omega',k**2-4*(1+x**2)*w2)
check('decreasing frequency squared',w2.diff(x)+(2*x*x+1)/(2*x**3*(1+x*x)**2))
check('outside',zc.subs(b,u)**2-x**2-x**2*(1+2*x**2))
check('phase side',(w2-s.Rational(9,8))*8*u-(1-x**2)*(x**2+2))
roots=sorted(s.solve(k-3,x))
assert roots==[s.S.Half,s.S.One]
check('ratio squared',w2.subs(x,roots[0])/w2.subs(x,roots[1])-s.Rational(8,5))
with (out/'branches.csv').open('w') as fp:
    wr=csv.writer(fp)
    wr.writerow(['x','mu/R^2','kappa R','T R','delta E R/N^2','delta F R/N^2','sign C','rLR/R','OmegaLR R','numeric OmegaLR R'])
    for v,expected in zip(roots,[-1,1]):
        sign=s.sign((E.diff(x)/T.diff(x)).subs(x,v))
        assert sign==expected
        w=s.sqrt(w2.subs(x,v))
        vals=[v,u.subs(x,v),k.subs(x,v),T.subs(x,v),E.subs(x,v),F.subs(x,v),sign,zc.subs(b,u).subs(x,v),w,w.evalf(15)]
        print('branch:',*vals)
        wr.writerow(vals)
P=s.log((z-1)/(z+1))/6+s.sqrt(2)*s.atan(z/s.sqrt(2))/3
check('null time primitive',P.diff(z)-1/f.subs(x,1))
check('leading reflection delay',s.limit(2*(z-1)/f.subs(x,1),z,1,dir='+')-s.S.One/3)
(out/'identities.json').write_text(json.dumps(checks,indent=2)+'\n')
mp.dps=60
def G(y):
    if y==mp.inf: return mp.pi/(3*mp.sqrt(2))
    return mp.log((y-1)/(y+1))/6+mp.sqrt(2)*mp.atan(y/mp.sqrt(2))/3
def invf(y):
    return 1/(1+y*y-2/(y*y))
with (out/'times.csv').open('w') as fp:
    wr=csv.writer(fp)
    wr.writerow(['path','epsilon','t/R_primitive','t/R_quadrature','absolute_error','relative_error','tolerance_abs','status'])
    for power in [0,1,2,3,4]:
        ep=mp.mpf(10)**(-power)
        a,c=(mp.mpf(1)+ep,mp.mpf(2)) if power else (mp.mpf(2),mp.inf)
        val=2*(G(c)-G(a))
        quad=2*mp.quad(invf,[a,c])
        err=abs(val-quad)
        assert err<mp.mpf('1e-40')
        vals=['inner' if power else 'outer',str(ep) if power else 'NA',str(val),str(quad),str(err),str(err/val),'1e-40','PASS']
        print(vals[0],vals[1],mp.nstr(val,14),mp.nstr(err,5))
        wr.writerow(vals)
