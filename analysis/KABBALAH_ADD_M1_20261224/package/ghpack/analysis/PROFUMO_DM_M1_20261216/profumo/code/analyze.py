"""Formula audit of selected claims from DOI 10.1103/nk1q-5k51.
Run via reproduce.sh. Never imports the external source examples.
"""
from pathlib import Path
import sys, csv, json
from math import exp, log, log1p, hypot, sinh, isclose
from sensitivity import derivative, summary, bg_sr, bracketed_root

data = Path(__file__).resolve().parents[1] / 'inputs'
out = Path(sys.argv[1])
bench = {r['id']: r for r in csv.DictReader((data/'benchmarks.csv').open())}
def save(name, rows):
    with (out / (name+'.csv')).open('w', newline='') as stream:
        writer=csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

def assert_near(x,y):
    if not isclose(x,y,abs_tol=1e-8,rel_tol=1e-6): raise ArithmeticError((x,y))

# Dimensionless shapes. Additive constants of log Y cancel. No absolute fit implied.
def Lfree(e,v): return 4.5*log(e)-2*log(v)
def Lmd(m,s): return 1.5*log(m)+5*log(s)-.147/s**(4/3)
def H(r,d): return 1.024*r**.692*(1+d)**(.883*r)
def dH(r,d): return H(r,d)*(.692+.883*r*log1p(d))
def LF(t,r,d): return log(t/(.84*.75e-9))-H(r,d)
def LB2(m,k,xf=25,mh=125):
    se = 4*m*m*(1+1.5/xf)
    return 2*log(m/k)+log((se-mh**2)**2+(.00407*mh)**2)
def slopeB2(m,xf=25,mh=125):
    se = 4*m*m*(1+1.5/xf)
    return 2+4*se*(se-mh**2)/((se-mh**2)**2+(.00407*mh)**2)
maps = {
    'DW':(Lfree,lambda e,v:(4.5,-2.)),
    'DW_fixed':(lambda e:Lfree(e,(e**5/2.435e18)**.25),lambda e:(2.,)),
    'MD':(Lmd,lambda m,s:(1.5,5+.196/s**(4/3))),
    'B1':(lambda m,k:2*log(m/k),lambda m,k:(2.,-2.)),
    'B2':(LB2,lambda m,k:(slopeB2(m),-2.)),
    'B4':(lambda m,y:log(m*y**2),lambda m,y:(1.,2.)),
    'B5':(lambda m,r:log(m*r),lambda m,r:(1.,1.)),
    'B7':(lambda f:1.19*log(f/5e10),lambda f:(1.19,))}
for name,d in [('F05',.05),('F10',.1),('text72',.5),('target',.5)]:
    maps[name]=(lambda t,r,d=d:LF(t,r,d),lambda t,r,d=d:(1.,-dH(r,d)))
t=1e6
root=bracketed_root(lambda r:LF(t,r,.5),3.,8.)
assert_near(LF(t,root,.5),0.)
extra={'text72':(t,8.),'target':(t,root)}
refxt={'text72':('265','approx'),'target':('','exploratory')}
def params(key):
    if key in extra: return extra[key]
    return tuple(float(bench[key][c]) for c in ('x1','x2') if bench[key][c])

pairs=[]; diffs=[]; fopt=[]
for key in list(bench)+list(extra):
    x=params(key)
    if key in refxt: pub,mode=refxt[key]
    else: pub,mode=bench[key]['BG_III'],bench[key]['mode']
    if key in ('B3','B6'):
        value = 26*x[1]/x[0] if key=='B3' else 1.19
        component= 'Delta_Mnlsp' if key=='B3' else 'Delta_fa'
        reference= '48.0' if key=='B3' else '1.2'
        pairs.append(dict(id=key,metric=component,scope=mode,published=reference,analytic=value,
             central_1e_4='',abs_diff=abs(value-float(reference)),rel_diff=abs(value/float(reference)-1),
             rounding_tol=.05,verdict='partial_only' if key=='B6' else 'approx_54_differs_from_III'))
        continue
    fn, exact = maps[key]
    ga=exact(*x)
    for h in (1e-3,1e-4,1e-5,1e-6):
        g=derivative(fn,x,h)
        if h==1e-4: standard=g
        for i,(v,a) in enumerate(zip(g,ga)):
            err=abs(v-a)
            diffs.append(dict(id=key,component=i+1,h=h,exact=a,central=v,abs_error=err,relative_error=err/abs(a),
                              within_tolerance=err<=1e-8+1e-6*abs(a)))
            if h==1e-4 and key!='B2': assert_near(v,a)
    for j,metric in enumerate(('BG','SR')):
        if j==1 and key in extra: continue
        p=pub if j==0 else bench[key]['SR_III']
        a=summary(ga)[j]
        delta=abs(a-float(p)) if p else ''
        tol=.5*10**(-len(p.partition('.')[2])) if mode=='map' else ''
        check=('agree' if delta<=tol else 'rounding_mismatch') if mode=='map' else mode
        pairs.append(dict(id=key,metric=metric,scope=mode,published=p,analytic=a,
                          central_1e_4=summary(standard)[j],abs_diff=delta,
                          rel_diff=delta/float(p) if p else '',rounding_tol=tol,verdict=check))
    if key in ('F05','F10','text72','target'):
        d={'F05':.05,'F10':.10}.get(key,.50)
        r=x[1]
        fopt.append(dict(id=key,T_GeV=x[0],r=r,delta_c=d,fit_domain=.4<=d<=2/3 and 3<=r<=8,
                         exponent=H(r,d),Delta_r=dH(r,d),f_hybrid=exp(fn(*x)),ln_f_hybrid=fn(*x)))
save('comparison',pairs)
save('convergence',diffs)
save('fopt',fopt)

# A probe of B2's dependence on extra digits. No point is fitted.
samples=[]
for mh in (125.,125.1,125.25):
    for m in (60.65,60.68,60.7,60.72,60.749):
        a=slopeB2(m,25,mh)
        b=derivative(lambda u:LB2(u,.026,25,mh),[m],1e-4)[0]
        samples.append(dict(Mh_GeV=mh,Ms_GeV=m,xF=25,signed_exact=a,signed_h1e_4=b))
save('B2_illustrative',samples)
widths=[]
for k in ('DW','DW_fixed','B1','B4','B5','B7'):
    p=summary(maps[k][1](*params(k)))[0]
    widths.append(dict(id=k,dominant_power=p,published_percent=bench[k]['eps_III_pct'],
        down_pct=100*(1-2**(-1/p)),up_pct=100*(2**(1/p)-1),
        exact_half_span_pct=100*sinh(log(2)/p),log_linear_pct=100*log(2)/p))
save('widths_at_center',widths)
# Structural test for Eqs. 14,17, no external normalization.
A=derivative(Lfree,(2.4e6,2000.))
B=derivative(lambda e,v:log(e**3/v**4),(2.4e6,2000.))
det=A[0]*B[1]-A[1]*B[0]
assert_near(det,-12)
rows=[]
for r in (.95,.99,1.,1.01,1.05):
    b=r**(9/4)
    f=r**4.5/b**2
    mass=r**3/b**4
    assert_near(f,1); assert_near(mass,r**-6)
    rows.append(dict(eta_ratio=r,Vb_ratio=b,f_ratio=f,M_ratio=mass,M_change_pct=100*(mass-1)))
save('DW_same_fraction',rows)
if bg_sr(lambda x:2.,(1.,))[1]!=(0.,0.,None):raise ArithmeticError('constant')
assert_near(bg_sr(lambda x:x**2,(7.,))[1][0],2.)
try: bg_sr(lambda x:x-1,[1.])
except ValueError: pass
else: raise ArithmeticError('zero output accepted')
# x and z=exp(x) describe exactly the same preparations.
z=exp(35.)
gx=bg_sr(lambda x:exp(35-x),(35.,))[0][0]
gz=bg_sr(lambda y:z/y,(z,))[0][0]
assert_near(gx,-35);assert_near(gz,-1);assert_near(gx,gz*35)
# Explanatory only. No M1 dynamics run.
ex=dict(log_det_dw=det,slope_original=gx,slope_new=gz,chart_log_jacobian=35,
        B3_printed_eq54=26*1.0515,B3_at_delta_log_jacobian=1.0515/.0515,
        B3_implied_delta_component_if_48=48*.0515/1.0515,
        single_exp_contour=log(t/(.84*.75e-9)),
        M1_signed_secant_ns_per_urad=.001952/(41.575-41.574865357719))
(out/'extras.json').write_text(json.dumps(ex,indent=2)+'\n')
print('OK: numerical self-checks passed. Published comparisons are separate.')
print('BG map rows:',[(p['id'],p['verdict']) for p in pairs if p['metric']=='BG' and p['scope']=='map'])
print('FOPT',[(p['id'],p['r'],p['Delta_r']) for p in fopt])
