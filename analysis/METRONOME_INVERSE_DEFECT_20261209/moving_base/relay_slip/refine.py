from threshold import *
from scipy.optimize import minimize_scalar
h=.025
def cusp(h):
    a,b=.016,.019
    while b-a>8e-8:
        c=(a+b)/2
        if outcome(c,c,h,False,520)[0]==0:a=c
        else:b=c
    return (a+b)/2
v=cusp(h)
points=[0,.01,.016,v-.0002,v-.00002,v,v+.00002,v+.0002,.02,.05,.125,turn_phase(h),.1379,.145,.16,.18,.22,.25,.26,.27,.28,.29,.30,.31,.34,.39,.45,.5+v]
# Locate the smooth upper extremum and verify both neighboring phases.
cache={}
def critical(x):
    if x not in cache:cache[x]=one((x,h,False,4e-9,500))
    return .5*(cache[x][3]+cache[x][4])
opt=minimize_scalar(lambda x:-critical(x),method='bounded',bounds=(.24,.33),options={'xatol':.0003})
points += [opt.x-.001,opt.x,opt.x+.001]
record('refined',[(f,h,False,1.5e-7,500) for f in points]+[(turn_phase(h),h,True,1.5e-7,500)],6)
pd.DataFrame([[v,opt.x,critical(opt.x)]],columns=['cusp_phase','peak_phase','peak_fraction']).to_csv(D/'extrema.csv',index=False)
record('step_check',[(f,.0125,False,1e-7,700) for f in [v,opt.x,.135,.145,.5+v]]+[(turn_phase(.0125),.0125,True,1e-7,700)],5)
