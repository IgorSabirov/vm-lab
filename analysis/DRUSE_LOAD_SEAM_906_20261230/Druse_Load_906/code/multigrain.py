from load import *
from assemble import gas
from grains import analyze
def anneal(i):
    gx,gv=gas(i)
    m=MD(gx,gv)
    fac=[];thermo=[]
    for a,t in [(.62,.32)]*250+[(.6,.055)]*25:
        m.run(60);u=m.get('v');e=m.E()
        f=np.sqrt(1+a*(t/T(u)-1))
        w=u.mean(0)+(u-u.mean(0))*f;m.set('v',w)
        fac.append(f);thermo.append([T(u),t,e,.5*((w*w).sum()-(u*u).sum())])
    fx,fv=m.get('x'),m.get('v');m.close();keep=comps(fx)[0]
    np.savez(ROOT/'starts'/f'w{i}.npz',gx=gx,gv=gv,fx=fx,fv=fv,fac=fac,thermo=thermo,keep=keep,
              x=fx[keep],v=fv[keep],seed=90630100+i)
def show(tag):
    x=np.load(ROOT/'starts'/(tag+'.npz'))['x']
    a=analyze(x)['summary']
    print('before',tag,len(x),a['n_distinct_exposed'],a['fcc'],a['hcp'],flush=True)
if __name__=='__main__':
    tag=sys.argv[1]
    if tag.startswith('w') and not (ROOT/'starts'/(tag+'.npz')).exists():anneal(int(tag[1:]))
    show(tag)
    probe_body(tag+'_p_090')
