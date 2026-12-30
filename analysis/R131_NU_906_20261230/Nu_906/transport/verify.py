"""Verify the raw PRIMAT inputs and the energy moment at each of 600 NEVO times."""
import hashlib
import json
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.interpolate import CubicSpline, PchipInterpolator

root=Path(__file__).resolve().parent
sources=json.loads((root/'sources.json').read_text())
def check_hashes():
    for k,v in sources['inputs'].items():
        b=(root/k).read_bytes()
        assert hashlib.sha256(b).hexdigest()==v['sha256'],k
        assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==v['git_blob'],k
        assert v['ref']==sources['revision'] and v['hash_verified'],k

def check_caches():
    pairs=[('aa3163d9b5e15e39','47bc223b66d48b2b', True,320,57),
           ('c5171fd3083abae4','919d8254cf8007d3',False,320,57),
           ('7e3af87bd0404e0a','cfdb4d324bb5651f',True,500,72)]
    def get(name):
        p=root/('nTOp_'+name+'.txt')
        headers=p.read_text().splitlines()
        assert headers[1].endswith(name.split('_')[-1])
        return json.loads(headers[2].split(': ',1)[1]),np.loadtxt(p)
    for w,t,inc,n,m in pairs:
        cfg,r=get(w)
        cth,th=get('thermal_'+t)
        for key in ('incomplete_decoupling','QED_corrections','nevo_file','T_start_cosmo_MeV','munuOverTnu','format_version'):
            assert cfg[key]==cth[key]
        assert cfg['QED_corrections'] and cfg['finite_mass_corrections'] and cfg['radiative_corrections']
        assert cfg['incomplete_decoupling']==cfg['spectral_distortions']==inc
        assert not cfg['analytic_distortions'] and cfg['munuOverTnu']==0
        assert r.shape==(n,3) and th.shape==(m,3)
        assert np.all(np.diff(r[:,0])>0) and np.all(np.diff(th[:,0])>0)
        assert np.min(r[:,1:])>=0 and np.all(np.isfinite(th))
        assert np.isclose(th[0,0],10**8.2,rtol=1.e-12)
    assert np.array_equal(get(pairs[0][0])[1][:,0],get(pairs[1][0])[1][:,0])

def energy_defect_ppm(r,grid,N,method):
    nodes,weights=leggauss(N)
    q=(grid[:-1,None]+(nodes+1)*(np.diff(grid)/2)[:,None]).ravel()
    w=(weights*(np.diff(grid)/2)[:,None]).ravel()
    e=r[:,2]
    if method=='linear':
        d=np.array([np.interp(q,grid,row)for row in r[:,6:]])
    elif method in ('PCHIP','CubicSpline'):
        d={'PCHIP':PchipInterpolator,'CubicSpline':CubicSpline}[method](grid,r[:,6:],axis=1)(q)
    else:
        raise ValueError(method)
    f=(1+d)/(np.exp(q)+1.)
    g=1/(np.exp(q/e[:,None])+1.)
    return 1.e6*((f-g)*(q**3*w)).sum(axis=1)/(7*np.pi**4/120)/e**4

if __name__=='__main__':
    check_hashes();check_caches()
    a=np.loadtxt(root/'NEVOPRIMAT.csv',delimiter=',')
    b=np.loadtxt(root/'NEVOPRIMAT_col_1_7.csv',delimiter=',')
    y=np.loadtxt(root/'NEVOGrid.csv',delimiter=',')
    assert a.shape==(600,86) and y.shape==(80,) and np.array_equal(a[:,:7],b)
    assert np.all(np.diff(a[:,0])>0) and np.all(np.diff(y)>0)
    z=a[:,1]
    T=.51099895*z/a[:,0]
    assert np.all(np.diff(T)<0)
    Neff=((11./4)**(1/3.)/z[-1])**4*np.sum(a[-1,2:5]**4)
    print('T_gamma, MeV endpoints',T[0],T[-1])
    print('Neff from final temperatures',Neff)
    for method in ('linear','PCHIP','CubicSpline'):
        e10,e20=(energy_defect_ppm(a,y,j,method) for j in (10,20))
        print(method,'max absolute error [ppm]',max(abs(e20)),'max |GL10-GL20| [ppm]',max(abs(e10-e20)))
        assert max(abs(e10-e20))<1e-7
