"""Check the archived spectra, thermodynamic moments and isotope differences."""
import io
import json
from pathlib import Path
import tarfile
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
from scipy.integrate import quad
from scipy.special import expit,gammainc
here = Path(__file__).resolve().parents[1]
p = here / "results"
b = here.parent / "MATCHED_DM_BBN_20261209/results"
mo=json.loads((p/'momentum.json').read_text())
rho=json.loads((p/'yields.json').read_text())
base=json.loads((b/'native/summary.json').read_text())
f=lambda y:np.exp(-y)*expit(-2*np.sin(np.pi*gammainc(3,y)/2))
I=[quad(lambda y:y**i*f(y),0,np.inf,epsabs=1e-13)[0] for i in [2,3,4]]
np.testing.assert_allclose(I,mo['I2_I3_I4'],rtol=5e-11,atol=0)
cm=(1.973269804e-5)**3
np.testing.assert_allclose(I[0]*mo['Q_eV']**3/np.pi**2/cm,mo['n_cm3'],rtol=1e-10)
for z in (0,3,6):
    k,P,r=np.loadtxt(p/f'power_z{z}.csv',delimiter=',',skiprows=1).T
    k0,cdm,fd,wave,rf,rw=np.loadtxt(b/f'spectra/spectra_z{z}.csv',delimiter=',',skiprows=1).T
    np.testing.assert_allclose(r,P/cdm,rtol=4e-10,atol=0)
    interp=PchipInterpolator(np.log(k),np.log(r))
    kh=np.exp(brentq(lambda x:interp(x)-np.log(.5),np.log(5),np.log(7)))
    np.testing.assert_allclose(kh,mo['k_half'][str(z)],rtol=4e-10)
    if z==0:
        print('P ratios at k=10',*[float(np.interp(10,k,val)) for val in (r,rf,rw)])
T,H,Hw,delta=np.loadtxt(p/'expansion.csv',delimiter=',',skiprows=1).T
np.testing.assert_allclose(H/Hw-1,delta,atol=2e-12,rtol=0)
np.testing.assert_allclose(delta[T==1],rho['H1_ratio_minus_one'],rtol=1e-11)
with tarfile.open(p/'native_histories.tar.gz') as archive:
    with np.load(io.BytesIO(archive.extractfile('./history.npz').read())) as raw:
        m=mo['m_eV']*1e-6
        errors=[]
        for idx in range(0,2049,16):
            tx=mo['Q_eV']*1e-6/raw['scale_factor'][idx]
            for pressure,key in [(False,'rho_X_MeV4'),(True,'p_X_MeV4')]:
                def integrand(y):
                    eps=np.hypot(y,m/tx)
                    return y**2*f(y)*(y**2/(3*eps) if pressure else eps)
                exact=tx**4/np.pi**2*quad(integrand,0,np.inf,epsabs=1e-12)[0]
                errors.append(abs(raw[key][idx]/exact-1))
        print('max relative error in rho/p against adaptive quadrature',max(errors))
        assert max(errors)<1.e-7
    with np.load(io.BytesIO(archive.extractfile('./fermion_linx.npz').read())) as result:
        Y=result['Y'][-1]
        np.testing.assert_allclose([4*Y[5],Y[2]/Y[1]],[rho['Q06']['linx']['Yp'],rho['Q06']['linx']['D_H']],rtol=1e-13)
    print('archived histories',archive.getnames())
for engine in ('primat','linx'):
    for obs in ('Yp','D_H'):
        d=rho['Q06'][engine][obs]-base['models']['wave'][engine][obs]
        np.testing.assert_allclose(d,rho['Q06_minus_wave'][engine][obs],rtol=1e-12)
        np.testing.assert_allclose(d/base['fermi_minus_wave'][engine][obs],rho['delta_over_thermal_delta'][engine][obs],rtol=1e-12)
print('passed')
