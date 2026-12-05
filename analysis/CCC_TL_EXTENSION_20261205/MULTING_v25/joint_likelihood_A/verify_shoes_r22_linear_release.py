#!/usr/bin/env python3
"""Audit public SH0ES R22 high-level Y/L/C covariance; does not refit MULTING SN distances."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
from astropy.io import fits
from scipy.linalg import cho_factor,cho_solve
C_SHA="a42778672d25df7a559bd2949b1e412b99b2e35dd9a36895f6b38828be019172"
C_SIZE=48781440

def sha(p):
 h=hashlib.sha256()
 with p.open("rb") as f:
  for b in iter(lambda:f.read(1<<20),b""): h.update(b)
 return h.hexdigest()

p=argparse.ArgumentParser(); p.add_argument("--data-dir",required=True); p.add_argument("--output",required=True); a=p.parse_args()
d=Path(a.data_dir)
cp=d/"allc_shoes_ceph_topantheonwt6.0_112221.fits"
lp=d/"alll_shoes_ceph_topantheonwt6.0_112221.fits"
yp=d/"ally_shoes_ceph_topantheonwt6.0_112221.fits"
qp=d/"lstsq_results.txt"
for x in (cp,lp,yp,qp):
 if not x.is_file(): raise FileNotFoundError(x)
cs=sha(cp)
if cp.stat().st_size!=C_SIZE or cs!=C_SHA: raise RuntimeError(f"SH0ES C LFS mismatch size={cp.stat().st_size} sha={cs}")
C=np.asarray(fits.getdata(cp),dtype=np.float64)
L=np.asarray(fits.getdata(lp),dtype=np.float64)
Y=np.asarray(fits.getdata(yp),dtype=np.float64).squeeze()
if C.shape!=(3492,3492) or L.shape!=(47,3492) or Y.shape!=(3492,):
 raise RuntimeError(f"wrong SH0ES dimensions: C{C.shape} L{L.shape} Y{Y.shape}")
asym=float(np.max(np.abs(C-C.T)))
if asym>1e-5: raise RuntimeError(f"C asymmetry {asym}")
fac=cho_factor(C,lower=False,check_finite=True)
CiY=cho_solve(fac,Y,check_finite=False)
CiLt=cho_solve(fac,L.T,check_finite=False)
F=L@CiLt; F=(F+F.T)/2
cov=np.linalg.inv(F); q=cov@(L@CiY); qs=np.sqrt(np.diag(cov))
# In the released linear parameterization the final component is 5 log10(H0).
h0=10**(float(q[46])/5)
sigq=float(qs[46]); hlo=10**((q[46]-sigq)/5); hhi=10**((q[46]+sigq)/5)
qref=np.loadtxt(qp)
if qref.shape!=(47,2): raise RuntimeError(f"bad lstsq_results shape {qref.shape}")
out={
 "schema":"SH0ES_R22_YLC_full_covariance_audit_v1",
 "upstream_commit":"82af1443540fa9e046c317545c9b93cbbad573f8",
 "C":{"bytes":cp.stat().st_size,"sha256":cs,"max_abs_asymmetry":asym},
 "shapes":{"C":list(C.shape),"L":list(L.shape),"Y":list(Y.shape)},
 "linear_likelihood":{"n_data":3492,"n_parameters":47,"q47_is_5log10H0":True,
  "q47_mean":float(q[46]),"q47_sigma":sigq,"H0_matrix_marginal_km_s_Mpc":h0,
  "H0_matrix_marginal_68_interval":[float(hlo),float(hhi)],
  "max_abs_q_difference_vs_released_lstsq":float(np.max(np.abs(q-qref[:,0]))),
  "max_abs_sigma_difference_vs_released_lstsq":float(np.max(np.abs(qs-qref[:,1])))},
 "published_variants":{"main_Cepheid_SN_H0":[73.04,1.04],"highz_SN_included_H0":[73.30,1.04]},
 "use_in_A":{"used_as_direct_full_ladder_likelihood":False,
  "A_prior":[73.04,1.04],"reason":"The public full Y/L/C product is retained as a separate high-level covariance audit; the main 73.04 result is a distinct published variant. The Hubble-flow SN model encoded in L is not replaced by MULTING luminosity distances.",
  "future_requirement":"A strict custom-cosmology SH0ES likelihood needs the row-level mapping/redshifts of the 277 Hubble-flow SNe and replacement of their distance model."}
}
Path(a.output).write_text(json.dumps(out,indent=2,sort_keys=True)+"\n")
print(json.dumps(out,indent=2))
