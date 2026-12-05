#!/usr/bin/env python3
"""Option A fit using the hash-pinned MULTING donor core."""
import argparse,csv,hashlib,importlib,json,os,sys
from pathlib import Path
import numpy as np
from scipy.integrate import trapezoid
from scipy.linalg import cholesky,solve_triangular
from scipy.optimize import least_squares

HERE=Path(__file__).resolve().parent; D=HERE/"data"
CORE_SHA="72cd31926e3aad5577bd84825db0471ac7bf776c4fd6ce52d04ecf4c3d192bee"
c_kms=299792.458; z_bao=2.33
bao_y=np.array([38.99,8.632]); bao_sig=np.array([.53,.101]); rho=-.431
Cbao=np.array([[bao_sig[0]**2,rho*bao_sig[0]*bao_sig[1]],[rho*bao_sig[0]*bao_sig[1],bao_sig[1]**2]])
H0_shoes=73.04; sig_shoes=1.04

def sha(path):
 h=hashlib.sha256()
 with open(path,"rb") as f:
  for b in iter(lambda:f.read(1<<20),b""): h.update(b)
 return h.hexdigest()

def load_core():
 a=os.environ.get("MULTING_ARCHIVE")
 if not a: raise RuntimeError("MULTING_ARCHIVE is required")
 code=Path(a).resolve()/"code"; p=code/"multing_core.py"
 if not p.is_file(): raise FileNotFoundError(p)
 got=sha(p)
 if got!=CORE_SHA: raise RuntimeError(f"donor core hash mismatch: {got}")
 sys.path.insert(0,str(code)); sys.modules.pop("multing_core",None)
 m=importlib.import_module("multing_core")
 if Path(m.__file__).resolve()!=p: raise RuntimeError("imported the wrong multing_core")
 return m,got

def read_data():
 rows=list(csv.DictReader((D/"CC_MEASUREMENTS_31.csv").open()))
 if len(rows)!=31: raise ValueError("CC rows !=31")
 z=np.array([float(x["redshift"]) for x in rows])
 y=np.array([float(x["H_km_s_Mpc"]) for x in rows])
 C=np.loadtxt(D/"C_CC_31x31_SOURCE_PRECISION.csv",delimiter=",")
 Ca=np.loadtxt(D/"C_CC_31x31_AUTHOR_ARCHIVE_COMPATIBLE.csv",delimiter=",")
 Cd=np.loadtxt(D/"C_CC_31x31_DIAGONAL_CONTROL.csv",delimiter=",")
 Cz=np.loadtxt(D/"C_CC_31x31_MORESCO_HIGHZ_DIAGONAL_CONTROL.csv",delimiter=",")
 Cj=np.loadtxt(D/"C_JOINT_A_34x34_BLOCKDIAG.csv",delimiter=",")
 if C.shape!=(31,31) or Ca.shape!=(31,31) or Cd.shape!=(31,31) or Cz.shape!=(31,31) or Cj.shape!=(34,34):
  raise ValueError("covariance shape mismatch")
 if not np.allclose(Cbao,np.loadtxt(D/"C_DESI_DR2_LYA_2x2.csv",delimiter=","),atol=1e-12):
  raise ValueError("DESI covariance mismatch")
 for m in (C,Ca,Cd,Cz,Cj): cholesky(m,lower=True)
 if np.linalg.eigvalsh(Cj).min()<=0: raise ValueError("joint covariance not positive definite")
 return z,y,C,Cd,Cz

def model(core,p,z,zref=0.0):
 h0,b1,b2,rd=p
 grid=np.unique(np.r_[np.linspace(0,z_bao,5001),z,[0.0,z_bao,zref]])
 H=np.asarray(core.H_of_z_kms(grid,float(h0),float(b1)*1e10,float(b2)*1e17,float(zref)),float)
 if not np.all(np.isfinite(H)) or np.any(H<=0): raise FloatingPointError("H(z) non-positive")
 hcc=np.interp(z,grid,H); hb=float(np.interp(z_bao,grid,H))
 dm=c_kms*trapezoid(1.0/H,x=grid); dh=c_kms/hb
 return hcc,np.array([dm/rd,dh/rd]),{"DM_Mpc":float(dm),"DH_Mpc":float(dh),"H_z233":hb}

def fit_A(core,z,y,C,label):
 L=cholesky(C,lower=True)
 LB=cholesky(Cbao,lower=True)
 def fun(p):
  try:
   hc,b,d=model(core,p,z,0.0)
   return np.r_[solve_triangular(L,hc-y,lower=True),
    (float(p[0])-H0_shoes)/sig_shoes,
    solve_triangular(LB,b-bao_y,lower=True)]
  except (FloatingPointError,ValueError,OverflowError):
   return np.full(34,1e8)
 starts=[[73.04,1.4,7.6,147.09],[70.,1.2,7.,145.],[75.,1.5,8.,150.]]
 sols=[]
 for x in starts:
  r=least_squares(fun,x,bounds=([40,0,0,50],[100,10,40,250]),
   x_scale=[70,1,8,150],max_nfev=2500,xtol=2e-10,ftol=2e-10,gtol=2e-10)
  if r.success and np.max(np.abs(r.fun))<1e7: sols.append(r)
 if not sols: raise RuntimeError("all A starts failed: "+label)
 r=min(sols,key=lambda x:x.cost); p=r.x; q=fun(p)
 chi={"CC31":float(q[:31]@q[:31]),"SH0ES_H0":float(q[31]**2),
      "DESI_BAO_2vector":float(q[32:]@q[32:]),"total":float(q@q)}
 cov=np.linalg.inv(r.jac.T@r.jac); s=np.sqrt(np.diag(cov)); corr=cov/np.outer(s,s)
 _,bp,dist=model(core,p,z,0)
 return {"label":label,"parameters":{"H0_today":float(p[0]),"beta1_over_1e10":float(p[1]),
   "beta2_over_1e17":float(p[2]),"rd_Mpc":float(p[3])},"chi2":chi,"dof":30,
   "reduced_chi2":chi["total"]/30,"local_sigma":dict(zip(["H0_today","beta1","beta2","rd_Mpc"],map(float,s))),
   "local_corr":corr.tolist(),"jacobian_condition_number":float(np.linalg.cond(r.jac)),
   "BAO_prediction":bp.tolist(),"distances":dist,"optimizer":{"success":bool(r.success),"nfev":int(r.nfev)}}

def fit_B(core,z,y,C):
 """Diagnostic B: old H(z=0.0233) prior and DH-only pseudo-H at z=2.33, fixed Planck rd."""
 zr=.0233; rd=147.09; ho=c_kms/(rd*bao_y[1]); so=ho*bao_sig[1]/bao_y[1]; L=cholesky(C,lower=True)
 def fun(p):
  h0,b1,b2=p
  grid=np.unique(np.r_[np.linspace(0,z_bao,5001),z,[0,zr,z_bao]])
  H=np.asarray(core.H_of_z_kms(grid,float(h0),float(b1)*1e10,float(b2)*1e17,zr),float)
  if not np.all(np.isfinite(H)) or np.any(H<=0): return np.full(33,1e8)
  hc=np.interp(z,grid,H); hs=np.interp(zr,grid,H); hb=np.interp(z_bao,grid,H)
  return np.r_[solve_triangular(L,hc-y,lower=True),(hs-H0_shoes)/sig_shoes,(hb-ho)/so]
 sols=[]
 for x in [[73.04,1.4,7.6],[74.,1.5,8.2],[73.5,1.35,7.7]]:
  r=least_squares(fun,x,bounds=([40,0,0],[100,10,40]),x_scale=[70,1,8],max_nfev=2500,
   xtol=2e-10,ftol=2e-10,gtol=2e-10)
  if r.success and np.max(np.abs(r.fun))<1e7: sols.append(r)
 if not sols: raise RuntimeError("all B diagnostic starts failed")
 r=min(sols,key=lambda x:x.cost); p=r.x; q=fun(p)
 grid=np.unique(np.r_[np.linspace(0,z_bao,5001),z,[0,zr,z_bao]])
 H=np.asarray(core.H_of_z_kms(grid,float(p[0]),float(p[1])*1e10,float(p[2])*1e17,zr),float)
 cov=np.linalg.inv(r.jac.T@r.jac); s=np.sqrt(np.diag(cov))
 return {"parameters":{"H0_anchor_z0233":float(p[0]),"H0_today":float(np.interp(0,grid,H)),
  "beta1_over_1e10":float(p[1]),"beta2_over_1e17":float(p[2]),"rd_fixed_Planck_Mpc":rd},
  "chi2":{"CC31":float(q[:31]@q[:31]),"SH0ES_pseudo":float(q[31]**2),
   "DESI_DH_pseudo":float(q[32]**2),"total":float(q@q)},"dof":30,
  "pseudo_points":{"SH0ES_z":zr,"DESI_z":z_bao,"H_DESI":ho,"sigma_H_DESI":so,
   "discarded":["D_M/r_d","BAO cross-covariance"]},
  "local_sigma":list(map(float,s)),"jacobian_condition_number":float(np.linalg.cond(r.jac)),
  "note":"Diagnostic only; A and B have different observable vectors."}

def main():
 a=argparse.ArgumentParser(); a.add_argument("--output-dir",required=True); x=a.parse_args()
 out=Path(x.output_dir); out.mkdir(parents=True,exist_ok=True)
 z,y,C,Cd,Cz=read_data(); core,core_sha=load_core()
 A=fit_A(core,z,y,C,"A_SOURCE_PRECISION")
 Ad=fit_A(core,z,y,Cd,"A_DIAGONAL_CONTROL")
 Az=fit_A(core,z,y,Cz,"A_MORESCO_Z1965_DIAGONAL_ONLY")
 B=fit_B(core,z,y,C)
 p=A["parameters"]; pb=B["parameters"]
 cmp={"beta1_A_vs_B_percent":100*(p["beta1_over_1e10"]/pb["beta1_over_1e10"]-1),
  "beta2_A_vs_B_percent":100*(p["beta2_over_1e17"]/pb["beta2_over_1e17"]-1),
  "delta_chi2_CC31_A_minus_B":A["chi2"]["CC31"]-B["chi2"]["CC31"],
  "delta_total_chi2_A_minus_B_diagnostic_only":A["chi2"]["total"]-B["chi2"]["total"],
  "H0_today_delta_A_minus_B":p["H0_today"]-pb["H0_today"]}
 res={"schema":"MULTING_v25_joint_likelihood_A_results_v1","status":"COMPUTED_WITH_EXPLICIT_ASSUMPTIONS",
  "donor_core_sha256":core_sha,"n_observables":34,"n_parameters_A":4,"nominal_dof_A":30,
  "likelihood":"CC31 covariance + Gaussian SH0ES prior at H_model(0) + DESI [DM/rd,DH/rd] 2-vector",
  "geometry":"Flat D_M=c*integral dz/H is an explicit assumption; rd is free and has no Planck prior.",
  "covariance_status":"C_CC 31x31 is a matrix object with reconstructed Moresco15 block + 16 quoted diagonal variances; unknown cross-blocks are zero-assumed. C_joint 34x34 block cross-experiment zeros are also assumptions.",
  "SH0ES_boundary":"A uses main 73.04+/-1.04 summary at z=0; public 2022 Y/L/C high-z-SN matrix is separately audited, not substituted for main result and not re-fit with MULTING luminosity distances.",
  "DESI":{"z_eff":z_bao,"order":["DM/rd","DH/rd"],"observed":bao_y.tolist(),"rho":rho,"rd_fit_Mpc":p["rd_Mpc"]},
  "fit_A":A,"controls":{"diagonal_CC":Ad,"Moresco_z1965_diagonal_only":Az},
  "archive_B_pseudopoint_diagnostic":B,"A_vs_B":cmp,
  "scientific_boundaries":["Local Jacobian errors are not MCMC/profile intervals.",
   "A/B total chi-square difference is not a formal likelihood-ratio test.",
   "Author kinematic bridge ambiguity and fixed-Planck accretion input remain unchanged.",
   "No scientific acceptance or status promotion."]}
 (out/"RESULTS.json").write_text(json.dumps(res,indent=2,sort_keys=True)+"\n")
 with (out/"FIT_SUMMARY.csv").open("w",newline="") as f:
  w=csv.writer(f); w.writerow(["variant","H0_today","beta1_over_1e10","beta2_over_1e17","rd_Mpc","chi2_CC","chi2_SH0ES","chi2_DESI","chi2_total"])
  for tag,v in [("A",A),("A_diag",Ad),("A_highz_control",Az)]:
   q=v["parameters"]; c=v["chi2"]; w.writerow([tag,q["H0_today"],q["beta1_over_1e10"],q["beta2_over_1e17"],q["rd_Mpc"],c["CC31"],c["SH0ES_H0"],c["DESI_BAO_2vector"],c["total"]])
 print(json.dumps({"A":A["parameters"],"A_chi2":A["chi2"],"B":B["parameters"],"B_chi2":B["chi2"],"A_vs_B":cmp},indent=2))
if __name__=="__main__": main()
