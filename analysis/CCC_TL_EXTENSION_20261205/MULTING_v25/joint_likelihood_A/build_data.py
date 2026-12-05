#!/usr/bin/env python3
"""Build the Option A covariance objects from the pinned physics-audit bundle."""
import argparse, csv, json, shutil
from pathlib import Path
import numpy as np
import pandas as pd

p=argparse.ArgumentParser()
p.add_argument("--audit-dir",required=True)
p.add_argument("--output-dir",required=True)
a=p.parse_args()
root=Path(a.audit_dir); out=Path(a.output_dir); data=out/"data"
data.mkdir(parents=True,exist_ok=True)

def find_one(name):
    hits=list(root.rglob(name))
    if len(hits)!=1:
        raise RuntimeError(f"expected exactly one {name}; found {len(hits)}")
    return hits[0]

cross=find_one("exact_cc_31_source_crosswalk.csv")
moresco=find_one("moresco_covariance_suggested_15x15.csv")
old33=find_one("combined_covariance_33x33_partial.csv")
sysgrid=find_one("moresco_systematics_source_table.csv")
oldres=find_one("results.json")
df=pd.read_csv(cross)
Cm=np.loadtxt(moresco,delimiter=",")
C33=np.loadtxt(old33,delimiter=",")
if len(df)!=31 or Cm.shape!=(15,15) or C33.shape!=(33,33):
    raise RuntimeError("unexpected source-audit dimensions")
if not {"z_source","H_source_km_s_Mpc","sigma_source_km_s_Mpc","sigma_author_km_s_Mpc","primary_source"}<=set(df.columns):
    raise RuntimeError("crosswalk lacks required source-precision columns")
mi=np.where(df.primary_source.astype(str).str.startswith("Moresco"))[0]
if len(mi)!=15:
    raise RuntimeError(f"expected 15 Moresco rows, got {len(mi)}")
ss=df.sigma_source_km_s_Mpc.to_numpy(float)
sa=df.sigma_author_km_s_Mpc.to_numpy(float)
Csrc=np.diag(ss**2); Csrc[np.ix_(mi,mi)]=Cm
Cauth=np.diag(sa**2); Cauth[np.ix_(mi,mi)]=Cm
if np.max(np.abs(Cauth-C33[:31,:31]))>1e-8:
    raise RuntimeError("author-compatible CC block does not reproduce earlier 33x33 audit submatrix")
Cdiag=np.diag(ss**2)
Chiz=Csrc.copy(); hi=30; Chiz[hi,:]=0; Chiz[:,hi]=0; Chiz[hi,hi]=ss[hi]**2
sDM,sDH,rho=.53,.101,-.431
Cbao=np.array([[sDM*sDM,rho*sDM*sDH],[rho*sDM*sDH,sDH*sDH]])
Cjoint=np.zeros((34,34)); Cjoint[:31,:31]=Csrc; Cjoint[31,31]=1.04**2; Cjoint[32:,32:]=Cbao
Cjoint_auth=np.zeros((34,34)); Cjoint_auth[:31,:31]=Cauth; Cjoint_auth[31,31]=1.04**2; Cjoint_auth[32:,32:]=Cbao
Cjoint_diag=np.zeros((34,34)); Cjoint_diag[:31,:31]=Cdiag; Cjoint_diag[31,31]=1.04**2; Cjoint_diag[32:,32:]=Cbao

def save_matrix(name,m): np.savetxt(data/name,m,delimiter=",",fmt="%.15g")
for name,m in [
("C_CC_31x31_SOURCE_PRECISION.csv",Csrc),
("C_CC_31x31_AUTHOR_ARCHIVE_COMPATIBLE.csv",Cauth),
("C_CC_31x31_DIAGONAL_CONTROL.csv",Cdiag),
("C_CC_31x31_MORESCO_HIGHZ_DIAGONAL_CONTROL.csv",Chiz),
("C_MORESCO_15x15_SUGGESTED.csv",Cm),
("C_DESI_DR2_LYA_2x2.csv",Cbao),
("C_JOINT_A_34x34_BLOCKDIAG.csv",Cjoint),
("C_JOINT_A_34x34_AUTHOR_COMPATIBLE.csv",Cjoint_auth),
("C_JOINT_A_34x34_DIAGONAL_CONTROL.csv",Cjoint_diag)]:
    save_matrix(name,m)
shutil.copy2(cross,data/"CC_SOURCE_CROSSWALK_ORIGINAL.csv")
shutil.copy2(sysgrid,data/"MORESCO_SYSTEMATICS_SOURCE_TABLE.csv")

rows=[]
for i,r in df.iterrows():
    rows.append({
      "row_id":f"CC{i+1:02d}","cov_index":i,"redshift":float(r.z_source),
      "H_km_s_Mpc":float(r.H_source_km_s_Mpc),
      "sigma_km_s_Mpc":float(r.sigma_source_km_s_Mpc),
      "sigma_author_yaml_km_s_Mpc":float(r.sigma_author_km_s_Mpc),
      "source":str(r.primary_source),"moresco_covariance_member":bool(i in mi),
      "systematic_grid_status":"ENDPOINT_CLAMP_AT_Z_1.475" if i==30 else
        ("WITHIN_GRID" if i in mi else "NOT_APPLICABLE_TO_THIS_SOURCE_BLOCK")
    })
with (data/"CC_MEASUREMENTS_31.csv").open("w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
with (data/"MORESCO_BLOCK_ROW_MAP.csv").open("w",newline="") as f:
    w=csv.writer(f); w.writerow(["moresco_block_index","cc_row_id","cc_covariance_index","redshift","source"])
    for j,i in enumerate(mi): w.writerow([j,f"CC{i+1:02d}",i,float(df.iloc[i].z_source),df.iloc[i].primary_source])

obs=[]
for r in rows:
    obs.append({"row_id":r["row_id"],"kind":"CC_HZ","z":r["redshift"],"value":r["H_km_s_Mpc"],
      "sigma_diagonal_reference":r["sigma_km_s_Mpc"],"unit":"km s^-1 Mpc^-1",
      "covariance_index":r["cov_index"],"source":r["source"]})
obs += [
 {"row_id":"SH0ES_H0","kind":"SH0ES_GAUSSIAN_H0_PRIOR","z":0.0,"value":73.04,"sigma_diagonal_reference":1.04,
  "unit":"km s^-1 Mpc^-1","covariance_index":31,"source":"Riess et al. 2022 main Cepheid-SN result"},
 {"row_id":"DESI_DR2_LYA_DM_over_rd","kind":"BAO_DM_over_rd","z":2.33,"value":38.99,"sigma_diagonal_reference":.53,
  "unit":"dimensionless","covariance_index":32,"source":"DESI DR2 Ly-alpha BAO stat+sys"},
 {"row_id":"DESI_DR2_LYA_DH_over_rd","kind":"BAO_DH_over_rd","z":2.33,"value":8.632,"sigma_diagonal_reference":.101,
  "unit":"dimensionless","covariance_index":33,"source":"DESI DR2 Ly-alpha BAO stat+sys"}
]
(data/"OBSERVATIONS_A_34.json").write_text(json.dumps({"schema":"MULTING_v25_joint_A_observations_v1",
  "order":"CC01..CC31, SH0ES_H0, DESI_DM_over_rd, DESI_DH_over_rd","observations":obs},indent=2)+"\n")

register=[
["CC_MORESCO15_INTERNAL","15 Moresco rows","15x15","RECONSTRUCTED","Moresco 2020 GitLab covariance example; diag errors + IMF + SPS odd-one-out","z=1.965 outside grid max 1.475; endpoint clamp follows notebook"],
["CC_NON_MORESCO_INTERNAL","16 heterogeneous literature rows","16x16 diagonal","SOURCE_QUOTED_DIAGONAL; OFFDIAGONALS_UNKNOWN","Exact source-precision errors retained on diagonal","Within-study and cross-study correlations unavailable; zero working assumption only"],
["CC_MORESCO_TO_NON_MORESCO","Moresco15 x other CC16","15x16","UNKNOWN_ZERO_ASSUMED","No compatible published cross-block recovered","Not measured independence"],
["CC_TO_SH0ES","CC31 x SH0ES_H0","31x1","UNKNOWN_ZERO_ASSUMED","No shared-data covariance located","Working zero only"],
["CC_TO_DESI_LYA","CC31 x DESI vector","31x2","UNKNOWN_ZERO_ASSUMED","No shared-data covariance located","Working zero only"],
["SH0ES_TO_DESI_LYA","SH0ES_H0 x DESI vector","1x2","UNKNOWN_ZERO_ASSUMED","No shared-data covariance located","Working zero only"],
["DESI_LYA_INTERNAL","DM/rd <-> DH/rd","2x2","PUBLISHED","DESI DR2 combined stat+sys; rho=-0.431","Order [DM/rd,DH/rd]"],
["SH0ES_H0_INTERNAL","H0 scalar","1x1","PUBLISHED_COMPRESSED","Riess et al. 2022 main result 73.04 +/-1.04","Applied to H_model(0), not H(0.0233); not a full custom ladder refit"]
]
with (data/"CORRELATION_REGISTER.csv").open("w",newline="") as f:
    w=csv.writer(f); w.writerow(["block_id","rows","shape","status","evidence","caveat"]); w.writerows(register)

old=json.loads(oldres.read_text())
b=old["fits"]["archive_rule_author_yaml_diagonal"]
params=b.get("parameters",{})
baseline={"status":"ARCHIVE_BASELINE_DIAGNOSTIC_ONLY","z_ref":0.0233,
 "H0_anchor_km_s_Mpc":float(params.get("H0_anchor_km_s_Mpc",params.get("H0_anchor",73.216034836))),
 "beta1_over_1e10":float(params.get("beta1_over_1e10",1.433477988)),
 "beta2_over_1e17":float(params.get("beta2_over_1e17",7.806756089)),
 "chi2_original_33_diagonal_pseudopoint_fit":float(b.get("chi2",15.7514595687)),
 "nominal_dof":30,"source":"Pinned original author run; historical reference only."}
(data/"ARCHIVE_B_BASELINE.json").write_text(json.dumps(baseline,indent=2)+"\n")

manifest={
 "schema":"MULTING_v25_joint_likelihood_A_sources_v1",
 "cc":{"official_data_url":"https://cluster.difa.unibo.it/astro/CC_data/data_CC.dat",
  "multing_rows":31,"official_compilation_rows":32,
  "excluded_row":{"z":.75,"source":"Borghi et al. 2022","reason":"not part of the original MULTING 31-row data vector"},
  "official_covariance_notice":"The official CC compilation does not ship one complete covariance for all heterogeneous rows.",
  "moresco_paper":"https://arxiv.org/abs/2003.07362",
  "moresco_notebook":"https://gitlab.com/mmoresco/CCcovariance/-/blob/881413330a7f1e1e5203607d6964db49b4c6c461/examples/CC_covariance.ipynb",
  "moresco_revision":"881413330a7f1e1e5203607d6964db49b4c6c461",
  "moresco_scope":"15-row Moresco example block only; not generalized to other 16 studies",
  "z_1p965_rule":"notebook-compatible np.interp endpoint clamp at z=1.475; diagonal-only sensitivity also run"},
 "shoes_r22":{"paper":"https://arxiv.org/abs/2112.04510",
  "repo":"https://github.com/PantheonPlusSH0ES/DataRelease","commit":"82af1443540fa9e046c317545c9b93cbbad573f8",
  "C":"SH0ES_Data/allc_shoes_ceph_topantheonwt6.0_112221.fits",
  "C_sha256":"a42778672d25df7a559bd2949b1e412b99b2e35dd9a36895f6b38828be019172",
  "C_bytes":48781440,"L":"alll_shoes_ceph_topantheonwt6.0_112221.fits",
  "Y":"ally_shoes_ceph_topantheonwt6.0_112221.fits",
  "expected_shapes":{"C":[3492,3492],"L":[47,3492],"Y":[3492]},
  "interpretation":"Full high-level Y/L/C product is audited separately; the main 73.04+/-1.04 prior used in A is the main Cepheid-SN result. The released full matrix appears associated with the high-z-SN-included 73.30 variant, not silently substituted."},
 "desi_dr2_lya":{"doi":"10.1103/2wwn-xjm5","z_eff":2.33,
  "vector_order":["DM_over_rd","DH_over_rd"],"value":[38.99,8.632],
  "sigma":[.53,.101],"correlation":-.431,"errors":"combined stat+sys"},
 "matrix_status":{"C_CC_31x31":"15x15 Moresco reconstructed block + 16 quoted diagonal terms; unknown cross-terms zero-assumed",
  "C_joint_34x34":"block-diagonal working covariance; cross-experiment blocks unknown and zero-assumed"}}
(data/"SOURCE_MANIFEST.json").write_text(json.dumps(manifest,indent=2)+"\n")

qa={}
for name,m in [("C_CC_31x31_SOURCE_PRECISION",Csrc),("C_CC_31x31_AUTHOR_ARCHIVE_COMPATIBLE",Cauth),
 ("C_JOINT_A_34x34_BLOCKDIAG",Cjoint),("C_DESI_DR2_LYA_2x2",Cbao)]:
    ev=np.linalg.eigvalsh(m)
    qa[name]={"shape":list(m.shape),"min_eigenvalue":float(ev.min()),
      "condition_number":float(np.linalg.cond(m)),"max_abs_asymmetry":float(np.max(np.abs(m-m.T)))}
(data/"COVARIANCE_QA.json").write_text(json.dumps(qa,indent=2)+"\n")
print(json.dumps({"rows":31,"moresco_rows":mi.tolist(),"C_CC_min_eigenvalue":float(np.linalg.eigvalsh(Csrc).min()),
 "C_joint_shape":list(Cjoint.shape),"C_joint_min_eigenvalue":float(np.linalg.eigvalsh(Cjoint).min())},indent=2))
