"""Compute the assumed dark relic's history and both native BBN yields."""
import argparse
import io
import json
import os
from pathlib import Path
import sys
import tarfile
import numpy as np

from momentum import quadrature
HERE=Path(__file__).resolve().parent
BASE=HERE.parent/"MATCHED_DM_BBN_20261209"
sys.path.insert(0,str(BASE))
import bbn
import native

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--out",type=Path,default=HERE/"results")
    args=ap.parse_args()
    out=args.out
    spec=json.loads((out/"momentum.json").read_text())
    params=json.loads((BASE/"results/spectra/summary.json").read_text())
    params.update(fermion_mass_eV=spec["m_eV"],T_x0_eV=spec["Q_eV"])
    bbn.science.ROOT=bbn.BRIDGE
    pair=bbn.science.Pair()
    calc=bbn.background(pair,params,"fermion",quadrature())
    hist=calc(2049)
    with tarfile.open(BASE/"results/bbn/raw_bbn.tar.gz") as archive:
        data=archive.extractfile("./wave_tight/cases/common_tight/background.npz").read()
    with np.load(io.BytesIO(data)) as f:
        wave={k:f[k].copy() for k in f.files}
    tgrid=np.unique(np.r_[np.geomspace(.0052,8.61,400),.01,.1,1.,5.])
    hx=bbn.interp_temperature(tgrid,hist,"H_s_inv")
    hw=bbn.interp_temperature(tgrid,wave,"H_s_inv")
    np.savetxt(out/"expansion.csv",np.c_[tgrid,hx,hw,hx/hw-1],fmt="%.13g",delimiter=",",
               header="T_gamma_MeV,H_Q06_s_inv,H_wave_s_inv,H_ratio_minus_one",comments="")
    raw=Path(os.environ["RUNNER_TEMP"])/"q06-native-raw"
    raw.mkdir(exist_ok=True)
    np.savez_compressed(raw/"history.npz",**hist)
    net=native.AbundanceModel(native.NuclearRates(nuclear_net="key_PRIMAT_2023",interp_type="linear"))
    new,opts=native.solve_native("fermion",hist,raw,net)
    # The wave inputs, revision and solver settings are identical to the archived run.
    ref=json.loads((BASE/"results/native/summary.json").read_text())
    if opts!=ref["primat_options"]:
        raise ValueError("PRIMAT options differ from wave reference")
    diff={e:{v:new[e][v]-ref["models"]["wave"][e][v] for v in new[e]} for e in new}
    ratios={e:{v:diff[e][v]/ref["fermi_minus_wave"][e][v] for v in diff[e]} for e in diff}
    report=dict(Q06=new,wave_reference=ref["models"]["wave"],Q06_minus_wave=diff,
                delta_over_thermal_delta=ratios,H1_ratio_minus_one=float((hx/hw-1)[tgrid==1][0]),
                primat_options=opts,linx_network="key_PRIMAT_2023")
    (out/"yields.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(json.dumps(report,indent=2),flush=True)

if __name__=="__main__":
    main()
