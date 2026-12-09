"""Integrate the same native BBN networks as #261 for a matched distribution."""
import argparse
import json
import os
from pathlib import Path
import sys
import numpy as np
from distributions import PROFILES

BASE=Path(__file__).resolve().parents[2]/"MATCHED_DM_BBN_20261209"
sys.path.insert(0,str(BASE))
import bbn
import native

def main(out):
    spec=json.loads((out/"transfer.json").read_text())
    profile=next(p for p in PROFILES.values() if p.family==spec["family"] and p.parameter==spec["parameter"])
    params=json.loads((BASE/"results/spectra/summary.json").read_text())
    params.update(fermion_mass_eV=spec["m_eV"],T_x0_eV=spec["Q_eV"])
    bbn.science.ROOT=bbn.BRIDGE
    pair=bbn.science.Pair()
    history=bbn.background(pair,params,"fermion",profile.rule)(2049)
    raw=out/"raw"
    raw.mkdir(exist_ok=True)
    np.savez_compressed(raw/"history.npz",**history)
    # PRIMAT writes fixed filenames relative to its working directory.
    os.chdir(raw)
    yields,options=native.solve_native("fermion",history,raw,pair.model)
    ref=json.loads((BASE/"results/native/summary.json").read_text())
    if options!=ref["primat_options"]: raise ValueError("unmatched PRIMAT settings")
    table=np.genfromtxt(raw/"results/output_tables.tsv",names=True,delimiter="\t")
    np.testing.assert_allclose([4*table['Y_He4'][-1],table['Y_H2'][-1]/table['Y_p'][-1]],
                               [yields["primat"]["Yp"],yields["primat"]["D_H"]],rtol=1.e-12)
    with np.load(raw/"fermion_linx.npz") as f: last=f["Y"][-1]
    np.testing.assert_allclose([4*last[5],last[2]/last[1]],[yields["linx"]["Yp"],yields["linx"]["D_H"]],rtol=1.e-12)
    results={}
    for e,values in yields.items():
        results[e]={}
        for obs,val in values.items():
            fd=ref["models"]["fermion"][e][obs]
            wave=ref["models"]["wave"][e][obs]
            results[e][obs]=dict(value=val,FD=fd,wave=wave,minus_FD=val-fd,
                                 minus_wave=val-wave,shift_ratio=(val-wave)/(fd-wave))
    (out/"yields.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
    print(json.dumps(results,indent=2),flush=True)

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("out",type=Path)
    main(ap.parse_args().out.resolve())
