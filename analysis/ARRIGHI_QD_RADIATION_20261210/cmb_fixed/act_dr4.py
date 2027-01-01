"""Profile the ACT DR4 polarization efficiency at three fixed CLASS cosmologies."""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar
from pyactlike import ACTPowerSpectrumData

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('spectra_dir',type=Path)
    parser.add_argument('output_csv',type=Path)
    args=parser.parse_args()
    records=[]
    for bmin, ref in [(0,288.252869629064),(24,235.146031846935)]:
        model=ACTPowerSpectrumData(bmin=bmin)
        test=Path(model.data_dir)/'bf_ACTPol_WMAP_lcdm.minimum.theory_cl'
        tt,te,ee=np.loadtxt(test, usecols=(1,2,3),unpack=True,max_rows=4999)
        value=-2*model.loglike(tt,te,ee,1.003)
        np.testing.assert_allclose(value,ref,rtol=1e-5,atol=1e-8)
        for name in ('control_control','pulse_A','pulse_B'):
            f=next(args.spectra_dir.glob(name+'*cl_lensed.dat'))
            header=next(l for l in f.open() if '2:TT' in l)
            assert '3:EE' in header and '5:TE' in header
            ell,tt,te,ee=np.loadtxt(f,usecols=(0,1,4,2),unpack=True)
            assert np.array_equal(ell[:4999],np.arange(2,5001))
            def objective(cal):
                return -2*model.loglike(tt,te,ee,cal)
            fit=minimize_scalar(objective,method='bounded',bounds=(.5,1.5),options={'xatol':1e-11})
            assert fit.success
            records.append(dict(case=name,bmin=bmin,reference_check_chi2=value,
                                yp2=fit.x,chi2_profile=fit.fun,chi2_yp2_1=objective(1.)))
    for r in records:
        base=next(q for q in records if q['case']=='control_control' and r['bmin']==q['bmin'])
        r['delta_chi2_fixed_cosmology']=r['chi2_profile']-base['chi2_profile']
    with args.output_csv.open('w') as f:
        w=csv.DictWriter(f,fieldnames=records[0].keys())
        w.writeheader()
        w.writerows(records)
    print(args.output_csv.read_text())

if __name__=='__main__':
    main()
