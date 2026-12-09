"""Find the expanded partner of a contracted hole with the same discrete E,Q."""
import json
import os
import sys
from pathlib import Path
from time import perf_counter

from scipy.optimize import brentq

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root))
from evolve import evolve

baseline_sha = "b0dc3556dea68cf83c5c106dcf76848270a5a240"
baseline = json.loads((root/"results"/baseline_sha/"dynamics.json").read_text())
output = Path("output")
output.mkdir(exist_ok=True)
cases = []
timing_start = perf_counter()
evolve(256,1.03,end=2,record=False)
calibration = perf_counter()-timing_start
forecast = calibration*12*(2*4+2*16)
timing = dict(sample="n=256, Mt=2", calibration_s=calibration, forecast_s=forecast,
              range_s=[forecast*.5,forecast*2])
print(timing,flush=True)
start = perf_counter()
for n in (512,1024):
    for width in (0.,.005):
        parent = next(x for x in baseline["runs"] if x["n"]==n and
                      x["width"]==width and x["scale"]==.97 and x["compensated"])
        initial = parent["history"][0]
        def energy_residual(scale):
            state,_ = evolve(n,scale,width=width,end=0)
            return state["history"][0]["E_exc"]-initial["E_exc"]
        scale = brentq(energy_residual,1.005,1.06,xtol=8e-14)
        expanded,_ = evolve(n,scale,width=width)
        e = expanded["history"][0]["E_exc"]-initial["E_exc"]
        q = expanded["history"][0]["Q_exc"]-initial["Q_exc"]
        assert abs(e)<1e-8 and abs(q)<1e-8
        cases.append(dict(reference_case=parent["case"],delta_E0=e,delta_Q0=q,
                          expanded=expanded))
        print(n,width,scale,e,q,expanded["history"][-1]["crossings"],flush=True)
timing["actual_s"] = perf_counter()-start
timing["actual_over_forecast"] = timing["actual_s"]/forecast
(output/"matched.json").write_text(json.dumps(dict(baseline=baseline_sha,source=os.getenv("GITHUB_SHA"),
                                                 timing=timing,cases=cases),allow_nan=False,indent=1)+"\n")
