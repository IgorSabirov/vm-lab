#!/usr/bin/env python3
"""Reproduce this bounded mathematical review; no physical campaign is run."""
from __future__ import annotations
import contextlib, hashlib, io, json, math, os, platform, subprocess, sys, time
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import sympy
P = Path(__file__).resolve().parent
def write(name, obj):
    (P/name).write_text(json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False)+"\n", encoding="utf-8")
def norm(x):
    if isinstance(x, dict): return {str(k):norm(v) for k,v in x.items()}
    if isinstance(x, (list,tuple)): return [norm(v) for v in x]
    if isinstance(x, np.generic): return norm(x.item())
    if isinstance(x, float) and abs(x) < 1e-14: return 0.0
    return x
def main():
    start=time.perf_counter()
    stamp=datetime.now(timezone.utc).isoformat()
    plan={"schema":"vm-lab-bounded-audit-plan-v1","prepared_utc":stamp,
          "source_commit":os.environ.get("GITHUB_SHA","local_prepublication"),
          "scope":"Finite/symbolic review and deterministic registration; no physical ensemble",
          "executor":"GitHub Actions" if os.environ.get("GITHUB_ACTIONS") else "local mathematical review",
          "execution_authority":"Existing owner GitHub route in AGENTS/METHODOLOGY plus current explicit publication instruction",
          "forecast_seconds":{"lower":0.1,"upper":60,"basis":"Previously executed small NumPy examples and exact symbolic checks; not a stop condition"},
          "not_replayed":["92 R140 histories","96-row same-free campaign","physical X/EOS/BBN/GW campaigns"],
          "scientific_acceptance":False}
    write("EXECUTION_PLAN.json",plan)
    lineage=json.loads((P/"LINEAGE.json").read_text())
    for row in lineage["inputs"]:
        assert hashlib.sha256((P/row["path"]).read_bytes()).hexdigest()==row["sha256"],row["path"]
    source=(P/"inputs/qwen_code_and_results.txt").read_text()
    chunks=[source.split("# Result",1)[0].rstrip()+"\n",
            source[source.index("import numpy as np, itertools, math, pprint"):].split("# Result",1)[0].rstrip()+"\n"]
    logs=[]; values=[]
    for i,code in enumerate(chunks,1):
        assert code==(P/f"qwen_part{i}.py").read_text()
        env={"__name__":"__main__"}; capture=io.StringIO()
        with contextlib.redirect_stdout(capture):
            exec(compile(code,f"qwen_part{i}.py","exec"),env)
        values.append(norm(env["R"])); logs.append(capture.getvalue())
    a,b=values
    assert a["ideal (phi^6-1)=(4)"] is True
    assert a["|O/(4)|, |units|"]==[16,12] and a["F-orbit sizes"]==[6,6]
    assert all(a["identities"].values())
    assert a["kernel mixes both eps (d lost)"] and a["kernel mixes both k-parity (sheet lost)"]
    assert a["benzyl nullity"]==1 and abs(a["benzyl central weight v6^2"]-4/7)<1e-6
    assert a["||[A, M_axis]||"]==0 and abs(a["||[A, M_(15)]||"]-2*math.sqrt(2))<1e-9
    assert abs(a["d_s ring (N=4000)"]-1)<.01
    assert abs(a["d_s Cartesian ring^4"]-4)<.01
    assert a["d_s ring x finite 2-sheet"]==a["d_s ring (N=4000)"]
    assert a["toy spectra equal"] and a["toy port <p|K^2|p>"]==[4.0,2.0]
    assert a["toy port <p|K^4|p>"]==[16.0,8.0]
    for m in (2,3,4): assert all(b[f"m={m} checks"].values())
    for m in (3,5): assert all(x==y for x,y in b[f"m={m} Fix(F^2k) vs 2*4^gcd"].values())
    assert b["det(A^3-I)"]==-16
    assert b["PG*M*PG = I-M = -M^-1"] and b["PG*A*PG = A^-1"]
    assert b["R is isometry of g_b for all b>0 (numeric)"]
    write("QWEN_REPLAY_RESULTS.json",{"status":"PASS_REPRODUCED_WITH_SCOPE","parts":values,
          "scope":"Original supplied code; gravity interpretation requires the separately audited maps"})
    (P/"QWEN_STDOUT.txt").write_text("\n".join(logs),encoding="utf-8")
    executions=[]
    for script,out in [("geometry_arithmetic_checks.py","GEOMETRY_ARITHMETIC_RESULTS.json"),
                       ("symmetry_source_checks.py","SYMMETRY_SOURCE_RESULTS.json")]:
        t=time.perf_counter()
        run=subprocess.run([sys.executable,str(P/script),"--output",str(P/out)],cwd=P,text=True,capture_output=True,check=False)
        executions.append({"script":script,"exit_code":run.returncode,"seconds":time.perf_counter()-t,
                           "stdout":run.stdout,"stderr":run.stderr})
        if run.returncode: raise RuntimeError(run.stderr or run.stdout)
    g=json.loads((P/"GEOMETRY_ARITHMETIC_RESULTS.json").read_text())
    s=json.loads((P/"SYMMETRY_SOURCE_RESULTS.json").read_text())
    assert g["geometry"]["scalar_curvature"]=="-2/b" and s["all_pass"]
    receipt={"schema":"vm-lab-bounded-audit-receipt-v1","status":"PASS","started_utc":stamp,
             "ended_utc":datetime.now(timezone.utc).isoformat(),"source_commit":plan["source_commit"],
             "execution_seconds":time.perf_counter()-start,
             "environment":{"python":platform.python_version(),"numpy":np.__version__,"sympy":sympy.__version__},
             "processes":executions,"symmetry_checks":sum(len(v) for v in s["checks"].values()),
             "source_inputs_hash_verified":True,"physical_model_accepted":False,
             "scope":plan["scope"],"not_replayed":plan["not_replayed"]}
    write("EXECUTION.json",receipt)
    manifest={"schema":"vm-lab-review-artifact-manifest-v1","source_commit":plan["source_commit"],"files":[]}
    for file in sorted(P.rglob("*")):
        if not file.is_file() or file.name in {"MANIFEST.json","REGISTRATION_RECEIPT.json","PUBLICATION_RECEIPT.json"} or "__pycache__" in file.parts: continue
        data=file.read_bytes()
        manifest["files"].append({"path":file.relative_to(P).as_posix(),"bytes":len(data),"sha256":hashlib.sha256(data).hexdigest()})
    write("MANIFEST.json",manifest)
    print(json.dumps({"status":"PASS","seconds":receipt["execution_seconds"],
                      "symmetry_checks":receipt["symmetry_checks"],"files":len(manifest["files"]),"physical_model_accepted":False}))
if __name__=="__main__": main()
