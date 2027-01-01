"""Stages called by the public entry point. Commit a stage record only on success."""
import hashlib
import json
import os
import time
from pathlib import Path

def sha(path):
    with open(path,"rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def execute(action,dest,jobs,version,fingerprint):
    for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):os.environ[k]="1"
    from . import controls, probes, sweep, tagged
    dest=Path(dest)
    dest.mkdir(exist_ok=True,parents=True)
    order=("check","tags","probes","timing","structural","cube","effects","external","summary")
    for stage in order if action=="all" else (action,):
        record=dest/("stage_"+stage+".json")
        record.unlink(missing_ok=True)
        started=time.monotonic()
        print(f"906 {version} {stage} {fingerprint}",flush=True)
        if stage in ("effects","external"):
            stamp=json.loads((dest/"stage_cube.json").read_text())
            if stamp["kernel"]!=fingerprint or stamp["version"]!=version:
                raise ValueError("cube belongs to another kernel, rerun cube")
            for name,digest in stamp["checks"]["files"].items():
                if sha(dest/name)!=digest:raise ValueError(f"changed input {name}")
        if stage=="check":
            from .structure import witness
            result={**controls.verify(),"transport":witness()}
        elif stage=="tags":
            result=tagged.verify(dest)
        elif stage=="probes":
            result={**probes.verify(dest,jobs),"comparison":probes.comparison(dest)}
        elif stage=="timing":
            result=probes.schedules(dest,jobs)
        elif stage=="structural":
            from . import structure
            result=structure.run(dest,jobs)
        elif stage=="cube":
            result={"files":sweep.sweep(dest,jobs),"projection":controls.regress(dest)}
        elif stage=="effects":
            from . import effects
            result=effects.run(dest/"expanded.csv",dest)
        elif stage=="external":
            from . import external
            result=external.run(dest/"micro.csv",dest,jobs)
            assert result["expanded"]
            from .external.contrast import check
            result["contrast"]=check(dest)
        elif stage=="summary":
            from . import summary
            result=summary.run(dest)
        else: raise ValueError(stage)
        elapsed=round(time.monotonic()-started,3)
        info=dict(version=version,kernel=fingerprint,stage=stage,seconds=elapsed,checks=result)
        record.write_text(json.dumps(info,indent=2,allow_nan=False)+"\n")
        print(f"passed {stage} in {elapsed}s",flush=True)
