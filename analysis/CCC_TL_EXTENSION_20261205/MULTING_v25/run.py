#!/usr/bin/env python3
"""Download, hash and execute the original MULTING v25 author scripts."""
from __future__ import annotations
import datetime as dt
import difflib
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path, PurePosixPath
import platform
import shutil
import subprocess
import sys
import tempfile
import time
import traceback
import urllib.request
import zipfile

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
RUN_ID=os.environ.get("GITHUB_RUN_ID") or ("local-"+dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ"))
ATTEMPT=os.environ.get("GITHUB_RUN_ATTEMPT","1")
OUT=HERE/"runs"/RUN_ID
VENDOR=HERE/"vendor"
SOURCE=VENDOR/"archive"
ZIP_PATH=HERE/"source_archive"/"zenodo_archive_v25.zip"
URL="https://zenodo.org/records/21204954/files/zenodo_archive_v25.zip?download=1"
ZIP_SHA="fa0e5120b6df5b60eb60b233ec11c0f7f0cd4b8a09a274bb83baf05de8dd9fa2"
REQUIRED=("code/multing_core.py","code/generate_all_results.py","code/generate_all_figures.py",
          "code/assumptions.yaml","data/cosmic_chronometer_31pt.csv","data/sh0es.csv",
          "data/desi_dr2_lya.csv","results/generate_all_results_output.txt",
          "process_documentation/independent_verification/multing_fit.py",
          "process_documentation/dialogue_log.pdf","LICENSE.txt")

def sha(raw): return hashlib.sha256(raw).hexdigest()
def sha_file(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""): h.update(b)
    return h.hexdigest()
def write(path,obj):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(obj,ensure_ascii=False,indent=2)+"\n")
def inventory(root):
    rows=[]
    for p in sorted(root.rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts and p.suffix!=".pyc":
            rows.append({"path":p.relative_to(root).as_posix(),"bytes":p.stat().st_size,"sha256":sha_file(p)})
    return rows
def execute(argv,cwd,env,out,err):
    t=time.perf_counter()
    p=subprocess.run(argv,cwd=cwd,env=env,stdout=subprocess.PIPE,stderr=subprocess.PIPE,
                     text=True,encoding="utf-8",errors="replace",check=False)
    sec=time.perf_counter()-t
    out.parent.mkdir(parents=True,exist_ok=True); out.write_text(p.stdout); err.write_text(p.stderr)
    return p.returncode,sec,p.stdout,p.stderr
def main():
    OUT.mkdir(parents=True,exist_ok=True)
    t0=time.perf_counter()
    receipt={"schema":"multing-v25-author-run-v1","run_id":RUN_ID,"attempt":ATTEMPT,
             "started_at_utc":dt.datetime.now(dt.timezone.utc).isoformat(),
             "repository_source_commit":os.environ.get("GITHUB_SHA"),"expected_zip_sha256":ZIP_SHA,
             "execution_status":"STARTED","author_code_modified":False,"scientific_acceptance":"OWNER_ONLY"}
    write(OUT/"run_receipt.json",receipt)
    try:
        ZIP_PATH.parent.mkdir(parents=True,exist_ok=True)
        req=urllib.request.Request(URL,headers={"User-Agent":"vm-lab-MULTING-v25-reproduction/1.0"})
        with urllib.request.urlopen(req,timeout=300) as response:
            if response.status!=200: raise RuntimeError("Zenodo HTTP "+str(response.status))
            with ZIP_PATH.open("wb") as f: shutil.copyfileobj(response,f)
        actual_zip_sha=sha_file(ZIP_PATH)
        if actual_zip_sha!=ZIP_SHA: raise AssertionError("Zenodo v25 ZIP SHA-256 mismatch: "+actual_zip_sha)
        if VENDOR.exists(): shutil.rmtree(VENDOR)
        VENDOR.mkdir(parents=True)
        with zipfile.ZipFile(ZIP_PATH) as z:
            for info in z.infolist():
                name=PurePosixPath(info.filename)
                if name.is_absolute() or ".." in name.parts: raise ValueError("Unsafe ZIP member "+info.filename)
            z.extractall(VENDOR)
        if not SOURCE.is_dir(): raise FileNotFoundError("archive/ directory is absent from Zenodo ZIP")
        for rel in REQUIRED:
            if not (SOURCE/rel).is_file(): raise FileNotFoundError("Author archive member missing: "+rel)
        source_rows=inventory(SOURCE)
        write(OUT/"source_manifest.json",{"source":"Zenodo concept 21204954; v25 ZIP","zip_bytes":ZIP_PATH.stat().st_size,
             "zip_sha256":actual_zip_sha,"extracted_root":"vendor/archive","file_count":len(source_rows),
             "files":source_rows,"entire_zip_tree_preserved":True})
        pkgs={n:importlib.metadata.version(n) for n in ("numpy","scipy","PyYAML","matplotlib")}
        write(OUT/"environment.json",{"python":sys.version,"platform":platform.platform(),
             "runner_os":os.environ.get("RUNNER_OS"),"image_os":os.environ.get("ImageOS"),
             "packages":pkgs,"executor":"GitHub Actions ubuntu-24.04 hosted runner",
             "threads":{k:os.environ.get(k) for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS")}})
        tmp=Path(tempfile.mkdtemp(prefix="multing-v25-")); work=tmp/"archive"
        shutil.copytree(SOURCE,work)
        code=work/"code"; env=os.environ.copy(); env["MPLBACKEND"]="Agg"; env["PYTHONDONTWRITEBYTECODE"]="1"
        assumptions=(code/"assumptions.yaml").read_bytes(); Path("/tmp/assumptions.yaml").write_bytes(assumptions)
        irc,isec,iout,ierr=execute([sys.executable,str(work/"process_documentation/independent_verification/multing_fit.py")],
             work,env,OUT/"independent_verification_stdout.txt",OUT/"independent_verification_stderr.txt")
        write(OUT/"independent_verification.json",{"exit_code":irc,"wall_seconds":isec,
             "script_unmodified":True,"yaml_copy_byte_identical":Path("/tmp/assumptions.yaml").read_bytes()==assumptions})
        if irc!=0: raise RuntimeError("Independent verification script returned nonzero")
        mrc,msec,mout,merr=execute([sys.executable,"generate_all_results.py"],code,env,
             OUT/"generate_all_results_stdout.txt",OUT/"generate_all_results_stderr.txt")
        if mrc!=0: raise RuntimeError("Unmodified generate_all_results.py returned "+str(mrc))
        baseline=(SOURCE/"results/generate_all_results_output.txt").read_text()
        exact=(mout==baseline)
        if not exact:
            diff="".join(difflib.unified_diff(baseline.splitlines(True),mout.splitlines(True),
                         fromfile="archive expected output",tofile="Actions author output"))
            (OUT/"output_diff.patch").write_text(diff)
        ok=mout.count("[OK]"); mismatch=mout.count("[MISMATCH]")
        approximate=any("Result 11" in line and "approximate reconstruction" in line for line in mout.splitlines())
        final=[x.strip() for x in mout.splitlines() if "COMPLETED WITH" in x or "ALL CHECKS PASSED" in x]
        check={"author_exit_code":mrc,"ok_markers":ok,"mismatch_markers":mismatch,
               "result_11_approximation_flag":approximate,"final_status_lines":final,
               "stdout_exactly_matches_archive_baseline":exact,
               "expected_stdout_sha256":sha_file(SOURCE/"results/generate_all_results_output.txt"),
               "actual_stdout_sha256":sha(mout.encode("utf-8"))}
        write(OUT/"check_summary.json",check)
        frc,fsec,fout,ferr=execute([sys.executable,"generate_all_figures.py"],code,env,
             OUT/"generate_all_figures_stdout.txt",OUT/"generate_all_figures_stderr.txt")
        if frc!=0: raise RuntimeError("Unmodified generate_all_figures.py returned "+str(frc))
        fig_rows=[]
        for name in ("multing_intro_figure_archive_verification_copy.pdf","multing_data_errorbars_figure_archive_verification_copy.pdf"):
            src=work/"figures"/name
            if not src.is_file() or src.stat().st_size==0: raise FileNotFoundError("Expected author figure absent: "+name)
            dst=OUT/"figures"/name; dst.parent.mkdir(parents=True,exist_ok=True); shutil.copy2(src,dst)
            fig_rows.append({"path":"figures/"+name,"bytes":dst.stat().st_size,"sha256":sha_file(dst)})
        status="COMPLETED_WITH_NUMERICAL_MISMATCHES" if mismatch else ("COMPLETED_WITH_AUTHOR_FLAGGED_APPROXIMATION" if approximate else "COMPLETED_NO_FLAGS")
        results={"execution_status":"COMPLETED","numerical_status":status,"main_seconds":msec,
                 "independent_verification_seconds":isec,"figure_generation_seconds":fsec,
                 "ok_markers":ok,"mismatch_markers":mismatch,"stdout_exact_baseline_match":exact,
                 "result_11_approximate":approximate,"figures":fig_rows,"scientific_acceptance":"OWNER_ONLY"}
        write(OUT/"RESULTS.json",results)
        receipt.update({"execution_status":"COMPLETED","finished_at_utc":dt.datetime.now(dt.timezone.utc).isoformat(),
             "exit_code":0,"source_zip_sha256_actual":actual_zip_sha,
             "main_driver":{"unmodified":True,"exit_code":mrc,"wall_seconds":msec},
             "independent_verification":{"exit_code":irc,"wall_seconds":isec},
             "figure_driver":{"unmodified":True,"exit_code":frc,"wall_seconds":fsec,"outputs":fig_rows},
             "check_summary":check,"total_wall_seconds":time.perf_counter()-t0})
        write(OUT/"run_receipt.json",receipt)
        write(HERE/"LATEST.json",{"run_id":RUN_ID,"source_zip_sha256":actual_zip_sha,
             "execution_status":"COMPLETED","numerical_status":status,
             "results":f"runs/{RUN_ID}/RESULTS.json","receipt":f"runs/{RUN_ID}/run_receipt.json"})
        print(json.dumps({"run_id":RUN_ID,"status":status,"runtime_seconds":msec,
                          "ok":ok,"mismatch":mismatch,"exact_stdout":exact},ensure_ascii=False))
    except BaseException as exc:
        receipt.update({"execution_status":"FAILED","finished_at_utc":dt.datetime.now(dt.timezone.utc).isoformat(),
                        "error_type":type(exc).__name__,"error":str(exc),"total_wall_seconds":time.perf_counter()-t0})
        write(OUT/"traceback.json",{"traceback":traceback.format_exc()}); write(OUT/"run_receipt.json",receipt)
        write(HERE/"LATEST.json",{"run_id":RUN_ID,"source_zip_sha256_expected":ZIP_SHA,
             "execution_status":"FAILED","receipt":f"runs/{RUN_ID}/run_receipt.json"})
        raise
if __name__=="__main__": main()
