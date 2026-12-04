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
import urllib.error
from urllib.parse import quote, urlencode
import zipfile

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
RUN_ID=os.environ.get("GITHUB_RUN_ID") or ("local-"+dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ"))
ATTEMPT=os.environ.get("GITHUB_RUN_ATTEMPT","1")
OUT=HERE/"runs"/RUN_ID
VENDOR=HERE/"vendor"
SOURCE=VENDOR/"archive"
ZIP_PATH=HERE/"source_archive"/"zenodo_archive_v25.zip"
ZENODO_API="https://zenodo.org/api"
CONCEPT_ID=21204954
CONCEPT_DOI="10.5281/zenodo.21204954"
ZIP_KEY="zenodo_archive_v25.zip"
ZIP_BYTES=2250209
ZIP_SHA="fa0e5120b6df5b60eb60b233ec11c0f7f0cd4b8a09a274bb83baf05de8dd9fa2"
ZIP_MD5="6e4b181560e94e7aefbca3846c3267f2"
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
def zenodo_json(url):
    req=urllib.request.Request(url,headers={"User-Agent":"vm-lab-MULTING-v25-reproduction/1.1","Accept":"application/json"})
    with urllib.request.urlopen(req,timeout=90) as response:
        return json.load(response)

def resolve_and_download_zenodo_archive(destination):
    # Resolve the concept DOI to versioned records. Do not assume the concept
    # record ID is also the latest version's file-download path.
    query_urls=[
        f"{ZENODO_API}/records/{CONCEPT_ID}/versions/latest",
        f"{ZENODO_API}/records/{CONCEPT_ID}",
        ZENODO_API+"/records?"+urlencode({"q":f"conceptrecid:{CONCEPT_ID}","all_versions":"true","sort":"mostrecent","size":100}),
        ZENODO_API+"/records?"+urlencode({"q":f"parent.id:{CONCEPT_ID}","all_versions":"true","sort":"mostrecent","size":100}),
    ]
    records={}
    metadata_errors=[]
    for url in query_urls:
        try:
            payload=zenodo_json(url)
            if isinstance(payload,dict) and isinstance(payload.get("hits"),dict):
                found=payload["hits"].get("hits",[])
            elif isinstance(payload,dict) and isinstance(payload.get("files"),list):
                found=[payload]
            elif isinstance(payload,list):
                found=payload
            else:
                found=[]
            for record in found:
                if isinstance(record,dict) and record.get("id") is not None:
                    records[str(record["id"])]=record
        except Exception as exc:
            metadata_errors.append(f"{url}: {type(exc).__name__}: {exc}")

    candidates=[]
    discovery=[]
    for record in records.values():
        rid=record.get("id")
        for file_meta in record.get("files",[]) or []:
            key=file_meta.get("key") or file_meta.get("filename") or file_meta.get("name")
            size=int(file_meta.get("size",file_meta.get("filesize",-1)) or -1)
            checksum=str(file_meta.get("checksum",file_meta.get("hash",""))).lower()
            is_exact_key=(key==ZIP_KEY)
            checksum_matches=(ZIP_SHA in checksum or ZIP_MD5 in checksum)
            if is_exact_key or checksum_matches:
                discovery.append({"record_id":rid,"key":key,"size":size,"checksum":checksum})
            if size not in (-1,ZIP_BYTES):
                continue
            if not (is_exact_key or checksum_matches):
                continue
            links=file_meta.get("links",{}) or {}
            urls=[]
            for link_name in ("self","download","content"):
                if links.get(link_name):
                    urls.append(links[link_name])
            if rid is not None and key:
                qkey=quote(str(key),safe="")
                urls.extend([
                    f"{ZENODO_API}/records/{rid}/files/{qkey}/content",
                    f"https://zenodo.org/records/{rid}/files/{qkey}?download=1",
                ])
            # Prefer the version newest by publication/deposit date, but keep
            # all versions that contain the exact source name or checksum.
            candidates.append((str(record.get("created","")),str(rid),key,urls,record,file_meta))

    candidates.sort(key=lambda item:(item[0],item[1]),reverse=True)
    failures=[]
    for created,rid,key,urls,record,file_meta in candidates:
        for url in dict.fromkeys(urls):
            try:
                req=urllib.request.Request(url,headers={"User-Agent":"vm-lab-MULTING-v25-reproduction/1.1"})
                with urllib.request.urlopen(req,timeout=300) as response:
                    if response.status!=200:
                        raise RuntimeError(f"Zenodo download returned HTTP {response.status}")
                    with destination.open("wb") as out:
                        shutil.copyfileobj(response,out)
                actual_bytes=destination.stat().st_size
                actual_sha=sha_file(destination)
                actual_md5=hashlib.md5(destination.read_bytes()).hexdigest()
                if actual_bytes!=ZIP_BYTES or actual_sha!=ZIP_SHA or actual_md5!=ZIP_MD5:
                    destination.unlink(missing_ok=True)
                    raise AssertionError(
                        f"candidate bytes/hash mismatch: bytes={actual_bytes}, "
                        f"sha256={actual_sha}, md5={actual_md5}"
                    )
                return {
                    "concept_doi":CONCEPT_DOI,"record_id":record.get("id"),
                    "version_doi":record.get("doi"),"version":record.get("metadata",{}).get("version"),
                    "publication_date":record.get("metadata",{}).get("publication_date"),
                    "filename":key,"download_url":url,"bytes":actual_bytes,
                    "sha256":actual_sha,"md5":actual_md5,
                }
            except Exception as exc:
                failures.append(f"record={rid} file={key} url={url}: {type(exc).__name__}: {exc}")
                destination.unlink(missing_ok=True)

    details={
        "concept_id":CONCEPT_ID,
        "records_resolved":len(records),
        "matching_file_metadata":discovery,
        "metadata_errors":metadata_errors,
        "download_errors":failures[-20:],
    }
    raise RuntimeError("Could not resolve the exact v25 ZIP from Zenodo: "+json.dumps(details,ensure_ascii=False))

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
        zenodo_source=resolve_and_download_zenodo_archive(ZIP_PATH)
        actual_zip_sha=sha_file(ZIP_PATH)
        if ZIP_PATH.stat().st_size!=ZIP_BYTES or actual_zip_sha!=ZIP_SHA:
            raise AssertionError("Downloaded Zenodo v25 ZIP size/SHA-256 mismatch")
        write(OUT/"zenodo_resolution.json",zenodo_source)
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
