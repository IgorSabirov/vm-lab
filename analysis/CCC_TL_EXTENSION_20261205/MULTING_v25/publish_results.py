#!/usr/bin/env python3
"""Publish the full MULTING v25 ZIP, extracted author tree and run evidence."""
from __future__ import annotations
import base64,json,os
from pathlib import Path
import subprocess
from urllib.request import Request,urlopen
REPO="IgorSabirov/vm-lab"; BRANCH="research/ccc-tl-extension-20261205"
PKG="analysis/CCC_TL_EXTENSION_20261205/MULTING_v25"; ROOT=Path(__file__).resolve().parents[3]
def api(path,token,payload=None,method=None):
    raw=None if payload is None else json.dumps(payload,ensure_ascii=False).encode()
    req=Request("https://api.github.com/repos/"+REPO+"/"+path,data=raw,method=method,headers={
        "Authorization":"Bearer "+token,"Accept":"application/vnd.github+json","Content-Type":"application/json",
        "User-Agent":"vm-lab-multing-v25-publisher"})
    with urlopen(req,timeout=240) as r:return json.load(r)
def main():
    if os.environ.get("GITHUB_REPOSITORY")!=REPO:raise AssertionError("Unexpected repo")
    token=os.environ["GITHUB_TOKEN"]; run=os.environ["GITHUB_RUN_ID"]
    source=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip()
    head=api("git/ref/heads/"+BRANCH,token)["object"]["sha"]
    if head!=source:raise RuntimeError("Branch advanced; preserving artifact and refusing force push.")
    vendor=ROOT/PKG/"vendor"/"archive"; archive=ROOT/PKG/"source_archive"/"zenodo_archive_v25.zip"
    runs=ROOT/PKG/"runs"/run; latest=ROOT/PKG/"LATEST.json"
    if not vendor.is_dir() or not archive.is_file() or not runs.is_dir() or not latest.is_file():
        raise FileNotFoundError("Expected source archive and run evidence are incomplete")
    files={}
    for p in vendor.rglob("*"):
        if p.is_file():files[p.relative_to(ROOT).as_posix()]=p
    files[archive.relative_to(ROOT).as_posix()]=archive
    for p in runs.rglob("*"):
        if p.is_file() and "__pycache__" not in p.parts and p.suffix!=".pyc":files[p.relative_to(ROOT).as_posix()]=p
    files[latest.relative_to(ROOT).as_posix()]=latest
    base=api("git/commits/"+source,token)["tree"]["sha"]; entries=[]
    for path,p in sorted(files.items()):
        raw=p.read_bytes()
        try:body={"content":raw.decode("utf-8"),"encoding":"utf-8"}
        except UnicodeDecodeError:body={"content":base64.b64encode(raw).decode(),"encoding":"base64"}
        blob=api("git/blobs",token,body,"POST")["sha"]
        entries.append({"path":path,"mode":"100644","type":"blob","sha":blob})
    tree=api("git/trees",token,{"base_tree":base,"tree":entries},"POST")["sha"]
    commit=api("git/commits",token,{"message":"Publish full MULTING v25 author archive and run "+run,
          "tree":tree,"parents":[source]},"POST")["sha"]
    api("git/refs/heads/"+BRANCH,token,{"sha":commit,"force":False},"PATCH")
    print(json.dumps({"run_id":run,"published_commit":commit,"published_files":len(entries),"deleted_files":0}))
if __name__=="__main__":main()
