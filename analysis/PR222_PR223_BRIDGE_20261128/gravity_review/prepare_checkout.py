#!/usr/bin/env python3
"""Materialize only the existing registry dependencies and this review."""
import json, subprocess
from pathlib import Path
ROOT=Path(__file__).resolve().parents[3]
PACKAGE="analysis/PR222_PR223_BRIDGE_20261128/gravity_review"
MAIN="analysis/NOW_RESULTS_SYNTHESIS_20261106/RESULTS_REGISTER.json"
EXT="analysis/FOUR_CANDIDATE_INTEGRATION_20261108/SOURCE_INDEX.json"
def main():
    tracked=set(subprocess.check_output(["git","ls-tree","-r","--name-only","HEAD"],cwd=ROOT,text=True).splitlines())
    reg=json.loads((ROOT/MAIN).read_text()); external=json.loads((ROOT/EXT).read_text())
    plan=json.loads((ROOT/PACKAGE/"REGISTRATION.json").read_text())
    needed={MAIN,MAIN.replace(".json",".md"),EXT,"tools/registry_links.py",
            "analysis/NOW_RESULTS_SYNTHESIS_20261106/OPEN_QUESTIONS.json",
            "analysis/NOW_RESULTS_SYNTHESIS_20261106/OPEN_QUESTIONS.md",
            "analysis/FOUNDATIONS_LITERATURE_20261103/PREMISES_CURRENT.md",
            "analysis/FOUNDATIONS_LITERATURE_20261103/PREMISES_CURRENT.json",
            "analysis/REGISTRY_LINKS/INDEX.json","analysis/REGISTRY_LINKS/INDEX.md"}
    for item in reg["results"]+reg.get("external_reviews",[])+external.get("external_integrations",[]):
        needed.update(item.get("managed_sources",[]))
        if item.get("contract"): needed.add(item["contract"])
    if reg.get("model_atlas"): needed.add(reg["model_atlas"])
    needed.update(x["path"] for x in plan["standalone_cards"])
    for path in tracked:
        if path.startswith(PACKAGE+"/") or path.startswith("decisions/"): needed.add(path)
    for file in (ROOT/"decisions").glob("D*.json"):
        obj=json.loads(file.read_text())
        if obj.get("ratification",{}).get("reference"): needed.add(obj["ratification"]["reference"])
    missing=needed-tracked
    if missing: raise AssertionError("Missing existing materialization inputs: "+repr(sorted(missing)))
    subprocess.run(["git","sparse-checkout","set","--no-cone","--stdin"],cwd=ROOT,
                   input="".join("/"+x+"\n" for x in sorted(needed)),text=True,check=True)
    print(json.dumps({"materialized_paths":len(needed),"existing_inputs_only":True}))
if __name__=="__main__": main()
