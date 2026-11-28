#!/usr/bin/env python3
"""Append one review and its backlinks; preserve every existing result and status."""
from __future__ import annotations
import copy,hashlib,json,subprocess
from pathlib import Path
ROOT=Path(__file__).resolve().parents[3]
P=Path(__file__).resolve().parent
PACKAGE=P.relative_to(ROOT).as_posix()
MAIN="analysis/NOW_RESULTS_SYNTHESIS_20261106/RESULTS_REGISTER.json"
QUESTIONS="analysis/NOW_RESULTS_SYNTHESIS_20261106/OPEN_QUESTIONS.json"
def stable(obj):
    return hashlib.sha256(json.dumps(obj,ensure_ascii=False,sort_keys=True,separators=(",",":")).encode()).hexdigest()
def main():
    plan=json.loads((P/"REGISTRATION.json").read_text()); main=json.loads((ROOT/MAIN).read_text())
    before=copy.deepcopy(main["results"]); questions=(ROOT/QUESTIONS).read_bytes()
    question_count=len(json.loads(questions)["questions"])
    assert len(before)==150 and question_count==14
    source_state=stable(before)
    review={k:copy.deepcopy(v) for k,v in plan.items() if k!="standalone_cards"}
    review["managed_sources"]=[f.relative_to(ROOT).as_posix() for f in sorted(P.rglob("*"))
                               if f.is_file() and "__pycache__" not in f.parts
                               and f.name not in {"REGISTRATION_RECEIPT.json","PUBLICATION_RECEIPT.json"}]
    matches=[x for x in main.get("external_reviews",[]) if x["id"]==plan["id"]]
    if len(matches)>1: raise AssertionError("Duplicate review id")
    if matches: main["external_reviews"][main["external_reviews"].index(matches[0])]=review
    else: main.setdefault("external_reviews",[]).append(review)
    revision={"id":plan["id"],"date":plan["date"],"base_commit":plan["base_commit"],"report":plan["report"],
              "new_records":[],"linked_results":[x["target"].split(":")[1] for x in plan["links"] if x["target"].startswith("result:")],
              "linked_questions":[x["target"].split(":")[1] for x in plan["links"] if x["target"].startswith("question:")],
              "scientific_status_promoted":False,
              "note":"Сравнение Квина с #224; точные контрпримеры к чрезмерным выводам, ненулевая Sol-кривизна, актуальная граница R133."}
    old=[x for x in main.get("revision_history",[]) if x.get("id")==plan["id"]]
    if old:
        assert len(old)==1
        main["revision_history"][main["revision_history"].index(old[0])]=revision
    else: main.setdefault("revision_history",[]).append(revision)
    assert main["results"]==before
    (ROOT/MAIN).write_text(json.dumps(main,ensure_ascii=False,indent=2)+"\n")
    import re
    for row in plan["standalone_cards"]:
        path=ROOT/row["path"]; text=path.read_text()
        begin="<!-- gravity-review:"+plan["id"]+" -->"; end="<!-- /gravity-review:"+plan["id"]+" -->"
        block=(begin+"\n## Гравитационный разрез #224 — 28 ноября 2026\n\n"+row["claim"]+
               "\n\n[Полный разбор и данные](../PR222_PR223_BRIDGE_20261128/gravity_review/REPORT.md#"+row["anchor"]+
               "). Тип связи: "+chr(96)+row["relation"]+chr(96)+". Научный статус карточки не повышается.\n"+end)
        if begin in text: text=re.sub(re.escape(begin)+r".*?"+re.escape(end),lambda _:block,text,flags=re.S)
        else: text=text.rstrip()+"\n\n"+block+"\n"
        path.write_text(text)
    subprocess.run(["python","tools/registry_links.py","--write"],cwd=ROOT,check=True)
    subprocess.run(["python","tools/registry_links.py"],cwd=ROOT,check=True)
    current=json.loads((ROOT/MAIN).read_text())
    assert stable(current["results"])==source_state and current["results"]==before
    assert (ROOT/QUESTIONS).read_bytes()==questions
    index=json.loads((ROOT/"analysis/REGISTRY_LINKS/INDEX.json").read_text())
    for row in plan["links"]:
        assert any(e["source"]=="review:"+plan["id"] and e["target"]==row["target"] and e["relation"]==row["relation"] for e in index["edges"])
    receipt={"status":"PASS","results_preserved":len(before),"questions_preserved":question_count,
             "original_result_records_sha256":source_state,"scientific_status_promoted":False,
             "links":len(plan["links"]),"standalone_cards":len(plan["standalone_cards"]),
             "registry_compiler":"tools/registry_links.py"}
    (P/"REGISTRATION_RECEIPT.json").write_text(json.dumps(receipt,ensure_ascii=False,indent=2)+"\n")
    print(json.dumps(receipt,ensure_ascii=False))
if __name__=="__main__": main()
