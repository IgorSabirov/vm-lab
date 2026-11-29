"""Replay the reviewed numeric cells at fixed source hashes. Optional argument: original Quinn transcript."""
from pathlib import Path
import argparse
import difflib
import hashlib
import json
import os
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
GROK = "e42834b152a212316b14f0c32b5079c8bb67497017fd4a6e948e6728136a4970"
QUINN = "ed9a1f05cadf7078b6e6978f4f2d3d172197ea7f88dcdb69bc66df2f4cde1278"


def cells(path, expected_hash, spans, shell_marker=False):
    data = path.read_bytes()
    assert hashlib.sha256(data).hexdigest() == expected_hash
    lines = data.decode().split("\n")
    receipts = []
    for start, end, first, last in spans:
        code = "\n".join(lines[start-1:end]) + "\n"
        expected = lines[first-1:last].copy()
        if shell_marker:
            expected[0] = expected[0].removeprefix("PY")
        with tempfile.TemporaryDirectory() as d:
            proc = subprocess.run([sys.executable, "-I", "-c", code], cwd=d,
                                  capture_output=True, text=True, timeout=120,
                                  env={**os.environ,"OPENBLAS_NUM_THREADS":"1"})
        stdout = proc.stdout.strip()
        expected_text = "\n".join(expected).strip()
        summary = {"source_lines":[start,end], "output_lines":[first,last],
                   "returncode":proc.returncode, "exact_stdout":stdout==expected_text,
                   "stdout_sha256":hashlib.sha256(stdout.encode()).hexdigest()}
        useful = [s for s in stdout.splitlines() if "FAIL" in s or "PASS" in s or "error" in s.lower()]
        summary["diagnostics"] = useful
        if not summary["exact_stdout"]:
            edits=difflib.SequenceMatcher(None, expected_text.splitlines(), stdout.splitlines(), autojunk=False)
            summary["differences"]=[{"type":op,"expected":expected_text.splitlines()[i:j],
                                      "obtained":stdout.splitlines()[k:l]} for op,i,j,k,l in edits.get_opcodes() if op!="equal"]
        if proc.returncode:
            summary["exception"] = proc.stderr.strip().splitlines()[-1]
        receipts.append(summary)
    return receipts


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("quinn",nargs="?",type=Path)
    args=parser.parse_args()
    result={"grok":cells(HERE/"sources/grok_dynamics.txt",GROK,
                         [(2,283,284,358),(361,612,613,679),(682,770,771,805)],True)}
    if args.quinn:
        result["quinn"]=cells(args.quinn,QUINN,[(1148,1268,1270,1297),(1301,1462,1464,1464),
                          (1467,1597,1599,1633),(1651,1762,1764,1764),(1767,1914,1916,1951),
                          (1954,2048,2050,2074)])
    print(json.dumps(result,ensure_ascii=False,indent=2))
