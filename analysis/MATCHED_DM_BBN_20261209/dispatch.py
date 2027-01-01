"""Use the project's pinned zero-argument MCP operation to request the fixed BBN run."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

ws=Path(os.environ["GITHUB_WORKSPACE"])
work=Path(os.environ["RUNNER_TEMP"])/"matched-bbn-dispatch"
work.mkdir()
shutil.copy2(ws/"prior/reproductions/BBN_COSMO_20261120/runtime/reproduction_tool.py",work/"tool.py")
out=ws/"results/bbn"
out.mkdir(parents=True,exist_ok=True)
toolspec={"mcpServers":{"bbn":{"command":sys.executable,"args":[str(work/"tool.py")],"tools":["execute","status"]}}}
prompt=("Start the frozen matched fermion/scalar PRIMAT and LINX calculation for vm-lab PR 259. "
        "Call bbn.execute once with no arguments. Then finish. GitHub Actions owns the worker.")
token=os.environ.get("COPILOT_GITHUB_TOKEN","")
cli=shutil.which("copilot")
ret=None
reason=None
t0=time.monotonic()
if token and cli:
    cmd=[cli,"-C",str(work),"--model","auto","--max-ai-credits","10","--disable-builtin-mcps",
         "--additional-mcp-config",json.dumps(toolspec),"--allow-tool","bbn(execute)",
         "--allow-tool","bbn(status)","--deny-tool","shell","--deny-tool","write","--deny-tool","url",
         "--excluded-tools","bash","powershell","edit","create","apply_patch","view","glob","grep",
         "web_fetch","task","ask_user","skill","read_bash","write_bash","list_bash","stop_bash",
         "--no-custom-instructions","--no-ask-user","--no-auto-update","--disable-client-telemetry",
         "--log-level","warning","-s"]
    try:
        ret=subprocess.run(cmd,cwd=work,input=prompt,text=True,stdout=subprocess.DEVNULL,
                           stderr=subprocess.DEVNULL,timeout=90).returncode
    except subprocess.TimeoutExpired:
        reason="dispatch session timed out"
else:
    reason="credential or client unavailable"
request=work/"results/COPILOT_EXECUTE_REQUEST.json"
asked=request.exists()
if asked: shutil.copy2(request,out/request.name)
receipt={"requested_by_native_copilot":asked,"cli_exit":ret,"service_status":reason,
         "elapsed_s":time.monotonic()-t0,"source_sha":os.environ["GITHUB_SHA"],
         "execution_host":"GitHub Actions","run_id":os.environ["GITHUB_RUN_ID"]}
(out/"dispatch.json").write_text(json.dumps(receipt,indent=2)+"\n")
print(receipt)
