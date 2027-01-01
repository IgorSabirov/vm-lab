import json, pathlib, subprocess, sys, zipfile, hashlib
root=pathlib.Path(__file__).resolve().parents[1]
with zipfile.ZipFile(root/'inputs/actions_44082471150.zip') as ar:
    files=json.loads(ar.read('COMPARISON.json'))['json_files'] + ['RAW_DECODED_SHA256.json']
items=[]
rev='d2d0252f4237087552e61cb69894ad3fd6dec0aa'
for k in files:
    src='reproductions/R130_COPILOT_20261117/reference/'+k
    data=subprocess.check_output(['git','-C',sys.argv[1],'show',rev+':'+src])
    dst=root/'inputs/previous_reference'/k
    dst.parent.mkdir(exist_ok=True,parents=True)
    dst.write_bytes(data)
    items.append(dict(revision=rev,source=src,path=str(dst.relative_to(root)),sha256=hashlib.sha256(data).hexdigest()))
(root/'evidence/reference_sources.json').write_text(json.dumps(items,indent=2)+'\n')
