"""Read selected immutable objects from an existing clone, without modifying its tree."""
import hashlib, json, pathlib, subprocess, sys
root=pathlib.Path(__file__).resolve().parents[1]
repo=sys.argv[1]
h='b45f05f06643d1c48621bc14ba3c27bce638f6a8'
n='d2d0252f4237087552e61cb69894ad3fd6dec0aa'
s='2c6f647ee4c9b87bc2918c6bf9a87e18b67a16a7'
hist='reproductions/R130_COPILOT_20261117'
current='analysis/ADD_C1_BLOCK_BOUND_20261211'
def git(*args):
 return subprocess.check_output(['git','-C',repo,*args])
files=[]
def get(rev,src,dst):
 data=git('show',rev+':'+src)
 blob=hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()
 assert git('rev-parse',rev+':'+src).decode().strip()==blob
 path=root/'inputs'/dst
 path.parent.mkdir(parents=True,exist_ok=True)
 path.write_bytes(data)
 files.append(dict(revision=rev,source=src,path=str(path.relative_to(root)),git_blob=blob,sha256=hashlib.sha256(data).hexdigest(),bytes=len(data)))
for f in ('README.md','verify.py','check_november.py','blocks.csv','check.json','november_curves.json','reproduction.json'):
 get(h,current+'/'+f,'december/ADD_C1_BLOCK_BOUND_20261211/'+f)
for f in ('ring_engine.py','graph_engine.py'):
 get(h,'analysis/ADD_C1_AUTHOR_REPRO_20261116/'+f,'december/ADD_C1_AUTHOR_REPRO_20261116/'+f)
for f in ('ADD_C1_SCIENCE_20261117/PLAN.json','ADD_C1_SCIENCE_20261117/run_science.py','ADD_C1_SCIENCE_20261117/science_engine.py','ADD_C1_LOCAL_REPRO_20261117/ring_engine.py','ADD_C1_LOCAL_REPRO_20261117/graph_engine.py'):
 get(n,hist+'/source/'+f,'author/'+f)
 assert git('rev-parse',n+':'+hist+'/source/'+f)==git('rev-parse',s+':'+hist+'/source/'+f)
get(s,'.github/workflows/r130-copilot-reproduction.yml','r130-copilot-reproduction.yml')
for seed in range(202611170,202611174):
 for direction in ('forward','backward'):
  for suffix in ('.csv.gz','_words.json.gz'):
   fn=f'uniform_{seed}_{direction}{suffix}'
   get(n,hist+'/results/44082471150/analysis/ADD_C1_SCIENCE_20261117/'+fn,'november/'+fn)
(root/'sources.json').write_text(json.dumps(files,indent=2)+'\n')
