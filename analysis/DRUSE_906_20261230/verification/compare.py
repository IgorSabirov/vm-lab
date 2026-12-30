"""Audit original manifests against the publication including repacked numeric containers."""
from pathlib import Path
import hashlib,sys,collections
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base))
from materialize import sha,digest,spec
def main():
 refs=spec()
 for line in (base/'verification/supplement.tsv').read_text().splitlines():del refs[line.split('\t')[-1]]
 for name,expected in [('Druse_906',509),('Druse_G3_906',474),('Druse_Cycles_906',591)]:
  src=base/name
  mf=src/'ORIGINAL.sha256'if name=='Druse_Cycles_906'else base/'verification'/(name+'.original.sha256')
  seen=set();total=collections.Counter()
  for line in mf.read_text().splitlines():
   h,k=line.split('  ',1)
   assert k not in seen and not Path(k).is_absolute() and '..' not in Path(k).parts
   seen.add(k)
   target=src/k;key=name+'/'+k
   if not target.exists():
    assert name=='Druse_906'and k.startswith(('logs/','trials/')) and key not in refs
    total['transient_logs']+=1;continue
   data=target.read_bytes()
   if sha(data)==h:total['identical']+=1;continue
   if key in refs and refs[key][0]==h and refs[key][1]!='-':
    assert digest(data)==refs[key][1],key
    total['lossless_repack']+=1;continue
   assert key in changed,key
   total['documented_changes']+=1
  assert len(seen)==expected
  assert all(k.split('/',1)[1]in seen for k in refs if k.startswith(name+'/')and k.endswith(('.npz','.npy')))
  print(name,len(seen),dict(total))
changed={
 'Druse_906/'+p for p in ['README.md','main.sh','Druse_906.html','code/links.json','code/report.in','code/nextgen.py']
}|{'Druse_G3_906/'+p for p in ['README.md','g3/rev/REV.md','g3/ancestor/ANCESTRY.md','g3/ancestor/persistence.py','g3/cold.py']}|{
 'Druse_Cycles_906/'+p for p in ['README.md','replay.sh','reverse/README.md']}
if __name__=='__main__':main()
