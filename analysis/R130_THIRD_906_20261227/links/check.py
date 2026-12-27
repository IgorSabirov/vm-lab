"""Verify links to the previous code and replay the two Limit906 readings in QD."""
from pathlib import Path
import csv, hashlib, json, sys
if not __debug__:raise RuntimeError('use standard Python without -O')
base=Path(__file__).resolve().parents[1]
src=json.loads((base/'links/sources.json').read_text())
def sha(b):return hashlib.sha256(b).hexdigest()
def blob(b):return hashlib.sha1(b'blob '+str(len(b)).encode()+bytes([0])+b).hexdigest()
assert sha((base/'Third_906.zip').read_bytes())==src['archive_sha256']
assert len(src['github'])==15
for record in src['github']:
    if 'local' in record:
        content=(base/record['local']).read_bytes()
        if 'local_change' in record:
            assert content.endswith(b'\n\n') and record['repo']=='IgorSabirov/ToV'
            content=content[:-1]
        assert sha(content)==record['sha256'] and blob(content)==record['git_blob']
prev=dict((s.split('  ')[1],s.split('  ')[0])for s in (base/'third/inputs/contexts.txt').read_text().splitlines())
for name,d in src['prior_reports'].items():
    if name+'.html' in prev:assert d['sha256']==prev[name+'.html']
for r in src['github']:
    file=Path(r['path']).name
    if file in prev:assert r['sha256']==prev[file]
sys.path.insert(0,str(base/'third/inputs'))
import rule as f
import Control_906 as check
w=tuple(map(int,'111121221121222212112212'))
obs=[]
for t in range(230):
    after=f.D(w,1)
    next_state=f.step(w,1)
    assert after==check.collide(w,1)
    assert next_state==check.step(w,1) and f.step(next_state,-1)==check.step(next_state,-1)==w
    for t0,i,b,source,arrival,y in [(15,11,0,'193','213',2),(226,12,1,'314','293',1)]:
        if t0<=t<=t0+3:
            bits=(w[i]>>3&1,after[i]>>3&1)
            local=check.word(w[i-1:i+2])
            if t==t0:assert local==source and bits==(1-b,b)
            elif t<t0+3:assert bits==(b,b)
            else:assert local==arrival and bits[0]==b and after[i]==y
            obs.append((t0,i,t,local,*bits,after[i],check.word(w)))
    w=next_state
assert len(obs)==8 and (int(obs[3][3][1],16)^int(obs[7][3][1],16))==8
writer=csv.writer(sys.stdout,lineterminator='\n')
writer.writerow(('write_time','site','t','neighborhood_hex','bit8_in','bit8_after_D','center_after_D_decimal','state_hex'))
writer.writerows(obs)
