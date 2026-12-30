"""Validate the declared file ancestry, evidence and reference comparisons."""
import csv, json, hashlib, io,sys,zipfile,subprocess
from pathlib import Path
from fractions import Fraction
from rebuild import R,REPO,T,check,rows,links
p=R/T
def read(f):
    with f.open()as s:return list(csv.DictReader(s))
for r in rows:check((R/r['path']).read_bytes(),r)
subprocess.run([sys.executable,'-B','check_manifest.py','verify','.'],cwd=p,check=True)
assert len(rows)==187 and sum(x['stage']=='rebuild'for x in rows)==128
with zipfile.ZipFile(p/'inputs/PairClock_906.zip')as z:
    for r in links:
        b=z.read(r['local_member']) if r['local_member'].startswith('PairClock') else (R/r['local_member']).read_bytes()
        check(b,r)
        if '--upstream' in sys.argv:check((REPO/r['git_path']).read_bytes(),r)
    phase={(v['word'],v['sign']):v['kappa']for v in csv.DictReader(io.StringIO(z.read('PairClock_906/data/phase.csv').decode()))}
data=read(p/'runs/comparison.csv')
assert {(x['word'],x['sign']):x['actual_kappa']for x in data if x['test']=='PairClock'}==phase
assert len(phase)==14 and len(links)==20 and len(data)==70
assert [(x['word'],x['sign'],x['reference_kappa'],x['actual_kappa'])for x in data if x['outcome']=='refuted']==[('3000000300000000','-1','8','1/4')]
for x in data:
    if x['period']:
        assert x['period']=='20' and x['actual_kappa']=='0'
        continue
    g=int(x['S'])-int(x['M']);h=int(x['h'])
    assert int(x['d'])==g*h and Fraction(x['actual_kappa'])==Fraction(g,h)
    if x['word'].startswith('233') and set(x['word'][3:])<={'0'}:
        n=len(x['word'])-3
        expected=('18/7','21/20') if n%2 else ('4/31','45/17' if n else '36/13')
        assert x['actual_kappa']==expected[int(x['sign']=='-1')]
lens=read(p/'runs/lengths.csv')
assert all(r['reference']==r['obtained'] for r in lens)
assert sum(int(r['obtained'])for r in lens if r['test']=='event_stream')==63383
assert sum(r['test']=='forecast_u' for r in lens)==5
assert sum(r['test']=='PairClock_length'for r in lens)==294
assert len(read(p/'extras/cases.csv'))==35184
assert len(read(p/'runs/fits.csv'))==360
assert len(read(p/'two_threes/family.csv'))==63 and len(read(p/'two_threes/masks.csv'))==156
assert sum(r['word']=='all_22201' for r in read(p/'runs/focus.csv'))==2
print('20 ancestry links, 14 baseline branches, 70 comparison rows, 63,383 length changes, 35,184 Memory rows. OK')

# Separate historical provenance from the direction of a later reconstruction.
graph=json.loads((R/'lineage.json').read_text())
assert graph['base']==json.loads((R/'ancestry_blobs.json').read_text())['commit']
assert {m['pr'] for m in links}=={303,305,306,307,315,317}
for a,b,description,path,relationship in graph['edges']:
    assert a and b and description and relationship and (R/path).is_file()
    if relationship=='replay_copy':
        assert any(x[0]==b and x[1]==a and x[4]=='preserved_copy' for x in graph['edges'])
def confirm(path,ref):
    blob=path.read_bytes()
    assert len(blob)==ref['bytes'] and hashlib.sha256(blob).hexdigest()==ref['sha256'],path
sources=json.loads((p/'sources.json').read_text())
confirm(p/'inputs/PairClock_906.zip',sources['original'])
assert len(sources['adapted']['members'])==5
for ref in sources['adapted']['members']:
    confirm(p/'inputs'/ref['filename'],ref)
elastic,memory=json.loads((p/'extras/sources.json').read_text())
# markers.csv is a four-field projection of six preparations. The full file has another digest.
markers=read(p/'extras/markers.csv')
names={'direct','cold1024','hotP','defP','hotM','defM'}
keys={(r['letters'],r['j']) for r in markers}
assert len(keys)==128 and len(markers)==768
assert {(r['case'],(r['letters'],r['j'])) for r in markers}=={(name,k) for name in names for k in keys}
assert all(r['loss'] in ('0','1') for r in markers)
if '--controls' in sys.argv:
    import tempfile
    original=Path(sys.argv[sys.argv.index('--controls')+1]).resolve()
    paths=[original/s['name'] for s in (elastic,memory)]
    for z,s in zip(paths,(elastic,memory)):confirm(z,s)
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run([sys.executable,'-B',str(p/'extras/post.py'),tmp,'--extract',*paths],check=True)
        for name in ('sources.json','markers.csv','cases.csv','jaccard.csv','paired.csv','joint_changes.csv','histogram.csv'):
            assert (Path(tmp)/name).read_bytes()==(p/'extras'/name).read_bytes(),name
        print('Verified four-field Elastic projection and Memory subset against the two full control archives.')
signs=json.loads((R/'memory_restore/signs.json').read_text())
assert memory['sha256']==signs['archive_sha256'] and len(signs['trees'])==8
for tree,record in signs['trees'].items():
    assert record['cases_sha256']==memory['members'][tree.replace('/tree_','/cases_')]['sha256']
for gap,word in [('r=0','233'),('r odd','2330'),('r even and positive','23300')]:
    assert graph['results'][gap]==[next(x['actual_kappa'] for x in data if x['word']==word and x['sign']==s) for s in ('1','-1')]
assert graph['results']['W odd equal']==[phase['33',s] for s in ('1','-1')]
assert graph['results']['W odd unequal']==[phase['906',s] for s in ('1','-1')]
print('Verified typed edges, family coefficients, 5 Audit inputs, Elastic markers and 8 Memory log identifiers.')
