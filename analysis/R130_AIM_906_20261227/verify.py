"""Check the published bytes and the two results. Run with python3 -B verify.py."""
import csv, hashlib, json, subprocess, sys, time, zipfile
from pathlib import Path
from collections import Counter
assert __debug__, "Run without -O"
t0=time.perf_counter()
P=Path(__file__).resolve().parent
A=P/"Aim_906"
D=A/"Triple_906/base/inputs"
def sha(data):return hashlib.sha256(data).hexdigest()
def git(data):return hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()
def read(p):
    with p.open(encoding='utf8',newline='') as f:return list(csv.DictReader(f))
archive=P/'Aim_906.zip'
assert sha(archive.read_bytes())=='5040d0cbbe2754a443192f9130efea40be9a6778a6383d1c8ffdfdb7f895176e'
with zipfile.ZipFile(archive) as z:
    members={f.relative_to(P).as_posix() for f in A.rglob('*') if f.is_file()}
    assert len(members)==len(z.namelist())==167 and set(z.namelist())==members
    for k in sorted(members):assert z.read(k)==(P/k).read_bytes(),k
print('ZIP matches 167 files including the inner manifest',flush=True)
r130=(A/'Triple_906/base/code/r130_reference.py').read_bytes()
assert git(r130)=='b3f6c4aff5911c3d2d4097c3c758f14567c7cd3d'
assert r130.endswith(b'\n') and git(r130[:-1])=='f60f2f07bdedaac5ecd8557bb4b85b08d9d7b951'
for args in [['check_manifest.py','verify','.'],['Aim_Check_906.py']]:
    subprocess.run([sys.executable,'-B',*args],cwd=A,check=True)
classes={r['Z']:int(r['class']) for r in read(D/'single_starts.csv')}
words=json.loads((D/'single.json').read_text())['words']
assert len(classes)==12630
edges=set(); counts=Counter()
for row in read(D/'constraints.csv'):
    a,i,b,j,k=(row[x] for x in ('Z1','t1','Z2','t2','xor'))
    x,y=(classes[a],int(i)),(classes[b],int(j))
    edges.add((x,y,int(k)));edges.add((y,x,int(k)))
    assert int(words[x[0]][x[1]-1])^int(words[y[0]][y[1]-1])==int(k)
    counts[int(k)]+=1
assert counts=={0:8581,1:334}
assert ((0,4),(0,1),1) in edges and ((0,1),(3,4),0) in edges
# Generate fresh torus histories for mechanism 24 in both directions.
sys.path.insert(0,str(A/'Triple_906/base/code'))
import vtorus as v
origin=13; L=32
for sign in (1,-1):
    ref=next(i for i in read(A/'Triple_906/data/verify/verified.csv') if i['id']=='24' and int(i['sign'])==sign)
    assert [int(ref[k]) for k in ('mode','mx','my')]==[1,2,1]
    series=[]
    for idx,pair in enumerate(['11','12','22','21']):
        if sign<0:pair=pair.translate(str.maketrans('12','21'))
        g=ref['grid'].replace('u',pair[0]).replace('v',pair[1])
        z=v.toboard([(i%4+origin,i//4+origin,int(c))for i,c in enumerate(g)if c!='0'],L)
        N=''
        for t in range(11):
            N+=str((z[0][origin+1]&z[1][origin+1])>>(origin+2)&1)
            z=v.step(z,sign,L,1)
        series.append(N)
        calc=''.join(str(int(N[t-2]=='0' and '1' in N[t-1:t+1]))for t in range(4,11))
        assert calc==words[idx]
    assert (series[0][5:8],series[3][5:8])==('011','111')
    print('No. 24',sign,'8581 equalities, 334 conflicts, 2 samples insufficient, 3 sufficient')
print('PASS',round(time.perf_counter()-t0,3),'s')
