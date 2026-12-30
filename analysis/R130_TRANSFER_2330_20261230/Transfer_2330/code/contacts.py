import math,zipfile,io,csv,collections,sys,subprocess,json
from pathlib import Path
R=Path(__file__).resolve().parents[1]
out=Path(sys.argv[1])
pc=zipfile.ZipFile(R/'inputs'/'PairClock_906.zip')
def table(name):
    return csv.DictReader(io.StringIO(pc.read('PairClock_906/data/'+name+'.csv').decode()))
source={(a['word'],a['sign']):a for a in table('runs')if a['law']=='G'}
names=sorted({w for w,s in source})
assert len(names)==22201
plan=json.loads((R/'plan.json').read_text())
focus=list(dict.fromkeys(['906','2330',plan['primary'],'2303','2033','906834','3','33','23302330','233','23300','0103','3000000300000000']))
def canon(w):return min(w[i:]+w[:i]for i in range(len(w)))
words=names+[w for w in focus if w not in names]
with (out/'contacts.csv').open('w')as f:subprocess.run([sys.argv[2]],input='\n'.join(words)+'\n',text=True,stdout=f,check=True)
sums=collections.defaultdict(collections.Counter)
short=[];matches=0
with (out/'contacts.csv').open()as f:
    rd=csv.DictReader(f)
    for r in rd:
        w,s=r['word'],r['sign']
        if w in focus:short.append(r)
        if (canon(w),s) in source:
            old=source[canon(w),s]
            assert (old['L'],old['triples'],old['eqP'])==(r['L256'],r['triples'],r['D2_P'])
        if (w,s) not in source:continue
        matches+=1
        for k in list(r)[4:]:
            sums[s][k]+=int(r[k])
    assert matches==44402
    with (out/'focus.csv').open('w')as g:
        outc=csv.DictWriter(g,fieldnames=rd.fieldnames);outc.writeheader();outc.writerows(short)
        for s in ['1','-1']:outc.writerow(dict(word='all_22201',sign=s,**sums[s]))
print(matches,'rows reproduced, length and two event counts per row')
