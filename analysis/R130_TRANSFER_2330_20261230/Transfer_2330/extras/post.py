"""Post-process the two existing experimental archives. No new dynamics."""
import argparse, csv, hashlib, io, json, zipfile
from pathlib import Path
from collections import defaultdict, Counter
from fractions import Fraction

root = Path(__file__).resolve().parent
labels = ('direct','cold1024','hotP','defP','hotM','defM')
patterns = ('7BC','46980','A','B')
def write(path, header, rows):
    with path.open('w', newline='', encoding='utf-8') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)

def extract(elastic, memory, target):
    sources=[]
    def read(zipf, name):
        raw=zipf.read(name)
        sources[-1]['members'][name]={'bytes':len(raw),'sha256':hashlib.sha256(raw).hexdigest()}
        return csv.DictReader(io.StringIO(raw.decode()))
    for path in [elastic,memory]:
        sources.append(dict(name=path.name,bytes=path.stat().st_size,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),members={}))
        with zipfile.ZipFile(path) as z:
            if path==elastic:
                rows=read(z,'Elastic_906/meter/markers.csv')
                write(target/'markers.csv','case letters j loss',([r[k] for k in ('case','letters','j','loss')] for r in rows if r['case'] in labels))
            else:
                def cases():
                    for mesh in ('data','fine'):
                        for seed in (90600,90601):
                            for sign in (1,-1):
                                rows=read(z,f'Memory_906/sweep/{mesh}/cases_{seed}_{sign}.csv')
                                for r in rows:
                                    if r['comparator']=='sham':
                                        assert (int(r['seed']),int(r['sign']))==(seed,sign)
                                        yield [mesh]+[r[k] for k in ('seed','sign','pattern','start','port','length_k','both_length','other_length')]
                write(target/'cases.csv','mesh seed sign pattern start port length_k both_length other_length',cases())
    (target/'sources.json').write_text(json.dumps(sources,indent=2)+'\n')

def compute(source, out):
    seen=set()
    events=defaultdict(set)
    with (source/'markers.csv').open() as f:
        for r in csv.DictReader(f):
            label=r['case']
            k=r['letters'],int(r['j'])
            assert (label,k) not in seen and r['loss'] in ('0','1')
            seen.add((label,k))
            if r['loss']=='1':
                events[label].add(k)
    keys={k for _,k in seen}
    assert len(keys)==128 and seen=={(l,k) for l in labels for k in keys}
    output=[]
    joint=[]
    for a,b,c,d in [('direct','cold1024','hotP','defP'),('hotP','defP','hotM','defM')]:
        pairs=Counter(((k in events[b])-(k in events[a]),(k in events[d])-(k in events[c])) for k in keys)
        joint.extend([a,b,c,d,i,j,pairs[i,j]] for i in (-1,0,1) for j in (-1,0,1))
    write(out/'joint_changes.csv','a b c d b_minus_a d_minus_c n',joint)
    events['cold_changes']=events['direct']^events['cold1024']
    events['hot_changes']=events['hotP']^events['defP']
    for l,r in [('direct','cold1024'),('hotP','defP'),('hotM','defM'),('cold_changes','hot_changes')]:
        a,b=events[l],events[r]
        output.append([l,r,len(a),len(b),len(a-b),len(b-a),len(a&b),len(a|b),len(a^b),str(Fraction(len(a&b),len(a|b)))])
    write(out/'jaccard.csv','first second n1 n2 removed added intersection union xor jaccard',output)
    write(out/'paired.csv','letters j '+' '.join(labels)+' cold_changes hot_changes',([*k]+[int(k in events[l]) for l in labels+('cold_changes','hot_changes')] for k in sorted(keys)))
    count=defaultdict(Counter)
    matched=defaultdict(dict)
    seen=set()
    with (source/'cases.csv').open() as f:
        for r in csv.DictReader(f):
            mesh,p,s=r['mesh'],r['pattern'],r['sign']
            key=mesh,p,s,r['seed'],r['start'],r['port']
            assert key not in seen and p in patterns
            seen.add(key)
            i=int(r['length_k'])
            assert 0<=i<=16
            if i:
                d=int(r['both_length'])-int(r['other_length'])
                assert d!=0
            else:
                assert not r['both_length'] and not r['other_length']
                d=0
            count[mesh,p,s][d]+=1
            matched[mesh][key[1:]]=i,d
    assert len(seen)==2*(17496+96)
    assert matched['data']==matched['fine']
    bins=max(abs(v) for c in count.values() for v in c)
    output=[]
    for mesh in ('data','fine'):
        for group in [*[(p,) for p in patterns],patterns[:2],patterns[2:]]:
            for signs in [('1',),('-1',),('1','-1')]:
                c=sum((count[mesh,p,s] for p in group for s in signs),Counter())
                n=sum(c.values())
                assert n==(4374 if group[0] in patterns[:2] else 24)*len(group)*len(signs)
                output.append([mesh,'+'.join(group),signs[0] if len(signs)==1 else 'both',n,c[0]]+[c[i]+c[-i] for i in range(1,bins+1)]+[c[i] for i in range(-bins,bins+1) if i])
    write(out/'histogram.csv','mesh patterns sign n no_event '+' '.join(f'abs{i}' for i in range(1,bins+1))+' '+' '.join(f'signed{i:+d}' for i in range(-bins,bins+1) if i),output)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Checks require active assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('out',type=Path)
    ap.add_argument('--extract',nargs=2,type=Path,metavar=('ELASTIC','MEMORY'))
    a=ap.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    if a.extract:
        extract(*a.extract,a.out)
    compute(a.out if a.extract else root,a.out)
