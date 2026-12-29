"""Independent test of time extraction on dense words with explicit edges."""
import sys,csv,json
from collections import defaultdict,Counter
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent/'laws'))
import dense
def main(d):
    words=defaultdict(dict)
    f=csv.reader((d/'timestamps.csv').open());next(f)
    for group,w,l,s,a,b,mode,*ts in f:
        words[group,w,l,int(s)][int(a),int(b),mode]=list(map(int,ts))
    tally=Counter()
    for (group,w,l,s),data in words.items():
        dense.law=l
        horizon=2048 if group in ('alias','main') else 512
        z=dense.parse(w)
        seen=defaultdict(list)
        for t in range(horizon):
            y,z=dense.step(z,s)
            for i,(m,a,b) in enumerate(y):
                if a is not None and b is not None:
                    seen[a,b,'T'].append(t)
                    if m!=(12 if s>0 else 3):
                        seen[a,b,'E'].append(t)
                v,aa,bb=y[(i+1)%len(y)]
                if s>0 and (m,v)==(8,4):seen[aa,b,'E'].append(t)
                if s<0 and (m,v)==(1,2):seen[a,bb,'E'].append(t)
        assert not (seen.keys()-data.keys())
        for k,ts in data.items():
            sample=[i for i in ts if i<horizon]
            assert sample==seen[k][:len(ts)] and len(seen[k])<=len(ts),(w,s,k,len(ts),len(seen[k]))
            tally[k[2]]+=len(sample)
        tally['ticks']+=horizon
        tally['trajectories']+=1
    for m in (4,8):
        c=words['alias','906'*m,'G',-1]
        tt=[8*k*k+58*k+17 for k in range(1280)]
        mm=[8*k*k+66*k+52 for k in range(1280)]
        assert c[0,6,'T']==tt
        assert c[0,6,'E']==(tt if m==8 else sorted(tt+mm)[:1280])
        assert 52 in c[0,2*(7%m),'E']
    assert len(words)==191
    print(dict(tally))
    C=defaultdict(Counter)
    for row in csv.DictReader((d/'scored.csv').open()):
        if row['B']=='*':continue
        g,l,ch,n=row['cohort'],row['law'],row['channel'],int(row['prefix'])
        assert row['target']
        if (g=='extra' and n!=(8192 if row['word'] in ('1333','2333') and row['sign']=='1' else 1024)) or (g!='extra' and n!=512):continue
        c=C[g,l,ch];c['trials']+=1
        c['forecast']+=int(row['predicted256'] or 0);c['first']+=int(row['first_ok'] or 0)
        for name in ('gcd','index'):
            a=row[name+'_ok']
            c[name+('_ok' if a=='1' else '_wrong' if a=='0' else '_skip')]+=1
    with (d/'combined.csv').open('w')as o:
        wr=csv.writer(o)
        tags='trials first forecast gcd_ok gcd_wrong gcd_skip index_ok index_wrong index_skip'.split()
        wr.writerow('cohort law channel'.split()+tags)
        for k,c in sorted(C.items()):wr.writerow([*k,*[c[key]for key in tags]])
    assert C['main','G','T']['gcd_ok']==122
    assert C['extra','G','E']['index_ok']==656
    assert C['alias','G','E']['index_ok']==320
if __name__=='__main__':main(Path(sys.argv[1]))
