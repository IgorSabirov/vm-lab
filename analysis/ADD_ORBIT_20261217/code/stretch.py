import sys,csv,itertools
from pathlib import Path
from collections import Counter,defaultdict
from model import r,seed_data
base=Path(sys.argv[1])/'stretch'
if len(sys.argv)>2:
    base.mkdir(exist_ok=True)
    with (base/'cases').open('w') as out:
        for k in 'AB':
            x=r.named(seed_data(k,1))
            while r.nf(r.word(x)): x=r.forward(x)
            z=''.join(map(str,r.word(x)))
            for i in range(len(z)+1):
                y=z[:i]+'0'+z[i:] if i else z
                print(f'{k}_{i}','A',y,850,0,file=out)
    sys.exit()
f=csv.reader((base/'events.csv').open());next(f);ref={};report=Counter()
with (base/'comparison.csv').open('w',newline='') as out:
    w=csv.writer(out);w.writerow('word edge ray tag1 tag2 first second ref_first ref_second diff1 diff2'.split())
    for idx,rows in itertools.groupby(f,lambda a:a[0]):
        k,i=idx.split('_')
        d=defaultdict(list)
        for _,side,t,u,v,q,_,_ in rows:d[side,u,v].append((int(t),int(q)))
        for key,seq in d.items():
            s,u,v=key
            periods=[t1-t0 for (t0,q0),(t1,q1) in zip(seq,seq[1:]) if abs(q1-q0)==1]
            if len(periods)<2:continue
            if i=='0':ref[k,key]=periods[:2];continue
            a,b=periods[:2];j,h=ref.get((k,key),[0,0])
            w.writerow([k,i,s,u,v,a,b,j,h,a-j,b-h]);report[s,a-j,b-h]+=1
print('baseline pairs with 2 complete windings',Counter(key[1][0] for key in ref),'insertions',report)
assert report['1',1,1]==144*(23+19)
assert all(z['restored']=='1' for z in csv.DictReader((base/'rays.csv').open()))
