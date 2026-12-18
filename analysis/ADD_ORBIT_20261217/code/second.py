import csv,itertools,sys,random
from pathlib import Path
from collections import Counter, defaultdict
root=Path(sys.argv[1]);base=Path(__file__).resolve().parents[1]
rows={r['id']:r for r in csv.DictReader((root/'checks/link.csv').open())}
data=[]; examples=[]; hist=Counter()
for fn in sorted((base/'design').glob('*.txt')):
    with (root/'run'/fn.stem/'events.csv').open() as fp:
        it=csv.reader(fp);next(it)
        for idx,block in itertools.groupby(it,lambda a:a[0]):
            flip=int(rows[idx]['flip'])
            table=defaultdict(list)
            for _,s,t,u,v,a,_,_ in block:
                if t=='0' and s=='-1':continue
                table[u,v].append((int(t)*int(s)*(-1 if flip else 1),int(a)))
            for pair,tt in table.items():
                tt.sort()
                for (t,p),(u,q),(v,r) in zip(tt,tt[1:],tt[2:]):
                    if p!=q and q!=r:
                        delta=v-2*u+t
                        hist[idx,delta]+=1
                        if hist[idx,delta]==1:examples.append([rows[idx]['code'],*pair,t,u,v,q-p,r-q,delta])
with (root/'blind/second.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['code','tag1','tag2','t1','t2','t3','w1','w2','delta','number'])
    indexes={a['code']:idx for idx,a in rows.items()}
    w.writerows(r+[hist[indexes[r[0]],r[-1]]] for r in sorted(examples))
tasks={line.split()[0]:line.split()[2] for fn in (base/'design').glob('*.txt') for line in fn.read_text().splitlines()}
summary=defaultdict(Counter);law0=Counter()
with (root/'checks/second.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['id','law','P1','P2','delta','number','consistent'])
    for (idx,delta),count in hist.items():
        k=rows[idx]['law'];v=delta*(-1 if int(rows[idx]['flip']) else 1)
        seed=[int(x,16) for x in tasks[idx]]
        a,b,c,d=[sum((z>>j)&1 for z in seed) for j in range(4)]
        ok= v==a*b if k=='A' else v==-a*b if k=='D' else None
        w.writerow([idx,k,a*b,c*d,v,count,ok])
        summary[k]['pos' if v>0 else 'neg' if v<0 else 'zero']+=count
        if ok is False:summary[k]['bad']+=count
        if k=='X':law0[v]+=count
print(dict(summary))
print('X differences',law0.most_common(20))
