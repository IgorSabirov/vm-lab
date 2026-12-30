from pathlib import Path
import os,itertools,csv,json,collections
from rings import tick,canon
import dense
here=Path(__file__).resolve().parent
os.chdir(here)
def key(z):
    j=next(i for i,t in enumerate(z)if t[2]==0)
    return z[j:]+z[:j]
def tab(name):
    with open(name)as f: return list(csv.DictReader(f))
def save(name,rows):
    if not rows:return
    with open(name,'w')as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader();w.writerows(rows)
def compute(rate,seed,s):
    group=collections.defaultdict(dict)
    d={int(x['prefix']):float(x['d']) for x in tab(f'{rate}/tree_{seed}_{s}.csv')}
    for row in tab(f'{rate}/cases_{seed}_{s}.csv'):
        if row['comparator']!='sham' or row['pattern'] in ('A','B'):continue
        j=int(row['port']);word=row['start']
        z=t=tuple(dense.parse(word));hist=[key(z)];ctrl=[key(t)]
        idx=1;wr='';rd='';dec=[]
        for k in range(16):
            r=(int(row['r_bits'],16)>>k)&1
            z,_,a=tick(z,s,j,r)
            assert a==(int(row['w_bits'],16)>>k)&1
            assert r==int(a and -s*d[idx]<0)
            dec.append(-s*d[idx] if a else None)
            t,_,b=tick(t,s,j,-s*d[1<<k]<0)
            assert b*int(-s*d[1<<k]<0)==(int(row['control_r_bits'],16)>>k)&1
            hist.append(key(z));ctrl.append(key(t));idx=2*idx+a;wr+=str(a);rd+=str(r)
        group[row['pattern'],j][word]=(hist,wr,rd,ctrl,dec)
    assert len(group)==6
    pairs=[];summ=[]
    for (p,j),data in group.items():
        assert len(data)==729
        touched=set(); results=[]
        for k in range(1,16):
            buckets=collections.defaultdict(list)
            assert len({v[3][k] for v in data.values()})==729
            for w,(hist,*other)in data.items():buckets[hist[k]].append(w)
            for box in buckets.values():
                for w,u in itertools.combinations(sorted(box),2):
                    if (w,u) in touched:continue
                    touched.add((w,u));a,b=data[w],data[u]
                    assert a[1][:k]!=b[1][:k] and a[0][k]==b[0][k]
                    def after(f):return next((i for i in range(k+1,17)if f(i)),0)
                    r=after(lambda i:a[2][i-1]!=b[2][i-1])
                    ell=after(lambda i:len(a[0][i])!=len(b[0][i]))
                    assert after(lambda i:a[0][i]!=b[0][i])==r
                    if r:assert a[4][r-1]*b[4][r-1]<0
                    results.append(dict(seed=seed,sign=s,pattern=p,port=j,w=w,u=u,meet=k,ring=canon(a[0][k]),
                        wr1=a[1][:k],wr2=b[1][:k],first_R=r,first_length=ell,
                        test1=a[4][r-1] if r else '',test2=b[4][r-1] if r else '',
                        L1=len(a[0][ell]) if ell else '',L2=len(b[0][ell]) if ell else ''))
        summ.append(dict(seed=seed,sign=s,pattern=p,port=j,starts=len(data),pairs=len(results),
            split=sum(bool(x['first_R']) for x in results),length=sum(bool(x['first_length'])for x in results)))
        pairs+=results
    return pairs,summ
def main():
    tables={}
    for rate in [1024,2048]:
        p=[];q=[]
        for seed,s in itertools.product([90600,90601],[1,-1]):
            a,b=compute(rate,seed,s);p+=a;q+=b
        for t in ['pairs','groups']:save(f'{t}{rate}.csv',p if t=='pairs'else q)
        tables[rate]=[{k:v for k,v in x.items() if k not in ('test1','test2')}for x in p]
        for s in [1,-1]:
            print(rate,s,[sum(g[f]for g in q if g['sign']==s)for f in ['starts','pairs','split','length']],flush=True)
    print('same keys and events',tables[1024]==tables[2048])
if __name__=='__main__':main()
