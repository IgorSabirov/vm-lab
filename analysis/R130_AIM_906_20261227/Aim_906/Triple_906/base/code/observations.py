"""Which identities survive outside fitted windows? No packet assignments used."""
import csv,gzip,itertools as it,sys,json
from pathlib import Path
from collections import Counter,defaultdict
assert __debug__
O=Path(sys.argv[1]);root=Path(__file__).resolve().parents[1]
def save(name,keys,rows):
    with (O/(name+'.csv')).open('w',newline='')as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(keys.split());w.writerows(rows)
def configs():
    out={}
    for label in ['single','double']:
        m=json.loads((root/'inputs'/(label+'.json')).read_text())
        out[m['L']]=m
    return out
meta=configs()
def films():
    with gzip.open(O/'fields.csv.gz','rt')as f:
        it0=csv.reader(f);next(it0)
        for k,rs in it.groupby(it0,key=lambda a:tuple(map(int,a[:3]))):
            raw={}
            for r in rs:
                j=int(r[3])
                ps=frozenset(tuple(map(int,s.split('.')))for s in r[-1].split())
                colors={c:frozenset((x,y)for x,y,w in ps if w==c) for c in (1,2,3)}
                raw[j]=ps,colors,int(r[4] or -1),int(r[5] or -1)
            yield k,raw
def spectra(ps,L):
    vals=defaultdict(int)
    for (x,y,c),(a,b,h) in it.combinations(ps,2):
        if x!=a and y!=b:continue
        r=abs(x-a)+abs(y-b);u=min(r,L-r)
        vals[min(c,h),max(c,h)]|=1<<u
    return vals
def fmt(ps):return ' '.join('.'.join(map(str,v))for v in sorted(ps))
def probe():
    stats=defaultdict(Counter);outputs=[];local=defaultdict(Counter)
    offsets=defaultdict(Counter)
    for (m,L,d),film in films():
        for t in range(-2*L,2*L+1):
            ps,z,p,b=film[t];a,c=film[t-1][1],film[t+1][1]
            S=spectra(ps,L)
            for neutral in (1,2,3):
                x,y=sorted(set(z)-{neutral})
                A=S[x,y];B=S[neutral,neutral]
                core=(p>0 and b==p)
                mode='two_way_packets' if core else 'other'
                predx=a[neutral]-z[neutral];predy=c[neutral]-z[neutral]
                strict=(z[x]==a[neutral]and z[y]==c[neutral])
                via3=(z[x]==predx and z[y]==predy)
                nodrop=(z[x]<=a[neutral]and z[y]<=c[neutral])
                if neutral==3:
                    assert via3==nodrop
                    if core:assert strict
                for tier in ('all',mode):
                    h=stats[m,neutral,tier];h['n']+=1;h['full']+=int(A==B)
                    h['strict']+=strict;h['via3']+=via3
                    h['blank']+=int(not A and not B)
                    h['miss']+=int(bool(A&~B));h['false']+=int(bool(B&~A))
                if core:
                    for i,j in it.product((-1,0,1),repeat=2):
                        if z[x]==film[t+i][1][neutral] and z[y]==film[t+j][1][neutral]:
                            offsets[m,neutral][i,j]+=1
                if L in meta:
                    D=sum(1<<k[1]for k,th in meta[L]['features'])
                    u=int(bool(A&D));v=int(bool(B&D))
                    for tier in ('all',mode):
                        h=local[m,L,neutral,tier];h[u,v]+=1
                    if neutral==3:outputs.append((m,L,d,t,p,b,u,v,int(strict),int(via3),fmt(z[neutral])))
    cols='n full blank miss false strict via3'.split()
    save('distance_spectra','mode neutral tier '+' '.join(cols),[(*k,*(stat[h] for h in cols))for k,stat in sorted(stats.items())])
    save('offset_search','mode neutral lag_first lag_second hits total',[(m,n,i,j,offsets[m,n][i,j],stats[m,n,'two_way_packets']['n'])for m,n,i,j in it.product([1,2],[1,2,3],[-1,0,1],[-1,0,1])])
    save('old_distances','mode L neutral tier n00 n01 n10 n11', [(*k,*(stat[q] for q in it.product([0,1],repeat=2)))for k,stat in sorted(local.items())])
    save('old_frames','mode L phase time free_plus free_minus active neutral strict via3 neutral_map',outputs)
    for k,stat in sorted(stats.items()):
        if k[1]==3:print(k,dict(stat))
    for k,stat in sorted(local.items()):
        if k[0]==2 and k[2]==3:print(k,dict(stat))
if __name__=='__main__':probe()
