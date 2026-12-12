"""Discrete ensembles, entropy in bits. Macrostate sizes use natural log."""
from lower_g import tail
from law import readings
from math import gcd,log,log2,isqrt,comb,fsum
from collections import defaultdict,Counter
from pathlib import Path
import csv,sys,json,gzip
src=Path(__file__).resolve().parents[1]/'inputs/R130'
out=Path(sys.argv[1])
def write(name,header,rows):
    with (out/name).open('w') as f:
        w=csv.writer(f);w.writerow(header.split());w.writerows(rows)
def M(p,q):
    g=gcd(p,q)
    if g==1:return p+q-1
    return p*q-g*(p//g-1)*(q//g-1)-1
def extra(record,t):
    # T(k)<t iff P k^2 + (2v-P)k <= 2(t-1-t0)
    t0,v,P=record
    if t0>=t:return 0
    b=2*v-P
    return 1+(isqrt(b*b+8*P*(t-1-t0))-b)//(2*P)
def growth():
    rows=[];checks=[]
    for c in json.loads((src/'curves.json').read_text()):
        seed,m,p,q=c['seed'],c['m'],c['p'],c['q']
        N=p+q;rec=readings(c['word'])
        def length(t):
            return c['Lm']+sum(extra(r,t-m) for r in rec.values())
        def S(L):return log(comb(2*L,N))
        with gzip.open(src/f'uniform_{seed}_forward.csv.gz','rt') as f:
            raw=list(csv.DictReader(f))
        assert all(length(t)==int(raw[t]['L']) for t in [m,16,64,256,1024,4096])
        ma=max(abs(S(int(r['L']))-float(r['S_global'])) for r in raw)
        assert ma<1e-8
        checks.append([seed,N,len(raw),ma])
        for i in range(6,43):
            t=1<<i;L=length(t);Lf=length(2*t)
            d=S(Lf)-S(L)
            rows.append([seed,p,q,t,L,Lf,S(L),d/t,d/log(2),N/2,d/log(2)-N/2])
    write('growth.csv','seed p q t L_t L_2t S_t_nats dS_per_tick dS_per_log_time limit diff',rows)
    write('macro_check.csv','seed N records max_abs_error',checks)
def entropy(cnt):
    n=sum(cnt.values())
    return log2(n)-fsum(v*log2(v) for v in cnt.values())/n
def discrete():
    sectors=defaultdict(list)
    for w in csv.DictReader((src/'classes.csv').open()):
        p,q,L=map(int,[w['p'],w['q'],w['L']]);P=p*q
        n=(2*(L+P)+3)*P
        sectors[p,q,L].append((tuple(tail(readings(w['word']),n)),int(w['orbit'])))
    names=['empty','one','pplusqminus1','Mminus1','M']
    summary=[];details=[]
    for mode in ['class','word']:
        weights=[];totals=[];bits=[];trials=0
        for (p,q,L),joint in sorted(sectors.items()):
            P=p*q;m=M(p,q)
            lengths=[0,1,p+q-1,m-1,m]; assert max(lengths)<=P
            n=sum(1 if mode=='class' else orbit for _,orbit in joint)
            acc=Counter()
            for e,wt in joint:acc[e[:P]]+=1 if mode=='class' else wt
            # Full P marks determine the entire future and vice versa, with index given.
            weights.append(n);bits.append(entropy(acc)*n)
            trials+=P*len(joint)
            answers=[]
            for length in sorted(set(lengths)):
                values=[];bad=0
                for pos in range(P,2*P):
                    hist=Counter();nxt=Counter()
                    for e,wt in joint:
                        v=1 if mode=='class' else wt
                        hist[e[pos-length:pos]]+=v
                        nxt[e[pos-length:pos+1]]+=v
                    bad+=int(len(hist)!=len(nxt))
                    values.append(entropy(nxt)-entropy(hist))
                if length==m:assert not bad,(p,q,L)
                answers.append((length,fsum(values)/P))
                details.append([mode,p,q,L,m,length,len(joint),n,len(acc),entropy(acc),bad,fsum(values)/P,max(values)])
            totals.append([n*dict(answers)[u] for u in lengths])
        summary.append([mode,sum(weights),len(sectors),trials,fsum(bits)/sum(weights),*[fsum(z)/sum(weights) for z in zip(*totals)]])
    write('sectors.csv','prior p q L M raw_window classes mass predictive_classes state_bits ambiguous_phases mean_cond_bits max_cond_bits',details)
    write('rate.csv','prior mass sectors class_phases state_bits '+' '.join(names),summary)
    print(summary)
if __name__=='__main__':growth();discrete()
