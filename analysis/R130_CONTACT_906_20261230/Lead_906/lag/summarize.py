"""Finite matched distributions. No independence or censoring model assumed."""
import csv,sys
from pathlib import Path
from collections import Counter,defaultdict
from statistics import median
from math import inf
N=16
def save(out,name,fields,rows):
    with (out/(name+'.csv')).open('w')as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(fields.split())
        w.writerows(rows)

def memberships(pattern,start,port):
    if pattern in ('A','B'):
        yield 'long'
    else:
        yield 'colors'
        if start==pattern:
            yield 'original24'
            if port==0:yield 'original8'

def load(out,rate):
    groups=defaultdict(Counter)
    cases={}
    for key in ('pos','neg'):
        with (out/f'pairs_{rate}_{key}.csv').open() as f:
            for r in csv.DictReader(f):
                p,start,j,s=r['pattern'],r['start'],int(r['port']),int(r['sign'])
                kw=int(r['k_word']or 0)
                kl=int(r['k_length']or 0)
                delta=int(r['delta']) if kl else None
                assert (not kl and not r['delta']) or (kw and kl-kw==delta)
                assert r['status']==('observed'if kl else 'censored'if kw else 'no_word')
                assert r['censored_after']==(str(N-kw)if kw and not kl else '')
                assert (kw==0 and not r['both_word'] and not r['sham_word']) or r['both_word']!=r['sham_word']
                idx=(s,r['seed'],p,start,j)
                assert idx not in cases
                cases[idx]=(kw,kl,r['status'],r['delta'])
                for cohort in memberships(p,start,j):
                    for pat in ('*',p):
                        for sign in ('*',str(s)):
                            groups[cohort,pat,sign][kw,kl,s]+=1
    return groups,cases

def fmt(x):
    if x is None:return ''
    if x==inf:return 'inf'
    return format(x,'.10g')

def group_rows(cnt):
    delta=Counter()
    cens=Counter()
    lower=[]
    no_word=0
    first=Counter()
    for (kw,kl,s),n in cnt.items():
        first[kw,kl]+=n
        if not kw:no_word+=n
        elif not kl:
            cens[N-kw]+=n
            # At t=16 a censored delay exceeds 16-kw, strictly.
            lower.extend([max(N+1-kw,2 if s>0 else 0)]*n)
        else:delta[kl-kw]+=n
    observed=sorted(delta.elements())
    n_obs=len(observed)
    n_cens=sum(cens.values())
    n_word=n_obs+n_cens
    n=sum(cnt.values())
    assert n==n_word+no_word
    num=sum(observed)
    low=median(observed+lower) if n_word else None
    high=median(observed+[inf]*n_cens)if n_word else None
    summary=[n,no_word,n_word,n_cens,n_obs,delta[0],n_obs-delta[0],num,
             fmt(num/n_obs if n_obs else None),
             fmt(median(observed) if n_obs else None),
             fmt(low),fmt(high),*[delta[i]for i in range(N)]]
    return summary,[n_cens,*[cens[i]for i in range(N)]],first

def summarize(out):
    summary=[];censor=[];joint=[];cross={}
    for rate in (1024,2048):
        groups,cross[rate]=load(out,rate)
        for k,cnt in sorted(groups.items()):
            row,cen,first=group_rows(cnt)
            summary.append([rate,*k,*row])
            censor.append([rate,*k,*cen])
            for (w,l),n in sorted(first.items()):
                joint.append([rate,*k,w or '',l or '',l-w if l else '',
                              'observed' if l else 'censored' if w else 'no_word',n])
    prefix='rate cohort pattern sign '
    save(out,'summary',prefix+'pairs no_word word censored observed zero positive sum_delta mean_observed median_observed median_lower median_upper '+' '.join('d'+str(i)for i in range(N)),summary)
    save(out,'censor',prefix+'censored '+' '.join('c'+str(i)for i in range(N)),censor)
    save(out,'joint',prefix+'k_word k_length delta status n',joint)
    a,b=cross[1024],cross[2048]
    assert a.keys()==b.keys() and len(a)==17592
    rows=[[*k,*a[k],*b[k]]for k in a if a[k]!=b[k]]
    save(out,'mesh_changes','sign seed pattern start port word1024 length1024 status1024 delta1024 word2048 length2048 status2048 delta2048',rows)
    print('Changes in event times or status',rows)
if __name__=='__main__':summarize(Path(sys.argv[1]))
