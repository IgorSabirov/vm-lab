"""Score only the precomputed predictions. No generation of new forecasts in this file."""
from design import *
from collections import Counter,defaultdict
from statistics import median
import math
lock()
H=3
C={(int(r['sign']),r['word']):set(map(int,r['possible'].split('|')))for r in read(ROOT/'freeze/predictions.csv')}
assert len(C)==7365
def tup(z):return tuple(dense.parse(z))
def pairname(a):return '%d/%d'%PAIRS[a]
def fmt(x):return '|'.join(map(str,sorted(x)))
def equal(a,b):
    if a.isdisjoint(b):return 'different'
    if a==b and len(a)==1:return 'same'
    return 'abstain'
def process(rate):
    out=ROOT/'out'/str(rate)
    pairs=[];paths=[];pred=[];pairpred=[];summary=[];stability=[];grouped=defaultdict(list)
    archives={(int(r['seed']),int(r['sign']),r['start'],int(r['port'])):r for r in read(ROOT/f'lag/inputs/sham_{rate}.csv') if r['pattern']==r['start'] and r['start'] in OLD}
    assert len(archives)==24
    for p,seed,s in it.product(range(4),range(90600,90604),(1,-1)):
        fp=ROOT/'study'/str(rate)/f'{p}_{seed}_{s}.csv'
        nodes={int(r['prefix']):r for r in read(fp)}
        assert all(k.bit_length()==int(x['k'])for k,x in nodes.items())
        def run(start,j,mode):
            z=tup(start);n=1;trace=[]
            for k in range(1,17):
                idx=n if mode=='both' else 1<<(k-1)
                d=float(nodes[idx]['d']);r=-s*d<0
                z,(_,_,acts),a=rings.tick(z,s,j,r)
                swap=int(a and r);w=rings.canon(z)
                if mode=='both':usage[n]+=1;contacts[n]+=a
                trace.append((w,a,swap,idx,acts))
                paths.append([*key,mode,k,w,len(w),a,swap,idx])
                n=2*n+a
            return trace
        usage,contacts=Counter(),Counter()
        for start,j in it.product(words(seed),range(3)):
            pop='new' if seed>=90602 else 'original'
            key=[pop,pairname(p),seed,s,start,j]
            a,b=[run(start,j,m)for m in ['both','sham']]
            first=lambda field:next((k for k,(u,v)in enumerate(zip(a,b),1) if field(u)!=field(v)),None)
            kw=first(lambda x:x[0]);kl=first(lambda x:len(x[0]));ka=first(lambda x:x[4])
            assert kw==first(lambda x:x[2])
            assert kl is None or (kw and kl>=kw+(2 if s>0 else 0))
            assert kw is None or a[kw-1][3].bit_count()>1
            if p==0 and seed<90602:
                ref=archives[seed,s,start,j]
                for x,v in [(a,'r_bits'),(b,'control_r_bits')]:
                    assert int(ref[v],16)==sum(q[2]<<i for i,q in enumerate(x))
                assert (kw or 0,kl or 0)==(int(ref['word_k']),int(ref['length_k']))
            status='observed' if kl else ('censored' if kw else 'no_word')
            lower=max(17-kw,2 if s>0 else 0) if kw and not kl else None
            pairs.append([*key,kw,ka,kl,kl-kw if kl else None,status,lower,sum(t[1]for t in a),sum(t[2]for t in a),int(sum(t[1]for t in a)>=2)])
            for mode,path in [('both',a),('sham',b)]:
                if pop=='new':
                    for h in range(13):
                        w=path[h][0];values=C[s,w];actual=len(path[h+H][0]);assert actual in values
                        point=next(iter(values)) if len(values)==1 else None
                        hit=None if point is None else int(actual==point)
                        assert hit!=0
                        pred.append([*key,mode,h+1,w,len(w),fmt(values),point,actual,hit,int(actual!=len(w))])
            if pop=='new':
                if not kw:why='no_word'
                elif kw==kl:why='already_different'
                elif kw>13:why='late'
                else:why='eligible'
                if why=='eligible':
                    x,y=[C[s,path[kw-1][0]]for path in (a,b)]
                    test=equal(x,y);l1,l2=[len(path[kw-1+H][0]) for path in (a,b)]
                    truth='same'if l1==l2 else 'different'
                    assert test in ('abstain',truth)
                    more=[fmt(x),fmt(y),test,l1,l2,truth,int(kl is not None and kl<=kw+3)]
                else:more=['']*7
                pairpred.append([*key,kw,kl,why,*more])
        assert all(int(q['trajectories'])==usage[k] and int(q['contacts'])==contacts[k]for k,q in nodes.items())
        active=[k for k in nodes if contacts[k]];assert active
        stability.append([pairname(p),seed,s,len(nodes),sum(contacts.values()),min(abs(float(nodes[k]['d'])) for k in active),min(float(nodes[k]['gap']) for k in active),*[max(float(r[v])for r in nodes.values())for v in ('err_P','err_K','err_E')]])
    keycol='sample pair seed sign start port '
    assert len(pairs)==1056 and len(pred)==24960 and len(paths)==33792 and len(pairpred)==960
    save(out/'paths.csv',keycol+'mode k word length contact swap prefix',paths)
    save(out/'pairs.csv',keycol+'k_word k_act k_length delta status lower writes swaps at_least_two_writes',pairs)
    save(out/'forecasts.csv',keycol+'mode k word length possible forecast actual correct changed',pred)
    save(out/'pair_forecasts.csv',keycol+'k_word k_length status possible_both possible_sham call len_both len_sham truth diverged_by_h',pairpred)
    save(out/'stability.csv','pair seed sign nodes contacts min_abs_d min_gap max_err_P max_err_K max_err_E',stability)
    cohort=defaultdict(list)
    for p in pairs:
        for a,b,s in it.product([p[0],'all'],[p[1],'all'],[p[3],0]):cohort[a,b,s].append(p)
    for tag,L in sorted(cohort.items()):
        obs=[x[9]for x in L if x[10]=='observed'];cens=[x[11]for x in L if x[10]=='censored']
        word=len(obs)+len(cens);counts=Counter(obs)
        med=lambda a:median(a) if a else ''
        summary.append([*tag,len(L),word,len(obs),len(cens),len(L)-word,counts[0],len(obs)-counts[0],med(obs),med(obs+cens),med(obs+[math.inf]*len(cens)),sum(x[-1] for x in L),*[counts[k]for k in range(16)]])
    save(out/'distribution.csv','sample pair sign N word length censored no_word zero lead median low high two_writes '+' '.join('d'+str(k)for k in range(16)),summary)
    stab=[]
    for sample in ['original','new']:
        q=defaultdict(dict)
        for r in pairs:
            if r[0]==sample:q[tuple(r[2:6])][r[1]]=r
        for key,x in q.items():
            assert len(x)==4
            y=[x[pairname(i)] for i in range(4)]
            stab.append([sample,*key,*[t[8]for t in y],sum(t[8]!=None for t in y),len({t[8]for t in y}),len({t[6]for t in y})])
    save(out/'matched.csv','sample seed sign start port k0 k1 k2 k3 pairs_with_length distinct_lengths_k distinct_words_k',stab)
    forecast=[];paired=[]
    for sign in [0,1,-1]:
        pp=[r for r in pred if not sign or r[3]==sign]
        for subset,data in [('all',pp),('k1',[x for x in pp if x[7]==1]),('unique',list({(x[3],x[8]):x for x in pp}.values())),('both',[x for x in pp if x[6]=='both']),('sham',[x for x in pp if x[6]=='sham'])]:
            fired=[x for x in data if x[11]!=None]
            forecast.append([sign,subset,len(data),len(fired),len(data)-len(fired),sum(x[13]==0 for x in fired),sum(x[14] for x in fired),sum(x[11]>x[9]for x in fired),sum(x[11]<x[9]for x in fired)])
        grp=[x for x in pairpred if not sign or x[3]==sign]
        elig=[r for r in grp if r[8]=='eligible'];ct=Counter(r[11] for r in elig)
        paired.append([sign,len(grp),*[sum(x[8]==q for x in grp)for q in ('no_word','already_different','late','eligible')],ct['different'],ct['same'],ct['abstain'],sum(x[14]=='different' for x in elig),sum(x[15]and x[14]=='same'for x in elig),sum(x[11]!=x[14] and x[11]!='abstain' for x in elig)])
    save(out/'coverage.csv','sign subset N issued abstain errors changed grows shrinks',forecast)
    save(out/'paired_coverage.csv','sign N no_word already_different late eligible different same abstain actual_different returned errors',paired)
def compare():
    coarse,fine=[read(ROOT/'out'/str(q)/'paths.csv')for q in (1024,2048)]
    diff={}
    for a,b in zip(coarse,fine,strict=True):
        keys='sample pair seed sign start port mode'.split()
        key=tuple(a[k] for k in keys)
        assert key==tuple(b[k]for k in keys)
        if key not in diff and a!=b:
            assert a['swap']!=b['swap'] and a['prefix']==b['prefix']
            diff[key]=[a['k'],a['prefix'],a['word'],b['word']]
    save(ROOT/'out/mesh.csv','sample pair seed sign start port mode k prefix coarse fine',([*k,*v]for k,v in diff.items()))
    print('Changed paths',len(diff))
if __name__=='__main__':
    for q in [1024,2048]:process(q)
    compare()
