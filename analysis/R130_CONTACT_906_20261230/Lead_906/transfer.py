"""Check the matched atom replacements, coverage and Loschmidt echoes."""
from design import *
from collections import Counter,defaultdict
def transfer(rate):
    root=ROOT/'out'/str(rate)
    matches=read(root/'matched.csv');counts=[];contrast=[]
    raw=read(root/'pairs.csv')
    for sample in ('new','original'):
        for sign in ['0','1','-1']:
            groups=[r for r in matches if r['sample']==sample and (sign=='0'or r['sign']==sign)]
            n=Counter(int(x['pairs_with_length']) for x in groups)
            counts.append([sample,sign,len(groups),*[n[i]for i in range(5)],sum(not r['k0'] and bool(any(r[k] for k in ['k1','k2','k3'])) for r in groups)])
            for p,ab in enumerate(PAIRS):
                hits=[r for r in groups if r[f'k{p}']]
                u=Counter((bool(r['k0']),bool(r[f'k{p}']))for r in groups)
                contrast.append([sample,sign,'%s/%s'%ab,len(groups),len(hits),len({r['start']for r in hits}),u[1,1],u[1,0],u[0,1],u[0,0]])
    save(root/'by_replacement.csv','sample sign N none one two three four rescued',counts)
    save(root/'contrast.csv','sample sign pair N different distinct_starts both old_only replacement_only neither',contrast)
    echoes=[]
    for p,s in it.product(range(4),(1,-1)):
        path=ROOT/'study'/str(rate)/f'echo_{p}_90602_{s}.csv'
        echo=read(path)
        assert len(echo)==16 and all(r['tags']=='1' for r in echo)
        assert echo[-1]['word']==rings.canon(tuple(dense.parse(NEW[0])))
        ex=max(float(r['dx'])for r in echo);ev=max(float(r['dv'])for r in echo)
        assert max(ex,ev)<1e-6
        echoes.append(['%s/%s'%PAIRS[p],s,len(echo),ex,ev])
    save(root/'echo.csv','pair sign tags dx dv',echoes)
    preds=read(root/'forecasts.csv')
    keys=defaultdict(list)
    for r in preds:
        keys[r['sign'],r['word']].append(r)
        assert int(r['actual'])in map(int,r['possible'].split('|'))
        if r['forecast']:assert r['forecast']==r['actual']
    support=[];totals=[]
    for key,rows in sorted(keys.items()):
        actual=sorted({int(r['actual'])for r in rows})
        possible=sorted(map(int,rows[0]['possible'].split('|')))
        assert set(actual)<=set(possible)
        support.append([*key,len(rows),len(possible),len(actual),rows[0]['possible'],'|'.join(map(str,actual))])
    save(root/'visible.csv','sign word n allowed observed allowed_lengths observed_lengths',support)
    for sign in ['0','1','-1']:
        sel=[r for r in support if sign=='0' or r[0]==sign]
        totals.append([sign,len(sel),sum(r[3]==1 for r in sel),sum(r[3]>1 and r[4]>1 for r in sel),sum(r[3]>1 and r[4]==1 for r in sel),sum(r[3]>1 and r[2]==1 for r in sel)])
    save(root/'visible_counts.csv','sign keys unique_forecast ambiguous_confirmed ambiguous_one_observed ambiguous_one_visit',totals)
    # Recheck the second objective on the streamed outputs, only the first split can trigger the test.
    for r in read(root/'pair_forecasts.csv'):
        if r['status']!='eligible':continue
        assert r['call'] in (r['truth'],'abstain')
    for r in raw:
        if r['k_length']:
            assert int(r['delta'])>= (2 if int(r['sign'])==1 else 0)
            assert int(r['k_length'])-int(r['k_word'])==int(r['delta'])
def main():
    lock()
    assert digest(ROOT/'FROZEN.sha256')=='d1beeba6b427e2ec19c25d004b10ba46709e1c0708d2398135355de9dfe0205a'
    for q in (1024,2048):transfer(q)
    for table in ['pairs.csv','forecasts.csv','pair_forecasts.csv','paths.csv']:
        a,b=[read(ROOT/'out'/str(q)/table)for q in (1024,2048)]
        print(table,len(a),'different rows',sum(x!=y for x,y in zip(a,b,strict=True)))
if __name__=='__main__':main()
