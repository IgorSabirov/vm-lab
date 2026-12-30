"""Fast checks from the supplied data. Uses the standard library alone."""
from design import *
def main():
    lock()
    assert digest(ROOT/'FROZEN.sha256')=='d1beeba6b427e2ec19c25d004b10ba46709e1c0708d2398135355de9dfe0205a'
    root=ROOT/'out'
    assert len(read(root/'mesh.csv'))==0
    for r in read(root/'thresholds.csv'):assert r['same_sign']=='1'
    assert len(read(ROOT/'freeze/predictions.csv'))==7365
    for file in ('paths.csv','forecasts.csv','pairs.csv','pair_forecasts.csv','visible.csv','contrast.csv','distribution.csv','coverage.csv','paired_coverage.csv'):
        assert digest(root/'1024'/file)==digest(root/'2048'/file)
    q=root/'2048'
    fc=read(q/'forecasts.csv')
    assert len(fc)==24960 and sum(bool(r['forecast']) for r in fc)==14891
    assert all(r['actual']in r['possible'].split('|')and (r['forecast']==''or r['forecast']==r['actual'])for r in fc)
    assert sum(bool(x['forecast'])and x['forecast']!=x['length']for x in fc)==9242
    assert len({(x['word'],x['sign'])for x in fc})==3333
    matches=read(q/'matched.csv')
    assert sum(int(x['pairs_with_length'])for x in matches if x['sample']=='new')==376
    assert sum(not x['k0']and int(x['pairs_with_length'])>0 for x in matches if x['sample']=='new')==55
    assert [sum(bool(x['k'+str(i)])for x in matches if x['sample']=='new')for i in range(4)]==[122,87,90,77]
    p=read(q/'pair_forecasts.csv')
    assert len(p)==960
    assert [sum(x['call']==k for x in p)for k in ['different','same','abstain']]==[123,115,88]
    assert all(x['call']==x['truth'] or x['call']=='abstain'for x in p)
    for r in p:
        if r['call']=='':assert r['status']!='eligible'
    old=read(ROOT/'lag/data/summary.csv')
    for sign,obs,med in [('1',4179,3),('-1',6244,1),('*',10423,2)]:
        rows=[x for x in old if x['sign']==sign and x['cohort']=='colors'and x['pattern']=='*']
        assert len(rows)==2
        assert all(sum(int(x['d'+str(i)])for i in range(16))==int(x['observed'])==obs and float(x['median_lower'])==float(x['median_upper'])==med for x in rows)
    for rate in ('1024','2048'):
        echo=read(root/rate/'echo.csv')
        assert len(echo)==8 and all(int(r['tags'])==16 and max(float(r['dx']),float(r['dv']))<1e-6 for r in echo)
        for r in read(root/rate/'stability.csv'):
            assert float(r['min_gap'])>0 and float(r['min_abs_d'])>0 and float(r['max_err_E'])<.001
    print('Verified frozen protocol, two grids, 24 960 forecasts, 960 matched comparisons and earlier delay distributions.')
if __name__=='__main__':main()
