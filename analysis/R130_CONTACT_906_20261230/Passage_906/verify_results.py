from summarize import read,main
if __name__=='__main__':
    main()
    assert all(int(x['crossings'])==0 for x in read('micro_summary'))
    q=read('counts');assert [(int(x['n']),int(x['any']))for x in q[-2:]]==[(561,517),(1231,1136)]
    assert all(int(x['pair'])==0 for x in q)
    assert [int(x['differ'])for x in read('scores')]==[0,9]
    assert all(int(x['first_length'])==0 and int(x['meet'])==0 for x in read('linear_cases')if x['mode']=='free_only')
    v=read('validation');pred=read('forecast')
    mismatch=[x for x,y in zip(v,pred,strict=True) if x['named']!=y['named'] or x['W']!=y['W'] or x['R']!=y['R']]
    assert [(r['seed'],r['start'],r['sign'],int(r['k']))for r in mismatch]==[('90850','593A0','-1',i)for i in range(8,17)]
    assert float(read('validation_refine')[7]['test'])<0
    assert all(abs(float(r['quadratic'])+.13125)<.0001 for r in read('scale'))
    for src,n in [('pred',8),('actual',9)]:
        p=[r for r in read('validation_cases')if r['source']==src and int(r['first_length'])]
        assert len(p)==1 and p[0]['seed']=='90850' and int(p[0]['first_R'])==n and int(p[0]['first_length'])==11
    print('Passage checks passed')
