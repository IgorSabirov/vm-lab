from stats import *
def test():
    z=read(Path('results/release.csv'))
    assert len(z)==180
    e=[]
    data={s:group(read(Path('results/paired_'+s+'.csv'))) for s in ['large','largeH','S1']}
    for (s,k,sg),v in group(z,('series','case','sg')).items():
        tab=group(v,('dt',))
        assert sorted(tab)==[('0.001',),('0.002',),('0.004',)]
        assert len(set(t[0]['hash']for t in tab.values()))==1
        for r in v:
            if r['dt']==('0.004' if s=='large' else '0.002') and r['frame']=='5':
                x=data[s][tuple(k.split('_'))][1 if sg=='1' else 2]
                assert all(r[w]==x[w] for w in ['Y','Yids','cb','cbids','direct','opposite'])
        t=[tab[d,][-1]for d in ('0.004','0.002','0.001')]
        r=dict(series=s,case=k,sign=sg,Y=' '.join(p['Y'] for p in t),cb=' '.join(p['cb'] for p in t))
        for col in ('Yids','cbids'):
            sites=[set(map(int,x[col].split()))for x in t]
            r['common_'+col]=' '.join(map(str,sorted(set.intersection(*sites))))
            r['same_'+col]=int(sites[0]==sites[1]==sites[2])
        e.append(r);print(*r.values())
    out('release_check',e)
if __name__=='__main__':test()
