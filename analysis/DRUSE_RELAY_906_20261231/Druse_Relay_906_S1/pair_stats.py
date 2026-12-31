from stats import *
def assemble(parent):
    path=parent/'results'
    allrows=[]
    for s,h in [('large',4),('largeH',2),('S1',2)]:
        a=group(read(path/('paired_'+s+'.csv')))
        v=group(read(path/('five_'+s+'.csv')))
        assert len(a)==len(v)
        for k,triplet in a.items():
            cut,plus,minus=triplet
            assert [x['sign']for x in triplet]==['cut','plus','minus']
            assert set(map(int,plus['cbids'].split()))==names(v[k][0])
            assert all(plus[f]==v[k][0][g]for f,g in [('direct','same'),('opposite','opposite')])
            with np.load(parent/'state/paired'/(s+'_'+'_'.join(k)+'.npz')) as w,np.load(parent/'state'/s/('_'.join(k)+'.npz')) as a0:
                assert np.array_equal(w['F'][0],a0['F'][0]) and w['F'].shape==(6,1450,3) and np.isfinite(w['F']).all()
            for row in triplet:
                n={key:int(row[key]) for key in ('Y','cb','newY','newCB','disjoint','direct','opposite')}
                for key in ['Y','cb']:
                    assert n[key]==len(row[key+'ids'].split())
                    n[key+'3']=int(n[key]>=3)
                    n[key+'_from0']=int(n[key]>=3 and int(cut[key])==0)
                    n[key+'_fromlow']=int(n[key]>=3 and int(cut[key])<3)
                    n[key+'_lost']=int(n[key]<3 and int(cut[key])>=3)
                n.update(newY3=int(n['newY']>=3),newCB3=int(n['newCB']>=3),disjoint1=int(n['disjoint']>0 and int(cut['cb'])>0),disjoint3=int(n['disjoint']>=3 and int(cut['cb'])>0))
                allrows.append(dict(root=k[0],b=int(k[1]),j=int(k[2]),h=h,sign=row['sign'],**n))
    return allrows
def summarize(rows):
    out('responses',rows)
    D={(x['root'],x['b'],x['j'],x['h'],x['sign']):x for x in rows}
    assert len(D)==len(rows)==768
    metrics=list(rows[0])[5:]
    tab=[];eo=[];groups=[]
    for h in [4,2]:
        for subset,B in [('new',[1,2,3]),('all',[0,1,2,3])]:
            for metric in metrics:
                vals={}
                for sign in ('cut','plus','minus'):
                    r=np.array([[D[t,b,j,h,sign][metric] for j in range(4)] for t in sorted({r['root']for r in rows}) for b in B])
                    a=r[:,[0,3]].sum(1);u=r[:,[1,2]].sum(1)
                    vals[sign]=(a-u)/2
                    tab.append(dict(h=h,subset=subset,metric=metric,sign=sign,narm=len(r)*2,matched=a.sum(),one=u.sum(),delta=vals[sign].mean()))
                E=(vals['plus']+vals['minus'])/2
                O=(vals['plus']-vals['minus'])/2
                for part,x in [('E',E),('O',O)]:
                    eo.append(dict(h=h,subset=subset,metric=metric,part=part,n=len(x),mean=x.mean(),rms=np.sqrt(np.mean(x*x)),positive=sum(x>0),tie=sum(x==0),negative=sum(x<0)))
            for k in ['Y3','cb3']:
                for arm,idx in [('matched',[0,3]),('one',[1,2])]:
                    c=collections.Counter(tuple(D[t,b,j,h,s][k] for s in ['cut','plus','minus'])for t in sorted({r['root']for r in rows})for b in B for j in idx)
                    for x,y,z in itertools.product([0,1],repeat=3):
                        groups.append(dict(h=h,subset=subset,metric=k,arm=arm,cut=x,plus=y,minus=z,count=c[x,y,z]))
    out('responses_summary',tab);out('even_odd',eo);out('cross_sign',groups)
if __name__=='__main__':summarize(assemble(Path(sys.argv[1])))
