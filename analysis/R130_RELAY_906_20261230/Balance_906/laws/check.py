from mixed import *
from collections import defaultdict
def rows(path):return list(csv.DictReader(open(path)))
def test(key):
    data=defaultdict(list);cert=0
    for r in rows(key+'.csv'):
        n=int(r['N']);a=[n,r['load']]if 'load'in r else [n,int(r['S']),int(r['min'])]
        data[tuple(a)].append(r)
        if int(r['loop']):
            assert r['past']==r['future']=='0'
            lw=tuple(weight(parse(r[z]))for z in ['x','y'])
            if 'load'in r:assert lw==(r['load'],)*2
            else:
                for l in lw:
                    assert sum(map(int,l))==a[1] and min(map(int,l))>=a[2] and any(int(i)for i in l[0::2]) and any(int(i)for i in l[1::2])
            for s in (-1,1):check(r['law'],n,s,r['x'],r['y'],int(r['loop']),lw)
            cert+=1
    print('checked both signs',key,len(data),'cycles',cert,flush=True)
    laws={r['code']for r in rows('direct.csv')}
    assert len(laws)==9
    wins={}
    for k,v in sorted(data.items()):
        assert len(v)==9 and {r['law']for r in v}==laws
        keep=[r for r in v if not int(r['loop'])]
        if len(keep)==1:
            r,=keep
            if int(r['past'])and int(r['future']):
                wins[k]=r['law']
                print('Sole recoverable',k,r['law'],r['past'],r['future'])
    return data,wins
if __name__=='__main__':
    assert __debug__
    v,g=test('groups')
    for k in ((4,5,1),(5,5,1),(6,7,1),(6,8,1)):
        n,w,h=k;rule=g[k]
        loads=[''.join(map(str,z))for z in product(range(1,n+1),repeat=4)if sum(z)==w]
        words=set(orbit(x)for l in loads for x in seeds(n,l))
        r=next(x for x in v[k] if x['law']==rule)
        assert len(words)==int(r['goals']) and sum(len(seeds(n,l))for l in loads)==int(r['rotation_classes'])
        assert [scan(words,rule,s)for s in (-1,1)]==[int(r['past']),int(r['future'])]
        print('verified positive',k,len(words),flush=True)
    v,g=test('sectors')
    for k in ((6,'1212'),(6,'2121')):
        n,w=k;rule=g[k]
        words=seeds(n,w)
        r=next(x for x in v[k] if x['law']==rule)
        assert [scan(words,rule,s)for s in (-1,1)]==[int(r['past']),int(r['future'])]
    for n,loads,goal in [(5,('1112','1211'),rot),(5,('1211','2111'),orbit),(7,('1122','2211'),orbit)]:
        result=run(n,loads,goal)
        assert result and min(result[-2:])>0
    print('all checks passed')
