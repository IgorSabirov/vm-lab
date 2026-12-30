"""No name of a target law is given to the filter. Check all 147 sectors and their positive subset."""
from mixed import *
from collections import defaultdict
assert __debug__
laws={r['code']for r in csv.DictReader(open('direct.csv'))}
assert len(laws)==9
D=defaultdict(dict)
for name in ['sectors','fixed8','zero8']:
 for r in csv.DictReader(open(name+'.csv')):
    k=r['load'];law=r['law']
    if r['N']!='8' or sum(map(int,k))!=8:continue
    assert law not in D[k]
    D[k][law]=r
assert set(D)=={''.join(map(str,x))for x in product(range(9),repeat=4)if sum(x)==8 and x[0]+x[2]and x[1]+x[3]}
for r in csv.DictReader(open('extended.csv')):
 old=D[r['load']][r['law']]
 assert (old['past'],old['future'],old['loop'])==(r['past'],'0','0')
 old.update(r)
out=Path(sys.argv[1])if len(sys.argv)>1 else Path('.')
out.mkdir(exist_ok=True,parents=True)
alone={};witness=[];positive=0
with (out/'blind.csv').open('w')as f:
 w=csv.writer(f,lineterminator='\n')
 w.writerow(['load','positive','verdict','law1','past1','future1','law2','past2','future2'])
 for k,d in sorted(D.items()):
    assert set(d)==laws
    yes=[(code,int(x['past']),int(x['future']))for code,x in d.items() if int(x['past'])and int(x['future'])]
    pos=int('0'not in k);positive+=pos
    assert yes
    if len(yes)>1:
        w.writerow([k,pos,'multiple',*yes[0],*yes[1]])
        continue
    win,past,future=yes[0];alone[k]=win
    for code,r in d.items():
        if code==win:continue
        t=int(r['loop']);assert t>0
        for sign in (-1,1):check(code,8,sign,r['x'],r['y'],t,k)
        witness.append((k,code,t,r['x'],r['y']))
    w.writerow([k,pos,'unique',win,past,future,'','',''])
    print('unique',k,win,past,future,flush=True)
    if '--positive'in sys.argv:
        mask=dict(zip(map(decode,range(16)),parse(win)))
        sym=all(mask[y,x]==(b,a)for (x,y),(a,b)in mask.items())
        domain=seeds(8,k)
        if sym:domain=set(orbit(x)for x in domain)
        else:assert len({orbit(x)for x in domain})==len(domain)
        assert len(domain)==int(d[win]['goals'])
        assert [scan(domain,win,s)for s in (-1,1)]==[past,future]
        print('independent positive window passed',len(domain),flush=True)
with (out/'obstructions.csv').open('w')as f:
 w=csv.writer(f,lineterminator='\n');w.writerow(['load','law','return','first','second']);w.writerows(witness)
assert len(D)==147 and positive==35
print('strictly positive',positive,{k:v for k,v in alone.items()if '0'not in k})
print('all',len(D),alone)
assert set(alone)=={'2204','2240','2222'}and len(witness)==24
