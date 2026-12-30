"""Verify stored results without LAMMPS. No new microscopic trajectories."""
from pathlib import Path
import csv,hashlib,json,itertools,os,collections
root=Path(__file__).resolve().parent
os.chdir(root)
assert __debug__
def tab(name):
    with open(name+'.csv')as f:return list(csv.DictReader(f))
def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
for a in json.loads(Path('sources.json').read_text()):
    for f in a['files']:assert digest(f['path'])==f['sha256']
for n in [512,1024,2048]:
    u=tab('free/runs'+str(n))
    assert len(u)==16 and all(float(r['cross_MD'])==0 for r in u)
    assert all(max(float(r[k]) for r in u)<2.e-11 for k in ['max_echo_x','max_echo_v'])
    assert all(v==2 for v in collections.Counter(x['sha256_xv']for x in u).values())
q=tab('free/counts')
assert [int(r['different']) for r in q]==[720,720,650,726,729,729,2,2]
e=tab('free/emission')
assert len(e)==96 and sum(int(x['steps'])for x in e)==5964
assert [sum(int(x['E'])for x in e if (x['ring'],x['sign'])==k) for k in itertools.product('AB',['1','-1'])]==[76,76,80,80]
z=json.loads(Path('contact/summary.json').read_text())
assert [(t['sign'],t['firsts'],t['nonzero_paths']) for t in z['runs']]==[(1,36,36),(1,36,36),(-1,24,24),(-1,24,24)]
assert all(t['coarse_only']==t['fine_only']==0 for t in z['mesh'])
def same(a,b,exc):
    assert len(a)==len(b)
    for p,q in zip(a,b):
        assert all(q[k]==p[k] for k in p if k not in exc),(p,q)
a,b=[tab('history/pairs'+n)for n in ['1024','2048']]
same(a,b,['test1','test2'])
for s,t in [('1',(30,12,12,12,6,3,8)),('-1',(241,164,139,25,20,116,13))]:
    u=[x for x in b if x['sign']==s]
    v=[x for x in u if int(x['first_R'])]
    w=[x for x in v if int(x['first_length'])]
    def ng(y):return len({(x['seed'],*sorted((x['wr1'],x['wr2'])))for x in y})
    ans=(len(u),len(v),len(w),ng(u),ng(w),sum(sum(i!=j for i,j in zip(r['wr1'],r['wr2']))==1 for r in w),max(int(x['first_R'])-int(x['meet'])for x in v))
    assert ans==t
    assert all(float(x['test1'])*float(x['test2'])<0 for x in v)
    print('history',s,ans)
for name,num in [('direct',37),('longest',2),('selected',6)]:
    d=tab('history/'+name)
    assert len(d)==2*num*16
    same(d[:num*16],d[num*16:],['rate','dx','dv','test1','test2'])
    for i in range(0,len(d),16):
        path=d[i:i+16];p=path[0]
        t,r,l=map(int,[p['meet'],p['first_R'],p['first_length']])
        assert next(int(x['k'])for x in path if int(x['named_equal']))==t
        assert float(path[t-1]['dv'])>0
        assert next((int(x['k'])for x in path[t:]if not int(x['named_equal'])),0)==r
        assert next((int(x['k'])for x in path[t:]if x['L1']!=x['L2']),0)==l
        assert next((int(x['k'])for x in path[t:]if x['R1']!=x['R2']),0)==r
        if r:assert float(path[r-1]['test1'])*float(path[r-1]['test2'])<0
        assert all(int(x['L1'])==len(x['ring1'])and int(x['L2'])==len(x['ring2']) for x in path)
p=tab('history/transfer')
assert len(p)==128
same(p[:64],p[64:],['rate'])
for w,s in itertools.product(['56E80','539A0'],['1','-1']):
    d=[x for x in p if x['w']==w and x['sign']==s and x['rate']=='2048']
    assert len(d)==16
    counts=[sum(bool(int(x[k]))for x in d)for k in ['meet','first_R','first_length','same_times']]
    assert counts=={('56E80','1'):[1,1,1,0],('539A0','-1'):[5,3,3,0]}.get((w,s),[0,0,0,0])
    print('transfer',w,s,counts)
target=[r for r in tab('history/selected') if r['rate']=='2048'and r['seed']=='90816']
assert [int(r['k']) for r in target if r['W1']!=r['W2']]==[2]
assert [int(r['k']) for r in target if int(r['named_equal'])]==list(range(3,13))
assert (target[12]['ring1'],target[12]['ring2'])==('2058018100','205803400')
for r in tab('legacy_control/summary'):
    if r['group']=='all':assert (r['erase_length'],r['rot_length'],r['erase_word'],r['rot_word'])==('12','155','15','179')
t=tab('persistence/data/times')
d=[x for x in t if x['rate']=='2048' and x['future_read']=='1' and x['horizon']=='16']
assert len(d)==32
ages=collections.Counter()
for x in d:
    if int(x['length']):
        assert x['word']==x['exchange']
        ages[(x['sign'],int(x['length'])-int(x['exchange'])+int(x['sign']=='-1'))]+=1
assert ages=={('1',3):2,('-1',3):9,('-1',4):1}
assert sorted([(int(x['seed']),int(x['sign'])*int(x['length']))for x in t if x['rate']=='2048'and x['future_read']=='1'and x['horizon']=='64'])==[(90734,20),(90738,-19),(90745,21)]
print('Geometry steps after R',ages)
print('OK')
