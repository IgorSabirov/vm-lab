"""Check delivered numerical evidence without an MD build."""
import os,csv,hashlib,collections
from pathlib import Path
import numpy as np
os.chdir(Path(__file__).resolve().parent)
def table(s):
    with open(s+'.csv') as f:return list(csv.DictReader(f))
def group(t,*cols):
    d=collections.defaultdict(list)
    for r in t:d[tuple(r[c] for c in cols)].append(r)
    return d
def sums(t,*cols):return [sum(int(r[c]) for r in t) for c in cols]
def relay():
    w=table('renewal/intact')
    assert len(w)==33 and sum(int(r['bottleneck'])>0 for r in w)==4
    f=[r for r in w if r['g']=='1']
    assert len(f)==14 and sum(int(r['bottleneck']) for r in f)==0
    a=[r for r in table('renewal/phase') if r['criterion']=='single19']
    assert len(a)==112 and sums(a,'targets','plane','A','B','C')==[201,131,121,7,3]
    seq=[r for r in table('renewal/minimal_relay') if (r['s'],r['tag'],r['g'])==('half','2p','4')]
    raw=np.load('renewal/states.npz');order=np.load('renewal/orders.npz')
    steps=[];prev=None
    for r in seq:
        k=int(r['j']);p=f'half_2p_{k}';t=raw[p+'id'];x=raw[p+'x']
        names=np.array([int(r['center']),*map(int,r['sites'].split())])
        assert len(set(names))==19 and sum(names<50000)==int(r['inherited'])
        idx=[np.where(t==i)[0].item() for i in names]
        R=order[p+'fullR'][np.where(t[order[p+'fulli']]==int(r['center']))[0].item()]
        l=(x[idx]-x[idx[0]])@R.T
        layers=np.rint(l[:,2]/.898).astype(int)
        assert list(np.bincount(layers+2))==[3,3,7,3,3]
        if prev is not None:
            inter=set(names)&set(prev)
            if steps[-1]['k']==k:
                assert len(inter)==8
                assert list(np.bincount(layers[np.isin(names,list(inter))]+2))==[1,1,4,1,1]
            else:assert len(inter)==19
        prev=names
        full=np.r_[t,raw[p+'oid']] if k%2==0 else t
        steps.append(dict(k=k,center=int(r['center']),old=int(r['inherited']),size=len(full),total=int(sum(full<50000)),atoms=[[int(i),int(j),*v.round(6).tolist()] for i,j,v in zip(names,layers,l)]))
    assert steps[-1]['total']==steps[-2]['total']==0 and steps[-1]['size']==1672
    assert [steps[i]['old'] for i in (2,3,4,7)]==[19,14,3,0]
    return steps
def blind(q):
    i=np.argmin(((q-q.mean(axis=0))**2).sum(axis=1))
    d=np.delete(q,i,axis=0)-q[i]
    u=d/np.sqrt(np.sum(d*d,axis=1))[:,None]
    return (1+(u@u.T).min(axis=1)).mean()
def tests():
    print('2p G4–G8',[(r['k'],r['center'],r['old'],r['total']) for r in relay()])
    for name,file in [('two','axial'),('validation','validation'),('fatigue','fatigue')]:
        data=np.load('cavity/out/'+name+'.npz')
        rows=table('cavity/out/'+file)
        for r in rows:
            g=int(r['g']);j=int(r['j'])
            if not g:continue
            key='_'.join(r[c] for c in ['tag','b','j'])
            if name=='two':f=data[key+'_stage'+str(g)][-1]
            elif name=='validation':f=data[key][g-1]
            else:f=data[key+'_'+str(g)]
            a=blind(f[-13:])
            assert abs(a-float(r['A']))<1e-12
            assert int((a>1/24)==(j in [0,3]))==int(r['blind'])
        print('A',name,[(k,len(t),*sums(t,'blind')) for k,t in group(rows,'g').items()])
    w=table('cavity/out/validation')
    for g,n in [(0,[32,32,16,0,0]),(3,[58,62,61,3,16])]:
        z=[r for r in w if int(r['g'])==g];assert len(z)==64
        assert sums(z,'blind','correct','both','hitD','hitF')==n
    a=table('cavity/out/complete')
    strict=[r for r in a if r['D']==r['strict']=='111']
    assert len(strict)==11 and sum(int(r['late']) for r in strict)==11
    multi=[r for r in strict if all(r[k]=='111' for k in ('halfD','quarterD','halfstrict','quarterstrict'))]
    assert {(r['tag'],r['j']) for r in multi}=={('1m','3'),('3p','0')}
    for subset in group(table('cavity/out/two'),'tag','b','g','frame').values():
        assert len(subset)==4 and len({r['gas'] for r in subset})==1
    for k,z in group(table('cavity/out/split_summary'),'dt').items():
        assert len(z)==8 and {r['signs'] for r in z if int(r['total'])}=={'---','--+'}
        assert sums(z,'at24','at48','at72')==[1,0,0]
    p=group([r for r in table('seam/out/persistence') if r['mode']=='removed'],'tag','c','a','b')
    assert len(p)==40 and sum(all(int(r['seen'])==21 for r in g) for g in p.values())==37
    for s,n in [('base',192),('large',128),('largeH',32)]:
        w=group(table('contact/results/'+s),'root','b','j')
        assert len(w)==n
        for k,z in w.items():
            assert len(z)==7
            with np.load('contact/state/'+s+'/'+'_'.join(k)+'.npz') as q:
                assert np.array_equal(q['x'][-1,-1450:],q['F'][0]) and len(q['F'][0])==1450
                for r,a in zip(z,[q['x'][-1],*q['F']]):
                    assert hashlib.sha256(a.tobytes()).hexdigest()==r['hash']
        print('physical removal',s,[(j,len(t),*sums(t,'event','Y')) for j,t in group([r[-1] for r in w.values()],'j').items()])
    a=table('ablate/out/compare')
    assert len(a)==112
    for k,z in group(a,'mode','dt','sg').items():
        assert len(z)==4
        with np.load('ablate/out/%s_%s_%s.npz'%(k[0],k[2],k[1])) as d:
            assert min(d['ids'])>=50000
    t=[r for r in a if r['anchor']=='common']
    for mode,initial,final in [('min',0,[34,39,41,43]),('target',0,[0]*4),('remote',13,[43,44,46,49]),('whole',13,[40,52,54,61])]:
        z=[r for r in t if r['mode']==mode]
        assert [int(r['like']) for r in z if r['t']=='0']==[initial]*4
        assert sorted(int(r['like']) for r in z if r['t']=='66')==final
    z=table('ablate/out/recovery')
    assert len(z)==6 and all(int(r['after'])==13 and int(r['within'])==3 and float(r['worst'])<.073 for r in z)
    assert sums(z[:5],'before')==[0]
    z=table('cavity/out/field')
    for g,expect in [(1,[61,61]),(3,[47,57])]:
        t=[r for r in z if int(r['g'])==g and r['a']=='1.1' and r['mode']=='full']
        assert sums(t,'predict','both_obs')==expect
    w=table('contact/results/five_large')
    assert [sums([r for r in w if int(r['j'])==j],'plane','event','same','opposite')for j in range(4)]==[[75,7,75,0],[3,1,0,3],[1,0,1,0],[106,11,1,105]]
    for s in ['large','largeH']:
        w=group(table('contact/results/'+s),'root','b','j')
        paired=table('contact/results/persistent_'+s)
        assert len(w)==len(paired)
        for r in paired:
            v=w[r['root'],r['b'],r['j']]
            assert int(r['same3'])==int(len(set.intersection(*[set(x['pids'].split()) for x in v]))>=3)
        if s=='large':
            assert sums([r for r in paired if r['j']in '03'],'event','same3')==[20,16]
            assert sums([r for r in paired if r['j']in '12'],'event','same3')==[1,0]
    print('Checks passed')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Remove -O')
    tests()
