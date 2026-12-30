"""Reconstruct searched affine certificates from the saved start times and lengths."""
from combine import *
import combine
from concurrent.futures import ProcessPoolExecutor
def check_case(record):
 w,s,a,r,kappa=record
 q=repro(w,s,a,r,0)
 assert q['kappa']==kappa
 v,ar,br=stats(q)
 if kappa=='6' and v[13]==1 and q['p']==len(q['state'][2])-q['p']==3:
    assert refl(w)
    z=dense.parse(w)
    for i in range(a+2):
        if weight(w)=='2222' and len(w)>15 and v[7]==1:assert weight(cut(z))=='2222'
        _,z=dense.step(z,s)
 if kappa=='18' and v[7]==1:assert all(R(x)==R(y)==0 and J(x)==J(y)==27 for x,y in ar)
 return w,s,a,r,kappa,q['delta_L'],v[7],v[8],str(v[13])
def joint(dest):
 rows=[]
 for r in csv.DictReader(open('inputs/prior.csv')):
    for key in ['mask1','mask2']:
        w=r[key];s=int(r['sign']);z=base=dense.parse(w)
        ns=[]
        for j in range(8):
            ns.append(len(z));_,z=dense.step(z,s)
        assert rot(tuple(z))==rot(tuple(base))
        rows.append((w,s,min(ns),max(ns),8))
 assert len(rows)==24
 csvout('earlier','word sign minN maxN return',rows)
def verifyShort(dest):
    records={};tests=read('faults')
    for r in tests:
        key=(r['canon'],-1,int(r['anchor']),int(r['blocks']),r['kappa'])
        records[key]=(int(r['gain']),int(r['RJ']),int(r['supportRJ']),r['mass2222'])
    for r in read('colours'):
        if r['status']=='growth':
            key=(r['canonical'],int(r['sign']),int(r['anchor']),int(r['period_or_blocks']),r['kappa'])
            records[key]=(None,int(r['RJ']),int(r['supportRJ']),r['mass2222'])
        else:
            assert r['status']=='cycle'
            w=r['canonical'];s=int(r['sign']);z=dense.parse(w)
            for j in range(int(r['period_or_blocks'])):_,z=dense.step(z,s)
            assert rot(cut(z))==rot(w)
    out=[]
    with ProcessPoolExecutor(4)as pool:
        for ans in pool.map(check_case,sorted(records),chunksize=1):
            actual=ans[5:]
            expected=records[ans[:5]]
            assert actual[1:]==expected[1:] and (expected[0]==None or actual[0]==expected[0])
            out.append(ans)
    csvout('verified','word sign anchor blocks kappa gain RJ supportRJ mass2222',out)
    print('Verified',len(out),'certificates',flush=True)
if __name__=='__main__':
 root=combine.root=Path(sys.argv[1]);joint(root)
 if '--quick' not in sys.argv:verifyShort(root)
