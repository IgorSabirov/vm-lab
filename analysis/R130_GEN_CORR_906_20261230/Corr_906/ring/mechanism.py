from cumulants import *
from fractions import Fraction as F
from math import prod
import trajectories as T
def table(base,name,head,rows):
    with (base/(name+'.csv')).open('w') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(head.split());w.writerows(rows)
def digits(d):
    return ''.join('312'[x] for x in d)
def cubes(base,v):
    M=np.array(D);shift=(M[None,:,:]-M[:,None,:])%3
    adm=(shift!=0).all(-1);even=(shift==1).sum(-1)%2==0
    E=np.where(adm&even)[1].reshape(N,32);O=np.where(adm&~even)[1].reshape(N,32)
    data=[];witness=[]
    for i,pat in enumerate(('7BC','46980')):
        for j,s in enumerate((1,-1)):
            first=True
            for t,col in enumerate(v[i,j,:,:257,0].T):
                h=np.bincount(col,minlength=N)
                full=(h[E].min(-1)>0)&(h[O].min(-1)>0);one=(h[E].min(-1)>0)^(h[O].min(-1)>0)
                non=[(k,a,b)for k in np.where(full)[0]if (a:=prod(map(int,h[E[k]])))!=(b:=prod(map(int,h[O[k]])))]
                if non:
                    k,a,b=non[0];ratio=F(a,b)
                    if first:
                        first=False
                        orig=fft(h);C=cumul(orig)
                        alt=h.copy()
                        for sign,X in ((1,E),(-1,O)):
                            alt[X[k]]+=sign
                            for x in X[k]:witness.append([pat,s,t,digits(D[k]),digits(D[x]),sign,h[x]])
                        assert alt.min()>=0
                        for d in range(6):
                            assert np.array_equal(h.reshape([3]*6).sum(axis=d),alt.reshape([3]*6).sum(axis=d))
                        G=fft(alt);B=cumul(G)
                        assert all(G[r]==orig[r] for u in by[:6] for r in u)
                        assert all(C[r]!=B[r] and all((B[r][y]-C[r][y])==N**5*(G[r][y]-orig[r][y]) for y in (0,1)) for r in by[6])
                        print('positive cube',pat,s,t,digits(D[k]),ratio,flush=True)
                data.append([pat,s,t,int(full.sum()),int(one.sum()),len(non),digits(D[k]) if non else '',ratio if non else ''])
    table(base,'cubes','pattern sign t full_cubes one_empty_parity_product nontrivial_positive first_excluded first_even_over_odd',data)
    table(base,'witness','pattern sign t excluded_colors cell parity_sign counts',witness)
def support(base,v):
    data=[]
    for i,pat in enumerate(('7BC','46980')):
        for j,s in enumerate((1,-1)):
            for t,col in enumerate(v[i,j,:,:5,0].T):
                x=np.array(D)[col].reshape([3]*6+[6])
                mat=np.array([np.diff(x,axis=k).reshape((-1,6)).any(axis=0)for k in range(6)]).T
                g=(mat@mat.T)
                for _ in range(3):g=g@g
                count=len({tuple(row) for row in g})
                data.append([pat,s,t,count,*[''.join(str(k+1) for k,x in enumerate(r) if x) for r in mat]])
    table(base,'influence','pattern sign t independent_groups out1 out2 out3 out4 out5 out6',data)
def simple(c,clamp):
    d=[int(c[2*i]==c[2*i+1]==2)for i in range(3)]
    if clamp is not None:d[clamp[0]]=clamp[1]
    out=[]
    for i in range(3):
        for k,j in [(2*i,(i-1)%3),(2*i+1,(i+1)%3)]:
            hit=d[i] or not d[j];out.append((T.port.C if hit else T.port.S)[c[k]]%3)
    return idx(out)
def reduce(base,v):
    data=[]
    for clamp in [None]+list(product(range(3),(0,1))):
        r=[simple(c,clamp) for c in product((1,2,3),repeat=6)]
        F=fft(np.bincount(r,minlength=N));C=cumul(F)
        nz=sum(C[i]!=(0,0)for i in by[6])
        if clamp is None:assert np.array_equal(v[0,0,:,1,0],r) and nz==64
        else:assert nz==0
        data.append([*(clamp or ('','')),nz,sum(norm(*C[i]) for i in by[6])])
    table(base,'clamp','pair_index fixed_d nonzero_K6 squared_norm_K6_numerator',data)
def substeps(base,v):
    data=[]
    for i,pat in enumerate(('7BC','46980')):
        for j,s in enumerate((1,-1)):
            T.dense.law='G'
            Z=[T.dense.parse(T.word(pat,c)) for c in product((1,2,3),repeat=6)]
            power={k:3**(5-u) for u,k in enumerate(T.order(Z[0]))}
            for t in range(1,5):
                for ix,func in enumerate(('IQL'if s>0 else 'LQI')):
                    Z=[T.dense.I(z) if func=='I' else getattr(T.dense,func)(z,s)for z in Z]
                    col=np.array([T.index(z,power)for z in Z])
                    assert np.array_equal(v[i,j,:,t if (func=='L' or s<0)else t-1,0],col)
                    F=fft(np.bincount(col,minlength=N));C=cumul(F)
                    data.append([pat,s,t,ix+1,func,*[sum(C[k]!=(0,0)for k in g)for g in by[1:]],sum(norm(*C[k]) for k in by[6])])
    table(base,'substeps','pattern sign step substep op K1 K2 K3 K4 K5 K6 squared_norm_K6_numerator',data)
def summary(base):
    rows=list(csv.DictReader((base/'moments.csv').open()));data=[]
    for p,s in product(('7BC','46980'),('1','-1')):
        a=[d for d in rows if d['pattern']==p and d['sign']==s];assert len(a)==257
        t=next(int(d['t'])for d in a if int(d['connected_6']))
        d=a[t]
        assert all(int(y['connected_6'])==64 for y in a[t:])
        assert all(any(int(y['nonuniform_'+str(k)]) for k in range(1,6))for y in a[t:])
        b=next(y for y in csv.DictReader((base/'cubes.csv').open()) if y['pattern']==p and y['sign']==s and int(y['nontrivial_positive']))
        assert int(b['t'])==t
        data.append([p,s,t,*[next(y['t'] for y in a if int(y[r+'_a']) or int(y[r+'_b']))for r in ('Msum','Malt','Ksum','Kalt')],*[F(int(d[r+'_'+c]),N**6)for r in ('Ksum','Kalt')for c in ('a','b')],b['full_cubes'],b['nontrivial_positive'],b['first_excluded'],b['first_even_over_odd']])
    table(base,'first','pattern sign connected_6 first_Msum first_Malt first_Ksum first_Kalt Ksum_a Ksum_b Kalt_a Kalt_b full_cubes nontrivial_positive first_excluded ratio',data)
if __name__=='__main__':
    base=Path(sys.argv[1]);v=np.fromfile(base/'colors.bin','<u2').reshape((2,2,729,258,2))
    support(base,v);reduce(base,v);substeps(base,v);cubes(base,v);summary(base)
