"""Exact audit of R131 mean-source and (motif,energy) readout maps. Standard library only."""
from pathlib import Path
from fractions import Fraction as F
import csv, math, hashlib, sys, itertools, collections
N=24
def rows(file):
    with open(file,encoding='utf-8',newline='') as f: return list(csv.DictReader(f))
def save(file,data):
    with open(file,'w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,list(data[0]),lineterminator='\n');w.writeheader();w.writerows(data)
def dot(a,b):return sum(x*y for x,y in zip(a,b) if x and y)
def apply(M,v):return [dot(r,v) for r in M]
def minus(a,b):return [x-y for x,y in zip(a,b)]
def vec(v):return {'i'+str(i):x for i,x in enumerate(v)}
def solve(M):
    # Exact RREF, dropping duplicate and null rows first.
    a=[list(map(F,r))for r in dict.fromkeys(tuple(r)for r in M)if any(r)]
    piv=[]
    for j in range(N):
        k=len(piv)
        h=next((i for i in range(k,len(a))if a[i][j]),None)
        if h is None: continue
        piv.append(j)
        a[k],a[h]=a[h],a[k]
        a[k]=[x/a[k][j] for x in a[k]]
        for i in range(len(a)):
            if i!=k and a[i][j]:a[i]=[x-a[i][j]*y for x,y in zip(a[i],a[k])]
    kernel=[]
    for j in range(N):
        if j in piv:continue
        x=[0]*N;x[j]=1
        for k,t in enumerate(piv):x[t]=-a[k][j]
        assert not any(apply(M,x))
        kernel.append(x)
    # Orthogonalize the row space in rational arithmetic. No square root for decisions.
    basis=[]
    for v in a[:len(piv)]:
        for w in basis:
            scale=dot(v,w)/dot(w,w)
            v=[x-scale*y for x,y in zip(v,w)]
        assert any(v)
        basis.append(v)
    return kernel,basis
def build(base,word='B',sign=-1):
    base=Path(base)
    def ordered(path):
        a=sorted((r for r in rows(base/path) if r['word']==word and int(r['sign'])==sign),key=lambda r:int(r['cut']))
        assert [int(r['cut'])for r in a]==list(range(N))
        return a
    sw=ordered('out/switches.csv')
    E=[int(r['E'])for r in ordered('out/escape.csv')]
    nb=E[sign:]+E[:sign]
    assert all(int(r['E'])==E[i] and int(r['E_next'])==nb[i] for i,r in enumerate(sw))
    m=[r['letters']for r in sw]
    word24=''.join(s[0]for s in m)
    assert all((word24*2)[i:i+4]==s for i,s in enumerate(m))
    t=sorted((r['recordable_P'],r['letters'],r['j']) for r in rows(base/'data/markers.csv')
             if int(r['loss']) and r['letters']in m)
    t.sort(key=lambda z:F(z[0]))
    assert len({x for x,_,_ in t})==len(t) and set(m)=={s for x,s,j in t}
    groups=sorted(set(m))
    keys=[(s,e)for s in groups for e in sorted(set(E+nb))]
    B=[[v-u if s==mi else 0 for mi,v,u in zip(m,nb,E)]for _,s,_ in t]
    C=[[int(v==e)-int(u==e) if s==mi else 0 for mi,v,u in zip(m,nb,E)]for s,e in keys]
    assert all(row==[sum(e*col[i]for (ms,e),col in zip(keys,C)if ms==s)for i in range(N)]for (_,s,_),row in zip(t,B))
    b0=[sum(e for e,mi in zip(E,m)if mi==s)for _,s,_ in t]
    maps={'B':B,'C':C}
    kernels={};orth={}
    for k,mat in maps.items():kernels[k],orth[k]=solve(mat)
    assert all(not any(apply(B,x))for x in kernels['C'])
    return dict(B=B,C=C,ks=kernels,orth=orth,E=E,nb=nb,t=t,m=m,keys=keys,sw=sw,b0=b0)
def project(K,v,which):
    # P_ker = I - P_row.
    out=list(map(F,v))
    for w in K['orth'][which]:
        c=dot(w,out)/dot(w,w)
        if c:out=[x-c*y for x,y in zip(out,w)]
    return out
def stats(K,v):
    v=list(map(F,v))
    assert len(v)==N
    d=dot(v,v)
    ans=dict(nonzero=int(bool(d)),norm2=d)
    for k in ['B','C']:
        image=apply(K[k],v)
        residual=project(K,v,k)
        numerator=dot(residual,residual)
        assert 0<=numerator<=d
        assert not any(apply(K[k],residual)) and not dot(minus(v,residual),residual)
        ans['ker_'+k]=int(bool(d) and not any(image))
        ans['r_'+k]=math.sqrt(numerator/d)if d else 0.
        ans['r2_'+k]=numerator/d if d else ''
        ans['nz_'+k]=sum(bool(x)for x in image)
        ans['L1_'+k]=sum(map(abs,image))
    assert ans['r_C']<=ans['r_B']
    ans['delta_units']=sum(apply(K['B'],v))
    return ans
def explicit():
    for i in (7,11,12,16,17,18,20,21):yield 'both',{i:1}
    yield 'both',{0:1,1:1}
    for m in ({1:1,6:1},{3:1,8:2},{4:1,22:2},{5:1,23:-1},{14:1,19:-2}):
        yield 'only_B',m
def main(base,out):
    out.mkdir(exist_ok=True,parents=True)
    ref=Path(__file__).with_name('rank_ref.csv')
    assert hashlib.sha256(ref.read_bytes()).hexdigest()=='95b9860b5b94c2ee7e0128d24a4ff94885de4025c63bf299ada19263b25c7dcf'
    summary=[];contrasts=[];probes=[];bproof=[]
    bridge=rows(base.parent/'results'/'bridge_cuts.csv')
    stage=rows(base.parent/'results'/'bridge_stage.csv')
    for item in rows(ref):
        word=item['word'];sign=int(item['sign'])
        K=build(base,word,sign)
        key=dict(word=word,sign=sign)
        nzero=sum(a==b for a,b in zip(K['E'],K['nb']))
        primary=[F(r['pVQ'])for r in K['sw']]
        total=sum(K['b0'])+sum(apply(K['B'],primary))
        a=dict(n_times=len(K['t']),zero_columns=nzero,rank=len(K['orth']['B']),nullity=len(K['ks']['B']),E_M=sum(K['b0']),E_VQM=total)
        for k,v in a.items():assert F(item[k])==v
        summary.append({**key,**a,'C_rows':len(K['C']),'C_rank':len(K['orth']['C']),'C_nullity':len(K['ks']['C']),'indexed_rank':N-nzero})
        def same(r):return (r['word'],int(r['sign']))==(word,sign)
        profiles=collections.defaultdict(lambda:[None]*N)
        for r in bridge:
            if not same(r):continue
            i=int(r['cut']);z=F(r['mean_shift'])
            profiles[r['case']][i]=z
            assert F(r['E_read'])==K['E'][i]+z*(K['nb'][i]-K['E'][i])
        for r in stage:
            if not same(r):continue
            v=minus(profiles[r['left']],profiles[r['right']])
            ck=stats(K,v)
            assert ck['delta_units']==F(r['delta_units_exact']) and ck['nz_B']==int(r['changed_times'])
            assert sum(bool(x)for x in v)==int(r['changed_cuts'])
            contrasts.append({**key,'case':r['case'],**ck,**vec(v)})
        for tag in ['pV','pQ','pVQ']:
            v=[F(r[tag])for r in K['sw']]
            probes.append({**key,'case':tag,**stats(K,v),**vec(v)})
        if (word,sign)!=('B',-1):continue
        save(out/'B.csv',[dict(time_P=t,motif=m,phase=j,baseline=z,**vec(x))for (t,m,j),z,x in zip(K['t'],K['b0'],K['B'])])
        save(out/'C.csv',[dict(motif=m,energy=e,**vec(x))for (m,e),x in zip(K['keys'],K['C'])])
        save(out/'cuts.csv',[dict(i=i,motif=m,E=u,E_prev=v,d=v-u)for i,(m,u,v)in enumerate(zip(K['m'],K['E'],K['nb']))])
        cert=[]
        for typ,sparse in explicit():
            v=[sparse.get(i,0)for i in range(N)]
            assert not any(apply(K['B'],v))
            assert any(apply(K['C'],v))==(typ=='only_B')
            cert.append(v)
            bproof.append(dict(kernel=typ,**vec(v),**{'C_'+m+'_'+str(e):d for (m,e),d in zip(K['keys'],apply(K['C'],v))}))
        assert len(solve(cert)[1])==14 and len(solve(cert[:9])[1])==9
        p=minus(profiles['i_minus'],profiles['i_conj'])
        assert {i:v for i,v in enumerate(p)if v}=={11:F(-251,1024),17:F(-7,32)}
        assert stats(K,p)['ker_C']==1
        v=[F(r['pV'])for r in K['sw']]
        assert {i:z for i,z in enumerate(v)if z}=={1:F(1,8),17:F(1,8),20:F(1,8)}
        assert stats(K,v)['r2_B']==F(8,9) and stats(K,v)['r2_C']==F(5,6)
    assert len(summary)==4 and len(contrasts)==120 and len(probes)==12
    for name,data in [('summary',summary),('basis',bproof),('archive_contrasts',contrasts),('archive_profiles',probes)]:
        save(out/(name+'.csv'),data)
    print('Exact rank check 4/4. Echo archive contrasts 120/120. B- certificates 14/14.')
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
