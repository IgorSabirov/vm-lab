"""Full classical eigenspaces and transverse perturbation for the open ANNNI chain."""
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag, eigh
from scipy.sparse import coo_matrix

OUT=Path(__file__).resolve().parent
P,Q=26,25  # exact kappa=P/Q


def signature(x,L):
    walls=(x^(x>>1)) & ((1<<(L-1))-1)
    w0=(~(walls|(walls>>1))) & ((1<<(L-2))-1)
    w1=walls & (walls>>1)
    nb=(walls&1)+((walls>>(L-2))&1)
    return w0.bit_count(),w1.bit_count(),nb


def energy(x,L,p=P,q=Q):
    # q H0, direct spin bonds, never rounded
    c1=L-1-2*(((x^(x>>1))&((1<<(L-1))-1)).bit_count())
    c2=L-2-2*(((x^(x>>2))&((1<<(L-2))-1)).bit_count())
    return -q*c1+p*c2


def manifolds(L,p=P,q=Q):
    levels=[4*p+(b-1)*q-(L-2)*p for b in (0,2)]
    states=[[],[]]
    for s in range(0,1<<L,1<<17):
        x=np.arange(s,min(1<<L,s+(1<<17)),dtype=np.int64)
        c1=L-1-2*np.bitwise_count((x^(x>>1))&((1<<(L-1))-1)).astype(int)
        c2=L-2-2*np.bitwise_count((x^(x>>2))&((1<<(L-2))-1)).astype(int)
        e=-q*c1+p*c2
        for i,target in enumerate(levels):
            states[i].extend(x[e==target].tolist())
    return list(zip(levels,states))


def edges(L,states):
    ix={x:j for j,x in enumerate(states)}
    W=np.zeros((len(ix),len(ix)))
    outside=defaultdict(list)
    for j,x in enumerate(states):
        for b in range(L):
            y=x^(1<<b)
            if y in ix:
                W[ix[y],j]=1
            else:
                outside[y].append(j)
    return W, outside


def diagnostics(L,E,raw,which):
    states=sorted(raw,key=lambda x:signature(x,L)[:2]!=(1,1))
    labels=Counter(signature(x,L) for x in states)
    wanted={(1,1,0),(2,0,2)} if which==0 else {(1,1,2),(0,2,0)}
    assert set(labels)==wanted
    n=labels[(1,1,which*2)]
    W, parents=edges(L,states)
    assert not W[:n,n:].any()
    wave=[]; spectra=[]
    for si, mult in [(slice(None,n),4),(slice(n,None),2)]:
        vals,V=eigh(W[si,si])
        single=2*np.cos(2*np.pi*np.arange(1,L//2)/L)
        predicted=np.sort(np.repeat([a+b for i,a in enumerate(single) for b in single[i+1:]],mult))
        assert np.max(abs(vals-predicted))<1e-10
        spectra.append(vals)
        wave.append(V[:,abs(vals)<1e-9])
    basis=block_diag(*wave)
    iz=wave[0].shape[1]
    outside=list(parents)
    rr=[];cc=[]
    shared=[]
    paths=defaultdict(list)
    for i,y in enumerate(outside):
        ids=parents[y]
        rr.extend([i]*len(ids)); cc.extend(ids)
        left=[j for j in ids if j<n];right=[j for j in ids if j>=n]
        if left and right:
            shared.append(y)
            for j in left:
                for k in right:
                    paths[(j,k)].append(E-energy(y,L))
    for (j, k), ds in paths.items():
        initial, final = states[j], states[k]
        assert initial ^ final == (1 << 1) | (1 << (L - 2))
        # At each kink the nearest-neighbor energy change vanishes by itself.
        for site in (1, L - 2):
            assert ((initial >> (site - 1)) ^ (initial >> (site + 1))) & 1
        assert sorted(ds)==[-2*P,2*P]
    B=coo_matrix((np.ones(len(rr)),(rr,cc)),shape=(len(outside),len(states))).tocsr()
    delta=np.array([E-energy(y,L) for y in outside])
    assert not np.any(delta==0)
    # The entire cross block vanishes by integer two-path cancellation.
    D=B.T@B.multiply((Q/delta)[:,None])
    assert np.max(abs(D[:n,n:].toarray()))<1e-12
    C=B@basis
    G=C.T@(C*(Q/delta)[:,None])
    out=[]
    for name,ss in [('pair',slice(0,iz)),('partner',slice(iz,None))]:
        v=np.linalg.eigvalsh(G[ss,ss])
        out.append(dict(name=name,levels=v.tolist(),positive=int(sum(v>1e-10))))
    soft=(0,1,1) if which==0 else (2,1,1)
    select=np.array([signature(y,L)==soft for y in outside])
    C0=C[select,:iz]
    A=C0.T@(C0*(Q/delta[select])[:,None])
    spec_soft=np.linalg.eigvalsh(A); reduced=np.linalg.eigvalsh(G[:iz,:iz]-A)
    pair_reach=np.asarray(B[:,:n].sum(axis=1)).ravel()>0
    gx=np.sort(np.r_[out[0]['levels'],out[1]['levels']])
    assert max(abs(gx-np.linalg.eigvalsh(G)))<1e-10
    pair_den=Counter(int(i) for i in delta[pair_reach])
    return dict(L=L,branch=['low','high'][which],energy=E/Q,n_pair=n,n_other=len(states)-n,
                k_pair=iz,k_other=len(wave[1].T),edge=float(spectra[0][-1]),
                directed_internal_pair=int(W[:n,:n].sum()),shared=len(shared),
                number_of_cross_pairs=len(paths),cross_W=int(W[:n,n:].sum()),
                cross_D_norm=float(np.linalg.norm(D[:n,n:].toarray())),subblocks=out,
                pair_virtual_denominators={k/Q:v for k,v in sorted(pair_den.items())},
                soft=dict(signature=soft,reachable=int(sum(select & pair_reach)),delta=sorted(set(delta[select]/Q)),
                          range=[spec_soft[0],spec_soft[-1]],without=[reduced[0],reduced[-1]]))


def raw_ed(L,blocks):
    # Resolve reflection and global spin reversal; diagonalize the full spin H.
    N=1<<L; mask=N-1
    x=np.arange(N)
    E=np.array([energy(int(v),L)/Q for v in x])
    flip=coo_matrix((np.ones(N*L),(np.repeat(x,L),(x[:,None]^(1<<np.arange(L))).ravel())),shape=(N,N)).tocsr()
    rev=np.array([int(format(i,'0%db'%L)[::-1],2) for i in x])
    orbits=[]; used=set()
    for y in range(N):
        if y not in used:
            orbit=[y,rev[y],y^mask,rev[y]^mask]
            orbits.append(orbit);used.update(orbit)
    ref=[np.sort(np.concatenate([b['levels'] for b in block['subblocks']])) for block in blocks]
    field=(.001,.0005,.00025)
    obs=defaultdict(list)
    for f in (-1,1):
        for r in (-1,1):
            rr=[]; cc=[]; vv=[]; rep=[]
            for orbit in orbits:
                phases=Counter()
                for y,phase in zip(orbit,[1,r,f,r*f]):
                    phases[y]+=phase
                norm=np.linalg.norm(list(phases.values()))
                if norm:
                    rr.extend(phases.keys());cc.extend([len(rep)]*len(phases))
                    vv.extend(v/norm for v in phases.values());rep.append(orbit[0])
            U=coo_matrix((vv,(rr,cc)),shape=(N,len(rep))).tocsr()
            X=(U.T@flip@U).toarray()
            for h in field:
                H=np.diag(E[rep])-h*X
                for i,block in enumerate(blocks):
                    e=block['energy']
                    # Width between O(h^2) and the smallest nonzero O(h) displacement.
                    values=eigh(H,subset_by_value=(e-h**1.45,e+h**1.45),eigvals_only=True)
                    obs[(i,h)].extend((values-e)/h**2)
    for (i,h),vals in obs.items():
        observed=np.sort(vals)
        assert len(observed)==len(ref[i])
        yield (L,blocks[i]['branch'],h,len(vals),observed[0],observed[-1],max(abs(ref[i]-observed)))


if __name__=='__main__':
    rows=[]; controls=[]
    for L in (8,12,16,20,24):
        blocks=[diagnostics(L,E,raw,i) for i,(E,raw) in enumerate(manifolds(L))]
        for b in blocks:
            pair,other=b['subblocks']; mu=sorted(pair['levels']+other['levels'])
            print(L,b['branch'],b['n_pair'],b['n_other'],b['k_pair'],b['k_other'],
                  np.round([pair['levels'][0],pair['levels'][-1],min(mu),max(mu)],6),
                  b['shared'],b['number_of_cross_pairs'],b['soft'],flush=True)
        rows.extend(blocks)
        if L in (8,12):
            controls.extend(raw_ed(L,blocks))
    (OUT/'results.json').write_text(json.dumps(rows,indent=2)+'\n')
    with (OUT/'full_H.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['L','level','h','branches','min_mu_finite','max_mu_finite','max_error_vs_h2']);w.writerows(controls)
