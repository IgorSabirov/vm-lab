import numpy as np
from collections import defaultdict

def bare_spin(L):
    s=np.empty(L, np.int8); s[0]=1
    for i in range(1,L):
        s[i]=1 if ((i-2)%4)<=1 else -1
    return s

def config(L,x,r,sigma,bare):
    eps=np.ones(L, np.int8)
    i=r+2
    while i<=L-2:
        eps[i]=-1; i+=2
    return np.roll(bare*eps*sigma, x)

def counts(spin):
    n=spin!=np.roll(spin,-1)
    s0=~(n|np.roll(n,-1)); s1=n&np.roll(n,-1)
    return int(s0.sum()), int(s1.sum())

def run(L, kappa=1.04):
    bare=bare_spin(L)
    rs=list(range(2,L,2))
    M=len(rs)
    # types of exits: (r, rel_site mod, n0, n1) independent of x,sigma by symmetry? check sigma
    types=defaultdict(set)
    e0=4*kappa
    above=0; below=0; equal=0
    dens=[]
    for r in rs:
        for sigma in (+1,-1):
            s=config(L,0,r,sigma,bare)
            for b in range(L):
                t=s.copy(); t[b]*=-1
                n0,n1=counts(t)
                e=(2*kappa-1)*n0+(2*kappa+1)*n1
                if abs(e-e0)<1e-12:
                    continue
                d=e0-e
                if d<0: above+=1
                elif d>0: below+=1
                else: equal+=1
                types[(r, (b)%L, sigma, n0, n1)].add(round(d,10))
    print(f'L={L} exits above {above} below {below} equal {equal} distinct patterns {len(types)}')
    # symmetry adapted G shifts for every m, both parities
    # Build parents in Bloch-free way using real configs indexed
    labels=[(x,r,sg) for x in range(L) for r in rs for sg in (+1,-1)]
    spin={lab: config(L,*lab,bare) for lab in labels}
    idx={lab:i for i,lab in enumerate(labels)}
    parents=defaultdict(list)  # key bits -> list of pair index
    # use tuple
    def key(sp):
        return tuple(int(v) for v in sp)
    denom={}
    for lab,s in spin.items():
        for b in range(L):
            t=s.copy(); t[b]*=-1
            n0,n1=counts(t)
            e=(2*kappa-1)*n0+(2*kappa+1)*n1
            if abs(e-e0)<1e-12: continue
            kk=key(t)
            parents[kk].append(idx[lab])
            denom[kk]=e0-e
    # analytic channel vectors
    # psi_p(j)=sqrt(2/(M+1)) sin(pi*p*(j+1)/(M+1))
    def psi(p):
        j=np.arange(M)
        return np.sqrt(2/(M+1))*np.sin(np.pi*p*(j+1)/(M+1))
    # For a channel with hop t = |t|e^{-i alpha}, amplitude on site j is e^{-i alpha j} psi(j)
    # + channel t=1+exp(-2ik)=2 cos(k) exp(-ik) if we write it that way only when...
    # We'll project numerical kernel of parity-resolved W instead.
    def block(m, parity):
        k=2*np.pi*m/L
        # basis j=0..M-1 corresponding to r=rs[j], parity even: sigma components equal
        W=np.zeros((M,M), complex)
        # real-space moves translated to Bloch of the parity basis
        # |k,r,P> = 2^{-1/2}(|k,r,+> + P |k,r,->) with P=parity ±1
        # Matrix elements from earlier full W.
        # A,B preserve sigma: contribute 1 between r and r±2, same for both parities
        for j,r in enumerate(rs):
            if r<=L-4:
                W[j+1,j]+=1
                W[j,j+1]+=1  # will double? no I'll add both directions explicitly once
        # I added both A and its reverse via the if on each r. A from r and B from r+2 both add 1.
        # Doing both loops double-counts. Rebuild.
        W[:]=0
        for j,r in enumerate(rs):
            if r<=L-4:
                W[j+1,j]+=1  # A
            if r>=4:
                W[j-1,j]+=1  # B
        # C: (x,r,s)->(x+2,r-2,-s), Bloch factor exp(-2ik)
        # In parity basis, sigma flip maps even <-> ?
        # |r,+> = ( |r,e> + |r,o> )/sqrt2, |r,->=(|r,e> - |r,o>)/sqrt2 if e=(+)+(-), o=(+)-(-)
        # Let |e_r> = (|+>+|->)/sqrt2, |o_r>=(|+>-|->)/sqrt2
        # C sends |+> to |- > at r-2 with factor e^{-2ik}, and |-> to |+>
        # C|e_r> = e^{-2ik} (|-> + |+>)/sqrt2 at r-2 = e^{-2ik} |e>
        # C|o_r> = e^{-2ik} (|-> - |+>)/sqrt2 = -e^{-2ik} |o>
        # D: (x,r,s)->(x-2,r+2,-s), factor e^{+2ik}
        # D|e> = e^{2ik}|e> at r+2
        # D|o> = e^{2ik}(|-> - |+>)/sqrt2 wait:
        # |o>=(|+>-|->)/sqrt2
        # D|+> = e^{2ik} |-> at r+2
        # D|-> = e^{2ik} |+> at r+2
        # D|o> = e^{2ik}(|-> - |+>)/sqrt2 = -e^{2ik}|o>
        # So both C and D get a minus on the odd sector.
        # Combined with A,B which are the same:
        # even: path hops 1, plus spin-flip hops e^{-2ik} (C, to r-2) and e^{2ik} (D, to r+2)
        # odd: path hops 1, plus spin-flip hops with a minus: -e^{-2ik}, -e^{2ik}
        P=parity
        for j,r in enumerate(rs):
            if r>=4:
                # C to j-1
                W[j-1,j]+= P*np.exp(-2j*k)
            if r<=L-4:
                W[j+1,j]+= P*np.exp(2j*k)
        err=np.max(np.abs(W-W.conj().T))
        ev,U=np.linalg.eigh(W)
        ker=[t for t in range(M) if abs(ev[t])<1e-8]
        return k,W,ev,U,ker,err

    # amplitudes of a parity-adapted kernel vector
    def amps_of(m, parity, vec):
        k=2*np.pi*m/L
        # vec[j] is coefficient of |k, r=rs[j], parity>
        # |x,r,+> gets phase e^{-ikx}/sqrt(L) * (vec/sqrt2 or with sign)
        # |e> = (|+>+|->)/sqrt2 so |+> component of |e> is 1/sqrt2
        amp={}
        for x in range(L):
            ph=np.exp(-1j*k*x)/np.sqrt(L)
            for j,r in enumerate(rs):
                c=vec[j]*ph/np.sqrt(2)
                amp[(x,r,+1)]=amp.get((x,r,+1),0)+c
                amp[(x,r,-1)]=amp.get((x,r,-1),0)+parity*c
        return amp

    # collect kernel modes
    modes=[]
    for m in range(L):
        for parity in (+1,-1):
            k,W,ev,U,ker,err=block(m,parity)
            if err>1e-8:
                print('nonherm', m, parity, err)
            for t in ker:
                modes.append((m,parity,U[:,t],ev[t]))
    # G
    n=len(modes)
    # precompute amp arrays? Npair=L*2*M
    G=np.zeros((n,n), complex)
    # map label to mode amps matrix n x N
    # build dense amp[s, pair_index]
    Amp=np.zeros((n,len(labels)), complex)
    for s,(m,parity,vec,ev0) in enumerate(modes):
        ad=amps_of(m,parity,vec)
        for lab,i in idx.items():
            Amp[s,i]=ad[lab]
        # norm check
        if abs(np.vdot(Amp[s],Amp[s])-1)>1e-8:
            print('norm', m, parity, np.vdot(Amp[s],Amp[s]))
    for kk,plist in parents.items():
        d=denom[kk]
        cols=Amp[:,plist].sum(axis=1)
        G += np.outer(cols, cols.conj())/d
    # report by sector
    print(f'  kernel modes {n}  G herm {np.max(np.abs(G-G.conj().T)):.1e}')
    # group
    from collections import defaultdict as dd
    groups=dd(list)
    for s,(m,parity,vec,ev0) in enumerate(modes):
        groups[(m,parity)].append(s)
    all_e=[]
    for (m,parity),ss in sorted(groups.items()):
        bev=np.linalg.eigvalsh(G[np.ix_(ss,ss)])
        all_e.append(bev)
        vals=' '.join(f'{v:.16f}' for v in bev)
        print(f'  m={m:2d} P={parity:+d} n={len(ss)}  {vals}')
    return

for L in (20,24):
    print('====', L)
    run(L)
