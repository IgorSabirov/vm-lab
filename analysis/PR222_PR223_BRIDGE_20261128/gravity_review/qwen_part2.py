import numpy as np, itertools, math, pprint
R = {}

# ---------- R141 quiet sector: F, T, L for m = 2,3,4 ----------
def build(m):
    states = [(s,a,b) for s in (0,1)
              for a in itertools.product((0,1),repeat=m)
              for b in itertools.product((0,1),repeat=m)]
    D   = lambda a: tuple(a[(i-1)%m] for i in range(m))
    Di  = lambda a: tuple(a[(i+1)%m] for i in range(m))
    rho = lambda a: tuple(a[(-i)%m] for i in range(m))
    tau = lambda a,b: (D(a), Di(b))
    K   = lambda a,b: (rho(b), D(rho(a)))
    r   = lambda a,b: (b,a)
    F,T,L = {},{},{}
    for st in states:
        s,a,b = st
        F[st] = (1,a,b) if s==0 else (0,)+tau(a,b)
        T[st] = (0,)+r(a,b) if s==0 else (1, Di(b), D(a))      # tau^{-1} r
        L[st] = (1,)+K(a,b) if s==0 else (0,)+tau(*K(a,b))
    return states,F,T,L,tau

def comp(f,g,states): return {s: f[g[s]] for s in states}
def inv(f,states):
    d={f[s]:s for s in states}; return {s:d[s] for s in states}

for m in (2,3,4):
    states,F,T,L,tau = build(m)
    idm={s:s for s in states}
    Fi=inv(F,states); Ti=inv(T,states); Li=inv(L,states)
    d={s: sum(s[1])+sum(s[2]) for s in states}
    powers=[idm]; 
    for k in range(1,2*m+1): powers.append(comp(F,powers[-1],states))
    R[f'm={m} |states|'] = len(states)
    R[f'm={m} checks'] = {
        'L^2=id': comp(L,L,states)==idm,
        '[L,F]=0': comp(L,F,states)==comp(F,L,states),
        '[L,T]=0': comp(L,T,states)==comp(T,L,states),
        'T^2=id': comp(T,T,states)==idm,
        'TFT^-1=F^-1': comp(comp(T,F,states),Ti,states)==Fi,
        'L preserves d': all(d[L[s]]==d[s] for s in states),
        'L not a power of F': all(L!=p for p in powers),
        'L changes sheet': all(L[s][0]!=s[0] for s in states),
    }

# Fix(F^{2k}) = 2*4^{gcd(m,k)}
for m in (3,5):
    states,F,T,L,tau = build(m)
    idm={s:s for s in states}
    Fk=idm; fixes={}
    for k in range(1,2*m+1):
        Fk=comp(F,Fk,states)
        if k%2==0:
            kk=k//2
            fixes[kk]=(sum(1 for s in states if Fk[s]==s), 2*4**math.gcd(m,kk))
    R[f'm={m} Fix(F^2k) vs 2*4^gcd'] = fixes

# ---------- R146 matrices ----------
M=np.array([[1,1],[1,0]]); PG=np.array([[-1,0],[1,1]]); A=M@M
R['A'] = A.tolist()
R['det(A^3-I)'] = int(round(np.linalg.det(np.linalg.matrix_power(A,3)-np.eye(2))))
R['PG*M*PG = I-M = -M^-1'] = bool(np.array_equal(PG@M@PG, np.eye(2,dtype=int)-M) and
                                   np.array_equal(PG@M@PG, -np.array([[0,1],[1,-1]])))
R['PG*A*PG = A^-1'] = bool(np.array_equal(PG@A@PG, np.array([[1,-1],[-1,2]])))
Luc=[2,1]
for i in range(2,13): Luc.append(Luc[-1]+Luc[-2])
R['n=6 tower orders |2-L12|, 2+L12'] = (abs(2-Luc[12]), 2+Luc[12])

# ---------- g_b isometry (u,v,z) -> (v,u,-z) ----------
J=np.array([[0,1,0],[1,0,0],[0,0,-1]],dtype=float)
rng=np.random.default_rng(7); ok=True
for b in (0.5,1.0,3.0):
    for _ in range(200):
        u,v,z=rng.normal(size=3)
        g  = np.diag([np.exp(-2*z), np.exp(2*z), b])
        gp = np.diag([np.exp(2*z), np.exp(-2*z), b])   # at mapped point z'=-z
        ok &= np.allclose(J.T@gp@J, g, atol=1e-12)
R['R is isometry of g_b for all b>0 (numeric)'] = bool(ok)

pprint.pprint(R, width=110, sort_dicts=False)
