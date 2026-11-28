import math, pprint
import numpy as np

R = {}

# ---------- 1. O = Z[phi], phi^2 = phi + 1; O/(4) audit ----------
def mul(x, y):
    a, b = x; c, d = y
    return (a*c + b*d, a*d + b*c + b*d)   # (a+b*phi)(c+d*phi)

def red(x, m): return (x[0] % m, x[1] % m)
def Nrm(x):
    a, b = x; return a*a + a*b - b*b      # N(a+b*phi) = a^2 + ab - b^2

one = (1, 0); phi = (0, 1)
def pw(x, n):
    r = one
    for _ in range(n): r = mul(r, x)
    return r

p3, p6 = pw(phi, 3), pw(phi, 6)
R['phi^3'] = p3; R['phi^6'] = p6
R['phi^6 - 1'] = (p6[0]-1, p6[1])
R['4*phi^3']  = (4*p3[0], 4*p3[1])
R['ideal (phi^6-1)=(4)'] = (p6[0]-1, p6[1]) == (4*p3[0], 4*p3[1])

elts  = [(a, b) for a in range(4) for b in range(4)]
units = [x for x in elts if Nrm(x) % 2 == 1]      # 2 inert => unit iff norm odd
R['|O/(4)|, |units|'] = (len(elts), len(units))

F  = {x: red(mul(phi, x), 4) for x in units}
Fi = {x: red(mul((-1, 1), x), 4) for x in units}  # phi^{-1} = phi - 1
C  = {x: red((-x[0], -x[1]), 4) for x in units}
T  = {x: next(y for y in units if red(mul(x, y), 4) == one) for x in units}

seen, orbs = set(), []
for x in units:
    if x in seen: continue
    o, y = [], x
    while y not in seen:
        seen.add(y); o.append(y); y = F[y]
    orbs.append(o)
R['F-orbit sizes'] = [len(o) for o in orbs]

k, eps = {}, {}
x = one
for kk in range(6): k[x], eps[x] = kk, 1;  x = F[x]
x = C[one]
for kk in range(6): k[x], eps[x] = kk, -1; x = F[x]

G     = {x: (C[T[x]] if k[x] % 2 else T[x]) for x in units}     # G = C'^{k mod 2} T
sigma = {x: red((x[0]+x[1], -x[1]), 4) for x in units}          # true Galois: phi -> 1-phi

idm = {x: x for x in units}
def comp(f, g): return {x: f[g[x]] for x in units}
F6 = comp(comp(comp(comp(comp(F, F), F), F), F), F)
R['identities'] = {
 'F^6 = id':        F6 == idm,
 'C^2 = id':        comp(C, C) == idm,
 'T^2 = id':        comp(T, T) == idm,
 '[C,F] = 0':       comp(C, F) == comp(F, C),
 '[C,T] = 0':       comp(C, T) == comp(T, C),
 'T F T = F^-1':    comp(comp(T, F), T) == Fi,
 'G = Galois sigma':G == sigma,
 'G^2 = id':        comp(G, G) == idm,
 'G F G = C*F^-1':  comp(comp(G, F), G) == comp(C, Fi),
}

imgs = {}
for x in units: imgs.setdefault(red(x, 2), []).append(x)
R['mod2 fiber sizes'] = {str(kk): len(v) for kk, v in imgs.items()}
R['mod2: C becomes id'] = all(red(C[x], 2) == red(x, 2) for x in units)
ker = sorted(imgs[(1, 0)])
R['mod2 kernel of 1'] = ker
R['kernel = principal units 1+2O'] = set(ker) == {(1,0),(3,0),(1,2),(3,2)}
R['kernel mixes both eps (d lost)']  = len({eps[x] for x in ker}) == 2
R['kernel mixes both k-parity (sheet lost)'] = len({k[x] % 2 for x in ker}) == 2

Luc = [2, 1]
for i in range(2, 13): Luc.append(Luc[-1] + Luc[-2])
tower = []
for n in range(1, 6):
    m  = pw(phi, 2*n)
    Nm = Nrm((m[0]-1, m[1])); Np = Nrm((m[0]+1, m[1]))
    tower.append((n, abs(Nm), Np, abs(2-Luc[2*n]), 2+Luc[2*n]))
R['towers (n, |N(phi^2n-1)|, N(phi^2n+1), |2-L_2n|, 2+L_2n)'] = tower

# ---------- 2. Benzyl 6+1: zero mode, central weight, mirror ----------
A = np.zeros((7, 7))
for i in range(6):
    j = (i+1) % 6; A[i, j] = A[j, i] = 1
A[0, 6] = A[6, 0] = 1
w, V = np.linalg.eigh(A)
i0 = int(np.argmin(abs(w))); v = V[:, i0]; v /= np.linalg.norm(v)
R['benzyl nullity'] = int(np.sum(abs(w) < 1e-10))
R['benzyl zero mode (scaled to v1=1)'] = np.round(v / v[1], 6).tolist()
R['benzyl central weight v6^2'] = round(float(v[6]**2), 6)
def perm(p):
    M = np.zeros((7, 7))
    for i, j in enumerate(p): M[j, i] = 1
    return M
Mv  = perm([0,5,4,3,2,1,6])   # axis mirror: fix 0,3,6; swap 1<->5, 2<->4
M15 = perm([0,5,2,3,4,1,6])   # bare transposition (1 5)
R['||[A, M_axis]||']  = round(float(np.linalg.norm(A@Mv  - Mv@A)), 10)
R['||[A, M_(15)]||']  = round(float(np.linalg.norm(A@M15 - M15@A)), 10)
R['M_(15) fixes zero mode (norm diff)'] = round(float(np.linalg.norm(M15@v - v)), 10)
R['M_axis zero mode parity (norm diff)'] = round(float(np.linalg.norm(Mv@v - v)), 10)

# ---------- 3. Heat kernel / spectral dimension of the ring limit ----------
Nc  = 4000
kk  = np.arange(Nc)
lam = 4*np.sin(np.pi*kk/Nc)**2
ts  = np.geomspace(20, 2000, 25)
P   = np.array([np.mean(np.exp(-t*lam)) for t in ts])
s1  = np.polyfit(np.log(ts), np.log(P),    1)[0]
s4  = np.polyfit(np.log(ts), np.log(P**4), 1)[0]
s2s = np.polyfit(np.log(ts), np.log(2*P),  1)[0]
R['d_s ring (N=4000)']        = round(-2*s1, 4)
R['d_s Cartesian ring^4']     = round(-2*s4, 4)
R['d_s ring x finite 2-sheet']= round(-2*s2s, 4)

# ---------- 4. Antiunitary reverser on the 12-register ----------
R['Theta = T*conj'] = ('F real permutation => Theta F Theta^-1 = T F T = F^-1; '
                       'Theta^2 = T^2 = +1 (no Kramers); antiunitary exists formally, '
                       'physical spin/field content absent')

# ---------- 5. Toy same-free pair: spectral blindness vs port readout ----------
def adj(n, edges):
    M = np.zeros((n, n))
    for a, b in edges: M[a, b] = M[b, a] = 1
    return M
Ks = adj(5, [(0,1),(0,2),(0,3),(0,4)])          # star K_{1,4}
Kc = adj(5, [(0,1),(1,2),(2,3),(3,0)])          # C4 + isolated vertex
R['toy spectra equal'] = bool(np.allclose(np.sort(np.linalg.eigvalsh(Ks)),
                                          np.sort(np.linalg.eigvalsh(Kc))))
R['toy spectra'] = np.round(np.sort(np.linalg.eigvalsh(Ks)), 6).tolist()
mom = lambda K, p, kk: float(np.linalg.matrix_power(K, kk)[p, p])
R['toy Tr K^2 (equal)']  = (float(np.trace(Ks@Ks)), float(np.trace(Kc@Kc)))
R['toy port <p|K^2|p>']  = (mom(Ks,0,2), mom(Kc,0,2))
R['toy port <p|K^4|p>']  = (mom(Ks,0,4), mom(Kc,0,4))

pprint.pprint(R, width=110, sort_dicts=False)
