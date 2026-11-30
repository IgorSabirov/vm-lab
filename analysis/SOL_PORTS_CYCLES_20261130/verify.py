"""Independent analytical controls. Run at any location with numpy, scipy and mpmath."""
import json
from math import acosh, asinh, ceil, cosh, floor, log, pi, sin, sinh, sqrt
from pathlib import Path
import runpy

import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh_tridiagonal
from scipy.special import ellipkm1

HERE = Path(__file__).resolve().parent
ELL = 2 * log((1 + sqrt(5)) / 2)
NU = 8 * pi**2 / sqrt(5)


def bounds(r):
    if r <= 0:
        return 0, 0
    overlap = max(0, ceil(r - .25) + ceil(r + 1.25) - 1)
    full = max(0, floor(r - 1.25) - ceil(-r - .25) + 1)
    return overlap, full


def transit(energy, b=1):
    a = energy**2 / NU
    assert a > 1
    return 2 * sqrt(b * a / (a + 1)) * ellipkm1(2 / (a + 1))


def sol():
    rows = []
    for r in [0, .001, .25, .75, 1.25, 1.75, 8.25, 8.250001]:
        full = sum(-r <= n+.25 and n+1.25 <= r for n in range(-16,16))
        overlap = sum(min(r,n+1.25) > max(-r,n+.25) for n in range(-16,16))
        assert bounds(r) == (overlap, full)
    for energy in [6.630, 20, 50, 100, 200, 400, 1000, 5000]:
        a = energy**2 / NU
        ws = .5 * acosh(a)
        scale = sqrt((a-1)/2)
        # sinh(w) = scale sin(theta) regularizes both simple roots.
        weight = lambda th: sqrt(a/2) / sqrt(1+(scale*sin(th))**2)
        t = transit(energy)
        assert abs(t - 2*quad(weight,0,pi/2)[0]) < 2e-10
        n0 = max(-ws,-.75*ELL)
        n1 = min(ws,.25*ELL)
        angles = [float(np.arcsin(np.clip(sinh(v)/scale,-1,1))) for v in (n0,n1)]
        cell = quad(weight,*angles)[0]
        rows.append(dict(E=energy,w_star=ws,one_way=t,period=2*t,central=cell,
                         span=2*ws/ELL,overlap=bounds(ws/ELL)[0],full=bounds(ws/ELL)[1],
                         excess=t-2*ws,asymptotic=2*log(energy)+log(8/NU)))
    coeff = NU/4 * (sinh(.5*ELL)+sinh(1.5*ELL))
    assert abs(coeff - pi*pi*sqrt(5)) < 1e-12 and bounds(rows[0]['w_star']/ELL)==(2,0)
    assert abs(rows[-1]['excess']-2*log(2)) < 1e-7
    assert abs(transit(50,4)/transit(50)-2) < 1e-14
    def action(e):
        w = .5*acosh(e*e/NU)
        return 4*quad(lambda x:sqrt(max(0,e*e-NU*cosh(2*x))),0,w)[0]
    derivative = (action(50.0001)-action(49.9999))/.0002
    assert abs(derivative-2*transit(50)) < 2e-7
    return dict(ell=ELL,nu=NU,central_Eminus2=coeff,action_derivative_at_50=derivative,rows=rows)


def coherence(points):
    # Dirichlet endpoints approximate the whole unfolded orbit. Mesh vectors have unit l2 norm.
    half = 3.75
    h = 2*half/(points+1)
    x = np.linspace(-half+h, half-h, points)
    values, states = eigh_tridiagonal(2/h**2+NU*np.cosh(2*x),np.full(points-1,-1/h**2),
                                      select='i',select_range=(0,1))
    for j in range(2):
        if states[np.argmax(abs(states[:,j])* (x>=0)),j]<0:
            states[:,j] *= -1
    shifted = np.column_stack([np.interp(x+ELL,x,v,left=0,right=0) for v in states.T])
    T = states.T @ shifted
    gap = sqrt(values[1])-sqrt(values[0])
    coeff = np.array([1,-1j])/sqrt(2)
    c0 = np.ones(2) @ T @ np.ones(2) / 2
    c1 = coeff.conj() @ T @ coeff
    assert abs(c1.imag) > .10 and abs(c0-c1) > .10
    return dict(points=points,eigenvalues=values.tolist(),quarter_beat=pi/(2*gap),
                initial=[float(c0),0],quarter=[float(c1.real),float(c1.imag)],
                energy_probabilities=[.5,.5],T_in_eigenbasis=T.tolist())


def boundary():
    D=np.diag([1.,1.,1.,-1.,-1.,-1.])
    W=np.eye(6)[[0,2,1]]+np.eye(6)[[3,4,5]]
    W/=sqrt(2)
    P=W.T@W
    L=(np.eye(6)-P)@D@P
    K=D@W.T
    for a,b in [(L.T@L,P),(P@D@P,0),(W@K,0),(K.T@K,np.eye(3)),(W@D@K,np.eye(3))]:
        assert np.allclose(a,b)
    v=W[0]; z=.3+.7j; m=z/(1-z*z)
    assert abs(v@np.linalg.solve(D-z*np.eye(6),v)-m)<1e-13
    alpha=1.25
    actual=np.linalg.eigvalsh(D+alpha*np.outer(v,v))
    assert np.allclose(actual, sorted([-1,-1,1,1,(alpha-sqrt(alpha**2+4))/2,(alpha+sqrt(alpha**2+4))/2]))
    assert abs(np.linalg.det(D+alpha*np.outer(v,v)-z*np.eye(6))/np.linalg.det(D-z*np.eye(6))-(1+alpha*m))<1e-13
    data=runpy.run_path(str(HERE.parent/'ADD_NEIGHBOR_SYNTHESIS_20261117'/'verify.py'))
    ports=[]
    for value in [0,12]:
        state=data['named']((value,))
        mirror=lambda s:data['interact'](data['r2'](s),(1,-1))
        assert data['equal'](state,mirror(mirror(state)))
        ports.append(data['word'](mirror(state)))
    assert ports==[(0,),(1,2)]
    graphs=[]
    for flux in [0,.7,pi]:
        g=np.zeros((7,7),complex)
        for i in range(6):
            g[i,(i+1)%6]=np.exp(1j*flux) if i==5 else 1
        g[0,6]=1
        vals, vec=np.linalg.eigh(g+g.conj().T)
        weight=abs(vec[-1,3])**2
        assert abs(vals[3])<1e-12 and abs(weight-(2+2*np.cos(flux))/(5+2*np.cos(flux)))<1e-12
        graphs.append([flux,weight])
    return dict(m=[m.real,m.imag],spectral_weights=[.5,.5],alpha=alpha,perturbed=actual.tolist(),
                image_of_named_0_and_12=ports,leaf_weights=graphs)


def words():
    matrices=[]
    ports=[]
    z=.3+.7j
    S=np.roll(np.eye(6),1,axis=0)
    for word in ['010111','011011']:
        P=np.diag([int(x) for x in word]); B=P@(S-np.eye(6))@P
        K=B@B.T
        traces=[round(np.trace(np.linalg.matrix_power(K,n))) for n in (1,2,3)]
        avg=sum(np.roll(K,(i,i),(0,1)) for i in range(6))/6
        assert np.allclose(avg, np.eye(6)-(S+S.T)/3)
        vals,vec=np.linalg.eigh(K)
        weights=vec[1,:]**2
        m=np.linalg.inv(K-z*np.eye(6))[1,1]
        matrices.append(dict(word=word,traces=traces,det=round(np.linalg.det(np.eye(6)+K)),
                             port_index=1,visible=[[float(v),float(w)] for v,w in zip(vals,weights) if w>1e-9],
                             port_m=[m.real,m.imag]))
        ports.append(m)
    assert [x['traces'] for x in matrices]==[[6,14,39],[6,14,36]]
    assert abs(ports[0]-ports[1])>.01
    return matrices


def control():
    # Controlled-X with register as control. An event bit y is prepared in 0.
    U=np.eye(4)[[0,1,3,2]]; I=np.eye(4)
    assert np.allclose(U@U,I)
    outputs=[int(np.argmax(U@I[:,j]))%2 for j in [0,2]]
    assert outputs==[0,1]
    mp.mp.dps=32
    roots=[]
    for n,guess in enumerate([14.5,20.6,25.5,29.7,33.6],1):
        t=mp.findroot(lambda v:mp.siegeltheta(v)-(n-1.5)*mp.pi,guess)
        true=mp.im(mp.zetazero(n))
        roots.append([n,float(t),float(true),float(t-true)])
    return dict(allowed_output_for_prepared_register=outputs,unitary_period_steps=2,
                smooth_phase_reference=roots,zetazeros_to_1000=int(mp.nzeros(1000)),
                axial_positive_to_1000=floor(1000*ELL/(2*pi)))


def algebra():
    from fractions import Fraction
    D=np.diag([-2.,1.,3.])
    xi=np.array([1.,1.,0.])
    eta=np.array([0.,1.,1.])
    Q=np.eye(3)-np.outer(xi,eta)
    z=0.3+0.7j
    resolvent=np.linalg.inv(D-z*np.eye(3))
    mixed=eta@resolvent@xi
    assert np.allclose(Q@Q,Q) and not np.allclose(Q,Q.T)
    assert abs(np.linalg.det(D@Q-z*np.eye(3))+z*np.linalg.det(D-z*np.eye(3))*mixed)<1e-12
    # Real smearing: compare thermal integral with its closed form.
    shear=[]
    for x in (0., .7, 2.):
        val=quad(lambda t:t*np.cos(t*x)/sinh(pi*t),0,30)[0]
        assert abs(val-1/(4*cosh(x/2)**2))<1e-12
        shear.append(val)
    for rank in (1,3,6):
        q=.65
        schmidt=np.diag([q**n for n in range(rank)])
        assert np.linalg.matrix_rank(schmidt)==rank
    qe=Fraction(257,302)
    entropy=qe/(2*(1-qe))-Fraction(1,2)
    assert entropy==Fraction(106,45)
    # Smooth shifted functions: compact quotient sum equals the real-line autocorrelation.
    f=lambda w:np.exp(-w*w/2+1j*.35*w)
    overlap=sum(quad(lambda u:float((np.conj(f(u+n*ELL))*f(u+(n+1)*ELL)).real),0,ELL)[0]
                for n in range(-15,16))
    exact=sqrt(pi)*np.exp(-ELL**2/4)*np.cos(.35*ELL)
    assert abs(overlap-exact)<1e-12
    return dict(mixed_secular_residual=float(abs(np.linalg.det(D@Q-z*np.eye(3))+z*np.linalg.det(D-z*np.eye(3))*mixed)),
                shear_integral=shear, entropy_coefficient=str(entropy), quotient_overlap_real=overlap)


def word_classes():
    from functools import cache
    from math import comb
    n=24
    fibonacci=[0,1]
    for _ in range(2*n):
        fibonacci.append(fibonacci[-1]+fibonacci[-2])
    @cache
    def products(k,runs):
        if not runs:
            return {1} if not k else set()
        return {fibonacci[2*length+1]*value for length in range(1,k-runs+2)
                for value in products(k-length,runs-1)}
    groups=ambiguous=weight=0
    for k in range(1,n):
        for c in range(1,min(k,n-k)+1):
            groups+=1
            if len(products(k,c))>1:
                ambiguous+=1
                weight+=n*comb(k-1,c-1)*comb(n-k-1,c-1)//c
    assert (groups,ambiguous,weight)==(144,100,16247965)
    def smooth(t,cubic):
        det=1+6*t+11*t**2+cubic*t**3+t**4
        derivative=6+22*t+3*cubic*t**2+4*t**3
        return 6-t*derivative/det
    assert abs(smooth(1,7)-smooth(1,6)+1/26)<1e-13
    cross=(3+sqrt(21))/2
    assert abs(smooth(cross,7)-smooth(cross,6))<1e-13
    return dict(length=n,classes=groups,ambiguous_classes=ambiguous,
                ambiguous_labelled_words=weight,total_mixed_words=2**n-2,smooth_cross=cross)


def orbit_bridge():
    rules=runpy.run_path(str(HERE.parent/'ADD_NEIGHBOR_SYNTHESIS_20261117'/'verify.py'))
    eps=(1,-1)
    f=lambda s:rules['forward'](s,eps)
    t=lambda s:rules['interact'](rules['r2'](s),eps)
    A=np.array([[2,1],[1,1]])
    B=np.array([[-1,1],[0,1]])
    Ainv=np.array([[1,-1],[-1,2]])
    assert np.array_equal(B@B,np.eye(2)) and np.array_equal(B@A@B,Ainv)
    x=rules['named']((12,))
    k=np.array([1,0])
    for n in range(12):
        assert rules['word'](x)==(12,)+(0,)*n
        y=t(x)
        assert all(value & 12 == 0 for value in rules['word'](y))
        assert rules['equal'](f(t(f(x))),y)
        assert rules['equal'](t(y),x)
        assert np.array_equal(A@B@A@k,B@k)
        x=f(x)
        k=A@k
    return dict(seed=[12],eps=list(eps),A=A.tolist(),B=B.tolist(),forward_named_lengths=list(range(1,13)),
                tested_steps=12,proof="unbounded forward lengths, invertibility, disjoint channel sectors")


def main():
    mesh=[coherence(n) for n in (600,1200,2400)]
    assert abs(mesh[-1]['quarter'][1]-mesh[-2]['quarter'][1]) < 4e-5
    return dict(word_classes=word_classes(),orbit_bridge=orbit_bridge(),algebra=algebra(),sol=sol(),coherence=mesh,boundary=boundary(),words=words(),control=control())


if __name__=='__main__':
    print(json.dumps(main(),ensure_ascii=False,indent=2))
