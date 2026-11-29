"""Independent exact algebra, protocol checks and source concordance for R151."""
from fractions import Fraction as Q
from itertools import combinations, product
import importlib.util
import json
from pathlib import Path

import numpy as np
import sympy as sp

HERE=Path(__file__).resolve().parent


def jet(b,kappa,H,rho,kinetic,degree=8):
    # Evolve log-derivatives and quadratic field variables; m=1. Each RHS is polynomial.
    # Coefficients are ordinary Taylor coefficients. V=phi^2, K=velocity^2, D=phi*velocity.
    initial={'u':H,'w':H,'s':1/Q(b),'V':0 if kinetic else 2*rho,
             'K':2*rho if kinetic else 0,'D':0,'q':0}
    x={k:[Q(v)] for k,v in initial.items()}
    residuals=[]
    for n in range(degree+1):
        def mul(a,b):
            return sum(x[a][i]*x[b][n-i] for i in range(n+1))
        u2,w2,uw=mul('u','u'),mul('w','w'),mul('u','w')
        p=(x['K'][n]-x['V'][n])/2
        s=x['s'][n]
        du=-(kappa*p+3*u2+s)/2
        residuals.append(u2+2*uw-s-kappa*(x['K'][n]+x['V'][n])/2)
        if n==degree:break
        rhs={'u':du,'w':du+2*u2-uw-w2+2*s,'s':-2*mul('w','s'),
             'V':2*x['D'][n],'K':-4*mul('u','K')-2*mul('w','K')-2*x['D'][n],
             'D':x['K'][n]-2*mul('u','D')-mul('w','D')-x['V'][n],
             'q':x['u'][n]-x['w'][n]}
        for k,v in rhs.items():x[k].append(v/(n+1))
    return x,residuals


def geometry():
    jets=[]
    for b,rho in [(1,Q(2)),(4,Q(2)),(4,Q(11,4))]:
        a,ra=jet(b,1,1,rho,True)
        z,rz=jet(b,1,1,rho,False)
        dq=[i-j for i,j in zip(a['q'],z['q'])]
        dc=[-(i-j)/3 for i,j in zip(a['s'],z['s'])]
        assert dq[4]==-2*rho/(3*b) and 2*dc[2]==-2*rho/(3*b)
        if b==1:
            assert dq[4:7]==[Q(-4,3),Q(49,10),Q(-2209,180)]
            assert dq[7:]==[Q(17849,630),Q(-47701,720)]
        if 3-Q(1,b)==rho:assert all(v==0 for v in ra+rz)
        else:assert ra[0]==rz[0]==Q(3,4)
        jets.append({'b':b,'rho':str(rho),'constraint0':str(ra[0]),
                     'on_constraint':all(v==0 for v in ra+rz),
                     'delta_log_shape_coefficients':list(map(str,dq)),
                     'delta_C_coefficients':list(map(str,dc))})
    x,y,z=sp.symbols('x y z',real=True)
    r=sp.Matrix([x+y,x+z,y+z]); R=sum(r)
    sigma=sp.expand((R**2-r.dot(r))/2)
    assert sigma==x*x+y*y+z*z+3*(x*y+x*z+y*z)
    ratio=sp.Rational(3,10)*(1+2*r.dot(r)/R**2)
    a,b=sp.symbols('a b',real=True)
    diag=sp.factor(ratio.subs({x:-a*b,y:-a*a,z:-b*b}))
    return {'jets':jets,'sectional_cone':str(sigma),'diagonal_ansatz':str(diag),
            'diag_minus_half':str(sp.factor(diag-sp.Rational(1,2))),
            'nine_tenths_minus_diag':str(sp.factor(sp.Rational(9,10)-diag))}


def operators():
    shift=np.roll(np.eye(6),1,axis=0)
    T=np.kron(np.eye(2),np.eye(6)[(-np.arange(6))%6])
    F=np.kron(np.eye(2),shift)
    X=np.array([[0,1],[1,0]])
    Y=np.array([[0,-1j],[1j,0]])
    C=np.kron(X,np.eye(6))
    fourier=np.exp(2j*np.pi*np.outer(np.arange(6),np.arange(6))/6)/np.sqrt(6)
    # All Hermitian blocks in a fixed F-eigenspace: real dimension four.
    paulis=[np.eye(2),X,Y,np.diag([1,-1])]
    all_ops=[]
    odd=[]
    for v in fourier:
        P=np.outer(v,v.conj())
        for j,pauli in enumerate(paulis):
            op=np.kron(pauli,P)
            assert np.allclose(op@F,F@op)
            sign=-1 if j==2 else 1
            assert np.allclose(T@op.conj()@T,sign*op)
            all_ops.append(op)
            if sign<0:
                assert np.allclose(C@op@C,-op)
                odd.append(op)
    assert np.linalg.matrix_rank(np.reshape(all_ops,(24,-1)))==24
    # A real combination of these six odd Hermitians is entrywise real iff its imaginary part vanishes.
    dim_real=6-np.linalg.matrix_rank(np.reshape(np.imag(odd),(6,-1)))
    assert dim_real==2
    h6=np.block([[np.zeros((3,3)),np.roll(np.eye(3),1,axis=0)],[np.eye(3),np.zeros((3,3))]])
    H=2*np.eye(6)-h6-h6.T
    patterns=[[1]*6,[-1]*3+[1]*3,[1,-1]*3]
    readings=[Q(int(np.array(v)@H@v),6) for v in patterns]
    assert readings==[0,4,Q(8,3)]
    return {'all_Hermitian':24,'theta_odd_Hermitian':len(odd),'real_symmetric_theta_odd':int(dim_real),
            'C_odd_among_theta_odd':6,'H6_readings':list(map(str,readings))}


def ranks():
    bridge=HERE.parent/'PR222_PR223_BRIDGE_20261128'/'check.py'
    spec=importlib.util.spec_from_file_location('observable_bridge',bridge)
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    _,L,W=mod.one_particle(3)
    cache=mod.read(mod.H6/'register_bridge.json')
    archive=sp.zeros(12,24)
    for i,j,x in cache['exact_matrices']['W_full']['entries']:
        assert x=='sqrt(2)/2'
        archive[i,j]=1
    assert archive==W
    charge=sp.diag(*(s['q'] for s in cache['charges_on_full_basis']))
    out=[W.rank(), W.col_join(W*L).rank(),W.col_join(W*charge).rank()]
    assert out==[12,20,24]
    return {'rank_W_WWL_WWcharge':out,'kernel_intersection_with_Linv_kernel':24-out[1]}


def clocks():
    def norm(a,b): return a*a+a*b-b*b
    a,b=1,0
    tower=[]
    for n in range(1,7):
        a,b=a+b,a+2*b
        tower.append([abs(norm(a-1,b)),abs(norm(a+1,b))])
    assert tower==[[1,5],[5,9],[16,20],[45,49],[121,125],[320,324]]
    def autonomous(f,reader):
        return all(reader(f[i])==reader(f[j]) for i,j in combinations(range(len(f)),2) if reader(i)==reader(j))
    f=[(i+1)%18 for i in range(18)]
    q=lambda x:x%6
    h=[1,0]+list(range(2,18))
    g=[h[f[h[i]]] for i in range(18)]
    assert not autonomous(g,q) and autonomous(g,lambda i:q(h[i]))
    repaired=f.copy()
    repaired[0],repaired[17]=repaired[17],repaired[0]
    word=[];i=1
    for _ in range(17):
        word.append(q(i));i=repaired[i]
    assert i==1 and all(word[k:]+word[:k]!=word for k in range(1,17))
    # Separate phase, comparator and action wires. Compare two intervention values on an unused memory bit.
    def product_step(state):
        phase,c3,c5,memory=state
        return repaired[phase],(c3+1)%3,(c5+1)%5,memory
    # On the moving 17-cycle the joint period is 255. Comparator and policy access different wires.
    start=(1,0,0,0)
    state=start
    for tick in range(1,256):
        state=product_step(state)
        if state==start:break
    assert tick==255
    policy=lambda s:int(s[1]==0 and s[2]==0)
    for phase,c3,c5 in product(range(1,18),range(3),range(5)):
        assert policy(product_step((phase,c3,c5,0)))==policy(product_step((phase,c3,c5,1)))
    # Autonomous clock and consequential bit coexist when the outputs are separate.
    grid=list(product(range(6),range(2),range(2)))
    def separate(s):
        c,m,a=s
        return ((c+1)%6,m,a^m)
    assert len({separate(s) for s in grid})==len(grid)
    assert separate((0,0,0))[0]==separate((0,1,0))[0]
    assert separate((0,0,0))[2]!=separate((0,1,0))[2]
    return {'factor_orders_minus_plus':tower,'phase_period_on_17':len(word),'product_17_3_5_orbit':tick,'separate_outputs_TV_action':1,
            'fixed_and_transported_detector':[False,True],
            'same_reading_next_phase_implies_failure_of_autonomy':True}


def path_measures():
    # Explicit reverse protocol: inverse permutation on the same ring, uniform reverse start.
    # Forward experiment prepares starts 0 or 1. Align two-event histories by reversal.
    forward={(i,(i+1)%3):Q(1,2) for i in (0,1)}
    backward={(i,(i-1)%3):Q(1,3) for i in range(3)}
    aligned={path[::-1]:mass for path,mass in backward.items()}
    assert sum(aligned.values())==sum(forward.values())==1
    integral=sum(aligned[p] for p in forward)
    assert integral==Q(2,3)
    P=[Q(1,2),Q(3,10),Q(1,5),0]
    Qrev=[Q(2,5),Q(3,10),Q(1,10),Q(1,5)]
    assert sum(v for p,v in zip(P,Qrev) if p)==Q(4,5)
    return {'three_cycle_mean_exp_minus_A':str(integral),'three_cycle_KL':'log(3/2)',
            'supplied_four_paths_integral':'4/5','supplied_reverse_mass_outside':'1/5'}


def sources():
    short=(HERE/'INPUT.txt').read_bytes()
    full=(HERE/'FULL_INPUT.txt').read_bytes()
    starts=[full.index(short),full.rindex(short)]
    assert starts==[81812,203048] and len(full)==starts[-1]+len(short)
    assert full[starts[0]+len(short):starts[1]]==b' '
    return {'exact_repetitions':2,'zero_based_byte_offsets':starts,'short_bytes':len(short),
            'full_bytes':len(full),'short_LF_lines':short.count(b'\n')+1,'full_LF_lines':full.count(b'\n')+1}


if __name__=='__main__':
    print(json.dumps({'source_identity':sources(),'geometry':geometry(),'register':operators(),
                      'path_laws':path_measures(),'named_register':ranks(),'finite_duration':clocks()},indent=2))
