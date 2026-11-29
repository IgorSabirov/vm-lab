"""Check the claims on clocks, direction and product of readings against PR 225."""
import hashlib
import json
from math import acosh, log, sqrt
from pathlib import Path
import re
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
PACKAGE = HERE.parent/"PR222_PR223_BRIDGE_20261128"/"sol_spectrum"
sys.path.insert(0, str(PACKAGE))
from geometry import ricci


def source_map():
    data = (PACKAGE/'NEIGHBOR_INPUT.txt').read_bytes()
    assert hashlib.sha256(data).hexdigest() == 'cb66f4c6096f3287e0572277ed233a86f83a33891824191e4f070501c7bbf0c3'
    lines = data.decode().splitlines()
    assert lines[0] == 'Грок' and lines[89].startswith('Жпт')
    doc = (HERE/'ARGUMENTS.md').read_text()
    references = re.findall(r'NEIGHBOR_INPUT\.txt#L(\d+)(?:-L(\d+))?', doc)
    covered = set()
    for start, end in references:
        covered.update(range(int(start), int(end or start)+1))
    required = {n for n in range(1, 89) if lines[n-1].strip()}
    assert required <= covered
    return {'range':[1,88], 'nonblank_lines':len(required), 'nonblank_lines_mapped':len(required & covered)}


def geometry_checks():
    u,v,z,b = sp.symbols('u v z b', real=True, positive=True)
    g = sp.diag(sp.exp(-2*z),sp.exp(2*z),b)
    R = ricci(g,[u,v,z])
    assert R == sp.diag(0,0,-2)
    scalar = sp.simplify(sp.trace(g.inv()*R))
    mirror = sp.Matrix([[0,1,0],[1,0,0],[0,0,-1]])
    assert mirror.det() == 1 and mirror.T*g.subs(z,-z)*mirror == g
    assert 4*g.diff(b) + 2*R == sp.zeros(3)
    assert ricci(g[:2,:2],[u,v]) == sp.zeros(2)
    shap = sp.simplify(g[:2,:2].inv()*g[:2,:2].diff(z)/(2*sp.sqrt(b)))
    # In 3D the sectional curvatures in a Ricci eigenframe follow from Ricci and scalar.
    eigen = (g.inv()*R).diagonal()
    sectional = [sp.simplify(eigen[i]+eigen[j]-scalar/2) for i,j in [(0,1),(0,2),(1,2)]]
    assert sp.simplify(sectional[0]+shap.det()) == 0
    density = sp.simplify(scalar*sp.sqrt(g.det()))
    assert sp.simplify(4*density.diff(b)-4/b**sp.Rational(3,2)) == 0
    return {'Ricci_covariant':[int(x) for x in R.diagonal()], 'R':str(scalar),
            'fiber_intrinsic_R':0, 'shape_eigenvalues':list(map(str,shap.diagonal())),
            'ambient_sectional_uv_uz_vz':list(map(str,sectional)),
            'R_volume_density':str(density),'mirror_det':int(mirror.det())}


def readings():
    periods = acosh(1.5)
    expected = -periods**2/3
    originals = {'RESULTS.json':'e0e0ae0c8a9b7dae052b80ff21da84c599c358bb4333b817111bb8b4e85b6762',
                 'LOCAL.json':'226e4b47bae332ecdeec5e4b415021c772f2fdf6984fefbb0378b8a375048640'}
    for name, expected_hash in originals.items():
        assert hashlib.sha256((PACKAGE/name).read_bytes()).hexdigest() == expected_hash
    global_data = json.loads((PACKAGE/'RESULTS.json').read_text())['metrics']
    local_data = {r['b']:r for r in json.loads((PACKAGE/'LOCAL.json').read_text())}
    matrix = sp.Matrix([[2,1],[1,1]])
    controls = []
    for n in (1,2,3):
        controls.append({'degree':n,'torsion_order':int(abs((matrix**n-sp.eye(2)).det())),
                         'product_prediction':n*n*expected})
    rows = []
    for row in global_data:
        b = row['b']
        length = periods*sqrt(b)
        global_slope = row['fit']['A2_over_A0']
        local_slope = local_data[b]['fits']['marked']['A2_over_A0']
        # Additional cross-check using the labelled first base mode (not necessarily the gap).
        base_lambda = next(item[0] for item in row['first_positive_levels'] if item[2] == 0)
        base_length = 2*float(sp.pi)/sqrt(base_lambda)
        assert abs(length-base_length) < 1e-12
        pair = [global_slope*length**2, local_slope*length**2]
        assert all(abs(p/expected-1) < 3e-5 for p in pair)
        rows.append({'b':b, 'L_section':length, 'L_from_base_mode':base_length,
                     'global_product':pair[0], 'local_product':pair[1],
                     'b_from_heat_global':-1/(3*global_slope),'b_from_heat_local':-1/(3*local_slope)})
    return {'T':periods,'exact_product':expected,'fixed_degree_one':rows,'cover_controls':controls}


def register_checks():
    step = sp.zeros(6)
    for j in range(6):
        step[(j+1)%6,j] = 1
    H = 2*sp.eye(6)-step-step.T
    J = (step-step.T)/(2*sp.I)
    assert H == 2*sp.eye(6)-step.T-step and step**6 == sp.eye(6)
    omega = (1+sp.I*sp.sqrt(3))/2
    state = sp.Matrix([sp.expand_complex(omega**(-j)).simplify()/sp.sqrt(6) for j in range(6)])
    pure_alt = sp.Matrix([(-1)**j for j in range(6)])/sp.sqrt(6)
    def mean(operator, vector):
        return sp.simplify((vector.H*operator*vector)[0])
    assert mean(H,state) == 1 and mean(J,state) == sp.sqrt(3)/2
    assert mean(-J,state) == -sp.sqrt(3)/2 and mean(H,pure_alt) == 4
    assert mean(H,sp.ones(6,1)/sp.sqrt(6)) == 0 and H.trace()/6 == 2
    return {'forward_energy':1,'inverse_energy':1,'current_forward':str(mean(J,state)),
            'current_inverse':str(mean(-J,state)),'alternating_pure_energy':4,
            'uniform_pure_energy':0,'maximally_mixed_energy':2}


def internal_clock():
    # A reversible counter can register two laps. Its initialization is an input.
    states = {(phase, lap) for phase in range(6) for lap in range(3)}
    def tick(phase, lap):
        return ((phase+1)%6, (lap+int(phase==5))%3)
    def untick(phase, lap):
        return ((phase-1)%6, (lap-int(phase==0))%3)
    assert all(untick(*tick(*state)) == state for state in states)
    reading = (0,0)
    history = []
    for i in range(19):
        if i%6 == 0:
            history.append(list(reading))
        reading = tick(*reading)
    assert history == [[0,0],[0,1],[0,2],[0,0]]
    return {'readings_at_0_6_12_18':history, 'invertible_on_states':len(states)}


def time_checks():
    t,H,Y,dp,kappa,b,T = sp.symbols('t H Y delta_p kappa b T', positive=True)
    c = 1+H*t+Y*t*t/2
    radius = -2/(b*c**2)
    length = T*sp.sqrt(b)*c
    def delta_second(expr):
        acceleration = expr.diff(t,2).subs(t,0)
        return sp.simplify(acceleration.subs(Y,Y-kappa*dp/2)-acceleration)
    assert sp.simplify(radius*length**2/6+T**2/3) == 0
    assert sp.simplify(delta_second(radius) - kappa*dp*radius.subs(t,0)) == 0
    # Reversing t preserves intervals. The two laws are given on already paired histories.
    x, t1, t2 = sp.symbols('x t1 t2', real=True)
    q = x*x-(t2-t1)**2
    assert sp.simplify(q.subs({t1:-t1,t2:-t2}, simultaneous=True)-q) == 0
    f = (0.75,0.25)
    reverse_paired = (0.5,0.5)
    log_ratios = [log(p/r) for p,r in zip(f,reverse_paired)]
    assert log_ratios[0] > 0 > log_ratios[1]
    return {'delta_R_second_same_proper_time':str(delta_second(radius)),
            'delta_R_at_fixed_base_length':0,'R_over_6_times_L2_any_c':str(sp.simplify(radius*length**2/6)),
            'sample_paired_log_ratios':log_ratios,'sample_forward_mean':sum(p*a for p,a in zip(f,log_ratios))}


if __name__ == '__main__':
    print(json.dumps({'source':source_map(),'geometry':geometry_checks(),'readings':readings(),
                      'internal_clock':internal_clock(),'oriented_register':register_checks(),'time_and_records':time_checks()},
                     indent=2,ensure_ascii=False,allow_nan=False))
