"""Two Einstein–Klein–Gordon preparations, proper-time jets and slice spectra."""
import json
import sys
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
SOL = HERE.parent / 'PR222_PR223_BRIDGE_20261128' / 'sol_spectrum'
sys.path.insert(0, str(SOL))
import spectrum


def jets():
    u, w, s, p, pd, pdd, k, h, b = sp.symbols('u w s p pd pdd k h b', real=True)
    B = u - w
    theta = 2*u + w
    du = -(k*p + 3*u**2 + s)/2
    flows = {u: du, w: du + theta*B + 2*s, s: -2*w*s, p: pd, pd: pdd}
    def dt(expr):
        return sum(expr.diff(x)*v for x, v in flows.items()).expand()
    def initial(expr):
        return sp.factor(expr.subs({u: h, w: h, s: 1/b}))
    # Log(a/c) starts at zero. Compare A and B with the same h, K and b.
    shear = [B]
    for _ in range(3):
        shear.append(dt(shear[-1]))
    pressure_slopes = [sp.simplify(initial(v).diff(p)) for v in shear]
    assert pressure_slopes == [0, 0, 0, -8*k/b]
    assert all(initial(v).diff(pd) == 0 for v in shear)
    c0 = initial(-s/3)
    assert sp.simplify(initial(dt(dt(-s/3))).diff(p) - k*c0) == 0
    return [str(initial(v)) for v in shear]


def evolve(kinetic, tol):
    # Units b=H=kappa=m=1. u and w are logarithmic expansion rates.
    def rhs(t, values):
        log_a, log_c, u, w, field, velocity = values
        s = np.exp(-2*log_c)
        pressure = (velocity**2-field**2)/2
        du = -(pressure + 3*u**2 + s)/2
        theta = 2*u + w
        return u, w, du, du+theta*(u-w)+2*s, velocity, -theta*velocity-field
    origin = [0, 0, 1, 1, 0 if kinetic else 2, 2 if kinetic else 0]
    times = np.array([0, .005, .01, .02, .05, .1, .2])
    sol = solve_ivp(rhs, [0, times[-1]], origin, method='DOP853', t_eval=times,
                    rtol=tol, atol=tol/100)
    assert sol.success
    a, c, u, w, field, vel = sol.y
    s = np.exp(-2*c)
    residual = u*u + 2*u*w - s - (vel**2+field**2)/2
    assert max(abs(residual)) < 2e-10
    return sol.y, times, float(max(abs(residual)))


def run():
    deriv = jets()
    states = []
    max_constraints = []
    for kinetic in (True, False):
        values, times, residual = evolve(kinetic, 2e-13)
        coarse, _, _ = evolve(kinetic, 2e-11)
        assert np.max(abs(values-coarse)) < 2e-10
        states.append(values)
        max_constraints.append(residual)
    A, B = states
    design = json.loads((SOL/'DESIGN.json').read_text())
    setup = design['baseline']
    limit = int(setup['energy_cut'] / (2*spectrum.P_UNIT)) + 200
    counts = spectrum.ideal_counts(limit)
    output = []
    for i,t in enumerate(times):
        row = {'t': float(t)}
        delta_c = (-1/3)*(np.expm1(-2*A[1,i])-np.expm1(-2*B[1,i]))
        delta_shape = (A[0,i]-A[1,i]) - (B[0,i]-B[1,i])
        row.update(delta_C=float(delta_c), delta_log_a_over_c=float(delta_shape))
        if t:
            row.update(C_div_t2=float(delta_c/t**2), shape_div_t4=float(delta_shape/t**4))
        if t in (0, .05, .1, .2):
            readings = []
            for case, state in enumerate(states):
                if t == 0 and case == 1:
                    readings.append(readings[0].copy())
                    continue
                a, c = np.exp(state[:2,i])
                beff = (c/a)**2
                # h=a^2 g_beff and the fixed cutoff applies to physical eigenvalues.
                levels, _ = spectrum.levels(beff, setup['half_width'], setup['spacing_requested'],
                                            setup['energy_cut']*a*a, counts)
                levels[:,0] /= a*a
                fit = spectrum.fit(levels, design['primary_times'], 2)
                analytic = -1/(3*c*c)
                assert abs(fit['A2_over_A0']-analytic) < 2e-5
                readings.append({'a':float(a),'c':float(c),'C_metric':float(analytic),
                                 'C_spectrum':float(fit['A2_over_A0']),
                                 'A0_fit':float(fit['A0']),'modes':int(levels[:,1].sum())})
            row['slice_readings_A_B'] = readings
            row['delta_C_spectrum'] = readings[0]['C_spectrum']-readings[1]['C_spectrum']
            assert abs(row['delta_C_spectrum']-delta_c) < 1e-5
        output.append(row)
    assert abs(output[1]['C_div_t2'] + 2/3) < .02
    assert abs(output[1]['shape_div_t4'] + 4/3) < .04
    return {'units': 'b=H=kappa=m=1', 'delta_p_initial':4,
            'initial_derivatives_log_shape_1_to_4': deriv,
            'max_constraint_residual_A_B':max_constraints,'samples':output}

if __name__ == '__main__':
    print(json.dumps(run(),ensure_ascii=False,indent=2))
