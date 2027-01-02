"""Independent phase-coordinate audit of the deterministic rotor branches. Python, NumPy, SciPy."""
import itertools
import json
from math import pi
import numpy as np
from scipy.integrate import simpson, solve_bvp, solve_ivp
from scipy.optimize import brentq

M = 4.0
N = 9
TURN = 2*pi


def manifold_gap(delta, k, offset):
    """Integrate kinetic energy M*v^2/2 vs angle on each side of the saddle."""
    saddle = pi - np.arcsin(delta/k)
    root = np.sqrt(1 - 4*M*k*np.cos(saddle))
    outgoing, incoming = (root-1)/(2*M), -(root+1)/(2*M)

    def change(x, energy):
        return delta - k*np.sin(saddle+x) - np.sqrt(2*np.maximum(energy, 0.)/M)

    def at_mid(x, velocity):
        sol = solve_ivp(change, (x, pi), [0.5*M*velocity**2],
                        rtol=2e-11, atol=1e-14, max_step=.04)
        if not sol.success or sol.y.min() <= 0:
            raise RuntimeError("Nonrotating arc at the comparison section")
        return sol.y[0, -1]
    return at_mid(offset, outgoing*offset)-at_mid(TURN-offset, -incoming*offset)


def running_response(delta):
    """Periodic energy and its detuning derivative, solved by collocation, not differencing."""
    x = np.linspace(0, TURN, 161)
    def flow(angle, state):
        energy, sensitivity = state
        speed = np.sqrt(2*np.maximum(energy, 1e-16)/M)
        return np.array([delta - np.sin(angle) - speed, 1-sensitivity/(M*speed)])

    guess = np.vstack([M*delta**2/2+0.45*np.cos(x), np.full_like(x, M*delta)])
    sol = solve_bvp(flow, lambda left, right: left-right, x, guess,
                    tol=1e-9, max_nodes=10000)
    if not sol.success or sol.y[0].min() <= 0:
        raise RuntimeError(sol.message)
    angle = np.linspace(0, TURN, 4097)
    energy, sensitivity = sol.sol(angle)
    speed = np.sqrt(2*energy/M)
    period = simpson(1/speed, x=angle)
    derivative = TURN/period**2 * simpson(sensitivity/(M*speed**3), x=angle)
    return TURN/period, derivative


def main():
    delta, sigma = .8, .0003
    thresholds = []
    for eps in (1e-4, 1e-5):
        thresholds.append(dict(offset=eps,
            retrapping_detuning=brentq(lambda d: manifold_gap(d, 1., eps), .58, .62, xtol=3e-12),
            critical_K=brentq(lambda k: manifold_gap(delta, k, eps), 1.68, 1.72, xtol=3e-12)))
    rho, slope = running_response(delta)
    var0 = sigma**2/N
    # Compute each distinct detuning once, retain all 1024 sign configurations in the averages.
    slips = {}
    freqs = []
    for signs in itertools.product((-1,1), repeat=N+1):
        core_sum = sum(signs[:N])
        core, defect = sigma*core_sum/N, delta+sigma*signs[-1]
        key = N*signs[-1]-core_sum
        if key not in slips:
            slips[key] = running_response(delta+key*sigma/N)[0]
        center = (N*core+defect)/(N+1)
        freqs.append([core, center-slips[key]/(N+1), center])
    variances = np.var(freqs, axis=0)
    p = 11/32
    branch_gap = rho/(N+1)
    res = dict(thresholds=thresholds, rotation_rate=rho, period=TURN/rho, slope=slope,
               Q_running_linear=(1-slope**2)/(N+1), Q_locked_linear=1/(N+1),
               frequency_means=np.mean(freqs, axis=0).tolist(),
               frequency_variances=variances.tolist(), Q_finite=(1-variances/var0).tolist(),
               mixed_32_zero_frequency_probe=dict(locked_fraction=p, branch_frequency_gap=branch_gap,
                                      between_branch_variance=p*(1-p)*branch_gap**2))
    assert abs(thresholds[-1]['critical_K']-1.70037454)<2e-8
    assert abs(thresholds[-1]['retrapping_detuning']-.59738320)<2e-8
    assert abs(slope-1.277931)<3e-7
    assert max(abs(res['Q_finite'][i]-[0,-.06331092,.1][i]) for i in range(3))<3e-7
    # Sufficient bound for a separate constitutive extension. No time evolution is assumed here.
    eta = 6.
    barrier = 2*np.sqrt(1-delta**2)-delta*(pi-2*np.arcsin(delta))
    amin = N/(N+1)
    velocity_bound = (1+delta)/(1+eta*amin)
    kinetic_bound = M*velocity_bound**2/2
    assert kinetic_bound < barrier
    res["proposed_damping_bound"] = dict(eta=eta, min_readout_factor=amin, forward_barrier=barrier,
        limiting_speed_bound=velocity_bound, limiting_kinetic_bound=kinetic_bound,
        sufficient_eta_above=((1+delta)/np.sqrt(2*barrier/M)-1)/amin)
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
