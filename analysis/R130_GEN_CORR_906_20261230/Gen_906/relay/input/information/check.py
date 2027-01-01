"""Two readouts of the VM-Lab clocks. Run with Python, NumPy and SciPy."""
import json
from pathlib import Path

import numpy as np
from scipy import constants
from scipy.integrate import simpson
from scipy.linalg import expm
from scipy.special import entr

from clocks import Clocks, kron, pauli


def rotor(sigma, ntheta, ny):
    theta = np.arange(ntheta) * (2 * np.pi / ntheta)
    prob = np.exp(4 * np.cos(theta))
    prob /= prob.sum()
    moment = -np.sin(theta)
    y = np.linspace(-1 - 10 * sigma, 1 + 10 * sigma, ny)
    noise = np.exp(-0.5 * ((y[:, None] - moment) / sigma) ** 2)
    noise /= np.sqrt(2 * np.pi) * sigma
    pdf = noise @ prob
    assert abs(simpson(pdf, x=y) - 1) < 1e-12
    mutual = simpson(entr(pdf), x=y) / np.log(2) - .5 * np.log2(2 * np.pi * np.e * sigma**2)
    conditional_kl = noise * (np.log(noise) - np.log(pdf[:, None]))
    direct = simpson(conditional_kl @ prob, x=y) / np.log(2)
    assert abs(direct - mutual) < 1e-11
    score = noise @ (4 * np.sin(theta) * prob)
    fisher = simpson(score**2 / pdf, x=y)
    qfi = 16 * (prob @ np.sin(theta)**2)
    assert fisher <= qfi + 1e-12
    kick = np.sqrt(prob @ np.cos(theta)**2) / (2 * sigma)
    inertia = .0086 * .027**2 + .019 * .025**2
    return dict(sigma=sigma, information_bits=float(mutual), kick_over_hbar=float(kick),
                phase_fisher=float(fisher), phase_qfi=float(qfi),
                fixed_pivot_kinetic_gain_J=float((constants.hbar * kick)**2 / (2 * inertia)))


def binary_entropy(p):
    return (entr(p) + entr(1 - p)) / np.log(2)


def sign_readout(coupling, levels, detuning=.2):
    m = Clocks(levels=levels, coupling=coupling, detuning=detuning)
    time = 1.25
    probabilities, work = [], []
    for theta in (-np.pi/6, np.pi/6):
        seed = m.pulse(m.psi0, theta)
        work.append(float((m.observe(seed, m.H) - m.observe(m.psi0, m.H)).real))
        state = m.step(seed, time)
        assert np.max(abs(state - expm(-1j*m.H*time) @ seed)) < 1e-12
        probabilities.append(float(m.observe(state, m.nB).real))
    p = np.array(probabilities)
    mutual = binary_entropy(p.mean()) - binary_entropy(p).mean()
    return dict(gt_with_reference_g=time, coupling_over_g=coupling, detuning_over_g=detuning,
                pB_negative_positive=probabilities, sign_information_bits=float(mutual),
                mean_instantaneous_work_on_system_over_hbar_g=work)


def bell_test():
    m = Clocks()
    time = 7.65238575
    state = m.step(m.pulse(m.psi0, np.pi / 3), time)
    rho = m.pair(state)
    charges = np.array([0, 1, 1, 2])
    twirled = rho * (charges[:, None] == charges[None, :])
    def bell_value(rho_ab):
        tensor = np.array([[np.trace(rho_ab @ kron(a, b)).real
                            for b in pauli] for a in pauli])
        return float(2*np.linalg.norm(np.linalg.svd(tensor, compute_uv=False)[:2]))
    assert abs(bell_value(rho) - m.chsh(state)[0]) < 1e-12
    return dict(gt=time, preparation_phase=np.pi/3,
                chsh_with_reference=bell_value(rho),
                chsh_without_reference_after_global_twirl=bell_value(twirled))


if __name__ == '__main__':
    rows = []
    for sigma in (.5, .25):
        fine = rotor(sigma, 512, 1201)
        coarse = rotor(sigma, 256, 601)
        assert abs(fine['information_bits'] - coarse['information_bits']) < 1e-11
        rows.append(fine)
    active = sign_readout(1., 3)
    large = sign_readout(1., 5)
    assert np.allclose(active['pB_negative_positive'], large['pB_negative_positive'], atol=1e-12, rtol=0.)
    off = sign_readout(0., 3)
    assert abs(off['sign_information_bits']) < 1e-12
    swapped = sign_readout(1., 3, -.2)
    resonant = sign_readout(1., 3, 0.)
    assert abs(resonant['sign_information_bits']) < 1e-12
    assert np.allclose(active['pB_negative_positive'], swapped['pB_negative_positive'][::-1], atol=1e-12, rtol=0.)
    payload = dict(rotor=rows, quantum_pair=active, decoupled_pair=off,
                   reversed_detuning=swapped, zero_detuning=resonant, bell=bell_test())
    content = json.dumps(payload, ensure_ascii=False, indent=2) + '\n'
    Path(__file__).with_name('results.json').write_text(content)
    print(content)
