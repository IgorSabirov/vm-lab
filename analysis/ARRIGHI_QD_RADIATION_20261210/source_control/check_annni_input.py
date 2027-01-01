"""Run with Python 3.11+, NumPy and SciPy. Optional: --boundary /path/to/ToV/boundary/model.py."""
import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, eigvalsh
from scipy.optimize import brentq
from scipy.sparse import csr_matrix, diags, eye, kron
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import expm_multiply

HERE = Path(__file__).resolve().parent


def model(spec):
    length = spec["L"]
    mask = np.arange(2**length)
    bits = 1 << np.arange(length)
    spin = 1 - 2 * ((mask[:, None] & bits) != 0).astype(int)
    diagonal = np.zeros(len(mask), dtype=int)
    for distance, coupling in enumerate(spec["ZZ_by_distance_numerators"], 1):
        diagonal += coupling * (spin[:, :-distance] * spin[:, distance:]).sum(axis=1)
    v = np.zeros((len(mask), len(mask)))
    v[mask[:, None], mask[:, None] ^ bits] = spec["X_per_site_per_field"]
    return diagonal, v


def shell_check(diagonal, v, level, denom, fields):
    rel = (diagonal - level) / denom
    p = np.flatnonzero(rel == 0)
    q = np.flatnonzero(rel != 0)
    a, b, f = v[np.ix_(p, p)], v[np.ix_(q, p)], v[np.ix_(q, q)]
    w, vec = eigh(-a)
    ker = vec[:, abs(w) < 1e-10]
    d = b.T @ (b / -rel[q, None])
    mu = eigvalsh(ker.T @ d @ ker)
    count, label = connected_components(csr_matrix(a), directed=False)
    assert count == 6 and sorted(np.bincount(label).tolist()) == [3]*6
    assert np.allclose(w, np.repeat([-np.sqrt(2), 0, np.sqrt(2)], 6))
    rows = []
    for h in fields:
        poles, u = eigh(np.diag(rel[q]) + h*f)
        coupling = u.T @ b
        radius = 0.9 * min(abs(poles))
        def secular(energy, j):
            reduced = h*a + h*h * (coupling.T @ (coupling / (energy-poles)[:, None]))
            return eigvalsh(reduced)[j] - energy
        # Between poles every ordered eigenvalue of H_eff(E)-E decreases.
        roots = np.array([brentq(secular, -radius, radius, args=(j,), xtol=1e-15)
                          for j in range(len(p))])
        ed = eigvalsh(np.diag(rel) + h*v, subset_by_value=(-radius, radius))
        assert len(ed) == len(roots)
        err = max(abs(roots-ed))
        assert err < 5e-13
        rows.append(dict(h=h, max_error_18=float(err),
                         ordered_ED_relative_energies=ed.tolist()))
    return dict(energy=level/denom, state_masks=p.tolist(), dim=len(p), kernel=len(mu),
                path_components=count, mu=mu.tolist(), fields=rows)


def transition_check(diagonal, v, level, denom, fields, pair, times, gap):
    source, target = pair
    assert diagonal[source] == diagonal[target] == level
    shared = np.flatnonzero((v[:, source] != 0) & (v[target, :] != 0))
    gaps = (level-diagonal[shared])/denom
    assert len(shared) == 2 and np.allclose(sorted(gaps), [-gap, gap])
    assert abs(sum(1/gaps)) < 1e-13
    init = np.eye(len(v))[:, source]
    rel = (diagonal-level)/denom
    results = []
    for h in fields:
        ham = np.diag(rel) + h*v
        w, u = eigh(ham)
        for phase in times:
            time = phase*np.pi/gap
            amplitude = (u[target]*u[source]) @ np.exp(-1j*w*time)
            # An independent exponential action checks tiny probabilities near a node.
            direct = expm_multiply((-1j*time)*csr_matrix(ham), init)[target]
            assert abs(amplitude-direct) < 2e-13
            prediction = -2*h*h*(1-np.cos(gap*time))/gap**2
            results.append(dict(h=h, t_pi_over_gap=phase, t=float(time),
                                probability=float(abs(direct)**2),
                                leading_probability=float(prediction**2),
                                amplitude_real=float(direct.real), amplitude_imag=float(direct.imag)))
    return dict(source=source, target=target, virtual_masks=shared.tolist(),
                denominators=gaps.tolist(), rows=results)


def dyson_coefficients(diagonal, v, level, denom, pair, times, gap, order=6):
    """Taylor coefficients in h, using the triangular recursion i du_n/dt = H0 u_n + V u_(n-1)."""
    source, target = pair
    blocks = order + 1
    generator = kron(eye(blocks), diags((diagonal - level)/denom))
    generator += kron(diags(np.ones(order), -1, shape=(blocks, blocks)), csr_matrix(v))
    start = np.zeros(blocks*len(v))
    start[source] = 1.0
    values = []
    for phase in times:
        t = phase * np.pi / gap
        state = expm_multiply((-1j*t)*generator.tocsr(), start).reshape(blocks, len(v))
        amplitudes = state[:, target]
        assert max(abs(amplitudes[1::2])) < 1e-12
        assert abs(amplitudes[2] + 2*(1 - np.cos(gap*t))/gap**2) < 1e-12
        values.append(dict(t_pi_over_gap=phase, coefficients_re=amplitudes.real.tolist(),
                           coefficients_im=amplitudes.imag.tolist()))
    return values


def relation_check(path, diagonal, v, level, denom):
    """Two one-flip relations plus identity at preparation and readout. No applied law."""
    module_spec = importlib.util.spec_from_file_location("boundary_model", path)
    module = importlib.util.module_from_spec(module_spec)
    module_spec.loader.exec_module(module)
    p = np.flatnonzero(diagonal == level)
    q = np.flatnonzero((diagonal != level) & np.any(v[:, p] != 0, axis=1))
    def atoms(states):
        return [dict(id=str(y), name=str(y), mark=str(y)) for y in states]
    flip = [f"{y}|{t}" for y in p for t in q if v[t, y]]
    identity = [f"{y}|{y}" for y in p]
    scheme = dict(spaces={k:atoms(q if k == "M" else p) for k in "IVMS"},
                  rels=dict(IV=identity, VM=flip, MS=["|".join(x.split("|")[::-1]) for x in flip],
                            SI=identity))
    data = module.analyze(scheme)
    supported = np.array(data["chain"])
    b = v[np.ix_(q, p)]
    d = b.T @ (b / ((level-diagonal[q])/denom)[:, None])
    assert np.array_equal(supported, abs(b).T @ abs(b) > 0)
    assert np.all(supported[abs(d) > 1e-12])
    i, j = (int(np.flatnonzero(p == y)[0]) for y in (35, 97))
    return dict(ordered_supported=int(supported.sum()),
                ordered_nonzero_D=int((abs(d)>1e-12).sum()),
                ordered_cancelled=int((supported & (abs(d)<1e-12)).sum()),
                includes_diagonal=True, reachable_35_97=bool(supported[i,j]),
                D_35_97=float(d[i,j]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=HERE/"annni_L8_input.json")
    parser.add_argument("--boundary", type=Path)
    args = parser.parse_args()
    spec = json.loads(args.input.read_text())
    diagonal, v = model(spec)
    denom, fields = spec["energy_denominator"], spec["fields"]
    targets = spec["target_energy_numerators"]
    shells = [shell_check(diagonal, v, level, denom, fields) for level in targets]
    low, high = [np.array(s["state_masks"]) for s in shells]
    stagger = sum(1 << i for i in range(0, spec["L"], 2))
    mapped = low ^ stagger
    assert set(mapped) == set(high)
    assert np.array_equal(v[np.ix_(low, low)], v[np.ix_(mapped, mapped)])
    gap = 2 * spec["ZZ_by_distance_numerators"][1]/denom
    transition = transition_check(diagonal, v, targets[0], denom, fields,
                                  spec["transition_masks"], spec["observation_times_pi_over_2kappa"], gap)
    out = dict(shells=shells, stagger_mask=stagger, transition=transition)
    out["dyson_transition"] = dyson_coefficients(
        diagonal, v, targets[0], denom, spec["transition_masks"],
        spec["observation_times_pi_over_2kappa"], gap)
    if args.boundary:
        out["relational_control"] = relation_check(args.boundary, diagonal, v, targets[0], denom)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
