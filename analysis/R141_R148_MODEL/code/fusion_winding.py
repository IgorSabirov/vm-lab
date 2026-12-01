"""Exact pair readings, SU(3) winding lines, and the metric loop test in FUSION_WINDING.md."""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import product
import json
import math
from pathlib import Path
from runpy import run_path

import sympy as sp

HERE = Path(__file__).resolve().parent
MODEL = HERE.parent
ANALYSIS = MODEL.parent
PHI = (1 + sp.sqrt(5)) / 2


def named_pair_readings():
    native = run_path(str(HERE / "r130_reference.py"))
    counts = Counter()
    for word in product(range(4), repeat=3):
        state = native["named"](word)
        merged = dict(native["interact"](state))
        pairs = [native["join"](state[i][0], state[i+1][0]) in merged for i in (0, 1)]
        counts[tuple(pairs)] += 1
    assert counts == {(False, False): 56, (True, False): 4, (False, True): 4}

    eps = (1, -1)
    labels = list(product((1, 8), range(3)))
    basis = [native["named"]([p if i == j else 0 for j in range(3)]) for p, i in labels]

    def permutation(action):
        cols = []
        for state in basis:
            out = action(state)
            cols.append(next(i for i, target in enumerate(basis) if native["equal"](out, target)))
        assert sorted(cols) == list(range(6))
        return sp.eye(6)[:, cols]

    S = permutation(lambda x: native["forward"](native["forward"](x, eps), eps))
    T = permutation(lambda x: native["interact"](native["r2"](x), eps))
    W = sp.zeros(3, 6)
    for j, (p, i) in enumerate(labels):
        W[(-i if p == 1 else i) % 3, j] = 1 / sp.sqrt(2)
    M, J = sp.eye(3)[:, [1, 2, 0]], sp.eye(3)[:, [0, 2, 1]]
    assert W*W.T == sp.eye(3) and W*S == M*W and W*T == J*W
    endpoint_indices = [list(S[:,j]).index(1) for j in range(6)]
    native_turns = []
    for j,(p,_) in enumerate(labels):
        current, signed_edges = j, 0
        for step in range(1,10):
            next_index = endpoint_indices[current]
            before, after = labels[current][1], labels[next_index][1]
            delta = (after-before+1)%3-1  # signed single edge on three named stations
            assert delta == (-1 if p==1 else 1)
            signed_edges += delta
            current = next_index
            if step%3 == 0:
                assert current == j
                native_turns.append({"basis":j,"S_steps":step,"signed_turns":signed_edges//3})

    identity = sp.eye(6)
    flips = [S**k*T*(S.T)**k for k in range(3)]  # fixes position k in the quotient
    odd = [(identity-f)/2 for f in flips]
    stock = W.T*sp.Matrix([1, 1, 0])/sp.sqrt(2)
    unnormalized = odd[2]*S*stock  # left pair (0,1)
    success = unnormalized.dot(unnormalized)
    state = unnormalized/sp.sqrt(success)
    p_right = (odd[0]*state).dot(odd[0]*state)
    assert success == p_right == sp.Rational(1,4)
    # Enumerate adaptive binary parity readings. A common scalar cancels
    # in each conditional probability, so integer numerators suffice.
    swaps = [[list(f[:,j]).index(1) for j in range(6)] for f in flips]
    branches = [tuple(map(int,2*S*stock))]
    successive = []
    for depth in range(1,5):
        outcomes = []
        surviving = []
        for incoming in branches:
            denominator = 4*sum(x*x for x in incoming)
            for swap in swaps:
                for sign in (1,-1):
                    projected = tuple(x+sign*incoming[swap[j]] for j,x in enumerate(incoming))
                    prob = Fraction(sum(x*x for x in projected),denominator)
                    assert prob**2-3*prob+1 != 0
                    outcomes.append(prob)
                    if prob:
                        surviving.append(projected)
        successive.append({"depth": depth, "readings":len(outcomes), "nonzero":len(surviving),
                           "distinct_probabilities":sorted(map(str,set(outcomes)))})
        branches = surviving
    doublet = W.T*(sp.eye(3)-sp.ones(3)/3)*W
    even_state = W.T*sp.Matrix([1, 1, -2])/sp.sqrt(6)
    assert even_state.dot(state) == 0 and odd[2]*even_state == sp.zeros(6,1)
    probabilities = []
    for sign in (-1, 1):
        amplitude = odd[0]*(state + sign*even_state)/sp.sqrt(2)
        probabilities.append(sp.simplify(amplitude.dot(amplitude)))
    assert set(probabilities) == {(2-sp.sqrt(3))/4, (2+sp.sqrt(3))/4}
    # On the lifted doublet, both outcomes have rank one.
    projectors = [[doublet*o, doublet*(identity-o)] for o in odd]
    rows = []
    for i, j in product(range(3), repeat=2):
        for first in projectors[i]:
            assert first.rank() == 1 and first**2 == first
            row = [sp.trace(first*second) for second in projectors[j]]
            assert sum(row) == 1
            if i != j:
                assert sorted(row) == [sp.Rational(1,4),sp.Rational(3,4)]
                rows.append(list(map(str, row)))
            else:
                assert sorted(row) == [0, 1]
    return {"c1_words": 64, "only_left": 4, "only_right": 4, "both": 0, "neither": 56,
            "c2_basis_order_particle_position": labels, "S_target_of_basis": endpoint_indices,
            "native_position_cycles":native_turns,
            "T_target_of_basis": [list(T[:,i]).index(1) for i in range(6)],
            "prepared_vector_times_two": list(map(int, 2*state)),
            "preparation_success": str(success), "right_odd": str(p_right),
            "right_even": str(1-p_right), "distinct_pair_and_input_checks": len(rows),
            "coherent_extrema": sorted(round(float(p),12) for p in probabilities),
            "successive_parity_readings":successive}


def reference_fusion():
    fusion = sp.Matrix([[1,1],[1,0]])
    assert fusion**2 == sp.Matrix([[2,1],[1,1]])
    for n in range(17):
        counts = fusion**n * sp.Matrix([1,0])
        assert sum(counts) == sp.fibonacci(n+2)
    assert sp.simplify(sp.sin(3*sp.pi/5)/sp.sin(sp.pi/5)-PHI) == 0
    transform = sp.Matrix([[1/PHI,1/sp.sqrt(PHI)],[1/sp.sqrt(PHI),-1/PHI]])
    assert (transform.T*transform-sp.eye(2)).applyfunc(sp.simplify) == sp.zeros(2)
    channel_order = ("tau", "1")
    vacuum = channel_order.index("1")
    vacuum_row = transform.row(vacuum)
    projector = vacuum_row.H * vacuum_row
    p = sp.simplify(projector[vacuum,vacuum])
    assert sp.simplify(p-(3-sp.sqrt(5))/2) == 0
    # Classical maximal-entropy chain: row tau, endpoint vacuum.
    eigenvector = sp.Matrix([PHI, 1])
    assert (fusion*eigenvector-PHI*eigenvector).applyfunc(sp.simplify) == sp.zeros(2,1)
    classical = fusion[0,1]*eigenvector[1]/(PHI*eigenvector[0])
    assert sp.simplify(classical-p) == 0
    coherent = []
    for sign in (1,-1):
        state = sp.Matrix([1,sign])/sp.sqrt(2)
        probability = (state.H * projector * state)[0]
        expected = sp.Rational(1,2) - sign/PHI**sp.Rational(3,2)
        assert sp.simplify(probability-expected) == 0
        coherent.append(probability)
    assert sp.simplify(projector[0,0]-1/PHI) == 0
    assert sp.simplify(projector[0,1]+PHI**(-sp.Rational(3,2))) == 0
    return {"fusion_matrix": fusion.tolist(), "word_lengths_checked": [0,16],
            "recoupling_channel_order": list(channel_order), "vacuum_row_index_zero_based": vacuum,
            "report_vacuum_row": ["1/sqrt(phi)", "-1/phi"],
            "right_vacuum_exact": str(p), "right_vacuum": round(float(p),12),
            "classical_tau_to_vacuum": round(float(classical),12),
            "coherent_plus_minus": [round(float(value),12) for value in coherent],
            "incoherent_equal_mixture": "1/2"}


def color_pair():
    # 3, bar3, 3 and a spectator bar3. Global singlets after parallel transport
    # into one frame; the inner product sums over all four color indices.
    left, right = [], []
    for a,b,c,d in product(range(3), repeat=4):
        left.append(sp.Rational(int(a==b and c==d), 3))
        right.append(sp.Rational(int(b==c and a==d), 3))
    left, right = sp.Matrix(left), sp.Matrix(right)
    assert left.dot(left) == right.dot(right) == 1
    probability = left.dot(right)**2
    assert probability == sp.Rational(1,9)
    return {"color_components":len(left), "overlap":str(left.dot(right)),
            "right_singlet":str(probability), "right_adjoint":str(1-probability)}


def electric_windings(q01_model=None):
    # Weyl alternant: multiply the power sum by the Weyl denominator.
    # Each strictly decreasing monomial labels a unique highest weight.
    x = sp.symbols("x y z")
    denominator = sp.Matrix([[v**k for k in (2,1,0)] for v in x]).det()
    checked = run_path(str(q01_model)) if q01_model else None
    rows = {}
    for w in range(-3,4):
        if w == 0:
            rows["0"] = {"spectrum": [{"irrep":[0,0],"amplitude":1,"weight":"1","energy":"0"}],
                         "mean":"0", "variance":"0"}
            continue
        character = sum(v**abs(w) for v in x)
        alternating = sp.Poly(denominator*character, *x)
        modes = []
        for (a,b,c), sign in alternating.terms():
            if a>b>c:
                p,q = a-b-1,b-c-1
                modes.append(((p,q) if w>0 else (q,p), int(sign)))
        # Reconstruct the trace after extracting highest weights, on a torus
        # of determinant one. Negative windings exchange conjugate irreps.
        for test in ((2,3),(3,5)):
            u,v = map(sp.Integer,test)
            eigenvalues = (u,v,1/(u*v))
            divisor = denominator.subs(dict(zip(x,eigenvalues)))
            reconstructed = sum(coef * sp.Matrix([
                [z**k for k in (p+q+2,q+1,0)] for z in eigenvalues
            ]).det()/divisor for (p,q),coef in modes)
            assert reconstructed == sum(z**w for z in eigenvalues)
        norm_sq = sum(k*k for _,k in modes)
        lines = []
        avg = second = 0
        for (p,q), amplitude in modes:
            casimir = sp.Rational(p*p+p*q+q*q+3*(p+q),3)
            if checked:
                assert math.isclose(float(casimir), checked["casimir"]((p,q)),abs_tol=1e-12)
            prob = sp.Rational(amplitude**2,norm_sq)
            avg += prob*casimir
            second += prob*casimir**2
            lines.append({"irrep":[p,q],"amplitude":amplitude,"weight":str(prob),"energy":str(casimir)})
        rows[str(w)] = {"spectrum":lines,"mean":str(avg),"variance":str(second-avg**2)}
    for w in (1,2,3):
        assert rows[str(w)]["mean"] == rows[str(-w)]["mean"]
        assert rows[str(w)]["variance"] == rows[str(-w)]["variance"]
    assert [rows[str(w)]["mean"] for w in (1,2,3)] == ["4/3","7/3","3"]
    assert [rows[str(w)]["variance"] for w in (1,2,3)] == ["0","1","6"]
    assert all(line["energy"]!="8/3" for line in rows["2"]["spectrum"])
    originals = ("111111221212222222112121", "111112111121222221222212")
    preparations = {}
    for label,word in zip(("A","B"),originals):
        active = [c=="1" for c in word]
        n4 = sum(all(active[(i+j)%len(word)] for j in range(4)) for i in range(len(word)))
        price = (len(word) + sp.Rational(n4,2))/4  # kappa=h/4, lambda=1/2.
        if checked:
            assert word in checked["WORDS"] and checked["KAPPA"] == 0.25
            assert 0.5 in checked["COUPLINGS"]
            bits = checked["np"].array(active,dtype=int)
            assert n4 == checked["motifs"](bits).sum()
        lines = [str(price*sp.Rational(line["energy"])) for line in rows["2"]["spectrum"]]
        forecast = str(2*price*sp.Rational(4,3))
        assert forecast not in lines
        preparations[label] = {"word":word,"N4":n4,"sum_K_over_h":str(price),
                               "single_over_h":str(price*sp.Rational(4,3)),
                               "double_linear_forecast_over_h":forecast,"double_lines_over_h":lines}
    return {"energy_unit":"sum of edge prices", "by_winding":rows, "Q01_A_B":preparations}


def sol_windings():
    # An independent read of w from wrapped samples; no adjacent increment
    # reaches half a turn, so lifting from the previous sample is unambiguous.
    ell = 2*math.log(float(PHI))
    data = []
    for b in (1,2.25,4):
        for w in range(-3,4):
            for jitter in (0,0.7):  # extra retraced motion, same degree
                t = [i/96 for i in range(97)]
                turns = [w*u + jitter*math.sin(2*math.pi*u) for u in t]
                wrapped = [value % 1 for value in turns]
                lifts = []
                for i in range(len(wrapped)-1):
                    raw = wrapped[i+1]-wrapped[i]
                    delta = raw-round(raw)
                    assert abs(turns[i+1]-turns[i]) < 0.5
                    assert abs(delta-(turns[i+1]-turns[i])) < 1e-13
                    lifts.append(delta)
                measured = sum(lifts)
                variation = math.sqrt(b)*ell*sum(map(abs,lifts))
                lower = math.sqrt(b)*ell*abs(w)
                assert abs(measured-w)<1e-12 and variation>=lower-1e-11
                if not jitter:
                    assert abs(variation-lower)<1e-11
                if w==0 and jitter:
                    assert variation>0
                data.append((b,w,jitter))
    return {"wrapped_path_checks":len(data),"segments_per_path":96,
            "windings":list(range(-3,4)), "b":[1,2.25,4],
            "unit_winding_length":[round(ell*math.sqrt(b),12) for b in (1,2.25,4)],
            "first_vertical_wavenumber":[round(2*math.pi/(ell*math.sqrt(b)),12) for b in (1,2.25,4)]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--q01-model", type=Path, help="also compare Casimirs with the pinned ToV Q01 model.py")
    args = parser.parse_args()
    print(json.dumps({"named_pairs":named_pair_readings(),"fibonacci_reference":reference_fusion(),
                      "color_pair":color_pair(),"sol_loops":sol_windings(),
                      "electric_trace_winding":electric_windings(args.q01_model)},indent=2,
                     default=int))
