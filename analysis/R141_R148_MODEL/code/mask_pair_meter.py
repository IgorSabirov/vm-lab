"""Local mask/witness tomography and translated pair measurements in the named R140 ring."""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product
import json
from pathlib import Path
from runpy import run_path

import numpy as np
import r130_reference as r
from receipt_cover import tips

r140 = run_path(str(Path(__file__).resolve().parents[2] / "R140_HAAR_SORKIN/verify.py"))
root = r140["rooted"]
KEEP, FLIP = (1-1j)/2, (1+1j)/2


def atom(i):
    return ("atom", i)


def domain(i):
    return r.join(atom(i), atom(i+1))


def mix(items):
    out = defaultdict(complex)
    for state, coefficient in items:
        out[state] += coefficient
    return {g:c for g,c in out.items() if c}


def norm(vector):
    return sum((Fraction(c.real)**2 + Fraction(c.imag)**2 for c in vector.values()), Fraction(0))


@lru_cache(16384)
def flipped(g, i):
    name = domain(i)
    if not any(u == name and fine for u, _, fine in r140["tiling"](g)):
        return g
    other = r140["flip_named"](g, {name})
    assert r140["flip_named"](other, {name}) == g
    return other


def coin(vec, i, inverse=False):
    keep, flip = (KEEP.conjugate(), FLIP.conjugate()) if inverse else (KEEP, FLIP)
    return mix((h, c*w) for g,c in vec.items()
               for h,w in ((g,keep),(flipped(g,i),flip)))


def transport(vec, inverse=False):
    return {root(r.transport(g,2,inverse)): c for g,c in vec.items()}


def record(g, i, meter):
    if meter == "joined":
        return dict(g).get(domain(i)) == 3
    # Read a1 directly on the vertex that owns the rightmost ray of the left atom.
    word, = [s for u,s in g if i in tips(u,"r")]
    return bool(word & 1)


def project(vec, i, meter):
    """Lueders projector pulled back to the input frame of the selected native gate."""
    evolved = coin(vec,i)
    if meter == "port":
        evolved = transport(evolved)
    passed = {g:c for g,c in evolved.items() if record(g,i,meter)}
    if meter == "port":
        passed = transport(passed,True)
    result = coin(passed,i,True)
    assert norm(result) == norm(passed)
    return result


def tomograph(first, second, i, meter):
    cols = [project({g:1},i,meter) for g in (first,second)]
    matrix = [[col.get(g,0j) for col in cols] for g in (first,second)]
    assert matrix[1][0] == matrix[0][1].conjugate()
    values = {}
    for key,weights,div in [("0",(1,0),1),("1",(0,1),1),("+",(1,1),2),
                            ("-",(1,-1),2),("+i",(1,1j),2),("-i",(1,-1j),2)]:
        initial = mix(zip((first,second),weights))
        out = project(initial,i,meter)
        assert project(out,i,meter) == out
        values[key] = norm(out)/div
    values["mix"] = (values["0"]+values["1"])/2
    return {"matrix_re_im":[[[str(Fraction(z.real)),str(Fraction(z.imag))] for z in row] for row in matrix],
            "probabilities":{k:str(v) for k,v in values.items()}}


def mask(g,i):
    return int(any((u,s) == (atom(i),1) and g[(j+1)%len(g)] == (atom(i+1),2)
                   for j,(u,s) in enumerate(g)))


def named(words):
    return root(r.named(words))


def preparations():
    # Guards at 0 and 6; four mask sites are edges 1..4 of five data atoms.
    fine = named((0,0,1,2,0,0,0))
    swapped = named((0,0,2,1,0,0,0))
    coarse = root(r.interact(fine,(1,-1)))
    assert dict(coarse)[domain(2)] == 3
    for g,expected in ((fine,[0,1,0]),(swapped,[0,0,0]),(coarse,[0,0,0])):
        assert [mask(g,i) for i in (1,2,3)] == expected
        assert len([1 for u,w in g if w&1]) == len([1 for u,w in g if w&2]) == 1
    return fine, swapped, coarse


def fixed_sector():
    for words in product(range(4),repeat=5):
        if all(sum(bool(w & port) for w in words) == 2 for port in (1,2)):
            g = named((0,)+words+(0,))
            yield words,g,str(mask(g,1))+str(mask(g,4))


def overlap():
    result = {}
    for meter in ("joined","port"):
        groups = defaultdict(Counter)
        examples = {}
        both_orders = 0
        for words,g,boundary in fixed_sector():
            initial = {g:1}
            lp = project(initial,2,meter)
            rp = project(initial,3,meter)
            lr = project(lp,3,meter)
            rl = project(rp,2,meter)
            both_orders += lr != rl
            lrl = project(lr,2,meter)
            if lp:
                coeff = norm(lr)/norm(lp)
                assert sum(c.conjugate()*lrl.get(h,0) for h,c in lp.items()).real == float(norm(lr))
                residual = mix(list(lrl.items())+[(h,-float(coeff)*c) for h,c in lp.items()])
                joint = norm(lrl)/norm(lp)
                key = f"right={coeff};right_then_left={joint};collinear={not residual}"
            else:
                key = "left_has_zero_weight"
            groups[boundary][key] += 1
            examples.setdefault((boundary,key), words)
        result[meter] = dict(census={k:dict(v) for k,v in sorted(groups.items())},
                             noncommuting_inputs=both_orders,
                             examples=[(a,b,words) for (a,b),words in sorted(examples.items())])
    return result


@lru_cache(16384)
def full_layer(g):
    active = [name for name, _, fine in r140["tiling"](g) if fine]
    out = []
    for flags in product((False,True),repeat=len(active)):
        chosen = {u for u,b in zip(active,flags) if b}
        mid = r140["flip_named"](g,chosen)
        amp = KEEP**(len(active)-len(chosen)) * FLIP**len(chosen)
        out.append((mid,root(r.transport(mid,2)),amp))
    assert sum(abs_amp.real**2 + abs_amp.imag**2 for _,_,abs_amp in out) == 1
    return out


def forward_yes(vec, i, meter):
    return mix((end,c*w) for g,c in vec.items() for mid,end,w in full_layer(g)
               if record(mid if meter=="joined" else end,i,meter))


def running():
    result = {}
    for meter in ("joined","port"):
        groups = defaultdict(Counter)
        for _,g,boundary in fixed_sector():
            left = forward_yes({g:1},2,meter)
            if not left:
                groups[boundary]["left_has_zero_weight"] += 1
                continue
            right = forward_yes(left,3,meter)
            last = forward_yes(right,2,meter)
            key = f"right={norm(right)/norm(left)};right_then_left={norm(last)/norm(left)}"
            groups[boundary][key] += 1
        result[meter] = {k:dict(v) for k,v in sorted(groups.items())}
    return result


def equal_mask_counterexample():
    rows = []
    for words in ((0,0,3,0,3),(0,0,1,3,2)):
        g = named((0,)+words+(0,))
        assert all(mask(g,i)==0 for i in range(1,5))
        left = project({g:1},2,"port")
        right = project(left,3,"port")
        first = forward_yes({g:1},2,"port")
        second = forward_yes(first,3,"port")
        last = forward_yes(second,2,"port")
        assert norm(left) == norm(first) == 1
        rows.append(dict(words=words, mask="0000", left="1",
                         same_frame_right=str(norm(right)),
                         next_step_right=str(norm(second)), next_two_step_joint=str(norm(last))))
    assert [r["same_frame_right"] for r in rows] == ["0","1"]
    assert [r["next_step_right"] for r in rows] == ["1/4","1"]
    return rows


def encode_examples():
    fine, swapped, coarse = preparations()
    cases = {"same_atoms":swapped, "coarse_fine":coarse}
    out = {}
    expected = {
        ("same_atoms","joined"): ("0","1/2","1/4","1/4","1/4","1/4","1/4"),
        ("same_atoms","port"): ("1","1/2","3/4","3/4","3/4","3/4","3/4"),
        ("coarse_fine","joined"): ("1/2","1/2","1/2","1/2","0","1","1/2"),
        ("coarse_fine","port"): ("1/2","1/2","1/2","1/2","0","1","1/2"),
    }
    for kind,g in cases.items():
        out[kind] = {}
        for meter in ("joined","port"):
            measurement = tomograph(g,fine,2,meter)
            assert tuple(measurement["probabilities"].values()) == expected[kind,meter]
            out[kind][meter] = measurement

    contexts = 0
    for a,b,c in product(range(4),repeat=3):
        f = named((0,a,1,2,b,c,0))
        s = named((0,a,2,1,b,c,0))
        if [mask(s,i) for i in (1,2,3)] != [0,0,0]:
            continue
        assert [mask(f,i) for i in (1,2,3)] == [0,1,0]
        contexts += 1
        for kind,g in (("same_atoms",s),("coarse_fine",flipped(f,2))):
            for meter in ("joined","port"):
                assert tomograph(g,f,2,meter) == out[kind][meter]
                for k,weights in (("0",(1,0)),("1",(0,1)),("+",(1,1)),
                                  ("-",(1,-1)),("+i",(1,1j)),("-i",(1,-1j))):
                    v = mix(zip((g,f),weights))
                    assert str(norm(forward_yes(v,2,meter))/norm(v)) == out[kind][meter]["probabilities"][k]
    assert contexts == 36
    return out, contexts


def donor():
    """Independent path-projector/spectral check for the effective Rydberg model, J=1."""
    import sympy as sp
    a,b = sp.symbols("a b", real=True)
    paths = [x for x in product((0,1),repeat=4) if all(not(x[j] and x[j+1]) for j in range(3))]
    def entry(x,y,i):
        if x[:i]+x[i+1:] != y[:i]+y[i+1:] or x[i-1] != x[i+1]:
            return 0
        if x[i-1] == 1:
            return 1
        return (a,b)[x[i]]*(a,b)[y[i]]
    left,right = [sp.Matrix([[entry(x,y,i) for y in paths] for x in paths]) for i in (1,2)]
    for ends in product((0,1),repeat=2):
        ids = [j for j,x in enumerate(paths) if (x[0],x[-1])==ends]
        l,rp = left.extract(ids,ids),right.extract(ids,ids)
        c = a**4 if ends==(0,0) else b**2
        for x,y in ((l,rp),(rp,l)):
            # Unnormalized formal variables are sufficient for this sandwich identity.
            assert (x*y*x-c*x).applyfunc(sp.expand) == sp.zeros(len(ids))
            if ends==(1,1):
                assert x == sp.zeros(len(ids))
    # Eq. (4), reordered to (tau,1), versus the signed row printed in our report.
    # Extract the Rydberg effect from the very path operator tested above.
    exact_phi = (1+sp.sqrt(5))/2
    block = sp.Matrix([[entry((0,u,0),(0,v,0),1) for v in (0,1)] for u in (0,1)])
    rydberg = block.subs({a:1/sp.sqrt(exact_phi), b:1/exact_phi})
    phase = sp.diag(1,-1)
    vacuum_row = sp.Matrix([[1/sp.sqrt(exact_phi), -1/exact_phi]])
    report = vacuum_row.H * vacuum_row
    assert (report - phase*rydberg*phase).applyfunc(sp.simplify) == sp.zeros(2)
    source_f = sp.Matrix([[1/exact_phi,1/sp.sqrt(exact_phi)],
                          [1/sp.sqrt(exact_phi),-1/exact_phi]])  # Eq. (3) in (1,tau).
    swap = sp.Matrix([[0,1],[1,0]])
    paper_row = (swap*source_f*swap).row(1)
    assert (rydberg-paper_row.H*paper_row).applyfunc(sp.simplify) == sp.zeros(2)
    plus = sp.Matrix([1,1])/sp.sqrt(2)
    minus = phase*plus
    def checked_labels(effect, plus_formula, minus_formula):
        values = [effect[0,0],effect[1,1],(plus.H*effect*plus)[0],
                  (minus.H*effect*minus)[0],sp.trace(effect)/2]
        labels = ["1/phi","1/phi^2",plus_formula,minus_formula,"1/2"]
        for measured, formula in zip(values,labels):
            expected = sp.sympify(formula,locals={"phi":exact_phi})
            assert sp.simplify(measured-expected) == 0
        return labels
    low, high = "1/2-phi^(-3/2)", "1/2+phi^(-3/2)"
    phi = (1+5**0.5)/2
    p = 1/phi**2
    assert abs(p-(1-p)**2)<1.e-14
    sizes = {}
    for n in (5,6,8):
        states = [x for x in product((0,1),repeat=n) if all(not(x[j] and x[j-1]) for j in range(n))]
        index = {x:j for j,x in enumerate(states)}
        h = np.zeros((len(index),len(index)))
        golden = np.zeros_like(h)
        for x,col in index.items():
            h[col,col] = (3/phi-p)*sum(x)-phi*sum(q*x[(j+2)%n] for j,q in enumerate(x))
            for j,q in enumerate(x):
                before,after = x[j-1],x[(j+1)%n]
                if before == after == 0:
                    row = index[x[:j]+(1-q,)+x[j+1:]]
                    h[row,col] -= phi**-1.5
                    golden[col,col] -= (1/phi,p)[q]
                    golden[row,col] -= phi**-1.5
                if before == after == 1:
                    golden[col,col] -= 1
        assert np.max(np.abs(h-golden-n/phi*np.eye(len(index)))) < 2.e-14
        sizes[n] = len(index)
    return dict(path_count=len(paths), boundary_coefficients={"00":"(1-p)^2","01":"p","10":"p","11":"zero projector"},
                p="(3-sqrt(5))/2", probabilities=checked_labels(rydberg,high,low),
                probability_convention="Lesanovsky-Katsura Eq. (4) in (tau,1)",
                preparation_order=["tau","1","+","-","mixture"],
                report_probabilities=checked_labels(report,low,high),
                periodic_rydberg_dimensions=sizes, rydberg_check_tolerance="2e-14 in J units")


if __name__ == "__main__":
    tomo,contexts = encode_examples()
    paired = overlap()
    moving = running()
    assert sum(1 for _ in fixed_sector()) == 100
    assert all(paired[meter]["noncommuting_inputs"] == 0 for meter in paired)
    assert moving["joined"]["01"]["right=1/4;right_then_left=0"] == 1
    print(json.dumps(dict(named_tomography=tomo, matched_exteriors=contexts,
                          prepared_sector_size=100, adjacent=paired, consecutive_full_steps=moving,
                          equal_mask_counterexample=equal_mask_counterexample(), donor_control=donor()),indent=2))
