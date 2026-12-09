"""Exact finite register dynamics and a dimensionless Aharonov–Elitzur comparison."""
import csv
import hashlib
import json
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

from inputs.graph_engine import named, transport, forward

ROOT = Path(__file__).resolve().parent
IN = ROOT / "inputs"
OUT = ROOT / "results"
A = (3,3,3,2,2,2,2,2)
B = (2,2,2,2,3,3,3,2)


def csv_write(name, rows):
    with (OUT/name).open("w", newline="", encoding="utf-8") as file:
        w = csv.DictWriter(file, fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)


def root(graph):
    return min(graph[k:]+graph[:k] for k in range(len(graph)))


def freeze(node):
    return tuple(map(freeze, node)) if isinstance(node, list) else node


@lru_cache(None)
def moves(graph):
    return root(transport(graph, 2)), root(forward(graph, (1,-1)))


def gate(length, index):
    if length == 2:
        return (index+1) % 3
    if length == 3:
        return -index % 3
    return index


def fixed_histories():
    # c=(1,1,0)/sqrt(2). Track the two occupied basis coordinates of each arm.
    a = b = (0, 1)
    rows = []
    for n in range(9):
        eta = F(len(set(a) & set(b)), 2)
        rows.append(dict(step=n, A=" ".join(map(str, a)), B=" ".join(map(str, b)), eta=eta))
        if n < 8:
            a = tuple(gate(A[n], i) for i in a)
            b = tuple(gate(B[n], i) for i in b)
    assert [r["eta"] for r in rows] == [1,F(1,2),F(1,2),F(1,2),F(1,2),1,F(1,2),F(1,2),F(1,2)]
    csv_write("H6_prefix.csv", rows)
    return rows


def duration_markers():
    # Two distinct extensions of #255. The same external control drives I/M
    # on a reused register or on a fresh copy at each tick. No length readout.
    initial = (0,1)
    occupied = initial
    fresh = F(1)
    rows = []
    for n in range(10):
        reuse = F(len(set(initial) & set(occupied)),2)
        rows.append(dict(tick=n, same_register=reuse, fresh_registers=fresh,
                         P3_same=(64+3*reuse)/208, P3_fresh=(64+3*fresh)/208))
        occupied = tuple(gate(2,i) for i in occupied)
        fresh *= F(1,2)
    assert [r["same_register"] for r in rows[:4]] == [1,F(1,2),F(1,2),1]
    assert next(r["tick"] for r in rows if r["fresh_registers"] <= F(1,3)) == 2
    csv_write("duration_markers.csv", rows)


def evolve(start):
    # Gaussian integer numerators throughout. Denominator at layer k is 2**k sqrt(2).
    x = root(named((1,2,0)))
    layers = [{(x,0):(1,0), (x,1):(1,0)}]
    for k in range(1,9):
        new = {}
        for (graph, i), (a,b) in layers[-1].items():
            for out, sign in zip(moves(graph), (-1,1)):
                target = (out, gate(len(out), i) if k >= start else i)
                r, s = new.get(target, (0,0))
                new[target] = r+a-sign*b, s+b+sign*a
        layers.append({key:z for key,z in new.items() if z != (0,0)})
    return layers


def product(layers, s, t, length=None):
    real = imag = 0
    for (graph,i), (a,b) in layers[s].items():
        if length is not None and len(graph) != length:
            continue
        c, d = layers[t].get((graph,i),(0,0))
        real += a*c + b*d
        imag += a*d - b*c
    den = 2**(1+s+t)
    return F(real, den), F(imag, den)


def check_archived_fields(layer):
    ends = json.loads((IN/"HISTORIES.json").read_text())["named_endpoints"]
    expected = json.loads((IN/"h6_step8_fields.json").read_text())
    assert len(ends) == len(expected) == 40
    assert {g for g, _ in layer} <= set(map(freeze, ends))
    for j, field in expected:
        for i, z in enumerate(field):
            calculated = layer.get((freeze(ends[j]),i),(0,0))
            assert tuple(F(n,256) for n in calculated) == tuple(map(F,z))


def postselection():
    rows = []
    for label, start in (("no_H6",9),("H6_from_start",1),("H6_from_step5",5)):
        layers = evolve(start)
        assert all(product(layers,k,k) == (1,0) for k in range(9))
        if start == 1:
            check_archived_fields(layers[-1])
        for n in range(1,7):
            p, a, b = [product(layers,k,k,3)[0] for k in (n,n+1,n+2)]
            g, gi = product(layers,n+1,n+2)
            q, qi = product(layers,n+1,n+2,3)
            diag = 9*a+4*b
            slope = 12*(p*g-q)
            root_at = (13*p-diag)/slope if slope else ""
            rows.append(dict(model=label, input_step=n, P_in=p, P_one=a, P_two=b,
                             global_re=g, global_im=gi, length3_re=q, length3_im=qi,
                             recorded=diag/13, coherent=(diag-12*q)/(13-12*g),
                             critical_external_overlap=root_at))
    csv_write("time_control.csv", rows)
    at4 = [r for r in rows if r["input_step"]==4]
    assert [r["critical_external_overlap"] for r in at4] == [F(1,3),F(2,3),F(16,39)]
    assert [r["coherent"] for r in at4] == [F(67,208),F(131,416),F(131,410)]
    assert at4[0]["length3_im"]==F(1,64) and at4[1]["length3_im"]==F(1,128)
    assert at4[1]["coherent"]-at4[1]["P_in"]==F(1,416)
    return at4


def bisect(func, lo, hi):
    lo, hi = D(lo), D(hi)
    assert func(lo)>0 and func(hi)<0
    for _ in range(155):
        x = (lo+hi)/2
        if func(x)>0:
            lo=x
        else:
            hi=x
    return (lo+hi)/2


def atomic_comparison():
    # All times in units of 1/Lambda, r=g/Lambda=Gamma/(2 Lambda).
    # Eq. (15) evaluated independently using high-precision real arithmetic.
    rows = []
    archived = list(csv.DictReader((IN/"ae_crossovers.csv").open()))
    with localcontext() as ctx:
        ctx.prec = 100
        delta = D("1e-18")
        for record in archived:
            bandwidth = D(record["Lambda_over_Gamma"])
            ratio = D(record["t_over_tau0"])
            r = 1/(2*bandwidth)
            def survival(x):
                x = abs(x)
                return ((-r*x).exp()-r*(-x).exp())/(1-r)
            def gain(x):
                duration = ratio*x
                slope = (1+1/ratio)/delta
                c, d = (1+slope)/2, (1-slope)/2
                amplitude = c*survival(x+(1-delta)*duration) + d*survival(x+(1+delta)*duration)
                norm = 1+2*c*d*(survival(2*delta*duration)-1)
                return amplitude**2/norm-survival(x)**2
            xstar = bisect(gain, "0.01", "3")
            assert abs(xstar-D(record["tau0_star_over_tauc"])) < D("6e-17")
            k_one_third = D(3).ln()/(1+r)
            k_two_thirds = (D(3)/2).ln()/(1+r)
            cell = bisect(lambda x: survival(x)-D(1)/3, 0, 4*bandwidth)
            # K(t) is fixed separately by its exact Volterra transform.
            # Laplace-domain checks use dimensionless rates r,1.
            for s in map(D, ("0.1","1.7","12")):
                ahat = (1/(s+r)-r/(s+1))/(1-r)
                assert abs(1/ahat-s-r/(s+1+r)) < D("1e-95")
            assert abs((-(1+r)*k_one_third).exp()-D(1)/3) < D("1e-97")
            row=dict(Lambda_over_Gamma=bandwidth, T_over_tau0=ratio,
                     age_at_AE_crossing=xstar, difference_from_archive=xstar-D(record["tau0_star_over_tauc"]),
                     kernel_time_1over3=k_one_third, kernel_time_2over3=k_two_thirds,
                     cell_overlap_time_1over3=cell, one_minus_cell_overlap_at_AE_crossing=1-survival(2*delta*ratio*xstar))
            rows.append({k:format(v,'.20g') for k,v in row.items()})
    csv_write("AE_times_in_tau_c.csv", rows)
    return rows


def main():
    OUT.mkdir(exist_ok=True)
    for name, sha in (("HISTORIES.json","6b0c85bf5cc008cf21442dcd6fb4777155dc079f"),
                      ("graph_engine.py","f60f2f07bdedaac5ecd8557bb4b85b08d9d7b951")):
        b=(IN/name).read_bytes()
        assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==sha
    print("H6 prefix", [str(row["eta"]) for row in fixed_histories()])
    duration_markers()
    for r in postselection():
        print(r["model"], r["coherent"], r["critical_external_overlap"])
    for r in atomic_comparison():
        if D(r["Lambda_over_Gamma"]) == 10000:
            print(r)


if __name__ == "__main__":
    main()
