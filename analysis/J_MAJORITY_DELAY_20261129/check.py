#!/usr/bin/env python3
"""Finite, reproducible checks for J-majority delay; proofs are in THEOREMS.md.

Run: python3 analysis/J_MAJORITY_DELAY_20261129/check.py
An integer-bit majority implementation is checked against a separate tuple rule
oracle. Infinity is certified by an actual repeated state, never by a timeout.
No random samples, network, external jobs, or physical units are used.
"""
from __future__ import annotations
import argparse
from collections import Counter, defaultdict
from datetime import datetime, timezone
import hashlib
import itertools as it
import json
import math
import os
from pathlib import Path
import platform
import sys
import time

BASE_SHA = 'f5afe7aaaf12f8569cd6b99eaf16d5c8797cef87'
EVEN_LENGTHS = tuple(range(6, 21, 2))
Word = tuple[int, ...]


def bits(w: Word) -> str:
    return ''.join(map(str, w))


def word(s: str) -> Word:
    return tuple(map(int, s))


def J(w: Word) -> Word:
    return tuple(1 - b for b in reversed(w))


def I(w: Word) -> Word:
    return tuple(1 - b for b in w)


def step(w: Word, rule: int = 232) -> Word:
    n = len(w)
    return tuple((rule >> (4*w[i-1]+2*w[i]+w[(i+1) % n])) & 1 for i in range(n))


def majority_int(x: int, n: int) -> int:
    mask = (1 << n)-1
    a = ((x << 1) & mask) | (x >> (n-1))
    c = (x >> 1) | ((x & 1) << (n-1))
    return (a & x) | (x & c) | (a & c)


def balance(w: Word) -> int:
    return 2*sum(w)-len(w)


def walls(w: Word) -> int:
    return sum(a != b for a, b in zip(w, w[1:]+w[:1]))


def walls_int(x: int, n: int) -> int:
    return (x ^ (((x << 1) & ((1 << n)-1)) | (x >> (n-1)))).bit_count()


def pairs(w: Word) -> tuple[int, int, int, int]:
    c = Counter(zip(w, w[1:]+w[:1]))
    return c[0,0], c[0,1], c[1,0], c[1,1]


def runs(w: Word, bit: int = 1) -> tuple[int, ...]:
    # A full ring has a closed component, encoded by (-n,), unlike an open run.
    if all(b == bit for b in w):
        return (-len(w),)
    if not any(b == bit for b in w):
        return ()
    k = next(i for i, b in enumerate(w) if b != bit)
    out, run = [], 0
    for b in w[k:]+w[:k]:
        if b == bit:
            run += 1
        elif run:
            out.append(run)
            run = 0
    if run:
        out.append(run)
    return tuple(sorted(out))


def fib(n: int) -> int:
    a, b = 0, 1
    for _ in range(n):
        a, b = b, a+b
    return a


def determinant(w: Word) -> int:
    rs = runs(w)
    if rs and rs[0] < 0:
        a, b = 2, 1
        for _ in range(2*len(w)):
            a, b = b, a+b
        return a-2
    return math.prod(fib(2*r+1) for r in rs)


def cycle(w: Word, rule: int = 232) -> dict:
    seen, trajectory = {}, []
    while w not in seen:
        seen[w] = len(trajectory)
        trajectory.append(w)
        w = step(w, rule)
    return {'cycle_start': seen[w], 'period': len(trajectory)-seen[w],
            'trajectory': [bits(s) for s in trajectory]}


def tau_reader(w: Word, reader, rule: int = 232) -> int | None:
    x, y, seen, t = w, J(w), set(), 0
    while (x, y) not in seen:
        if reader(x) != reader(y):
            return t
        seen.add((x, y))
        x, y, t = step(x, rule), step(y, rule), t+1
    return None


def exhaustive(n: int) -> dict:
    started = time.perf_counter()
    counts = Counter()
    witnesses = {}
    infinite_cycles = Counter()
    max_cycle_entry = 0
    checked_hidden_transitions = 0
    for positions in it.combinations(range(n), n//2):
        initial = sum(1 << i for i in positions)
        x, seen, trace, t = initial, {}, [], 0
        while x.bit_count()*2 == n and x not in seen:
            seen[x] = t
            trace.append(x)
            x, t = majority_int(x, n), t+1
        if x.bit_count()*2 != n:
            counts[str(t)] += 1
            witnesses.setdefault(str(t), format(initial, f'0{n}b'))
            assert t <= n//4-1
            assert walls_int(initial, n) <= n-4
            assert walls_int(trace[-1], n) >= 4
            for a, b in zip(trace, trace[1:]):
                assert walls_int(a, n)-walls_int(b, n) >= 4
                checked_hidden_transitions += 1
        else:
            counts['infinity'] += 1
            period = t-seen[x]
            infinite_cycles[str(period)] += 1
            max_cycle_entry = max(max_cycle_entry, seen[x])
            assert period in (1, 2)
    balanced = math.comb(n, n//2)
    assert sum(counts.values()) == balanced
    fixed = 1 << (n//2)
    assert counts['infinity'] >= fixed
    for k, v in counts.items():
        if k != 'infinity':
            assert v % 2 == 0
    maximum = max((int(k) for k in counts if k != 'infinity'), default=0)
    assert maximum == n//4-1
    orbits = {'0': (2**n-balanced)//2}
    orbits.update({k: v//2 for k, v in counts.items() if k != 'infinity'})
    orbits['infinity'] = (counts['infinity']-fixed)//2
    assert sum(orbits.values()) == (2**n-fixed)//2
    return {'n': n, 'all_words': 2**n, 'balanced_words': balanced,
            'initially_distinguishable_words_tau_0': 2**n-balanced,
            'balanced_word_tau_histogram': dict(sorted(counts.items())),
            'nontrivial_unordered_J_orbit_histogram': dict(sorted(orbits.items())),
            'J_fixed_words': fixed,
            'maximum_finite_tau_over_all_words': maximum,
            'positive_finite_tau_exists': any(k != 'infinity' for k in counts),
            'witness_by_positive_tau': witnesses,
            'infinite_word_cycle_period_histogram': dict(infinite_cycles),
            'max_cycle_entry_of_infinite_words': max_cycle_entry,
            'finite_hidden_transitions_wall_drop_at_least_4': checked_hidden_transitions,
            'wall_seconds': time.perf_counter()-started}


def identity_checks() -> dict:
    checked, probes = 0, 0
    component_words, component_time_checks = 0, 0
    for n in range(3, 13):
        for w in it.product((0, 1), repeat=n):
            v = step(w)
            x = int(bits(w), 2)
            assert format(majority_int(x, n), f'0{n}b') == bits(v)
            q, b, W = pairs(w), balance(w), walls(w)
            assert q[3]-q[0] == b
            assert q[1] == q[2] == W//2
            assert q == ((n-W-b)//2, W//2, W//2, (n-W+b)//2)
            assert pairs(J(w)) == (q[3], q[1], q[2], q[0])
            assert (pairs(w) == pairs(J(w))) == (b == 0)
            assert step(J(w)) == J(v)
            assert runs(J(w)) == runs(w, 0)
            s0 = sum(w[i] == 0 and w[i-1] == w[(i+1)%n] == 1 for i in range(n))
            s1 = sum(w[i] == 1 and w[i-1] == w[(i+1)%n] == 0 for i in range(n))
            assert balance(v) == b + 2*(s0-s1)
            e = tuple(w[i] ^ w[(i+1)%n] for i in range(n))
            ev = tuple(v[i] ^ v[(i+1)%n] for i in range(n))
            predicted = tuple(e[i] & (1 ^ e[i-1] ^ e[(i+1)%n]) for i in range(n))
            assert ev == predicted
            nontrivial_components = 0 if all(e) else sum(r >= 2 for r in runs(e))
            assert walls(v) == W-2*nontrivial_components
            assert walls(v) <= W
            if n <= 10 and not all(e):
                # Each initial even wall component contributes epsilon per step
                # until its half-length expires; do not infer this from a bound.
                even_components = []
                for start in range(n):
                    if e[start] and not e[start-1]:
                        length = 1
                        while e[(start+length) % n]:
                            length += 1
                        if length % 2 == 0:
                            even_components.append((length//2, 2*w[start]-1))
                x_word = w
                for t in range(n//2+1):
                    predicted_balance = b+2*sum(epsilon*min(t,radius) for radius,epsilon in even_components)
                    assert balance(x_word) == predicted_balance
                    component_time_checks += 1
                    x_word = step(x_word)
                component_words += 1
            if n <= 8:
                # Compute the gap determinant independently from gap lengths.
                gap = runs(w, 0)
                if gap and gap[0] < 0:
                    a, c = 2, 1
                    for _ in range(2*n):
                        a, c = c, a+c
                    expected = a-2
                else:
                    expected = math.prod(fib(2*r+1) for r in gap)
                assert determinant(J(w)) == expected
            if n <= 7:
                for i, b0 in enumerate(w):
                    if b0 == 0:
                        a = list(w); a[i] = 1; a = tuple(a)
                        d = list(J(w)); d[n-1-i] = 0; d = tuple(d)
                        assert J(a) == d
                        assert determinant(a) == determinant(J(d))
                        probes += 1
            checked += 1
    return {'n_range': [3, 12], 'words': checked, 'independent_integer_tuple_agreement': True,
            'Q_balance_wall_and_covariance_identities': True,
            'wall_local_rule': 'e_i_new = e_i * (1 XOR e_(i-1) XOR e_(i+1))',
            'wall_count_identity': 'W_new = W - 2 * number(non-full wall runs of length >= 2)',
            'singleton_balance_identity': True,
            'even_component_balance_formula': 'B(F^t w) = B(w) + 2 sum_j epsilon_j min(t, L_j/2) over even wall components',
            'even_component_balance_formula_n_range': [3, 10],
            'even_component_balance_formula_words': component_words,
            'even_component_balance_formula_time_checks': component_time_checks,
            'even_component_balance_formula_horizon': '0 <= t <= floor(n/2); full alternating rings excluded explicitly',
            'D_J_gap_identity_n_max': 8,
            'probe_word_conjugacy_cases': probes, 'probe_conjugacy_n_max': 7}


def symmetry_checks() -> dict:
    triples = list(it.product((0, 1), repeat=3))
    classes = {k: [] for k in ('R', 'I_equivariant', 'J', 'I_invariant')}
    for rule in range(256):
        f = lambda a, b, c: (rule >> (4*a+2*b+c)) & 1
        predicates = {
            'R': all(f(a,b,c) == f(c,b,a) for a,b,c in triples),
            'I_equivariant': all(f(a,b,c) == 1-f(1-a,1-b,1-c) for a,b,c in triples),
            'J': all(f(a,b,c) == 1-f(1-c,1-b,1-a) for a,b,c in triples),
            'I_invariant': all(f(a,b,c) == f(1-a,1-b,1-c) for a,b,c in triples)}
        for k, p in predicates.items():
            if p: classes[k].append(rule)
        for n in (5, 6, 7):
            globally = True
            for w in it.product((0, 1), repeat=n):
                if step(J(w), rule) != J(step(w, rule)):
                    globally = False
                    break
            assert globally == predicates['J']
    R, Ieq, Js = (set(classes[k]) for k in ('R','I_equivariant','J'))
    assert list(map(len, (R,Ieq,Js))) == [64,16,16]
    assert R & Ieq == R & Js == Ieq & Js
    classes['all_three'] = sorted(R & Ieq)
    classes['J_only'] = sorted(Js-(R | Ieq))
    classes['I_only'] = sorted(Ieq-(R | Js))
    classes['none_R_I_J'] = sorted(set(range(256))-(R | Ieq | Js))
    assert classes['J_only'] == [29,57,71,99,156,184,198,226]
    assert len(classes['none_R_I_J']) == 176
    assert not set(classes['I_invariant']) & Ieq
    return {'classes': classes, 'counts': {k:len(v) for k,v in classes.items()},
            'local_global_J_mismatches_on_n_5_6_7': 0,
            'note': 'Centralizers of the rule, not the 88 orbits of rule tables.'}


def family_checks() -> list[dict]:
    rows = []
    for q in range(8):
        base = '11'+'0'+'10'*q+'11'+'00'+'10'*q+'0'
        for suffix in ('', '01'):
            w = word(base+suffix)
            c = cycle(w)
            trajectory = [word(s) for s in c['trajectory']]
            assert tau_reader(w, pairs) == q+1
            assert [balance(s) for s in trajectory] == [0]*(q+1)+[2]
            assert [walls(s) for s in trajectory] == list(range(4*q+4, 3, -4))+[2]
            assert c['cycle_start'] == q+1 and c['period'] == 1
            # In the base family the run profiles first split one step earlier.
            if not suffix:
                assert tau_reader(w, runs) == q
                # Stated word formula is exact in this fixed labeling.
                for t in range(q):
                    formula = '1'*(t+2)+'0'+'10'*(q-t)+'1'*(t+2)+'0'*(t+2)+'10'*(q-t-1)+'1'+'0'*(t+2)
                    assert bits(trajectory[t]) == formula
                assert bits(trajectory[q]) == '1'*(q+2)+'0'+'1'*(q+2)+'0'*(2*q+3)
                assert bits(trajectory[q+1]) == '1'*(2*q+5)+'0'*(2*q+3)
            rows.append({'q': q, 'suffix': suffix, 'n':len(w), 'word':bits(w),
                         'tau_pair':q+1, 'tau_active_profile':tau_reader(w, runs),
                         'balance_trace':[balance(s) for s in trajectory],
                         'wall_trace':[walls(s) for s in trajectory],
                         'cycle_start':c['cycle_start'],'period':c['period'],
                         'trajectory':c['trajectory']})
    return rows


def mirror_profile_checks() -> dict:
    rows = []
    for n in (8,10,12):
        hist = {name:Counter() for name in ('profile','ordered_both','unordered_both')}
        readers = {'profile':runs, 'ordered_both':lambda w:(runs(w),runs(w,0)),
                   'unordered_both':lambda w:tuple(sorted((runs(w),runs(w,0))))}
        for w in it.product((0,1),repeat=n):
            if w >= J(w): continue
            for name, reader in readers.items():
                t = tau_reader(w,reader)
                hist[name]['infinity' if t is None else str(t)] += 1
        assert hist['profile'] == hist['ordered_both']
        assert len(hist['unordered_both']) == 1 and 'infinity' in hist['unordered_both']
        rows.append({'n':n,'histograms':{k:dict(v) for k,v in hist.items()}})
    assert rows[-1]['histograms']['profile'] == {'0':1814,'1':48,'infinity':154}
    odd = []
    for n in (5,7,9):
        count, collisions = 0, 0
        for w in it.product((0,1),repeat=n):
            if w >= J(w): continue
            count += 1
            c = cycle(w)
            collisions += any(word(s)==J(word(s)) for s in c['trajectory'])
            assert tau_reader(w,pairs) == 0
        assert collisions == 0
        odd.append({'n':n,'nontrivial_J_orbits':count,'state_collisions':collisions,'all_tau_pair_zero':True})
    depths = []
    for n in (6,8,10,12,14):
        ws = [word(format(x,f'0{n}b')) for x in range(1<<n)]
        nxt = [majority_int(x,n) for x in range(1<<n)]
        labels = [pairs(w) for w in ws]
        sizes = [len(set(labels))]
        while True:
            ids = {}
            refined = [ids.setdefault((a,labels[j]),len(ids)) for a,j in zip(labels,nxt)]
            if len(ids) == sizes[-1]: break
            sizes.append(len(ids)); labels = refined
        depths.append({'n':n,'depth':len(sizes)-1,'class_counts':sizes})
    assert [r['depth'] for r in depths] == [1,1,2,3,4]
    return {'mirror_orbit_readers':rows,'odd_no_merge':odd,'general_pair_quotient':depths}


def controls() -> dict:
    mapping = []
    for s in ('000101','001001','010111','011011'):
        w = word(s)
        mapping.append({'word':s,'J':bits(J(w)),'D':determinant(w),'D_J':determinant(J(w)),
                        'active_runs':runs(w),'gaps':runs(w,0)})
    assert [(r['D'],r['D_J']) for r in mapping] == [(4,26),(4,25),(26,4),(25,4)]
    a = word('000111'); act = (1,)+a[1:]; deletion = J(act)
    assert determinant(act) == 34 and determinant(deletion) == 5
    probes = []
    for s in ('000101','001001'):
        w = word(s); vals=[]
        for i,b in enumerate(w):
            if b == 0:
                v=list(w);v[i]=1;vals.append(determinant(tuple(v)))
        probes.append({'word':s,'activation_D':sorted(vals)})
    assert [r['activation_D'] for r in probes] == [[8,10,10,13],[10,10,10,10]]
    fiber = defaultdict(list)
    for w in it.product((0,1),repeat=8):
        if (runs(w),runs(w,0)) != ((1,1,2),(1,1,2)): continue
        canon=min([w[i:]+w[:i] for i in range(8)]+[w[::-1][i:]+w[::-1][:i] for i in range(8)])
        fiber[bits(canon)].append(w)
    fiber_rows=[]
    for s,ws in sorted(fiber.items()):
        fiber_rows.append({'bracelet':s,'words':len(ws),'J_fixed_words':sum(w==J(w) for w in ws),
                           'current_pairs':pairs(ws[0]),'next_pairs':pairs(step(ws[0])),
                           'D':determinant(ws[0])})
    assert [r['words'] for r in fiber_rows] == [16,8]
    assert [r['next_pairs'] for r in fiber_rows] == [(2,2,2,2),(3,1,1,3)]
    w666 = word(format(666,'b'))
    cycles = {str(rule):cycle(w666,rule) for rule in (232,90,110)}
    assert [(r['cycle_start'],r['period']) for r in cycles.values()] == [(3,1),(1,6),(4,25)]
    assert all(J(word(s)) == word(s) for s in cycles['232']['trajectory'])
    recursive=[];w=(0,)
    claimed={1:'011',2:'0110001',3:'011000110111001',4:'0110001101110010011000100111001'}
    for k in range(7):
        assert len(w)==2**(k+1)-1 and balance(w)==(-1)**(k+1)
        assert [i for i,(a,b) in enumerate(zip(w,J(w))) if a!=b] == [len(w)//2]
        if k in claimed: assert bits(w)==claimed[k]
        ds=[];x=w
        for _ in range(40):
            ds.append(sum(a!=b for a,b in zip(x,J(x))));x=step(x)
        assert set(ds) <= {1,3}
        recursive.append({'k':k,'length':len(w),'balance':balance(w),'word':bits(w),
                          'd_J_initial':1,'d_J_first_40':ds,'tau_pairs':tau_reader(w,pairs)})
        b=int(balance(w)<0);w=w+(b,)+J(w)
    d=word('00101101')
    near=sorted((sum(a!=b for a,b in zip(d,w)),bits(w)) for w in it.product((0,1),repeat=8) if J(w)==w)
    assert near[:4]==[(2,'00001111'),(2,'00101011'),(2,'01001101'),(2,'01101001')]
    negative_padding=[]
    for k in range(1,13):
        s='0'*k+'1'+'0011010'+'1'*k
        g=word(s); t=tau_reader(g,pairs)
        assert len(g)==2*k+8 and balance(g)==0
        assert t == (None if k==1 else 2)
        c=cycle(g)
        negative_padding.append({'k':k,'n':len(g),'word':s,'tau_pair':t,
                                 'tau_infinite':t is None,'cycle_start':c['cycle_start'],
                                 'period':c['period'],'trajectory':c['trajectory']})
    witness=word('001001101011'); trace=[]
    for t in range(3):
        trace.append({'t':t,'word':bits(witness),'J_word':bits(J(witness)),
                      'pairs':pairs(witness),'J_pairs':pairs(J(witness))})
        witness=step(witness)
    return {'J_map_D_duality':mapping,'probe_counterexample':{'word':'000111','activate_index':0,
             'D_activation':34,'D_conjugate_deletion':5,'D_J_conjugate_deletion':34},
            'activation_probes':probes,'n8_interleaving_fiber':fiber_rows,
            'n12_tau2_witness':trace,
            'word_666':{'word':bits(w666),'J_fixed':J(w666)==w666,'pairs':pairs(w666),
                        'profile':runs(w666),'cycles':cycles},
            'balanced_recursion':recursive,'nearest_J_fixed_to_00101101':near[:4],
            'negative_padding_family':negative_padding}


def graph_control() -> dict:
    import numpy as np
    A=np.zeros((13,13),dtype=int)
    for base in (0,6):
        for i in range(6):
            u,v=base+i,base+(i+1)%6; A[u,v]=A[v,u]=1
    A[12,0]=A[0,12]=A[12,6]=A[6,12]=1
    D=np.diag(A.sum(axis=1));L=D-A
    eig=np.linalg.eigvalsh(L);adj=np.linalg.eigvalsh(A);signless=np.linalg.eigvalsh(D+A)
    colors={0:0};todo=[0]
    while todo:
        u=todo.pop()
        for v in np.flatnonzero(A[u]):
            v=int(v)
            if v not in colors:colors[v]=1-colors[u];todo.append(v)
            else:assert colors[v]!=colors[u]
    sizes=Counter(colors.values())
    assert sorted(sizes.values())==[6,7] and sizes[colors[12]]==7
    assert np.allclose(adj,-adj[::-1]) and np.allclose(eig,signless)
    reference=[0,0.109,0.786,1,1,1.295,2,3,3,3.317,3.539,4.278,4.675]
    assert np.allclose(eig,reference,atol=0.0005,rtol=0)
    return {'nodes':13,'edges':int(A.sum()//2),'port_vertex':12,
            'bipartition':[[v for v in range(13) if colors[v]==c] for c in (0,1)],
            'port_part_size':7,'laplacian_spectrum':eig.tolist(),'trace':int(np.trace(L)),
            'adjacency_spectrum':adj.tolist(),'adjacency_sign_symmetry':True,
            'signless_laplacian_isospectral':True,'shared_node_variant_nodes':11,
            'numerical_library':'numpy '+np.__version__,'regression_precision':0.0005,
            'boundary':'This explicit graph is not identified with the masked R149 operator.'}


def environment() -> dict:
    mem={}
    for p in ('/sys/fs/cgroup/cpu.max','/sys/fs/cgroup/memory.max'):
        try:mem[p]=Path(p).read_text().strip()
        except OSError:mem[p]=None
    return {'python':sys.version,'platform':platform.platform(),'machine':platform.machine(),
            'logical_cpus':os.cpu_count(),'affinity_cpus':len(os.sched_getaffinity(0)) if hasattr(os,'sched_getaffinity') else None,
            'cgroup':mem,'algorithm_threads':1,'integer_arithmetic':'exact arbitrary precision',
            'note':'Local finite mathematical verification; no physical VM job or dimensional calibration.'}


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path,default=Path(__file__).with_name('CHECKS.json'))
    args=parser.parse_args()
    started_at=datetime.now(timezone.utc).isoformat();global_start=time.perf_counter();cpu_start=time.process_time()
    # Explicit uncalibrated probe. Reused below; no duplicate n=14 run.
    calibration=exhaustive(14)
    workload=sum(math.comb(n,n//2) for n in EVEN_LENGTHS if n!=14)
    projected=calibration['wall_seconds']*workload/calibration['balanced_words']
    # Secondary finite controls have different costs; conservative explicit allowance.
    forecast={'created_before_main_run_utc':datetime.now(timezone.utc).isoformat(),
              'calibration_n':14,'calibration_wall_seconds':calibration['wall_seconds'],
              'calibration_balanced_words':calibration['balanced_words'],
              'remaining_balanced_words':workload,
              'exhaustive_central_seconds':projected,'auxiliary_central_seconds':8.0,
              'total_central_seconds':projected+8.0,
              'interval_seconds':[0.3*projected,4*projected+30.0],
              'basis':'Measured n=14 rate times exact balanced-word count; allowance for longer trajectories, source controls and eigensolver import. Bounds are forecasts, not stop limits.'}
    result={'schema_version':1,'base_commit':BASE_SHA,'started_at_utc':started_at,
            'status':'RUNNING','scientific_acceptance':False,'environment':environment(),
            'code_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            'definition':{'law':'synchronous majority, Wolfram rule 232, periodic ring',
                          'J':'reverse then bit complement','Q':['N00','N01','N10','N11'],
                          'tau':'first k >= 0 with Q(F^k w) != Q(F^k Jw)',
                          'infinity_certificate':'An actually repeated state while all prior balances were zero.',
                          'n6_note':'No positive finite delay among balanced words; maximum over all finite delays is 0 due to unbalanced preparations.'},
            'forecast':forecast,'calibration':calibration}
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print(json.dumps({'phase':'forecast_saved','forecast':forecast},ensure_ascii=False),flush=True)
    main_start=time.perf_counter()
    rows=[]
    for n in EVEN_LENGTHS:
        row=calibration if n==14 else exhaustive(n);rows.append(row)
        print(json.dumps({'n':n,'histogram':row['balanced_word_tau_histogram'],'maximum':row['maximum_finite_tau_over_all_words']},ensure_ascii=False),flush=True)
    result['exhaustive']=rows
    result['identities']=identity_checks()
    result['symmetries']=symmetry_checks()
    result['families']=family_checks()
    result['reader_comparisons']=mirror_profile_checks()
    result['controls']=controls()
    result['graph13']=graph_control()
    result['status']='PASS'
    main_time=time.perf_counter()-main_start
    result['timing']={'main_wall_seconds':main_time,'calibration_wall_seconds':calibration['wall_seconds'],
                      'cpu_seconds_including_calibration':time.process_time()-cpu_start,
                      'total_wall_seconds_before_final_serialization':time.perf_counter()-global_start,
                      'actual_over_forecast':main_time/forecast['total_central_seconds'],
                      'inside_forecast_interval':forecast['interval_seconds'][0]<=main_time<=forecast['interval_seconds'][1],
                      'note':'Code, checks and internal result construction measured; editorial preparation and publication excluded. Final JSON write follows timer.'}
    result['scope']={'all_words_represented':sum(r['all_words'] for r in rows),
                     'balanced_preparations_enumerated':sum(r['balanced_words'] for r in rows),
                     'positive_finite_preparations':sum(sum(v for k,v in r['balanced_word_tau_histogram'].items() if k!='infinity') for r in rows),
                     'exhaustive_even_lengths':list(EVEN_LENGTHS),'family_q_values':list(range(8)),
                     'claim':'Finite independent verification. General sharpness is proved separately, not inferred from these sizes.'}
    args.output.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print(json.dumps({'status':result['status'],'scope':result['scope'],'timing':result['timing']},ensure_ascii=False),flush=True)


if __name__=='__main__':
    main()
