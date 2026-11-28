"""Exact finite checks for the stated registers; run with Python 3 and SymPy."""
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
import json

import sympy as sp

HERE = Path(__file__).resolve().parent
ANALYSIS = HERE.parent
MIRROR = ANALYSIS / "MIRROR_PARTNERS_REVIEW_20261128"
H6 = MIRROR / "r140_bridge/runs/46147740174"


def read(path):
    return json.loads(path.read_text())


def cycles(p):
    seen = set()
    sizes = []
    for start in range(len(p)):
        if start not in seen:
            x, length = start, 0
            while x not in seen:
                seen.add(x)
                x, length = p[x], length + 1
            assert x == start
            sizes.append(length)
    return dict(sorted(Counter(sizes).items()))


def compose(p, q):
    return tuple(p[i] for i in q)


def generated_order(gens):
    identity = tuple(range(len(gens[0])))
    seen, todo = {identity}, [identity]
    while todo:
        p = todo.pop()
        for g in gens:
            element = compose(g, p)
            if element not in seen:
                seen.add(element)
                todo.append(element)
    return len(seen)


def one_particle(m):
    # In mirror-transferred coordinates, 0 denotes type a1 and 1 type b2.
    # The negative sector uses their actual C-prime images.
    states = list(product(range(2), range(2), range(2), range(m)))
    lookup = {x: j for j, x in enumerate(states)}

    def tau(t, i, power):
        return (i + (2*t - 1)*power) % m

    def image(x, op):
        sign, sheet, t, i = x
        if op == 'F':
            return sign, 1-sheet, t, tau(t, i, sheet)
        if op == 'T':
            return sign, sheet, 1-t, tau(1-t, i, -sheet)
        if op == 'C':
            return 1-sign, sheet, t, i
        if op == 'L':
            return sign, 1-sheet, 1-t, tau(1-t, -i-(1-t), sheet)
        raise ValueError(op)

    maps = {op: tuple(lookup[image(x, op)] for x in states) for op in 'FTCL'}
    def matrix(p):
        return sp.eye(len(p))[:, list(p)]
    # Target row is the position of the symmetrized (a_-j,b_j) pair.
    w = sp.zeros(4*m, 8*m)
    for j, (sign, sheet, t, i) in enumerate(states):
        w[(2*sign+sheet)*m+((i if t else -i) % m), j] = 1
    return maps, matrix(maps['L']), w


def check_registers():
    archive = read(H6 / 'register_bridge.json')
    exact = archive['exact_matrices']
    results = []
    for m in (2, 3, 4, 5, 6):
        g, L, w = one_particle(m)
        F, T, C, flip = (g[k] for k in 'FTCL')
        ident = tuple(range(len(F)))
        assert cycles(F) == {2*m: 4}
        assert all(compose(p, p) == ident for p in (T,C,flip))
        assert compose(T,compose(F,compose(T,F))) == ident
        assert all(compose(x,y)==compose(y,x) for x,y in
                   [(F,C),(T,C),(flip,C),(flip,F),(flip,T)])
        order = generated_order(tuple(g.values()))
        assert order == 16*m
        # Each (sector,sheet) block is independent; strip the row normalization.
        block = w[:m,:2*m]
        second = (w*L)[m:2*m,:2*m]
        rank_second = block.col_join(second).rank()
        bit_charge = sp.diag(*([1]*m+[-1]*m))
        rank_charge = block.col_join(block*bit_charge).rank()
        assert (rank_second,rank_charge)==(2*m-1,2*m)
        assert block.col_join(second)*bit_charge.diagonal().T == sp.zeros(2*m,1)
        if m==3:
            for op,key in [('F','F_full'),('T','T_full'),('C','C_prime_full')]:
                assert list(g[op])==exact[key]['column_targets']
            raw = sp.zeros(12,24)
            for i,j,val in exact['W_full']['entries']:
                assert val=='sqrt(2)/2'
                raw[i,j]=1
            assert raw==w and raw*raw.T==2*sp.eye(12)
            q = sp.diag(*(z['q'] for z in archive['charges_on_full_basis']))
            d = sp.diag(*(z['d_q1_minus_q2'] for z in archive['charges_on_full_basis']))
            assert w*q*w.T==sp.zeros(12)
            assert w*d==(w*d*w.T/2)*w
            assert w.col_join(w*L).rank()==20 and w.col_join(w*q).rank()==24
        results.append(dict(m=m,states=8*m,F_cycles=cycles(F),generated_order=order,
                            block_ranks_W_WL_Wq=[m,rank_second,rank_charge]))
    return results


def check_histories():
    h = read(H6 / 'history_bridge.json')
    assert (h['geometry']['history_count'], h['geometry']['endpoint_count']) == (92,40)
    rev = (ANALYSIS/'ADD_NEIGHBOR_SYNTHESIS_20261117/bit_rule/review/REVISION.md').read_text()
    totals = {}
    for tag, values in [('Плоский перенос',['-1/96','-1/384','-1/384','-1/64']),
                        ('H6',['-1/96','1/768','1/768','-1/128'])]:
        row = next(s for s in rev.splitlines() if s.startswith('| '+tag+',') and 'phi=0' in s)
        assert [s.strip().strip('$') for s in row.split('|')[2:-1]] == values
        a,b,c,total = map(Fraction,values)
        assert a+b+c==total
        totals[tag] = [str(total),str(Fraction(1,64)+total)]
    cases = []
    for case in h['field_cases']:
        a,b = map(Fraction, case['selected_pair']['s'])
        phi = case['phase_after_first_step_L3']
        assert phi in ('0','pi/2')
        val = (-a if phi=='0' else b)/64
        pair = case['selected_pair']
        assert (val,Fraction(1,64)+val) == (Fraction(pair['I2']),Fraction(pair['P19']))
        cases.append([case['preparation'],phi,str(val),pair['P19']])
    phase_control = h['field_cases'][-1]
    assert phase_control['wrong_same_M_selected_pair']['I2']=='1/128'
    assert phase_control['wrong_same_M_selected_pair']['P19']=='3/128'
    observer = h['observer_controls']
    assert observer['d_record_retains_within_partner_I2']=='-1/128'
    assert observer['complete_arm_record_I2']=='0'
    M = sp.eye(3)[:,h['field_operator_control']['M']]
    effects = [sp.eye(3),(M+M.T)/2,(M-M.T)/(2*sp.I)]
    rows = sp.Matrix.vstack(*(e.reshape(1,9) for e in effects))
    # Real rank on Hermitian matrices equals the complex rank of Hermitian effects.
    ranks = [rows[:i,:].rank() for i in (1,2,3)]
    assert ranks==[1,2,3]
    donor = ANALYSIS/'R141_RIEMANN_CORPUS/donor_replay'
    length_ranks = [sp.Matrix([[sp.Rational(x) for x in row] for row in step['length_coefficients']]).rank()
                    for step in read(donor/'results.json')['time']]
    assert length_ranks==[2]*6+[3,4]
    inter = read(donor/'followup.json')['intermediate']
    assert inter['joint_rank']==inter['discarded_first_rank']==3
    return dict(archived_geometry=[92,40],joint_sums_I2_P19=totals,phase_cases=cases,
                archived_wrong_continuation=['1/128','3/128'],endpoint19_ranks=ranks,
                qutrit_Hermitian_kernel=9-ranks[-1],independent_sector_effects=2*ranks[-1],
                arbitrary_paired_Hermitian_kernel=36-2*ranks[-1],donor_length_ranks=length_ranks)


def check_words():
    def count(w,pattern):
        return sum(all(w[(i+j)%len(w)]==v for j,v in enumerate(pattern)) for i in range(len(w)))
    def trace(w):
        eye=sp.eye(len(w))
        shift=eye[:,list(range(1,len(w)))+[0]]
        p1,p2=[sp.diag(*(int(c==s) for c in w)) for s in '12']
        return int(sp.trace(p1*shift*p2*shift*p1*shift*p2*(shift.T**3)))
    samples = ['21210000','00121221','22121001','111111221212222222112121','111112111121222221222212']
    out={}
    for w in samples:
        r=trace(w)
        assert r==count(w,'2121')
        assert trace(w[::-1])==count(w,'1212')
        out[w]=[r,count(w,'1212')]
    # Distinguish det(I+K) under spatial reversal from the odd mask statistic.
    words={}
    for w in ('001011','001101','010111','011011'):
        eye=sp.eye(len(w))
        shift=eye[:,list(range(1,len(w)))+[0]]
        mask=sp.diag(*(int(c) for c in w))
        b=mask*(shift-eye)*mask
        K=b*b.T
        words[w]=[int((eye+K).det()),count(w,'0101')-count(w,'1010')]
    assert [words[x][0] for x in words]==[10,10,26,25]
    assert words['001011'][1]==-words['001101'][1]!=0
    return dict(trace_2121_and_reversed=out,det_and_N0101_minus_N1010=words)


def check_parent_runs():
    import runpy
    import subprocess
    import sys

    galois=runpy.run_path(str(MIRROR/'galois_bridge/check.py'))
    got=galois['run'](ANALYSIS.parent)
    saved=read(MIRROR/'galois_bridge/runs/46150140935/checks.json')
    # JSON normalization only converts tuples to lists.
    assert json.loads(json.dumps(got))==saved
    donor=ANALYSIS/'R150_R132_SPECTRAL_BRIDGE_20261126/scale_closure/r141_grok_samefree_20261127'
    states=json.loads(subprocess.check_output([sys.executable,str(donor/'replay.py')]))['states']
    def key(row):
        return (row['R'],row['calibration'],row['kind'],row['theta']==0,row['edge'])
    keyed={key(row):row for row in states}
    assert len(keyed)==len(states)==96
    columns=[(True,'lower',['E','Pp','qhat','Rring','Rmask']),
             (True,'upper',['E','Pp']), (False,'lower',['E','Pp']), (False,'upper',['E','Pp'])]
    deltas=[]
    for case in read(donor/'RESULTS.json')['samefree']['calibrations']:
        for kind in ('out','in'):
            values=[keyed[(case['R'],case['mode'],kind,zero,edge)][col]
                    for zero,edge,cols in columns for col in cols]
            assert len(values)==len(case[kind])==11
            deltas.extend(abs(x-y) for x,y in zip(values,case[kind]))
    assert len(deltas)==264 and max(deltas)<5e-7
    return dict(mod4_matches_archived_output=True,samefree_states=len(states),
                scalar_comparisons=len(deltas),max_abs_rounded_archive_error=format(max(deltas),'.3g'))


def main():
    payload = dict(one_particle=check_registers(), R140=check_histories(),words=check_words(),
                   parent_replays=check_parent_runs())
    print(json.dumps(payload,ensure_ascii=False,indent=2))

if __name__=='__main__':
    main()
