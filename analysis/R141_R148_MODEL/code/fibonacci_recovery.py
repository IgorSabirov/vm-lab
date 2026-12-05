"""Named-tile recovery experiment and exact all-angle negative controls."""
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product
import json
from math import asin, atan2, cos, pi, sin, sqrt

import numpy as np
import sympy as sp

import mask_pair_meter as native

r, engine, root = native.r, native.r140, native.root
PHI = (1+sqrt(5))/2
TOL = 2e-12


def old_meter():
    z = sp.symbols("z", nonzero=True)  # exp(-2 i theta)
    keep, flip = (1+z)/2, (1-z)/2
    def yes(vec, site):
        out = defaultdict(int)
        for graph, amp in vec.items():
            active = [u for u,_,fine in engine["tiling"](graph) if fine]
            for flags in product((False,True), repeat=len(active)):
                selected = {u for u,b in zip(active, flags) if b}
                mid = engine["flip_named"](graph, selected)
                end = root(r.transport(mid,2))
                if native.record(end,site,"port"):
                    out[end] += amp*keep**(len(active)-len(selected))*flip**len(selected)
        return {g:sp.expand(a) for g,a in out.items() if sp.expand(a) != 0}
    def weight(vec):
        return sp.expand(sum(a*a.subs(z,1/z) for a in vec.values()))
    rows = []
    for words,expected in [((0,0,3,0,3),(2-z**2-z**-2)/16),((0,0,1,3,2),1)]:
        graph = native.named((0,)+words+(0,))
        assert all(native.mask(graph,i)==0 for i in range(1,5))
        assert all(native.flipped(graph,i)==graph for i in (2,3))
        left = yes({graph:sp.S.One},2)
        right = yes(left,3)
        assert weight(left)==1 and sp.expand(weight(right)-expected)==0
        rows.append(dict(words=words, left="1", joint_Laurent=str(weight(right))))
    return rows


def tile_name(j):
    return native.domain(3*j)


def encode(bits):
    graph = []
    for j,bit in enumerate(bits):
        if bit:
            graph.extend(((native.atom(3*j),1),(native.atom(3*j+1),2)))
        else:
            graph.append((tile_name(j),3))
        graph.append((native.atom(3*j+2),0))
    return root(tuple(graph))


@lru_cache(None)
def read_form(graph,j):
    # Q moves a1 onto the right material tip of the tile's left atom iff coarse.
    return int(not native.record(root(r.transport(graph,2)),3*j,"port"))


@lru_cache(None)
def other_form(graph,j):
    other = engine["flip_named"](graph,{tile_name(j)})
    assert other != graph and engine["flip_named"](other,{tile_name(j)})==graph
    return other


@lru_cache(None)
def material_flag(left, right, offset):
    from receipt_cover import tips
    # Separate five-atom scratch ring. Loading/unloading its two inputs is a circuit interface.
    graph = tuple((native.atom(offset+j),w) for j,w in enumerate((0,left,2,right,0)))
    end = r.forward(graph,(1,-1))
    word, = [s for u,s in end if offset+2 in tips(u,"l")]
    assert r.equal(r.backward(end,(1,-1)),graph)
    return bool(word&1)


def columns(graph,j,left,right,theta,condition=True):
    """Click Kraus map in one input frame; guards are new coherent controls."""
    if condition:
        lbit, rbit = read_form(graph,left), read_form(graph,right)
        enable = material_flag(1-lbit, 1-rbit, 1000)
        forced = material_flag(lbit, rbit, 2000)
        if not enable:
            return [(graph,1)] if forced else []
    other = other_form(graph,j)
    c,s = cos(theta),1j*sin(theta)
    coarse, fine = (other,graph) if read_form(graph,j) else (graph,other)
    assert read_form(coarse,j)==0 and read_form(fine,j)==1
    incoming = c if graph==coarse else s
    return [(coarse,c*incoming),(fine,s.conjugate()*incoming)]


def allowed(bits,cyclic):
    return all(not (a and b) for a,b in zip(bits,bits[1:])) and not (cyclic and bits[0] and bits[-1])


def matrices(n,theta,cyclic):
    paths = [x for x in product((0,1),repeat=n) if allowed(x,cyclic)]
    graphs = [encode(x) for x in paths]
    index = {g:i for i,g in enumerate(graphs)}
    assert len(index)==len(paths)
    phase = [1j**sum(x) for x in paths]
    result = {}
    for j in (range(n) if cyclic else range(1,n-1)):
        arr = np.zeros((len(paths),len(paths)),complex)
        for col,g in enumerate(graphs):
            assert read_form(g,j)==paths[col][j]
            for end,a in columns(g,j,(j-1)%n,(j+1)%n,theta):
                row = index[end]  # catches a click outside the code
                arr[row,col] += phase[row].conjugate()*a*phase[col]
        np.testing.assert_allclose(arr,arr.conj().T,atol=TOL,rtol=0)
        np.testing.assert_allclose(arr@arr,arr,atol=TOL,rtol=0)
        result[j] = arr
    return paths,result


def boundary_readings(theta):
    paths,mats = matrices(4,theta,False)
    left,right = mats[1],mats[2]
    out = {}
    for name,bits in [("00",(0,0,0,0)),("01",(0,0,0,1)),("10",(1,0,1,0))]:
        first = left[:,paths.index(bits)]
        second = right@first
        out[name] = float(np.vdot(second,second).real/np.vdot(first,first).real)
    return out


def balanced_angle():
    lo,hi = 0,pi/2
    # Calibrate on 00 and 01 only. The instrument does not receive phi or the third outcome.
    for _ in range(46):
        mid = (lo+hi)/2
        q = boundary_readings(mid)
        if q["00"]>q["01"]:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def verify_code(theta):
    p = PHI**-2
    assert abs(theta-asin(1/PHI))<TOL
    configs = []
    for n,cyclic in [(4,False),(5,True),(6,True),(8,True)]:
        paths,ops = matrices(n,theta,cyclic)
        near,far = 0,0
        for i,a in ops.items():
            for j,b in ops.items():
                distance = abs(i-j)
                if cyclic:
                    distance = min(distance,n-distance)
                if distance==1:
                    np.testing.assert_allclose(a@b@a,p*a,rtol=0,atol=TOL)
                    near += 1
                if distance>=2:
                    np.testing.assert_allclose(a@b,b@a,rtol=0,atol=TOL)
                    far += 1
        configs.append(dict(slots=n, cyclic=cyclic, dimension=len(paths),
                            ordered_adjacent=near, ordered_distant=far))
    paths,ops = matrices(4,theta,False)
    ids = [paths.index(x) for x in ((0,0,0,0),(0,1,0,0))]
    block = ops[1][np.ix_(ids,ids)]
    expected = np.array([[1/PHI,-PHI**-1.5],[-PHI**-1.5,p]])
    np.testing.assert_allclose(block,expected,rtol=0,atol=TOL)
    norms = []
    for v in ((1,0),(0,1),(1,1),(1,-1),(1,1j),(1,-1j)):
        v = np.array(v)
        norms.append(round(float((np.vdot(v,block@v)/np.vdot(v,v)).real),12))
    # An unobserved split into 00 and 11 control records dephases the two click sectors.
    v0 = np.zeros(len(paths),complex)
    v0[ids] = (cos(theta),-sin(theta))
    v1 = np.zeros_like(v0)
    v1[paths.index((1,0,1,0))] = 1
    state = (v0+v1)/sqrt(2)
    np.testing.assert_allclose(ops[1]@state,state,rtol=0,atol=TOL)
    recovery_after_revealing_controls = sum(abs(np.vdot(state,v))**2/2 for v in (v0,v1))
    assert abs(recovery_after_revealing_controls-0.5)<TOL
    return dict(checks=configs,tomography_order=["tau","1","+","-","+i","-i","mixture"],
                tomography=norms+[0.5], state_recovery_clean_vs_resolved_controls=[1,0.5])


def unguarded_leakage(theta):
    n = 4
    initial = encode((0,)*n)
    eligible = {u for u,_,fine in engine["tiling"](initial) if fine}
    assert eligible=={tile_name(j) for j in range(n)}
    leak = 0.
    for flags in product((0,1),repeat=n):
        chosen = {tile_name(j) for j,b in enumerate(flags) if b}
        mid = engine["flip_named"](initial,chosen)
        end = r.transport(mid,2)
        assert r.equal(r.transport(end,2,True),encode(flags))
        if not allowed(flags,False):
            leak += sin(theta)**(2*sum(flags))*cos(theta)**(2*(n-sum(flags)))
    return round(leak,12)


def tails_and_filter():
    """Finite alternative: count paths, then erase a balanced auxiliary word coherently."""
    from math import isqrt
    rows = []
    for n in (4,8,12,18,24):
        n0,n1 = 1,1   # one-letter paths by first bit
        for _ in range(n-1):
            n0,n1 = n0+n1,n0
        total = n0+n1
        if n<=12:
            paths = [x for x in product((0,1),repeat=n) if allowed(x,False)]
            a,b = [{x[1:] for x in paths if x[0]==i} for i in (0,1)]
            assert (len(a),len(b),len(a&b))==(n0,n1,n1)
        # Floor both desired amplitudes on the same integer grid: only path counts enter.
        a,b = isqrt(total*n0),isqrt(total*n1)
        size = 1<<(a+b-1).bit_length()
        success = Fraction(a*a+b*b,size*size)
        p = Fraction(b*b,a*a+b*b)
        gap = abs(p-(1-p)**2)
        readings = boundary_readings(atan2(b,a))
        assert abs(readings["01"]-float(p)) < TOL
        assert abs(abs(readings["00"]-readings["10"])-float(gap)) < TOL
        if n==4:
            # Explicit branch sum for independent unbiased ancillary tiles and inverse preparation.
            k = size.bit_length()-1
            K = np.zeros((2,2),complex)
            for word in product((0,1), repeat=k):
                index = sum(v<<j for j,v in enumerate(word))
                amp = ((1-1j)/2)**(k-sum(word))*((1+1j)/2)**sum(word)
                if index<a:
                    K += abs(amp)**2*np.eye(2)
                elif index<a+b:
                    K += abs(amp)**2*1j*np.array([[0,1],[1,0]])
            np.testing.assert_allclose(K.conj().T@K,float(success)*np.eye(2),atol=TOL,rtol=0)
            np.testing.assert_allclose(K,(a*np.eye(2)+b*1j*np.array([[0,1],[1,0]]))/size,atol=TOL,rtol=0)
        rows.append(dict(n=n, path_counts=[n0,n1], ordinary_plus=round(.5+float(Fraction(n1,total)),12),
                         amplitudes=[a,b], ancilla_bits=size.bit_length()-1, herald=str(success),
                         p=round(float(p),12), boundary_mismatch=round(float(gap),12)))
    return rows


def native_controls():
    from receipt_cover import tips
    # A deterministic F computes the AND in the left end of the middle material atom.
    # Verify arbitrary two outside words, all rotations on a seven-atom ring, and undo.
    tested = 0
    for outside_left,outside_right in product(range(16),repeat=2):
        for l,b in product((0,1),repeat=2):
            g = native.named((outside_left,l,2,b,outside_right))
            end = r.forward(g,(1,-1))
            word, = [w for u,w in end if 2 in tips(u,"l")]
            assert bool(word&1)==bool(l and b)
            assert r.equal(r.backward(end,(1,-1)),g)
            tested += 1
    conditional_tile = []
    mixed_checks = 0
    for l,b in product((0,1),repeat=2):
        for a,d in product(range(16),repeat=2):
            # Two different channels feed a2 to the same ray.
            wire = r.forward(native.named((a,l,2,4*b,d)),(1,-1))
            w, = [w for u,w in wire if 2 in tips(u,"l")]
            assert bool(w&4) == bool(l and b)
            # With a resident right a1 and complementary veto data, the second I
            # splits precisely for input 11. Other active tiles are unrestricted.
            prepared = native.named((a,l,2,1+4*(1-b),d))
            mid = r.forward(prepared,(1,-1))
            (target,w), = [(u,w) for u,w in mid if 2 in tips(u,"l")]
            assert w == (3+4*(1-b) if l else 0)
            after_i = r.interact(mid,(1,-1))
            split = dict(after_i).get(r.left(target))==1 and dict(after_i).get(r.right(target))==2
            assert split == bool(l and b)
            assert r.equal(r.transport(r.forward(mid,(1,-1)),2,True), after_i)
            if a==d==0:
                # Check the full R140 coin, summed over all other simultaneous alternatives.
                probability = sum(abs(z)**2 for graph,_,z in native.full_layer(mid)
                                  if dict(graph).get(r.left(target))==1
                                  and dict(graph).get(r.right(target))==2)
                assert abs(probability-0.5*split)<TOL
                conditional_tile.append(dict(bits=[l,b],word=w,split=split,
                                             quantum_split_at_pi_over_four=round(probability,12)))
            mixed_checks += 1
    original = native.named((0,1,2,1,0))
    middle = r.forward(original,(1,-1))
    target, = [u for u,w in middle if 2 in tips(u,"l") and w==3]
    wanted = engine["flip_named"](middle,{target})
    back = r.backward(wanted,(1,-1))
    assert r.equal(r.forward(back,(1,-1)),wanted)
    partner_reads = [[next(w for u,w in back if j in tips(u,side)) for side in ("l","r")]
                     for j in (1,2,3)]
    assert partner_reads == [[1,1],[1,1],[2,0]]
    for center in range(7):
        for l,b in product((0,1),repeat=2):
            w = [0]*7
            w[(center-1)%7],w[center],w[(center+1)%7] = l,2,b
            end = r.forward(native.named(tuple(w)),(1,-1))
            assert next(s for u,s in end if center in tips(u,"l"))&1 == l*b
    # Placing a spectator on the same material ray blocks both named forms.
    # The caller supplies the marker. Its delivery is not part of this operation.
    n = 4
    marker_cases = 0
    for bits in product((0,1),repeat=n):
        g = encode(bits)
        for j in range(n):
            observed, = [s for u,s in r.transport(g,2) if 3*j in tips(u,"r")]
            assert observed == 1-bits[j]   # clean entire word
            marked = root(tuple((u,w|4 if 3*j in tips(u,"l") else w) for u,w in g))
            assert engine["flip_named"](marked,{tile_name(j)}) == marked
            unmarked = root(tuple((u,w&~4 if 3*j in tips(u,"l") else w) for u,w in marked))
            assert unmarked==g and other_form(g,j)!=g
            marker_cases += 1
    # Does the bare register already supply the flags on a central material port?
    n,j = 5,2
    tables = defaultdict(list)
    inputs = [x for x in product((0,1),repeat=n) if allowed(x,False)]
    for x in inputs:
        g = encode(x)
        for t in range(1,11):
            g = r.forward(g,(1,-1))
            for addr,side,bit in product(range(3*j,3*j+3),("l","r"),(1,2)):
                word, = [s for u,s in g if addr in tips(u,side)]
                tables[t,addr,side,bit].append(bool(word&bit))
    flags = [[int(x[j-1]==a and x[j+1]==a) for x in inputs] for a in (0,1)]
    flags.append([int(x[j-1]==x[j+1]) for x in inputs])
    hits = sum(vals==flag or vals==[1-b for b in flag] for vals in tables.values() for flag in flags)
    assert hits==0
    return dict(and_truth=[0,0,0,1], five_atom_background_checks=tested, seven_atom_translations=28,
                fine_partner_input_edge_words=partner_reads, mixed_a2_and_split_background_checks=mixed_checks, controlled_split=conditional_tile,
                veto_checks=marker_cases, bare_register_inputs=len(inputs), bare_register_readouts=len(tables),
                native_flags_on_bare_register=hits)


def spectral_check():
    t = sp.symbols("t")
    p = (3-sp.sqrt(5))/2
    assert sp.minpoly(p,t)==t**2-3*t+1 and (3+sp.sqrt(5))/2>1
    # Project onto the Perron line of the corpus matrix on the (tau,1) coordinates.
    v = sp.Matrix([(1+sp.sqrt(5))/2,1])
    perm = sp.Matrix([[1,1],[1,0]])
    assert (perm*v-v[0]*v).applyfunc(sp.simplify)==sp.zeros(2,1)
    born = sp.simplify(1/(v.dot(v)))
    assert sp.simplify(born-(5-sp.sqrt(5))/10)==0
    return dict(target_minpoly="t^2-3*t+1", target_conjugate="(3+sqrt(5))/2",
                perron_vacuum="(5-sqrt(5))/10", perron_conjugate="(5+sqrt(5))/10")


if __name__=="__main__":
    baseline = old_meter()
    theta = balanced_angle()
    tuned = verify_code(theta)
    print(json.dumps(dict(original_all_angles=baseline, theta_radians=round(theta,12),
                          frozen_calibration={k:round(v,12) for k,v in boundary_readings(theta).items()},
                          original_coin_with_guards={k:round(v,12) for k,v in boundary_readings(pi/4).items()},
                          four_slot_unguarded_leakage=unguarded_leakage(theta),
                          programmed_code=tuned, material_controls=native_controls(), spectral=spectral_check(), finite_filter=tails_and_filter()),
                     indent=2))
