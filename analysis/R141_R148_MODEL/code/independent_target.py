"""Clean control and a one-bit readout on three independently encoded material tiles."""
import argparse
import cmath
from fractions import Fraction
from functools import lru_cache
from itertools import product
import json
from math import asin, isqrt, sqrt
from pathlib import Path
import sys

import numpy as np

from fibonacci_recovery import PHI, engine, native, r, root
from receipt_cover import tips

EPS = (1,-1)
SITES = (0,3,5)
X = native.domain(3)
TOL = 2e-12


def encoded(bits, guard=False):
    # C1, empty atom 2, C2, C2. Vertex names repeat only across alternative histories.
    words = (1,2,0,8,4,8,4)
    fine = native.named(words + ((0,) if guard else ()))
    closed = {native.domain(j) for j,b in zip(SITES,bits) if not b}
    return engine["flip_named"](fine,closed)


def port(graph, anchor, side, mask):
    word, = [w for u,w in graph if anchor in tips(u,side)]
    return int(bool(word & mask))


def write(graph, mask):
    # The uniform Q06 write. Its a2 version conjugates the b2 write by direction_swap.
    return root(tuple((u,w ^ (mask if graph[i-1][1]&1 else 0))
                      for i,(u,w) in enumerate(graph)))


@lru_cache(16384)
def transform(g, program):
    for op in program:
        if op=="F":
            g = root(r.forward(g,EPS))
        elif op=="B":
            g = root(r.backward(g,EPS))
        elif op in "48":
            g = write(g,int(op))
        else:
            raise ValueError(op)
    return g


def inverse(program):
    return program[::-1].translate(str.maketrans("FB","BF"))


def linear(vec, op):
    out = {}
    for g,c in vec.items():
        for h,w in op(g):
            out[h] = out.get(h,0j)+w*c
    return {g:c for g,c in out.items() if abs(c)>1e-14}


def lift(vec,fn):
    return {fn(g):c for g,c in vec.items()}


def coin(g, theta):
    h = engine["flip_named"](g,{X})
    if h==g:
        return [(g,1)]
    phase = cmath.exp(-2j*theta)
    return [(g,(1+phase)/2),(h,(1-phase)/2)]


def rotate(vec, theta, writer=True):
    # B_L E C_X(-theta) E B_L followed by C_X(theta); B_L is a local shape flip.
    program = "FF4BB" if writer else "FFBB"
    def flank(g):
        return engine["flip_named"](g,{native.domain(0)})
    vec = lift(vec,flank)
    vec = lift(vec,lambda g:transform(g,program))
    vec = linear(vec,lambda g:coin(g,-theta))
    vec = lift(vec,lambda g:transform(g,program))
    vec = lift(vec,flank)
    return linear(vec,lambda g:coin(g,theta))


READ = "FF8F8FF"


def selected(vec, theta, value=1):
    vec = rotate(vec,theta)
    vec = lift(vec,lambda g:transform(g,READ))
    vec = {g:c for g,c in vec.items() if port(g,2,"l",8)==value}
    vec = lift(vec,lambda g:transform(g,inverse(READ)))
    # On the entire independent input space rotate(-theta) is the inverse.
    return rotate(vec,-theta)


def shape_and_gate(q06=None):
    inputs = list(product((0,1),repeat=3))
    graphs = [encoded(x) for x in inputs]
    rows = []
    for l,b in product((0,1),repeat=2):
        c,f = [transform(encoded((l,v,b)),"FF4BB") for v in (0,1)]
        after = [engine["flip_named"](g,{X}) for g in (c,f)]
        active = after==[f,c]
        assert active or after==[c,f]
        assert active == ((l,b)!=(1,0))
        rows.append(dict(left=l,right=b,echo_central_flip=active))
    theta = asin(1/PHI)
    paths = [x for x in inputs if not (x[1] and (x[0] or x[2]))]
    allowed = [encoded(x) for x in paths]
    assert len(allowed)==5
    pos = {g:i for i,g in enumerate(allowed)}
    phases = [1j**sum(x) for x in paths]
    effects = [np.zeros((5,5),complex) for _ in (0,1)]
    read_bits = {}
    for x,g in zip(inputs,graphs):
        assert transform(transform(g,READ),inverse(READ))==g
        assert transform(transform(g,"FF4BB"),"FF4BB")==g
        if q06 is not None:
            for program in ("FF4BB",READ):
                h = g
                for op in program:
                    if op=="8":
                        assert write(h,8)==root(q06.flip_from_neighbour(h))
                    if op=="4":
                        assert write(h,4)==root(q06.direction_swap(q06.flip_from_neighbour(q06.direction_swap(h))))
                    h = transform(h,op)
        partner = engine["flip_named"](g,{X})
        assert partner==encoded((x[0],1-x[1],x[2]))
        for t in (theta,-theta,np.pi/4,0.17):
            vec = rotate({g:1},t)
            expected = dict(coin(g,t)) if (x[0],x[2])==(0,0) else {g:1}
            assert set(vec)==set(expected)
            assert all(abs(vec[h]-w)<TOL for h,w in expected.items())
            disconnected = rotate({g:1},t,writer=False)
            assert set(disconnected)=={g} and abs(disconnected[g]-1)<TOL
            back = rotate(vec,-t)
            assert set(back)=={g} and abs(back[g]-1)<TOL
        if x not in paths:
            continue
        record = port(transform(g,READ),2,"l",8)
        assert record==int(x[1]==0 and x[0]==x[2])
        read_bits["".join(map(str,x))]=record
        for value in (0,1):
            out = selected({g:1},theta,value)
            col = pos[g]
            for h,w in out.items():
                row = pos[h]  # fails on any complete name, edge, register or source mismatch
                effects[value][row,col] = phases[row].conjugate()*phases[col]*w
    target=np.zeros((5,5))
    ids=[paths.index(x) for x in ((0,0,0),(0,1,0))]
    v=np.array([PHI**-0.5,-1/PHI])
    target[np.ix_(ids,ids)]=np.outer(v,v)
    forced=paths.index((1,0,1))
    target[forced,forced]=1
    np.testing.assert_allclose(effects[1],target,rtol=0,atol=TOL)
    np.testing.assert_allclose(effects[0],np.eye(5)-target,rtol=0,atol=TOL)
    probe = np.zeros(5)
    probe[ids]=v/sqrt(2)
    probe[forced]=1/sqrt(2)
    clean=abs(np.vdot(probe,effects[1]@probe))**2
    recorded=abs(np.vdot(probe[ids],(effects[1]@probe)[ids]))**2+abs(probe[forced]**2)**2
    assert abs(clean-1)<TOL and abs(recorded-.5)<TOL
    block = effects[1][np.ix_(ids,ids)]
    probes = ((1,0),(0,1),(1,1),(1,-1),(1,1j),(1,-1j))
    tomography = []
    for a in map(np.array,probes):
        tomography.append(round(float(np.vdot(a,block@a).real/np.vdot(a,a).real),12))
    return dict(preparations=len(inputs), code_dimension=len(paths), echo_truth=rows,
                single_bit=read_bits, checked_angles=["asin(1/phi)","-asin(1/phi)","pi/4","0.17"],
                recovery=[round(float(clean),12),round(float(recorded),12)], tomography=tomography,
                equal_mixture=round(float(block.trace().real/2),12),
                report_vacuum_block=np.round(block.real,12).tolist())



def edge_echo(g, mode):
    h = transform(g,"FF")
    source, = [i for i,(u,w) in enumerate(h) if 0 in tips(u,"l")]
    dst = (source+1)%len(h)
    marked = []
    for j,(u,w) in enumerate(h):
        use_edge = j==dst if mode=="only" else j!=dst
        marked.append((u,w ^ (4 if use_edge and h[j-1][1]&1 else 0)))
    return transform(root(tuple(marked)),"BB"), (h[source][1]&1,h[dst][1],marked[dst][1])


def raw_truth(echo,guard=False):
    truth = ""
    for l,b in product((0,1),repeat=2):
        c,f = [echo(encoded((l,v,b),guard)) for v in (0,1)]
        pair = (engine["flip_named"](c,{X}),engine["flip_named"](f,{X}))
        truth += "1" if pair==(f,c) else ("0" if pair==(c,f) else "x")
    return truth


def direct_and_target():
    # Six material atoms. The centre of the three-word reader and the target have distinct names.
    target_names = {X, native.atom(3), native.atom(4)}
    def echo(g):
        h = transform(g,"F")
        source, = [j for j,(u,_) in enumerate(h) if 1 in tips(u,"l")]
        store = (source+1)%len(h)
        marked = tuple((u,w ^ (4 if j==store and h[source][1]&1 else 0))
                       for j,(u,w) in enumerate(h))
        return transform(root(marked),"B"), (h[source][1]&1)

    rows = []
    for l,b in product((0,1),repeat=2):
        fine = root(native.named((l,2,b,1,2,0)))
        coarse = engine["flip_named"](fine,{X})
        assert coarse != fine
        blocked_words = []
        for g in (coarse,fine):
            held,read = echo(g)
            assert read==l*b and echo(held)[0]==g
            outside = lambda state: {u:w for u,w in state if u not in target_names}
            assert outside(held)==outside(g)
            if read:
                assert engine["flip_named"](held,{X})==held
            else:
                assert held==g and engine["flip_named"](held,{X})!=held
            blocked_words.append([w for u,w in held if u in target_names])
        if l*b:
            assert blocked_words==[[5,2],[7]]
        rows.append(dict(flanks=[l,b],source_a1=l*b,target_words_coarse_then_fine=blocked_words))
    return rows


def material_route():
    traces = []
    for l,v,b in product((0,1),repeat=3):
        g = encoded((l,v,b))
        h = transform(g,"F")
        j, = [i for i,(u,w) in enumerate(h) if 0 in tips(u,"l")]
        assert (h[j][1],h[(j+1)%len(h)][1]) == (1+8*b,2*l)
        out,detail = edge_echo(g,"only")
        assert edge_echo(out,"only")[0]==g
        assert detail[0]==l*(1-b)
        traces.append(dict(input=[l,v,b],source_a1=detail[0],destination_words=detail[1:]))
    checks = {}
    for mode in ("only","cut"):
        checks[mode] = raw_truth(lambda g:edge_echo(g,mode)[0])
    assert checks == {"only":"1101","cut":"1111"}
    checks["uniform"] = raw_truth(lambda g:transform(g,"FF4BB"))
    assert checks["uniform"]=="1101"

    # Independently shift the two shapes into the old three-word AND with a separate target.
    for l,v,b in product((0,1),repeat=3):
        g = native.named((0,1,2,0,8,4,0,1,2,0))
        domains = {native.domain(i) for i,bit in zip((1,4,7),(l,b,v)) if not bit}
        h = transform(engine["flip_named"](g,domains),"F")
        j, = [i for i,(u,w) in enumerate(h) if 2 in tips(u,"r")]
        assert [h[(j+d)%len(h)][1] for d in (-1,0,1)] == [l,2,4*b]
        assert port(transform(h,"F"),2,"r",4)==l*b
    return dict(edge_ablation=checks, edge_traces=traces, direct_and_target=direct_and_target(),
                independent_loading="(l,2,4r) after one F; a2=lr after the next F")


def controls():
    paths = [x for x in product((0,1),repeat=3) if not x[1] or not(x[0] or x[2])]
    guard_bits = {"".join(map(str,x)):port(transform(encoded(x,True),READ),2,"l",8) for x in paths}
    mismatches = [k for k,v in guard_bits.items() if v!=int(k in ("000","101"))]
    assert mismatches==["001","101"]
    bare = [raw_truth(lambda g,t=t:transform(g,"F"*t)) for t in range(13)]
    assert bare==["1111"]+["0000"]*12
    # Search all individual material-tip ports after plain F, at a common time, in this layout.
    gs = [encoded(x) for x in paths]
    desired = tuple(int(x[1]==0 and x[0]==x[2]) for x in paths)
    hits = 0
    for _ in range(21):
        for j,side,mask in product(range(7),("l","r"),(1,2,4,8)):
            values = tuple(port(g,j,side,mask) for g in gs)
            hits += values==desired or values==tuple(1-b for b in desired)
        gs = [transform(g,"F") for g in gs]
    assert hits==0
    return dict(padded_readout=guard_bits, padded_failures=mismatches, bare_flip_horizons=bare,
                plain_readout_tests=21*7*2*4, exact_or_complement_matches=hits)


def filter_tomography():
    out = {}
    for n in (8,12,18,24):
        n0,n1=1,1
        for _ in range(n-1):
            n0,n1=n0+n1,n0
        total=n0+n1
        a,b=isqrt(total*n0),isqrt(total*n1)
        den=a*a+b*b
        p=Fraction(b*b,den)
        coherence=Fraction(a*b,den)
        assert coherence**2==p*(1-p)
        plus=Fraction((a-b)**2,2*den)
        minus=Fraction((a+b)**2,2*den)
        assert (plus,minus)==(Fraction(1,2)-coherence,Fraction(1,2)+coherence)
        out[n]=dict(amplitudes=[a,b], p_exact=str(p), ordinary_tail_positive_phase=round(.5+n1/total,12),
                    report_plus=round(float(plus),12),report_minus=round(float(minus),12),
                    signed_offdiagonal_exact=str(-coherence),
                    target_error=round(abs(float(minus)-(.5+PHI**-1.5)),12))
    return out


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--q06-directory",type=Path)
    args=parser.parse_args()
    q06=None
    if args.q06_directory:
        sys.path.insert(0,str(args.q06_directory.resolve()))
        import register as q06
    print(json.dumps(dict(route=material_route(),instrument=shape_and_gate(q06),
                          controls=controls(),finite_filter=filter_tomography()),indent=2))
