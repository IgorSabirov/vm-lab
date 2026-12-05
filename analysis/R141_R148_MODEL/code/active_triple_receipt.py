"""Reproduce named interference and a native passage record on a changing C2 ring."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

import receipt_cover as cover
import r130_reference as native

R140 = run_path(str(Path(__file__).resolve().parents[2] / "R140_HAAR_SORKIN/verify.py"))
EPS = (1, -1)


def label(name):
    if name[0] == "atom":
        return "ABC"[name[1]]
    symbol = {"v": "J", "l": "L", "r": "R"}[name[0]]
    return symbol + "(" + ",".join(label(v) for v in name[1:]) + ")"


def named_rows(graph):
    return [[label(u), w] for u, w in graph]


def branches(graph):
    """Gaussian-integer numerators with common denominator 4 per step."""
    active = [u for u, _, fine in R140["tiling"](graph) if fine]
    assert len(active) <= 2
    for flags in product((0, 1), repeat=len(active)):
        chosen = {u for u, f in zip(active, flags) if f}
        flipped = R140["flip_named"](graph, chosen)
        endpoint = R140["rooted"](native.transport(flipped, 2))
        swaps = sum(flags)
        # All complex components stay small exactly representable integers at depth three.
        numerator = ((1-1j)**(len(active)-swaps) * (1+1j)**swaps
                     * 2**(2-len(active)))
        yield endpoint, numerator, [label(u) for u in active if u in chosen]


def prob(z, denominator):
    return Fraction(int(z.real**2 + z.imag**2), denominator)


def interference():
    graph = native.named((1,2,12))
    a, b, c = [u for u, _ in graph]
    assert native.join(native.join(a,b),c) != native.join(a,native.join(b,c))
    for _ in range(12):
        assert native.equal(graph, ((a,1),(b,2),(c,12)))
        expected = ((native.join(a,b),3), (native.left(c),8), (native.right(c),4))
        assert native.equal(native.interact(graph, EPS), expected)
        a,b,c = (native.join(native.right(native.right(c)),a),
                 native.join(b,native.left(native.left(c))),
                 native.join(native.right(native.left(c)),native.left(native.right(c))))
        graph = native.forward(graph, EPS)
    first = list(branches(native.named((1,2,12))))
    assert [choice for _,_,choice in first] == [[],["C"],["J(A,B)"],["J(A,B)","C"]]
    vectors = [{g: 1} for g, _, _ in first]
    depths = []
    for depth in range(1,4):
        overlaps = [(i,j,len(vectors[i].keys() & vectors[j].keys()))
                    for i,j in combinations(range(4),2)]
        depths.append(dict(step=depth, endpoints=list(map(len,vectors)), overlaps=overlaps))
        for i, vec in enumerate(vectors):
            assert sum(prob(z,16**(depth-1)) for z in vec.values()) == 1
            for other in vectors[i+1:]:
                assert sum(z.conjugate()*other.get(g,0) for g,z in vec.items()) == 0
        if depth == 3:
            break
        for i, vec in enumerate(vectors):
            following = defaultdict(complex)
            for g,z in vec.items():
                for h,w,_ in branches(g):
                    following[h] += z*w
            vectors[i] = {h:w for h,w in following.items() if w}
    assert all(n == 0 for d in depths[:2] for _,_,n in d["overlaps"])
    assert [(i,j,n) for i,j,n in overlaps if n] == [(0,2,4)]
    common = sorted(vectors[0].keys() & vectors[2].keys())
    rows = []
    for g in common:
        u, v = vectors[0][g], vectors[2][g]
        # Postselecting the two first alternatives without resolving them gives relative +i.
        assert first[2][1] == 1j*first[0][1]
        mix = (prob(u,256)+prob(v,256))/2
        plus = prob(u+1j*v,512)
        minus = prob(u-1j*v,512)
        assert mix == Fraction(1,4) and {plus,minus} == {0,Fraction(1,2)}
        assert prob(u+v,512) == prob(u-v,512) == mix
        rows.append(dict(graph=named_rows(g), numerators_over_16=[[int(z.real),int(z.imag)] for z in (u,v)],
                         native_relative_i=str(plus), reversed_phase=str(minus), mixture=str(mix)))
    return dict(deterministic_steps_checked=12, first_arms=[
        dict(flips=f,graph=named_rows(g),numerator_over_4=[int(z.real),int(z.imag)]) for g,z,f in first],
        layers=depths, selected_arms=[0,2], selected_weight="1/2", common_named_outputs=rows)


def cut_rows(traj, when, end, port, detector):
    ring, tag = traj[when]
    ring = tuple((u, w & ~port if j == tag % len(ring) else w) for j,(u,w) in enumerate(ring))
    arr = []
    for t in range(when,end+1):
        arr.append(cover.read(ring, None, *detector)[0])
        if t < end:
            ring,_ = cover.advance(ring, None, port)
    return arr


def witness(words, origin, detector, bit, contact, horizon=12):
    port = 1
    blank = (words[0] & ~port,) + words[1:]
    traj = cover.trajectory(words,port,horizon,verify=True)
    dark = cover.trajectory(blank,port,horizon,tag=None,verify=True)
    rows = []
    for (ring,tag),(idle,_) in zip(traj,dark):
        origin_word,w = cover.read(ring,tag,*origin)
        word,d = cover.read(ring,tag,*detector)
        blank_word = cover.read(idle,None,*detector)[0]
        rows.append(dict(size=len(ring),origin_word=origin_word,origin_sheet=w,detector_word=word,
                         detector_sheet=d,blank_word=blank_word,bit=int(bool(word&bit)),
                         blank_bit=int(bool(blank_word&bit))))
    for copies in (5,7):
        for t,(o,d) in enumerate(cover.finite_meter(words,port,horizon,copies,origin,detector)):
            for actual,word,w in [(o,rows[t]["origin_word"],rows[t]["origin_sheet"]),
                                  (d,rows[t]["detector_word"],rows[t]["detector_sheet"])]:
                assert actual == (word,None if w is None else w % copies)
    removed = {t:[int(bool(s & bit)) for s in cut_rows(traj,t,horizon,port,detector)]
               for t in [contact-1,contact,contact+1]}
    full_returns = [t for t,(g,_) in enumerate(traj)
                    if native.equal(tuple((cover.fold(u),s) for u,s in g),native.named(words))]
    first_return = next(t for t,r in enumerate(rows) if r["origin_sheet"] in (-1,1))
    assert rows[contact]["detector_sheet"] is not None
    assert rows[first_return]["detector_sheet"] is None
    assert all(rows[t]["bit"] != rows[t]["blank_bit"] for t in range(contact+1,first_return+2))
    return dict(words=words, origin=origin, detector=detector, observed_bit=bit, contact=contact,
                first_unit_return=first_return, full_named_returns=full_returns, rows=rows,
                cut_time_to_bits_from_cut=removed, replica_sizes=[5,7])


def screened_windows():
    """Enumerate 512 backgrounds per probe; count address/time windows, not trials."""
    matches = []
    before_cuts = 0
    horizon = 16
    for port in (1,8):
        for bg in product([s for s in range(16) if not s & port], repeat=3):
            traj = cover.trajectory((bg[0] | port,)+bg[1:],port,horizon)
            blank = cover.trajectory(bg,port,horizon,tag=None)
            for origin in ((0,"l"),(0,"r")):
                returned = next((t for t,(g,k) in enumerate(traj)
                                 if cover.read(g,k,*origin)[1] in (-1,1)), None)
                if returned is None or returned >= horizon-1:
                    continue
                end = returned+1
                for detector in product((1,2),("l","r")):
                    obs = [cover.read(g,k,*detector) for g,k in traj[:end+1]]
                    off = [cover.read(g,None,*detector)[0] for g,k in blank[:end+1]]
                    if obs[returned][1] is not None:
                        continue
                    for contact in range(1,returned):
                        if obs[contact-1][1] is not None or obs[contact][1] is None:
                            continue
                        for event in (contact,contact+1):
                            if event >= returned or any(w is not None for _,w in obs[event+1:]):
                                continue
                            for bit in (1,2,4,8):
                                if bit == port:
                                    continue
                                value = obs[event][0] & bit
                                if value == obs[event-1][0] & bit:
                                    continue
                                if any((obs[t][0] ^ off[t]) & bit for t in range(event)):
                                    continue
                                if any((s & bit) != value or (b & bit) == value
                                       for (s,_),b in zip(obs[event:],off[event:])):
                                    continue
                                before_cuts += 1
                                pre = cut_rows(traj,contact-1,end,port,detector)[event-contact+1:]
                                post = cut_rows(traj,event,end,port,detector)
                                if all((s & bit) != value for s in pre) and all((s & bit) == value for s in post):
                                    matches.append([port,bg,origin,detector,bit,contact,event,returned,int(bool(value))])
    assert (before_cuts,len(matches)) == (50,14)
    return dict(backgrounds_per_port=512, horizon=horizon, latest_admitted_return=14,
                distinct_windows_before_cuts=before_cuts, windows_after_cuts=matches)


def strict_returns():
    result = {}
    for p in (1,8):
        totals = Counter()
        for background in product([s for s in range(16) if not s&p],repeat=3):
            g = native.named((background[0] | p,)+background[1:])
            initial = g
            for _ in range(6):
                g = native.forward(g,EPS)
            totals["tested"] += 1
            if len(g) == 3 and all(u[0] == "atom" for u,s in g):
                if native.equal(tuple((u,0) for u,s in g),native.named((0,0,0))) and dict(g)[("atom",0)] & p:
                    totals["three_original_stations_and_probe_returned"] += 1
                    totals["full_state_recurred"] += native.equal(initial,g)
        assert dict(totals) == {
            "tested":512,"three_original_stations_and_probe_returned":198,"full_state_recurred":198}
        result[p] = dict(totals)
    return result


def main():
    loaded = native.forward(native.named((1,8,4)),EPS)
    dark = native.forward(native.named((0,8,4)),EPS)
    assert native.equal(tuple((u,w & ~1) for u,w in loaded),dark)
    assert native.cyclic(native.word(loaded)) == (4,9)
    assert native.cyclic(native.word(dark)) == (4,8)
    assert len(native.interact(loaded,EPS)) == 2 and len(native.interact(dark,EPS)) == 1
    minimal = witness((1,8,4),(0,"r"),(2,"l"),8,1)
    armed = witness((1,14,8),(0,"r"),(2,"l"),8,2)
    periodic = witness((13,2,2),(0,"r"),(1,"r"),2,3)
    assert [m["first_unit_return"] for m in (minimal,armed,periodic)] == [3,5,5]
    assert periodic["full_named_returns"] == [0,6,12]
    assert [periodic["rows"][t]["origin_sheet"] for t in (0,6,12)] == [0,-1,-2]
    assert all(minimal["rows"][t]["bit"] == 0 and minimal["rows"][t]["blank_bit"] == 1 for t in range(2,13))
    assert all(minimal["cut_time_to_bits_from_cut"][1][1:]) and not any(minimal["cut_time_to_bits_from_cut"][2])
    assert armed["rows"][0]["bit"] == 1 and not any(r["bit"] for r in armed["rows"][3:])
    print(json.dumps(dict(triple=interference(),fixed_station_census=strict_returns(),
                          screen=screened_windows(),minimal=minimal,initially_armed=armed,periodic=periodic),indent=2))


if __name__ == "__main__":
    main()
