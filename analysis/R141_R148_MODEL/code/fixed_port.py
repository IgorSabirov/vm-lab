"""Insertion test for two overlapping meters with a fixed sequence of local layers."""
import cmath
import hashlib
import json
from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import asin, pi

import overlapping_meters as old
from independent_target import PHI, TOL, native, port, r, root, write
from receipt_cover import tips

ANGLE = asin(1 / PHI)
SITES = (1, 2, 1)
FLAGS = tuple(product((0, 1), repeat=3))
# A clockwise sender is left of the target. Entries are in chronological order.
MARK = {
    ("left", 0): tuple("DWD"),       # C1 sender
    ("left", 1): tuple("DbSWSfD"),   # C2 sender
    ("right", 1): tuple("fSWSb"),    # C2 sender, source one vertex to the right
    ("right", 0): tuple("DffSWSbbD"), # C1 sender, source two vertices to the right
}
READ = tuple("fWb")
GUARD_BITS = (("left", 0, -1, 1, 4), ("left", 1, -1, 8, 4),
              ("right", 1, 1, 4, 8), ("right", 0, 2, 8, 4))


def pulse(graph, name):
    if name == "f":
        return old.shift(graph, 1)
    if name == "b":
        return old.shift(graph, -1)
    if name == "D":
        return old.swap_directions(graph)
    if name == "S":
        return old.cross_swap(graph)
    if name == "W":
        return write(graph, 8)
    raise ValueError(name)


@lru_cache(65536)
def frame(graph, layers):
    for p in layers:
        graph = pulse(graph, p)
    return graph


def word_form(site, fine):
    a, b = 2*site, 2*site+1
    return [(native.atom(a), 1 if site%2 == 0 else 8),
            (native.atom(b), 2 if site%2 == 0 else 4)] if fine else [
                (native.domain(a), 3 if site%2 == 0 else 12)]


def view(bits, inserted=(), seam=5):
    graph = []
    for j, value in enumerate(bits):
        graph.extend(word_form(j, value))
        if j == seam:
            graph.extend(inserted)
    return root(tuple(graph))


def raw(words):
    return tuple((native.atom(1000+j), word) for j, word in enumerate(words))


def extra(digits, seam=5):
    return tuple(vertex for j,b in enumerate(digits) for vertex in word_form(100+((seam+1)%2)+j,b))


def guard(side, target):
    return MARK[side, (target-1 if side=="left" else target+1)%2]


def ctrl(side, target, angle=None):
    return (guard(side, target), target, angle)


def layout(site):
    left, right = site-1, site+1
    to_mid = ctrl("right", site)
    to_left = ctrl("right", left)
    # CNOT r->l in four nearest-neighbour CNOTs, using v as a restored intermediate.
    r_into_l = [to_mid, to_left, to_mid, to_left]
    half = -ANGLE/2
    return ([((), site, ANGLE), ctrl("left",site,half), ctrl("right",site,half)]
            + r_into_l + [ctrl("left",site,half)] + r_into_l[::-1]
            + [ctrl("left",site), ctrl("right",site)])


def adjoint(gates):
    return [(mark, j, None if angle is None else -angle) for mark,j,angle in reversed(gates)]


def alternate(graph, gate):
    layers, site, _ = gate
    held = frame(graph, layers)
    return frame(old.flip(held, site), layers)


def gate_vector(state, gate, toggle=alternate):
    _, _, angle = gate
    if angle is None:
        return {toggle(g,gate): amp for g,amp in state.items()}
    phase = cmath.exp(-2j*angle)
    kept, moved = (1+phase)/2, (1-phase)/2
    out = defaultdict(complex)
    for graph, amp in state.items():
        partner = toggle(graph, gate)
        out[graph] += kept*amp
        out[partner] += moved*amp
    return {g:c for g,c in out.items() if abs(c)>1e-14}


def run(state, gates, toggle=alternate):
    for gate in gates:
        state = gate_vector(state, gate, toggle)
    return state


def branches(state, site, masked=False):
    toggle = masked_alternative if masked else alternate
    def readout(g):
        return masked_frame(g,READ,2*site+1,"r") if masked else frame(g,READ)
    gates = layout(site)
    ready = run(state, gates, toggle)
    held = [{}, {}]
    for graph, amp in ready.items():
        changed = readout(graph)
        value = port(changed, 2*site+1, "r", 8)
        held[value][readout(changed)] = amp
    return [run(branch, adjoint(gates), toggle) for branch in held]


def expand(gates):
    trace = []
    for mark, target, angle in gates:
        trace.extend(mark)
        trace.append(("coin",target,angle))
        trace.extend(mark)
    return trace


def ticks():
    trace, records, ends = [], [], []
    for site in SITES:
        trace.extend(expand(layout(site)))
        trace.extend(READ)
        trace.append(("read",2*site+1,"r",8))
        records.append(len(trace))
        trace.extend(READ)
        trace.extend(expand(adjoint(layout(site))))
        ends.append(len(trace))
    fingerprint = hashlib.sha256(json.dumps(trace, separators=(",",":")).encode()).hexdigest()
    return trace, dict(addresses=[3,5,3], read_layers=records, restored_layers=ends,
                       total_layers=len(trace), layer_sha256=fingerprint)


def literal(state, trace, flags):
    """Replay every pulse on amplitudes, recording the actual read at its layer."""
    times, k, owners = [], 0, []
    for t, instruction in enumerate(trace,1):
        if isinstance(instruction,str):
            state = {pulse(g,instruction): a for g,a in state.items()}
        elif instruction[0]=="coin":
            _, site, angle = instruction
            state = gate_vector(state,((),site,angle))
        else:
            _, anchor, side, bit = instruction
            times.append((t,anchor))
            weights = defaultdict(float)
            for g, amp in state.items():
                weights[g[tip_index(g,anchor,side)]] += abs(amp)**2
            owners.append(weights)
            state = {g:a for g,a in state.items() if port(g,anchor,side,bit)==flags[k]}
            k += 1
    return state, times, owners


def error(a,b):
    return max((abs(a.get(key,0)-b.get(key,0)) for key in a.keys() | b.keys()),default=0)


def norm(state):
    return sum(abs(a)**2 for a in state.values())


def vector_histories(initial, masked=False):
    outcomes = {():initial}
    for site in SITES:
        next_step = {}
        for bits,state in outcomes.items():
            for flag,selected in enumerate(branches(state,site,masked)):
                next_step[bits+(flag,)] = selected
        yield next_step
        outcomes = next_step


def tip_index(graph, atom, side):
    index, = [k for k,(u,_) in enumerate(graph) if atom in tips(u,side)]
    return index


def one_mark(graph, target, side, delta, src, dst):
    # One effective XOR in the stationary frame, with a fixed material destination.
    # It is a diagnostic restriction of the translated uniform word rule.
    atom, edge = (2*target,"l") if side=="left" else (2*target+1,"r")
    k = tip_index(graph,atom,edge)
    if not graph[(k+delta)%len(graph)][1] & src:
        return graph
    updated = list(graph)
    name, word = updated[k]
    updated[k] = (name, word ^ dst)
    return root(tuple(updated))


@lru_cache(50000)
def masked_frame(graph, layers, atom, side):
    # Carry only the destination address of W through the permutations preceding W.
    # For S the b2 wire stays at the same vertex. D only changes its channel.
    target = graph[tip_index(graph,atom,side)][0]
    pending = True
    for op in layers:
        if op=="W":
            k, = [i for i,(name,_) in enumerate(graph) if name==target]
            if graph[k-1][1]&1:
                changes = list(graph)
                changes[k] = (target,graph[k][1]^8)
                graph = root(tuple(changes))
            pending = False
        else:
            if pending and op in ("f","b"):
                k, = [i for i,(name,_) in enumerate(graph) if name==target]
                left = k if op=="f" else k-1
                target = r.join(r.right(graph[left][0]),r.left(graph[(left+1)%len(graph)][0]))
            graph = pulse(graph,op)
    return graph


def masked_alternative(graph, gate):
    layers, site, _ = gate
    if not layers:
        return old.flip(graph,site)
    side = "l" if layers==guard("left",site) else "r"
    atom = 2*site + int(side=="r")
    held = masked_frame(graph,layers,atom,side)
    return masked_frame(old.flip(held,site),layers,atom,side)


def verify_reverse():
    count = 0
    for n in (4,6,8):
        for bits in product((0,1),repeat=n):
            g = old.encode(bits)
            for side, colour, delta, src, dst in GUARD_BITS:
                held = frame(g,MARK[side,colour])
                direct = root(tuple((u,w^(dst if g[(i+delta)%len(g)][1]&src else 0))
                                    for i,(u,w) in enumerate(g)))
                assert held == direct
                for target in range(n):
                    sender = (target + (-1 if side=="left" else 1)) % n
                    if sender%2 != colour:
                        continue
                    ends = list(bits)
                    ends[target] ^= bits[sender]
                    result = alternate(g,ctrl(side,target))
                    assert result == old.encode(tuple(ends))
                    marked = one_mark(g,target,side,delta,src,dst)
                    atom = 2*target+int(side=="right")
                    assert masked_frame(g,MARK[side,colour],atom,"r" if side=="right" else "l")==marked
                    changed = old.flip(marked,target)
                    assert one_mark(changed,target,side,delta,src,dst) == result
                    count += 1
    return count


def donor_histories(bits):
    # The old instrument acts on the base ring only. Its two branches were previously
    # verified against the donor. Keep full phase and transfer its returned graph.
    out = {():{old.encode(bits):1}}
    for site in SITES:
        nxt = {}
        for prefix,state in out.items():
            for bit in (0,1):
                nxt[prefix+(bit,)] = old.measure(state, site, 8, ANGLE, bool(bit))
        yield nxt
        out = nxt


def encode_extension(out, mapping):
    return {mapping[g]:a for g,a in out.items()}


def verify_insertions():
    paths = old.code(8,True)
    graph_index = {old.encode(p):p for p in paths}
    reference = {p:list(donor_histories(p)) for p in paths}
    # All old names remain the same, on both sides of an interior cut.
    cases = [("base",5,()), ("one_empty",5,raw((0,))), ("odd_active",5,raw((3,1,2,12,0))),
             ("opposite_cut",6,raw((15,4,8,0,3,2,1))), ("long",5,raw((0,8,4,3,1,2)*4))]
    cases.extend((f"one_word_{w}",5,raw((w,))) for w in range(1,16))
    for n in (2,4):
        for bits in old.code(n,False):
            cases.append(("logical_"+''.join(map(str,bits)),5,extra(bits)))
    report = {}
    trace, clock = ticks()
    base_owners = {}
    for label,seam,added in cases:
        mapping = {g:view(p,added,seam) for g,p in graph_index.items()}
        total = 0
        for p in paths:
            if label.startswith("logical_"):
                digits = label.split("_")[1]
                if (p[seam] and digits[0]=="1") or (p[seam+1] and digits[-1]=="1"):
                    continue
            initial = {view(p,added,seam):1}
            for direct,baseline in zip(vector_histories(initial),reference[p]):
                for branch,amps in direct.items():
                    expected = encode_extension(baseline[branch],mapping)
                    assert error(amps,expected)<TOL, (label,p,branch)
            total += 1
        # Independent literal schedule, including each read, on a coherent input.
        states = ((0,0,0,0,0,0,0,0),(0,1,0,0,0,0,0,0),(1,0,1,0,0,0,0,0))
        amplitudes = (PHI**-.5/2**.5,-1j/PHI/2**.5,-1/2**.5)
        initial = {view(p,added,seam):a for p,a in zip(states,amplitudes)}
        final = list(vector_histories(initial))[-1]
        for b in ((1,1,1),(1,0,1)):
            actual,times,owners = literal(initial,trace,b)
            assert error(actual,final[b])<TOL
            assert times==list(zip(clock["read_layers"],clock["addresses"]))
            if label=="base":
                base_owners[b] = owners
            for here, there in zip(owners,base_owners[b]):
                assert error(here,there)<TOL
        assert abs(norm(final[1,1,1])-PHI**-4)<TOL
        report[label] = dict(seam_after=seam, inputs=total, extra_vertices=len(added))
        frame.cache_clear()
    return report


def legacy_half(site, size):
    rotation, parity = old.programs(site,size,ANGLE)
    return len(READ)+sum(1 if op=="coin" else 2*len(guard("left",target))+1
                          for op,target,_ in rotation+parity)


def legacy_clock_control():
    # Also preserve the timestamps of the *previous* eight-site implementation.
    # Exact two- and three-coin identity cycles occupy a controllable clock interval.
    trace, expected_times, ends, reserve = [], [], [], []
    for site in SITES:
        forward = expand(layout(site))
        difference = legacy_half(site,8)-len(forward)-len(READ)
        pairs, odd = divmod(difference,2)
        if odd:
            padding = [((),site,None),((),site,-pi/4),((),site,-pi/4)]
            pairs -= 1
        else:
            padding = []
        padding += [((),site,None),((),site,None)]*pairs
        assert len(padding)==difference
        reserve.append(difference)
        trace.extend(expand(padding)+forward+list(READ))
        trace.append(("read",2*site+1,"r",8))
        expected_times.append((len(trace),2*site+1))
        trace.extend(list(READ)+expand(adjoint(layout(site)))+expand(adjoint(padding)))
        ends.append(len(trace))
    original_total = 0
    for j,site in enumerate(SITES):
        half = legacy_half(site,8)
        assert expected_times[j]==(original_total+half+1,2*site+1)
        original_total += 2*half+1
        assert original_total==ends[j]
    for insert in ((),extra((0,0)),raw((0,8,4,3,1,2)*4)):
        initial = {view((0,)*8,insert):1/2**.5,view((0,1,0,0,0,0,0,0),insert):1j/2**.5}
        final = list(vector_histories(initial))[-1]
        for flags in ((1,1,1),(1,0,1)):
            out, times, _ = literal(initial,trace,flags)
            assert error(out,final[flags])<TOL and times==expected_times
    return dict(read_layers=[t for t,_ in expected_times], restored_layers=ends,
                extra_layers_each_side=reserve, literal_histories=6)


def old_frozen():
    bits = (0,)*8
    insert = extra((0,0))
    base = list(donor_histories(bits))[-1][1,1,1]
    mapping = {old.encode(p):view(p,insert) for p in old.code(8,True)}
    state = {view(bits,insert):1}
    for site in SITES:
        state = old.measure(state, site, 8, ANGLE)
    difference = error(state,encode_extension(base,mapping))
    assert difference > .25
    return dict(bits="00000000", inserted="00", base_triple_probability=round(norm(base),12),
                frozen_triple_probability=round(norm(state),12),
                max_amplitude_difference=round(difference,12))


def support_controls():
    bits = (0,)*8
    base = list(donor_histories(bits))[-1][1,1,1]
    # Move the same prepared empty atom from outside the measured sites into the active bond.
    rows = []
    for seam in (5,1):
        insert = raw((0,))
        added = {old.encode(p):view(p,insert,seam) for p in old.code(8,True)}
        outcome = {view(bits,insert,seam):1}
        for site in SITES:
            outcome = branches(outcome,site)[1]
        rows.append(dict(seam_after=seam, probability=round(norm(outcome),12),
                         max_vector_difference=round(error(outcome,encode_extension(base,added)),12)))
    assert rows[0]["max_vector_difference"]<TOL and rows[1]["max_vector_difference"]>1e-3

    # An actual remote atom during the literal full-ring sequence.
    start = view(bits,raw((1,)))
    pre = run({start:1},layout(SITES[0]))
    pre_words = {g[tip_index(g,1000,"r")][1] for g in pre}
    held = [frame(g,READ) for g in pre]
    at_read = {g[tip_index(g,1000,"r")][1] for g in held}
    returned = branches({start:1},SITES[0])[1]
    after = {g[tip_index(g,1000,"r")][1] for g in returned}
    assert (pre_words,at_read,after)==({1},{9},{1})
    restricted_pre = run({start:1},layout(SITES[0]),masked_alternative)
    restricted = [masked_frame(g,READ,3,"r") for g in restricted_pre]
    assert {g[tip_index(g,1000,"r")][1] for g in restricted}=={1}
    # The remote atom still participates transiently in the global transport layer.
    after_q = old.shift(start,1)
    assert all(name!=native.atom(1000) for name,_ in after_q)


    # Preserve a relative phase across two physically different remote geometries.
    weights = (1/2**.5, 1j/2**.5)
    inserts = (extra((0,0)),extra((1,0)))
    initial = {view(bits,added):w for w,added in zip(weights,inserts)}
    out = list(vector_histories(initial))[-1]
    restricted_out = list(vector_histories(initial,masked=True))[-1]
    for flags,ref in list(donor_histories(bits))[-1].items():
        expected = {}
        for added,w in zip(inserts,weights):
            mapping = {old.encode(p):view(p,added) for p in old.code(8,True)}
            expected.update({mapping[g]:amp*w for g,amp in ref.items()})
        assert error(out[flags],expected)<TOL and error(restricted_out[flags],expected)<TOL
    return dict(moved_empty_atom=rows, remote_word_before_at_after=[1,9,1],
                masked_remote_word_at_read=1, coherent_remote_histories=len(out))


if __name__=="__main__":
    pairs = verify_reverse()
    cases = verify_insertions()
    print(json.dumps(dict(primitive_checks=pairs, clock=ticks()[1], insertions=cases,
                          branch_columns=8*sum(d['inputs'] for d in cases.values()),
                          old_frozen=old_frozen(), legacy_clock=legacy_clock_control(), support_controls=support_controls()),indent=2))
