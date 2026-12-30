#!/usr/bin/env python3
"""The half-shift and two expansion estimates for C1 rings.
Author: Игорь Сабиров

Arrighi, Dowek & Durbec, https://arxiv.org/abs/2306.07121v2
Definition 4, Fig. 2(a), Appendix A, Eq. (26) and Theorem 1.
Python >= 3.9, standard library. No input files, network or random sampling.

    python3 c1_check.py
    python3 c1_check.py --full
    python3 c1_check.py --word 2303 --returns 10 --time 1000000000000

Read a ring in b-to-a order. A digit is a + 2*b. First test Q alone
on named vertices, varying orientation and bit sources independently.
For expansion use F = Q I with the forward, diagram-based convention.
The labels in the second test track particles, not vertex names.

For a fixed ring X with p,q > 0, reset time at the first state free
of mergers. Write u(t) for its size before interaction t, L=u(0), P=pq.
    1 <= u(L)-L <= P,   T(k+2)-2*T(k+1)+T(k) = P for each pair,
    u(t) = sqrt(2*P*t) + O_X(1).
The two bounds in the paper are compatible with these refinements.
The general argument is in the docstrings of clocks() and count_before().
The program checks finite instances. Exit status is nonzero on disagreement.
"""
from argparse import ArgumentParser
from bisect import bisect_left, bisect_right
from hashlib import sha256
from itertools import product
from math import gcd, isqrt


def check(condition, *witness):
    if not condition:
        raise AssertionError(witness)


# Names in normal form (Def. 8). Atomic roots are decimal strings.
def child(u, side):
    return u[side] if isinstance(u, tuple) else u + "lr"[side]


def join(u, v):
    if isinstance(u, str) and u.endswith("l") and v == u[:-1] + "r":
        return u[:-1]
    return (u, v)


def edge_name(u, v):
    return join(child(u, 1), child(v, 0))


def incidence(n):
    """The unrestricted comprehension and its restriction to V' x V'.

    With Def. 9 as an implicit type constraint, endpoints must lie in V'.
    By the two projections and (25), w(u,x) = u.r join x.l belongs to V'
    iff u:b -- x:a is an input edge. This supplies the adjacency guard.
    The unrestricted expressions are candidates, not edges of a graph.
    We test both formulas for y'.
    In the bit clause the bound variable is x'. All executable variants
    below read the unprimed target x as x'. This is a transcription choice.
    """
    V = list(map(str, range(n)))
    w = edge_name
    W = [w(u, v) for u, v in zip(V, V[1:] + V[:1])]
    for sign in (-1, 1):
        raw = {(w(u, x), w(y, u) if sign == -1 else w(x, y))
               for u, x, y in product(V, repeat=3)}
        typed = {(a, b) for a, b in raw if a in W and b in W}
        expected = {(W[i], W[(i + sign) % n]) for i in range(n)}
        check(len(raw) == n**3 and typed == expected, "incidence", n, sign)
        if n == 3:
            print("  %-10s %d candidate pairs, %d typed edges, w_i -> w_(i%+d)"
                  % ("printed" if sign < 0 else "forward", len(raw), len(typed), sign))


def named(s):
    return [(str(i), int(d)) for i, d in enumerate(s)]


def edges(X):
    return zip(X, X[1:] + X[:1])


def graph(X):
    # Compare exact names, states and paired ports, independently of list origin.
    g = {u: (d, v) for (u, d), (v, _) in edges(X)}
    check(len(g) == len(X), "duplicate name", X)
    return g


def Q(X, forward=True, diagram=True):
    """Output on the old edge u:b -- v:a. No interaction I here."""
    Y = []
    for (u, s), (v, t) in edges(X):
        a, b = (t, s) if diagram else (s, t)
        Y.append((edge_name(u, v), (a & 1) | (b & 2)))
    return Y if forward else Y[:1] + Y[:0:-1]


def tau(X):
    """Push each bit across its own old port, independently of Q."""
    bits = {u: 0 for u, _ in X}
    for (u, s), (v, t) in edges(X):
        bits[u] |= t & 1
        bits[v] |= s & 2
    return [(u, bits[u]) for u, _ in X]


def swap(X):
    return [(u, (d >> 1) | ((d & 1) << 1)) for u, d in X]


def I(X):
    """All 3 <-> 12 rewrites are simultaneous, including across the seam."""
    Y = []
    for i, ((u, d), (v, e)) in enumerate(edges(X)):
        if d == 3:
            Y.extend([(child(u, 0), 1), (child(u, 1), 2)])
        elif (d, e) == (1, 2):
            Y.append((join(u, v), 3))
        elif not (d == 2 and X[i-1][1] == 1):
            Y.append((u, d))
    return Y


def digits(X):
    return "".join(str(d) for _, d in X)


def half_shift_tests():
    """Two switches: change the second endpoint, change the two sources.

    At w_i = u_i.r join u_(i+1).l, the typed edge points to w_(i+s),
    s = -1 (printed) or +1 (forward). The next name is
    u_(i+1).l join u_(i+s).r. For s=+1 it reduces to u_(i+1).
    Printing a word alone would hide this test of the names.
    """
    print("Definition 4 | endpoints on the three-cycle")
    for n in range(1, 7):
        incidence(n)
    # The three-site witness is the one from the original question.
    print("Q alone | input 120, direct tau = 003 in original name order")
    print("  edges     sources    Q^2 word    original names and edges")
    for f, d in product((False, True), repeat=2):
        X = named("120")
        Z = Q(Q(X, f, d), f, d)
        topology = {u: v for u, (_, v) in graph(Z).items()}
        same = topology == {u: v for u, (_, v) in graph(X).items()}
        # If names change, show the word in output traversal order.
        word = "".join(str(graph(Z)[u][0]) for u, _ in X) if same else digits(Z)
        check(same == f and word == (("003" if d else "210") if f else "120"),
              "Q^2 witness", f, d, word)
        print("  %-9s %-10s %-11s %s" % ("forward" if f else "printed",
              "diagram" if d else "printed", word, "yes" if same else "no"))
    total = 0
    for n in range(1, 7):
        for s in product(range(4), repeat=n):
            X = named(s)
            Y = Q(X)
            check(graph(Q(Y)) == graph(tau(X)), "Q^2", s)
            check(graph(Q(Q(X, True, False), True, False)) ==
                  graph(swap(tau(swap(X)))), "opposite transport", s)
            check(graph(swap(Q(swap(Y)))) == graph(X), "TQT Q", s)
            check(graph(I(I(X))) == graph(X), "I^2", s)
            total += 1
    print("  %d named inputs, L=1..6 | forward Q^2=tau, TQT Q=id, I^2=id" % total)
    print("  Forward edges with printed sources give Q^2=tau^(-1).")


# Independent descriptions of the forward evolution after the last merger.
def observed(s):
    """Yield actual split times and sets of (b-label,a-label) from F.

    Dictionary keys are current sites. Values are immutable initial sites.
    With no 12, I only splits. Left daughters precede right daughters.
    Q takes a from the next site and b from this one. A new 12 would
    require a 3 immediately after I, impossible in this regime.
    """
    L = len(s)
    a = {i: i for i, d in enumerate(s) if d in "13"}
    b = {i: i for i, d in enumerate(s) if d in "23"}
    t = 0
    while True:
        # Between splits the ring is fixed, so skip only empty steps.
        dt = min((y - x) % L for x in b for y in a)
        t += dt
        a = {(y - dt) % L: j for y, j in a.items()}
        cuts = sorted(a.keys() & b.keys())
        yield t, {(b[x], a[x]) for x in cuts}
        L += len(cuts)
        a = {(y + bisect_left(cuts, y) - 1) % L: j for y, j in a.items()}
        b = {x + bisect_right(cuts, x): i for x, i in b.items()}
        t += 1


def double_cover():
    """What does one a learn from encounter times alone?

    Forget the auxiliary particle labels. Doubling a cyclic word commutes
    with the parallel rewrite I (including the seam) and with the edge rule
    Q. The two copies of any a therefore see the base encounter schedule
    for all time. The identity of the b at an encounter need not lift to
    the same copy. This argument concerns timing only. It leaves open what
    an observer with access to vertex names could measure.
    """
    print("One a at the first 3 | times alone vs identity of its partner")
    records = []
    for s in ("2330", "23302330"):
        x = s.index("3")  # both particles start here
        hits = []
        for t, pairs in observed(s):
            hits.extend((t, i) for i, j in pairs if j == x)
            if len(hits) >= 24:
                break
        times = [t for t, i in hits]
        same = [t for t, i in hits if i == x]
        p, q = populations(s)
        check(len(same) >= 3 and all(c - 2*b + a == p*q
              for a, b, c in zip(same, same[1:], same[2:])), "returns", s)
        check(hits[3] == (5, x if len(s) == 4 else x+4), "partner", s)
        records.append(times)
        print("  %-8s  any b: %s ...   original b: %s ...   second difference: %d"
              % (s, times[:7], same[:3], p*q))
    check(records[0] == records[1], "cover", records)


def clocks(s):
    """Compute (first meeting, first return interval) on the initial lift.

    Fix b at x and a at y >= x. Let C count x < u <= v < y with b(u),a(v).
    Before they meet, h interior splits change y-x by h-1 and C by -h.
    Endpoint splits add no interior sites. No inward pair can enter.
    Particles of each species keep their order, so a counted pair crosses
    before it can leave. Hence the meeting time is y-x+C.

    Successive copies y+kL give successive meetings of the same pair.
    Extending the arc by L adds p new a positions to the sum for C.
    In the following strip each has q more preceding b's. Thus the
    second difference is P=pq. Every first return interval is at least L,
    so at most P splits occur in [0,L), with equality iff all T0 < L.
    A nearest inward pair has C=0, giving the lower bound of one.
    """
    first, out = {}, {}
    L = len(s)
    for x in range(L):
        if s[x] not in "23":
            continue
        nb = C = 0
        for d in range(2*L):
            y = (x + d) % L
            if s[y] in "13":
                if d < L:
                    first[x, y] = d + C
                else:
                    t0 = first[x, y]
                    out[x, y] = (t0, d + C - t0)
            if d:  # Exclude x. Include this site only for later endpoints.
                nb += s[y] in "23"
                if s[y] in "13":
                    C += nb
    return out


def event(t0, v, P, k):
    return t0 + k*v + P*k*(k-1)//2


def count_before(t0, v, P, t):
    """Exact count N of meetings strictly before t, by integer inversion.

    For k>=0 choose B>=max(1,v/P,sqrt(2*t0/P)). Then
        P*k*(k-1)/2 <= T(k) <= P*(k+B)^2/2.
    T(N)>=t and, for N>0, T(N-1)<t give
        sqrt(2*t/P)-B <= N < sqrt(2*t/P)+2.
    Summing over P pairs gives L(t)=sqrt(2*P*t)+O_X(1). The fixed
    initial transient just translates time. No regression is used.
    """
    if t <= t0:
        return 0
    b = 2*v - P
    k = (isqrt(b*b + 8*P*(t-1-t0)) - b) // (2*P)
    check(event(t0, v, P, k) < t <= event(t0, v, P, k+1), "root", t0, v, P, t)
    return k + 1


def populations(s):
    return s.count("1") + s.count("3"), s.count("2") + s.count("3")


def start(s):
    """Apply the full rule until no cyclic 12 remains. Word origins may rotate."""
    m = 0
    while "12" in s+s:
        s = digits(Q(I(named(s))))
        m += 1
    return m, s


def verify(s, returns, detail=None):
    L = len(s)
    p, q = populations(s)
    P = p*q
    check(P and "12" not in s + s, "requires both types and no cyclic 12", s)
    c = clocks(s)
    check(len(c) == P and min(v for _, v in c.values()) >= L, "pairs", s)
    # The time limit includes the requested return of every pair.
    stop = 1 + max(event(t0, v, P, returns) for t0, v in c.values())
    seen = dict.fromkeys(c, 0)
    deltas = [0]*L
    for t, pairs in observed(s):
        if t >= stop:
            break
        if t < L:
            deltas[t] = len(pairs)
        for pair in pairs:
            k = seen[pair]
            want = event(*c[pair], P, k)
            check(t == want, "wrong meeting", s, pair, k, t, want)
            seen[pair] += 1
    for pair, n in seen.items():
        check(n == count_before(*c[pair], P, stop), "missing meeting", s, pair, n)

    # Separate dense implementation, including the name algebra.
    X = named(s)
    sizes = [L]
    for t, delta in enumerate(deltas):
        X = Q(I(X))
        check(len(X) == sizes[-1] + delta, "F vs tagged evolution", s, t)
        sizes.append(len(X))
    gain = sizes[-1] - L
    check(1 <= gain <= P and gain == sum(t0 < L for t0, v in c.values()),
          "block", s, gain)
    if detail is not None:
        at_t = L + sum(count_before(a, b, P, detail) for a, b in c.values())
        print("  %s   p=%d q=%d   gain=%d/%d   u(0..%d)=%s" %
              (s, p, q, gain, P, L, sizes))
        if P <= 12:
            print("    (T0, first interval) by increasing interval:",
                  sorted(c.values(), key=lambda pair: pair[::-1]))
        print("    calendar u(%d) = %d   |   %d tagged meetings checked before %d"
              % (detail, at_t, sum(seen.values()), stop))
    return gain, sum(seen.values())


def sharpness(p, q):
    """A witness for every p,q >= 1, with no claim of minimal length.

    All b's are weakly to the left of all a's, sharing the site 3.
    No cyclic 12 occurs. For each pair d <= p+q-2 and C <= (p-1)(q-1).
    Thus d+C <= pq-1 < L=pq. The last possible time pq-1 is attained
    by the outermost pair. This also covers the one-site ring.
    """
    s = "2"*(q-1) + "3" + "1"*(p-1) + "0"*((p-1)*(q-1))
    check(populations(s) == (p, q) and len(s) == p*q and "12" not in s+s, s)
    check(max(t for t, _ in clocks(s).values()) == p*q-1, "sharpness", s)
    X = named(s)
    for _ in range(len(s)):
        X = Q(I(X))
    check(len(X) == 2*p*q, "direct sharpness check", s)


def census(limit, returns):
    # Transfer matrix for forbidding 12: nonzero eigenvalues 2 +/- sqrt(3).
    # Remove words missing either species, then average over rotations.
    tr = [2, 4]
    for _ in range(2, limit+1):
        tr.append(4*tr[-1] - tr[-2])
    both = [t - 2**(d+1) + 1 for d, t in enumerate(tr)]
    total = hits = saturated = 0
    for n in range(1, limit+1):
        count = 0
        for w in product("0123", repeat=n):
            s = "".join(w)
            p, q = populations(s)
            if "12" in s+s or not p*q:
                continue
            if any(s[i:]+s[:i] < s for i in range(1, n)):
                continue
            gain, events = verify(s, returns)
            count += 1
            saturated += gain == p*q
            hits += events
        check(n*count == sum(both[gcd(n, j)] for j in range(n)), "Burnside", n, count)
        total += count
    print("L=1..%d | %d rotation classes, %d saturated, %d tagged meetings checked"
          % (limit, total, saturated, hits))


def archived_lengths():
    """Four vm-lab inputs (seeds 202611170..173), independent of the paper's runs.

    Source: github.com/IgorSabirov/vm-lab, commit aae8b9c08543779525b75436c5bd040f44467a60
    analysis/ADD_C1_BLOCK_BOUND_20261211/general/inputs/curves/
    SHA-256 over the concatenated CSV L columns from m to 4096 inclusive,
    comma-separated ASCII decimal integers in seed order, no final newline.
    """
    words = (
        "2032132311311212302110113200220022003133033313123002332111322201231320133320212103031103130132210112",
        "1003222111221200132233200212302021101002002320003023022312112013100133000222201100033032022032221021",
        "2110330103331310222033133032032313300210303233333033120010201223301002232132012201000002101200210322",
        "2133023202322101033112030121030001202120332102200033303232030030133033320021113211311230132111321211",
    )
    lengths = []
    for word in words:
        m, s = start(word)
        c = clocks(s)
        delta = [0]*(4096-m)
        for a, v in c.values():
            k = 0
            while (t := event(a, v, len(c), k)) < len(delta):
                delta[t] += 1
                k += 1
        lengths.append(len(s))
        for h in delta:
            lengths.append(lengths[-1]+h)
    digest = sha256(",".join(map(str, lengths)).encode("ascii")).hexdigest()
    check(digest == "3f11c31a77f1750ca8488b8768ccf0dd7eddcec649cd2a65c3f4d7c48762a8d0",
          "archived lengths", digest)
    print("Archive | %d lengths including four initial values, %d transitions"
          % (len(lengths), len(lengths)-len(words)))


def main():
    cli = ArgumentParser(description="C1 half-shift and expansion checks, arXiv:2306.07121v2")
    cli.add_argument("--full", action="store_true", help="extend census to L<=9 and check four archived runs")
    cli.add_argument("--returns", type=int, default=2, help="minimum returns per pair after its first meeting (>=2)")
    cli.add_argument("--time", type=int, default=10**12, help="calendar query from merger-free start, t>=0")
    cli.add_argument("--word", help="also check this cyclic word, digits a+2b")
    args = cli.parse_args()
    if args.returns < 2 or args.time < 0:
        cli.error("require --returns >= 2 and --time >= 0")
    s = args.word
    if s is not None and (set(s)-set("0123") or min(populations(s)) == 0):
        cli.error("--word requires digits 0..3 and both particle types")
    half_shift_tests()
    double_cover()
    print("Forward F=QI | Eq. (26) and Theorem 1 | split at t increments u(t+1)")
    for p, q in product(range(1, 10), repeat=2):
        sharpness(p, q)
    print("  Sharpness at L=pq | checked all 81 ordered pairs 1 <= p,q <= 9")
    for w, gain in (("2330", 6), ("2303", 5)):
        check(verify(w, args.returns, args.time)[0] == gain, "example", w)
    if s is not None and s not in ("2330", "2303"):
        m, w = start(s)
        print("  %s | time origin reset after %d steps" % (s, m))
        verify(w, args.returns, args.time)
    census(9 if args.full else 6, args.returns)
    if args.full:
        archived_lengths()


if __name__ == "__main__":
    main()
