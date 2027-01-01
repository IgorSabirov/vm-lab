"""Exact ensemble statistics for port transport Q on a fixed, indexed ring.

Requires Python 3 and SymPy. States in mu may be correlated in any way.
A state is a tuple of nonnegative integer words; each word has 2*pairs bits.
"""
from collections import Counter
from itertools import count

from sympy import Rational, SparseMatrix, eye, zeros


def at_time(ring, t, pairs):
    """Closed form of Q^t: bit positions 0,2,... move, positions 1,3,... stay."""
    if not ring or pairs < 1 or any(w < 0 or w.bit_length() > 2*pairs for w in ring):
        raise ValueError("Expected a nonempty ring of words of width 2*pairs")
    moving = sum(1 << k for k in range(0, 2*pairs, 2))
    fixed = moving << 1
    L = len(ring)
    return tuple((w & fixed) | (ring[(i+t) % L] & moving) for i,w in enumerate(ring))


class Ensemble:
    def __init__(self, mu, pairs):
        weights = {tuple(x): Rational(p) for x,p in mu.items() if p}
        if sum(weights.values()) != 1 or any(p < 0 for p in weights.values()):
            raise ValueError("Probabilities must be nonnegative and sum to one")
        self.length = len(next(iter(weights)))
        if any(len(x) != self.length for x in weights):
            raise ValueError("All states must use the same ring length")
        # Enumerate only cycles reached from the supplied distribution.
        self.states, self.cycles = [], []
        seen = set()
        for start in weights:
            if start in seen:
                continue
            states = []
            for t in count():
                x = at_time(start, t, pairs)
                if x in seen:
                    assert x == start
                    break
                seen.add(x)
                states.append(x)
            offset = len(self.states)
            self.states.extend(states)
            self.cycles.append(list(range(offset, offset + len(states))))
        n = len(self.states)
        entries = {(cycle[(k+1) % len(cycle)], i): 1
                   for cycle in self.cycles for k,i in enumerate(cycle)}
        self.K = SparseMatrix(n,n,entries)
        self.mu = SparseMatrix(n,1,{(i,0):weights[x] for i,x in enumerate(self.states)
                                    if x in weights})

    def after(self, t):
        return self.K**(t % self.length) * self.mu

    def time_average(self):
        """Apply the exact Cesaro projector without storing its dense cycle blocks."""
        p = zeros(len(self.states),1)
        for cycle in self.cycles:
            weight = sum(self.mu[i] for i in cycle) / len(cycle)
            for i in cycle:
                p[i] = weight
        return p

    def observe(self, distribution, read):
        answer = Counter()
        for x,p in zip(self.states, distribution):
            if p:
                answer[read(x)] += p
        return dict(answer)


if __name__ == '__main__':
    v = (0b0110,0b0001)
    m = (0b0110,0b0111)
    e = Ensemble({v:Rational(1,2),m:Rational(1,2)}, pairs=2)
    left = lambda x: format(x[0], '04b')
    avg = e.time_average()
    assert e.K**e.length == eye(len(e.states))
    assert e.K*avg == avg
    assert avg == sum((e.after(t) for t in range(e.length)),zeros(len(e.states),1))/e.length
    assert e.observe(e.after(1),left) == {'0011':Rational(1,2),'0111':Rational(1,2)}
    assert e.observe(avg,left) == {'0110':Rational(1,2),'0011':Rational(1,4),'0111':Rational(1,4)}
    for t in [0,1,10**100,10**100+1]:
        print(f't={t}:', e.observe(e.after(t),left))
    print('Infinite-time average:',e.observe(avg,left))
