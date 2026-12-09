"""Coherent superposition of two forward updates on one two-particle ADD orbit.
Run with Python 3 (standard library). Writes the orbit, witness, threshold and basis-control tables beside this script.
"""
from csv import DictWriter
from fractions import Fraction as Fr
from math import comb, log
from pathlib import Path

OUT = Path(__file__).resolve().parent

def canonical(word):
    # Quotient by rotations of the origin on an oriented, unnamed cycle.
    return min(word[i:] + word[:i] for i in range(len(word)))

def interact(word):
    # This implementation is expressly restricted to one particle per direction.
    assert sum(bool(v & 1) for v in word) == sum(bool(v & 2) for v in word) == 1
    if 3 in word:
        i = word.index(3)
        return canonical(word[:i] + (1, 2) + word[i+1:])
    for i, value in enumerate(word):
        if value == 1 and word[(i+1) % len(word)] == 2:
            rotated = word[i:] + word[:i]
            return canonical((3,) + rotated[2:])
    return word

def half_shift(word, direction):
    # Oriented bond midpoint convention. The two directions advance by a
    # half-edge in opposite directions, up to a common change of origin.
    size = len(word)
    return canonical(tuple((word[(i+direction) % size] & 1) | (word[i] & 2)
                           for i in range(size)))

def full_transport(word):
    size = len(word)
    return canonical(tuple((word[(i+1) % size] & 1) | (word[(i-1) % size] & 2)
                           for i in range(size)))

def forward(word):
    return half_shift(interact(word), 1)

def inverse(word):
    return interact(half_shift(word, -1))

def orbit(count):
    word = canonical((3, 0, 0))
    values = []
    for _ in range(count):
        assert inverse(forward(word)) == forward(inverse(word)) == word
        assert interact(interact(word)) == word
        assert half_shift(half_shift(word, 1), 1) == full_transport(word)
        values.append(word)
        word = forward(word)
    assert len(set(values)) == count
    return values

def export(name, rows):
    with (OUT/name).open("w", newline="", encoding="utf-8") as file:
        writer = DictWriter(file, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)

def experiment(width, states):
    amplitudes = [comb(width,j) for j in range(width+1)]
    norm = comb(2*width, width)
    def overlap(k):
        return Fr(comb(2*width,width+k), norm) if k <= width else Fr(0)
    def shifted(k):
        return ([0]*k + amplitudes + [0]*(3-k))
    reference, inserted, one, two = map(shifted, range(4))
    def dot(v,w):
        return sum(a*b for a,b in zip(v,w))
    a1,a2,a3 = map(overlap,(1,2,3))
    assert dot(one,two) == norm*a1
    assert dot(reference,one) == norm*a2 and dot(reference,two) == norm*a3
    assert dot(reference,inserted) == norm*a1
    sizes = [len(g) for g in states[:len(one)]]
    rows = []
    def add(label, weights, prob_ref, prob_selection):
        total = sum(weights)
        mean = Fr(sum(v*q for v,q in zip(sizes,weights)), total)
        entropy = sum(float(Fr(q,total))*log(comb(2*v,2)) for q,v in zip(weights,sizes))
        rows.append(dict(width=width,case=label,mean_V=float(mean),reference_probability=float(prob_ref),
                         selection_probability=float(prob_selection),mean_boltzmann_entropy_nats=entropy,
                         V_exact=str(mean),reference_exact=str(prob_ref),selection_exact=str(prob_selection)))
        return mean
    in_mean = add('inserted', [a*a for a in inserted], a1*a1, 1)
    branch_one = add('one_forward_step', [a*a for a in one], a2*a2, 1)
    branch_two = add('two_forward_steps', [a*a for a in two], a3*a3, 1)
    # Orthogonal readout to the selected port: Kraus operator sqrt(6)/5 (U+U^2).
    rejected_weights = [6*(u+v)**2 for u,v in zip(one,two)]
    rejected_success = Fr(sum(rejected_weights),25*norm)
    rejected_return = 6*(a2+a3)**2 / (25*rejected_success)
    rejected = add('rejected_other_port',rejected_weights,rejected_return,rejected_success)
    for eta in [Fr(0),Fr(1,2),Fr(99,100),Fr(1)]:
        weights = [9*u*u+4*v*v-12*eta*u*v for u,v in zip(one,two)]
        den = 13-12*eta*a1
        assert Fr(sum(weights),norm) == den
        p = (9*a2*a2+4*a3*a3-12*eta*a2*a3)/den
        success = den/25
        mean = add(f'selected_eta_{eta}',weights,p,success)
        if eta == 1:
            assert success + rejected_success == 1
            assert success*mean + rejected_success*rejected == (3*branch_one+2*branch_two)/5
            assert p == (3*a2-2*a3)**2/(13-12*a1)
            if width == 32:
                assert mean < in_mean < min(branch_one,branch_two) and p > a1*a1
        if eta == 0:
            assert mean == (9*branch_one+4*branch_two)/13
            if width == 32:
                assert mean > in_mean and p < a1*a1
    # Both gains have affine numerators and a strictly positive denominator.
    # Their physical zero is the fraction of off-diagonal coherence required.
    def volume_gap(eta):
        return sum((9*u*u+4*v*v-12*eta*u*v)*(size-in_mean)
                   for u,v,size in zip(one,two,sizes))
    zero, full = volume_gap(0), volume_gap(1)
    eta_volume = zero/(zero-full)
    eta_return = (13*a1*a1-9*a2*a2-4*a3*a3)/(12*(a1**3-a2*a3))
    if width == 32:
        assert 0 < eta_volume < Fr(99,100) < eta_return < 1
    return rows, dict(width=width, eta_volume=float(eta_volume), eta_return=float(eta_return),
                      volume_threshold_exact=str(eta_volume),return_threshold_exact=str(eta_return))

if __name__ == '__main__':
    words = orbit(68)
    export("orbit.csv",[dict(step=i, vertices=len(g), word="".join(map(str,g))) for i,g in enumerate(words)])
    rows = []
    thresholds = []
    for width in [4,8,16,32,64]:
        batch, boundary = experiment(width,words)
        rows.extend(batch)
        thresholds.append(boundary)
    export('thresholds.csv',thresholds)
    export("witnesses.csv",rows)
    # A basis graph at injection. The two branches occupy distinct basis states.
    i=17
    assert len({words[i], words[i+1], words[i+2]}) == 3
    control=[]
    for eta in [0,1]:
        control.append(dict(initial_index=i, record_overlap=eta, V_in=len(words[i]),
                            V_branch1=len(words[i+1]), V_branch2=len(words[i+2]),
                            V_selected=str(Fr(9*len(words[i+1])+4*len(words[i+2]),13)),
                            success="13/25",return_to_input=0))
    export("basis_control.csv",control)
    for r in rows:
        if r['width']==32:
            print(r['case'],r['mean_V'],r['reference_probability'],r['selection_probability'],r['mean_boltzmann_entropy_nats'])
