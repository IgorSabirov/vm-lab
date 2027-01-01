"""Local reversible motion. No global class, test of closure, clock or detector."""
from fractions import Fraction as F

HALF = F(1, 2)
SITES = range(4)
WEIGHTS = (HALF,) * 4
# A basis of alternating 3-forms. Pull back the destination's ordered triple.
EPS = {(0,1,2): 1, (1,2,0): 1, (2,0,1): 1,
       (0,2,1): -1, (2,1,0): -1, (1,0,2): -1}


def wire(f):
    """Coefficient of the transported local orientation, in local coordinates."""
    return EPS[tuple(f.index(j) for j in range(3))]


def links(rules, weights=WEIGHTS):
    return tuple(w * wire(f) for w, f in zip(weights, rules))


def free(v):
    return 0


def onsite(v):
    return -v / (1 + v)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def transpose(m):
    return tuple(zip(*m))


def mul(a, b):
    cols = transpose(b)
    return tuple(tuple(dot(row, col) for col in cols) for row in a)


def rows(edges, intensities, force):
    """Map two successive layers to two layers. Rows depend on local data only."""
    m = [[0]*8 for _ in range(8)]
    for i in SITES:
        m[i][4+i] = 1
        m[4+i][i] = -1
        m[4+i][4+(i-1)%4] = edges[i-1]
        m[4+i][4+(i+1)%4] = edges[i]
        m[4+i][4+i] = force(intensities[i])
    return tuple(map(tuple, m))


def forward(c, edges, force):
    """Gram matrix of the eight vectors. No individual vector has to be chosen."""
    g = rows(edges, [c[i][i] for i in range(4,8)], force)
    return mul(mul(g, c), transpose(g))


def backward(c, edges, force):
    """Solve explicitly for the older layer, using the left layer's intensities."""
    g = rows(edges, [c[i][i] for i in SITES], force)
    inv = tuple(row[4:] + row[:4] for row in g[4:] + g[:4])
    return mul(mul(inv, c), transpose(inv))


def advance(p, q, edges, force):
    """Independent representation by local vectors, with arbitrary dimension."""
    return tuple(tuple(edges[i-1]*l + edges[i]*r - old + force(dot(q[i], q[i]))*here
                       for l,r,old,here in zip(q[i-1], q[(i+1)%4], p[i], q[i]))
                 for i in SITES)


def linear(p, q, signs):
    """One real component, equal weights 1/2. All inputs are exact rationals."""
    return tuple((signs[i-1]*q[i-1]+signs[i]*q[(i+1)%4])*HALF - p[i]
                 for i in SITES)
