"""Exact excerpt of Audit_906/colour_q7/lineage.py. Tags are passive."""
ZERO = ('', 0)
FREE = (0, 2, 1, 3)
MEET = {1: (0, 2, 3, 1), -1: (0, 3, 1, 2)}

def word(z):
    return ''.join('0123456789ABCDEF'[(0,1,4,5)[a[1]] + (0,2,8,10)[b[1]]] for a,b in z)

def canonical(z):
    return min(z[i:]+z[:i] for i in range(len(z)))

def Q(z, sign):
    return tuple((z[(i+sign)%len(z)][0], cell[1]) for i,cell in enumerate(z))

def L(z, sign):
    def change(cell):
        m = MEET[sign] if cell[0][1] and cell[1][1] else FREE
        return tuple((tag,m[col]) for tag,col in cell)
    return tuple(map(change,z))

def I(z):
    """Simultaneous involution. Identical treatment of the cyclic seam."""
    out = []
    operations = []
    n = len(z)
    for i,(a,b) in enumerate(z):
        c,d = z[(i+1)%n]
        e,f = z[i-1]
        if a[1] == b[1] == 1:
            out.extend(((a,ZERO),(ZERO,b)))
            operations.append(('S1',a[0],b[0]))
        elif a[1] == b[1] == 2:
            out.extend(((ZERO,b),(a,ZERO)))
            operations.append(('S2',a[0],b[0]))
        elif (a[1],b[1],c[1],d[1]) == (1,0,0,1):
            out.append((a,d))
            operations.append(('J1',a[0],d[0]))
        elif (a[1],b[1],c[1],d[1]) == (0,2,2,0):
            out.append((c,b))
            operations.append(('J2',c[0],b[0]))
        elif (e[1],f[1],a[1],b[1]) not in ((1,0,0,1),(0,2,2,0)):
            out.append((a,b))
    return tuple(out), frozenset(operations)

def locate(z,tag):
    for cell in z:
        for k in (0,1):
            if cell[k][0] == tag:
                return cell[k][1],cell[1-k][0]
    raise AssertionError

def recolour(z,tag,alt):
    return tuple(tuple((p,alt if p==tag else c) for p,c in cell) for cell in z)

def names(x):
    return ' '.join('/'.join(op) for op in sorted(x))

def before_I(after_L,s):
    return after_L if s>0 else Q(after_L,-1)

def after_I(before_L,s):
    return Q(before_L,1) if s>0 else before_L

