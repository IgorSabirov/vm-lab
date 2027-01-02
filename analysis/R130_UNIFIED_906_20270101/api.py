"""Public adapters. In particular 'A' is a hex digit. WORDS['A'] is a 24-cell example."""
from .kernel import Engine, run, WORDS, FULL, canonical
from .lower import out
from .tagged import TaggedRing, format_ops

def deterministic(upper,lower="",sign=1,steps=9,kind="G",labels=False):
    """Emit the cyclic words and event tape. Joint rotations of both rows are immaterial."""
    if steps<1 or sign not in (1,-1):raise ValueError("invalid steps or sign")
    if labels and kind!="G":raise ValueError("port labels require G")
    if labels:
        ring=TaggedRing(upper,lower)
        frame=ring.initial
    else:
        H=Engine(upper)
        state=H.init(lower=lower)
    for t in range(1,steps+1):
        if labels:
            frame,ops,event=ring.step(frame,sign)
            state=frame.state
        else:
            state,event=H.classical(state,sign,kind)
        _,b,w=state
        record=dict(step=t,sign=sign,upper=out(b),lower=out(w),length=len(b),
                    **dict(zip("trigger splits M J c13 c31 U Bc Bw Vhidden".split(),event,strict=True)))
        if labels:
            record.update(commands=format_ops(ops),ports=frame.ports,colours=frame.colours())
        yield record

def two_rows(z,s=1,l="G"):
    """rings.step interface. Equal up to one joint cyclic rotation. Old F bypassed L."""
    top,bottom=z
    if len(top)!=len(bottom):raise ValueError("unequal lengths")
    H=Engine(out(top))
    (_,b,w),_=H.classical(H.init(lower=out(bottom)),s,"C1" if l=="F" else l)
    return tuple(b),tuple(w)

def named(w):
    return tuple((("atom",i),s) for i,s in enumerate(w))

def word(z):
    return tuple(x for _,x in z)

def _legacy(z,s,coupling):
    """Bridge the ('atom','l','r','v') grammar used by Hybrid_906.py."""
    H=Engine(out(word(z)))
    def put(v):
        if v[0]=="atom":return H.put(*v)
        if v[0] in ("l","r"):return H.half(put(v[1]),int(v[0]=="r"))
        if v[0]=="v":return H.join(put(v[1]),put(v[2]))
        raise ValueError("unknown name")
    def tree(k):
        a=H.names[k]
        if a[0]=="atom":return a
        return ({"L":"l","R":"r","pair":"v"}[a[0]],*(tree(j) for j in a[1:]))
    start=(tuple(put(v) for v,_ in z),bytes(word(z)),bytes(len(z)))
    (n,b,w),_=H.classical(start,s,"G" if coupling else "S")
    return tuple((tree(k),x) for k,x in zip(n,b))

def step(z,coupling=True):
    return _legacy(z,1,coupling)

def undo(z,coupling=True):
    return _legacy(z,-1,coupling)
