"""Read the first catalytic pulse in the lower row, outside the 906.3 evolution."""
import json
import sys

def pulse(lower):
    """Only the current lower word is observed. No upper, sign or clock."""
    w = tuple(int(c,16) for c in lower)
    if not w:
        raise ValueError("missing lower row")
    out = []
    for i, v in enumerate(w):
        if v & 3 != 3:
            continue
        right = w[(i+1) % len(w)]
        if right not in (9,13,6,14):
            continue
        sigma = 1 if right in (9,13) else -1
        j = (i-3*sigma) % len(w)
        out.append(dict(i=i, right=f"{right:X}", sigma=sigma, j=j, Z=1-(w[j]&1)))
    if not out:
        return None
    if len(out)>1:
        return dict(status="ambiguous", candidates=out)
    return dict(status="pulse", **out[0])

def first(rows):
    # The sign only groups records of two independently prepared rays.
    # Require consecutive ticks from the initial preparation. Report censoring.
    ends, result = {}, {}
    for r in rows:
        if r.get("mode","G")!="G":
            raise ValueError("Input must come from run --mode G")
        s, t = r["sign"], r["step"]
        if s not in (1,-1) or t!=ends.get(s,0)+1:
            raise ValueError("Need one contiguous observation starting at tick 1 per sign")
        ends[s]=t
        if s in result:
            continue
        event=pulse(r["lower"])
        if event is not None:
            result[s]=dict(sign=s, step=t, lower=r["lower"], **event)
    if not ends:
        raise ValueError("Empty trajectory")
    return [result.get(s,dict(sign=s,through=t,status="censored")) for s,t in ends.items()]

if __name__=="__main__":
    for event in first(json.loads(x) for x in sys.stdin if x.strip()):
        print(json.dumps(event,ensure_ascii=False))
