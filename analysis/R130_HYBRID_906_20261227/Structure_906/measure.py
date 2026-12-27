"""Collect lengths using the original named graph engine. No colour data exported."""
import Hybrid_906 as H
import json
def trace(w,r):
    a=b=H.named(tuple(int(x,16) for x in w))
    out=[]
    for _ in range(r):
        a=H.step(a)
        b=H.undo(b)
        out.append((len(a),len(b)))
    return out
if __name__=='__main__':
    print(json.dumps({w:trace(w,r) for w,r in [('3',4),('30',7),('46',19),('7E',9)]}))
