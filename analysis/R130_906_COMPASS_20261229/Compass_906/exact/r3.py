import sys, itertools as it
import Hybrid_906 as H
best = 0
for pos in it.combinations(range(8),3):
    for vals in it.product((1,2,4,8,5,10), repeat=3):
        if not any(x&5 for x in vals) or not any(x&10 for x in vals): continue
        x=[0]*8
        for p,v in zip(pos,vals): x[p]=v
        z=H.named(x)
        for t in range(1,12):
            y=H.step(z)
            if y!=H.step(z,False): break
            z=y
        else:raise AssertionError(x)
        best=max(best,t)
print(best)
