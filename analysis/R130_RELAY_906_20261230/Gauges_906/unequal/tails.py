from different_full import *
from collections import defaultdict
from multiprocessing import Pool
Q=(156,637,1924)
def f(g):
    # Prefix tree. Discard a branch as soon as the recorded word is unique.
    d=[g]
    for s in (1,-1):
        bins=[[dense.parse(w)for w in colours(g)]]
        for h in range(1,97):
            children=[]
            for v in bins:
                y=defaultdict(list)
                for x in v:
                    _,z=dense.step(x,s)
                    y[sample(x if s>0 else z,Q)].append(z)
                children.extend(k for k in y.values()if len(k)>1)
            bins=children
            if not bins:break
        d.extend([729-sum(len(k)-1 for k in bins),h if not bins else ''])
    return d
if __name__=='__main__':
 with open('main.csv')as h:
    R=list(csv.reader(h))[1:]
 with Pool(7) as p,open('one_sided.csv','w')as h:
    wr=csv.writer(h,lineterminator='\n');wr.writerow('geometry n_plus h_plus n_minus h_minus'.split())
    for out,r in zip(p.imap(f,[r[0]for r in R]),R):
        for j in (2,4):
            if r[j]:assert int(r[j])==out[j]
        wr.writerow(out);h.flush()
