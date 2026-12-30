from different_full import *
from multiprocessing import Pool
def f(g):
 return [g]+run(g,(156,637,1924),12)
if __name__=='__main__':
 G=[''.join(t)for k in range(3,7)for t in product('0123',repeat=k)if sum(int(c)&1 for c in t)==sum(int(c)>>1 for c in t)==3]
 with Pool(8) as p,open('main.csv','w')as h:
    wr=csv.writer(h,lineterminator='\n');wr.writerow('geometry n_plus h_plus n_minus h_minus n_both h_both'.split())
    for row in p.imap(f,G):
        assert row[-2]==729 and row[-1]<=9
        wr.writerow(row);h.flush()
