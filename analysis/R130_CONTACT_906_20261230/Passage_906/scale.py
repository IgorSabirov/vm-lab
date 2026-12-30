from linear import *
from probe import MD
def main():
    lam,V,p=spectrum()
    rows=[]
    for n in [2048,4096]:
        K,P=make(n,lam,V,p)
        lin=predict(n,(90850,-1,0),'593A0','memory',K,P)
        for power in range(10,15):
            a=2.**(-power)
            x,v=init(90850,0,0);v*=a
            z=parse('593A0');md=MD(1/n)
            for k in range(1,9):
                z,x,v,b=old.tick(md,z,x,v,-1,True,True)
                if k<8:assert (b[0],b[6],b[7])==tuple(lin[k-1][t] for t in ('ring','W','R'))
            md.close()
            assert b[6]==1
            d=b[8];dl=1024*a*lin[7]['test']
            rows.append(dict(rate=n,power=power,amplitude=a,full=d,linear=dl,error=d-dl,
                     normalized=(d-dl)/a,quadratic=(d-dl)/(a*a),R=b[7],ring=b[0]))
    write('scale.csv',rows)
if __name__=='__main__':main()
