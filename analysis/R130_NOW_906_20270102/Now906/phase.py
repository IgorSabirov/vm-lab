"""One A and one B, empty lower row. Pair (p,f) read at the same instant."""
from collections import Counter
import csv,sys

def read(n,law,i,a,b):
    # A at 0, B at i. A and B have colour labels 1,2,3.
    def gamma(j,A,B):
        return (int(j==0 and A==B and A in (1,2))
                -int(j==1 and A==B==1)-int(j==n-1 and A==B==2))
    def inv(c):
        return (3,1,2)[c-1] if i==0 and law=='G' else (2,1,3)[c-1]
    return gamma((i-1)%n,inv(a),inv(b)),gamma(i,a,b)

def tables(n,writer=None):
    tab={law:Counter() for law in 'SG'}
    changes=[]
    for i in range(n):
        for a in range(1,4):
            for b in range(1,4):
                z=[0]*n
                z[0]=(1,4,5)[a-1];z[i]|=(2,8,10)[b-1]
                word=''.join(format(y,'X') for y in z)
                s,g=[read(n,law,i,a,b) for law in 'SG']
                tab['S'][s]+=1;tab['G'][g]+=1
                if s!=g: changes.append((i,a,b,s,g))
                if writer:writer.writerow((n,i,a,b,word,*s,*g))
    if n>=4:
        assert changes==[(0,1,1,(-1,1),(0,1)),(0,3,3,(0,0),(-1,0))]
    for law,T in tab.items():
        assert sum(T.values())==9*n
        assert sum(k*(p-f)**3 for (p,f),k in T.items())==(6 if law=='G' else 0)
    return tab
if __name__=='__main__':
    writer=csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow('n offset A B upper p_S f_S p_G f_G'.split())
    for i in range(2,16):tables(i,writer)
