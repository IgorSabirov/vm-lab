"""Small independent simulator at the pre-I cut, oriented toward the past."""
from functools import lru_cache
import csv
D = '0123456789ABCDEF'

def decode(w):
    return bytes(D.index(c) for c in w)

def encode(x):
    return ''.join(D[c] for c in x)

def turn(x,i):
    return x[i:]+x[:i]

def joint(x,y):
    # Lexicographic minimum under one simultaneous cyclic shift.
    return min((turn(x,i),turn(y,i)) for i in range(len(x)))

def same(x,y):
    return len(x)==len(y) and x in y+y

def Q(x):
    return bytes((a&5)|(b&10) for a,b in zip(x[-1:]+x[:-1],x))

def local(c):
    F=(0,4,0,0,1,5)
    inv=(0,5,0,0,1,4)
    t=inv if (c&5) and (c&10) else F
    return t[c&5]+2*t[(c>>1)&5]

L=bytes(map(local,range(16)))+bytes(240)
CLOCK=bytes(int(bool(c&5 and c&10 and c!=3)) for c in range(16))+bytes(240)
SUB={3:b'\x01\x02',12:b'\x08\x04'}
TYPE=('','S1','S2','J1','J2')

@lru_cache(maxsize=131072)
def step(x):
    # Choose the seam consistently for runs with identical commands. Encode
    # indices as 4*site+kind, where kind=0,1,2,3 for S1,S2,J1,J2.
    seam=int((x[-1],x[0]) in ((1,2),(8,4)))
    z=turn(x,-1) if seam else x
    e=sum(z.translate(CLOCK)); out=bytearray(); actions=bytearray()
    n=len(z); i=0
    while i<n:
        a=z[i]; j=(i-seam)%n
        if a==3 or a==12:
            out+=SUB[a];actions.append(4*j+int(a==12))
        elif a==1 and i+1<n and z[i+1]==2:
            e+=1;out.append(3);actions.append(4*j+2);i+=1
        elif a==8 and i+1<n and z[i+1]==4:
            out.append(12);actions.append(4*j+3);i+=1
        else: out.append(a)
        i+=1
    return Q(bytes(out).translate(L)),e,bytes(actions)

def traj(x,n=72):
    e=bytearray();length=bytearray();ops=[];z=x
    for _ in range(n):
        z,m,i=step(z);e.append(m);length.append(len(z));ops.append(i)
    assert same(x,z)
    return bytes(e),bytes(length),tuple(ops)

def read(path):
    with open(path) as f: yield from csv.DictReader(f)

def display(ops):
    return ' '.join(f'{TYPE[(c%4)+1]}@{c//4}' for c in ops) or '-'

def occupancy(x):
    return tuple((bool(c&5),bool(c&10)) for c in x)
