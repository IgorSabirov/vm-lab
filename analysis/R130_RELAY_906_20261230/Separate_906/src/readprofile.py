import math
from collections import Counter
from fractions import Fraction
def f(z):return math.prod(n**n for n in Counter(z).values())
def O(w):
    n=len(w);a=[i&5 for i in w];b=[i&10 for i in w]
    c=Fraction(n**n,f(a)*f(b))
    return tuple(c*f(zip(a[j:]+a[:j],b)) for j in range(n))
