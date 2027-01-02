"""Finite-volume bias bound by tracking the central occupied A port, on both rays."""
from math import log10
h=8191
t=1024
num=8*2**h
den=5**(h-3*t)
assert num*10**1111<den
print('n, n_prime >=',2*h+1,'t <=',t,'log10 bound',log10(num)-log10(den))
