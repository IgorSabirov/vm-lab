"""Exact independent check of obstructions. Uses integers, lists of port colours, no C++ code."""
from collections import Counter
from math import prod
from itertools import product,permutations
from pathlib import Path
import csv,sys
def decode(v):
    return (v&1)+((v&4)//2),((v&2)//2)+((v&8)//4)
def m(a,b):return (a&1)+2*(b&1)+2*(a&2)+4*(b&2)
def parse(w):return tuple(decode(int(x,16)) for x in w)
def weight(w):return ''.join(str(sum((m(*p)>>i)&1 for p in w))for i in range(4))
def measure(items):return prod(c**c for c in Counter(items).values())
def profile(w):
    a,b=zip(*w)
    n=len(w)
    return n,measure(a)*measure(b),tuple(measure(zip(b,a[d:]+a[:d])) for d in range(n))
