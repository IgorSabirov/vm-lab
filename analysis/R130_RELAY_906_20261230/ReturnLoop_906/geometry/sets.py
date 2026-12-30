"""Small integer polyhedron wrapper, exact Presburger feasibility via libisl."""
from ctypes import *
from functools import lru_cache
import ctypes.util,os
lib=CDLL(ctypes.util.find_library('isl') or 'libisl.so.23')
def load(name,out,*args):
 fn=getattr(lib,'isl_'+name);fn.restype=out;fn.argtypes=args;return fn
P=c_void_p;C=c_char_p;I=c_int
ctx=load('ctx_alloc',P)()
read=load('set_read_from_str',P,P,C)
free=load('set_free',P,P)
isempty=load('set_is_empty',I,P)
sample=load('set_sample_point',P,P)
rep=load('point_to_str',C,P)
copy=load('set_copy',P,P)
def primitive(n,i):return tuple(int(j==i)for j in range(n+1))
def add(a,b):
 if isinstance(b,int):return (*a[:-1],a[-1]+b)
 return tuple(x+y for x,y in zip(a,b))
def sub(a,b):
 if isinstance(b,int):return add(a,-b)
 return tuple(x-y for x,y in zip(a,b))
@lru_cache(None)
def ex(x):
 return '(0'+''.join(f'{v:+d}x{i}'for i,v in enumerate(x[:-1])if v)+f'{x[-1]:+d})'
@lru_cache(None)
def base(n):return '{ ['+','.join(f'x{i}'for i in range(n))+'] : '+ ' and '.join(f'x{i}>=0'for i in range(n))
def make(n,guard):
 t=base(n)+''.join(' and '+u for u in guard)+' }'
 z=read(ctx,t.encode())
 assert z,t
 return z
@lru_cache(50000)
def possible(n,guard):
 z=make(n,guard);k=isempty(z);free(z);assert k>=0;return not k
def witness(n,guard):
 z=make(n,guard);return rep(sample(z)).decode()
def split(cond,guard,n):
 ans=[]
 for i,c in enumerate(cond):
    g=guard+(c,)
    if possible(n,g):ans.append((i,g))
 assert ans,(guard,cond)
 if len(ans)==1:yield ans[0][0],guard
 else:yield from ans
def choose(x,g):
 if not any(x[:-1]):
    assert x[-1]>=0
    yield bool(x[-1]),g;return
 yield from split((ex(x)+'=0',ex(x)+'>0'),g,len(x)-1)
def parity(x,g):
 if all(i%2==0 for i in x[:-1]):yield x[-1]%2,g;return
 yield from split((ex(x)+' mod 2 = 0',ex(x)+' mod 2 = 1'),g,len(x)-1)
