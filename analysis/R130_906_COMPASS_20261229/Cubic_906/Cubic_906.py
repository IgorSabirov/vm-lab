"""Кубическое семейство Need_906 §10 и первые ветвления Compass_906.
Запуск: python3 -B Cubic_906.py 5   (Python 3.10+, стандартная библиотека).
Вход m >= 1, длина N=18m. Полные именованные амплитуды с общим
знаменателем 16^t. Движок взят из Compass_906/cycle/alt/law.py.
D означает наличие хотя бы одной перестройки на входе I.
Вероятности D(t) берутся без промежуточного измерения.
G — исходный классический контроль. Первое ветвление у него не определено.

Для каждого 0 <= i,j,k < m готовим четыре порта A0,B0,A1,B1 цветов 2332
в позициях d+f,0,d+f+e,f, где d=2m+2i, e=4m+j, f=7m+k.
Вперёд ближайшая встреча происходит через d тактов. Она однозначна,
поскольку d чётно. Оба входных цвета на встрече равны 1, оба выходных
цвета равны 2. Следом C делится, и повторная встреча ветвится.
Назад первыми через N-d-f-e тактов сходятся A1,B0 цвета 3. Их маска F
не делится. Обратный цветовой шаг обращается к ней следующим тактом.
Итак, Tp=d+1, Tm=N-d-e-f+1. Пара восстанавливает i и j+k.

На срезе Tp пара A0,B1 находится в f, A1 в f+e, B0 в нуле. Среди
ненулевых масок первой пары возможна 3. Её деление на следующем шаге
одинаково сдвигает B1 и A1, сохраняя их расстояние e. Других
перестроек до встречи A1 с B1 нет. A0 встречает B0 позже, поскольку
f>e. Сближение с A1 до встречи не создаёт 84, так как его цвет равен 3.
В момент Tp+e есть положительная вероятность маски 3. Для joint ветвь
F на срезе Tp оставляет B1 в цвете 3. Для знаковых законов берём B
(цвета 1,3). У её единственного конкурента с тем же цветом A0, маски 3,
к этому времени другая длина из-за деления. Другие варианты имеют
отличный цвет A0. Поэтому названный вклад не гасится. Встреча 33
допускает выход 11. Отсюда td=min{t>Tp: P(D_t)>0}=Tp+e.
Пара с td восстанавливает i,j,k. Это аргумент для всех m.
Дополнительно для малых m проверена вся кривая P(D_t) до 12m-1
и высоты её пиков. Эти числовые проверки не используются для доказательства.
"""
import sys
if not __debug__:raise RuntimeError("Run without -O")
l=sys.modules[__name__]
"""Independent named-ring implementation. No imports from qsrc.
Gaussian integer numerators, factor 4**min(nA,nB) per time step.
A name ID is an interned reduced tree, with no hashes as identity.
"""
from itertools import product
from functools import lru_cache
from math import gcd
O=(0,0)
E=(1,0)
def mul(x,y):
    a,b=x;c,d=y
    return (a*c-b*d,a*d+b*c)
def add(x,y):return (x[0]+y[0],x[1]+y[1])
def neg(x):return (-x[0],-x[1])
def conj(x):return (x[0],-x[1])
def norm(x):return x[0]*x[0]+x[1]*x[1]
def dot(row,x):return tuple(map(sum,zip(*(mul(a,b) for a,b in zip(row,x)))))
def primitive(v):
    n=gcd(*(a for x in v for a in x)) or 1
    return tuple((a//n,b//n) for a,b in v)
def append_rank(piv,row):
    """Exact fraction-free elimination over Q(i). Return True on a new pivot."""
    row=primitive(row)
    for j in range(len(row)):
        if row[j]==O:continue
        if j not in piv:piv[j]=row;return True
        p=piv[j]
        row=primitive(tuple(add(mul(p[j],x),neg(mul(row[j],y))) for x,y in zip(row,p)))
    return False
def word(z):return ''.join('%X'%v for _,v in z)
def counts(z):return tuple(sum(bool(m&k) for _,m in z) for k in (5,10))
def rot(L):
    j=min(range(len(L)),key=lambda i:L[i][0])
    return tuple(L[j:]+L[:j])
def S(m):return ((m&3)<<2)|(m>>2)
def C(m,d):
    # Reversible bit law on occupied encounters, and its algebraic inverse.
    return S(m)^((m&12) if d>0 else (m&3))
@lru_cache(None)
def gate(m,law,d):
    if not (m&5 and m&10):return ((S(m),(4,0)),)
    if law=='G':return ((C(m,d),(4,0)),)
    if law=='joint':
        if S(m)==C(m,d):return ((S(m),(4,0)),)
        return ((S(m),(2,2*d)),(C(m,d),(2,-2*d)))
    assert law in ('plus','minus')
    sg=1 if law=='plus' else -1
    def leg(k):
        # Before S, a colour with current bit set can toggle its past bit.
        b=(m if d>0 else S(m)) & (5*k)
        def end(b):return S(b) if d>0 else b
        if not b&(4*k):return ((end(b),(2,0)),)
        return ((end(b),(sg,d*sg)),(end(b^k),(sg,-d*sg)))
    return tuple((x+y,mul(a,b)) for (x,a),(y,b) in product(leg(1),leg(2)))
class Ring:
    def __init__(self,start):
        self.names=[];self.index={}
        self.start=tuple((self.put('atom',i),int(c,16)) for i,c in enumerate(start))
        self.flux=counts(self.start)
        self.k=min(self.flux)
        self.D=4**self.k
    def put(self,*x):
        if x not in self.index:
            self.index[x]=len(self.names);self.names.append(x)
        return self.index[x]
    def half(self,u,r):
        a=self.names[u]
        if a[0]=='pair':return a[1+r]
        return self.put('R' if r else 'L',u)
    def join(self,u,v):
        a=self.names[u];b=self.names[v]
        if a[0]=='L' and b==('R',a[1]):return a[1]
        return self.put('pair',u,v)
    def geom(self,z):
        # Rotate away a possible merger across the distinguished edge.
        if (z[-1][1],z[0][1]) in ((1,2),(8,4)):z=z[-1:]+z[:-1]
        result=[];it=iter(z);here=next(it,None)
        while here:
            u,m=here;here=next(it,None)
            if m in (3,12):
                l,r=(1,2) if m==3 else (8,4)
                result.extend(((self.half(u,0),l),(self.half(u,1),r)))
            elif here and (m,here[1]) in ((1,2),(8,4)):
                result.append((self.join(u,here[0]),m+here[1]));here=next(it,None)
            else:result.append((u,m))
        return tuple(result)
    def move(self,z,d):
        result=[]
        for (u,m),(v,q) in zip(z,z[1:]+z[:1]):
            name=self.join(self.half(u,1),self.half(v,0))
            value=(m&10)|(q&5) if d==1 else (m&5)|(q&10)
            result.append((name,value))
        return tuple(result)
    def edges(self,z,law,d):
        v=self.move(self.geom(z),1) if d==1 else z
        opts=[gate(m,law,d) for u,m in v]
        for choice in product(*opts):
            amp=(self.D,0);a=[]
            for (u,_),(b,c) in zip(v,choice):
                a.append((u,b))
                if c!=(4,0):
                    r,s=mul(amp,c)
                    assert r%4==s%4==0
                    amp=(r//4,s//4)
            y=rot(a if d==1 else self.geom(self.move(tuple(a),-1)))
            yield y,amp
def check_local():
    for law in ['joint','plus','minus','G']:
        for d in [1,-1]:
            for i in range(16):
                row=dict(gate(i,law,d))
                assert sum(norm(v) for v in row.values())==16
                for j in range(16):
                    assert row.get(j,O)==conj(dict(gate(j,law,-d)).get(i,O))
                    col=dict(gate(j,law,d))
                    assert dot([conj(v) for v in row.values()],[col.get(k,O) for k in row])==((16,0) if i==j else O)


from fractions import Fraction as F
from collections import defaultdict,Counter
from itertools import product
def event(z):
 return any(q in (3,12) or (q,z[(i+1)%len(z)][1]) in ((1,2),(8,4)) for i,(_,q) in enumerate(z))
def calc(m,i,j,k,law):
 d=2*m+2*i;e=4*m+j;f=7*m+k;w=['0']*(18*m)
 for idx,mask in zip((d+f,0,d+f+e,f),'4A58'):w[idx]=mask
 r=l.Ring(''.join(w));q={r.start:l.E};T1=None;hit={};tn=12*m
 for t in range(tn):
  den=16**(t*2)
  assert sum(map(l.norm,q.values()))==den
  p=F(sum(l.norm(v) for z,v in q.items() if event(z)),den)
  if p:hit[t]=str(p)
  if len(q)>1 and T1 is None:T1=t
  if t==tn-1:break
  nq=defaultdict(lambda:l.O)
  for z,x in q.items():
   for y,a in r.edges(z,law,1):
    nq[y]=l.add(nq[y],l.mul(x,a))
  q={z:v for z,v in nq.items() if v!=l.O}
 assert T1==(None if law=='G' else d+1)
 if law=='G':assert list(hit)==[d,d+e+1,d+f+1]
 return hit,T1

def inv(m,i,j,k,law):
 d=2*m+2*i;e=4*m+j;f=7*m+k;w=['0']*(18*m)
 for idx,mask in zip((d+f,0,d+f+e,f),'4A58'):w[idx]=mask
 r=l.Ring(''.join(w));z=r.start
 for t in range(1,12*m):
  opts=list(r.edges(z,law,-1))
  if len(opts)>1:return t
  z=opts[0][0]
def scan(m,law):
 pairs=set();one=set();dates=set();full=set()
 for i,j,k in product(range(m),repeat=3):
  d=2*m+2*i;e=4*m+j;f=7*m+k
  hit,t1=calc(m,i,j,k,law)
  if law!='G':
   tm=inv(m,i,j,k,law);one.add(t1);pairs.add((t1,tm))
   assert tm==18*m-d-e-f+1,(m,i,j,k,law,t1,tm)
   assert hit=={d:'1',d+1:'1/2' if law=='joint' else '1/4',d+e+1:'1/4' if law=='joint' else '1/8',d+f+1:'1/4' if law=='joint' else '1/8'},(law,i,j,k,hit)
   td=min(x for x in hit if x>t1)
   recovered=((t1-2*m-1)//2,td-t1-4*m,7*m+2-t1-tm-(td-t1-4*m))
   assert recovered==(i,j,k)
   dates.add((t1,tm,td))
  full.add(tuple(hit.items()))
 assert len(full)==m**3
 if law!='G':assert (len(one),len(pairs),len(dates))==(m,m*(2*m-1),m**3)
 return [law,m,len(one) if one else '-',len(pairs) if pairs else '-',len(dates) if dates else '-',len(full)]

if __name__=="__main__":
 import multiprocessing as mp
 upto=int(sys.argv[1]) if len(sys.argv)>1 else 5
 assert upto>=1
 check_local()
 print('law m Tplus pair triple D_profiles')
 with mp.Pool(4) as pool:
  for res in pool.starmap(scan,product(range(1,upto+1),['G','joint','plus','minus'])):print(*res)
