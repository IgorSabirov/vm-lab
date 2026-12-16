"""Зеркало 666. Python 3. Запуск без зависимостей проверяет числа.
python3 Mirror666.py --plot строит диаграмму (Matplotlib).
"""
import sys
from itertools import product
from pathlib import Path

def k(s): return s.translate(str.maketrans('01','10'))
def D(s): return ''.join(str(int(a!=b)) for a,b in zip(s,s[1:]))
def mirror(s): return k(s[::-1])
def restore(d,b):
    x=str(b)
    for v in d: x+=str(int(x[-1])^int(v))
    return x

w=format(666,'b')
d=D(w)
ev=[i for i,c in enumerate(d,1) if c=='1']
gaps=[b-a for a,b in zip(ev,ev[1:])]
assert w=='1010011010' and w==mirror(w)
half=w[:5]+k(w[5:])
assert half=='1010000101' and half==half[::-1] and int(half,2)==645
assert D(half)=='111000111' and [i for i,(a,b) in enumerate(zip(D(half),d),1) if a!=b]==[5]
assert d=='111010111' and d[::-1]==d and ev==[1,2,3,5,7,8,9] and gaps==[1,1,2,2,1,1]
assert 666==(6+6+6)*(18+1+18)==sum(range(1,37))
for n in range(1,11):
    for v in product('01',repeat=n):
        s=''.join(v)
        for switch in ('0','1'):
            rhs=s[::-1] if switch=='0' else mirror(s)
            assert D(s+rhs)==D(s)+switch+D(s)[::-1]
        assert D(s)==D(k(s)) and D(s[::-1])==D(s)[::-1]
        assert {restore(D(s),i) for i in (0,1)}=={s,k(s)}
        assert (D(s)==D(s)[::-1]) == (s==s[::-1] or s==mirror(s))
words=[format(i,'010b') for i in range(1024)]
assert [int(x,2) for x in words if D(x)==d]==[357,666]
a=[x for x in words if x[0]=='1' and x==mirror(x)]
b=[int(x,2) for x in a if D(x).count('1')==7]
c=[i for i in range(111,1000,111) if mirror(format(i,'b'))==format(i,'b')]
assert len(a)==16 and b==[598,666,722,852] and c==[666]
print(w,d,ev,gaps)
print('10-bit preimages:',restore(d,0),restore(d,1))
print('10 significant bits, mirror, seven transitions:',b)
print('Three identical nonzero decimal digits and binary reverse-complement symmetry:',c)
print('All 2046 words of lengths 1..10 passed.')
if '--plot' not in sys.argv: sys.exit(0)
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle,FancyBboxPatch,Rectangle
mpl.rcParams.update({'font.family':'DejaVu Sans'})
paper='#f8f8f4';ink='#122a41';gray='#485f72';teal='#006b67';blue='#225c99';red='#b33a1b';line='#c6d1d6'
fig=plt.figure(figsize=(9,10.7),facecolor=paper)
ax=fig.add_axes([0,0,1,1]);ax.set(xlim=(0,900),ylim=(1070,0));ax.axis('off')
def tx(x,y,s,sz=13,co=ink,b=False,center=False,mono=False):
    ax.text(x,y,s,ha='center' if center else 'left',va='center',size=sz,color=co,weight='bold' if b else 'normal',family='DejaVu Sans Mono' if mono else 'DejaVu Sans')
def link(x,y,u,v,co=line,width=1.1,sty='-'):
    ax.plot([x,u],[y,v],color=co,lw=width,ls=sty,zorder=0)
def dot(x,y,r,c): ax.add_patch(Circle((x,y),r,facecolor=c,edgecolor='none'))
def col(x):return teal if x<450 else (red if x==450 else blue)
def rule(y):link(42,y,858,y)
tx(44,45,'666   /   ЗЕРКАЛЬНОЕ ЧТЕНИЕ',13,teal,True)
tx(42,98,'Семь смен в десяти битах',27,ink,True)
tx(44,148,'Справа налево каждый бит меняется на противоположный.',14,gray)
rule(181)
tx(44,219,'01    Двоичная запись',15,ink,True)
tx(610,219,'10100  |  11010',15,gray,True,False,True)
link(450,248,450,418,'#d98e76',1.3,'--')
for i,ch in enumerate(w):
    x=90+i*80
    ax.add_patch(FancyBboxPatch((x-29,261),58,59,boxstyle='round,pad=0,rounding_size=8',facecolor=col(x),edgecolor='none'))
    tx(x,291,ch,21,'white',True,True,True)
    if i<9:
        link(x,322,x+40,363);link(x+80,322,x+40,363)
for i,ch in enumerate(d):
    x=130+i*80
    dot(x,384,21,col(x) if ch=='1' else '#dce3e6')
    tx(x,384,ch,15,'white' if ch=='1' else gray,True,True,True)
tx(210,445,'3 смены',14,teal,True,True)
tx(450,445,'1',16,red,True,True)
tx(690,445,'3 смены',14,blue,True,True)
tx(450,498,'Под каждой парой стоит 1 при смене бита и 0 при повторе.',13,gray,False,True)
rule(532)
tx(44,575,'02    События и промежутки',15,ink,True)
tx(44,615,'Число в круге — позиция смены. В квадрате — шаг до следующей.',12.5,gray)
link(78,690,822,690,gray,1.5)
for i,j in enumerate(ev):
    x=78+i*124;dot(x,690,23,col(x));tx(x,690,str(j),15,'white',True,True)
    if i<len(gaps):
        u=x+62
        ax.add_patch(Rectangle((u-16,674),32,32,fc=paper,ec=col(u),lw=1.6))
        tx(u,690,str(gaps[i]),13,col(u),True,True)
for l,r,s,c in [(55,412,'3 события + 3 промежутка',teal),(488,845,'3 промежутка + 3 события',blue)]:
    link(l,736,r,736,c,1.6);tx((l+r)/2,766,s,12,c,True,True)
tx(450,767,'1',16,red,True,True)
tx(450,821,'6 + 1 + 6 = 13',19,ink,True,True)
rule(861)
tx(44,902,'03    Что теряется при чтении смен',15,ink,True)
tx(44,949,'1010011010',15,teal,True,False,True)
tx(230,949,'и',13,gray)
tx(260,949,'0101100101',15,blue,True,False,True)
tx(448,949,'дают одинаковые',13,gray)
tx(663,949,d,15,ink,True,False,True)
tx(44,1007,'Первый бит однозначно восстанавливает всю запись по ряду смен.',13,ink)
fig.savefig(Path(__file__).with_suffix('.png'),dpi=160,facecolor=paper)
