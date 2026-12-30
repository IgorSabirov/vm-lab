"""Trace the response without using labels for the update itself."""
from shift import *
def main():
 X,U=make('001110');Y,V=make('101100')
 rows=[]
 for j in range(9):
  for name,z in zip(('X','DX','Y','DY'),(X,U,Y,V)):
   symbols=[]
   for k in [4,5,6,1]:
    w,=[(i,'%X'%m)for i,(m,a,b)in enumerate(z) if (a==k if k!=1 else b==1)]
    symbols.append('%d.%s'%w)
   hits=clocks(z,1)[2];event=[(m,a)for m,a,b in hits if b==1]
   if name in ('DX','DY'):
    assert event==({0:[(12,4)],2:[(3,5)]if name=='DX'else [],3:[(-12,6)],4:[(-3,6)],5:[(-12,7)],6:[(-3,7)]}.get(j,[]))
   rows.append([j,name,len(z),*symbols,' '.join(('%+d@A%d'%(m,a))for m,a in event)or '-',len(hits)])
  X,U,Y,V=[move(z,1)for z in (X,U,Y,V)]
 table('path','t state n A4 A5 A6 B1 I_at_B1 I_count',rows)
if __name__=='__main__':main()
