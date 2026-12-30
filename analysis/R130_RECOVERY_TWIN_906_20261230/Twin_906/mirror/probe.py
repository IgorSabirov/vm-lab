"""Additional direct J probes for arbitrary words with two nonempty streams."""
import sys,csv
from check import J,step_J,d,obs,aligned,word
def go(z,s,h):
 u=d.parse(z)
 assert any(a!=None for m,a,b in u)and any(b!=None for m,a,b in u)
 v=J(u)
 for i in range(h):
  x,u=d.step(u,s);y,v=step_J(v,s)
  assert aligned(J(x))==aligned(y)and aligned(J(u))==aligned(v)
  q,r,a,b,e=obs(x,s)
  Q,R,A,B,E=obs(y,s)
  assert (Q,R,A,B,E)==(r,q,b,a,{(j,k)for k,j in e})
  yield (q,r,Q,R)
def run(words,h):
 out=csv.writer(sys.stdout,lineterminator='\n')
 out.writerow(('word','Jword','sign','steps','q13','q31','Jq13','Jq31','first13_vs_first_word','first31_vs_first_word'))
 for s in (1,-1):
  ref=None
  for w in words:
   rows=list(go(w,s,h))
   if ref is None:ref=rows
   first=[next((j if s>0 else -1-j for j in range(h) if rows[j][k]!=ref[j][k]),'')for k in (0,1)]
   out.writerow([w,word(J(d.parse(w))),s,h,*map(sum,zip(*rows)),*first])
if __name__=='__main__':run(sys.argv[2:],int(sys.argv[1]))
