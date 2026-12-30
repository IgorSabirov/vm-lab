"""No tags, no handedness. Swap the two nonzero primary colours of an isolated port."""
from active import *
def impulse(z):
 out=z[:];mark=[]
 for i,(m,a,b) in enumerate(z):
  if not z[i-1][0] and not z[(i+1)%len(z)][0] and m in (1,2,4,8):
   mark.append(i)
   out[i]=({1:4,4:1,2:8,8:2}[m],a,b)
 return out,mark
def test(X,Y,op):
 (x,a),(y,b)=map(op,(X,Y))
 assert op(x)[0]==X and op(y)[0]==Y
 if len(a)!=1 or len(b)!=1:return ('',)*6
 same=int(rot(word(X),a[0]-1)[:3]==rot(word(Y),b[0]-1)[:3]) if op==impulse else int(rot(word(X),a[0])[:3]==rot(word(Y),b[0])[:3])
 ans=[same,word(x),word(y)]
 for s in (1,-1):
  l,r=x,y
  for h in range(1,65):
   l,r=[d.step(z,s)[1] for z in (l,r)]
   if len(l)!=len(r):break
  ans.append(h if len(l)!=len(r)else 0)
 return (*ans, int(any(ans[3:])))
def main():
 rows=[];histo=Counter()
 for r in csv.DictReader(open('results/strict.csv')):
  x,y=[parse(r[k],int(r['b'+k]))for k in 'XY']
  assert canon(geom(x))==canon(geom(y))
  for name,op in [('port',impulse),('swap',inj)]:
   a=test(x,y,op)
   key=','.join(sorted((canon(word(x)),canon(word(y)))))
   rows.append([r['group_id'],word(x),word(y),key,name,*a]);histo[(name,a[0],a[3],a[4])]+=1
 write('response','group_id X Y physical_pair probe same_triple u v first_plus first_minus separated',rows)
 print('physical pairs',len(set(r[3]for r in rows)))
 for k in sorted(histo,key=str):print(k,histo[k])
if __name__=='__main__':main()
