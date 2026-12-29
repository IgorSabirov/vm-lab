import json,sympy as s
from pathlib import Path
def cert(rows):
 a=s.Matrix([[s.Rational(z)for z in y[-1]] for y in rows if y[-1]])
 ri=a.T.rref()[1]
 ts=[y[0]for y in rows if y[-1]]
 x=a.extract(ri,list(range(a.cols)))
 d={'rank':len(ri),'times':[ts[i] for i in ri]}
 if x.rows==x.cols:
  d['det']=str(x.det());d['norm']=str(max(sum(map(abs,r))for r in x.inv().tolist()))
 return d
if __name__=='__main__':
 for law in ['joint','minus','plus']:
  z=json.loads(Path('data',law+'_c.json').read_text());a=z['forward'];b=z['backward'];tot=[y for pair in zip(a,b)for y in pair]
  print(law,cert(a),cert(b),cert(tot))
  for h in [19,36,70,75,76,95,111]:
   print(h,cert(a[:h+1])['rank'],cert(b[:h+1])['rank'],cert(tot[:2*h+2])['rank'])
