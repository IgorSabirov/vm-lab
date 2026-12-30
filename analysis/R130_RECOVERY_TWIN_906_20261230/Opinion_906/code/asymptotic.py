from wait import *
def main():
 P=set()
 for r in csv.DictReader(open('results/anon.csv')):
  x,y=d.parse(r['X']),d.parse(r['Y'])
  for _ in range(int(r['delay'])):x,y=take((x,y),int(r['wait_sign']))
  a,b=[canon(word(shift(z,1)[0])) for z in (x,y)]
  P.add(tuple(sorted((a,b))))
 print(len(P),flush=True)
 R=sorted(set(w for p in P for w in p))
 sys.path.insert(0,'raw/discovery')
 import discover as dd
 dd.run([('isolated','G',w,s) for w in R for s in (1,-1)],'results/full_affine.csv',limit=131072)
 D={(r['word'],int(r['sign'])):r for r in csv.DictReader(open('results/full_affine.csv'))}
 rows=[];M=Counter()
 for x,y in sorted(P):
  for s in (1,-1):
   a,b=[D[w,s]for w in [x,y]]
   rows.append([x,y,s,*[a[j]for j in ['mode','value']],*[b[j]for j in ['mode','value']]])
   M[(a['mode'],b['mode'],a['value']==b['value'])]+=1
 print(M)
 write('tail','hitX hitY sign modeX valueX modeY valueY',rows)
if __name__=='__main__':main()
