from wait import *
def trace(w,p):
 z=d.parse(w); out=[]
 for j in range(p):
  x=d.step(z,1)[1];T,E,Y=read(z)
  out.append((canon(geom(z)),''.join(sorted(word(z))),T.bit_count(),E.bit_count(),len(x)-len(z)))
  z=x
 assert anchor(z)==anchor(d.parse(w))
 return primitive(out)
def main():
 old=set(r['physical_pair'] for r in csv.DictReader(open('results/wait.csv')))
 gr=defaultdict(list)
 for r in csv.DictReader(open('raw/audit/periodic.csv')):
  gr[trace(r['word'],int(r['period']))].append((r['word'],int(r['period'])))
 pairs=[sorted(g) for g in gr.values()if len(g)>1]
 print(Counter((len(g),g[0][1])for g in pairs))
 A=set(','.join(x for x,p in g)for g in pairs)
 print('missing',len(old-A),'extra',len(A-old),sorted(A-old)[:5])
 rows=[]
 for g in sorted(pairs):
  (w,p),(v,q)=g
  x,y=d.parse(w),d.parse(v)
  for s in (1,-1):
   Z=x,y;arr=[]
   for n in range(math.lcm(p,q)):
    k=probe(Z,1)
    if k:arr.append((n,*k))
    Z=take(Z,s)
   rows.append([w,v,p,q,int(w+','+v in old),s,len(arr),*(arr[0] if arr else ('',)*4)])
 print('eligible phases',Counter(r[6]for r in rows))
 write('anon','X Y pX pY same_marked wait_sign eligible delay triple first_plus first_minus',rows)
if __name__=='__main__':main()
