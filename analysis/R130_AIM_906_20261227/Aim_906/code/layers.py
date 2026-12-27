"""First coincidences of individual layers by direct scanning. Uses exact full-state cycles."""
import csv,sys
from pathlib import Path
def compute(inp,out):
 b=list(csv.DictReader(open(inp/'branches.csv')))
 assert len(b)==16
 with open(out/'layers.csv','w') as f:
  w=csv.writer(f);w.writerow(['layer','profile','first'])
  for a in [0,1]:
   for pat in ['1010','0101','0110','1001']:
    q=[bytes(((int(c)>>a)&1)==int(pat[(int(t['u'])-1)*2+int(t['v'])-1]) for c in t['colors_at_0_through_period_minus_1']) for t in b]
    q.sort(key=lambda w:sum(w)/len(w))
    t=next(t for t in range(1,3000000) if all(row[t%len(row)]for row in q))
    w.writerow(['px'[a],pat,t])
if __name__=='__main__':compute(Path(sys.argv[1]),Path(sys.argv[2]))
