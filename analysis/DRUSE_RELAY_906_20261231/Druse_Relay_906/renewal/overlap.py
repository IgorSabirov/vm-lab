"""Shared support at each lateral move on the four selected component chains."""
import csv
from layers import save
def key(row):return tuple(row[k] for k in ['s','tag','g','k','j','center'])
def sets(row):
 ids=list(map(int,row['sites'].split()))
 return [{int(row['center']),*ids[:6]},set(ids[6:9]),set(ids[9:12]),set(ids[12:15]),set(ids[15:18])]
def main():
 sites={key(row):sets(row) for row in csv.DictReader(open('intact_sites.csv'))}
 paths=list(csv.DictReader(open('minimal_relay.csv')));out=[]
 for a,b in zip(paths,paths[1:]):
  if key(a)[:4]!=key(b)[:4]:continue
  A=sites[key(a)];B=sites[key(b)];x=set.union(*A);y=set.union(*B)
  if a['j']!=b['j']:
   assert a['center']==b['center'] and x==y;continue
  counts=[len(t&y) for t in A]
  assert counts==[4,1,1,1,1] and len(x&y)==8
  out.append(dict(s=a['s'],tag=a['tag'],g=a['g'],k=a['k'],j=a['j'],src=a['center'],dst=b['center'],before_old=a['inherited'],after_old=b['inherited'],common=len(x&y),layers=' '.join(map(str,counts)),shared=' '.join(map(str,sorted(x&y)))))
 save('overlap.csv',out)
if __name__=='__main__':main()
