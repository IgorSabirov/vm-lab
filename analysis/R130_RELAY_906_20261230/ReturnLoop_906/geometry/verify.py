"""Exhaust the whole unbounded gap domain; cross-check a representative of each leaf."""
from proof import *
import dense as d,csv,re
from pathlib import Path
union=load('set_union',P,P,P);disjoint=load('set_is_disjoint',c_int,P,P);equal=load('set_is_equal',c_int,P,P)
def sampleD(n,g):return tuple(map(int,re.findall(r'-?\d+',witness(n,g))))
def word(w,v):
 z=[]
 for m,g in w:
    r=sum(k*u for k,u in zip(g,(*v,1)))
    assert r>=0;z.append(format(m,'X')+'0'*r)
 return ''.join(z)
def jumps(z,s):
 if any(a and b for a,b in z):return 1
 out=((1,0),(0,1))if s>0 else((0,2),(2,0))
 if any((i,j)==out for i,j in zip(z,z[1:]+z[:1])):return 1
 m=min((s*(i-j))%len(z)for i,(u,_)in enumerate(z)if u for j,(_,v)in enumerate(z)if v)
 return max(1,m-(1 if s>0 else 2))
def isrot(k,w):return len(k)==len(w)and k in w+w
def checkpath(path,s,v):
 ini=word(path[0],v);w=d.read(ini)
 assert d.poids(w)=='2222';steps=0
 for z in path[1:]:
    for j in range(jumps(w,s)):
       assert d.poids(w)=='2222'
       w=d.G(w,s);steps+=1
    assert isrot(d.show(w),word(z,v)),(d.show(w),word(z,v))
 return steps
def dfs(w,g,s,seen):
 if not balanced(w):yield 'exit',g,seen+[w];return
 if seen and same(w,seen[0],g):yield 'cycle',g,seen+[w];return
 assert len(seen)<32
 for u,h in nexts(w,g,s):yield from dfs(u,h,s,seen+[w])
def run(root):
 stats=[];rows=[]
 for s in [1,-1]:
    for ini in anchors():
       count=Counter();total=None;n=len(ini)
       for verdict,guard,path in dfs(band(ini),(),s,[]):
          reg=make(n,guard)
          if total:
             assert disjoint(total,reg)==1
             total=union(total,reg)
          else:total=reg
          assert total
          v=sampleD(n,guard)
          assert len(v)==n
          steps=checkpath(path,s,v)
          count[verdict]+=1;count['depth']=max(count['depth'],len(path)-1)
          rows.append([s,hx(ini),verdict,len(path)-1,' and '.join(guard),' '.join(map(str,v)),steps,word(path[0],v),word(path[-1],v)])
       full=make(n,());assert equal(total,full)==1;free(total);free(full)
       stats.append([s,hx(ini),count['exit'],count['cycle'],count['depth']])
       print(stats[-1],flush=True)
 for name,head,items in [('branches','sign anchor exits cycles depth',stats),('cells','sign anchor verdict depth guards sample steps first final',rows)]:
   with open(root/(name+'.csv'),'w') as f:
     w=csv.writer(f,lineterminator='\n');w.writerow(head.split());w.writerows(items)
 print('Whole orthants verified, cells',len(rows))
if __name__=='__main__':
 assert __debug__ and len(anchors())==16
 run(Path(sys.argv[1]))
