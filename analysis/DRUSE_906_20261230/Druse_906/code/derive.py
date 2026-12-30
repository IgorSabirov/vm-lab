from measure import *
def readcsv(fn):return list(csv.DictReader(open(tab/fn)))
def add():
 old={r['tag']:r for r in readcsv('stats.csv')}
 names=[p.stem for p in path.glob('*.npz')if p.stem[0] in 'pd' and '-' not in p.stem]
 for n in sorted(names):
  if n not in old:
   try:old[n]=summarize(n)
   except Exception as ex:print(n,str(ex),flush=True);continue
 keys=list(dict.fromkeys(k for r in old.values()for k in r))
 write('stats.csv',[{k:old[n].get(k,'') for k in keys} for n in sorted(old)])
 print('Total',len(old),flush=True)
def paired():
 stats={r['tag']:r for r in readcsv('stats.csv')}
 comparison=[]
 def bond(r):
  x0,v0,x,v,n=loaded(r);i=comps(x)[0];A=fit(x0[:n],x[:n])
  return scores(x[i[i>=n]]@A.T)[0],scores(x[i[i>=n]]@A.T@R)[0]
 for kind,k,s,r in product(['vac','twin'],range(4),'pm',[0,1]):
  tag=f'd{k}{s}_{kind}_{r}_'
  if not all(tag+m in stats for m in ['rot','raw','shuffle']):continue
  q,_=bond(tag+'raw');m,j=bond(tag+'rot');h,_=bond(tag+'shuffle')
  comparison.append(dict(base=tag+'raw',kind=kind,k=k,sign=s,part=r,S_correct=qsim(q,j),S_unturned=qsim(q,m),S_shuffled=qsim(q,h)))
 if comparison:write('interventions.csv',comparison)
if __name__=='__main__':add();paired()
