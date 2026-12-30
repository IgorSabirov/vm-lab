from evaluation import *
def runsummary():
 batches=[];isolated=[]
 for f in sorted(G.glob('blank*')):
  result=np.load(f); z=result['x'][-1]; zz=z[comps(z)[0]];r=analyze(zz)['summary']
  isolated.append(dict(tag=f.stem,n=len(zz),fcc=r['fcc'],hcp=r['hcp'],grains=r['n_distinct_exposed']))
 writeout('blanks',isolated)
 for f in sorted(G.glob('*_*.npz')):
  if f.stem.startswith('blank'):continue
  tag,k=f.stem.rsplit('_',1)
  p,j,x,y,v,h,b=get(tag);rec,_,a,M,c,root,link=source_info(tag)
  d=np.load(f);n=int(d['old']);z=d['x'][-1]
  U,o,e=reg(y,z[:n],a,M,c);A,N,L,H=find(z,n,U,o)
  source=root&set(map(int,rec['new2ids'].split()))
  C=connected(z,A-set(np.where(b==1)[0]),source)
  newN=C&N;deep=C&L
  full=np.flatnonzero(np.r_[b==2,np.ones(len(z)-n,dtype=bool)])
  rr=dict(tag=tag,key=k,source=len(source),keepers=len(A&source),g2g3=len(newN),cluster=biggest(z,newN),deep=len(deep),deepcluster=biggest(z,deep),positive=int(rec['rbreak']<.35 and e<.35 and biggest(z,newN)>=3),sourceID=fields(source),retained=fields(A&source),nodeIDs=fields(C),freshIDs=fields(newN),deepIDs=fields(deep))
  batches.append(rr)
 writeout('G2G3',batches)
def count():
 fragments=list(Path('cases').glob('*-ids.npz'));rows=[]
 for f in sorted(fragments):
  t=f.stem[:-4];p,j,x,y,v,h,b=get(t) if len(np.load(f)['ix']) else [None]*7
  r=np.load(f);a=np.load('data/'+t.split('-')[0]+'.npz');born=a['born'][r['ix']]
  rows.append(dict(tag=t,direction=' '.join(map(str,r['u'])),amplitude=r['amp'],width=r.get('width',.65),offset=r['off'],sign=r['sign'],n=len(born),seed=sum(born==0),g1=sum(born==1),g2=sum(born==2)))
 writeout('all_breaks',rows)
if __name__=='__main__':runsummary();count()
