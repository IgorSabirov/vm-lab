from evaluation import *
def control(tag):
 p,j,x,y,v,h,bb=get(tag);assert np.all(bb==2)
 rec,_,anchors,M,c,base,link=source_info(tag)
 m=MD(y,v,.004)
 for i in range(25):
  m.run(60);w=m.get('v');chi=np.sqrt(1+.6*(.055/T(w)-1));m.set('v',w.mean(0)+dz(w)*chi)
 z=m.get('x');vv=m.get('v');m.close()
 k=tag.split('-')[0]
 U,o,e=reg(x,z,anchors,F[k+'_U'],F[k+'_o'])
 sx=np.array(list(map(int,rec['new2ids'].split())),dtype=int)
 A,N,D,h=find(z,0,U,o,sel=np.arange(len(z)))
 alive=A&set(sx)
 q=dict(tag=tag,n=len(y),from9new=len(sx),break_rms=rec['rbreak'],rms=e,retained=len(alive),cluster=biggest(z,alive),fcc=sum(h['class_id']==1),hcp=sum(h['class_id']==2),temperature=T(vv))
 np.savez('cold/'+tag+'.npz',x=z,v=vv);return q
if __name__=='__main__':
 Path('cold').mkdir(exist_ok=True)
 # Freeze archive membership before simulation. Compute every eligible case.
 with open('data/cold.csv',newline='') as f:
  archived={r['tag'] for r in csv.DictReader(f)}
 assert len(archived)==59
 out=[]
 for f in sorted(Path('cases').glob('*-ids.npz')):
  t=f.stem[:-4]
  if len(np.load(f)['ix'])<100:continue
  if np.all(get(t)[-1]==2):
   rec=control(t);out.append(rec)
   if rec['retained']>0:print(rec,flush=True)
 original=[r for r in out if r['tag'] in archived]
 extra=[r for r in out if r['tag'] not in archived]
 assert {r['tag'] for r in original}==archived and len(out)==61
 writeout('cold',original)
 writeout('cold_addendum',extra)
 print('Cold controls',len(original),'archived +',len(extra),'additional',extra)
