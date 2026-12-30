from evaluation import *
import json,base64
def read(t):
 return list(csv.DictReader(open(t+'.csv')))
def parse(v):return list(map(int,v.split()))
def num(f,n=3):return f'{float(f):.{n}f}'.replace('.',',')
def save(z,born,marks,trace=(),focus=-1,sel=None):
 if sel is None:sel=np.arange(len(z))
 x=dz(z[sel]);A=np.zeros((len(sel),8),dtype='u1')
 A[:,:6]=np.ascontiguousarray(np.rint(x*500),dtype='<i2').view('u1').reshape(-1,6)
 A[:,6]=np.asarray(born)[sel]
 for i,ids in enumerate(marks):A[np.isin(sel,list(ids)),7]=i+1
 m={int(i):j for j,i in enumerate(sel)}
 path=[m[int(i)]for i in trace]
 return dict(n=len(x),b=np.bincount(A[:,6],minlength=4).tolist(),m=np.bincount(A[:,7],minlength=5).tolist(),rad=round(float(np.linalg.norm(x,axis=1).max()),3),data=base64.b64encode(A.tobytes()).decode(),path=path,focus=m.get(focus,-1))
def main():
 chips={r['tag']:r for r in read('data/chips')}
 trials={(r['tag'],r['key']):r for r in read('data/trials')}
 pure={(r['tag'],r['key']):r for r in read('data/G2G3')}
 paths=read('data/paths')
 f=np.load(D/'states/d0m_vac_1_raw.npz');p=np.load('data/raw.npz')
 old=F['parent'];first=F['first_centers'];N=len(old)
 common=[]
 common.append(save(f['x'][0,:N],(old>=222).astype(int),[first]))
 B=np.full(len(f['x'][-1]),2);B[:N]=old>=222
 common.append(save(f['x'][-1],B,[F['raw_centers'],first,F['raw_fresh']],parse(paths[0]['path']),1193,p['sel']))
 tree={}
 for s in 'pm':
  tag='raw-042-010-'+s
  _,j,_,y,_,_,b=get(tag)
  chip=chips[tag];rr=pure[tag,'2'];k=int(paths[1 if s=='p'else 2]['atom'])
  H=parse(chip['baseids']);tr=parse(rr['sourceID'])
  split=save(np.load('cases/'+tag+'.npz')['x'][-1],p['born'],[j,j[tr]],focus=j[k])
  seed=save(y,b,[H,tr],focus=k)
  q=np.load(G/f'{tag}_2.npz');z=q['x'][-1];B3=np.full(len(z),3);B3[:len(y)]=b
  dst=save(z,B3,[parse(rr['nodeIDs']),tr,parse(rr['freshIDs']),parse(rr['deepIDs'])],parse(paths[1 if s=='p'else 2]['path']),k,comps(z)[0])
  tree[s]=[split,seed,dst]
 fs=np.load('ancestor/fine_x.npz');fi=np.load('ancestor/fine_ids.npz')
 t='raw-042-010-m';_,_,_,y,_,_,b=get(t)
 changes=[]
 for z,j in zip(fs['x'],fs['j']):
  if not (j%25==0 or 57<=j<=90):continue
  S=fi[str(j)+'_V'];o=fi[str(j)+'_w']
  v=np.ones(3)/np.sqrt(3);a=np.array([1.,-1.,0.])/np.sqrt(2);axis=np.column_stack([a,v,np.cross(a,v)])
  x=(z-o)@S.T@axis;center=x[fi['root']].mean(0);x-=center
  sel=np.flatnonzero(np.linalg.norm(x,axis=1)<7.2);B3=np.full(len(z),3);B3[:len(y)]=b
  g=save(x,B3,[fi['root'],fi[str(j)+'_orig'],fi[str(j)+'_next']],sel=sel)
  g['j']=int(j);g['old']=len(fi[str(j)+'_orig']);g['move']=len(fi[str(j)+'_next']);g['fcc']=len(fi[str(j)+'_fcc'])
  changes.append(g)
 def rows(keys):
  s=''
  for k in keys:
   s+='<tr><td>'+str(k)+'</td>'
   for sign in 'pm':
    t=trials['raw-042-010-'+sign,str(k)]
    s+='<td>'+t['linkcluster']+' / '+t['deepcluster']+(' *' if t['registered']=='0'else '')+'</td><td>'+num(t['second'])+'</td>'
   s+='</tr>'
  return s
 def totals(keys):
  q=[r for (tag,k),r in trials.items()if tag.startswith('raw-042-010-')and k in keys]
  return (sum(int(r['positive'])for r in q),len(q),sum(1-int(r['registered'])for r in q),sum(int(r['positive'])and int(r['deepcluster'])>=3 for r in q))
 a=totals(list('0123'));bb=totals(['10','11','12','13'])
 v=''
 for key,name in [('','Базовый режим'),('half','Половинный шаг'),('weak','Ослаблен теплоотвод'),('warm','Более тёплый финал'),('mix','Перемешаны скорости')]:
  i,n,na,strict=totals([key+'0',key+'2'])
  v+=f'<tr><td>{name}</td><td>{i} / {n}</td><td>{strict} / {n}</td><td>{na}</td></tr>'
 rg=''
 for s in 'pm':
  r=trials['raw-042-010-'+s,'2'];tim=read('data/time_raw-042-010-'+s+'_2')
  assert len(tim)==317
  gg=[i for i in tim if i['stage']=='growth']
  rg+='<tr><td>'+('+'if s=='p'else '−')+'</td>'+''.join('<td>'+v+'</td>'for v in [r['body'],r['linkcluster'],r['deepcluster'],num(r['second']),num(r['RMSfull']),num(float(max(float(t['time'])for t in gg if int(t['cluster'])<3))+.24,2)])+'</tr>'
 rv=''
 for key,folder in [('0','rev/packet'),('2','rev/packet2')]:
  r=json.load(open(folder+'/summary.json'))
  q=read(folder+'/thresholds');err=[num(x['t_first_over'],2)for x in q if x['stage']=='growth' and x['threshold']=='0.1']
  rv+='<tr><td>'+key+'</td>'+''.join('<td>'+str(n)+'</td>'for n in [*err,r['fracture']['checks']+r['growth']['checks'],f"{r['nonzero']:,}".replace(',',' ')])+'</tr>'
 vals={'JSON':json.dumps(dict(common=common,tree=tree,changes=changes),separators=(',',':')),'FIRST':rows(range(4)),'EXTRA':rows(range(10,14)),'SENS':v,'COUNTS':rg,'RETURN':rv,'PRIMARY':f'{a[0]} из {a[1]}','ADD':f'{bb[0]} из {bb[1]}','DEEP':str(a[3]),'COLD':str(len(read('data/cold'))),'TOTAL':str(len(read('data/all_breaks'))),'GROW':str(len(trials)),'PTH':str(paths[0]['path']).replace(' ',' → '),'PTH3':str(paths[1]['path']).replace(' ',' → ')}
 html=Path('page.in').read_text()
 for k,w in vals.items():html=html.replace('@'+k+'@',w)
 Path('Druse_G3_906.html').write_text(html)
if __name__=='__main__':main()
