from prep import *
def rigid(x,y):
 R=fit(x,y);t=y.mean(0)-x.mean(0)@R
 return R,t,np.sqrt(np.mean(((x@R+t-y)**2).sum(1)))
def get(tag):
 p=np.load('data/'+tag.split('-')[0]+'.npz');u=np.load('cases/'+tag+'-ids.npz');b=np.load('cases/'+tag+'.npz')
 j=u['ix'];x=p['x'][j];y=dz(b['x'][-1,j]);v=dz(b['v'][-1,j]);h=p['hits'][j];bb=p['born'][j]
 return p,j,x,y,v,h,bb
def scan(tag):
 p,j,x,y,v,h,bb=get(tag)
 if len(x)<40:return
 anchors=cKDTree(x[h]).query(x)[0]<1.4 if h.any()else np.ones(len(x),bool)
 R,t,e=rigid(x[anchors],y[anchors])
 a=section(y,0,np.arange(len(y)),p['M']@R,p['C']@R+t,np.eye(3))[0]
 ids=np.array(list(map(int,a['new_ids'].split())),int)
 print(tag,len(y),sum(bb==0),sum(bb==1),sum(h),anchors.sum(),round(e,3),a['sided'],a['cluster'],h[ids].sum(),round(T(v),3),flush=True)
if __name__=='__main__':
 for z in sorted(Path('cases').glob('*-ids.npz')):scan(z.stem[:-4])
