from audit import *
def neighbors(y):
 d,j=cKDTree(y).query(y[h0],13)
 return j[:,1:],d[:,1:]
def localshape(Y):
 refs,_=neighbors(f)
 local=np.array([np.r_[i,q] for i,q in zip(h0,refs)])
 return np.array([reg(f[ix],Y[ix])[2] for ix in local])
def collect():
 U0,o0=localframe();fp,_=neighbors(f)
 rows=[];dom=[];summary=[]
 for b in branches:
  z=load(b)
  for j,Y in zip(z['j'],z['x']):
   sel=comps(Y)[0]
   a,t,r=reg(f[sid],Y[sid]);U=U0@a;o=o0@a+t
   both=section(Y,0,sel,U,o,np.eye(3));fresh=section(Y,m,sel,U,o,np.eye(3))
   allids=ids(both[0]);newids=ids(fresh[0]);L=mothercomponent(Y,allids)
   net=analyze((Y-o)@U.T,min_size=8)
   fp2,dist2=neighbors(Y)
   n0=np.array([len(np.intersect1d(a,b)) for a,b in zip(fp,fp2)])
   resid=localshape(Y)
   row=dict(branch=b,time=round(.24*j,3),rms56=r,rms9=reg(f[h0],Y[h0])[2],
            same_shells=sum(n0==12),same_edges=sum(n0),shellrms_max=max(resid),
            HCP9=sum(net['class_id'][h0]==2),sided9=len(np.intersect1d(h0,allids)),
            anchors_in_component=len(np.intersect1d(h0,L)),component=len(L),
            sided_new=len(newids),new_linked=len(np.intersect1d(newids,L)),cluster_new=fresh[0]['cluster'],allShell=fresh[0]['allShell'],
            narrow_new=fresh[0]['band035'],control1=fresh[1]['sided'],control2=fresh[2]['sided'],control3=fresh[3]['sided'],
            linked_ids=' '.join(map(str,np.intersect1d(newids,L))))
   rows.append(row)
   if j==z['j'][-1]:
    for name,ii in [('adj56',sid),('first9',h0),('all_old',N)]+[('FCC%d'%k,np.flatnonzero(az['grain_id']==k)) for k in [1,2,3]]:
     a,t,r=reg(f[ii],Y[ii]);U=U0@a;o=o0@a+t
     both=section(Y,0,sel,U,o,np.eye(3));fresh=section(Y,m,sel,U,o,np.eye(3))
     allids=ids(both[0]);newids=ids(fresh[0]);L=mothercomponent(Y,allids)
     dom.append(dict(branch=b,source=name,N=len(ii),first_contacts=sum(near[ii]),rms=r,sided9=len(np.intersect1d(h0,allids)),component=len(L),
                     new=len(newids),cluster=fresh[0]['cluster'],new_linked=len(np.intersect1d(newids,L)),at035=fresh[0]['band035'],allShell=fresh[0]['allShell']))
 for p,l in [('g2_history.csv',rows),('g2_domains.csv',dom)]:
  with open(p,'w')as handle:
   q=csv.DictWriter(handle,fieldnames=list(l[0]));q.writeheader();q.writerows(l)
if __name__=='__main__':collect()
