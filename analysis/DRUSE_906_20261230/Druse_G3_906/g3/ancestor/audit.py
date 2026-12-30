"""Continuity of V0- B on available saved frames of Druse_906, not an MD run.
Usage from this directory: python audit.py. For full external data use python audit.py /path/to/Druse_906."""
import sys
from pathlib import Path
ROOT=Path(sys.argv[1]) if len(sys.argv)>1 else (Path('..') if Path('../code').exists()else Path('../../du'))
sys.path.insert(0,str(ROOT/'code'))
from seam import *
import grains
D=ROOT/'data'
if len(sys.argv)>1:
 p0=np.load(D/'states/p0m_vac.npz')
 pm=np.load(D/'states/p0m_vac-ids.npz')
 raw=np.load(D/'states/d0m_vac_1_raw.npz')
else:
 pm=np.load('inputs.npz')
 p0={'x':pm['px'],'old':pm['old']}
 raw={'x':pm['raw_x']}
parent=pm['pid'][pm['i1']]
m=len(parent);gr=int(p0['old'])
def reg(src,tgt):
 R=fit(src,tgt);t=tgt.mean(0)-src.mean(0)@R
 return R,t,np.sqrt(np.mean(np.sum((src@R+t-tgt)**2,axis=1)))
A,c,_=reg(p0['x'][0,:gr],p0['x'][-1,:gr])
pre=p0['x'][-1,parent]; f=raw['x'][0,:m]
B,d,rms=reg(pre,f)
C=A@B;offset=c@B+d
v=np.ones(3)/np.sqrt(3)
M=2*np.outer(v,v)-np.eye(3)
F=(f-offset)@C.T
first=section(f,0,np.arange(m),C,offset,np.eye(3))[0]
h0=np.array(list(map(int,first['new_ids'].split())))
N=np.arange(m)
near=cKDTree(f[h0]).query(f)[0]<1.35
az=analyze(F,min_size=8)
sid=np.flatnonzero(near)
branches={'raw':'states/d0m_vac_1_raw','rot':'states/d0m_vac_1_rot','half':'half/d0m_vac_1_raw','newbath':'newbath/d0m_vac_1_raw','shuffle':'states/d0m_vac_1_shuffle'}
def load(b):
 if len(sys.argv)>1:return np.load(D/(branches[b]+'.npz'))
 return {'x':pm[b+'_x'],'j':pm[b+'_j']}
def localframe():
 axisan=np.array(az['orientation'][near & (az['class_id']==1)])
 aa,ua=grains._match(axisan.transpose(0,2,1))
 bb,ub=grains._match(axisan.transpose(0,2,1)@M)
 # lab frames axisan. Need F alignment to I for positive, to M for negative.
 al=np.where((aa<bb)[:,None,None],axisan@ua,axisan@ub@M)
 D=grains._polar(al.mean(0)); orig=f[h0].mean(0)
 return D.T@C,orig
def ids(a):
 return np.array(list(map(int,a['new_ids'].split())),int)
def mothercomponent(Y,allids):
 groups=[allids[ix] for ix in comps(Y[allids],1.35)]
 return max(groups,key=lambda g:len(np.intersect1d(g,h0)),default=np.empty(0,int))
def export():
 frames={'first_centers':h0,'shell56':sid,'parent':parent}
 U0,o0=localframe()
 frames.update(first_U=U0,first_o=o0)
 for b in branches:
  z=load(b);Y=z['x'][-1];sel=comps(Y)[0]
  a,t,r=reg(f[sid],Y[sid]);U=U0@a;o=o0@a+t
  allids=ids(section(Y,0,sel,U,o,np.eye(3))[0]);newids=ids(section(Y,m,sel,U,o,np.eye(3))[0])
  L=mothercomponent(Y,allids);add=np.intersect1d(L,newids)
  frames.update({b+'_U':U,b+'_o':o,b+'_centers':L,b+'_fresh':add,b+'_allfresh':newids})
  print(b, len(L),add)
 np.savez('frames.npz',**frames)
if __name__=='__main__':export()
