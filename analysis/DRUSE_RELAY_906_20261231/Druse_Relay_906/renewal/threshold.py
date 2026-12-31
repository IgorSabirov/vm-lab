"""Retrospective inspection of the only G1 path recovered by widening the radial tolerance."""
import numpy as np,csv
from scipy.spatial.distance import cdist
from layers import template,save
def main():
 raw=np.load('states.npz');q=np.load('orders.npz')
 rows=[]
 for j in range(3):
  p='half_1m_'+str(j);x=raw[p+'x'];ids=raw[p+'id'];i=np.flatnonzero(ids==11187)[0]
  R=q[p+'wideR'][np.flatnonzero(q[p+'widei']==i)[0]]
  d=cdist(x[i]+template@R,x).min(1)
  e=[np.sort(d[:6])[3],*np.sort(d[6:].reshape(4,3),axis=1)[:,1]]
  rows.append(dict(series='half',tag='1m',j=j,ID=11187,primary=int(i in q[p+'fivei']),full=int(i in q[p+'fulli']),strict_D=int(i in q[p+'D']),central=e[0],B1=e[1],B2=e[2],C1=e[3],C2=e[4],limiting=max(e)))
 save('threshold.csv',rows)
if __name__=='__main__':main()
