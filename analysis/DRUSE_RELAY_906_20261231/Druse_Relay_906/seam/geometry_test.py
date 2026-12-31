"""Calibration only. Ideal crystals never initialize the research trajectories."""
import numpy as np
from relay import motifs
from g5 import predict
def crystal(mode):
    B=np.array([[1,0,0],[.5,np.sqrt(.75),0.]])
    points=[]
    for j in range(-4,5):
        phase={'FCC':j%3,'HCP':abs(j)%2,'twin':abs(j)%3}[mode]
        for i in range(-4,5):
            for k in range(-4,5):
                points.append(1.1*((np.array([i,k])+phase/3)@B+np.array([0.,0.,j*np.sqrt(2/3)])))
    return np.array(points)
for mode in ['FCC','HCP','twin']:
    x=crystal(mode)
    K,N,U=motifs(x)
    print(mode,len(K),len(set(K[:,0])))
    if mode!='twin':
        assert len(K)==0
        continue
    assert len(K)>0 and (x[K[:,0],2]==0).all()
    c=np.argmin(np.linalg.norm(x,axis=1));q=K[:,0]==c
    assert q.any()
    for sign in [1,-1]:
        y=sign*x;k,n,u=motifs(y)
        assert np.array_equal(K,k)
        r=predict(K[q],N[q],U[q],x,k,n,u,y,np.eye(3),np.zeros(3))
        assert len(r[sign])==len(k) and len(r[-sign])==0
        print('sign',sign,len(r[1]),len(r[-1]))
    shifted=x+[0.,0.,1.1*np.sqrt(2/3)]
    r=predict(K[q],N[q],U[q],x,K,N,U,shifted,np.eye(3),np.zeros(3))
    assert not (r[1] or r[-1])
