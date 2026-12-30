"""Extract measurements in fixed, board-aligned ROIs. Run after extract.py and bobs.py."""
import numpy as np
from pathlib import Path
import csv
# Rows counted from the camera. A sign +1 indicates a right-side patch.
# A darker patch implies the upper weight approached the selected side.
roi=np.array([
[11,15,342,-1],[12,181,351,-1],[13,347,362,-1],[14,508,362,-1],[15,676,359,-1],[16,936,352,1],[17,1094,340,1],[18,1255,329,1],
[31,164,251,1],[32,313,258,1],[33,460,265,1],[34,606,265,1],[35,674,263,-1],[36,819,257,-1],[37,960,246,-1],[38,1101,239,-1],
[41,190,214,1],[42,326,220,1],[43,469,225,1],[44,598,224,1],[45,678,222,-1],[46,812,218,-1],[47,951,211,-1],[48,1078,203,-1]])
sel=np.r_[0:8,10:14,16:24]
ids=roi[sel,0]
def detect(g,targets,size):
    out=[]
    for _,X,Y,s in targets:
        v=g[:,(Y-100-size)//2:(Y-100+size)//2,(X-size)//2:(X+size)//2]
        out.append(-s*v.mean((1,2)))
    return np.stack(out,1)
def run(path='.'):
    tr,g,bobs=[np.load(Path(path)/file,mmap_mode='r') for file in ('trace.npy','gray.npy','bobs.npy')]
    ticks=tr[tr[:,1]>500,0]
    assert len(ticks)==223 and ticks[0]==869 and ticks[-1]==3136
    f=tr[:,0]; t=np.interp(f,ticks,np.arange(len(ticks)))
    use=(f>=ticks[0])&(f<ticks[-1])
    main=detect(g,roi,8)
    ss=roi[sel[8:]].copy()
    ss[:,1]+=ss[:,3]*14
    ss[:,2]-=16
    check=np.column_stack((bobs,detect(g,ss,6)))
    header=['frame','clip_s','timer_s','board','case','fixedL','fixedR','board_fit','fixedL_fit','fixedR_fit']
    header+=['w%d'%i for i in roi[:,0]]+['alt%d'%i for i in ids]
    z=np.column_stack((f,f/30,t,tr[:,[5,3,8,11,7,10,13]],main,check))
    np.savetxt('frames.csv',z[use],delimiter=',',fmt='%.9f',header=','.join(header),comments='')
    np.savetxt('ticks.csv',np.c_[np.arange(len(ticks)),ticks],delimiter=',',fmt='%d',header='timer_s,first_frame',comments='')
if __name__=='__main__':run()
