"""Post hoc: use the shortest recorded H8 witness to guess and bracket a critical delay."""
from relay import *
def bracket():
    branch=np.loadtxt(I/'paths8.csv.gz',delimiter=',',skiprows=1)
    def read(r):return list(csv.DictReader((O/r).open()))
    rows=[r for r in read('sweep_witness.csv') if r['h']=='8' and r['first']=='1710' and r['k']=='3' and r['delay']=='0.002']
    left,right=float(rows[2]['infimum']),float(rows[4]['contact_until'])
    cut=(right-left)/2
    out=[];ph=[]
    for first in (1710,1800):
        a=round(first*.002,3);v=branch[branch[:,3]>a];col=np.sort(v[:,4:].astype(np.int64),axis=1)
        line=np.ascontiguousarray(v[:,0],dtype=np.int32);n=len(line);L=int(line.max())+1
        lefts,rights=np.maximum(a,v[:,2]),np.ascontiguousarray(v[:,3])
        src,dst=G[:3]+512,G[3:]+512
        s=np.zeros(L,np.int32);t=np.zeros_like(s)
        s[line[(lefts==a)&np.isin(col,src).any(1)]]=1
        t[line[(rights==12.494)&np.isin(col,dst).any(1)]]=1
        packed=np.stack([col[:,j]@(2048**np.arange(3)) for j in combinations(range(4),3)],axis=1)
        key=np.ascontiguousarray(np.unique(packed,return_inverse=True)[1].reshape(packed.shape),dtype=np.int32)
        f=ct.CDLL(str(D/'sweep.so')).arrival
        f.argtypes=[ct.c_int]*5+[ct.c_void_p]*7+[ct.c_double]*2+[ct.c_void_p]*3;f.restype=ct.c_int
        cap=12;times=np.zeros((cap+1,L));pv=np.zeros((cap,L),np.int32);num=np.zeros(cap,np.int32)
        for d in [cut-1.e-8,cut+1.e-8]:
            arrays=[line,key,lefts,rights,s,t,np.argsort(lefts).astype(np.int32)]
            result=f(n,L,key.shape[1],int(key.max())+1,cap,*[q.ctypes.data for q in arrays],a,d,times.ctypes.data,pv.ctypes.data,num.ctypes.data)
            out.append(dict(first=first,left=left,right=right,predicted=cut,delay=d,count=result))
            print(out[-1],flush=True)
        if first==1800:continue
        # All 30 phase offsets for the 0.06 grid; always include endpoints.
        seq={j:sorted(set([first,6247]+list(range(first+j,6247,30)))) for j in range(30)}
        for j,slices in seq.items():
            selection={}
            for i in slices:
                x=round(i*.002,3)
                selection[i]=np.flatnonzero((lefts<=x)&((rights>x)|((rights==x)&(i==6247))))
            z,route=solve(slices,selection,line,col,src,dst,key)
            ph.append(dict(first=first,offset=j,**z))
        print('phase',sum(q['changes']==7 for q in ph),flush=True)
    write('aperture',out);write('phase',ph)
if __name__=='__main__':bracket()
