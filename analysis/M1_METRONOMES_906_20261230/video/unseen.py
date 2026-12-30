"""A probe outside the original 20. Coefficients come from the twenty alone."""
from rhythm import *
q=np.genfromtxt('input/edge28.csv',delimiter=',',names=True)
def read28(ends,f0,col):
    z28=[]
    times=np.interp(q['frame'],f['frame'],timer)
    for end in ends:
        ix=(times>=end-3)&(times<end)
        u=times[ix]-end+1.5
        if end<102 or end>141 or len(u)<3:
            z28.append(complex(np.nan,np.nan));continue
        h=np.gradient(u)*np.cos(np.pi*u/3)**2
        D=np.column_stack((np.ones_like(u),np.cos(2*np.pi*f0*u),np.sin(2*np.pi*f0*u)))
        co=np.linalg.lstsq(D*np.sqrt(h[:,None]),q[col][ix]*np.sqrt(h),rcond=None)[0]
        z28.append(co[1]-1j*co[2])
    return np.array(z28)
def external():
    res=[];angles=[]
    for stream in ['w','alt']:
        ends,z,b,sh,n,raw,f0=fit(stream,3)
        Z=z.mean(1); M=(z[1:]*z[:-1].conj()).mean(1)
        for name in ['S_extended','S_y259','S_y261','S_original']:
            a28=read28(ends,f0,name); z28=a28.copy(); valid=np.isfinite(a28); z28[valid]=unit(a28[valid])
            dg=arg(z28[1:]*z28[:-1].conj()*M.conj())
            H=z28.conj()-Z.conj()
            C=Z*H*20/19;E=b*H;F0=sh*H
            for k in np.flatnonzero(np.isfinite(z28)):
                angles.append([stream,name,ends[k],arg(z28[k]*Z[k].conj()),abs(a28[k]),dg[k-1] if k>0 and np.isfinite(dg[k-1]) else ''])
            for k,j,truth,p,wt,confidence in predict(ends,z,b,sh):
                if not 105<=ends[k]<=135:continue
                vec=np.array([dg[k-1],C.imag[k],C.real[k],E.imag[k],E.real[k],F0.imag[k],F0.real[k]])
                pred=[wrap(vec@wt[nm]) for nm in MODELS]
                actual=dg[k+1]
                assert np.isfinite(pred).all() and np.isfinite(actual)
                res.append([stream,name,ends[k],ends[k+1],ends[k+2],actual,*pred])
    write('probe28','signal roi decision_s from_end_s to_end_s actual_deg '+' '.join(MODELS),res)
    write('probe28_angles','signal roi end_s phase_deg amplitude previous_deg',angles)
    for stream in ['w','alt']:
        for name in ['S_extended','S_original']:
            print(stream,name,[round(r[3],1) for r in angles if r[0]==stream and r[1]==name])
            A=np.array([r[2:] for r in res if r[0]==stream and r[1]==name])
            for i in [A[:4],A[4:],A]:
                print('MAE',np.mean(abs(wrap(i[:,4:]-i[:,3,None])),axis=0).round(2))
            if stream=='w' and name=='S_extended':print(A[:,[0,3,6,7,8,9]].round(2))
if __name__=='__main__':external()
