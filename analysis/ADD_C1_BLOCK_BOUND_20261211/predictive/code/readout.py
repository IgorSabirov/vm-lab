from common import *
d=np.load(out/'extended.npz')
points=d['points']
data=d['period_speed']
rows=[]
for i in range(5):
    k=6 if i<4 else 7
    y=data[:,2*i:2*i+2]
    z=read(y[:,:,:8,:]-m['mean'][:16].reshape(8,2),k)*1e12
    rounded=np.rint(z).astype(np.int64)
    cnt=(rounded[:,0]!=rounded[:,1]).sum(axis=1)
    if i==4:assert np.all(rounded==rounded[0,0])
    for t,h in enumerate([800,400,200]):
        for j in [0,1]:
            for c0 in range(k):
                rows.append([i,k,h,j,c0,z[t,j,c0],rounded[t,j,c0],cnt[t]])
write('digits.csv','case k maxstep_us side component Z_ps rounded_ps different_coordinates',rows)
write('preparations.csv','case side center A1 A2 A3 B1 B2 B3',[[i//2,i%2,*p] for i,p in enumerate(points)])
write('periods.csv','case tick plus_s minus_s diff_ns',[[i,j+1,a,b,1e9*(a-b)] for i in range(5) for j,(a,b) in enumerate(zip(data[-1,2*i,:,0],data[-1,2*i+1,:,0]))])
