from independent import *
import json
def same(y):
    ev0=flight(y,9,False)[1]
    z=y.copy();z[0]=-y[0]
    return np.stack([ev0,flight(z,9,False)[1]])
if __name__=='__main__':
    dest=Path(sys.argv[1]);f=np.load(dest/'run_15.625.npz')
    with ProcessPoolExecutor(6) as pool:t=np.array(list(pool.map(same,f['y'])))
    np.savez_compressed(dest/'adaptive_direct.npz',times=t)
    gaps=[];are_equal=True;ref=f['times']
    for i in range(32):
        for j in range(2):
            def record(data):
                m=data[0,8];times=[u[u<=m+1e-10] for u in data]
                return np.concatenate(times),[np.floor(100*np.interp(x,np.r_[0,times[0]],np.arange(10))+.5).astype(int).tolist() for x in times]
            a,ca=record(t[i,j]);b,cb=record(ref[i,j]);gaps.append(np.max(abs(a-b)));are_equal&=ca==cb
    print('DOP853 from same sections',max(gaps),are_equal)
    (dest/'direct.json').write_text(json.dumps(dict(max_seconds=max(gaps),equal_codes=are_equal,per_launch=gaps)))
