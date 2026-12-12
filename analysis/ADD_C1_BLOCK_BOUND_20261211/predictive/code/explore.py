from common import *
lib=init()
def sort(x):
    x=x.copy()
    for a in [slice(1,4),slice(4,7)]:x[:,a]=np.sort(x[:,a])
    return x
def df(x,h=.00025,cap=.0008,n=8,k=7):
    pts=x[:,None,:]+h*np.vstack((np.eye(7),-np.eye(7)))
    r=integrate(pts.reshape(-1,7),cap,lib,n).reshape(len(x),14,n,2)
    return read((r[:,:7]-r[:,7:])/(2*h),k).transpose(0,2,1)
if __name__=='__main__':
    x=sort(np.load(src/'old_A_test_250.npz')['x'][:24])
    D=df(x)
    signs=np.linalg.slogdet(D)[0]
    v=np.linalg.svd(D,compute_uv=False)[:,-1]
    write('orient.csv','i sign smin x0 x1 x2 x3 x4 x5 x6',([i,int(s),q,*a] for i,(s,q,a) in enumerate(zip(signs,v,x))))
    print(signs)
    np.savez_compressed(out/'orientation.npz',x=x,D=D)
