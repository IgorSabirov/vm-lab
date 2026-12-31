from certify import *
def refine(tag,j,dt):
    rr,D=one(tag,0,j,dt)
    for r in rr:
        y=D['stage'+str(r['g'])][r['frame']]
        s=assess(tag,j,r['g'],y)
        r.update(s)
    return rr,{f'{tag}_{j}_{dt}_{key}':v[[0,-1]] for key,v in D.items()}
if __name__=='__main__':
    rs=[];ts={}
    from concurrent.futures import ProcessPoolExecutor
    from itertools import product
    with ProcessPoolExecutor(2) as p:
        for r,d in p.map(refine,*zip(*product(ROOTS,[0,3,1,2],[.002,.001]))):
            rs.extend(r);ts.update(d)
            print(r[0]['tag'],r[0]['j'],r[0]['dt'],len(rs),flush=True)
            write('refined',rs)
            if len(rs)%96==0:np.savez_compressed('out/refined.npz',**ts)
