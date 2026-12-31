from fixed import *
from release import cases
def detail(s,k):
    t,b,j=k.split('_')
    B,n,m=ref(t)
    with np.load(Path('state',s,k+'.npz'))as w:
        z=w['F'][0];R,d,_=fit(w['x'][0,:m],w['x'][-1,:m])
        x=w['F'][-1]
    with np.load(Path('state/paired',s+'_'+k+'.npz')) as w:y=w['F'][-1]
    tables=[]
    for sign,f in [('cut',z),('plus',x),('minus',y)]:
        H,h,_=reg(z,f,largest(z));a=f@H@R+h@R+d
        q,A=choose(candidates(a),m=3)
        dist,ix=cKDTree(a).query(a[q,None]+template@A)
        tab={}
        for i,T,ids0 in zip(q,A,ix):
            ht=abs(a[i]@n);ang=np.rad2deg(np.arccos(min(1.,abs(T[2]@n))))
            tab[int(i)]=[ht,ang,set(ids0),int(ht<=.55 and ang<=12)]
        tables.append(tab)
    p,q,r=tables
    out=[]
    for i in sorted(set.union(*[{k for k,v in z.items() if v[3]}for z in tables])):
        a=dict(series=s,case=k,center=i)
        for nam,tbl in zip(('cut','plus','minus'),tables):
            a[nam]=int(i in tbl and tbl[i][3])
            a[nam+'_global']=int(i in tbl)
            a[nam+'_height']=tbl[i][0] if i in tbl else ''
            a[nam+'_angle']=tbl[i][1] if i in tbl else ''
            a[nam+'_same_support']=int(i in p and i in tbl and p[i][2]==tbl[i][2])
        out.append(a)
    return out
if __name__=='__main__':
    out=[r for s,k in cases for r in detail(s,k)]
    savecsv('results/decomposition.csv',out)
    for s,k in cases:
        a=[r for r in out if r['case']==k and r['plus']]
        print(k,len(a),sum(r['cut_global'] for r in a),sum(r['plus_same_support']for r in a),sum(r['cut']for r in a))
