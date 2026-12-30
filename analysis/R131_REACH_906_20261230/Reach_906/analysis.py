from dynamics import *
import kernel as K
from collections import defaultdict
def read(name):return K.rows(RES/name)
def support(g):return ' '.join(str(i) for i,x in enumerate(g) if x)
def raw(s):
    return [(tuple(int(r[k])for k in ('port','color','j')),tuple(int(r['g'+str(i)])for i in range(24)))for r in read('orbits.csv') if int(r['sign'])==s and (r['port']=='0' or r['color']!='1')]
def vectors(s):
    a=defaultdict(list)
    for key,v in raw(s):
        if any(v):a[v].append(key)
    return a
def database(file='histories.csv'):
    A=defaultdict(dict)
    for r in read(file):
        A[float(r['F'])][float(r['t']),int(r['E'])]=[float(r[k])for k in ('D5','nD','nH','Y','Neff','Li10')]
    for f in A:
        A[f][0,0]=A[0][0,0]
    return A
def trial(s,v):
    return [[event(s,i,h,b)for h in range(8)] for i,b in enumerate(v)]
def tensor(s,data):
    return np.array([[[[data[event(s,i,h,b)] for h in range(8)]for i in range(24)] for b in range(2)]])[0]
def contrast(a,g):
    base=a[0];y=a[np.array(g),np.arange(24)]
    m0=base.mean(axis=(0,1));m=y.mean(axis=(0,1))
    d=(y[:,:,0]-base[:,:,0])
    return dict(rel=math.fsum(d.ravel())/(192*m0[0]),pooled=(m[1]/m[2])/(m0[1]/m0[2])-1,
                D0=m0[0],D=m[0],Y0=m0[3],Y=m[3],N0=m0[4],N=m[4],Li0=m0[5],Li=m[5])
def describe():
    directions=[];stat=[];winners=[];projs=[];pairs=[];Index=[]
    db=database()
    for s in [-1,1]:
        G=vectors(s);M=K.build(WORK,'B',s)
        S={g:K.stats(M,g)for g in G}
        Gl=list(G); qualifying=[g for g in G if S[g]['r_B']>1e-4]
        b=[g for g in G if S[g]['ker_B']];c0=[g for g in G if S[g]['ker_C']]
        names={g:('M' if s<0 else 'P')+str(i+1).zfill(2)for i,g in enumerate(G)}
        print('s',s,'projection',len(qualifying),'in B',len(b),'in C',len(c0))
        for g in b: print(names[g],G[g][0],support(g),S[g]['ker_C'])
        bs=[[x*(u+v)for x,u,v in zip(row,M['E'],M['nb'])]for row in M['B']]
        def rank(a):return len(K.solve(a)[1])
        st=dict(sign=s,lines=len(raw(s)),nonzero=sum(map(len,G.values())),distinct=len(G),span=rank(list(G)),rankB=rank(M['B']),rankB12=rank(M['B']+bs),rankC=rank(M['C']))
        for k,L in [('project',qualifying),('B',b),('C',c0)]:
            st[k+'_unique']=len(L);st[k+'_steps']=sum(len(G[g])for g in L);st[k+'_span']=rank(L)
        st['qualifying_raw_span']=st.pop('project_span')
        for group in ('B','C'):
            proj=[tuple(K.project(M,g,group)) for g in G]
            st['proj_'+group+'_distinct']=len(set(proj))
            st['proj_'+group+'_span']=rank(proj)
        agg=defaultdict(list)
        for key,g in raw(s):
            agg[key[:2]].append(g)
        for key,A in agg.items():
            q=tuple(map(sum,zip(*A)));r=K.stats(M,q)
            pairs.append(dict(sign=s,p=key[0],c=key[1],steps=' '.join(names.get(g,'0')for g in A),**r))
        assert len(agg)==49
        for k in ['ker_B','ker_C']:st['allj_'+k]=sum(r[k]for r in pairs if r['sign']==s)
        stat.append(st)
        for g in G:
            k=dict(sign=s,ID=names[g]);p,col,j=G[g][0]
            for vec in ['B','C']:
                projs.append(dict(**k,projection=vec,**K.vec(K.project(M,g,vec))))
            for (port,color,step)in G[g]:Index.append(dict(**k,p=port,c=color,j=step))
            directions.append(dict(**k,p=p,c=col,j=j,support=support(g),realizations=len(G[g]),**S[g]))
        for f,data in db.items():
            if not f:continue
            a=tensor(s,data)
            con={g:contrast(a,g)for g in G}
            for g in c0:assert abs(con[g]['rel'])<2e-15
            best=max(qualifying,key=lambda g:abs(con[g]['rel']))
            g=best
            if b:bb=max(b,key=lambda g:abs(con[g]['rel']))
            phases={g:(a[np.array(g),np.arange(24),:,0]-a[0,:,:,0]).sum(axis=0)/a[0,:,:,0].sum(axis=0)for g in qualifying}
            single={g:a[np.array(g),np.arange(24),:,0]/a[0,:,:,0]-1 for g in qualifying}
            def mx(obj):
                w=max(obj,key=lambda g:abs(obj[g]).max())
                loc=np.unravel_index(abs(obj[w]).argmax(),obj[w].shape)
                return (names[w],float(obj[w][loc]),*map(int,loc))
            hname,hr,h=mx(phases)
            xname,xr,xi,xh=mx(single)
            co=(a[1,:,:,0]-a[0,:,:,0]).sum(axis=1)/a[0,:,:,0].sum()
            box=max(np.maximum(0,co).sum(),-np.minimum(0,co).sum())
            pooled_g=max(qualifying,key=lambda g:abs(con[g]['pooled']))
            win=dict(sign=s,F=f,ID=names[best],**con[best],passed=sum(abs(con[g]['rel'])>=.012 for g in qualifying),box=box,pooled_ID=names[pooled_g],pooled_best=con[pooled_g]['pooled'],
                     exact=names[bb] if b else '',rel_exact=con[bb]['rel']if b else '',phase=hname,h=h,rel_h=hr,single=xname,i=xi,h1=xh,rel1=xr)
            winners.append(win)
            print(s,f, names[best],G[best][0], 'max%',round(win['rel']*100,7), 'box%',round(box*100,5),'exact',win['exact'],win['rel_exact'],'phase%',round(hr*100,4),'single%',round(xr*100,4))
            for r in directions:
                if r['sign']==s:
                    v=Gl[int(r['ID'][1:])-1]
                    did=abs(con[v]['rel'])>=.012
                    if did and 'first_pass'not in r:r['first_pass']=f
                    if abs(con[v]['rel'])>abs(r.get('best_grid',0)):r['best_grid']=con[v]['rel'];r['F_best']=f
        for r in directions:
            r.setdefault('best_grid',0.)
            for key in ('first_pass','F_best'):r.setdefault(key,'')
    for name,rows in [('directions',directions),('projections',projs),('orbit_index',Index),('summary',stat),('envelope',winners),('time_average',pairs)]:save(name+'.csv',rows)
if __name__=='__main__':describe()
