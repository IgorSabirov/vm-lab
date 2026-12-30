from audit import *
induct.setlaw('G')
def zvalue(z):
    return tuple((m>>2&1)-(m>>3&1) for i,m in sorted((i,m)for m,i,j in z if i!=None))
def data(w,s,h):
    z=dense.parse(w)
    for t in range(h):
        y,u=dense.step(z,s)
        a=z if s>0 else u
        x=zvalue(a);q=(156,637,1924)
        f=sum(((q[i]>>(4*(verify.decode(m)[0]-1)+verify.decode(m)[1]))&1)<<i for m,i,j in a if i!=None)
        el={(i,j) for i,j,*_ in marks(y,s)}
        e=sum(int((i,(i-1)%3)in el)<<i for i in range(3))
        dz=len(u)-len(z)
        delta=''.join(str(1+i)for i in x)
        T=sum(1<<i for m,i,j in y if i!=None and i==j)
        yield dict(Z=delta,Y=str(gauge(a)),T=str(T),F=str(f),D=str(dz+3),E=str(e),named=sorted(el),state=cut(canon(u)))
        z=u
def repeat():
    out={}
    for w in ['333','369','693','936']:
        r=induct.find(w,-1,1000)
        assert r['counts']==[9,9,0,0] and r['kappa']=='18'
        assert r['state'][2]==(1,)*6 and r['anchor']%2==0
        seq=list(data(w,-1,r['anchor']+2*r['duration0']+r['duration_slope']))
        assert all(v['Z']==('111'if i%2==0 else '222') for i,v in enumerate(seq))
        assert all(m in '048' for m in seq[r['anchor']-1]['state'])
        out[w]=r
    Path('out/reverse.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
    # Unknown locations, both runs on raw ordered masks at A.
    rows=[]
    for w in ['1A1908','1A1809']:
        u=dense.parse(w);v=u
        for t in range(12):
            xx=''.join(format(m,'X')for i,m in sorted((a,m)for m,a,b in v if a!=None))
            rows.append([w,t,cut(canon(v)),xx,[(i,j)for i,j,*_ in marks(v,1)]])
            _,v=dense.step(v,1)
        assert canon(v)==canon(u)
    assert [r[3]for r in rows[:12]]==[r[3]for r in rows[12:]]
    assert rot(rows[0][2])!=rot(rows[12][2])
    table('unseen','word t state local_masks E',rows)
def check():
    a=list(csv.DictReader(open('out/alternate.csv')))
    e=list(csv.DictReader(open('out/extend.csv')))
    f=list(csv.DictReader(open('out/unequal.csv')))
    assert len(e)==21 and len(a)==len(f)==28
    for i,n in enumerate(range(3,10)):
        N=729*math.comb(n-1,2)*math.comb(n,3)
        for r in e[3*i:3*i+3]+a[4*i:4*i+4]+f[4*i:4*i+4]:
            assert int(r['starts'])==N and int(r['N'])==n
        for r in e[3*i:3*i+3]+[a[4*i+j]for j in (0,2,3)]:
            assert int(r['classes'])==int(r['unique'])==N
        assert a[4*i+2]['last_change']==e[3*i+2]['last_change']==str(n)
        for r in e[3*i+2:3*i+3]:
            p,q=r['limiting_left'],r['limiting_right']
            assert geom(dense.parse(p))==geom(dense.parse(q))
            D=lambda w,h:tuple(tuple(x['Z']for x in data(w,s,h))for s in S)
            assert D(p,n-1)==D(q,n-1)and D(p,n)!=D(q,n)
    assert sum(int(r['starts'])for r in a[2::4])==3153654
def link():
    W=words(3);B=[w for w in W if weight(w)=='2222']
    M={r['seed']:r['orbit']for r in csv.DictReader(open('inputs/m1.csv'))}
    assert sorted(M)==sorted(B)and len(set(M.values()))==12
    d={};panel={}
    for w in W:
        panel[w]=[int(w in B),M.get(w,'')]
        for s in S:
            t=list(data(w,s,25));d[w,s]=t
            row={i:''.join(x[i]for x in t)for i in 'ZYTFDE'}
            row['states']=[x['state']for x in t[:10]]
            panel[w].append(row)
    Path('out/display.json').write_text(json.dumps(panel,separators=(',',':'))+'\n')
    obs=[]
    for pool in [B,W]:
        for name in ['M','MDE02','DE02','DE02E10','T','Y','F','Z','DE02Z0','DE02Z1','DE02Z2','DE02Y0','DE02Y1','DE02Y2']:
            if 'M'in name and len(pool)>36:continue
            for h in range(1,26):
                def key(w):
                    def bit(x):
                        q=[]
                        if 'D'in name:q.append(x['D'])
                        for i in (0,1):
                            if ('E02','E10')[i]in name:q.append(int(x['E'])>>i&1)
                        if name in ('Y','T','Z','F'):q.append(x[name])
                        if len(name)>1 and name[-2]in ('Y','Z'):
                            i=int(name[-1]);q.append(x['Z'][i]if name[-2]=='Z'else int(x['Y'])>>i&1)
                        return tuple(q)
                    return (M[w]if 'M'in name else '',tuple(tuple(bit(x)for x in d[w,s][:h])for s in S))
                g=group(pool,key)
                pi=sum(len(v)for v in g if len({tuple(sorted(verify.parse(w)))for w in v})==1) if len(pool)==36 else ''
                if name=='MDE02'and h in (3,19):assert pi==36 and len(g)==(32 if h==3 else 34)
                obs.append([len(pool),name,h,len(g),sum(len(v)==1 for v in g),pi,' / '.join(' '.join(v)for v in g if len(v)>1)if len(pool)==36 else ''])
    table('bridge','pool sensor h classes unique Pi_known ambiguous',obs)
    for w,u in [('3DE','E3D'),('6F9','F96')]:
        assert M[w]==M[u]
        for s in S:
            a,b=[list(data(k,s,3))for k in (w,u)]
            for x,y in zip(a,b):assert (x['named'],x['D'])==(y['named'],y['D'])
            for k in (w,u):
                z=dense.parse(k)
                for j in range(3):_,z=dense.step(z,s)
                assert canon(z)==canon(dense.parse(k))
if __name__=='__main__':check();repeat();link()
if __name__=='__main__':
    rr=list(csv.DictReader(open('out/unequal.csv')))
    assert all(x['unique']==x['classes']==x['starts'] for x in rr if x['mode']!='1')
    assert [int(x['last_change'])for x in rr[2::4]]==[5,6,8,9,10,11,12]
    assert [int(x['last_change'])for x in rr[3::4]]==[6,8,9,10,12,14,15]
    assert [int(x['last_change'])for x in rr[::4]]==[8,13,15,19,20,24,26]
