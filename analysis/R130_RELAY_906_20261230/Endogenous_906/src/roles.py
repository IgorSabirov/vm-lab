"""Orbits independent of tag conventions. Formal phase offsets and the native vertex operations."""
from confirm import *
def classify():
    orbits=defaultdict(list);blk=defaultdict(list);c=Counter()
    for q in csv.DictReader(open('out/affine.csv')):blk[q['word']].append(q)
    roles=[];cuts=[];front=[];kappas={};Z=Counter()
    for q in csv.DictReader(open('out/rays.csv')):
        w=q['word'];k=int(q['kappa']);z=dense.parse(w);T=int(q['duration']);A=int(q['anchor'])
        assert q['h']=='1'and k==int(q['g'])==int(q['slope']) and q['sign']=='-1'
        ops=defaultdict(set);t={};co={};op={}
        for e in blk[w]:
            i,j=map(int,e['pair']);m=e['colours_or_mask']
            if e['type']=='E':
                co[i,j]=m;t[i,j]=(int(e['t0']),int(e['slope']))
            else:
                ops[m].add((i,j));op[i,j,m]=(int(e['t0']),int(e['slope']))
        assert len(co)==9
        assert not ops['84']
        assert len(ops['C'])+len(ops['3'])-len(ops['12'])==k
        for i,j in ops['3']:
            a,b=op[i,j,'3']
            assert (a+1,b)==op[i,j,'C'] or (a+1==op[i,j,'C'][0]+T and b==op[i,j,'C'][1]+k)
        if k==2:
            assert len(ops['12'])==1
            i,j=next(iter(ops['12']))
            def atp(u,v):return (i+u)%3,(j+v)%3
            def adjacent(u,v,sign):
                # Compare times relative to a central merge in block k' >= 1.
                a,b=t[atp(u,v)];f,h=t[i,j];possible=[]
                for l in (-1,0,1):
                    r=a+T*l+b*l+l*(l-1)-f
                    if b+2*l==h and r*sign>0:possible.append(r)
                assert len(possible)==1
                return possible[0]
            assert [[co[atp(u,v)]for v in range(3)]for u in range(3)]==[['11','33','21'],['12','31','22'],['33','22','13']]
            assert ops['3']=={atp(1,2)} and ops['C']=={atp(1,2),atp(2,1)}
            left=adjacent(0,-1,-1);up=adjacent(1,0,-1)
            assert left<0 and up<0 and left%2==up%2==1
            assert adjacent(0,1,1)==adjacent(-1,0,1)==1
            x,b=t[i,j]
            assert op[i,j,'12']==(x,b)
            p=str(i)+str(j)
            roles.append([w,p,x,T+b,1,left,up,int(p=='02')])
            Z[left,up]+=1
        else:
            assert k==6 and len(ops['3'])==3 and ops['C']==ops['3']and not ops['12']
            phi=sum(next(iter(ops['3'])))%3
            assert all((int(m[0])+i+j-2-phi)%3==(int(m[1])-i-j-2+phi)%3==0 for (i,j),m in co.items())
        # The affine length profile increases by g per block. An entire block
        # above 6 certifies no further visits. Times between actions have fixed size.
        last=None;M=A+5*T+10*k
        for u in range(M):
            if len(z)<=6:last=(u,rot(cut(z)))
            z=dense.step(z,-1)[1]
        assert last and last[0]<A+4*T+6*k
        v,key=last;orbits[key].append((w,v,k,q['initial']));cuts.append([w,v,key,k])
    for key,v in sorted(orbits.items()):
        assert len(set(x[2]for x in v))==1
        w=next(x[0]for x in v if x[1]==0);r=induct.find(w,1,3000);B,C=body(r)
        assert r['duration_slope']>0
        count=[]
        for q in range(6):
            profile=defaultdict(set)
            for a,b,i,j,x,y in B:
                if q==i:profile[j].add(x)
                elif q==j+3:profile[i].add(y)
            count.append(sum(map(len,profile.values()))==3 and len(set.union(*profile.values()))==3)
        front.append([key,w,len(v),sum(t[3]=='0'for t in v),v[0][2],r['kappa'],r['anchor'],r['period_blocks'],r['duration0'],r['duration_slope'],r['delta_L'],sum(count)])
        for w,a,b,c0 in v:kappas[w]=r['kappa']
    print('cuts',len(cuts),len(front),len(roles))
    print('merger02',sum(z[-1]for z in roles),'formed', sum(x[3]for x in front))
    print(Counter(r[4]for r in front))
    print('orbits',Counter((r[4],r[5],r[-1])for r in front),'clock offsets',Z)
    print('E02 is the only recurrent merger on',sum(x[-1]for x in roles),'cuts')
    write('orbits','last_cut representative starts formed k_minus k_plus anchor_plus steps_plus duration_plus slope_plus g_plus locked_lines_plus',front)
    write('cuts','word t_last last_cut k_minus',cuts)
    write('roles','word merger j0 interval0 half_slope previous_A previous_B merger02',roles)
def demonstration():
    panels={}
    for w in ['130320','FCC','7BC','6129','3312','41BA209','6015728']:
        for s in [1,-1]:
            z=dense.parse(w);h=96;data=[]
            for t in range(h):
                y,x=dense.step(z,s)
                E=[];I=[]
                for i,j,*_ in marks(y,s):
                    m=next((v for v,a,b in y if (a,b)==(i,j)),3 if s<0 else 12)
                    a,b=verify.decode(m);E.append([i,j,a,b])
                for f,(m,i,j) in enumerate(y):
                    u,o,p=y[(f+1)%len(y)]
                    if m in (3,12):I.append([i,j,'3'if m==3 else 'C'])
                    if (m,u)==(1,2):I.append([i,p,'12'])
                    if (m,u)==(8,4):I.append([o,j,'84'])
                assert sum(1 if m in('3','C')else -1 for i,j,m in I)==len(x)-len(z)
                data.append([cut(z),cut(y),len(x)-len(z),E,sorted(I)])
                z=x
            panels[w+('/+'if s>0 else '/-')]=data
    L,R='41BA209','6015728'
    for suf in ('/+','/-'):
        for l,r in zip(panels[L+suf],panels[R+suf]):
            assert l[2]==r[2]and sorted(p[2]for p in l[4])==sorted(p[2]for p in r[4])
            assert [[a,b]for i,j,a,b in l[3]if(i,j)==(0,2)]==[[a,b]for i,j,a,b in r[3]if(i,j)==(0,2)]
    import json
    Path('out/display.json').write_text(json.dumps(panels,separators=(',',':'))+'\n')
    w='130320';rows=[];test=[];base=dense.parse(w)
    for s in (-1,1):
        z=[[(m,a,(j+b)%3 if j!=None else None)for m,a,j in base] for b in range(3)]
        r=induct.find(w,s,3000);B,C=body(r)
        E,I,p,_=dense_data(w,s,r['anchor']+2*r['duration0']+r['duration_slope'])
        checkclock(w,s,r['anchor']+2*r['duration0']+r['duration_slope'],E)
        assert [u for u in E if u[0]>=r['anchor']]==at(r,B,0)+at(r,B,1)
        profile=[{x for a,b,i,j,x,y in B if i==0 and j==q}for q in range(3)]
        test.append([s,r['anchor'],r['period_blocks'],r['duration0'],r['duration_slope'],r['delta_L'],r['kappa'],*[''.join(map(str,sorted(v)))for v in profile]])
        if s==1:assert any(len(q)>1 for q in profile)
        else:
            assert profile==[{3},{2},{1}]
            assert (r['anchor'],r['duration0'],r['duration_slope'])==(46,9,2)
            assert [(a,b,i,j,m)for a,b,i,j,m in C if len(m)==2]==[(50,0,0,2,'12')]
            assert [(a,b,j,x)for a,b,i,j,x,y in B if i==0]==[(49,0,1,2),(50,0,2,1),(51,0,0,3)]
            assert [(a,b,i,y)for a,b,i,j,x,y in B if j==2]==[(49,0,1,2),(50,0,0,1),(51,0,2,3)]
            assert [(t,i,j,m)for t,i,j,m in I if 35<=t<46 and len(m)==2]==[(u,0,2,'12')for u in [35,38,43]]
            assert [(t,j,x)for t,i,j,x,y in E if i==0 and 34<=t<46]==[(u+q,j,x)for u in [35,38,43]for q,j,x in [(-1,1,2),(0,2,1),(1,0,3)]]
            assert [(t,i,y)for t,i,j,x,y in E if j==2 and 34<=t<46]==[(u+q,i,x)for u in [35,38,43]for q,i,x in [(-1,1,2),(0,0,1),(1,2,3)]]
        for t in range(96):
            current=[dense.step(zz,s)for zz in z];d=panels[w+('/+'if s>0 else '/-')][t]
            assert len({(cut(y),cut(x),int(any(i==2 and m&6==6 for m,i,j in y)))for y,x in current})==1
            res=[]
            for b,(y,x)in enumerate(current):
                assert [(i,j) for i,j,*_ in marks(y,s)]==sorted((i,(j+b)%3)for i,j,*_ in d[3])
                v=next((a for i,j,a,u in d[3]if i==0 and (j+b)%3==2),0)
                if t>=34 and s<0 and v:assert v==1+b
                res.append(v)
            rows.append([s,t,d[2],int(any(i==2 and m&6==6 for m,i,j in current[0][0])),*[int(bool(q))for q in res],*res])
            z=[x for y,x in current]
    write('renaming','sign step delta_along_ray Y2 E02_b0 E02_b1 E02_b2 a_if_E_b0 a_if_E_b1 a_if_E_b2',rows)
    write('focus','sign anchor steps duration slope g kappa A0_v_B0 A0_v_B1 A0_v_B2',test)
    print(w,test)
if __name__=='__main__':classify();demonstration()
