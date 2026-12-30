"""Verify the spatial and event-time roles of the 210 cuts with backward kappa=6.
Standard Python only. All hypotheses below are tested on already computed trajectories.
"""
from confirm import *
from itertools import groupby
if not __debug__:raise RuntimeError('assertions required')
def table(filename):return list(csv.DictReader(open(filename+'.csv')))
def save(name,header,data):
    with open(name+'.csv','w')as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(header.split());w.writerows(data)
def label(p):return str(p[0])+str(p[1])
def seq(x):return ' '.join(map(str,x))
def leftshift(v,i):return v[i:]+v[:i]
def necklace(v):return min(leftshift(v,i)for i in range(len(v)))
def add(p):return ((p[0]+1)%3,(p[1]-1)%3)
def U(d):return [d[2]+1,d[0]+1,d[1]]
def shift(a):return Aff(a.a+a.b,a.b)

def located(r):
    """All actions at one affine block of transitions. x=-physical coordinate."""
    n,x,c=r['state'];g=r['delta_L'];dx=r['delta_x']
    f=(Aff(n,g),tuple(Aff(i,v)for i,v in zip(x,dx)),c)
    t=Aff(r['anchor']);now=[]
    for _ in range(r['period_blocks']):
        n,x,c=f
        for i,j,m in instantaneous(f,-1)[1]:
            def measure(q,side):
                tags=[side*3+(q+(2*side-1)*h)%3 for h in range(3)]
                gap=[mod(x[b]-x[a] if side==0 else x[a]-x[b],n)for a,b in zip(tags,leftshift(tags,1))]
                assert sum(gap)==n and all(k.b==2 and k.a>0 for k in gap)
                colors=[c[u]for u in tags]
                assert colors[0]==(1 if m=='3'else 2)and len([v for v in colors if v==colors[0]])==1
                return gap
            now.append(((i,j),t,n,measure(i,0),measure(j,1),m))
        u,f,_=tick(f,3,-1);t+=u
    return now

def negative(w):
    r=induct.find(w,-1);B,I=body(r);T=r['duration0'];A=r['anchor']
    assert r['delta_L']==r['duration_slope']==6 and r['passages_per_pair']==1
    q=located(r)
    assert len(q)==6 and [m for *_,m in q]==['3','C']*3
    assert [(t.a,t.b,*p,m)for p,t,n,d,e,m in q]==I
    E=at(r,B,0)+at(r,B,1)+at(r,B,2)
    for i in range(3):
        for j in range(3):
            x,y=[row[4:]for row in B if row[2:4]==(i,j)][0]
            assert (x==y)==any((i,j)==p for p,*_ in q)
    ordered=at(r,I,0)+at(r,I,1)+at(r,I,2)
    H=3*T+18
    raw,act,_,_=dense_data(w,-1,A+H)
    assert [row for row in raw if row[0]>=A]==E
    assert [row for row in act if row[0]>=A]==ordered
    # Each C is an E; each 3 is a non-crossing delay.
    assert {(a,b,i,j)for a,b,i,j,x,y in B if (x,y)==(2,2)}=={(a,b,i,j)for a,b,i,j,m in I if m=='C'}
    assert {x for *_,x in B}=={1,2,3}
    actors={};out=[];delta=[]
    for z in range(3):
        p,t,m,a,b,_=q[2*z];pp,ct,n,c,d,_=q[2*z+1]
        assert pp==p and ct==t+1 and n==m+1 and m%2==1
        assert ct.b==2*z
        for l,r0 in [(a,c),(b,d)]:
            assert [v%2 for v in l]==[1,0,0] and r0==[l[0],l[1],l[2]+1]
        f,v,h,k,l,_=q[(2*z+2)%6]
        if z==2:v,h,k,l=shift(v)+Aff(T,6),shift(h),list(map(shift,k)),list(map(shift,l))
        assert f==add(p) and h==m+2 and k==U(a)and l==U(b)
        dt=v-t
        assert dt==m-a[2]-b[2] and dt.b==2 and dt.a>=2
        delta.append(dt)
        R=Aff(T+ct.b,6)
        assert R==n+3
        actors[p]=R.a%6
        # Consecutive events of one carrier since its previous C. Each of the
        # three gaps acquires +2 per block, even across an affine seam.
        own=[]
        for ind in [0,1]:
            stream=[(u,x,y)for u,i,j,x,y in E if (i,j)[ind]==p[ind]]
            rows=[u for u,x,y in stream]
            pos=[h for h,v0 in enumerate(stream)if v0[1:]==(2,2)]
            assert len(rows)==9 and len(pos)==3 and pos[2]-pos[1]==pos[1]-pos[0]==3
            u=pos[0]
            gaps=[rows[u+k+1]-rows[u+k]for k in range(6)]
            assert gaps[3:]==[e+2 for e in gaps[:3]]and all(e%2 for e in gaps)
            assert sum(gaps[:3])==R.a
            assert (gaps[1]+gaps[2]-2*gaps[0]+3)%6==actors[p]
            own.append(seq(gaps[:3]))
        out.append([w,label(p),A,T,t.a,t.b,m.a,seq(o.a for o in a),seq(o.a for o in b),dt.a,R.a,actors[p],*own])
    assert sorted(actors.values())==[1,3,5]
    # Cyclic second differences of the *pooled* split times.
    second=[delta[1]-delta[0],delta[2]-delta[1],shift(delta[0])-delta[2]]
    assert all(x.b==0 for x in second)and sum(second)==2
    assert len({(v.a,second[(i+1)%3].a)for i,v in enumerate(second)})==3
    assert all(x==y for t,i,j,x,y in raw if (i,j)in actors)
    return actors,out

def positive(w,back):
    r=induct.find(w,1);B,H=body(r);k=r['kappa'];g=r['delta_L'];h=r['passages_per_pair']
    assert (k,g,h)in [('9/4',36,16),('78/37',78,37)]
    counts=Counter((i,j)for a,b,i,j,m in H)
    P={p for p in counts if counts[p]==max(counts.values())}
    assert P==set(back) and len(counts)==9
    prefix=dense_data(w,1,r['anchor'])[0]
    assert all(x==y for t,i,j,x,y in prefix if (i,j)in P)
    for p in counts:
        assert sum(x==y for a,b,i,j,x,y in B if (i,j)==p)==(h if p in P else (4 if g==36 else 14))
        stats=tuple(sum((i,j,m)==(*p,q)for a,b,i,j,m in H)for q in ['3','C','12','84'])
        assert stats==(((6,6,4,4)if p in P else (2,2,0,0))if g==36 else ((14,14,9,9)if p in P else (6,6,2,2)))
    raw=at(r,B,0)+at(r,B,1)+at(r,B,2)
    letters=set();colour=set();cyc=set();anchor={};out=[]
    for p in sorted(P):
        actions=[m for a,b,i,j,m in H if (i,j)==p]
        colors=[str(x)+str(y)for a,b,i,j,x,y in B if (i,j)==p]
        letters.add(tuple(necklace(actions)));colour.add(tuple(necklace(colors)))
        dates=[a for a,i,j,x,y in raw if (i,j)==p]
        gaps=[b-a for a,b in zip(dates,dates[1:])]
        assert len(dates)==3*h and gaps[h:]==[u+g for u in gaps[:-h]]
        d2=[v-u for u,v in zip(gaps,gaps[1:])][:h]
        assert sum(d2)==g
        rotations=[leftshift(d2,q)for q in range(h)]
        assert rotations.count(min(rotations))==1
        v=rotations.index(min(rotations));cyc.add(tuple(rotations[v]))
        anchor[p]=gaps[v]%g
        out.append([w,label(p),k,g,h,back[p],anchor[p],v,seq(actions),seq(colors),seq(d2)])
    assert len(letters)==len(colour)==len(cyc)==1
    assert len(set(anchor.values()))==3
    for p in P:
        assert (back[add(p)]-back[p])%6==2
        assert (anchor[add(p)]-anchor[p])%g==2*g//3
    return (k,anchor,r['anchor'],r['duration0'],r['duration_slope']),out

def alignment(w,t,base):
    z=dense.parse(w)
    for _ in range(int(t)):z=dense.step(z,-1)[1]
    other=dense.parse(base)
    y,=[leftshift(z,i)for i in range(len(z))if cut(leftshift(z,i))==base]
    da,={ (i-k)%3 for (_,i,j),(_,k,l)in zip(y,other)if i!=None}
    db,={ (j-l)%3 for (_,i,j),(_,k,l)in zip(y,other)if j!=None}
    return da,db

def main():
    seeds=[x for x in table('cuts')if x['k_minus']=='6']
    reps={x['last_cut']:x['representative'] for x in table('orbits')if x['k_minus']=='6'}
    assert len(reps)==17 and len(seeds)==210 and {x['word']for x in seeds}=={x['word']for x in table('rays')if x['kappa']=='6'}
    minus={};plus={};mr=[];pr=[];rr=[];sr=[]
    for row in seeds:
        w=row['word'];minus[w],q=negative(w);mr.extend(q)
    for w in list(reps.values())+['7BC']:
        plus[w],q=positive(w,minus[w]);pr.extend(q)
    for s in seeds:
        w=s['word'];base=reps[s['last_cut']];a,b=alignment(w,s['t_last'],base)
        k,an,_,_,_=plus[base]
        for (i,j),res in minus[base].items():
            p=((i+a)%3,(j+b)%3)
            assert minus[w][p]==res
            if w=='7BC':assert plus[w][1][p]==an[i,j]
            sr.append([w,base,s['t_last'],a,b,label(p),res,k,an[i,j]])
    for key,w in reps.items():
        k,an,u,v,g=plus[w]
        cnt=sum(x['last_cut']==key for x in seeds)
        rr.append([key,w,cnt,k,u,v,g,*[label(p)for p in sorted(an,key=minus[w].get)],*[an[p]for p in sorted(an,key=minus[w].get)]])
    save('back','word actor anchor duration j3 slope N3 A_gaps B_gaps next3 return_time residue A_pauses B_pauses',mr)
    save('front','word actor k_plus growth h minus_residue plus_residue align_index actions colours delta2',pr)
    save('transport','word representative t_last shiftA shiftB pair minus_residue k_plus plus_residue',sr)
    save('comparison','cut word starts k_plus anchor duration slope actor1 actor3 actor5 interval1 interval3 interval5',rr)
    print('back:',len(seeds),'starts,',len(mr),'affine roles')
    print('front:',len(reps),'orbits plus 7BC separately,',Counter(row[3]for row in rr))
    print('all cuts:',Counter(row[7]for row in sr[::3]))
if __name__=='__main__':main()
