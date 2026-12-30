"""No identities, no linear coordinates. The recurrence in evolve takes only unlabelled masks and the direction."""
from family import *
import json
def local(v,s):
    a,b=verify.decode(v)
    f=((0,2,3,1)if s>0 else (0,3,1,2))if a*b else(0,2,1,3)
    return verify.m(f[a],f[b])
def updateI(w):
    a=[]
    for k,m in enumerate(w):
        pair=m,w[(k+1)%len(w)]
        if m==3:a.extend([1,2])
        elif m==12:a.extend([8,4])
        elif pair==(1,2):a.append(3)
        elif pair==(8,4):a.append(12)
        elif (w[k-1],m)not in ((1,2),(8,4)):a.append(m)
    return a
def rotateA(w,s):
    return [v&10|w[(k+s)%len(w)]&5 for k,v in enumerate(w)]
def evolve(w,s):
    if s<0:
        before=rotateA([local(v,s)for v in w],s)
        return before,updateI(before)
    return w,[local(v,s)for v in rotateA(updateI(w),s)]
def unpack(w):return [int(v,16)for v in w]
def packed(w):return ''.join('%X'%v for v in w)
def role(f):
    # Diagnostic only. Not an argument of evolve.
    n=len(f);d=[]
    for bit,s in ((5,1),(10,-1)):
        r={};p=[i for i in range(n)if f[i]&bit]
        for k in p:
            inside=lambda i:bool(f[(k+i*s)%n]&bit)
            if inside(-1)and not inside(-2):r['M']=k
            if inside(1)and not inside(-1):r['U']=k
        r['V'],=set(p)-set(r.values())
        assert len(set(r.values()))==3
        d.append(r)
    return d
def sample(z,s):
    f,v=evolve(z,s)
    A,B=role(f);n=len(f)
    da=s*(len(v)-len(z));y=int(f[A['U']]&6==6)
    c=f.count(6)
    assert c==int(A['M']==B['V']) and c in(0,1)
    assert (f.count(15)==2)==bool(y)
    assert int(da==1)==int((A['M']+1)%n==B['M']and f[A['M']]==1 and f[B['M']]==2) if s<0 else True
    def col(i,q):return verify.decode(f[i])[q]
    return v,[da,y,c,col(A['V'],0),col(B['V'],1),packed(f),n, A,B]
def testfamily():
    tests=0;words=0;controls=[];centres=[]
    for x,y,k in product(range(1,18,2),range(1,18,2),[0,1,7,19]):
        S=x+y+2;w=W(x,y,k);z=unpack(w);T=S+5+2*k
        assert family(x,y,k)==induct.start(w,-1)[1]
        words+=1;history=[]
        for j in range(T):
            v,d=sample(z,-1)
            a,b,e,ca,cb,f,n,A,B=d
            assert (a,b,e)==(int(j==S)-int(j in (1,2,S+2)),int(j==S+1),int(j==x+2))
            col=lambda p,i:verify.decode(int(f[p],16))[i]
            assert (col(A['U'],0)==3)==(x+4<=j<=S+1)
            assert (col(B['U'],1)==3)==(y+4<=j<=S+1)
            assert int(int(f[A['M']],16)&6==6)==e+b
            if j==x+2:assert f[A['M']-1]=='4'
            if j==y+3:assert f[A['V']-1]=='2'
            if j==S:
                # Immediately after the reverse merger, a full, untagged state.
                assert v.count(3)==1
                centre=v.index(3); r=v[centre:]+v[:centre]
                ring=[0]*len(r);ring[0]=3
                ring[1]=2 if x==1 else 10
                ring[-1]=1 if y==1 else 5
                ring[x]|=5 if x==1 else 1
                ring[-y]|=10 if y==1 else 2
                assert ring==r
                assert next(t for t in range(1,len(r))if r[t]&5)==x
                assert next(t for t in range(1,len(r))if r[-t]&10)==y
                nb=packed([r[-1],3,r[1]])
                assert nb==('B' if y==1 else '5')+'3'+('7' if x==1 else 'A')
                # Actual next L inverse. Check which flank uses the joint cycle.
                vin=[r[-1],3,r[1]]
                joint=[bool((v&5) and (v&10))for v in vin]
                assert joint==[y==1,True,x==1]
                stage=packed([local(m,-1)for m in vin])
                assert stage==('D' if y==1 else '5')+'F'+('E' if x==1 else 'A')
                pre_next,_=evolve(v,-1)
                assert pre_next[centre]==pre_next[(centre+1)%len(v)]==15
                centres.append([x,y,k,S,T-1-S,nb,packed(r),int(joint[0]),int(joint[2]),stage])
            if j%2==0 and 4<=j<=S:
                assert cb==(1 if x<j-3 else 3 if x==j-3 else 2)
                assert ca==(1 if y<j-3 else 3 if y==j-3 else 2)
            assert (ca==3)==(j==y+3) and (cb==3)==(j==x+3)
            assert rot(packed(evolve(v,1)[1]))==rot(packed(z))
            if j==y+3:
                assert cb==(1 if x<y else 3 if x==y else 2)
                assert A['V']==B['U'] and B['V']!=A['V']
            z=v;tests+=1;history.append(d)
        assert rot(packed(z))==rot(W(x,y,k+1))
        controls.append([x,y,k,T,sum(r[2]for r in history),history[y+3][4],len(z)])
    write('centre','x y k q_minus j_plus_from_next three_masks state_from_centre cycle_left cycle_right after_L_inverse',centres)
    write('independent','x y k duration pulses B_on_A3 new_length',controls)
    print(words,'mask-only blocks,',tests,'signed transitions and inverses')
def testtrit():
    data={};alarms=[];summary=[];representatives=[];checks=0
    for k in (0,1,2,5,10):
        for s in [-1,1]:
            streams={};H=k*(k+12)if s==1 else 400
            maxT=max(H+40,100)
            for x in (1,3,5):
                y=6-x;w=W(x,y,k);z=dense.parse(w);v=unpack(w);rec=[];Q=13+2*k
                for t in range(maxT):
                    f,u=dense.step(z,s);m,v1=evolve(v,s)
                    assert packed(m)==cut(f) and packed(v1)==cut(u)
                    e=int(any((i,j)==(0,0)for i,j,*_ in marks(f,s)))
                    flag=int(any(i==2 and a&6==6 for a,i,j in f))
                    obs=[s*(len(u)-len(z)),flag,e]
                    if t<H:
                        new,g=sample(v,s)
                        assert g[:3]==obs
                        checks+=1
                    if t<Q and s<0:
                        A,B=g[-2:]
                        a=next(i for i,(_,r,l)in enumerate(f)if r==0)
                        assert A['M']==a
                        a1=next(i for i,(_,r,l)in enumerate(u)if r==0)
                        assert a1==role(v1)[0]['M']
                        reflected,inverted=sample(v1,1)
                        assert rot(packed(reflected))==rot(packed(v))
                        assert inverted[:5]==g[:5]
                        rec0=[t,*obs,g[3],g[4],packed(m[a:]+m[:a]),len(v),packed(v1[a1:]+v1[:a1])]
                        data.setdefault(str(k)+'-'+str(x),[]).append(rec0)
                        if k==0:alarms.append([x,y,*rec0])
                    rec.append(obs)
                    z,v=u,v1
                streams[x]=rec
                assert next(t for t,r in enumerate(rec)if r[2])==(x+2 if s<0 else y+2+2*k)
                if k==0:
                    r=induct.find(w,s,3000);B,C=body(r)
                    assert r['duration_slope']>0
                    representatives.append([w,x,y,s,r['kappa'],r['anchor'],r['period_blocks'],r['duration0'],r['duration_slope'],r['delta_L']])
            histories={tuple(tuple(d[:2])for d in seq[:H])for seq in streams.values()}
            assert len(histories)==1
            first=lambda ix:next((j for j in range(maxT) if len({tuple(r[j][u]for u in ix)for r in streams.values()})>1),-1)
            unique=lambda ix:next((j for j in range(maxT)if len({tuple(tuple(r[h][u]for u in ix)for h in range(j+1))for r in streams.values()})==3),-1)
            d=first([0,1]);f=unique([0,1])
            assert (d,f)==((-1,-1)if s<0 else(H+18,H+27)),(k,s,d,f,H)
            assert unique([2])==(5 if s<0 else 5+2*k)
            summary.append([k,s,H,maxT,d,f,unique([2]),*[next(j for j,r in enumerate(streams[x])if r[2])for x in (1,3,5)]])
    Path('out/panel.json').write_text(json.dumps(data,separators=(',',':'))+'\n')
    write('trit','x y q D Y E cA_V cB_V before_I length after_I',alarms)
    write('horizon','k sign window checked first_DY unique_DY unique_E x1 x3 x5',summary)
    write('tritblocks','word x y sign kappa anchor steps T slope growth',representatives)
    print(checks,'tag-free windows checked',summary[:4])
if __name__=='__main__':testfamily();testtrit()
