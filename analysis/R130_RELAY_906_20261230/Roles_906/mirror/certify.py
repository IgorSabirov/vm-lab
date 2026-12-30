"""Exact comparison of D, Y_2 and any ONE named E on two two-sided growing examples.
Run in this directory with python3 -B certify.py (asserts enabled)."""
from aliases import dense,geom,marks,rot
import induct
from induct import Aff
import csv,json
from pathlib import Path
induct.setlaw('G')
if not __debug__:raise RuntimeError("run without -O")
examples=[('941BA20','7286015'),('41BA209','6015728')]
channels=['D','Y2']+['E%d%d'%(i,j) for i in range(4)for j in range(4)]
def write(name,header,data):
    with open(name+'.csv','w',newline='') as f:
        t=csv.writer(f,lineterminator='\n'); t.writerow(header.split());t.writerows(data)
def one(w,s,h):
    """Direct evolution on masks. A check beyond the symbolic block boundary."""
    z=dense.parse(w);rows=[]
    for t in range(h):
        y,v=dense.step(z,s)
        on=int(any(i==2 and m&6==6 for m,i,j in y))
        assert on==int(any(i==2 and m&6==6 for m,i,j in (z if s>0 else v)))
        events={(i,j)for i,j,*_ in marks(y,s)}
        rows.append((len(v)-len(z),on)+tuple(int((i,j)in events)for i in range(4)for j in range(4)))
        z=v
    return rows
def formal(w,s):
    a,r,tau,beta,g=(9,16,18,8,8)if s>0 else (29,16,19,4,4)
    p,x=induct.start(w,s);assert p==4 and len(x[1])==8
    t=0
    while t<a:
        u,x,_=induct.tick(x,p,s);t+=u
    assert t==a
    y=x
    for _ in range(r):_,y,_=induct.tick(y,p,s)
    v=induct.prove(x,y,r,p,s)
    assert (v['duration0'],v['duration_slope'],v['delta_L'],v['kappa'])==(tau,beta,g,str(g))
    n,xx,c=x;nn,yy,d=y
    def block(state):
        L,pos,colors=state
        return (Aff(L,g),tuple(Aff(u,j-i)for u,i,j in zip(pos,xx,yy)),colors)
    current=block(x)
    seq=[[]for _ in channels]
    dt=Aff(0)
    for _ in range(r):
        L,pos,c=current
        delta,after,_=induct.tick(current,p,s)
        dn=after[0]-L
        assert dn.b==0
        flags=[dn.a,0]+[0]*16
        for i in range(4):
            for j in range(4,8):
                if pos[i]==pos[j]:
                    if i==2 and c[i]>=2 and c[j]&1:flags[1]=1
                    passed=not(c[i]==c[j]==(2 if s>0 else 1))
                else:
                    passed=(c[i]==c[j]==(2 if s>0 else 1)
                           and induct.mod(pos[i]-pos[j],L)==1
                           and all(not pos[k]==pos[i]for k in range(4,8))
                           and all(not pos[k]==pos[j]for k in range(4)))
                if passed:flags[2+4*i+j-4]=1
        for code,val in enumerate(flags):
            if val:seq[code].append((dt.a,dt.b,val))
        dt+=delta
        current=after
    assert current==block(y) and (dt.a,dt.b)==(tau,beta)
    direct=one(w,s,a+4*tau+6*beta)
    for k in range(4):
        k0=a+k*tau+beta*k*(k-1)//2
        for i,pulses in enumerate(seq):
            assert [(u+k*b,v)for u,b,v in pulses]==[(t,r[i])for t,r in enumerate(direct[k0:k0+tau+beta*k])if r[i]]
    return dict(word=w,s=s,anchor=a,first_state=x,next_state=y,steps=r,g=g,tau=tau,beta=beta,kappa=v['kappa'],
                prefix={title:[(t,f[i])for t,f in enumerate(direct[:a])if f[i]] for i,title in enumerate(channels)},
                pulses=dict(zip(channels,seq))),direct
if __name__=='__main__':
    rows=[];blocks=[];words=[];byname=[];control=[]
    for case,(w,u) in enumerate(examples,1):
        left,right=map(dense.parse,(w,u))
        assert rot(geom(left))!=rot(geom(right))
        assert len(left)==len(right)==7
        assert all(sum(1 for v in q if v[i]!=None)==4 for q in [left,right]for i in [1,2])
        h=3 if case==1 else 6
        for k,(m,_,_) in enumerate(left):
            assert right[(h-k)%7][0]==(m&5)*2+(m&10)//2
        words.append([case,w,u,geom(left),geom(right),h])
        for s in (1,-1):
            b,lb=formal(w,s);c,lc=formal(u,s)
            blocks.extend([b,c])
            for obj in (b,c):
                byname.append([obj[k]for k in ['word','s','anchor','steps','g','tau','beta','kappa']])
            equal=[]
            for j,title in enumerate(channels):
                same=(b['prefix'][title]==c['prefix'][title] and b['pulses'][title]==c['pulses'][title])
                first=next((t for t,(x,y)in enumerate(zip(lb,lc))if x[j]!=y[j]),None)
                assert same==(first is None)
                if same:equal.append(title)
                rows.append([case,s,title,'same_forever' if same else 'distinct',first,None if same else lb[first][j],None if same else lc[first][j]])
            assert 'D'in equal and 'Y2'in equal
            assert [q for q in channels[2:] if q not in equal]==(channels[2:] if case==1 else ['E00','E10','E20','E31','E32','E33'])
            for i,(x,y)in enumerate(zip(lb,lc)):
                control.append([case,s,i,x[0],y[0],x[1],y[1],x[4],y[4],x[2],y[2],x[6],y[6]])
    write('inputs','example left right left_occupancy right_occupancy reflection_shift',words)
    write('results','example sign readout status first_j left right',rows)
    write('blocks','word sign anchor transitions dL duration slope kappa',byname)
    write('traces','example sign j d1 d2 y1 y2 e02_1 e02_2 e00_1 e00_2 e10_1 e10_2',control)
    Path('certificates.json').write_text(json.dumps(blocks,separators=(',',':'))+'\n')
    print(len(blocks),'growth blocks,',len(rows),'signal comparisons,',len(control),'paired transitions verified')
