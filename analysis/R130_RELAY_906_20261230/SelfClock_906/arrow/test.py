from calendars import *
def read(log,t):
 m=log.get(t,set());return m
def dense_trace(w,s,h):
 z=dense.parse(w);events={};T={};masks=[];length=[];acts=defaultdict(int)
 for t in range(h):
    pre,z=dense.step(z,s)
    T[t]=set();masks.append(''.join('%X'%v for v,i,j in pre));length.append(len(z))
    for k,(v,i,j)in enumerate(pre):
        u,a,b=pre[(k+1)%len(pre)]
        if i!=None and j!=None:
            p=index(i,j);T[t].add(p)
            if v==(12 if s==1 else 3):
                acts['H',t+1,p]=1
                continue
            ca=(v&1)+((v&4)>>1);cb=((v&2)>>1)+((v&8)>>2)
            events[t,p]=str(ca)+str(cb)
            if v in (3,12):acts['R',t,p]=1
        elif (v,u) in ((1,2),(8,4)):
            p=index(i,b) if v==1 else index(a,j)
            if (v==8)==(s==1):
                events[t,p]='22' if s==1 else '11'
                acts['H',t,p]=-1
            else:acts['R',t-1,p]=-1
 E=defaultdict(set)
 for t,p in events:E[t].add(p)
 # Blind decoder. H(t=0) misses potential delays outside the window.
 H={(t,p):int(p in read(T,t-1)-read(E,t-1))-int(p in E[t]-T[t]) for t,p in events}
 last={};prev={};nxt={}
 for e in sorted(events):
    t,p=e
    for i in (0,1):
       k=(i,p[i])
       if k in last:nxt[last[k],i]=e;prev[e,i]=last[k]
       last[k]=e
 R={};diagonal={};corners={}
 for e in sorted(events):
    assert H[e]==acts['H',*e]
    if (e,0)not in nxt or (e,1)not in nxt:continue
    v,u=nxt[e,0],nxt[e,1]
    w=nxt.get((u,0));assert w==nxt.get((v,1))
    if w is None:continue
    D=w[0]-v[0]-u[0]+e[0]
    R[e]=D-H[w];diagonal[w]=e;corners[w]=(v,u)
    assert R[e]==acts['R',*e]
    if s<0 and R[e]==-1:assert events[e]=='33'
    if s>0 and H[e]==1:assert events[e]=='33'
 return dict(E=E,T=T,marks=events,H=H,R=R,diag=diagonal,corners=corners,prev=prev,masks=masks,N=length)
def predecessor(X,Y,e):
    # The E times of the previous partners are identical on the two competing branches.
    a,b=[X['prev'][e,k] for k in (0,1)]
    u,v=[X['marks'][j][k] for k,j in enumerate((a,b))]
    p,q=[Y['marks'][j][k] for k,j in enumerate((a,b))]
    return a,b,u+v,p+q
def scan(row,cert,neg):
 a,b=row['X'],row['Y'];h=72
 diff=[];tr=[];lines=[];length_equal=cert[-1]
 for s in [1,-1]:
    x,y=[dense_trace(w,s,h)for w in (a,b)]
    for what in ['E','T']:
        diff.append(next((t for t in range(h)if x[what][t]!=y[what][t]),-1))
    if a=='18052E':
       for j in range(20):
          def obs(k):return [' '.join(sorted(q[k][j]))for q in (x,y)]
          tr.append([a,b,s,j,*obs('E'),*obs('T'),x['masks'][j],y['masks'][j]])
    if s<0:
        assert (x['N']==y['N'])==bool(length_equal)
        for n,p,u,S,V,W,T,active,m1,m2 in neg:
           if T>=h:continue
           A,B=(x,y)if active=='X'else(y,x)
           for trace in (A,B):
             assert trace['diag'][T,u]==(S,p)
             assert tuple(t for t,k in trace['corners'][T,u])==(V,W)
           assert (A['R'][S,p],B['R'][S,p],A['H'][T,u],B['H'][T,u])==(-1,0,0,-1)
           assert (B['marks'][S,p],A['marks'][T,u])==(m1,m2)
        continue
    t=diff[0]
    assert t>=0
    for j in sorted(x['E'][t]^y['E'][t]):
        name='X' if j in x['E'][t]else 'Y'
        A,B=(x,y)if name=='X'else(y,x)
        w=(t,j);ww=(t+1,j)
        assert j in B['E'][t+1]
        e=A['diag'][w];assert e==B['diag'][ww]
        assert A['corners'][w]==B['corners'][ww]
        diffR=B['R'][e]-A['R'][e];diffH=B['H'][ww]-A['H'][w]
        assert (diffR,diffH)in ((1,0),(0,1))
        pivot=e if diffR else w
        k,l,p,q=predecessor(A,B,pivot)
        g=pivot[0]-k[0];d=pivot[0]-l[0]
        if diffR:
           assert (A['R'][e],B['R'][e],A['H'][w],B['H'][ww])==(0,1,0,0)
           assert p in ('23','32') and q=='33' and B['marks'][e]=='11'
           assert A['marks'][e]in ('12','21','13','31')
        else:
           assert (A['R'][e],B['R'][e],A['H'][w],B['H'][ww])==(0,0,-1,0)
           assert ((p,q,g%2,d%2) in [('21','31',0,1),('12','13',1,0)])
           assert A['marks'][w]=='22' and B['marks'][ww]in ('13','31')
        def transport(prev,jump):
            return ('231' if jump%2 else '321')[int(prev)-1]
        def pair(c,z):
            return transport(c[0],g+z)+transport(c[1],d+z)
        assert pair(p,0)==A['marks'][pivot]
        assert pair(q,1-diffR)==B['marks'][e if diffR else ww]
        lines.append([a,b,t,j,name,*e,'R' if diffR else 'H',*k,*l,p,q,g,d,A['marks'][e],B['marks'][e],A['marks'][w],B['marks'][ww]])
 assert diff==[int(row[k])for k in ['diff_Eplus','diff_Tplus','diff_Eminus','diff_Tminus']]
 return diff,tr,lines
def generate(row):
 cert,evs=compare(row);diff,tr,lines=scan(row,cert,evs)
 a,b=row['X'],row['Y']
 return [a,b,len(a),*diff,*cert],[[a,b,*e]for e in evs],tr,lines
def main(dest):
 dest.mkdir(parents=True,exist_ok=True)
 rows=list(csv.DictReader(open(HERE/'negative.csv')))
 assert len(rows)==168
 out=[[],[],[],[]]
 for i,row in enumerate(rows):
    c,e,t,l=generate(row)
    out[0].append(c);out[1].extend(e);out[2].extend(t);out[3].extend(l)
 print('classes',len(out[0]),'equal length',sum(c[-1]for c in out[0]))
 print('first plus',min(c[3] for c in out[0]),max(c[3] for c in out[0]),'first minus T',min(c[6] for c in out[0]),max(c[6] for c in out[0]))
 print('onset',Counter(x[7]for x in out[3]),Counter(''.join(sorted(y[7]for y in out[3]if y[:2]==x[:2]))for x in out[0]))
 assert sum(c[-1] for c in out[0])==32
 assert Counter(x[7]for x in out[3])=={'R':186,'H':48}
 for name,h,g in zip(['class','negative_tiles','example','onset'],[
 'X Y N Eplus Tplus Eminus Tminus d0 splitter p0 w0 r0 u0 rank0 rankW0 p1 w1 r1 u1 rank1 rankW1 sameLength',
 'X Y n p w S V W T Rminus otherSource otherTarget',
 'X Y sign t EX EY TX TY preIX preIY',
 'X Y t pair earlier e_t e_pair cause prevA_t prevA_pair prevB_t prevB_pair earlyPrev latePrev gapA gapB earlyE lateE earlyW lateW'],out):
    with open(dest/(name+'.csv'),'w')as f:
       w=csv.writer(f,lineterminator='\n');w.writerow(h.split());w.writerows(g)
if __name__=='__main__':
 assert __debug__;main(Path(sys.argv[1]))
