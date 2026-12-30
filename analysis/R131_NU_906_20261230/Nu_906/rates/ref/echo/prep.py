"""Test A, and inputs of C. Columns are exact Gaussian-integer vectors."""
import os,sys,itertools,csv,json
sys.path.insert(0,os.getcwd())
from pathlib import Path
from fractions import Fraction as R
from concurrent.futures import ProcessPoolExecutor
from law import norm,add,mul,conj,E,O,Ring
from color import edges,events,local
from color24 import Named,WORDS,DEN,flags

OUT=Path('../results')
def write(k,h,rows):
    with (OUT/(k+'.csv')).open('w',newline='')as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(h.split());w.writerows(rows)
def mask(b,idx):
    return b*(1,4,5)[idx-1]
def advance(st,move,first):
    u={}
    for z,(a,b,h) in st.items():
        for y,c in move(z):
            l,r,k=u.get(y,(O,O,0))
            u[y]=add(l,mul(c,a)),add(r,mul(c,b)),k+norm(c)*h
    if first:
        u={z:(l,r,norm(add(l,(-r[1],r[0])))) for z,(l,r,_) in u.items()}
    return {z:v for z,v in u.items() if v!=(O,O,0)}
def measure(st,base,flag):
    nx=ny=h=xx=yy=f=0;tot=ip=O
    for z,(a,b,u) in st.items():
        x=norm(a);y=norm(b);t=mul(conj(a),b)
        nx+=x;ny+=y;h+=u;tot=add(tot,t)
        if flag(z):
            xx+=x;yy+=y;f+=u;ip=add(ip,t)
    assert nx==ny==base and tot==O and h==2*base
    mix=R(xx+yy,2*base);re=R(ip[0],base);im=R(ip[1],base)
    assert re*re+im*im<=R(xx*yy,base*base)
    res=[mix-im,mix+im,mix+re,mix-re,mix,R(f,2*base),R(xx,base),R(yy,base)]
    assert all(0<=v<=1 for v in res)
    return [*res,re,im,len(st)]
def calc(job):
    small,w,cut,d,law,pair=job
    if small:
        r=Ring(w);den=r.D
        def init(t):
            return tuple((j,mask(b,t) if j==cut else b)for j,b in r.start)
        def move(z):
            for y,a,_ in edges(r,z,law,d): yield y,a
        def flag(z):return any(events(z))
    else:
        r=Named(WORDS[w],cut);den=DEN
        def init(t):
            names,b=r.init
            return names,b[:cut]+bytes([(b[cut]&48)|mask(b[cut]&15,t)])+b[cut+1:]
        def move(z):return r.edges24(z,law,d)
        def flag(z):return flags(z[1])[2]>0
    i,j=map(int,pair)
    st={init(i):(E,O,1),init(j):(O,E,1)}
    rows=[];base=1
    for n in range(9+int(d<0)):
        # Active geometry is invariant under I, so reverse pre-I is read just after I.
        if n:
            st=advance(st,move,n==1);base*=den**2
        if n or d>0:
            j=n-int(d<0)
            m=measure(st,base,flag)
            rows.append((w,cut,d,law,pair,j,*m))
    return rows
def check(rows):
    p={r[:6]:r[6:]for r in rows}
    for (w,c,d,l,pair,j),v in p.items():
        u=p[w,c,d,'minus',pair,j]
        if l=='solo':
            assert v[0]==u[1] and v[1]==u[0] and v[2:5]==u[2:5] and v[6:9]==u[6:9] and v[9]==-u[9]
    return p
def report(rows,small):
    p=check(rows)if small else {r[:6]:r[6:] for r in rows}
    h='word cut sign law pair j pi2 minus_pi2 zero pi mixture dephased_pi2 first second overlap_re overlap_im n_states'
    write('prep4' if small else 'prep24',h,rows)
    out=[]
    for w in (['small'] if small else 'AB'):
        for d,pair in itertools.product([1,-1],['12','13','23'] if small else ['23']):
            keys=[(x,c,s,t,j)for (x,c,s,l,t,j)in p if l=='minus' and (small or x==w) and s==d and t==pair and j>0]
            for label,l1,m1,l2,m2 in [('Q_minus_VQ_i','solo',0,'minus',0),('Q_minus_VQ_real','solo',2,'minus',2),('VQ_i_minus_conjugate','minus',0,'minus',1),('VQ_i_minus_dephased','minus',0,'minus',5)]:
                diff=[]
                for x,c,s,t,j in keys:
                    a=p[x,c,s,l1,t,j][m1];b=p[x,c,s,l2,t,j][m2]
                    if a!=b:diff.append((abs(a-b),x,c,j,a,b))
                big=max(diff)if diff else (0,'','','','','')
                out.append([w,d,pair,label,len(keys),len(diff),min((z[3]for z in diff),default=''),*big])
    write('prep4_stats' if small else 'prep24_stats','group sign pair comparison N changed first_j absmax word cut j left right',out)
    print('Small' if small else 'Full',len(rows),flush=True)
    for r in out:
        if r[2]=='23' and r[3] in ('VQ_i_minus_conjugate','Q_minus_VQ_i'):print(*r,flush=True)
if __name__=='__main__':
    with ProcessPoolExecutor(int(os.getenv('PREP_WORKERS','3')))as pool:
        jobs=itertools.product([True],[''.join(x) for x in itertools.product('12',repeat=4)],[0],[1,-1],['solo','minus'],['12','13','23'])
        rows=[r for t in pool.map(calc,jobs)for r in t];report(rows,True)
        jobs=itertools.product([False],'AB',range(24),[1,-1],['minus','plus','S','solo'],['23'])
        rows=[r for t in pool.map(calc,jobs)for r in t];report(rows,False)
