"""Replay the 64 mechanisms. Reconstruct the physical response to changes at M and R."""
import csv,sys
from pathlib import Path
from collections import Counter
from itertools import product
assert __debug__
T=Path(sys.argv[1]);D=Path(sys.argv[2]);D.mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(T/'base/code'));import vtorus as v
L=32;W=2**L-1;O=13
def bit(i,j):return 1<<((i+O)%L+L*((j+O)%L))
def sample(s,u,v):
    s=s.replace('u',str(u)).replace('v',str(v))
    return tuple(sum(bit(i%4,i//4)for i,c in enumerate(s)if int(c)&b)for b in (1,2))
def label(z,h):return int(bool(z[0]&h))+2*int(bool(z[1]&h))
def change(z,h,b):return ((z[0]&~h)|(h if b&1 else 0),(z[1]&~h)|(h if b&2 else 0))
def rows(z):return tuple(tuple(w>>(L*j)&W for j in range(L))for w in z)
def grid(z):return tuple(sum(r<<(j*L)for j,r in enumerate(w))for w in z)
A=sum(1<<(L*j)for j in range(L));B=A<<(L-1);F=(1<<(L*L))-1
def up(x):return (x>>L)|((x&W)<<((L-1)*L))
def down(x):return ((x<<L)&F)|(x>>((L-1)*L))
def op(x,m):
    a,b=up(x),down(x)
    c,d=((x&~B)<<1)|((x&B)>>(L-1)),((x&~A)>>1)|((x&A)<<(L-1))
    w=c|d
    lo=a^b^c^d;hi=a&b^c&d^(a^b)&(c^d)
    return (lo&~hi if m==1 else lo^hi)&~(up(w)|down(w))
def step(z,s,m):
    p,x=z[::s]
    return (x,p^op(x,m))[::s]
def trace(z,s,m,n,verify=False):
    o=[z]
    for t in range(n):
        b=step(z,s,m)
        assert step(b,-s,m)==z
        if verify:assert grid(v.step(rows(z),s,L,m))==b
        o.append(b);z=b
    return o
def write(name,heads,rows):
    with (D/(name+'.csv')).open('w',newline='')as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(heads.split());w.writerows(rows)
def join(seq):return ''.join(map(str,seq))
def flatcode(seq):return int(len(set(seq))==1)
def analyse():
    summary=[];ret=[];repair=[];period=[]
    for r in csv.DictReader(open(T/'data/verify/verified.csv')):
        i,m,s,t,k,mx,my,rx,ry=[int(r[h])for h in 'id mode sign t delay mx my rx ry'.split()]
        h=t+k;M=bit(mx,my);R=bit(rx,ry)
        Q=[trace(sample(r['grid'],u,w),s,m,h+32,True) for u,w in product((1,2),repeat=2)]
        assert join(label(q[t],M)for q in Q)==r['med_colors']
        orig=[label(q[h],R)for q in Q]
        f=[int(bool(op(q[h-1][::s][1],m)&R)) for q in Q]
        assert join(f)==r['native_flips']
        prev=[int(bool(q[h-1][::s][0]&R))for q in Q]
        final=[int(bool(q[h][::s][1]&R))for q in Q]
        assert all((a^b)==c for a,b,c in zip(prev,f,final))
        hold=next((l for l in range(33) if any(label(q[h+l],R)!=orig[0]for q in Q)),33)
        gap=next((j for j in range(h,-1,-1) if len({label(q[j],R) for q in Q})>1),-1)
        for l in range(33):
            period.append((i,s,l,join(label(q[h+l],R)for q in Q)))
        interventions=[];trans=[];robust=0
        for c in range(4):
            Z=[trace(change(q[t],M,c),s,m,k)for q in Q]
            a=[int(bool(op(q0[-2][::s][1],m)&R)) for q0 in Z]
            assert flatcode(a)
            b=[label(q0[-1],R)for q0 in Z]
            interventions.append(join(b));trans.append(a[0])
            robust+=1-flatcode(b)
        assert join(trans)in ('0001','1110')
        summary.append((i,m,s,t,h,join(orig),join(prev),join(f),join(final),flatcode(orig),flatcode(prev),hold,gap,robust,join(trans),*interventions,int(all(Q[u][h]!=Q[v][h]for u,v in [(0,3),(1,2)]))))
        for j in range(t):
            same=[];gates=[];active=[];prectrl=[];nctrl=[];clamp_ok=[]
            for a,q in enumerate(Q):
                Y=[trace(change(q[j],R,c),s,m,h-j) for c in range(4)]
                med=[int(label(y[t-j],M)==3)for y in Y]
                vals=[label(y[-1],R)for y in Y]
                resp=[int(bool(op(y[-2][::s][1],m)&R))for y in Y]
                control=[]
                for w in range(4):
                    test=[trace(change(y[t-j],M,w),s,m,k)for y in Y]
                    control.append(join(label(z[-1],R)for z in test))
                same.append(int(all(vv==orig[a]for vv in vals)))
                gates.append(1-flatcode(med));active.append(1-flatcode(resp))
                prectrl.append(all(len(set(z))>1 for z in control))
                causal=same[-1] and gates[-1] and active[-1] and prectrl[-1]
                clamp_ok.append(int(causal))
                repair.append((i,m,s,j,a,orig[a],join(med),join(resp),join(vals),same[-1],*control,int(causal)))
            ret.append((i,s,j,sum(same),sum(gates),sum(active),sum(prectrl),sum(clamp_ok)))
    write('primary','id mode sign tM T colors old_bit flips new_bit flat flat_old hold first_back_difference n_clamps_unflat f_map m0 m1 m2 m3 active_orders_survive',summary)
    write('dwell','id sign lag R',period)
    write('perturb','id mode sign disturbance input_code natural_target M_indicator response all_R restored m0 m1 m2 m3 causal',repair)
    write('events','id sign disturbance nrestore nsense naction nintervention ncausal',ret)
    for s in (1,-1):
        rows=[r for r in summary if r[2]==s]
        print(s,'natural',Counter(r[5]for r in rows),'flat',[(r[0],r[11],r[12],r[13])for r in rows if r[9]])
        print('all',Counter((r[3],r[7])for r in ret if r[1]==s))
        print('individual',Counter((r[9],r[-1])for r in repair if r[2]==s))
if __name__=='__main__':analyse()
