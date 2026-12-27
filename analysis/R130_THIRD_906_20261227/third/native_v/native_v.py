"""Finite checks for Vlasov C0E1^II and C0E1,2^II, square periodic lattice.
Usage: python3 -B native_v.py OUTDIR
No dependencies. The two-input trajectory is evolved before any diagnostic omissions.
The length, location, phases and outcomes are exploratory, not a preregistered search.
"""
from itertools import product
from pathlib import Path
import csv, json, sys
if not __debug__:
    raise RuntimeError("Run without -O")
if len(sys.argv)!=2:
    raise SystemExit(__doc__)
out=Path(sys.argv[1])
out.mkdir(parents=True,exist_ok=True)

def pulse(n,x,y,dx,dy):
    r=[((x+j*dx)%n,(y+j*dy)%n) for j in range(3)]
    return (set(r[:2]),set(r[1:]))
def combine(*parts):
    return (set().union(*(p[0] for p in parts)),set().union(*(p[1] for p in parts)))
def move(s,n,k,sign=1):
    a,b=s if sign==1 else s[::-1]
    side={};diag=set()
    for x,y in b:
        for i in (-1,1):
            h=(x+i)%n
            for p in ((h,y),(x,(y+i)%n)):
                side[p]=side.get(p,0)+1
            diag.update(((h,(y-1)%n),(h,(y+1)%n)))
    v=b,a^{p for p,c in side.items() if c<=k and p not in diag}
    return v if sign==1 else v[::-1]
def read(s,x,y):
    return int((x,y) in s[0])+2*int((x,y) in s[1])
def compact(s):
    return ' '.join(f'{x},{y}={read(s,x,y)}' for x,y in sorted(s[0]|s[1]))
def sample(s,n,y):
    m=n//2
    return ''.join(str(read(s,x,r%n)) for r in range(y-1,y+2) for x in range(m-1,m+2))
def save(name,rows):
    with (out/name).open('w',newline='',encoding='utf8') as f:
        csv.writer(f,lineterminator='\n').writerows(rows)

# Predicted three pulses during the separated interval. Direction is increasing x
# except for the second signal. Formula follows from their exact single translations.
def three(n,d,t):
    return (pulse(n,t-6,0,1,0),pulse(n,6-t,n-2,-1,0),pulse(n,t-6+2*d,n-2,1,0))
def initial(n,d):
    return (pulse(n,-6,0,1,0),pulse(n,d,-7+d,0,1))
def snapshot(n,k,d,target,trace):
    A,B=initial(n,d)
    s0=combine(A,B)
    path=[s0];back=[s0]
    for j in range(target):
        s=move(path[-1],n,k)
        b=move(back[-1],n,k,-1)
        assert move(s,n,k,-1)==path[-1] and move(b,n,k)==back[-1]
        assert move(path[-1][::-1],n,k,-1)==s[::-1]
        path.append(s);back.append(b)
    if n==16:
        for t in range(-target,target+1):
            v=path[t] if t>=0 else back[-t]
            trace.append((n,k,d,t,len(v[0]|v[1]),compact(v)))
    return path
def run():
    summary=[['L','d','t_read','t_output','free_from','free_through','north_s','south_s','s_E1_t8','s_E12_t8','s_E1_north_tout','s_E1_south_tout']]
    omission=[['L','d','u','v','w','north_neighborhood','south_neighborhood','north_s','south_s']]
    initial_control=[['L','d','A','B','north_s','south_s']]
    trace=[['L','rule_k','d','t','nonempty','all_nonzero_cells_x_y_s']]
    count=0
    for n in range(16,130,2):
        m=n//2
        T=m+5
        for d in (-1,0):
            path=snapshot(n,2,d,T+1,trace)
            alt=snapshot(n,1,d,T+1,trace)
            count+=1
            for t in range(8,m+4):
                p=three(n,d,t)
                assert path[t]==combine(*p)
                assert len(path[t][0]|path[t][1])==9
            assert len(alt[8][0]|alt[8][1])!=9
            assert all(read(s,m,n-3)==0 for s in path[:T+1])
            assert read(path[T],m,n-2)==3
            assert read(path[T],m-1,n-2)==1-d
            assert read(path[T],m+1,n-2)==1
            P=read(path[T+1],m,n-3)
            Q=read(path[T+1],m,n-1)
            assert P==2*(1+d) and Q==0
            summary.append((n,d,T,T+1,8,m+3,P,Q,len(alt[8][0]|alt[8][1]),len(path[8][0]|path[8][1]),read(alt[T+1],m,n-3),read(alt[T+1],m,n-1)))
            for i,j in product((0,1),repeat=2):
                s=combine(*(v for v,present in zip(initial(n,d),(i,j)) if present))
                for t in range(T+1):
                    s=move(s,n,2)
                p,q=read(s,m,n-3),read(s,m,n-1)
                assert (p,q)==(P*i*j,0)
                initial_control.append((n,d,i,j,p,q))
            # Drop whole components at t=8, after the unperturbed run, for diagnostics.
            for u,v,w in product((0,1),repeat=3):
                s=combine(*(sig for sig,keep in zip(three(n,d,8),(u,v,w)) if keep))
                for t in range(8,T):s=move(s,n,2)
                if u*v*w: assert s==path[T]
                y=move(s,n,2)
                p,q=read(y,m,n-3),read(y,m,n-1)
                assert (p,q)==(2*(1+d)*v*w,2*(1+d)*(1-u)*v*w)
                omission.append((n,d,u,v,w,sample(s,n,n-3),sample(s,n,n-1),p,q))
    save('summary.csv',summary);save('trace16.csv',trace)
    save('omissions.csv',omission);save('initial_control.csv',initial_control)
    open_summary={'periodic_square_even_side':[16,128,2],'side_count':count//2,
        'phases_per_side':2,'unperturbed_starts_per_rule':count,'native_rules':[1,2],
        'forward_inverse_and_swapped_reverse_checked':True,
        't0_control_rows':len(initial_control)-1,'t8_control_rows':len(omission)-1}
    print(json.dumps(open_summary,indent=2))
if __name__=='__main__':run()
