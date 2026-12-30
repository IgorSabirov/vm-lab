"""Original ADD_Nash input and two orthogonal control contrasts. No fitted coefficients in the original run."""
import os,sys,csv
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
from mechanics import orbit
from quantum import board
import numpy as np
dest=Path(sys.argv[1])
s=4.24691002819
def save(f,h,v):
    with (dest/(f+'.csv')).open('w')as file:
        out=csv.writer(file,lineterminator='\n');out.writerow(h.split());out.writerows(v)
q=[]
for L in [32,48]:
    for sign in (1,-1):
        for j,g in [(1,.5),(0,.5),(1,0)]:
            r=board(L,s*sign,j,g)
            if j*g==0:assert abs(r[6]-r[7])<1e-10
            q.append(r)
save('q7','L s J g n_same n_other P_same P_other TV trace_distance',q)
assert np.ptp([r[6]for r in q[::3]])<1e-8
assert np.ptp([r[7]for r in q[::3]])<1e-8
ps,pd=q[6][6:8]
ref=next(r for r in csv.DictReader(open('ref/Q7.csv'))if r['L']=='48'and r['s'].startswith('4.246'))
assert abs(ps-float(ref['P1_same']))<1e-10 and abs(pd-float(ref['P1_other']))<1e-10
raw=np.genfromtxt('ref/refined.csv',delimiter=',',skip_header=1)
p=[]
for m in [6,3,0]:
    y=orbit(m,step=.0045,tol=1e-12)
    err=max(abs(y-raw[:,m+1]))
    assert err<1e-7
    print(m,err,flush=True)
    p.extend([m,i+1,t,raw[i,m+1],abs(t-raw[i,m+1])]for i,t in enumerate(y))
save('mechanical','m tick time_s ref_s abs_error_s',p)
a,b,c=(p[37+64*k][2] for k in range(3))
mix=(a-b)/(c-b)
assert 0<mix<1
cases=[]
for label,weights in [('++',[1,0,0,0]),('+-',[0,1,0,0]),('-+',[0,0,1,0]),('--',[0,0,0,1]),('matched_mean',[0,1-mix,0,mix])]:
    t=np.dot(weights,[a,b,b,c]);q=np.dot(weights,[ps,pd,pd,ps])
    cases.append([label,*weights,t,q,(t-a)*1000,100*(q-ps)])
save('contrasts','prep pp pm mp mm T38 P1 dt_ms dP_pp',cases)
assert abs(cases[4][-2])<1e-9 and cases[3][-1]==0
avg=[]
for r in csv.DictReader(open('ref/example.csv')):
    from fractions import Fraction
    C=float(Fraction(r['C']))
    t=(a+2*b+c+C*(a-2*b+c))/4
    q=(ps+pd+C*(ps-pd))/2
    assert abs(t-float(r['T38']))<1e-7 and abs(q-float(r['P1']))<1e-10
    avg.append([r['code'],C,t,q])
save('avg','word C T38 P1',avg)
print('means',avg[0],avg[1]);print('matched',cases[4])
