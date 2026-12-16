"""Exploratory refinement for the conditional B2 test. No fitting."""
import sys,csv,math
from sensitivity import derivative
m=60.7
P=4*(1+1.5/25.)
q=P*m*m
d=q-125**2
w=125*.00407
exact=2+4*q*d/(d*d+w*w)
def fn(x):
    return 2*math.log(x)+math.log((P*x*x-125**2)**2+w*w)
rows=[]
for h in (1e-4,1e-5,1e-6,1e-7,1e-8):
    approx=derivative(fn,[m],h)[0]
    # Center variables analytically before numerical evaluation.
    def delta(s):return 2*s+math.log((d+q*math.expm1(2*s))**2+w*w)
    centered=(delta(h)-delta(-h))/(2*h)
    rows.append([h,exact,approx,abs(approx/exact-1),centered,abs(centered/exact-1)])
with open(sys.argv[1]+'/B2_refine.csv','w',newline='') as f:
    writer=csv.writer(f)
    writer.writerow(['h','exact','central','rel_err','centered','centered_rel_err'])
    writer.writerows(rows)
print('B2 trial, centered relative error at h=1e-8:',rows[-1][-1])
assert rows[-1][-1] < 1e-6
