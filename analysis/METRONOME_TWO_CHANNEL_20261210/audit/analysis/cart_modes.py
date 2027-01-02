"""Small-angle linear cart. Angles start from rest, as in the two examples."""
from pathlib import Path
import csv
import numpy as np
from scipy.linalg import eig

def modes(M,m,b,theta1,theta2,t):
    # State is (S, Sdot, Xdot). Length is one metre.
    w2=9.81
    A=np.array([[0,1,0],[-w2*(1+2*m/M),0,2*b/M],[m*w2/M,0,-b/M]])
    vals,V=eig(A)
    initial=np.array([theta1+theta2,0,0])
    c=np.linalg.solve(V,initial)
    j=np.argmax(vals.imag)
    gamma=-vals[j].real
    amplitude=2*abs(V[0,j]*c[j])
    antisymmetric=abs(theta1-theta2)
    return dict(M=M,m=m,b=b,time_s=t,gamma=gamma,oscillatory_amplitude=amplitude,
                antisymmetric_amplitude=antisymmetric,envelope_ratio=np.exp(-gamma*t),
                envelope_crossover_s=np.log(amplitude/antisymmetric)/gamma)
if __name__=='__main__':
    rows=[modes(10,.1,.4,.2,.201,80),modes(2,.2,2,.25,.251,36)]
    with Path(__file__).with_name('cart_modes.csv').open('w') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
