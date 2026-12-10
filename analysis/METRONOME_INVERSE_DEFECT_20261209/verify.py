"""Stationary and reset checks in units m=M=k_B=T=1. Requires NumPy and SciPy."""
import numpy as np
from scipy.linalg import block_diag, expm, solve_continuous_lyapunov

def full_cov(s, h, board_noise, reciprocal=False, K=0.05, k=1., gamma=0.2):
    stiffness = np.array([[k,s,-h if reciprocal else 0.],
                          [s,k,-h if reciprocal else 0.],
                          [-h,-h,K]])
    eye = np.eye(3)
    drift = np.block([[np.zeros((3,3)),eye],[-stiffness,-gamma*eye]])
    assert np.max(np.linalg.eigvals(drift).real) < 0
    diffusion = np.diag([0,0,0,2*gamma,2*gamma,board_noise])
    cov = solve_continuous_lyapunov(drift, -diffusion)
    np.testing.assert_allclose(drift@cov+cov@drift.T, -diffusion, atol=1e-10)
    if reciprocal:
        np.testing.assert_allclose(cov, block_diag(np.linalg.inv(stiffness),eye), atol=1e-10)
    return cov

for s in np.linspace(-0.8,0.8,9):
    for board_noise in [0.,0.4]:
        C = full_cov(s, 1, board_noise)
        np.testing.assert_allclose(C[0,1], -s/(1-s*s), atol=1e-11)
        power = C[0,5]+C[1,5]
        np.testing.assert_allclose(power, .2*C[5,5]-board_noise/2, atol=1e-10)
        np.testing.assert_allclose(C[2,5], 0, atol=1e-11)
        print('one-way',s,board_noise,'power',power,'P2',C[5,5])

# Equilibrium reciprocal coupling, board alone keeps its preparation at reset.
# For k=1, at s=0 and fixed X, u and v have means hX and unit conditional variance.
h, K = .1, .05
base = full_cov(0, h, .4, reciprocal=True)
for old in [-.5, 0, .5]:
    old_cov = full_cov(old, h, .4, reciprocal=True)
    var_x = old_cov[2,2]
    analytic_var = 1/(K-2*h*h/(1+old))
    np.testing.assert_allclose(var_x, analytic_var)
    conditional_reset_force = -h*h*(var_x-base[2,2])
    expected_force = {-.5: -2/3, 0: 0., .5: 2/33}[old]
    np.testing.assert_allclose(conditional_reset_force, expected_force, atol=1e-12)
    print('reciprocal',old,'X2',var_x,'calibrated reset force',conditional_reset_force,
          'equilibrium (u+v)P',old_cov[0,5]+old_cov[1,5])

# Sudden reset s -> 0 with original fast coordinates retained, then held at s=0.
G = .2
k = 1.
omega = np.sqrt(k-G**2/4)
A0 = np.array([[0,1],[-k,-G]])
for old in [-.5,.5]:
    uv = -old/(k*k-old*old)
    for t in (0., .5,1.,2.,6.):
        E = expm(A0*t)
        actual = (E@np.diag([uv,0.])@E.T)[0,0]
        r = np.exp(-G*t/2)*(np.cos(omega*t)+G/(2*omega)*np.sin(omega*t))
        np.testing.assert_allclose(actual, r*r*uv, atol=1e-12)
        print('fast memory', old,t,'minus uv',-actual)

# Fixed support PSD, weak readout and velocity-kick phase convention.
G = .2
def spec(k, nu):
    return 2*G / ((k-nu**2)**2+(G*nu)**2)
ratio = spec(1,1)/spec(3,1)
np.testing.assert_allclose(ratio,101)
print('clamped force spectral ratio',ratio)
eps = 1e-6
for phi in (0.,.31,1.,1.4):
    q,v = np.cos(phi),-np.sin(phi)
    central = (np.arctan2(-(v+eps),q)-np.arctan2(-(v-eps),q))/(2*eps)
    np.testing.assert_allclose(central,-np.cos(phi),atol=1e-9)
print('velocity kick phase derivative verified')
