"""Finite energy/charge identifiability controls with analytic reference solutions."""
import json
import math
from scipy.integrate import quad, solve_ivp

F_NU=5.25/10.75
WIDTH=.15


def energy_control(centre,rate):
    # u is a dimensionless clock. A normalized electromagnetic Gaussian pulse is
    # injected on [-8,8]. Relaxation switches off at u=0. Capacities are fixed.
    def pulse(u):
        return math.exp(-.5*((u-centre)/WIDTH)**2)/(math.sqrt(2*math.pi)*WIDTH)
    def integrate(initial,lo,hi,active):
        def rhs(u,y):
            em,nu=y
            transfer=active*(F_NU*(em+nu)-nu)
            return [pulse(u)-transfer,transfer]
        return solve_ivp(rhs,(lo,hi),initial,rtol=1e-10,atol=1e-13,max_step=.03).y[:,-1]
    left=integrate([0.,0.],-8,0,rate)
    em,nu=integrate(left,0,8,0.)
    expected=F_NU*quad(lambda u:pulse(u)*(-math.expm1(rate*u)),-8,0,epsabs=1e-13)[0]
    assert abs(em+nu-1)<2e-10 and abs(nu-expected)<2e-10 and nu>=0 and em>=0
    return dict(pulse_centre=centre,relaxation_rate=rate,em=em,nu=nu,nu_analytic=expected)


def main():
    rows=[energy_control(t,g) for t in (-2.,0.,2.) for g in (0.,1.,20.)]
    # Two equal-energy conjugate final states. B is in units of one net charge per decay.
    charges=[]
    for asym in (-.6,0.,.6):
        probabilities=((1+asym)/2,(1-asym)/2)
        charges.append(dict(asym=asym,energy=sum(probabilities),net_B=probabilities[0]-probabilities[1]))
    xi=(.19991342499351084/7.4)**.25
    q=7.
    m_fit=.68+.41*math.log(1.32+q)
    s_over_ngamma=(math.pi**4/(45*1.202056903159594))*(2+(7/8)*6*(4/11))
    print(json.dumps(dict(energy=rows,charge=charges,xi=xi,mass_fit=m_fit,mass_one_loop=q**(2/9),
                          visible_s_per_photon_instant=s_over_ngamma,
                          baryon_yield_from_eta_gamma=6.1e-10/s_over_ngamma,
                          required_eta_gamma_ratio={str(r):r*.12/.02242/(m_fit*xi**3) for r in (.01,.05,.1)}),indent=2))


if __name__=='__main__':
    main()
