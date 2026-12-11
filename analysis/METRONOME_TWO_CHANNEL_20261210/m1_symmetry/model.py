"""Seven parallel pendula and one horizontal support. Unforced small-angle modes."""
from pathlib import Path
import numpy as np
from scipy.linalg import eigh, eigvals

OUT = Path(__file__).resolve().parent / "results"
OUT.mkdir(exist_ok=True)
G = 9.81
M_X = 0.12 + 7*(0.13 + 0.019 + 0.0086)
ARM = 0.0086*0.027 - 0.019*0.025
INERTIA = 0.0086*0.027**2 + 0.019*0.025**2
RHO = ARM / np.sqrt(M_X*INERTIA)
F0 = np.sqrt(-ARM*G/INERTIA)/(2*np.pi)
FX = np.sqrt(G/0.35)/(2*np.pi)
DRAG = np.diag([0.047]+[2.4e-6/INERTIA]*7)
# Mass-scaled basis order X, t, A1..A3, B1..B3.
I8 = np.eye(8)
PLUS = (I8[:,2:5] + I8[:,5:8])/np.sqrt(2)
ODD = (I8[:,2:5] - I8[:,5:8])/np.sqrt(2)
EVEN = np.column_stack([I8[:,:2], PLUS])
GENERIC = (0.96,1.,1.04)

def matrices(gain=1., delta=0., triplet=GENERIC, board=FX, central=1.2*F0):
    w = F0*np.asarray(triplet)
    fs = np.r_[board,central,(1+delta)*w,(1-delta)*w]
    mass = np.eye(8)
    mass[0,1:] = mass[1:,0] = gain*RHO
    stiffness = np.diag((2*np.pi*fs)**2)
    return mass, stiffness

def modes(mass, stiffness, basis=I8):
    vals, vec = eigh(basis.T@stiffness@basis, basis.T@mass@basis)
    return np.sqrt(vals)/(2*np.pi), basis@vec

def damped_poles(mass, stiffness):
    z = np.zeros_like(mass)
    generator = np.block([[z,I8],[-np.linalg.solve(mass,stiffness),
                                   -np.linalg.solve(mass,DRAG)]])
    poles = eigvals(generator)
    return sorted(poles[poles.imag>0], key=lambda p:p.imag)

def transfer(mass, stiffness):
    # Two sector-local generalized torque inputs A2,B2; one displacement at two frequencies.
    response = []
    for f in F0*np.array([0.98,1.02]):
        om = 2*np.pi*f
        D = stiffness - om**2*mass + 1j*om*DRAG
        response.append(np.linalg.solve(D,I8[:,[3,6]])[0,:])
    return np.array(response)
