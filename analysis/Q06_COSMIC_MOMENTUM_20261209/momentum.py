"""Intrinsic Q06 measure and one explicitly chosen isotropic, decoupled embedding."""
import numpy as np
from scipy.special import expit, gammainc, roots_laguerre
from scipy.optimize import brentq

G = 2
BETA = 1.
HBAR = 6.582119569e-16  # eV s
MPL = 2.43532346e27     # reduced Planck mass in eV
RHO100 = 3 * (HBAR * 1.e5 / 3.085677581491367e22 * MPL)**2
OMEGA = .12

def ring(theta):
    return expit(-2 * BETA * np.sin(theta / 2))

def shape(y):
    return ring(np.pi * gammainc(3, y))

def occupation(y):
    return np.exp(-y) * shape(y)

def quadrature(order=96):
    y, w = roots_laguerre(order)
    return y, G/(2*np.pi**2) * w * y**2 * shape(y)

def scale(mass):
    y, w = quadrature()
    target = OMEGA * RHO100
    guess = (target / (mass * w.sum()))**(1/3)
    def residual(r):
        Q = guess*r
        return Q**3 * (w @ np.hypot(mass, Q*y)) / target - 1
    return guess * brentq(residual, .99, 1.01, xtol=1e-15)

def moments(order):
    y,w = roots_laguerre(order)
    return [float(w @ (y**n*shape(y))) for n in (2,3,4)]
