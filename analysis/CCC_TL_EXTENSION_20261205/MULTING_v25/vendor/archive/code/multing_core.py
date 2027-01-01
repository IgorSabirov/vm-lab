"""
multing_core.py

Canonical implementation of the MULTING (Multi-Tier Newtonian Gravity)
force law and H(z) construction, as described in:

    Buckholtz, T.J. (2026). "Multi-Tier Newtonian Gravity: A Cosmic-Node-
    Based Alternative to LCDM for the Hubble Tension."

All numerical constants below are also listed, with their provenance,
in assumptions.yaml in this same directory. That file is the single
source of truth for *values*; this file is the single source of truth
for the *functions* that use them. If the two ever disagree, treat
assumptions.yaml as authoritative and file it as a bug in this module.

Units: SI throughout internally (kg, m, s, J), except where a function
name says otherwise (e.g., *_kev, *_kms).
"""

import numpy as np
from scipy.integrate import cumulative_trapezoid

# ---------------------------------------------------------------------------
# Unit conversions
# ---------------------------------------------------------------------------
MSUN_TO_KG = 1.98847e30
MPC_TO_M = 3.08567758e22
KEV_TO_J = 1.602176634e-16
KMSMPC_TO_SI = 3.24077929e-20   # (km/s/Mpc) -> (1/s)
GYR_TO_S = 3.15576e16

# ---------------------------------------------------------------------------
# Fixed physical / cosmological constants
# ---------------------------------------------------------------------------
G = 6.674e-11
c = 299792458.0

# Flat LCDM comparison parameters (Planck 2018), used ONLY for the extant
# LCDM benchmark curve and for E(z) inside MULTING's own scaling laws.
Om_planck = 0.315
OL_planck = 0.685
H0_planck_si = 67.4 * KMSMPC_TO_SI

# ---------------------------------------------------------------------------
# MULTING scaling-law parameters (Sec. II.C of the paper)
# ---------------------------------------------------------------------------
M0_kg = 1.193082e45          # node mass normalization, M(z=0)
d0_m = 45.0 * MPC_TO_M        # node-pair separation normalization, d(z=0)
T0_keV = 3.7163                # temperature normalization (recalibrated; see paper Sec. II.C)
mu_mol = 0.6                   # mean molecular weight
m_proton = 1.67262192e-27      # proton mass (kg)

T_piv_keV = 2.27
Mgas_piv_kg = 2.28e13 * MSUN_TO_KG
z_piv = 0.25
B_real = 2.24                  # Ramos-Ceja et al. 2025 Mgas-T slope
C_real = -1.00                 # Ramos-Ceja et al. 2025 redshift-evolution exponent

rho_crit0 = 3.0 * H0_planck_si**2 / (8.0 * np.pi * G)

# Accretion-correction parameters (Sec. II.D)
f_merge = 0.25
f_coh = 1.0 / 3.0


# ---------------------------------------------------------------------------
# Scaling laws
# ---------------------------------------------------------------------------
def Efun(z, Om=Om_planck, OL=OL_planck):
    """Dimensionless LCDM expansion function E(z) = H(z)/H0."""
    return np.sqrt(Om * (1.0 + z) ** 3 + OL)


def M_of(z):
    """Node mass M(z), theoretical power-law scaling (kg)."""
    return M0_kg * (1.0 + z) ** (-1.1)


def T_keV_of(z):
    """Cluster temperature T_X(z) via self-similar mass-temperature scaling (keV)."""
    return T0_keV * (M_of(z) / M0_kg) ** (2.0 / 3.0) * Efun(z) ** (2.0 / 3.0)


def Mgas_of(z):
    """ICM gas mass M_gas,X(z), fit to real X-ray data (Ramos-Ceja et al. 2025) (kg)."""
    return Mgas_piv_kg * (T_keV_of(z) / T_piv_keV) ** B_real * (Efun(z) / Efun(z_piv)) ** C_real


def k_of(z):
    """Total ICM thermal energy k_X(z) = (3/2) N_particles * k_B*T (J)."""
    return 1.5 * (Mgas_of(z) / (mu_mol * m_proton)) * (T_keV_of(z) * KEV_TO_J)


def rho_crit(z):
    """Critical density rho_crit(z) (kg/m^3), using the Planck E(z)."""
    return rho_crit0 * Efun(z) ** 2


def R_of(z):
    """Cluster radius r_X(z) (m), from M(z) and rho_crit(z) at overdensity 500."""
    return (3.0 * M_of(z) / (4.0 * np.pi * 500.0 * rho_crit(z))) ** (1.0 / 3.0)


def d_of(z):
    """Node-pair separation d(z) == s(z) (m). Called 's' in the paper's kinematic sections."""
    return d0_m * (1.0 + z) ** (-1.0)


# ---------------------------------------------------------------------------
# Force law (Sec. II.A/II.C)
# ---------------------------------------------------------------------------
def forces(z, beta_1, beta_2):
    """
    Returns (F0, F1, F2): the tier-0 (monopole-order, inverse-square), tier-1
    (dipole-order, inverse-cube) and tier-2 (quadrupole-order,
    inverse-fourth-power) force terms (N). All three are angularly isotropic;
    the multipole names denote the order of the distance dependence only.
    F0 is attractive (negative); F1, F2 carry their own signs as defined
    in the paper (F1 is repulsive when subtracted in addot_over_a below).
    """
    M, R, k, d = M_of(z), R_of(z), k_of(z), d_of(z)
    F0 = (-G) * M * M / d ** 2
    F1 = beta_1 * (-G) * 2.0 * M * (k / c ** 2) * (R / d) / d ** 2
    F2 = beta_2 * (-G) * (k / c ** 2) ** 2 * (R * R / d ** 2) / d ** 2
    return F0, F1, F2


def Hlcdm_si(z):
    """Flat LCDM (fixed Planck) H(z) in SI (1/s). Used only as an input
    to the accretion correction's infall velocity scale, and as the
    extant LCDM benchmark curve."""
    return H0_planck_si * Efun(z)


def m_dot(z):
    """Mass accretion rate (kg/s)."""
    return 1.1 * Hlcdm_si(z) * M_of(z)


def v_infall(z):
    """Characteristic infall velocity (m/s)."""
    return np.sqrt(G * M_of(z) / R_of(z))


def dv_coh(z):
    """Coherent velocity contribution to the accretion correction (m/s)."""
    return f_coh * f_merge * v_infall(z)


def F_accretion(z):
    """Non-isotropic mass-accretion force correction (N). Sec. II.D."""
    return m_dot(z) * dv_coh(z)


def addot_over_a(z, b1, b2):
    """
    Specific force term used to build H(z): (F_total / reduced_mass) / d(z).
    Equal to -dH/dt (NOT ddot{s}/s -- see paper Sec. IV.R/five-lens-time
    discussion for the distinction between this quantity and the true
    ddot{s}/s = H^2 - addot_over_a).
    """
    F0, F1, F2 = forces(z, b1, b2)
    F_total = F0 - F1 + F2 - F_accretion(z)
    return (F_total / (M_of(z) / 2.0)) / d_of(z)


# ---------------------------------------------------------------------------
# H(z) construction
# ---------------------------------------------------------------------------
def H2_of_z(zgrid, H0_anchor_kms, b1, b2, zref):
    """
    Builds H(z)^2 (SI, (1/s)^2) on zgrid, anchored so that
    H(zref) = H0_anchor_kms exactly.

    zgrid : array of redshifts to evaluate on (any order; internally sorted)
    H0_anchor_kms : the anchor value, in km/s/Mpc, at z=zref
    b1, b2 : tier-1 (dipole-order) and tier-2 (quadrupole-order) coupling
             constants (beta_1, beta_2)
    zref : the redshift at which H0_anchor_kms is imposed exactly
    """
    zg = np.atleast_1d(np.asarray(zgrid, dtype=float))
    order = np.argsort(zg)
    zgs = zg[order]
    aa = np.array([addot_over_a(zx, b1, b2) for zx in zgs])
    integrand = aa / (1.0 + zgs)
    ds_raw = np.concatenate(([0.0], cumulative_trapezoid(integrand, zgs)))
    i0 = np.argmin(np.abs(zgs - zref))
    ds = ds_raw - ds_raw[i0]
    H2 = np.empty_like(ds)
    H2[order] = (H0_anchor_kms * KMSMPC_TO_SI) ** 2 + 2.0 * ds
    return H2


def H_of_z_kms(zgrid, H0_anchor_kms, b1, b2, zref):
    """H(z) in km/s/Mpc. Returns NaN where H^2 < 0 (unphysical)."""
    H2 = H2_of_z(zgrid, H0_anchor_kms, b1, b2, zref)
    H = np.full_like(H2, np.nan)
    valid = H2 > 0
    H[valid] = np.sqrt(H2[valid]) / KMSMPC_TO_SI
    return H


def H_lcdm_kms(z, H0_kms, Om=Om_planck):
    """Flat LCDM H(z) in km/s/Mpc, for an arbitrary (H0, Om)."""
    OL = 1.0 - Om
    return H0_kms * np.sqrt(Om * (1.0 + z) ** 3 + OL)
