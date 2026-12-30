"""From primat/network_data.py at 6f7e5680614fb119d65a6c9c65a292240b27c61e, lines 1408-1510. Copyright 2026 Cyril Pitrou and Julien Froustey. GPL-3.0-or-later, see PR_rates/LICENCE and COPYING. Extracted for the controlled rate substitution."""
import numpy as np
def _qed_nuclear_rescale(name, T9_grid):
    """QED correction factor for radiative-capture reactions (Pitrou & Pospelov 2020).

    When ``cfg.nuclear_qed_corrections=True`` this factor is multiplied into the
    forward rate tables at load time.  The five affected reactions all have a real
    photon in the final state; QED corrections arise from pair-production processes
    (γ → e⁺e⁻) that open up when the available energy exceeds 2mₑ.

    For ``n_p__d_g`` the correction is taken from a polynomial fit to a dedicated
    Gamow-peak integration (Pitrou & Pospelov 2020); the fit is capped at its
    T9 → 0 limit 1.0009003934476768.

    For the four remaining reactions the correction is the Kroll electric-dipole
    formula (Kroll & Watson 1954 as applied in Pitrou & Pospelov 2020):

        f_Kroll(Eₐ) = 1 − 10α/(9π) + 2α ln(64)/(9π) − α ln(4/Eₐ²)/(3π)
                      + 3α(1 + ln(4Eₐ²))/(4π Eₐ⁴)

    where Eₐ = (E_ML + Q)/mₑ, E_ML = 0.1220 Z₁^{2/3} Z₂^{2/3} (A₁A₂/(A₁+A₂))^{1/3} T9^{2/3} MeV
    is the most-likely kinetic energy at the Gamow peak, and Q is the reaction Q-value.

    Parameters
    ----------
    name : str
        Reaction identifier (e.g. ``"n_p__d_g"``).
    T9_grid : np.ndarray
        Master temperature grid in GK.

    Returns
    -------
    np.ndarray or None
        Correction factors, shape ``(len(T9_grid),)``, or ``None`` if the
        reaction requires no QED correction.

    Example
    -------
    >>> import numpy as np
    >>> T9 = np.array([0.01, 0.1, 1.0])
    >>> f = _qed_nuclear_rescale("n_p__d_g", T9)
    >>> (f > 1.0).all()
    True
    """
    # Local literals, DELIBERATELY not cfg.alphaem/cfg.me: the Pitrou &
    # Pospelov rescale below is a fit performed at these values, so it cannot
    # be re-derived from a user-supplied alpha. Setting --alphaem therefore
    # does not (and should not) move this factor. Both backends carry the same
    # literals so the fit reproduces bit-for-bit.
    #
    # Fine structure constant (CODATA 2018)
    ALPHA = 1.0 / 137.035999084
    # Electron mass [MeV] (PDG)
    ME_MEV = 0.51099895

    if name in ("n_p__d_g", "npTOdg"):
        # Polynomial fit to the QED correction for n + p → d + γ, derived from
        # the Gamow-peak integration with the electric-dipole model in
        # Pitrou & Pospelov 2020.  The polynomial slightly exceeds its T9=0
        # limit at intermediate temperatures, so we cap at that limit.
        poly = (1.0003328617393168
                + 0.00010013475534938917 * T9_grid
                + 0.00004089993260910648 * T9_grid**2
                - 0.000011824673537229535 * T9_grid**3
                + 1.0522377796855455e-6  * T9_grid**4)
        # Cap at the T9→0 limit (pair-threshold value)
        T9_ZERO_LIMIT = 1.0009003934476768
        return np.minimum(poly, T9_ZERO_LIMIT)

    # Reactant (Z,A) pairs and Q-values [MeV] for the four electric-dipole reactions.
    # Q = mass_excess(reactant1) + mass_excess(reactant2) - mass_excess(product)  [keV→MeV]
    # Mass excesses from NUBASE2020 (same source as nuclides.csv in this repo):
    #   n:8071.318, p:7288.971, H2:13135.723, H3:14949.811,
    #   He3:14931.219, He4:2424.916, Li7:14907.105, Be7:15769.000  [all keV]
    _ED_PARAMS = {
        #           Z1  A1  Z2  A2  Q [MeV]
        "d_p__He3_g":  (1, 2,  1, 1,  (13135.723 + 7288.971 - 14931.219) * 1e-3),
        "t_p__a_g":    (1, 3,  1, 1,  (14949.811 + 7288.971 -  2424.916) * 1e-3),
        "t_a__Li7_g":  (1, 3,  2, 4,  (14949.811 + 2424.916 - 14907.105) * 1e-3),
        "He3_a__Be7_g":(2, 3,  2, 4,  (14931.219 + 2424.916 - 15769.000) * 1e-3),
    }

    if name not in _ED_PARAMS:
        return None

    Z1, A1, Z2, A2, Q = _ED_PARAMS[name]

    # Most-likely kinetic energy at the Gamow peak [MeV]
    # (Landau & Lifshitz via Pitrou & Pospelov 2020)
    EML = 0.1220 * Z1**(2/3) * Z2**(2/3) * ((A1 * A2) / (A1 + A2))**(1/3) * T9_grid**(2/3)

    # Available energy in units of mₑ
    Ea = (EML + Q) / ME_MEV

    # Kroll factor (Pitrou & Pospelov 2020, using PRIMAT-Main.m RescaleElectricDipoleKroll):
    #   f = 1 - 10α/(9π) + 2α ln64/(9π) - α ln(4/Ea²)/(3π)
    #         + 3α(1 + ln(4Ea²))/(4π Ea⁴)
    # The last term diverges as Ea→0 but Ea ≥ Q/mₑ ≥ 3 for all reactions here.
    pi = np.pi
    f = (1.0
         - (10 * ALPHA) / (9 * pi)
         + (2 * ALPHA * np.log(64)) / (9 * pi)
         - (ALPHA * np.log(4.0 / Ea**2)) / (3 * pi)
         + (3 * ALPHA * (1.0 + np.log(4.0 * Ea**2))) / (4 * pi * Ea**4))
    return f
