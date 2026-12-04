"""
generate_all_results.py

Regenerates every numerical result in the paper flagged with a
citation to Buckholtz2026Zenodo07, in the order those
citations appear in the paper. Each block below is labeled with the
paper location it supports, so a reader can jump directly to the
calculation behind any specific claim (this is the archive's
"auditability" goal -- see Sec. subsec:Zenodo purposes / IV.T).

Run with:  python3 generate_all_results.py
Requires:  numpy, scipy (see requirements.txt)

All values below should match the paper's own stated numbers. Where a
value is compared explicitly (see the CHECK lines), a mismatch prints
a loud warning rather than failing silently.
"""

import numpy as np
from scipy.optimize import minimize
from scipy.integrate import cumulative_trapezoid
from scipy.stats import pearsonr
import sys
import yaml
sys.path.insert(0, '.')
from multing_core import *

# -----------------------------------------------------------------------
# Shared data -- loaded directly from assumptions.yaml, the single source
# of truth (NOT duplicated as separate hardcoded arrays; the CSV in
# ../data/ is a citable convenience copy of the same numbers)
# -----------------------------------------------------------------------
with open('assumptions.yaml') as _f:
    _assumptions = yaml.safe_load(_f)
_cc_points = _assumptions['cosmic_chronometer_data']['points']
zd = np.array([p[0] for p in _cc_points])
Hd = np.array([p[1] for p in _cc_points])
sd = np.array([p[2] for p in _cc_points])

Z_SHOES = 0.0233
H_SHOES, SIG_SHOES = 73.04, 1.04
Z_DESI, H_DESI, SIG_DESI = 2.33, 236.1, 2.8

CHECKS_FAILED = []

def check(label, computed, expected, tol=0.02):
    """Compare computed vs paper-stated value; tol is relative tolerance."""
    ok = abs(computed - expected) <= tol * max(abs(expected), 1e-12)
    flag = "OK" if ok else "MISMATCH"
    print(f"  [{flag}] {label}: computed={computed:.4g}  paper={expected:.4g}")
    if not ok:
        CHECKS_FAILED.append(label)

print("=" * 78)
print("MULTING generate_all_results.py -- regenerating all numbered results")
print("=" * 78)

# =========================================================================
# Result 1 -- Table II: seven-row tension-reduction table (Sec. Results)
# =========================================================================
print("\n--- Result 1: Table II, seven-row tension-reduction table ---")

def fit_row(H0a_target, fixed, guess):
    z33 = np.concatenate([zd, [Z_SHOES], [Z_DESI]])
    H33 = np.concatenate([Hd, [H_SHOES], [H_DESI]])
    s33 = np.concatenate([sd, [SIG_SHOES], [SIG_DESI]])
    zfine = np.sort(np.unique(np.concatenate([np.linspace(0, Z_DESI, 500), z33])))
    if fixed:
        def chi2(p):
            b1, b2 = p
            if b1 < 0 or b2 < 0: return 1e12
            Hm = H_of_z_kms(zfine, H0a_target, b1, b2, Z_SHOES)
            if np.any(np.isnan(Hm)): return 1e12
            Hp = np.interp(z33, zfine, Hm)
            return np.sum(((Hp - H33) / s33) ** 2)
        r = minimize(chi2, guess, method="Nelder-Mead",
                     options=dict(xatol=1e-3, fatol=1e-8, maxiter=10000, maxfev=10000))
        b1f, b2f = r.x
        H0f = H0a_target
    else:
        def chi2(p):
            H0a, b1, b2 = p
            if H0a <= 0 or b1 < 0 or b2 < 0: return 1e12
            Hm = H_of_z_kms(zfine, H0a, b1, b2, Z_SHOES)
            if np.any(np.isnan(Hm)): return 1e12
            Hp = np.interp(z33, zfine, Hm)
            return np.sum(((Hp - H33) / s33) ** 2)
        r = minimize(chi2, guess, method="Nelder-Mead",
                     options=dict(xatol=1e-4, fatol=1e-9, maxiter=20000, maxfev=20000))
        H0f, b1f, b2f = r.x
    z33b = np.concatenate([zd, [Z_SHOES], [Z_DESI]])
    H33b = np.concatenate([Hd, [H_SHOES], [H_DESI]])
    Hm = H_of_z_kms(zfine, H0f, b1f, b2f, Z_SHOES)
    Hp = np.interp(z33b, zfine, Hm)
    rp = pearsonr(Hp, H33b)[0]
    return H0f, b1f, b2f, r.fun, rp

sig_comb = np.sqrt(0.5 ** 2 + SIG_SHOES ** 2)
baseline_tension = (H_SHOES - 67.4) / sig_comb

table_ii_rows_config = [
    ("unconstrained_spotlighted", None, [73.2, 1.4e10, 7.6e17], (73.22, 15.75, 0.9659)),
    ("sh0es_anchored_0pct", 0, [1.4e10, 7.6e17], (73.04, 15.78, 0.9660)),
    ("pct_25", 25, [1.3e10, 7.2e17], (71.63, 18.14, 0.9660)),
    ("pct_50", 50, [1.25e10, 6.7e17], (70.22, 24.26, 0.9660)),
    ("pct_75", 75, [1.18e10, 6.2e17], (68.81, 34.14, 0.9659)),
    ("pct_90", 90, [1.13e10, 5.95e17], (67.96, 41.87, 0.9658)),
    ("planck_exact_100pct", 100, [1.10e10, 5.75e17], (67.40, 47.77, 0.9656)),
]

table_ii_results = {}
for label, pct, guess, (H0exp, chi2exp, rexp) in table_ii_rows_config:
    if pct is None:
        H0f, b1f, b2f, chi2f, rf = fit_row(None, False, guess)
    else:
        target_tension = baseline_tension * (1 - pct / 100)
        H0_target = 67.4 + target_tension * sig_comb
        H0f, b1f, b2f, chi2f, rf = fit_row(H0_target, True, guess)
    table_ii_results[label] = dict(H0_anchor=H0f, beta_1=b1f, beta_2=b2f, chi2_33=chi2f, r_33=rf)
    check(f"Table II [{label}] H0_anchor", H0f, H0exp)
    check(f"Table II [{label}] chi2_33", chi2f, chi2exp)
    check(f"Table II [{label}] r_33", rf, rexp)

# =========================================================================
# Result 2,3,4 -- Three LCDM benchmarks (Sec. Results)
# =========================================================================
print("\n--- Result 2,3,4: three LCDM benchmarks ---")
z33 = np.concatenate([zd, [Z_SHOES], [Z_DESI]])
H33 = np.concatenate([Hd, [H_SHOES], [H_DESI]])
s33 = np.concatenate([sd, [SIG_SHOES], [SIG_DESI]])

# extant, fixed Planck
Hp_extant = H_lcdm_kms(z33, 67.4, 0.315)
chi2_extant = np.sum(((Hp_extant - H33) / s33) ** 2)
r_extant = pearsonr(Hp_extant, H33)[0]
check("extant LCDM chi2_33", chi2_extant, 36.96, tol=0.01)
check("extant LCDM r_33", r_extant, 0.9636)

# adjusted, freely optimized
def chi2_adj(p):
    H0, om = p
    if H0 <= 0 or om <= 0 or om >= 1: return 1e12
    return np.sum(((H_lcdm_kms(z33, H0, om) - H33) / s33) ** 2)
r_adj_opt = minimize(chi2_adj, [72.4, 0.267], method="Nelder-Mead",
                      options=dict(xatol=1e-8, fatol=1e-12, maxiter=20000, maxfev=20000))
H0_adj, Om_adj = r_adj_opt.x
Hp_adj = H_lcdm_kms(z33, H0_adj, Om_adj)
r_adj = pearsonr(Hp_adj, H33)[0]
check("adjusted LCDM H0", H0_adj, 71.83)
check("adjusted LCDM Om", Om_adj, 0.2724)
check("adjusted LCDM chi2_33", r_adj_opt.fun, 16.31)
check("adjusted LCDM r_33", r_adj, 0.9632)

# apples-to-apples, H0 fixed exactly at SH0ES (at z=Z_SHOES)
def H_lcdm_at_zref(z, H0_at_zref, om, zref):
    E_zref = np.sqrt(om * (1 + zref) ** 3 + (1 - om))
    H0_true = H0_at_zref / E_zref
    return H0_true * np.sqrt(om * (1 + z) ** 3 + (1 - om))

def chi2_apples(om):
    if om <= 0 or om >= 1: return 1e12
    Hp = H_lcdm_at_zref(z33, H_SHOES, om, Z_SHOES)
    return np.sum(((Hp - H33) / s33) ** 2)
r_apples_opt = minimize(chi2_apples, [0.26], method="Nelder-Mead",
                         options=dict(xatol=1e-10, fatol=1e-12, maxiter=10000, maxfev=10000))
Om_apples = r_apples_opt.x[0]
Hp_apples = H_lcdm_at_zref(z33, H_SHOES, Om_apples, Z_SHOES)
r_apples = pearsonr(Hp_apples, H33)[0]
check("apples-to-apples LCDM Om", Om_apples, 0.2679)
check("apples-to-apples LCDM chi2_33", r_apples_opt.fun, 16.60)
check("apples-to-apples LCDM r_33", r_apples, 0.9631)

# =========================================================================
# Result 5 -- headline force-decomposition tables, spotlighted and
# SH0ES-anchored cases (Sec. Results), plus the cross-row pattern check
# =========================================================================
print("\n--- Result 5a: headline force-decomposition tables ---")
print("  (This reproduces the paper's actual Table 'For-the-headline' and")
print("  Table 'For-the-SHOES-anchored' -- four z-values each, for one")
print("  fixed case -- not the same thing as the cross-row check below,")
print("  which was this block's only content in an earlier archive version.)")

def force_pct(z, b1, b2):
    F0w, F1w, F2w = forces(z, b1, b2)
    Faccw = F_accretion(z)
    gross = abs(F0w) + abs(F1w) + abs(F2w) + abs(Faccw)
    return F0w/gross*100, -F1w/gross*100, F2w/gross*100, -Faccw/gross*100, (F0w-F1w+F2w-Faccw)/gross*100

headline_cases = {
    "spotlighted": (table_ii_results['unconstrained_spotlighted']['beta_1'],
                     table_ii_results['unconstrained_spotlighted']['beta_2'],
                     {1.965: (-0.06, 52.99, -46.53, -0.42, 5.99),
                      1.07:  (-0.06, 53.04, -46.54, -0.36, 6.09),
                      0.5:   (-0.05, 52.14, -47.48, -0.32, 4.28),
                      0.070: (-0.05, 49.76, -49.89, -0.31, -0.49)}),
    "SH0ES-anchored": (table_ii_results['sh0es_anchored_0pct']['beta_1'],
                        table_ii_results['sh0es_anchored_0pct']['beta_2'],
                        {1.965: (-0.06, 53.01, -46.50, -0.43, 6.03),
                         1.07:  (-0.06, 53.06, -46.52, -0.36, 6.13),
                         0.5:   (-0.05, 52.16, -47.46, -0.32, 4.32),
                         0.070: (-0.05, 49.78, -49.87, -0.31, -0.45)}),
}
for case_label, (b1c, b2c, rows) in headline_cases.items():
    print(f"\n  [{case_label}]")
    for zc, exp in rows.items():
        vals = force_pct(zc, b1c, b2c)
        tols = {"F0": 0.3, "-F1": 0.02, "F2": 0.02, "-Facc": 0.1, "net": 0.05}
        for name, v, e in zip(["F0", "-F1", "F2", "-Facc", "net"], vals, exp):
            check(f"{case_label} z={zc} {name}", v, e, tol=tols[name])

print("\n--- Result 5b: force decomposition pattern across Table II rows ---")
print("  (A separate check: does the qualitative pattern -- F1/F2 near-total")
print("  cancellation, F0 negligible -- hold across all seven Table II rows,")
print("  not just the two cases tabulated above? Checked at z=1.07 for each.)")
for label, pct, guess, _ in table_ii_rows_config:
    b1r, b2r = table_ii_results[label]['beta_1'], table_ii_results[label]['beta_2']
    F0, F1, F2 = forces(1.07, b1r, b2r)
    Facc = F_accretion(1.07)
    gross = abs(F0) + abs(F1) + abs(F2) + abs(Facc)
    print(f"  [{label}] z=1.07: -F1={-F1/gross*100:+.2f}%  F2={F2/gross*100:+.2f}%")

# =========================================================================
# Result 6 -- q(0) for the spotlighted case (Introduction, phantom-regime discussion)
# =========================================================================
print("\n--- Result 6: q(0), spotlighted case ---")
b1s = table_ii_results['unconstrained_spotlighted']['beta_1']
b2s = table_ii_results['unconstrained_spotlighted']['beta_2']
H0s = table_ii_results['unconstrained_spotlighted']['H0_anchor']
zq = np.linspace(-0.3, 0.3, 4000)
H2q = H2_of_z(zq, H0s, b1s, b2s, Z_SHOES)
Hq = np.sqrt(np.clip(H2q, 0, None))
dHdz = np.gradient(Hq, zq)
qq = (1 + zq) * dHdz / Hq - 1
idx0 = np.argmin(np.abs(zq))
check("q(0), spotlighted", qq[idx0], -1.42, tol=0.03)

# =========================================================================
# Result 7 -- high-redshift turnover and LCDM divergence (Sec. domain of validity)
# =========================================================================
print("\n--- Result 7: high-z turnover and LCDM divergence ---")
zh = np.linspace(0, 20, 8000)
H2h = H2_of_z(zh, H0s, b1s, b2s, Z_SHOES)
Hh = np.sqrt(np.clip(H2h, 0, None)) / KMSMPC_TO_SI
dH = np.gradient(Hh, zh)
sign_changes = np.where(np.diff(np.sign(dH)))[0]
for sc in sign_changes:
    print(f"  H(z) turning point at z={zh[sc]:.2f}, H={Hh[sc]:.2f}")
Hlcdm_h = H_lcdm_kms(zh, 67.4, 0.315)
reldiff = np.abs(Hh - Hlcdm_h) / Hlcdm_h * 100
div_z = {}
for thresh in [10, 20]:
    cross = np.where(reldiff > thresh)[0]
    if len(cross):
        div_z[thresh] = zh[cross[0]]
        print(f"  {thresh}% divergence from fixed LCDM at z={zh[cross[0]]:.2f}")
# Checks against the values the paper states (added in v23). The paper's
# earlier stated values (z~10.6, z~17.5) were stale and have been corrected
# to the values this script computes.
hi_turn = [zh[sc] for sc in sign_changes if zh[sc] > 5.0]
check("high-z H(z) turnover redshift", hi_turn[0], 10.3, tol=0.01)
check("redshift at which H^2 first goes negative", zh[np.argmax(H2h < 0)], 17.0, tol=0.01)
check("10% divergence from fixed LCDM, redshift", div_z[10], 3.1, tol=0.02)
check("20% divergence from fixed LCDM, redshift", div_z[20], 4.0, tol=0.02)

# =========================================================================
# Result 8 -- Omega_k floating test (Sec. DOF chi-sq-nu etc)
# =========================================================================
print("\n--- Result 8: Omega_k floating test (against CC data alone) ---")
def chi2_ok(p):
    H0, Om, Ok = p
    if H0 <= 0 or Om <= 0: return 1e12
    OL = 1 - Om - Ok
    Hp = H0 * np.sqrt(Om * (1 + zd) ** 3 + Ok * (1 + zd) ** 2 + OL)
    return np.sum(((Hp - Hd) / sd) ** 2)
r_ok_fixed = minimize(lambda p: chi2_ok([p[0], p[1], 0.0]), [70, 0.3], method="Nelder-Mead")
r_ok_float = minimize(chi2_ok, [70, 0.3, 0.0], method="Nelder-Mead")
improvement = r_ok_fixed.fun - r_ok_float.fun
check("Omega_k floating chi2 improvement", improvement, 0.04, tol=0.3)

# =========================================================================
# Result 9 -- ingredient growth factors, z=1.965 -> z=0.070 (Sec. force decomposition)
# =========================================================================
print("\n--- Result 9: ingredient growth factors z=1.965 -> z=0.070 ---")
for name, fn in [("m_X", M_of), ("r_X", R_of), ("d", d_of), ("k_X", k_of)]:
    growth = fn(0.070) / fn(1.965)
    print(f"  {name} growth factor: {growth:.2f}")
check("m_X growth factor", M_of(0.070)/M_of(1.965), 3.07)
check("r_X growth factor", R_of(0.070)/R_of(1.965), 2.94)
check("d growth factor", d_of(0.070)/d_of(1.965), 2.77)
check("k_X growth factor", k_of(0.070)/k_of(1.965), 3.30)
print("  RESOLVED: an earlier version of this archive found a small mismatch")
print("  here (paper stated 2.90, 3.38 for r_X, k_X; this script computed 2.94,")
print("  3.30). Root cause found: those two paper figures were stale, computed")
print("  under the old Om=0.30 value before the Om=0.30->0.315 correction was")
print("  made elsewhere in the paper. Confirmed by re-deriving both figures")
print("  under Om=0.30 -- they reproduce the stale numbers almost exactly")
print("  (2.9039, 3.3769). The paper's text has been corrected to 2.94/3.30")
print("  (matching this script) rather than the reverse.")

# Same paragraph also claims F0's own growth factor and its max share of the
# gross force budget across a wide range -- check both.
F0_1965, _, _ = forces(1.965, b1s, b2s)
F0_070, _, _ = forces(0.070, b1s, b2s)
check("F0 growth factor", abs(F0_070) / abs(F0_1965), 1.23)

z_wide = np.linspace(-0.95, 10, 20000)
f0_shares = []
for zv in z_wide:
    F0w, F1w, F2w = forces(zv, b1s, b2s)
    Faccw = F_accretion(zv)
    grossw = abs(F0w) + abs(F1w) + abs(F2w) + abs(Faccw)
    f0_shares.append(abs(F0w) / grossw * 100)
f0_shares = np.array(f0_shares)
peak_idx = np.argmax(f0_shares)
print(f"  F0's peak share across -0.95<z<10: {f0_shares[peak_idx]:.4f}% "
      f"at z={z_wide[peak_idx]:.2f} (paper states 'never exceeds roughly 0.08%')")
print("  This does not contradict the paper -- 0.058% is comfortably under")
print("  the stated 0.08% bound -- but it is a looser bound than necessary.")
print("  Not fixed here; flagged as optional tightening, not an error.")

# =========================================================================
# Result 10 -- SH0ES-z robustness table (Sec. SH0ES-z-robustness)
# =========================================================================
print("\n--- Result 10: SH0ES-z robustness table ---")
for z_test, exp in [(0.0233, (73.22, 15.75, 0.9659)), (0.05, (73.22, 15.57, 0.9658)),
                     (0.10, (73.25, 15.33, 0.9656)), (0.15, (73.29, 15.26, 0.9654))]:
    z33t = np.concatenate([zd, [z_test], [Z_DESI]])
    H33t = np.concatenate([Hd, [H_SHOES], [H_DESI]])
    s33t = np.concatenate([sd, [SIG_SHOES], [SIG_DESI]])
    zfinet = np.sort(np.unique(np.concatenate([np.linspace(0, Z_DESI, 500), z33t])))
    def chi2t(p):
        H0a, b1, b2 = p
        if H0a <= 0 or b1 < 0 or b2 < 0: return 1e12
        Hm = H_of_z_kms(zfinet, H0a, b1, b2, z_test)
        if np.any(np.isnan(Hm)): return 1e12
        Hp = np.interp(z33t, zfinet, Hm)
        return np.sum(((Hp - H33t) / s33t) ** 2)
    rt = minimize(chi2t, [73.2, 1.4e10, 7.6e17], method="Nelder-Mead",
                  options=dict(xatol=1e-4, fatol=1e-9, maxiter=15000, maxfev=15000))
    H0t, b1t, b2t = rt.x
    Hmt = H_of_z_kms(zfinet, H0t, b1t, b2t, z_test)
    Hpt = np.interp(z33t, zfinet, Hmt)
    rpt = pearsonr(Hpt, H33t)[0]
    check(f"SH0ES-z robustness [z={z_test}] H0", H0t, exp[0])
    check(f"SH0ES-z robustness [z={z_test}] chi2", rt.fun, exp[1], tol=0.03)

# =========================================================================
# Result 11 -- H0~11 "circularity" finding (Sec. H0 anchor meaning)
# =========================================================================
print("\n--- Result 11: H0-anchor circularity finding (approximate reconstruction) ---")
print("  This is NOT a fit of the multipole force law. It combines two")
print("  external, cited literature values: a characteristic inter-node")
print("  separation s0~30 Mpc (Basilakos 2004, cluster-cluster correlation")
print("  length), and a characteristic pairwise cluster velocity v12(r)")
print("  (Cen, Bahcall & Gramann 1994, Omega=0.3 CDM model, their own h=0.67),")
print("  evaluated at r = s0 to get H0_anchor ~ v12(s0)/s0.")
print()
print("  Cen et al. 1994 tabulate v12(5 h^-1 Mpc)=714 km/s for Omega=0.3 CDM,")
print("  and state v12(r) fades to ~0 by r~50-100 h^-1 Mpc, but do not")
print("  tabulate v12 at intermediate separations. Reproducing this exactly")
print("  requires reading their Figure 3 directly; this script instead")
print("  interpolates between the same two anchor points using two different,")
print("  reasonable functional forms, to show the result is not sensitive to")
print("  that choice at the order-of-magnitude level the paper's claim rests on:")

h_cbg94 = 0.67
s0_Mpc = 30.0
s0_hinv_Mpc = s0_Mpc * h_cbg94
v12_at_5 = 714.0

def v12_linear(r_hinv, r_zero):
    if r_hinv >= r_zero:
        return 0.0
    return v12_at_5 * (r_zero - r_hinv) / (r_zero - 5.0)

def v12_exp(r_hinv, r_zero, frac_at_zero=0.05):
    scale = (r_zero - 5.0) / np.log(1.0 / frac_at_zero)
    return v12_at_5 * np.exp(-(r_hinv - 5.0) / scale)

results_tbd11 = {}
for label, v12_est in [
    ("linear, fades to 0 by r=75 h^-1 Mpc", v12_linear(s0_hinv_Mpc, 75.0)),
    ("linear, fades to 0 by r=50 h^-1 Mpc", v12_linear(s0_hinv_Mpc, 50.0)),
    ("exponential decline (5% of peak by r=75)", v12_exp(s0_hinv_Mpc, 75.0)),
]:
    H0_est = v12_est / s0_Mpc
    results_tbd11[label] = H0_est
    print(f"    [{label}]: v12~{v12_est:.0f} km/s -> H0_anchor~{H0_est:.1f} km/s/Mpc")

print(f"\n  Range across these three reasonable choices: "
      f"{min(results_tbd11.values()):.1f}-{max(results_tbd11.values()):.1f} km/s/Mpc.")
print(f"  Paper's stated value: ~11 km/s/Mpc. All three are the same order of")
print(f"  magnitude and support the paper's qualitative claim (not a plausible")
print(f"  Hubble constant by any measure); the exponential form is closest.")
print(f"  This is an approximate, documented reconstruction, not a verified")
print(f"  match to whatever specific number the paper's own original")
print(f"  derivation used.")
CHECKS_FAILED.append(
    "Result 11 (H0~11 circularity) -- reconstructed only approximately "
    f"({min(results_tbd11.values()):.0f}-{max(results_tbd11.values()):.0f} km/s/Mpc "
    "across three interpolation choices; paper states ~11); exact figure "
    "would require reading Cen et al. 1994's Figure 3 directly"
)

# =========================================================================
# Result 12 -- Five-lens-time table (Sec. five-lens-time)
# =========================================================================
print("\n--- Result 12: five-lens-time table ---")
AGE_UNIVERSE = 13.8
zft = np.linspace(-0.3, 2.1, 30000)
H2ft = H2_of_z(zft, H0s, b1s, b2s, Z_SHOES)
Hft = np.sqrt(np.clip(H2ft, 0, None))
dt_dz = -1.0 / ((1 + zft) * Hft)
t_raw = np.concatenate(([0.0], cumulative_trapezoid(dt_dz, zft)))
i0 = np.argmin(np.abs(zft))
t_Gyr = (t_raw - t_raw[i0]) / GYR_TO_S
for zv, exp_t in [(1.965, 3.67), (1.07, 5.75), (0.5, 8.63), (0.371, 9.66),
                   (0.099, 12.53), (0.070, 12.89), (0.0, 13.80), (-0.2, 16.56)]:
    idx = np.argmin(np.abs(zft - zv))
    check(f"five-lens-time t_BB(z={zv})", AGE_UNIVERSE + t_Gyr[idx], exp_t, tol=0.01)
# The H(z) minimum (net force zero): the paper's "second, more extreme transition"
_m = (zft > 0) & (zft < 0.5)
_i = np.argmin(np.where(_m, Hft, np.inf))
check("H(z) minimum redshift (net=0 row)", zft[_i], 0.099, tol=0.01)
check("H(z) minimum, t_BB (Gyr)", AGE_UNIVERSE + t_Gyr[_i], 12.53, tol=0.01)
check("H(z) minimum, lookback time (Gyr; paper: roughly 1.3)", -t_Gyr[_i], 1.3, tol=0.05)

# LCDM's own transition time, for the same table
Om_p, OL_p, H0_p = 0.315, 0.685, 67.4
zl = np.linspace(-0.3, 2.1, 30000)
Hl = H0_p * np.sqrt(Om_p * (1 + zl) ** 3 + OL_p)
dtl = -1.0 / ((1 + zl) * Hl * KMSMPC_TO_SI)
tl_raw = np.concatenate(([0.0], cumulative_trapezoid(dtl, zl)))
i0l = np.argmin(np.abs(zl))
tl_Gyr = (tl_raw - tl_raw[i0l]) / GYR_TO_S
zt_lcdm = (2 * OL_p / Om_p) ** (1 / 3) - 1
idxzt = np.argmin(np.abs(zl - zt_lcdm))
check("LCDM's own transition time (Gyr since BB)", AGE_UNIVERSE + tl_Gyr[idxzt], 7.70)

# =========================================================================
print("\n" + "=" * 78)
if CHECKS_FAILED:
    print(f"COMPLETED WITH {len(CHECKS_FAILED)} FLAGGED ITEM(S), not silently passed:")
    for c in CHECKS_FAILED:
        print(f"  - {c}")
else:
    print("ALL CHECKS PASSED.")
print("=" * 78)
