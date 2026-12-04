"""
generate_all_figures.py

Regenerates the paper's two main figures using only multing_core.py and
the values in assumptions.yaml, for direct visual comparison against the
paper's own figures. This completes the archive's replication goal for
figures, the same way generate_all_results.py does for numeric results.

Run with:  python3 generate_all_figures.py
Output:    ../figures/multing_intro_figure_archive_verification_copy.pdf
           ../figures/multing_data_errorbars_figure_archive_verification_copy.pdf
"""

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sys
import yaml
sys.path.insert(0, '.')
from multing_core import *

# -----------------------------------------------------------------------
# Shared values -- loaded directly from assumptions.yaml (single source
# of truth), except the fitted beta_1/beta_2 which come from Table II's
# already-verified unconstrained row (see generate_all_results.py)
# -----------------------------------------------------------------------
with open('assumptions.yaml') as _f:
    _assumptions = yaml.safe_load(_f)
_spot = _assumptions['fitted_configurations']['unconstrained_spotlighted']
H0_SPOT, B1_SPOT, B2_SPOT = _spot['H0_anchor_kms'], _spot['beta_1'], _spot['beta_2']
_shoes = _assumptions['data_anchors']['SH0ES']
Z_SHOES, H_SHOES, SIG_SHOES = _shoes['z_used'], _shoes['H0_kms'], _shoes['sigma_kms']
_desi = _assumptions['data_anchors']['DESI_DR2_Lya']
Z_DESI, H_DESI, SIG_DESI = _desi['z_eff'], _desi['H_kms'], _desi['sigma_kms']

_cc_points = _assumptions['cosmic_chronometer_data']['points']
zd = np.array([p[0] for p in _cc_points])
Hd = np.array([p[1] for p in _cc_points])
sd = np.array([p[2] for p in _cc_points])

_planck = _assumptions['lcdm_comparison_planck']
H0_PLANCK, OM_PLANCK = _planck['H0_kms'], _planck['Om']
OM_APPLES = _assumptions['lcdm_benchmarks']['apples_to_apples_sh0es_anchored']['Om']

zplot = np.linspace(-0.2, 2.5, 300)

# =========================================================================
# Figure 1: intro overview (calibration-status-segmented MULTING curve)
# =========================================================================
print("Building Figure 1 (intro overview)...")
Hmult = H_of_z_kms(zplot, H0_SPOT, B1_SPOT, B2_SPOT, Z_SHOES)
Hlcdm_fixed = H_lcdm_kms(zplot, H0_PLANCK, OM_PLANCK)

fig, ax = plt.subplots(figsize=(7.5, 5.4), dpi=200)

def seg(lo, hi):
    m = (zplot >= lo) & (zplot <= hi)
    return zplot[m], Hmult[m]

zs, Hs = seg(-0.2, 0.0)
ax.plot(zs, Hs, color='#d95926', lw=2, linestyle=(0, (2, 3)),
        label='MULTING (spotlighted case), dotted = future ($z<0$)')
zs, Hs = seg(0.0, 1.07)
ax.plot(zs, Hs, color='#d95926', lw=2, solid_capstyle='round',
        label='MULTING (spotlighted case), solid = data-grounded ($0\\leq z\\leq1.07$)')
zs, Hs = seg(1.07, 1.965)
ax.plot(zs, Hs, color='#d95926', lw=2, linestyle=(0, (6, 3)),
        label='MULTING (spotlighted case), dashed = CC-calibrated only')
zs, Hs = seg(1.965, 2.5)
ax.plot(zs, Hs, color='#d95926', lw=2, linestyle=(0, (2, 3)),
        label='MULTING (spotlighted case), dotted = beyond calibration')

ax.plot(zplot, Hlcdm_fixed, color='#2a78d6', lw=2,
        label='$\\Lambda$CDM, fixed Planck ($\\Omega_m=0.315$)')
ax.scatter(zd, Hd, color='#2c2c2a', s=28, zorder=5, label='Cosmic chronometer data (31 points)')
ax.scatter([Z_SHOES], [H_SHOES], color='#d95926', marker='D', s=90, zorder=6,
           edgecolor='#2c2c2a', linewidth=0.6, label='SH0ES local measurement ($z=0.0233$)')
ax.scatter([Z_DESI], [H_DESI], color='#2c2c2a', marker='D', s=90, zorder=6,
           edgecolor='#d95926', linewidth=0.6, label='DESI (independent, $z$=2.33)')

for zv in [0.0, 1.07, 1.965]:
    ax.axvline(zv, color='#898781', lw=0.8, linestyle=':')
    ax.text(zv + 0.02, 56, f'z={zv}', fontsize=8, color='#5f5e5a', rotation=90, va='bottom')

ax.set_xlim(-0.25, 2.55)
ax.set_ylim(50, 275)
ax.set_xticks(np.arange(-0.2, 2.41, 0.2))
ax.set_yticks(np.arange(50, 276, 50))
ax.set_xlabel('redshift $z$', fontsize=11, color='#3a3a38')
ax.set_ylabel('$H(z)$  [km/s/Mpc]', fontsize=11, color='#3a3a38')
ax.grid(True, color='#e1e0d9', lw=0.7)
ax.tick_params(colors='#5f5e5a', labelsize=8)
for spine in ax.spines.values():
    spine.set_color('#c3c2b7')
ax.legend(loc='upper left', fontsize=7, frameon=False, handlelength=3.2, handletextpad=0.8)
fig.tight_layout()
fig.savefig('../figures/multing_intro_figure_archive_verification_copy.pdf', bbox_inches='tight')
plt.close(fig)
print("  saved ../figures/multing_intro_figure_archive_verification_copy.pdf")

# =========================================================================
# Figure 2: data errorbars (fair apples-to-apples LCDM comparison)
# =========================================================================
print("Building Figure 2 (data errorbars)...")

def H_lcdm_at_zref(z, H0_at_zref, om, zref):
    E_zref = np.sqrt(om * (1 + zref) ** 3 + (1 - om))
    H0_true = H0_at_zref / E_zref
    return H0_true * np.sqrt(om * (1 + z) ** 3 + (1 - om))

H_spot = H_of_z_kms(zplot, H0_SPOT, B1_SPOT, B2_SPOT, Z_SHOES)
H_lcdm_fixed2 = H_lcdm_kms(zplot, H0_PLANCK, OM_PLANCK)
H_lcdm_sh0es = H_lcdm_at_zref(zplot, H_SHOES, OM_APPLES, Z_SHOES)

fig2, ax2 = plt.subplots(figsize=(7.5, 5.4), dpi=200)

ax2.plot(zplot, H_spot, color='#d95926', lw=2,
         label=f'MULTING, spotlighted case ($H_{{0,anchor}}={H0_SPOT}$)')
ax2.plot(zplot, H_lcdm_fixed2, color='#2a78d6', lw=2, label='$\\Lambda$CDM, anchored to Planck')
ax2.plot(zplot, H_lcdm_sh0es, color='#2a78d6', lw=2, linestyle=(0, (6, 3)),
         label='$\\Lambda$CDM, anchored to SH0ES ($z=0.0233$)')

ax2.errorbar(zd, Hd, yerr=sd, fmt='o', color='#2c2c2a', ecolor='#898781', elinewidth=1,
             capsize=2, markersize=4, zorder=3, label='Cosmic chronometer data (31 points)')
ax2.errorbar([Z_SHOES], [H_SHOES], yerr=[SIG_SHOES], fmt='D', color='#d95926', ecolor='#2c2c2a',
             elinewidth=2.2, capsize=6, capthick=2.2, markersize=6, zorder=6,
             label='SH0ES local measurement ($z=0.0233$)')
ax2.errorbar([Z_DESI], [H_DESI], yerr=[SIG_DESI], fmt='D', color='#2c2c2a', ecolor='#d95926',
             elinewidth=2.2, capsize=6, capthick=2.2, markersize=6, zorder=6,
             label='DESI (independent, $z$=2.33)')

ax2.set_xlim(-0.25, 2.55)
ax2.set_ylim(50, 275)
ax2.set_xlabel('redshift $z$', fontsize=11, color='#3a3a38')
ax2.set_ylabel('$H(z)$  [km/s/Mpc]', fontsize=11, color='#3a3a38')
ax2.grid(True, color='#e1e0d9', lw=0.7)
ax2.tick_params(colors='#5f5e5a', labelsize=8)
for spine in ax2.spines.values():
    spine.set_color('#c3c2b7')
ax2.legend(loc='upper left', fontsize=7, frameon=False, handlelength=3.5, handletextpad=0.9)
fig2.tight_layout()
fig2.savefig('../figures/multing_data_errorbars_figure_archive_verification_copy.pdf', bbox_inches='tight')
plt.close(fig2)
print("  saved ../figures/multing_data_errorbars_figure_archive_verification_copy.pdf")

print("\nDone. Compare these against the paper's own multing_intro_figure_v6.pdf")
print("and multing_data_errorbars_figure_v6.pdf.")
