# Independent regeneration prompt

This prompt is designed to be given to an AI system, ideally in a fresh
session with no access to this archive's own `generate_all_results.py`,
along with `assumptions.yaml` (and only that file — not the rest of this
code directory), to test whether the paper's results can be regenerated
independently from the stated assumptions alone.

---

**Prompt to give the AI system, together with `assumptions.yaml`:**

> You are given a file called `assumptions.yaml`, describing a modified-
> gravity cosmological framework called MULTING. It models cosmic
> expansion via a force law between "nodes" (galaxy-cluster-scale
> structures).
>
> The node scaling laws, as functions of redshift z, using the constants
> given in `assumptions.yaml`, are:
>
>     E(z) = sqrt(Om_planck*(1+z)^3 + (1-Om_planck))      [Planck E(z), NOT a fitted quantity]
>     M(z) = M0_kg * (1+z)^mass_exponent
>     T(z) = T0_keV * (M(z)/M0_kg)^(2/3) * E(z)^(2/3)                  [keV]
>     Mgas(z) = Mgas_piv_kg * (T(z)/T_piv_keV)^B_slope * (E(z)/E(z_piv))^C_exponent
>     k(z) = 1.5 * (Mgas(z) / (mu_mol * m_proton_kg)) * (T(z) in Joules)
>     rho_crit(z) = rho_crit0 * E(z)^2,  where rho_crit0 = 3*H0_planck_si^2/(8*pi*G)
>     R(z) = (3*M(z) / (4*pi*500*rho_crit(z)))^(1/3)
>     d(z) = d0_m * (1+z)^(-1)
>
> (H0_planck_si is the Planck H0 from `assumptions.yaml`, converted to
> SI; T(z) must be converted from keV to Joules before use in k(z).)
>
> For a node pair with this M(z), R(z), d(z), and k(z), the three force
> terms are:
>
>     F0 = -G * M^2 / d^2                                    (tier 0, monopole order; inverse-square)
>     F1 = beta_1 * (-G) * 2*M*(k/c^2)*(R/d) / d^2            (tier 1, dipole order; inverse-cube)
>     F2 = beta_2 * (-G) * (k/c^2)^2 * (R^2/d^2) / d^2        (tier 2, quadrupole order; inverse-fourth-power)
>
> where G and c are the standard physical constants. The net force used
> to build H(z) is F_total = F0 - F1 + F2 - F_accretion(z), where
> F_accretion(z) is the non-isotropic mass-accretion correction:
>
>     F_accretion(z) = mdot(z) * f_coh * f_merge * sqrt(G*M(z)/R(z))
>     mdot(z) = 1.1 * H_LCDM(z) * M(z)
>
> using H_LCDM(z) = H0_planck_si * E(z), and the f_merge, f_coh values
> given in `assumptions.yaml`. The specific acceleration term is
> (F_total / (M(z)/2)) / d(z), and H(z)^2 is built by integrating this
> term (divided by (1+z)) over z, anchored so H(z=z_SHOES) equals a
> chosen target value exactly.
>
> `assumptions.yaml` contains everything else needed for this, including
> the 31-point Cosmic Chronometer dataset (under `cosmic_chronometer_data`),
> the SH0ES and DESI anchor points (under `data_anchors`), and all
> scaling-law and accretion constants used above. It does not contain the
> force-law or scaling-law formulas themselves -- those are given above,
> not in the file.
>
> Using only the assumptions in that file and the formulas above, please
> actually write and execute Python code -- don't just describe what the
> code would do. If you find that anything you need is genuinely missing
> from the file, say so explicitly rather than inventing a substitute
> value.
>
> 1. Implement the scaling laws, force law, and accretion correction
>    exactly as given above.
> 2. Construct H(z) as described above.
> 3. Using the 31-point Cosmic Chronometer data, the SH0ES point (at
>    z=0.0233), and the DESI point (at z=2.33) — all given in
>    `assumptions.yaml` — jointly fit the two free coupling constants
>    (beta_1, beta_2), with H0_anchor either free or fixed at a target
>    value, to minimize chi-squared across all 33 points.
> 4. Reproduce the seven-row table given in `assumptions.yaml` under
>    `fitted_configurations`: for each row, report H0_anchor, beta_1,
>    beta_2, chi2_33, and the Pearson correlation r_33, and compare
>    against the stated values.
> 5. Report any mismatch explicitly. Do not silently accept a
>    close-enough result without stating the discrepancy.

---

## A finding from testing this prompt (dry run)

An earlier draft of this prompt described the force law only in prose
("a monopole, a dipole, and a quadrupole"), without giving the actual
formulas. Testing it as an isolated step revealed that this was not
actually sufficient: `assumptions.yaml` supplies numbers, not the
mathematical structure connecting them, and an AI system without access
to the paper's own equations could not have derived F1 and F2 correctly
from the prose description alone. The formulas above were added to fix
this. This is exactly the kind of gap the dry run was meant to surface.

## A second finding from testing this prompt (genuinely independent this time)

The first gap (missing formulas) was caught by my own isolated-step test.
This second gap was caught by something stronger: the author actually
gave this prompt, together with `assumptions.yaml`, to a genuinely
separate AI session (a different tool entirely). That session correctly
refused to fabricate a fit, twice, because `assumptions.yaml` did not
actually contain the 31-point Cosmic Chronometer data -- despite this
prompt's step 4 claiming it was "given in `assumptions.yaml`." That claim
was false. The data lived only in a separate CSV and in hardcoded
arrays inside `generate_all_results.py` and `generate_all_figures.py`,
never in `assumptions.yaml` itself.

This has been fixed properly, not just patched: the 31-point data is now
embedded directly in `assumptions.yaml` under `cosmic_chronometer_data`,
and both scripts were refactored to load it (and the other fitted/anchor
values) from that file at runtime, rather than keeping separate hardcoded
copies that could silently drift out of sync with it. Fixing this also
surfaced a third, smaller issue: PyYAML does not parse unsigned-exponent
scientific notation (e.g. `1.4335e10`) as a float -- it silently becomes
a string, which only failed loudly once the scripts actually depended on
the parsed value being numeric. All such values in `assumptions.yaml`
now use explicit signs (`1.4335e+10`).

This is exactly the kind of thing a real independent session, run by
someone other than the archive's own author, is for. Bugs like this are
easy to miss when the same person (or AI) who wrote the data also writes
the code that consumes it, since both sides of the omission look
consistent to them.

## A third finding (also from the genuinely independent session)

The same independent session that caught the missing-data gap above,
re-run after that fix, caught a second real gap in the same prompt:
it described the top-level force law's formulas but only *instructed*
implementing the underlying node scaling laws ("implement... as
functions of redshift z") without actually giving their functional
forms. `assumptions.yaml` has the constants (M0, mass_exponent, T0,
B_slope, etc.) but never the equations connecting them -- those live
only in `multing_core.py`, which an independent session correctly does
not have access to. The session again refused to invent physics rather
than guess, which is the right behavior.

Fixed by adding the complete scaling-law formulas to the prompt itself
(see above), matching exactly what `multing_core.py` implements. Tested
in an isolated step before re-sending: a fresh implementation, using
only the corrected prompt text and `assumptions.yaml`, reproduced the
paper's unconstrained-row result exactly (H0=73.216, chi2_33=15.751,
r_33=0.9659).

## Status of this check: completed successfully

A genuinely independent AI session (a different tool, in a fresh
conversation, with real Python code execution confirmed before
proceeding) was given this prompt together with `assumptions.yaml`
alone. It:

- Proved actual code execution first (evaluated `2**10`, produced a
  real downloadable file), before being trusted with anything further.
- Wrote a complete, self-contained script from the prompt's formulas
  and the file's values, with no reference to this archive's own code.
- Reported all eleven intermediate quantities at the z=0.5 test point.
  Every one was independently re-checked against `multing_core.py`
  afterward and matched to 7+ significant figures (relative differences
  ~1e-7-1e-8, consistent with ordinary floating-point precision, not a
  real discrepancy).
- Ran the full 3-parameter fit and obtained: H0_anchor=73.2160,
  chi2_33=15.7515, r_33=0.9659, beta_1=1.433479e10, beta_2=7.806760e17 --
  matching the paper's stated unconstrained_spotlighted values (73.22,
  15.75, 0.9659) closely enough to call an exact match given the
  precision quoted in the paper.

This is the completed, successful independent regeneration the
certification language in Sec. IV of the paper describes. It followed
two earlier attempts, in a different tool, that surfaced three real
specification gaps (documented above) and one tool-reliability problem
(a session that described code and results it had not actually executed,
and admitted this candidly when asked to show its source). Both of those
outcomes were useful, not wasted: the gaps they found are what made this
final, successful run possible.
