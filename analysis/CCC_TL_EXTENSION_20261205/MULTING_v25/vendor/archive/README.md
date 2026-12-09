# Supplemental archive for "Multi-Tier Newtonian Gravity: A Cosmic-Node-Based Alternative to LCDM for the Hubble Tension"

Thomas J. Buckholtz, 2026.

This archive was built and tested iteratively, including several rounds
of independent verification (see `process_documentation/` for that full
history). The independent regeneration check described in the paper's
subsection "How this work was produced, and what author certification means
here" (Discussion, Sec. IV) has completed successfully — see `code/regenerate_prompt.md`
and `process_documentation/notable_corrections_summary.md` for the full
account, including the real gaps found and fixed along the way.

## Terminology note (v21)

The paper and this archive name the three force terms by multipole order:
monopole (tier 0, `F0`, inverse-square, attractive), dipole (tier 1, `F1`,
inverse-cube, repulsive) and quadrupole (tier 2, `F2`, inverse-fourth-power,
attractive). **All three terms are angularly isotropic.** The names denote
the order of the distance dependence in a multipole-style hierarchy, not
any dipolar or quadrupolar angular structure. Earlier versions of this
archive, and the files under `process_documentation/` (a historical record,
left unchanged), use the words "dipole" and "quadrupole" without this
clarification.

## Changelog

- **v25** (relative to v23): one corrected table row and added checks. The
  paper's five-lens-time table previously placed the point where H(z)
  bottoms out (net force zero) at z=0.086, 12.69 billion years after the Big
  Bang, and the text said the expansion rate began rising "roughly 1.1
  billion years ago". This archive's code puts the minimum of H(z) at
  z~0.099, 12.53 billion years after the Big Bang (about 1.27 billion years
  ago), so the paper now gives 0.099, 12.53 and "roughly 1.3". In
  `code/generate_all_results.py` (Result 12), the node check now uses
  (0.099, 12.53) and three new checks test the H(z) minimum's redshift,
  time and lookback time. No data, parameter or fitted result changed;
  `results/generate_all_results_output.txt` was regenerated.
- **v23** (relative to v21): one corrected value, one added check, and a
  refreshed README. (1) The paper's Discussion previously stated that
  H(z) for the spotlighted case turns over near z~10.6 and reaches zero
  near z~17.5; this archive's code gives z~10.3 and z~17.0 (confirmed with
  finer grids), so the paper's stated values were corrected to match the
  code, and `code/generate_all_results.py` (Result 7) now checks those two
  values, and the two LCDM-divergence redshifts (~3.1, ~4.0), against the
  paper's stated values instead of only printing them. (2) The paper's
  Results text previously gave 47.72 for the last row of Table II; the table
  and this archive give 47.77, and the text was corrected. (3) The
  "Mapping" section below was rewritten to match the paper's current
  citations to this archive. No data, parameter, or fitted result changed;
  `results/generate_all_results_output.txt` was regenerated and differs from
  v21's only by the new Result 7 check lines. The dialogue log and the
  files under `process_documentation/` are unchanged.
- **v21** (relative to the previously published version): wording only. Added this terminology note; clarified the
  docstrings in `code/multing_core.py` and the formula annotations in
  `code/regenerate_prompt.md`; replaced the stale "How to cite" text. No
  computation, data, parameter or result changed: `code/generate_all_results.py`
  was re-run and its output is identical to `results/generate_all_results_output.txt`.
  The files under `process_documentation/independent_verification/` and the
  dialogue log are unchanged.

## Purpose

This archive exists for three distinct reasons (see the paper's own
subsection "Supplemental materials: archived in a DOI-bearing Zenodo file to
which references in this paper point" (Discussion, Sec. IV):

1. **Replication** — reproduce every specific numerical claim in the paper
   from nothing but this archive's contents and a standard Python
   environment.
2. **Auditability** — trace any specific number in the paper back to the
   exact calculation that produced it, without re-running anything (see
   the mapping table below, and the labeled blocks in
   `code/generate_all_results.py`).
3. **Extensibility** — change one isolated assumption (e.g. the choice of
   SH0ES's redshift, `code/assumptions.yaml`) and see how it propagates.

```
code/
  multing_core.py          canonical force-law and H(z) implementation
  assumptions.yaml          every fixed numerical input, with provenance
  generate_all_results.py   reproduces every numbered result below
  generate_all_figures.py   reproduces the paper's two main figures
  regenerate_prompt.md      prompt for independent AI regeneration, and
                             the full account of testing it
data/
  cosmic_chronometer_31pt.csv
  sh0es.csv
  desi_dr2_lya.csv
results/
  generate_all_results_output.txt   full output of the run behind this README
figures/
  README.md                 verification results (pixel-level comparison)
  multing_intro_figure_archive_verification_copy.pdf
  multing_data_errorbars_figure_archive_verification_copy.pdf
process_documentation/
  README.md                 what this folder is and isn't
  dialogue_log.pdf          20-day transcript of the AI-assisted development
                             dialogue (12 July - 1 August 2026)
  notable_corrections_summary.md   curated index into the log above
  independent_verification/        the actual files from a genuinely
                                    independent AI regeneration session
```

## Quick start

```
cd code
pip install -r ../requirements.txt
python3 generate_all_results.py
python3 generate_all_figures.py
```

The first prints every result in the paper, each one checked against the
paper's own stated value, with any mismatch printed loudly rather than
hidden. The second regenerates both of the paper's main figures; see
`figures/README.md` for a pixel-level comparison against the paper's own
figures (one is a pixel-perfect match, the other differs by 72 pixels
out of 1.57 million — a single rendering artifact).
The full output of the results run is saved at
`results/generate_all_results_output.txt`.

## Mapping: this paper's Zenodo citations -> this archive

This paper cites this archive (Buckholtz2026Zenodo07) 18 times in
total. Those citations fall into two groups: 13 tied to a specific,
reproducible numbered result, and 5 that reference the archive more
generally. Each group is covered in its own subsection below. Locations
are given by the paper's section and subsection names.

### Result-specific citations

Each row corresponds to one citation, in the order it appears in the
paper, together with the specific block in `generate_all_results.py`
that reproduces it. These are all completed, verified results, not
open items -- see "Current limitations" further below for the (small
number of) things that remain imperfect.

| # | Paper location | What it covers | Script block | Status |
|---|---|---|---|---|
| 1 | Results | Table II, all 7 rows | `Result 1` | Verified, exact match |
| 2 | Results | Extant (fixed-Planck) LCDM benchmark | `Result 2,3,4` | Verified |
| 3 | Results | Adjusted (freely-optimized) LCDM benchmark | `Result 2,3,4` | Verified |
| 4 | Results | Apples-to-apples LCDM benchmark | `Result 2,3,4` | Verified |
| 5 | Results (force-term decomposition, spotlighted case) | The table of force-term shares at four redshifts, plus the cross-row pattern check | `Result 5a`, `Result 5b` | Verified, exact match |
| 6 | Results (force-term decomposition, SH0ES-anchored case) | The table of force-term shares at four redshifts, plus the cross-row pattern check | `Result 5a`, `Result 5b` | Verified, exact match |
| 7 | Results (recap remarks) | q(0), spotlighted case (phantom-regime discussion) | `Result 6` | Verified |
| 8 | Discussion, "Circumstances where this framework should not be expected to be accurate" | High-z turnover (~z=10.3), H^2 going negative (~z=17.0), and LCDM divergence points (~z=3.1, ~z=4.0) | `Result 7` | Verified (checks added in v23) |
| 9 | Discussion, "Comparing LCDM and MULTING regarding degrees of freedom" | Omega_k floating test | `Result 8` | Verified |
| 10 | Discussion, "What drives the fit: a force-term decomposition" | Ingredient growth factors z=1.965->0.070, and F0's peak share | `Result 9` | Verified (also corrected a stale number in the paper itself; see below) |
| 11 | Discussion, "SH0ES's redshift, DESI's redshift, and robustness to the choice" | Robustness table across real SH0ES z range | `Result 10` | Verified |
| 12 | Discussion, "H0,anchor: what it represents, and why it remains free-floating" | H0~11 km/s/Mpc circularity finding | `Result 11` | Approximately reconstructed (see "Current limitations") |
| 13 | Discussion, "Perspective regarding a possible third multibillion-year era" | s, sdot, sddot trajectory, transition times, and the five-lens-time table (all 8 rows, plus LCDM's own transition time, and the H(z) minimum) | `Result 12` | Verified (minimum row corrected in v25) |

### Other citations to this archive

The remaining 5 citations reference this archive in a general way,
rather than a specific numbered result:

- **Methods, "Artificial intelligence (AI) usage in this work's
  development"**, citing this archive for the 20-day dialogue transcript
  -- see `process_documentation/dialogue_log.pdf` directly.
- **Discussion, "Supplemental materials: archived in a DOI-bearing Zenodo
  file to which references in this paper point"** (opening sentence):
  "Reference [cite] archives supplemental material for this paper,"
  followed by the three purposes of this archive (replication,
  auditability, extensibility).
- **Discussion, "How this work was produced, and what author
  certification means here"** (first paragraph), citing this archive's
  curated index of specific instances of the verification process --
  see `process_documentation/notable_corrections_summary.md`.
- **The same subsection** (third paragraph), stating that the author's
  certification extends to the paper's substantive claims but not, in
  the same way, to this archive's internal contents, and describing the
  independent verification process covered in detail under "Development
  history" below.
- **Acknowledgments**, citing this archive for some core development
  dialogue (input prompts and outputs) -- again, see
  `process_documentation/dialogue_log.pdf`. Later manuscript-editing
  sessions are not included in this archive.

## Development history

This section is historical context, not a list of open problems —
everything described here has been resolved. Kept for transparency,
consistent with this paper's certification approach (Discussion, Sec. IV).

- **A citation-audit finding: Result 5 didn't actually cover what its
  citation promised.** A systematic review of all 18 of the paper's
  citations to this archive (not just the ones with a script block)
  found that the paper's Table "For-the-headline" and Table
  "For-the-SHOES-anchored" — each reporting the force-term breakdown at
  four different redshifts (z=1.965, 1.07, 0.5, 0.070) for one fixed
  case — were not actually reproduced anywhere. The archive's old
  Result 5 checked something different: the same z=1.07 breakdown
  across Table II's seven fitted configurations, not the paper's own
  multi-redshift table. Fixed by adding a proper reproduction of both
  actual tables (now Result 5a), keeping the original cross-row check
  as a clearly-labeled second, separate check (Result 5b). All eight
  rows across both tables (40 individual values) now verified exactly
  against the paper's stated figures.

- **The independent regeneration check completed successfully.** Three
  real gaps were found and fixed along the way (see
  `code/regenerate_prompt.md` for the full account of each):
  1. `assumptions.yaml` claimed to contain the 31-point Cosmic Chronometer
     data but didn't — it lived only in a separate CSV and hardcoded
     arrays. Fixed by embedding the data directly in `assumptions.yaml`
     and refactoring both scripts to load all shared values from that
     one file at runtime, rather than keeping copies that could drift
     apart. This also surfaced a PyYAML quirk: unsigned-exponent numbers
     like `1.4335e10` silently parse as strings, not floats; fixed by
     adding explicit signs throughout.
  2. The prompt described the top-level force law but only *instructed*
     implementing the underlying scaling laws, without giving their
     actual formulas. Fixed by adding the complete scaling-law formulas
     to the prompt, matching `multing_core.py` exactly.
  3. One additional session (a different tool) described code and
     results it had not actually executed, and admitted this candidly
     when pressed to show its source — a tool-reliability issue, not a
     specification gap.

  After these fixes, a genuinely independent AI session (different tool,
  fresh conversation, real code execution confirmed before proceeding)
  reproduced every intermediate quantity at a fixed test point and the
  final 3-parameter fit, matching `multing_core.py` to 7+ significant
  figures. The author independently re-ran that session's actual script
  directly, not just its transcript, and confirmed the same result.

- **Result 9 corrected a real, if minor, inconsistency in the paper
  itself.** Early verification found `r_X` and `k_X` growth factors
  (2.94, 3.30) that didn't match the paper's then-stated values
  (2.90, 3.38). Root cause: those two paper figures were stale, computed
  under an old Om=0.30 value before an Om=0.30->0.315 correction was
  made everywhere else in the paper. Confirmed by re-deriving both
  figures under Om=0.30, which reproduced the stale numbers almost
  exactly. The paper's text was corrected to 2.94/3.30 to match.

## Current limitations

Unlike the section above, these are genuinely still imperfect, not
just historical color.

- **Result 11 (H0~11 km/s/Mpc circularity finding) is only
  approximately reconstructed.** Both cited sources (Basilakos 2004 for
  s0~30 Mpc; Cen, Bahcall & Gramann 1994 for the pairwise cluster
  velocity) were located and the latter fetched directly, but that 1994
  paper doesn't tabulate its velocity statistic at the exact separation
  needed. The script interpolates between its two nearest tabulated
  points using three reasonable methods, giving 12.5-18.7 km/s/Mpc
  against the paper's stated ~11 — same order of magnitude, same
  qualitative conclusion, not an exact reproduction. Getting closer
  would require reading a value directly off Cen et al.'s Figure 3.
- **A small, related, lower-priority looseness**, found while checking
  Result 9: the paper's "F0's share never exceeds roughly 0.08%" is a
  looser bound than necessary (the true peak, per this archive's own
  code, is 0.058%). Not wrong, just not tight. Not fixed here.

## License

CC BY 4.0 — see `LICENSE.txt`. Matches the license preprints.org applies
to the paper itself.

## How to cite

```
Buckholtz, T. J. (2026). Supplemental material for "Multi-Tier Newtonian
Gravity: A Cosmic-Node-Based Alternative to LCDM for the Hubble Tension"
[Data set/Software]. Zenodo. https://doi.org/10.5281/zenodo.21204954
```

The DOI above (ending 21204954) is the Zenodo concept DOI: it always
resolves to the latest version of this archive. Each version also has its
own version DOI, listed on the Zenodo record page. The first published
version has the version DOI https://doi.org/10.5281/zenodo.21204955.
