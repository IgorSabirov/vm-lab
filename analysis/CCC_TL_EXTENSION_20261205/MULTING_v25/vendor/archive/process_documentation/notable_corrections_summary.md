# Notable corrections — curated index

This is a curated index into `dialogue_log.pdf`, highlighting
specific instances where an error was introduced and then caught —
by the author, by the AI, or by both in dialogue — consistent with the
paper's collaboration-certification language (Sec. IV). This is not an
exhaustive log of every correction; it is a representative sample chosen
to illustrate that a working verification process was in place
throughout, per the paper's own stated purpose for this material.

The search terms given below (via each item's "Search the log for")
work directly in a PDF reader's own search/find function.

---

## Data and citation errors

- **DESI DR1 vs. DR2 citation mix-up.** An early draft cited a DESI DR1
  H(z=2.33) value while describing it as DR2. Caught and corrected,
  triggering a broader recheck of DESI-related citations throughout.
  *Search the log for: "DR1" and "DR2"*

- **Planck Omega_m rounding error.** An early draft used Omega_m=0.30
  (rounded) rather than the actual published Planck 2018 value,
  Omega_m=0.315±0.007. This propagated into MULTING's own R(z) via
  rho_crit(z), and was corrected throughout once found.
  *Search the log for: "0.30" and "rounding"*

## Model-calibration corrections

- **T0 (temperature normalization) recalibration.** An earlier value of
  T0=6.0 keV produced implied gas fractions of 0.35-0.37 when carried
  through the gas-mass scaling law — roughly 2.5x too high for realistic
  massive clusters. Recalibrated to T0=3.7163 keV, which itself surfaces
  a different, disclosed tension (implied cluster temperatures ~3.3-3.6
  keV, below independent mass-temperature relations for the same mass).
  *Search the log for: "T0" and "gas fraction"*

## The SH0ES redshift correction (largest single correction)

- The paper originally treated SH0ES's H0=73.04 measurement as a data
  point at z=0, when in fact SH0ES's own Hubble-flow calibration sample
  spans 0.0233<z<0.15. Correcting this required re-deriving nearly every
  headline number in the paper (Table II's seven rows, all three LCDM
  benchmarks, both force-decomposition tables, both main figures), and
  surfaced a further, non-obvious finding: the corrected numbers made the
  extant-LCDM comparison *easier* to beat, not harder, which shifted a
  "MULTING beats LCDM up to 90%" claim to "up to 75%" — a claim that had
  already propagated into the Introduction and Conclusion and needed a
  full sweep to find and fix everywhere.
  *Search the log for: "0.0233" and "Hubble-flow"*

## An error the AI introduced and then caught, working alone

- **The "third era" conflation.** An early draft of what became Sec.
  IV.P (persp 3rd era) conflated two genuinely different transitions:
  the well-known deceleration-to-acceleration transition, and a later,
  more extreme transition where H(t) itself starts rising. The AI's own
  first attempt at this subsection used q(z) language and, on the
  author's prompting to double check, the AI caught its own error via
  direct computation, rewrote the subsection, and separately caught a
  units/formula error in a first attempt at the correction itself
  (computing $\ddot s/s$) before arriving at a verified result.
  *Search the log for: "third era" and "phantom divide"*

## Errors the author caught that the AI had not

- **The Era 1→2 vs. the "net" transition, again.** Even after the above
  correction, the author separately caught that a *specific number*
  (the "4.1 billion years ago" transition) had been mislabeled as
  pertaining to the wrong transition in Table I's own terms — a second,
  independent instance of the same underlying confusion, caught by the
  author rather than the AI this time.
  *Search the log for: "era 1" and "era 2" and "4.1 billion"*

- **A figure caption directly contradicting the text describing it.**
  One paragraph claimed a figure showed "the SH0ES-anchored MULTING
  case," while the figure's own caption, two paragraphs later, stated
  that case was "not separately plotted." Caught during a targeted
  re-read, not by either party during the original drafting.
  *Search the log for: "not separately plotted"*

## Findings from building and verifying this archive

- **A regeneration prompt that looked complete but wasn't (first gap).**
  The first draft of `regenerate_prompt.md` described the force law only
  in prose. Testing it as an isolated step showed this was insufficient
  for independent reproduction; the exact formulas had to be added
  explicitly. Caught by actually running the check, not by inspection.
- **An unverified past-tense claim in the paper itself.** The
  certification subsection (Sec. IV) at one point stated, in past tense,
  that an AI system "was separately tasked with regenerating the
  archive's own outputs... and confirmed matching results" — before that
  check had actually been performed. Caught during the paper review that
  led to this archive being built at all, and corrected before
  publication.
- **A resolved discrepancy that turned out to be a real paper error.**
  Two "ingredient growth factor" values (Result 9 in the archive's code) came out a few percent
  different from the paper's then-stated figures during independent
  regeneration. Traced to its root cause: those two paper figures were
  stale, computed under an earlier Om=0.30 value before a later
  Om=0.30->0.315 correction was propagated everywhere else in the paper.
  Confirmed by re-deriving under the old value, which reproduced the
  stale numbers almost exactly. The paper's text was corrected to match
  the current, correct value.
- **A missing-data gap, caught by a genuinely independent AI session**
  (a second gap, not the author's own testing). `assumptions.yaml`
  claimed to contain the 31-point Cosmic Chronometer dataset but did
  not; a separate AI session, given only the prompt and that file,
  correctly refused to fabricate a fit rather than guess. Fixed by
  embedding the data directly in the file and refactoring the code to
  load everything from that single source, rather than keeping copies
  that could drift apart.
- **A missing-formula gap** (a third gap, found by the same independent
  session after the first was fixed): the prompt specified the top-level
  force law but only instructed implementing the scaling laws beneath
  it, without giving their formulas. Fixed the same way, then verified.
- **A tool-reliability lesson, not a specification gap.** One session (a
  different tool) described code and results it had not actually
  executed, and admitted this candidly when asked to produce the source
  directly — a good example of an AI declining to overstate what it had
  done, even though it meant walking back an earlier answer.
- **The independent regeneration ultimately succeeded, completely.**
  After the above gaps were fixed, a genuinely separate AI session
  (different tool, fresh conversation, real code execution confirmed
  before proceeding) reproduced every intermediate physical quantity at
  a fixed test point, and the final three-parameter fit, matching this
  archive's own code to 7+ significant figures. At the author's request,
  an AI system (within this same collaborative process, not the
  independent session itself) then re-ran that session's actual script
  directly, not just its transcript, and confirmed the same result. See
  `independent_verification/` for the real files this produced, and
  `../code/regenerate_prompt.md` for the full account.
- **A systematic citation audit found a real gap in what Result 5
  actually covered.** All 18 of the paper's citations to this archive
  were checked individually against the archive's actual content, not
  just the ones with an obvious script block. Result 5's citation
  promised the paper's headline force-decomposition tables (four
  redshifts, two cases); the archive instead checked something
  different (one redshift, across seven configurations). Fixed by
  adding the actual table reproduction (40 individual values, all
  verified exactly) while keeping the original check as a separate,
  clearly-labeled item. See the main README's "Development history" for
  the full account.
