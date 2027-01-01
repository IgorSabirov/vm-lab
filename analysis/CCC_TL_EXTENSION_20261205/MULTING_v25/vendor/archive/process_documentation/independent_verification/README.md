# Independent verification artifacts

These are the actual files produced by a genuinely independent AI
session (a different tool, fresh conversation, given only
`regenerate_prompt.md`'s prompt and `assumptions.yaml`), not a
transcript or a description of them.

- `hello_world.txt` — the execution-proof file it was asked to create
  before anything else, to confirm it was actually running code rather
  than describing it.
- `multing_fit.py` — its complete, self-contained implementation. The
  only edit made before archiving: the hardcoded input path was changed
  from that session's own upload path to a local one, so the script runs
  standalone. No other change.

This script was re-run directly (not just read) against this archive's
own `assumptions.yaml` as a final confirmation, and reproduced every
value exactly: H0_anchor=73.2160, chi2_33=15.7515, r_33=0.9659, matching
`fitted_configurations.unconstrained_spotlighted`'s stated 73.22, 15.75,
0.9659. See `../notable_corrections_summary.md` and
`../../code/regenerate_prompt.md` for the full account of how this
result was reached, including three real gaps found and fixed along the
way.
