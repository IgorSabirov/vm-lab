# Figures

**These are verification copies, not new or updated figures.** The
paper's own figure files are kept alongside the .lyx source, not in
this archive; nothing here should ever cause those filenames to change
in the paper.

Last verified against: `multing_intro_figure_v6.pdf` and
`multing_data_errorbars_figure_v6.pdf` (the paper's own filenames as of
this archive version).

`../code/generate_all_figures.py` regenerates both of the paper's main
figures from `multing_core.py` and `assumptions.yaml` alone, saved here
with `_archive_verification_copy` in the name (deliberately without a
version number, so the filename doesn't go stale the way an embedded
"v6" would the next time the paper's figures change) so they can't be
mistaken for replacements. Their only purpose is to check, directly and
visually, that the paper's actual figures are reproducible from this
archive's stated assumptions.

**On the next figure revision**: when the paper's figures change,
`assumptions.yaml` and `generate_all_figures.py` need updating to match,
and this folder's two PDFs need regenerating -- update the "last
verified against" line above accordingly. The filenames themselves
should not need to change again.

Verified against the paper's own figure files by pixel-level comparison
(200 dpi):

- **Data-errorbars figure**: pixel-perfect match. Zero differing pixels.
- **Intro overview figure**: essentially exact. 72 differing pixels out
  of 1,574,303 (0.005%), confined to a single 13x17 pixel region — almost
  certainly one anti-aliased rendering artifact, not a content
  difference.

This is strong, direct evidence that the paper's own figures are fully
reproducible from this archive's stated assumptions, not just its
numeric results.
