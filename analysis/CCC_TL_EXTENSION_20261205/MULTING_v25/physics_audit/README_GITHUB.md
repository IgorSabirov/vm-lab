# MULTING v25 — independent physics and statistics audit

A separate audit layer; the original donor archive and code are not modified.

The four files `physics_audit_bundle.tar.xz.b64.00` through `.03` contain the 14-file reproducibility package as sequential base64 chunks. The workflow concatenates these parts, decodes the archive and verifies its SHA-256 before extraction. The package contains independent code, verifier, source crosswalk, covariance and systematics CSVs, machine-readable results, reproduction log, bibliography, MANIFEST and the Result 11 evidence note.

Bundle SHA-256:
f154a9a8a9f8f1fb3ad81dd7c2bb3174cfda77618c38f2b3a81cf7250e50a4a9

The manifest inside the archive enumerates every file and hash. The audit validates the original Zenodo ZIP SHA-256 and pinned author-code hashes before fitting. It imports the author's multing_core.py read-only.

To run locally, concatenate the four `.b64.00`–`.b64.03` parts in order, decode to `physics_audit_bundle.tar.xz`, verify SHA-256 `f154a9a8a9f8f1fb3ad81dd7c2bb3174cfda77618c38f2b3a81cf7250e50a4a9`, extract, install requirements.txt, then run audit.py and verify_results.py from the extracted directory. Set MULTING_ARCHIVE and MULTING_SOURCE_ZIP to the pinned vendor/archive and source_archive paths in this repository.

The independent GitHub Actions workflow extracts the same package, executes it against the pinned donor source, verifies the outputs and uploads generated results/logs/CSVs as an Actions artifact.

Scientific limits: the 15x15 Moresco covariance is a source-based reconstruction; the 33x33 covariance is partial/hybrid, not a complete covariance for all 33 points. Result 11 remains unresolved: a pairwise velocity dispersion is not the signed mean pairwise infall velocity. This audit is not empirical validation of the proposed force law and does not promote any scientific status.
