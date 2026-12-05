# SPARC master tables — CCC+SPARC input

This directory contains the two upstream SPARC master tables required by the
author's `CCC_SPARC/sparc_io.py` loader. The files are fetched from the SPARC
project's own website by
`.github/workflows/ccc-sparc-data-ingest.yml`.

## Files

| Repository file | Upstream file | Contents | Expected records |
|---|---|---|---:|
| `SPARC_Lelli2016c_mrt.txt` | `SPARC_Lelli2016c.mrt` (Table 1) | Global properties and references for the 175-galaxy sample | 175 |
| `SPARC_MassModels_Lelli2016c_mrt.txt` | `MassModels_Lelli2016c.mrt` (Table 2) | Fixed-width radial rotation-curve and baryonic mass-model measurements | 3,391 |

The repository filenames deliberately follow the names hard-coded by the
upstream `sparc_io.py`; the downloaded contents are not reformatted. The
downloaded file bytes are stored verbatim under those destination names.
`INGEST_RECEIPT.json` records the SHA-256 digest, byte length, line count,
record count, and retrieval timestamp for each file after the action succeeds.

## Provenance

- Official data page: <https://astroweb.case.edu/SPARC/>
- Table 1: <https://astroweb.case.edu/SPARC/SPARC_Lelli2016c.mrt>
- Table 2: <https://astroweb.case.edu/SPARC/MassModels_Lelli2016c.mrt>
- Master paper: Lelli, F., McGaugh, S. S. & Schombert, J. M. (2016),
  “SPARC: Mass Models for 175 Disk Galaxies with Spitzer Photometry and
  Accurate Rotation Curves”, *The Astronomical Journal*, 152, 157.
  <https://doi.org/10.3847/0004-6256/152/6/157>

The SPARC website asks users of the data to cite the master paper and the
original H I + H-alpha rotation-curve sources listed in Table 1 where relevant.
No separate dataset licence statement is asserted here; consult the upstream
SPARC project for the applicable terms.

## Scope and status

This is an upstream data-ingress step only. It does **not** run the CCC+TL
fitting pipeline, reproduce the paper's results, validate the CCC model, or
change `infra/external/contracts/CCC_SPARC.json`. The existing contract remains
`DRAFT` with execution disabled until a separate source-specific review and
pre-execution receipt authorize a scientific run.
