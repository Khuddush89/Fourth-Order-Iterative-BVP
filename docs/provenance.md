# Provenance and repository changes

Source archive: `BVP4_JAMC_Revision_v2.zip`, supplied by the author. The clean manuscript was read to establish the scientific scope and authorship; it is not distributed here. The supplied `code/results/results.json` is preserved verbatim as `data/reference/source_results.json`. Source Python SHA-256 hashes are in `data/reference/source_checksums.json`.

## Retained

The explicit Green formulas, Nyström scheme, independent collocation method, experiment parameters, table-generating routines, and eight original plot families derive from the supplied code. Published status is not inferred from the archive's filename.

## Changed

- Moved code into the `bvp4` package and changed imports and output paths.
- Removed manuscript copying, clean-source generation and reviewer-response tooling.
- Corrected the solver docstring concerning the third-derivative endpoint defect.
- Added input checks and explicit failure on iteration exhaustion or non-finite Picard increments. Valid experiment settings and numerical schemes are unchanged.
- Raised original PNG figure resolution to 400 dpi and added SVG exports; retained figure-only PDFs.
- Added independent identity, manufactured-solution, mesh, boundary and failure-handling tests.
- Added in-memory GIF encoding and immediate frame decoding to avoid incomplete animation files.
- Added processed CSV exports, local branding, a workflow animation, an overview plot and three animations computed from actual solver outputs.
- Added reproducibility comparison, dependency declarations, CI and citation metadata.

`results/table_*.tex` contain table bodies only. No main manuscript, highlighted manuscript, reviewer letter, or paper PDF is present. The repository MIT license covers this distributed computational companion; it does not license the excluded manuscript.

[README](../README.md)
