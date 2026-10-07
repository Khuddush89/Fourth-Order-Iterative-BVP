# Validation record

Validation date: 2026-10-07. This record describes local execution before packaging, not a hosted CI result or a formal proof of all manuscript results.

| Check | Outcome |
| --- | --- |
| Python syntax and execution | All supplied Python files compiled; computational modules, runner, example and validation scripts executed successfully. |
| Scientific unit tests | 9 tests passed: kernel positivity/symmetry, factorization by independent quadrature, integral and eigenfunction identities, derivative jump/boundaries, projection/weights, endpoint defect, mesh/collocation comparison, manufactured exact solution, input and failure handling. |
| Full experiment reproduction | 389 numerical fields agreed with the supplied baseline under relative tolerance 2e-4 and absolute tolerance 5e-12. |
| Reproduction exclusions | Roundoff-dominated `history` / `errors` arrays are regenerated but excluded from baseline equality; all other fields are compared. |
| Scientific figures | All 8 original figure families regenerated; additional atlas and 3 animation snapshots generated. PNG, PDF and SVG outputs are included. |
| Media | Static figures and branding inspected visually; all GIF frames decoded, frame durations checked, and distinct frames confirmed. SVG XML parsed; no scripting or unsupported SVG animation. Five GIFs contain 31 header frames, 6 workflow frames, 15 Picard frames, 60 load-sweep frames and 45 Green-section frames. |
| README and documentation | 77 local file links and section anchors checked. Only the supplied ORCID and email are live external README links; the Git clone command is a clearly marked placeholder. |
| CITATION.cff | Validated against CFF 1.2.0 using cffconvert 2.0.0. Unknown fields remain commented TODOs. The offline repository checker additionally checks required fields and identifier shapes. |
| Workflows | Both GitHub Actions files parse as YAML and pass structural checks. Hosted execution requires upload to GitHub and has not been claimed. |
| Dependencies | Pinned requirements match the actual computation environment; pyproject declarations agree. |
| Notebook | Notebook format validated and every code cell executed successfully. |
| Exclusion | Only table-body `.tex` fragments and figure-only `.pdf` files are permitted. No manuscript, highlighted manuscript or paper PDF is included. |

## Re-run the checks

```bash
python -m unittest discover -s tests -v
python run_all.py
python scripts/check_reproduction.py
python scripts/check_repository.py
```

Optional full citation-schema validation in a separate environment:

```bash
python -m pip install cffconvert
cffconvert --validate --infile CITATION.cff
```

The exact Python and package versions used for the numerical run are recorded in [results/environment.json](../results/environment.json). The production numerical requirements do not depend on citation-validation or notebook-execution packages.

## Limits of validation

Tests provide evidence for the implementation in the documented parameter range. They do not certify theorems, exact errors, new convergence rates, behavior at arbitrary parameters, publication status or live GitHub rendering. The sampled collocation reference, endpoint derivative defect and continuous-versus-discrete distinction are explained in [numerics.md](numerics.md).

[README](../README.md)
