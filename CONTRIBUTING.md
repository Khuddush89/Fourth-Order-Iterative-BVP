# Contributing

Please use a focused issue or pull request to describe the mathematical or computational change. State the relevant equation, parameters, software versions, expected behavior and observed result.

Before proposing a change:

```bash
python -m unittest discover -s tests -v
python scripts/check_repository.py
```

For numerical changes, also run `python run_all.py` and `python scripts/check_reproduction.py`. If a justified change alters the baseline comparison, explain it and preserve the original reference data; do not overwrite the baseline just to pass a check. Add an independent mathematical identity, analytic case or collocation comparison where appropriate.

Use clear function docstrings, explicit tolerances, and readable plots. Keep continuous theorems separate from discrete observations. Do not add main manuscript sources or paper PDFs. Include only original contributions or material you have permission to distribute under this repository's MIT license.

[Code of conduct](CODE_OF_CONDUCT.md)
