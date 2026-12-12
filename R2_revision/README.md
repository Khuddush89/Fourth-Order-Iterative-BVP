# R2 revision scripts (JAMC-D-26-03163R2)

Scripts used for the revised manuscript (R2) of *A Class of Fourth-Order Iterative Functional BVPs with State-Dependent Arguments*. They are kept separate from the original companion code in `src/bvp4/`, which is unchanged.

## What they compute

- **Corrected bound.** `green_constants.py` reproduces the referee's values for $(\ell_1,\ell_2)=(1,2)$: $\int_0^1 G(s,s)\,ds=0.046596727653$ and $\int_0^1 G(1,s)\,ds=0.0561320945149$. The admissible constant is $A_G=W(1)=\max_{z}\int_0^1 G(z,s)\,ds$, given in closed form by
  $$A_G=\frac{(1-\operatorname{sech}\ell_1)/\ell_1^2-(1-\operatorname{sech}\ell_2)/\ell_2^2}{\ell_2^2-\ell_1^2}.$$
  For $(1,2)$, $A_G=0.0561321$; for $(0.5,1)$, $A_G=0.1343717$. The diagonal integral $\int_0^1 G(s,s)\,ds$ is also reported, as a quantity that is not an upper bound.
- **Hypothesis verification** for the example at $\lambda=0.01$ for both $(\ell_1,\ell_2)=(1,2)$ and $(0.5,1)$ (`run_all.py`).
- **Mesh-refinement study** for $N=25,\dots,1600$, with mesh-doubling differences, experimental orders and the distance to the collocation solution.
- **Independent collocation check** with `scipy.integrate.solve_bvp` and a frozen state-dependent iterate.
- **A posteriori error bound** $\beta_N=\|Tu_N-u_N\|_\infty/(1-q_*)$ (Proposition 4.1 of the revised manuscript).
- **Exact-solution test**: a manufactured problem whose solution is $u_{\rm ex}(z)=\tfrac12\sin(\pi z/2)$, for both parameter pairs.

## Requirements

Python 3.10 or later with numpy, scipy, matplotlib, mpmath and sympy:

```bash
python -m pip install -r requirements.txt mpmath sympy
```

## How to run

From `R2_revision/scripts/`:

```bash
python green_constants.py             # referee check and Green constants (30 digits)
python run_all.py                     # constants, verification, mesh study, collocation, a posteriori bounds, exact-solution test -> results.json
python run_tables2.py                 # Picard table, dependence on lambda and on (l1,l2) -> results2.json
python extra_checks.py                # thresholds with the diagonal integral, residual-grid robustness -> extra.json
python make_figures.py                # writes ../figures/fig_{green_sections,example,convergence,exact}.png
python make_tables.py                 # writes ../../results/table_R2_*.tex
python check_manuscript_numbers.py    # checks numbers against results/table_R2_*.tex (or pass the manuscript .tex path)
```

`run_all.py` takes a few minutes. `bvp_core.py` holds the Green function, the Nyström/trapezoidal scheme with Picard iteration, the collocation reference solver and the operator $T$ used for the a posteriori bound. The committed `results*.json` and `results/table_R2_*.tex` are the outputs of these runs.
