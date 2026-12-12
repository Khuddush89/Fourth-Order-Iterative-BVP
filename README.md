<a id="top"></a>

<p align="center">
  <img src="assets/banners/header.gif" alt="Fourth-order iterative BVPs: Green kernel, fixed point, verified computation" width="100%">
</p>

<p align="center">
  <a href="#model">📘 Model</a> · <a href="#results">📊 Results</a> · <a href="#quickstart">🚀 Quick start</a> · <a href="#reproduce">⚙️ Reproduce</a> · <a href="#citation">🎓 Cite</a>
</p>

<p align="center">
  <img src="assets/icons/status.svg" alt="Research: revision companion">
  <img src="assets/icons/python.svg" alt="Python 3.12">
  <a href="LICENSE"><img src="assets/icons/license.svg" alt="License: MIT"></a>
  <img src="assets/icons/data.svg" alt="Data: computational">
  <img src="assets/icons/doi.svg" alt="DOI: not assigned">
  <img src="assets/icons/version.svg" alt="Computational companion version 1.0.0">
</p>

# A Class of Fourth-Order Iterative Functional BVPs with State-Dependent Arguments

**Explicit Green kernels • state-dependent feedback • reproducible numerical analysis**

Computational companion to the research manuscript by **Mahammad Khuddush**. This repository studies a fourth-order beam equation in which the unknown displacement determines a sensing location. It provides the Green kernel, Nyström–Picard solver, independent collocation calculation, all eight manuscript figure families, numerical tables, and scientific animations.

> **Research status:** prepared from the supplied revision package. Publication and DOI metadata have not been supplied. The main manuscript source and paper PDF are intentionally maintained separately. Figure-only PDFs are included.

[Static header](assets/banners/header.png) · [Validation record](docs/validation.md) · [Upload guide](docs/github-upload.md)

<img src="assets/banners/divider.svg" alt="" width="100%">

<details>
<summary><strong>🧭 Table of contents</strong></summary>

- [Motivation](#motivation)
- [Mathematical model](#model)
- [Main theoretical results](#theory)
- [Research workflow](#workflow)
- [Numerical experiments and results](#results)
- [Scientific motion gallery](#motion)
- [Installation and quick start](#quickstart)
- [Reproducing the study](#reproduce)
- [Repository structure](#structure)
- [Citation](#citation)
- [Author and acknowledgements](#author)
- [License and contributions](#license)

</details>

<a id="r2"></a>
## 🔁 R2 revision scripts

The folder [`R2_revision/`](R2_revision/README.md) contains the scripts used for the R2 revision (JAMC-D-26-03163R2). They are separate from the original companion code, which is unchanged.

- **Corrected bound:** the admissible constant is $A_G=W(1)=\max_{z}\int_0^1G(z,s)\,ds$, given in closed form. For $(\ell_1,\ell_2)=(1,2)$, $A_G=0.0561321$, while the diagonal integral $\int_0^1G(s,s)\,ds=0.0465967$ is not an upper bound (`green_constants.py`).
- **Mesh study:** $N=25,\dots,1600$, with mesh-doubling differences and experimental orders (`run_all.py`).
- **SciPy collocation check:** an independent solution from `scipy.integrate.solve_bvp`, compared with the Nyström approximation.
- **A posteriori error bound** $\beta_N=\|Tu_N-u_N\|_\infty/(1-q_*)$.
- **Exact-solution test:** a manufactured problem with $u_{\rm ex}(z)=\tfrac12\sin(\pi z/2)$, for $(\ell_1,\ell_2)=(1,2)$ and $(0.5,1)$.

To run them, `cd R2_revision/scripts` and execute `python green_constants.py`, `python run_all.py`, `python run_tables2.py`, `python extra_checks.py`, `python make_figures.py` and `python make_tables.py`. They need mpmath and sympy in addition to `requirements.txt`. See [`R2_revision/README.md`](R2_revision/README.md) for details.

> **Note:** running the root `run_all.py` regenerates the pre-R2 tables and figures; the R2 versions are in [`R2_revision/`](R2_revision/README.md) (tables in `results/table_R2_*.tex`).

<a id="motivation"></a>
## 🔬 Motivation

In a state-dependent sensing model, the measured displacement is evaluated at a location determined by the displacement itself. The projected composition $u\circ\psi\circ u$ keeps that location inside the beam domain. It also introduces a nonlinear dependence that must be controlled in both the fixed-point analysis and the numerical discretization.

The study combines a closed-form Green representation with an invariant set of bounded Lipschitz functions. The computations examine equilibrium profiles, feedback strength, Picard increments, mesh refinement, and agreement with a second numerical method. These are mathematical model computations; no experimental beam measurements are used.

<a id="model"></a>
## 📘 Mathematical model

For $0<\ell_1<\ell_2$, $\lambda>0$, and $z\in(0,1)$,

$$
u^{(4)}(z)-(\ell_1^2+\ell_2^2)u''(z)+\ell_1^2\ell_2^2u(z)
=\lambda f\!\left(z,u(z),u(\psi(u(z)))\right),
$$

$$
u(0)=u''(0)=0,\qquad u'(1)=u'''(1)=0,
\qquad \psi(p)=\min\{1,\max\{0,p\}\}.
$$

The computational example uses

$$
f(z,u,v)=\frac18u+\frac1{10}v+\sin z,
\qquad (\ell_1,\ell_2)=(1,2).
$$

| Symbol | Meaning | Default |
| :--- | :--- | :--- |
| $u$ | Beam displacement in the mathematical model | Computed |
| $u(\psi(u(z)))$ | State-dependent feedback | Projected to $[0,1]$ |
| $\ell_1,\ell_2$ | Linear operator parameters | $1,2$ |
| $\lambda$ | Load / feedback scaling parameter | $0.01$ in the base example |
| $N$ | Uniform mesh intervals | $400$ |

<details>
<summary><strong>🧮 Green representation and constants</strong></summary>

$$
\Phi_y(z,s)=\frac{\sinh(y\min\{z,s\})\cosh(y(1-\max\{z,s\}))}{y\cosh y},
\qquad
G(z,s)=\frac{\Phi_{\ell_1}(z,s)-\Phi_{\ell_2}(z,s)}{\ell_2^2-\ell_1^2}.
$$

$$
(Tu)(z)=\lambda\int_0^1G(z,s)f\!\left(s,u(s),u(\psi(u(s)))\right)\,ds.
$$

$$
A_G=\frac{(1-\operatorname{sech}\ell_1)/\ell_1^2-(1-\operatorname{sech}\ell_2)/\ell_2^2}{\ell_2^2-\ell_1^2},
\qquad L_G=\frac{1-\operatorname{sech}\ell_2}{\ell_2^2}.
$$

For $(\ell_1,\ell_2)=(1,2)$, $A_G\approx0.0561321$, $L_G\approx0.1835494$, and $\max G\approx0.0931935$. The explicit bound $L_G$ is not the optimal derivative bound; the latter is approximately $0.1274173$ for this pair.

</details>

<a id="theory"></a>
## 🧠 Main theoretical results

The following summarizes the supplied manuscript; this companion does not introduce new theorems.

| Result | Hypotheses and scope |
| :--- | :--- |
| **Positive Green kernel** | Factorization into two Dirichlet–Neumann kernels; $G(z,s)>0$ when $z,s>0$; symmetry and explicit integral bounds. |
| **Existence** | For continuous $f$, Schauder applies on $\mathcal B(L,k)$ if $\lambda A_G M_f(L)\le L$ and $\lambda L_G M_f(L)\le k$. |
| **Uniqueness** | Under the stated global Lipschitz condition, $q=\lambda A_G[\alpha_1+\alpha_2(1+k)]<1$ gives uniqueness in $\mathcal B(L,k)$ and among solutions with $\|u\|_\infty\le L$. |
| **Continuous Picard convergence** | For $u_0\in\mathcal B(L,k)$, $\|u_n-u^*\|_\infty\le q^n\|u_1-u_0\|_\infty/(1-q)$. |
| **Positivity** | The nonnegative / strictly positive assumptions on $f$ in the manuscript's positivity corollary apply. |

Here $\mathcal B(L,k)$ consists of functions with supremum norm at most $L$ and Lipschitz constant at most $k$, and $M_f(L)=\max_{z\in[0,1],\,|u|,|v|\le L}|f(z,u,v)|$.

For the supplied example, the sufficient existence range is approximately $0<\lambda<79.18$; the sufficient uniqueness and continuous Picard range is approximately $0<\lambda<23.77$. These are **sufficient thresholds**, not nonexistence or bifurcation thresholds. The continuous contraction theorem is not a theorem about the discretized map $T_N$.

[Detailed numerical scope](docs/numerics.md) · [↑ Back to top](#top)

<a id="workflow"></a>
## ⚙️ Research workflow

![Research workflow from model to verified results](assets/animations/workflow.gif)

[Static workflow](assets/animations/workflow.png). The validation stage uses a collocation method that does not call the Green kernel, together with mesh refinement and endpoint checks.

<a id="results"></a>
## 📊 Numerical experiments and representative results

![Computational atlas: Green kernel, equilibria, Picard increments, and mesh refinement](figures/static/research_overview.png)

*The atlas uses regenerated numerical outputs. Mesh discrepancies are sampled against the independent collocation reference; they are not exact solution errors.*

| Experiment | What it measures | Output |
| :--- | :--- | :--- |
| 🧮 Kernel study | Constants, kernel sections, first derivative | [Figures 1–3](docs/figures.md) |
| 📘 Base example | Displacement and slope at $\lambda=0.01$ | [Figure 4](R2_revision/figures/fig_example.png) |
| 📉 Iteration and mesh | Successive increments, mesh doubling, collocation discrepancy | [Figure 5](R2_revision/figures/fig_convergence.png) |
| 📈 Load dependence | Equilibrium changes as $\lambda$ varies | [Figure 6](figures/static/fig_lambda.png) |
| 🔬 Parameter and feedback studies | Changes in $(\ell_1,\ell_2)$ and removal of the iterative term | [Figures 7–8](docs/figures.md) |
| ⚖️ Boundary defect | Third derivative at the right endpoint | [JSON results](results/results.json) |

Selected values for $(\ell_1,\ell_2)=(1,2)$, computed on $N=400$:

| $\lambda$ | $L_*$ | $k_*$ | Continuous $q$ | Computed $\|u_N\|_\infty$ |
| ---: | ---: | ---: | ---: | ---: |
| $0.01$ | $0.0004724$ | $0.001545$ | $0.0001264$ | $0.0003293$ |
| $10$ | $0.5406$ | $1.7678$ | $0.2255$ | $0.3577$ |
| $20$ | $1.264$ | $4.133$ | $0.7166$ | $0.8271$ |
| $40$ | $3.818$ | $12.49$ | $3.309$ | $2.369$ |

The $\lambda=40$ row reports the computed limit from a zero initial iterate; the displayed sufficient contraction condition does not establish uniqueness for that load. Refinement at $\lambda=0.01$ and $10$ shows an **observed order near two** for displacement values.

<details>
<summary><strong>⚖️ Important discretization detail</strong></summary>

The natural Nyström interpolant satisfies $u_N(0)=u_N''(0)=u_N'(1)=0$ exactly, but

$$
u_N'''(1)=-\frac{\lambda F_N}{2N}.
$$

The fourth endpoint condition therefore has a first-order defect. This is separate from the observed second-order convergence of displacement values. The original solver docstring incorrectly stated that all four boundary conditions were exact; this repository corrects it and tests the defect formula.

</details>

<a id="motion"></a>
## 🎞️ Scientific motion gallery

### Picard iteration: profile and measured increment

![Actual discrete Picard iterates and their increments](figures/animated/picard.gif)

Each frame is an actual iterate for $\lambda=10$, $N=400$, starting from zero. The right panel shows successive increments, not error against an exact solution. [Static alternative](figures/static/picard_snapshot.png).

<details>
<summary><strong>📈 Load sweep and state-dependent sensing</strong></summary>

![Load sweep with projected sensing location](figures/animated/load_sweep.gif)

Sixty separately solved loads from $0.5$ to $40$, with fixed plot scales. Projection saturation occurs where $u_N(z)\ge1$. Frames beyond the sufficient uniqueness threshold show the discrete limit from zero without a uniqueness claim. This is parameter variation, not time evolution. [Static alternative](figures/static/load_sweep_snapshot.png).

</details>

<details>
<summary><strong>🧮 Moving through Green-kernel sections</strong></summary>

![Green sections as source coordinate varies](figures/animated/green_sections.gif)

The source coordinate $s$ moves from $0$ to $1$; the marker shows $(s,G(s,s))$. Every frame is evaluated from the closed-form kernel. [Static alternative](figures/static/green_sections_snapshot.png).

</details>

All GIFs are local assets. There are no remote typing services, fake statistics, JavaScript embeds, or animated SVG dependencies. Animation arrays are available in [motion_data.npz](data/processed/motion_data.npz); [the generator](src/bvp4/motion.py) supplies the complete frame definitions.

<img src="assets/banners/divider.svg" alt="" width="100%">

<a id="quickstart"></a>
## 🚀 Installation and quick start

Use **Python 3.12**. Extract the repository ZIP, then open a terminal in its root directory:

```bash
python -m venv .venv
# macOS / Linux:
source .venv/bin/activate
# Windows PowerShell instead:
# .venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python examples/beam_demo.py --load 10 --intervals 400
```

The example prints the load, mesh size, computed maximum displacement, iteration count, final increment, and third-derivative boundary defect.

<details>
<summary><strong>Clone, Conda, and optional editable installation</strong></summary>

After publishing, replace `YOUR_USERNAME` and the repository name if needed:

```bash
git clone https://github.com/YOUR_USERNAME/Fourth-Order-Iterative-BVP.git
cd Fourth-Order-Iterative-BVP
python -m pip install -r requirements.txt
```

Conda alternative, run from the repository root:

```bash
conda env create -f environment.yml
conda activate iterative-bvp
```

To import `bvp4` from other projects, use an editable installation:

```bash
python -m pip install -e .
```

The supplied runner and example do not require installation of the local package. Standalone execution directly inside `src/bvp4/` is not supported; use the runner or `python -m bvp4.MODULE` after installing.

</details>

<a id="reproduce"></a>
## 💻 Reproducing the study

```bash
# Full experiment set, tables, 8 original figure families, atlas and animations:
python run_all.py

# Regenerate visual outputs using existing results.json:
python run_all.py --figures-only

# Numerical outputs and original figure families, without motion assets:
python run_all.py --no-motion

# Independent scientific tests:
python -m unittest discover -s tests -v

# Compare regenerated data with the supplied revision's numerical baseline:
python scripts/check_reproduction.py

# Links, media, citation fields, workflows, structure and source exclusion:
python scripts/check_repository.py
```

The full study includes grids up to **$N=3200$** and uses dense kernel matrices. Allow several minutes and several GB of available memory; runtime varies with hardware. No random seed is needed because these computations are deterministic. The runner limits numerical-library threading for reproducibility and records the actual environment.

| Output | Purpose |
| :--- | :--- |
| [results/results.json](results/results.json) | Full regenerated experiment results |
| [data/processed](data/processed) | CSV tables and animation arrays |
| [figures/static](figures/static) | 400-dpi PNG, figure-only PDF, SVG |
| [figures/animated](figures/animated) | Scientific GIFs |
| [results/environment.json](results/environment.json) | Exact execution environment |
| [data/reference](data/reference) | Unmodified supplied numerical baseline and source hashes |
| [notebooks/01_explore.ipynb](notebooks/01_explore.ipynb) | Optional computational walkthrough |

The notebook needs Jupyter separately (`python -m pip install jupyterlab`); all core reproduction runs without it. Tests are also configured in [GitHub Actions](.github/workflows/ci.yml), and a manual [reproduction workflow](.github/workflows/reproduce.yml) uploads regenerated results as an artifact.

[Figure captions and generation map](docs/figures.md) · [Validation details](docs/validation.md) · [↑ Back to top](#top)

<a id="structure"></a>
## 🗂️ Repository structure

| Directory / file | Contents |
| :--- | :--- |
| `src/bvp4/` | Kernel formulas, numerical solvers, experiments, plotting, data exports |
| `examples/` | Command-line beam example |
| `notebooks/` | Executable exploratory notebook |
| `data/reference/` | Input archive's numerical record |
| `data/processed/` | Regenerated CSV tables and motion data |
| `results/` | JSON results, environment metadata, table-only LaTeX fragments |
| `figures/static/` | Publication-quality figures |
| `figures/animated/` | Actual iteration and parameter animations |
| `assets/` | Local motion header, workflow and badges |
| `tests/`, `scripts/` | Scientific and repository checks |
| `docs/` | Numerical method, provenance, validation, figure guide, upload instructions |
| `.github/` | CI, manual reproduction, issue and pull-request templates |

The compact Python package keeps a small numerical project easy to navigate. No empty placeholder subpackages are required.

<a id="citation"></a>
## 🎓 Citation

Machine-readable software metadata is in [CITATION.cff](CITATION.cff). Its unknown DOI and repository URL fields are commented TODOs so the file remains valid. This BibTeX entry refers to the computational companion:

```bibtex
@misc{khuddush_iterative_bvp_code,
  author = {Khuddush, Mahammad},
  title = {A Class of Fourth-Order Iterative Functional BVPs with
           State-Dependent Arguments: Computational Companion},
  year = {2026},
  note = {Computational companion, version 1.0.0}
}
```

**Metadata placeholders:** repository URL = `TO_BE_ADDED_AFTER_UPLOAD`; paper journal, publication year, volume, pages and DOI = `TO_BE_CONFIRMED`; software DOI = `NOT_ASSIGNED`. These placeholders are not bibliographic claims. Add the real software URL after upload and add a preferred paper citation only when its metadata is confirmed.

<a id="author"></a>
## 👤 Author and acknowledgements

**Dr. Mahammad Khuddush**  
Department of Mathematics, Vignan's Institute of Information Technology (Autonomous), Visakhapatnam, India  
School of Sciences, Woxsen University, Hyderabad, India  
Affiliations reproduced from the supplied manuscript.

[ORCID: 0000-0002-1236-8334](https://orcid.org/0000-0002-1236-8334) · [Email](mailto:khuddush89@gmail.com)

The computations use NumPy, SciPy, Matplotlib and Pillow. The manuscript states that no external datasets or financial support from public, commercial, or non-profit funding agencies were used. Repository provenance and modifications are documented in [docs/provenance.md](docs/provenance.md).

<a id="license"></a>
## 🤝 License and contributions

The code, computational data, repository documentation and generated figures in this package are supplied under the [MIT License](LICENSE). The separately maintained manuscript is outside the scope of this repository license.

Please read [CONTRIBUTING.md](CONTRIBUTING.md) and the [Code of Conduct](CODE_OF_CONDUCT.md). Numerical changes should include an independent check, an explanation of any changed result, and updated figures where relevant.

<img src="assets/banners/divider.svg" alt="" width="100%">

<p align="center"><strong>Transparent mathematics. Reproducible computation.</strong><br>Computational companion · Mahammad Khuddush<br><a href="#top">↑ Back to top</a></p>
