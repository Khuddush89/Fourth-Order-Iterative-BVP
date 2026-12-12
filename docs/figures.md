# Figure guide

All static scientific figures are supplied as 400-dpi PNG, PDF and SVG in `figures/static/`, except the three pre-R2 figures `fig_green_sections`, `fig_example` and `fig_convergence`, which were removed; their R2 versions are 200-dpi PNG files in `R2_revision/figures/`. Vector text and lines are retained in PDF/SVG where possible; original 3D surfaces are rasterized at 400 dpi. Use PNG for GitHub display and PDF/SVG for export.

| File stem | Caption / interpretation | Generator |
| --- | --- | --- |
| `fig_green_3d` | Green kernel surface and contours, parameters (1,2), including the diagonal. | `bvp4.figures` |
| `fig_green_sections` | Kernel sections, diagonal and integrated kernel W. R2 version (PNG, with the diagonal integral $D_G$): [`R2_revision/figures/fig_green_sections.png`](../R2_revision/figures/fig_green_sections.png). | `R2_revision/scripts/make_figures.py` |
| `fig_dGdz` | First kernel derivative, sampled optimal value and explicit upper bound. | `bvp4.figures` |
| `fig_example` | Base displacement and slope, lambda=0.01, compared with invariant-set bounds. R2 version (PNG, both parameter pairs): [`R2_revision/figures/fig_example.png`](../R2_revision/figures/fig_example.png). | `R2_revision/scripts/make_figures.py` |
| `fig_convergence` | Discrete increments and relative mesh / collocation discrepancies. R2 version (PNG, with the a posteriori bound): [`R2_revision/figures/fig_convergence.png`](../R2_revision/figures/fig_convergence.png). | `R2_revision/scripts/make_figures.py` |
| `fig_lambda` | Equilibrium profiles and load-dependent surface for loads below the sufficient uniqueness threshold. | `bvp4.figures` |
| `fig_ell_iter` | Operator parameter study and comparison with feedback removed. | `bvp4.figures` |
| `fig_feedback` | Difference from feedback-free model and relative contribution; higher-load curves have no uniqueness claim. | `bvp4.figures` |
| `research_overview` | Four-panel atlas of regenerated kernels, profiles, iteration increments and refinement. | `bvp4.motion` |
| `picard_snapshot` | Final frame of actual discrete Picard iteration at lambda=10. | `bvp4.motion` |
| `load_sweep_snapshot` | Final frame at lambda=40, showing displacement, composition and projected sensing. | `bvp4.motion` |
| `green_sections_snapshot` | Final Green-kernel section at source coordinate s=1. | `bvp4.motion` |

## Animated counterparts

- `figures/animated/picard.gif`: actual iteration index progression, with no interpolation between iterates.
- `figures/animated/load_sweep.gif`: 60 solved load values, 0.5 to 40, on fixed axes. Not physical time evolution.
- `figures/animated/green_sections.gif`: 45 exact kernel sections as s varies from 0 to 1.
- `assets/animations/workflow.gif`: conceptual research stages, without simulated run statistics.
- `assets/banners/header.gif`: restrained type-on subtitle over actual kernel-section artwork.

Every GIF has a static alternative. Motion is encoded as raster GIF frames because GitHub's SVG support does not guarantee animation. The SVG files here are deliberately static. Assets do not depend on third-party image services.

Regenerate with `python run_all.py --figures-only` from the repository root. Inspect the [motion generator](../src/bvp4/motion.py) for axis ranges, frame timing and exported-array definitions.

[README](../README.md)
