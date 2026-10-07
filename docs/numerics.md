# Numerical method and scientific scope

The source is the supplied revision of *A Class of Fourth-Order Iterative Functional BVPs with State-Dependent Arguments*. The repository retains its formulas and experiment settings.

## Nyström discretization

On $z_i=i/N$, use trapezoidal weights $w_0=w_N=1/(2N)$ and $w_j=1/N$ otherwise. For a nodal vector $U$, form

$$
V_j=(\mathcal I_N U)(\psi(U_j)),\qquad
(T_NU)_i=\lambda\sum_{j=0}^{N}w_jG(z_i,z_j)f(z_j,U_j,V_j).
$$

Here $\mathcal I_N$ is piecewise linear interpolation and $\psi(p)=\min(1,\max(0,p))$. Starting from zero, compute $U^{n+1}=T_NU^n$ and stop when the maximum increment is below the requested tolerance. The solver raises an error for invalid inputs, non-finite iterates or exhausted iterations. A small increment alone is not a certified error bound for the continuous problem.

After termination, $F_j$ is recomputed from the final nodal iterate. The natural interpolant is $u_N(z)=\lambda\sum_jw_jG(z,z_j)F_j$. Its values at nodes differ from the stored nodal vector by a final fixed-point residual of tolerance size. Its composition `iterate2` uses this kernel interpolant; the discrete iteration uses piecewise linear interpolation. These are deliberately distinct.

## Independent collocation

`solve_collocation` writes the fourth-order equation as four first-order equations and calls SciPy `solve_bvp`. The nonlocal feedback is frozen at the previous outer iterate. The convergence comparison uses 2001 monitoring points. The final differential equation is solved against the frozen previous feedback; the outer tolerance controls its change, but this is not an exact analytic solution. All four boundary conditions are imposed directly.

Mesh studies evaluate the discrepancy to this reference on 4001 sample points. These sampled maxima approximate supremum norms. They do not constitute rigorous interval enclosures. The reference uses collocation tolerance $10^{-11}$ and outer tolerance $10^{-13}$.

## Boundary behavior

For each interior source point, the kernel meets the four boundary conditions. At the endpoint source $s=1$, its left third derivative is $G_{zzz}(1,1)=-1$. Thus

$$
u_N(0)=u_N''(0)=u_N'(1)=0,\qquad u_N'''(1)=-\lambda F_N/(2N).
$$

The natural interpolant is not a globally classical $C^4$ solution: its third derivative has jumps at source nodes. The first-order endpoint derivative defect is distinct from the displacement's observed second-order refinement behavior. `tests/test_science.py` verifies the jump and endpoint formula independently.

## Theoretical bounds versus observations

- The exact kernel formulas and the continuous invariant-set conditions summarize manuscript Sections 2–4.
- $L_G$ is an explicit, generally nonoptimal upper bound. `max_abs_dGdz` gives a grid search plus local numerical refinement, not a global optimization certificate.
- $q<1$ and the geometric error estimate concern the continuous map $T$, on the stated invariant set.
- The supplied discrete maps are tested numerically. Neither their measured ratios nor their stopping counts are a proof that the continuous contraction estimate applies to $T_N$.
- The rounded load thresholds $79.18$ and $23.77$ are sufficient ranges derived from the invariant-set estimates. Crossing them does not establish nonexistence or multiplicity.
- For loads beyond the sufficient uniqueness threshold, the reported curve is the discrete limit starting from zero.
- The kernel uses differences of hyperbolic expressions. Very large or nearly equal positive $\ell_1,\ell_2$ can cause overflow or cancellation. The supplied parameter range is the validated scope; coalescent-parameter asymptotics are not implemented.

## Experiment settings

| Study | Parameters |
| --- | --- |
| Kernel constants and stiffness | $(\ell_1,\ell_2)=(0.5,1),(1,2),(1,3),(2,4),(3,6)$ |
| Base example | $\lambda=0.01$, $N=400$ |
| Increment histories | $\lambda=0.01,1,10,20,40$, $N=400$, tolerance $10^{-14}$ |
| Mesh / reference | $\lambda=0.01,10$; $N=25,50,100,200,400,800,1600$, plus $3200$ for doubling; tolerance $10^{-15}$ |
| Load table | $\lambda=0.01,1,5,10,15,20,40,60$, $N=400$ |
| Feedback comparison | $\lambda=10,20,40$, including a zero iterative-feedback control |
| Endpoint defect | $N=100,200,400,800,1600$ at $\lambda=0.01,10$ |

Original figure surfaces sometimes use coarser grids for rendering, as explicitly defined in `src/bvp4/figures.py`. Motion uses 400 intervals and exports its complete arrays. No random draws or external data are used.

[README](../README.md)
