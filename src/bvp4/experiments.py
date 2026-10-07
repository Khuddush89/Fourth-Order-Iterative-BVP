"""
All numerical experiments reported in Section 5 of the manuscript.

Running this script writes
    results/results.json        every number quoted in the text and tables
    results/table_*.tex         LaTeX bodies of the tables
"""
import json
import os

import numpy as np
from scipy.optimize import brentq

from .green_function import A_G, Gamma_G, L_G, int_diag, max_abs_dGdz, first_eigenvalue
from .solver import solve_nystrom, solve_collocation, f_example, psi

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "..", "results"))
os.makedirs(OUT, exist_ok=True)

# data of the smart-beam example
ALPHA1, ALPHA2 = 1.0 / 8.0, 1.0 / 10.0
F0 = float(np.sin(1.0))              # max |f(z,0,0)| = max |sin z| on [0,1]
L1, L2 = 1.0, 2.0
XF = np.linspace(0.0, 1.0, 4001)     # fine grid for norms of the interpolant


def M_f(L):
    """M_f(L) = max{|f(z,u,v)| : z in [0,1], |u|,|v| <= L} for f = u/8 + v/10 + sin z."""
    return F0 + (ALPHA1 + ALPHA2) * L


def minimal_ball(lam, l1=L1, l2=L2):
    """Smallest (L, k) satisfying (4.1)-(4.2) with equality, and the contraction constant q."""
    a, lg = A_G(l1, l2), L_G(l1, l2)
    if lam * a * (ALPHA1 + ALPHA2) >= 1.0:
        return None
    L = lam * a * F0 / (1.0 - lam * a * (ALPHA1 + ALPHA2))
    k = lam * lg * M_f(L)
    q = lam * a * (ALPHA1 + ALPHA2 * (1.0 + k))
    return float(L), float(k), float(q)


def solution_norms(S):
    u = S(XF)
    du = S.derivative(XF)
    u2 = S.iterate2(XF)
    return dict(norm_u=float(np.max(np.abs(u))), norm_du=float(np.max(np.abs(du))),
                norm_u2=float(np.max(np.abs(u2))), u_at_1=float(S(1.0)[0]),
                min_u=float(np.min(u)), iterations=len(S.history))


def fmt_num(x):
    """Four significant digits; scientific notation outside [1e-3, 1e3)."""
    if x != 0 and (abs(x) < 1e-3 or abs(x) >= 1e3):
        return "$" + fmt_sci(x) + "$"
    if x == 0:
        return "0"
    e = int(np.floor(np.log10(abs(x))))
    dec = max(0, 3 - e)
    return f"{x:.{dec}f}"


def fmt_sci(x, d=3):
    if x == 0:
        return "0"
    e = int(np.floor(np.log10(abs(x))))
    m = x / 10**e
    if abs(round(m, d) - 10.0) < 1e-12:
        m, e = 1.0, e + 1
    return f"{m:.{d}f}\\times10^{{{e}}}"


def main():
    R = {}

    # ---------------------------------------------------------------- E0
    pairs = [(0.5, 1.0), (1.0, 2.0), (1.0, 3.0), (2.0, 4.0), (3.0, 6.0)]
    rows = []
    for (a, b) in pairs:
        mx, arg = max_abs_dGdz(a, b)
        S = solve_nystrom(a, b, 10.0, N=400, tol=1e-12)
        nr = solution_norms(S)
        mb = minimal_ball(10.0, a, b)
        rows.append(dict(l1=a, l2=b, A_G=float(A_G(a, b)), Gamma_G=float(Gamma_G(a, b)),
                         int_diag=float(int_diag(a, b)), L_G=float(L_G(a, b)),
                         max_dGdz=mx, argmax_dGdz=arg, mu1=float(first_eigenvalue(a, b)),
                         lam10=nr, L_min10=mb[0], k_min10=mb[1], q10=mb[2]))
    R["constants"] = rows

    # ---------------------------------------------------------------- E1
    lam = 0.01
    a, lg = A_G(L1, L2), L_G(L1, L2)
    L, k = 1.0, 1.0
    ex = dict(lam=lam, f0=F0, alpha1=ALPHA1, alpha2=ALPHA2, A_G=float(a), L_G=float(lg),
              M_f_1=float(M_f(1.0)),
              cond41=float(lam * a * M_f(L)), cond42=float(lam * lg * M_f(L)),
              q11=float(lam * a * (ALPHA1 + ALPHA2 * (1 + k))))
    Lm, km, qm = minimal_ball(lam)
    ex.update(L_min=Lm, k_min=km, q_min=qm)
    S = solve_nystrom(L1, L2, lam, N=400, tol=1e-14)
    ex["solution"] = solution_norms(S)
    ex["history"] = S.history
    R["example"] = ex

    # ---------------------------------------------------------------- thresholds
    lamE = 1.0 / (A_G(L1, L2) * (ALPHA1 + ALPHA2))
    lamU = brentq(lambda t: minimal_ball(t)[2] - 1.0, 1.0, lamE - 1e-6)
    R["thresholds"] = dict(lambda_E=float(lamE), lambda_U=float(lamU))

    # ---------------------------------------------------------------- E2
    # Theoretical quantities (continuous operator T, Theorem 4.2) use only the constants:
    #   q from (4.7) with (L, k) = (L_*, k_*), and n_q = smallest n with
    #   q^n * ||u_1 - u_0|| / (1 - q) <= 1e-12, where ||u_1 - u_0|| = ||T 0|| <= lam*A_G*f0.
    # Numerical quantities (discrete map T_N, N = 400): observed ratio rho of successive
    # increments and the number n_it of iterations until ||U^{n+1} - U^n|| < 1e-12.
    hist = {}
    for lam_ in [0.01, 1.0, 10.0, 20.0, 40.0]:
        S = solve_nystrom(L1, L2, lam_, N=400, tol=1e-14, maxit=2000)
        mb = minimal_ball(lam_)
        e = S.history
        ratios = [e[i + 1] / e[i] for i in range(len(e) - 1) if e[i + 1] > 1e-11]
        rho = ratios[-1]
        n_it = next(i + 1 for i, x in enumerate(e) if x < 1e-12)
        q = mb[2] if mb else None
        bound_u1 = lam_ * A_G(L1, L2) * F0
        n_q = (int(np.ceil(np.log(1e-12 * (1 - q) / bound_u1) / np.log(q)))
               if (q is not None and q < 1) else None)
        hist[str(lam_)] = dict(errors=e, q=q, rho_obs=float(rho), n_it=n_it, n_q=n_q,
                               bound_u1=float(bound_u1))
    R["convergence"] = hist

    # ---------------------------------------------------------------- E3
    mesh = {}
    Ns = [25, 50, 100, 200, 400, 800, 1600]
    for lam_ in [0.01, 10.0]:
        col, nout = solve_collocation(L1, L2, lam_, tol=1e-11, outer_tol=1e-13)
        ucol = col.sol(XF)[0]
        sols = {N: solve_nystrom(L1, L2, lam_, N=N, tol=1e-15, maxit=3000) for N in Ns + [3200]}
        rows = []
        for N in Ns:
            uN = sols[N].u
            u2N = sols[2 * N].u[::2]
            eN = float(np.max(np.abs(uN - u2N)))
            dN = float(np.max(np.abs(sols[N](XF) - ucol)))
            rows.append(dict(N=N, e_N=eN, d_N=dN, norm=float(np.max(np.abs(uN)))))
        for i in range(len(rows) - 1):
            rows[i]["eoc"] = float(np.log2(rows[i]["e_N"] / rows[i + 1]["e_N"]))
            rows[i]["eoc_d"] = float(np.log2(rows[i]["d_N"] / rows[i + 1]["d_N"]))
        # boundary residuals of the collocation reference
        Y0, Y1 = col.sol(0.0), col.sol(1.0)
        mesh[str(lam_)] = dict(rows=rows, colloc_outer=nout, colloc_nodes=int(col.x.size),
                               colloc_bc=[float(Y0[0]), float(Y0[2]), float(Y1[1]), float(Y1[3])],
                               colloc_norm=float(np.max(np.abs(ucol))))
    R["mesh"] = mesh

    # ---------------------------------------------------------------- E4
    lam_rows = []
    for lam_ in [0.01, 1.0, 5.0, 10.0, 15.0, 20.0, 40.0, 60.0]:
        mb = minimal_ball(lam_)
        S = solve_nystrom(L1, L2, lam_, N=400, tol=1e-12, maxit=5000)
        nr = solution_norms(S)
        lam_rows.append(dict(lam=lam_, L_min=mb[0], k_min=mb[1], q=mb[2], **nr))
    R["lambda_study"] = lam_rows

    # ---------------------------------------------------------------- E5: role of the iterative term
    it = {}
    for lam_ in [10.0, 20.0, 40.0]:
        S = solve_nystrom(L1, L2, lam_, N=400, tol=1e-13)
        S0 = solve_nystrom(L1, L2, lam_, f=lambda z, u, v: u / 8.0 + np.sin(z), N=400, tol=1e-13)
        u, u0 = S(XF), S0(XF)
        it[str(lam_)] = dict(max_diff=float(np.max(np.abs(u - u0))),
                             rel_diff=float(np.max(np.abs(u - u0)) / np.max(np.abs(u))),
                             norm_u=float(np.max(np.abs(u))), norm_u_noiter=float(np.max(np.abs(u0))))
    R["iterative_term"] = it

    # load at which the computed displacement first reaches 1 (the projection psi becomes active)
    def norm_minus_one(lam_):
        S = solve_nystrom(L1, L2, lam_, N=400, tol=1e-13, maxit=5000)
        return float(np.max(np.abs(S.u))) - 1.0
    lam_one = brentq(norm_minus_one, 20.0, 40.0, xtol=1e-10)
    R["feedback"] = dict(lambda_one=float(lam_one))

    # ---------------------------------------------------------------- E6: boundary conditions of u_N
    bcd = {}
    for lam_ in [0.01, 10.0]:
        col, _ = solve_collocation(L1, L2, lam_, tol=1e-11, outer_tol=1e-13)
        u3max = float(np.max(np.abs(col.sol(XF)[3])))
        rows = []
        for N in [100, 200, 400, 800, 1600]:
            S = solve_nystrom(L1, L2, lam_, N=N, tol=1e-15, maxit=3000)
            rows.append(dict(N=N, u0=float(S.derivative_k(0.0, 0)[0]), u2_0=float(S.derivative_k(0.0, 2)[0]),
                             u1_1=float(S.derivative_k(1.0, 1)[0]), u3_1=float(S.derivative_k(1.0, 3)[0]),
                             predicted=float(-lam_ * S.w[-1] * S.F[-1])))
        bcd[str(lam_)] = dict(rows=rows, max_u3_col=u3max)
    R["bc_defect"] = bcd

    with open(os.path.join(OUT, "results.json"), "w") as fh:
        json.dump(R, fh, indent=2)
    write_tables(R)
    return R


def write_tables(R):
    # Table: Green's function constants for several (l1, l2)
    lines = []
    for r in R["constants"]:
        lines.append(f"$({r['l1']:g},\\,{r['l2']:g})$ & {r['A_G']:.6f} & {r['Gamma_G']:.6f} & "
                     f"{r['L_G']:.6f} & {r['max_dGdz']:.6f}\\\\")
    open(os.path.join(OUT, "table_constants.tex"), "w").write("\n".join(lines) + "\n")

    # Table: (l1, l2)-study at lambda = 10
    lines = []
    for r in R["constants"]:
        s = r["lam10"]
        lines.append(f"$({r['l1']:g},\\,{r['l2']:g})$ & {r['L_min10']:.6f} & {r['k_min10']:.6f} & "
                     f"{r['q10']:.6f} & {s['iterations']} & {s['norm_u']:.6f} & {s['norm_du']:.6f}\\\\")
    open(os.path.join(OUT, "table_ell.tex"), "w").write("\n".join(lines) + "\n")

    # Table: convergence summary (theory | computation)
    lines = []
    for lam_, d in R["convergence"].items():
        q = d["q"]
        qs = fmt_num(q) if q is not None else "--"
        nq = str(d["n_q"]) if d["n_q"] is not None else "--"
        lines.append(f"{float(lam_):g} & {qs} & {nq} & {fmt_num(d['rho_obs'])} & {d['n_it']}\\\\")
    open(os.path.join(OUT, "table_convergence.tex"), "w").write("\n".join(lines) + "\n")

    # Table: mesh refinement
    lines = []
    rA, rB = R["mesh"]["0.01"]["rows"], R["mesh"]["10.0"]["rows"]
    for a, b in zip(rA, rB):
        eocA = f"{a['eoc']:.3f}" if "eoc" in a else "--"
        eocB = f"{b['eoc']:.3f}" if "eoc" in b else "--"
        lines.append(f"{a['N']} & ${fmt_sci(a['e_N'])}$ & {eocA} & ${fmt_sci(a['d_N'])}$ & "
                     f"${fmt_sci(b['e_N'])}$ & {eocB} & ${fmt_sci(b['d_N'])}$\\\\")
    open(os.path.join(OUT, "table_mesh.tex"), "w").write("\n".join(lines) + "\n")

    # Table: lambda study
    lines = []
    for r in R["lambda_study"]:
        lines.append(f"{r['lam']:g} & {fmt_num(r['L_min'])} & {fmt_num(r['k_min'])} & {fmt_num(r['q'])} & "
                     f"{r['iterations']} & {fmt_num(r['norm_u'])} & {fmt_num(r['norm_du'])} & {fmt_num(r['norm_u2'])}\\\\")
    open(os.path.join(OUT, "table_lambda.tex"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    R = main()
    print(json.dumps({k: R[k] for k in ["thresholds"]}, indent=2))
    ex = R["example"]
    print({k: ex[k] for k in ex if k not in ("history", "solution")})
    print(ex["solution"], ex["history"])
    for r in R["lambda_study"]:
        print(r)
    for lam_, m in R["mesh"].items():
        print(lam_, m["colloc_outer"], m["colloc_nodes"], m["colloc_bc"], m["colloc_norm"])
        for row in m["rows"]:
            print("   ", row)
    print(R["iterative_term"])
    for r in R["constants"]:
        print(r)
