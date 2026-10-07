"""
Numerical solution of the iterative fourth-order BVP

    u'''' - (l1^2 + l2^2) u'' + l1^2 l2^2 u = lam * f(z, u(z), u(psi(u(z)))),
    u(0) = u''(0) = 0,  u'(1) = u'''(1) = 0,   psi(p) = min{1, max{0, p}}.

Two independent methods are implemented.

1. `solve_nystrom`: Picard iteration u_{n+1} = T_N u_n for the Nystrom
   discretisation of the Hammerstein equation u = lam * int_0^1 G(z,s) f(...) ds
   (composite trapezoidal rule on a uniform grid; the iterated value
   u(psi(u(s))) at off-grid points is obtained by linear interpolation).
   The natural Nystrom interpolant  u_N(z) = lam * sum_j w_j G(z, s_j) F_j
   satisfies three boundary conditions exactly; its third derivative at z=1
   equals -lam*F[-1]/(2*N), as explained in docs/numerics.md.

2. `solve_collocation`: no Green's function at all. The fourth-order equation
   is written as a first-order system and solved by scipy's collocation solver
   `solve_bvp`; the state-dependent term is frozen at the previous outer
   iterate, and the outer loop is repeated until the iterates agree.
"""
import numpy as np
from scipy.integrate import solve_bvp

from .green_function import green, green_dz


def psi(p):
    """Truncated projection of R onto [0, 1]."""
    return np.minimum(1.0, np.maximum(0.0, p))


def f_example(z, u, v):
    """Nonlinearity of the smart-beam example: f(z,u,v) = u/8 + v/10 + sin z."""
    return u / 8.0 + v / 10.0 + np.sin(z)


def trapezoid_weights(N):
    if not isinstance(N, (int, np.integer)) or isinstance(N, bool) or N < 1:
        raise ValueError("N must be a positive integer")
    w = np.full(N + 1, 1.0 / N)
    w[0] = w[-1] = 0.5 / N
    return w


class NystromSolution:
    def __init__(self, z, u, F, w, lam, l1, l2, history):
        self.z, self.u, self.F, self.w = z, u, F, w
        self.lam, self.l1, self.l2 = lam, l1, l2
        self.history = history

    def __call__(self, x):
        """Nystrom interpolant u_N(x)."""
        x = np.atleast_1d(np.asarray(x, dtype=float))
        K = green(x[:, None], self.z[None, :], self.l1, self.l2)
        return self.lam * K @ (self.w * self.F)

    def derivative(self, x):
        """Exact derivative of the Nystrom interpolant."""
        x = np.atleast_1d(np.asarray(x, dtype=float))
        K = green_dz(x[:, None], self.z[None, :], self.l1, self.l2)
        return self.lam * K @ (self.w * self.F)

    def derivative_k(self, x, k):
        """k-th derivative (k = 0,...,3) of the Nystrom interpolant."""
        from .green_function import green_dz2, green_dz3
        kern = {0: green, 1: green_dz, 2: green_dz2, 3: green_dz3}[k]
        x = np.atleast_1d(np.asarray(x, dtype=float))
        K = kern(x[:, None], self.z[None, :], self.l1, self.l2)
        return self.lam * K @ (self.w * self.F)

    def iterate2(self, x):
        """u^{[2]}(x) = u(psi(u(x))) evaluated with the interpolant."""
        ux = self(x)
        return self(psi(ux))


def solve_nystrom(l1, l2, lam, f=f_example, N=400, tol=1e-13, maxit=1000, u0=None,
                  keep_iterates=False):
    if not (np.isfinite([l1, l2, lam, tol]).all() and 0 < l1 < l2 and lam > 0 and tol > 0):
        raise ValueError("Require finite 0 < l1 < l2, lam > 0, tol > 0")
    if not isinstance(maxit, int) or maxit < 1:
        raise ValueError("maxit must be a positive integer")
    w = trapezoid_weights(N)
    z = np.linspace(0.0, 1.0, N + 1)
    Gm = green(z[:, None], z[None, :], l1, l2)
    u = np.zeros(N + 1) if u0 is None else np.array(u0, dtype=float)
    if u.shape != (N + 1,) or not np.isfinite(u).all():
        raise ValueError("u0 must contain N+1 finite values")
    history = []
    iterates = [u.copy()] if keep_iterates else None
    F = None
    for _ in range(maxit):
        v = np.interp(psi(u), z, u)
        F = f(z, u, v)
        unew = lam * Gm @ (w * F)
        err = float(np.max(np.abs(unew - u)))
        history.append(err)
        u = unew
        if keep_iterates:
            iterates.append(u.copy())
        if not np.isfinite(err):
            raise RuntimeError("Picard iteration produced non-finite values")
        if err < tol:
            break
    else:
        raise RuntimeError(f"Picard iteration did not converge in {maxit} steps")
    # values F consistent with the final iterate (for the interpolant)
    v = np.interp(psi(u), z, u)
    F = f(z, u, v)
    S = NystromSolution(z, u, F, w, lam, l1, l2, history)
    S.iterates = iterates
    return S


def solve_collocation(l1, l2, lam, f=f_example, tol=1e-10, outer_tol=1e-12,
                      max_outer=200, n0=201):
    if not (np.isfinite([l1, l2, lam, tol, outer_tol]).all()
            and 0 < l1 < l2 and lam > 0 and tol > 0 and outer_tol > 0):
        raise ValueError("Require finite 0 < l1 < l2, lam > 0 and positive tolerances")
    if not isinstance(max_outer, int) or max_outer < 1 or not isinstance(n0, int) or n0 < 2:
        raise ValueError("Require max_outer >= 1 and n0 >= 2 as integers")
    a, b = l1**2 + l2**2, (l1 * l2) ** 2
    x = np.linspace(0.0, 1.0, n0)
    y = np.zeros((4, x.size))
    v_fun = lambda t: np.zeros_like(t)
    xf = np.linspace(0.0, 1.0, 2001)
    u_prev = np.zeros_like(xf)
    sol = None
    n_outer = 0
    for n_outer in range(1, max_outer + 1):
        vf = v_fun

        def rhs(t, Y, vf=vf):
            return np.vstack([Y[1], Y[2], Y[3],
                              a * Y[2] - b * Y[0] + lam * f(t, Y[0], vf(t))])

        def bc(Ya, Yb):
            return np.array([Ya[0], Ya[2], Yb[1], Yb[3]])

        sol = solve_bvp(rhs, bc, x, y, tol=tol, bc_tol=tol, max_nodes=200000)
        if not sol.success:
            raise RuntimeError(sol.message)
        u_new = sol.sol(xf)[0]
        change = float(np.max(np.abs(u_new - u_prev)))
        u_prev = u_new
        x, y = sol.x, sol.y
        v_fun = (lambda s_: (lambda t: s_.sol(psi(s_.sol(t)[0]))[0]))(sol)
        if change < outer_tol:
            break
    else:
        raise RuntimeError(f"Collocation outer loop did not converge in {max_outer} steps")
    return sol, n_outer


if __name__ == "__main__":
    for lam in [0.01, 10.0]:
        S = solve_nystrom(1.0, 2.0, lam, N=400)
        sol, nout = solve_collocation(1.0, 2.0, lam)
        xf = np.linspace(0, 1, 401)
        diff = np.max(np.abs(S(xf) - sol.sol(xf)[0]))
        print(f"lam={lam}: iterations={len(S.history)}, ||u||={np.max(np.abs(S.u)):.10e}, "
              f"collocation outer={nout}, max|u_N - u_col|={diff:.3e}")
        print("   history:", ["%.3e" % e for e in S.history[:8]])
