"""
Green's function of the fourth-order problem

    u''''(z) - (l1^2 + l2^2) u''(z) + l1^2 l2^2 u(z) = g(z),   0 < z < 1,
    u(0) = u''(0) = 0,   u'(1) = u'''(1) = 0,          0 < l1 < l2,

together with the constants used in the existence and uniqueness theorems.

Notation (as in the manuscript):
    Phi_y(z, s) = sinh(y*min(z,s)) * cosh(y*(1 - max(z,s))) / (y*cosh(y))
        -> Green's function of  -v'' + y^2 v = h,  v(0) = 0, v'(1) = 0;
    G(z, s) = (Phi_{l1}(z, s) - Phi_{l2}(z, s)) / (l2^2 - l1^2);
    W(z)    = int_0^1 G(z, s) ds  (closed form, increasing in z);
    A_G     = max_z W(z) = W(1);
    Gamma_G = max_{z,s} G(z, s) = G(1, 1);
    L_G     = (1 - sech l2) / l2^2  (Lipschitz constant of z -> G(z, s)).
"""
import numpy as np
from scipy.optimize import minimize


def phi_kernel(y, z, s):
    """Second-order kernel Phi_y(z, s) (vectorised)."""
    z = np.asarray(z, dtype=float)
    s = np.asarray(s, dtype=float)
    m = np.minimum(z, s)
    M = np.maximum(z, s)
    return np.sinh(y * m) * np.cosh(y * (1.0 - M)) / (y * np.cosh(y))


def green(z, s, l1, l2):
    """Fourth-order Green's function G(z, s) (vectorised)."""
    return (phi_kernel(l1, z, s) - phi_kernel(l2, z, s)) / (l2**2 - l1**2)


def green_dz(z, s, l1, l2):
    """Partial derivative dG/dz (continuous across z = s)."""
    z = np.asarray(z, dtype=float)
    s = np.asarray(s, dtype=float)
    d = l2**2 - l1**2
    left = (np.cosh(l1 * z) * np.cosh(l1 * (1 - s)) / np.cosh(l1)
            - np.cosh(l2 * z) * np.cosh(l2 * (1 - s)) / np.cosh(l2)) / d
    right = (np.sinh(l2 * s) * np.sinh(l2 * (1 - z)) / np.cosh(l2)
             - np.sinh(l1 * s) * np.sinh(l1 * (1 - z)) / np.cosh(l1)) / d
    return np.where(z <= s, left, right)


def green_dz2(z, s, l1, l2):
    """Second derivative d^2G/dz^2 (continuous on [0,1])."""
    z = np.asarray(z, dtype=float)
    s = np.asarray(s, dtype=float)
    d = l2**2 - l1**2
    left = (l1 * np.sinh(l1 * z) * np.cosh(l1 * (1 - s)) / np.cosh(l1)
            - l2 * np.sinh(l2 * z) * np.cosh(l2 * (1 - s)) / np.cosh(l2)) / d
    right = (l1 * np.sinh(l1 * s) * np.cosh(l1 * (1 - z)) / np.cosh(l1)
             - l2 * np.sinh(l2 * s) * np.cosh(l2 * (1 - z)) / np.cosh(l2)) / d
    return np.where(z <= s, left, right)


def green_dz3(z, s, l1, l2):
    """Third derivative d^3G/dz^3; the branch z <= s is used on the diagonal, so that
    green_dz3(1, 1) is the one-sided derivative of G(., 1) at z = 1 (value -1)."""
    z = np.asarray(z, dtype=float)
    s = np.asarray(s, dtype=float)
    d = l2**2 - l1**2
    left = (l1**2 * np.cosh(l1 * z) * np.cosh(l1 * (1 - s)) / np.cosh(l1)
            - l2**2 * np.cosh(l2 * z) * np.cosh(l2 * (1 - s)) / np.cosh(l2)) / d
    right = (l2**2 * np.sinh(l2 * s) * np.sinh(l2 * (1 - z)) / np.cosh(l2)
             - l1**2 * np.sinh(l1 * s) * np.sinh(l1 * (1 - z)) / np.cosh(l1)) / d
    return np.where(z <= s, left, right)


def w_second_order(y, z):
    """int_0^1 Phi_y(z, s) ds = (1 - cosh(y(1-z))/cosh y) / y^2."""
    return (1.0 - np.cosh(y * (1.0 - np.asarray(z, dtype=float))) / np.cosh(y)) / y**2


def W(z, l1, l2):
    """int_0^1 G(z, s) ds in closed form."""
    return (w_second_order(l1, z) - w_second_order(l2, z)) / (l2**2 - l1**2)


def A_G(l1, l2):
    """A_G = max_z int_0^1 G(z,s) ds = W(1)."""
    return ((1 - 1 / np.cosh(l1)) / l1**2 - (1 - 1 / np.cosh(l2)) / l2**2) / (l2**2 - l1**2)


def Gamma_G(l1, l2):
    """max G = G(1,1) = (tanh(l1)/l1 - tanh(l2)/l2) / (l2^2 - l1^2)."""
    return (np.tanh(l1) / l1 - np.tanh(l2) / l2) / (l2**2 - l1**2)


def int_diag(l1, l2):
    """int_0^1 G(s,s) ds = Gamma_G / 2."""
    return 0.5 * Gamma_G(l1, l2)


def L_G(l1, l2):
    """Explicit Lipschitz constant L_G = (1 - sech l2)/l2^2 (always < 1/2)."""
    return (1 - 1 / np.cosh(l2)) / l2**2


def max_abs_dGdz(l1, l2, n=1201):
    """Numerically sharp value of max_{z,s} |dG/dz(z,s)| (grid search + local refinement)."""
    t = np.linspace(0.0, 1.0, n)
    Z, S = np.meshgrid(t, t, indexing="ij")
    D = np.abs(green_dz(Z, S, l1, l2))
    i, j = np.unravel_index(np.argmax(D), D.shape)
    best = D[i, j]
    x0 = np.array([t[i], t[j]])
    res = minimize(lambda p: -abs(float(green_dz(p[0], p[1], l1, l2))), x0,
                   bounds=[(0.0, 1.0), (0.0, 1.0)], method="L-BFGS-B")
    val = max(best, -res.fun)
    arg = res.x if -res.fun >= best else x0
    return float(val), (float(arg[0]), float(arg[1]))


def first_eigenvalue(l1, l2):
    """Smallest eigenvalue of the linear operator: eigenfunctions sin(pi z/2)."""
    k = np.pi / 2
    return k**4 + (l1**2 + l2**2) * k**2 + l1**2 * l2**2


if __name__ == "__main__":
    for (a, b) in [(0.5, 1.0), (1.0, 2.0), (1.0, 3.0), (2.0, 4.0), (3.0, 6.0)]:
        m, arg = max_abs_dGdz(a, b)
        print(f"l1={a}, l2={b}: A_G={A_G(a,b):.7f}  Gamma_G={Gamma_G(a,b):.7f}  "
              f"L_G={L_G(a,b):.7f}  max|G_z|={m:.7f} at {arg}  mu1={first_eigenvalue(a,b):.4f}")
