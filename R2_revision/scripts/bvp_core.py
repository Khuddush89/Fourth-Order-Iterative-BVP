"""Core numerics for the fourth-order iterative BVP
    u'''' - (l1^2+l2^2) u'' + l1^2 l2^2 u = lam * f(z, u, u(psi(u))),
    u(0)=u''(0)=0, u'(1)=u'''(1)=0,   psi(p)=min(1,max(0,p)).
Methods: (i) Nystrom/trapezoidal discretization of u = Tu with Picard iteration;
(ii) independent collocation (scipy solve_bvp) with frozen iterate (outer fixed point);
(iii) a posteriori error bound ||v-u*|| <= ||Tv-v||/(1-q) (contraction on B(L,k))."""
import numpy as np
from scipy.integrate import solve_bvp
from numpy.polynomial.legendre import leggauss

psi = lambda p: np.clip(p, 0.0, 1.0)

# ---------------- Green's function -----------------
def Phi(y, z, s):
    z = np.asarray(z, float); s = np.asarray(s, float)
    lo = np.minimum(z, s); hi = np.maximum(z, s)
    return np.sinh(y*lo)*np.cosh(y*(1-hi))/(y*np.cosh(y))

def G(l1, l2, z, s):
    return (Phi(l1, z, s)-Phi(l2, z, s))/(l2**2-l1**2)

def dPhi(y, z, s, k=1):
    """k-th z-derivative of Phi_y(z,s) (k=0..3); for z==s uses the branch z<=s (left)."""
    z = np.asarray(z, float); s = np.asarray(s, float)
    c = 1.0/(y*np.cosh(y))
    left = z <= s
    # z<=s: sinh(yz)cosh(y(1-s));  z>s: sinh(ys)cosh(y(1-z))
    if k % 2 == 0:
        a = np.sinh(y*z)*np.cosh(y*(1-s)); b = np.sinh(y*s)*np.cosh(y*(1-z))
    else:
        a = np.cosh(y*z)*np.cosh(y*(1-s)); b = -np.sinh(y*s)*np.sinh(y*(1-z))
    return c*y**k*np.where(left, a, b)

def dG(l1, l2, z, s, k=1):
    return (dPhi(l1, z, s, k)-dPhi(l2, z, s, k))/(l2**2-l1**2)

def constants(l1, l2):
    AG = ((1-1/np.cosh(l1))/l1**2-(1-1/np.cosh(l2))/l2**2)/(l2**2-l1**2)
    DG = (np.tanh(l1)/l1-np.tanh(l2)/l2)/(2*(l2**2-l1**2))   # int_0^1 G(s,s) ds
    Gam = 2*DG
    LG = (1-1/np.cosh(l2))/l2**2
    return dict(AG=AG, DG=DG, Gamma=Gam, LG=LG)

def W(l1, l2, z):
    f = lambda y: (1-np.cosh(y*(1-z))/np.cosh(y))/y**2
    return (f(l1)-f(l2))/(l2**2-l1**2)

# ---------------- problem data -----------------
class Problem:
    """f(z,u,v) = a1*u + a2*v + g(z)."""
    def __init__(self, l1, l2, lam, a1=1/8, a2=1/10, g=np.sin, f0=None, uex=None):
        self.l1, self.l2, self.lam, self.a1, self.a2, self.g = l1, l2, lam, a1, a2, g
        zz = np.linspace(0, 1, 200001)
        self.f0 = f0 if f0 is not None else float(np.max(np.abs(g(zz))))
        self.uex = uex
    def f(self, z, u, v):
        return self.a1*u+self.a2*v+self.g(z)
    def theory(self):
        c = constants(self.l1, self.l2); lam = self.lam; a = self.a1+self.a2
        out = dict(c)
        out['lamE'] = 1/(c['AG']*a)
        if lam*c['AG']*a < 1:
            Ls = lam*c['AG']*self.f0/(1-lam*c['AG']*a)
            ks = lam*c['LG']*(self.f0+a*Ls)
            qs = lam*c['AG']*(self.a1+self.a2*(1+ks))
            out.update(Ls=Ls, ks=ks, qs=qs)
        return out

def lamU(pb):
    from scipy.optimize import brentq
    import copy
    def h(lam):
        p = copy.copy(pb); p.lam = lam
        return p.theory()['qs']-1
    lamE = pb.theory()['lamE']
    return brentq(h, 1e-8, lamE*(1-1e-12), xtol=1e-14)

# ---------------- Nystrom --------------------
class Nystrom:
    def __init__(self, pb, N):
        self.pb, self.N = pb, N
        self.z = np.linspace(0, 1, N+1)
        w = np.full(N+1, 1.0/N); w[0] = w[-1] = 0.5/N
        self.w = w
        self.K = G(pb.l1, pb.l2, self.z[:, None], self.z[None, :])*w[None, :]
    def F(self, U):
        V = np.interp(psi(U), self.z, U)
        return self.pb.f(self.z, U, V)
    def step(self, U):
        return self.pb.lam*self.K@self.F(U)
    def solve(self, tol=1e-12, maxit=2000, U0=None, record=False, minit=0):
        U = np.zeros(self.N+1) if U0 is None else U0.copy()
        incs = []
        for n in range(maxit):
            Un = self.step(U)
            d = np.max(np.abs(Un-U)); incs.append(d); U = Un
            if d < tol and n+1 >= minit:
                break
        self.U = U; self.Fv = self.F(U); self.incs = incs
        return U
    def ext(self, z, k=0):
        """Nystrom extension u_N^{(k)}(z)."""
        z = np.atleast_1d(np.asarray(z, float))
        Kz = dG(self.pb.l1, self.pb.l2, z[:, None], self.z[None, :], k) if k else G(self.pb.l1, self.pb.l2, z[:, None], self.z[None, :])
        return self.pb.lam*(Kz*self.w[None, :])@self.Fv

# ---------------- accurate operator T for a callable v --------------
def apply_T(pb, v, zeval, breaks, ng=10):
    """(Tv)(z) = lam int_0^1 G(z,s) f(s, v(s), v(psi(v(s)))) ds, composite Gauss on cells
    defined by `breaks` (plus the point z itself)."""
    xg, wg = leggauss(ng)
    out = np.empty(len(zeval))
    for i, z in enumerate(zeval):
        b = np.unique(np.concatenate([breaks, [z]]))
        a0, a1 = b[:-1], b[1:]
        mid = 0.5*(a0+a1); hl = 0.5*(a1-a0)
        s = (mid[:, None]+hl[:, None]*xg[None, :]).ravel()
        ww = (hl[:, None]*wg[None, :]).ravel()
        vs = v(s)
        integrand = G(pb.l1, pb.l2, z, s)*pb.f(s, vs, v(psi(vs)))
        out[i] = pb.lam*np.dot(ww, integrand)
    return out

# ---------------- collocation (independent) -----------------
def collocation(pb, tol=1e-11, outer_tol=1e-13, maxouter=200, ncmp=2001):
    l1, l2, lam = pb.l1, pb.l2, pb.lam
    A = l1**2+l2**2; B = l1**2*l2**2
    zc = np.linspace(0, 1, ncmp)
    vfun = lambda z: np.zeros_like(z)    # frozen iterate u(psi(u))
    x = np.linspace(0, 1, 101); y = np.zeros((4, x.size))
    prev = np.zeros(ncmp); sol = None
    for it in range(maxouter):
        vf = vfun
        def rhs(z, Y):
            u, u1, u2, u3 = Y
            return np.vstack([u1, u2, u3, A*u2-B*u+lam*(pb.a1*u+pb.a2*vf(z)+pb.g(z))])
        bc = lambda Ya, Yb: np.array([Ya[0], Ya[2], Yb[1], Yb[3]])
        sol = solve_bvp(rhs, bc, x, y, tol=tol, max_nodes=200000, bc_tol=1e-14)
        if not sol.success:
            raise RuntimeError(sol.message)
        x, y = sol.x, sol.y
        cur = sol.sol(zc)[0]
        s_ = sol
        vfun = (lambda S: (lambda z: S.sol(psi(S.sol(z)[0]))[0]))(s_)
        d = np.max(np.abs(cur-prev)); prev = cur
        if d < outer_tol:
            break
    Ya, Yb = sol.y[:, 0], sol.y[:, -1]
    bcres = np.array([Ya[0], Ya[2], Yb[1], Yb[3]])
    return sol, it+1, bcres, float(np.max(sol.rms_residuals))
