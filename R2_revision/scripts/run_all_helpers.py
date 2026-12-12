import numpy as np
from bvp_core import *
def fl(x): return float(x)
# ---------- a posteriori residual bounds ----------
def residual_bound(pb, N, neval=2001, ng=10):
    ny = Nystrom(pb, N); ny.solve(1e-15, minit=3)
    v = lambda s: ny.ext(s)
    th = pb.theory()
    # base Gauss nodes on mesh cells
    xg, wg = leggauss(ng)
    a0, a1 = ny.z[:-1], ny.z[1:]
    mid = 0.5*(a0+a1); hl = 0.5*(a1-a0)
    sb = (mid[:, None]+hl[:, None]*xg[None, :]).ravel(); wb = (hl[:, None]*wg[None, :]).ravel()
    def hfun(s):
        vs = v(s); return pb.f(s, vs, v(psi(vs)))
    hb = hfun(sb)
    ze = np.linspace(0, 1, neval)
    Tv = np.empty(neval)
    for i, z in enumerate(ze):
        val = np.dot(wb*G(pb.l1, pb.l2, z, sb), hb)
        # fix the cell containing z (kink of G at s=z)
        c = min(int(z*N), N-1)
        if a0[c] < z < a1[c]:
            sl = slice(c*ng, (c+1)*ng)
            val -= np.dot(wb[sl]*G(pb.l1, pb.l2, z, sb[sl]), hb[sl])
            for (p, q) in [(a0[c], z), (z, a1[c])]:
                m = 0.5*(p+q); h = 0.5*(q-p); s = m+h*xg
                val += np.dot(h*wg*G(pb.l1, pb.l2, z, s), hfun(s))
        Tv[i] = pb.lam*val
    vz = v(ze)
    r = fl(np.max(np.abs(Tv-vz)))
    zf = np.linspace(0, 1, 20001)
    vn = fl(np.max(np.abs(v(zf)))); vl = fl(np.max(np.abs(ny.ext(zf, 1))))
    inB = (vn <= th['Ls']) and (vl <= th['ks'])
    out = dict(N=N, r=r, bound=r/(1-th['qs']), q=fl(th['qs']), vnorm=vn, vlip=vl, inB=bool(inB))
    if pb.uex is not None:
        out['true_err'] = fl(np.max(np.abs(v(zf)-pb.uex(zf))))
    return out, ny

