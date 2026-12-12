"""Reproduces every number in the tables of Section 5 (revised manuscript).
Writes results.json."""
import numpy as np, json, time, copy
from bvp_core import *
from scipy.optimize import minimize_scalar

R = {}
def fl(x): return float(x)

# ---------- Green's function constants (Table: constants) ----------
def LGopt(l1, l2):
    # global max of |dG/dz| on the square: grid search then refinement
    n = 801
    z = np.linspace(0, 1, n)
    Z, S = np.meshgrid(z, z, indexing='ij')
    A = np.abs(dG(l1, l2, Z, S, 1))
    i, j = np.unravel_index(np.argmax(A), A.shape)
    # all maxima lie on z=0 (checked); refine along z=0
    r = minimize_scalar(lambda s: -abs(dG(l1, l2, 0.0, s, 1)), bounds=(0, 1), method='bounded',
                        options=dict(xatol=1e-12))
    best = max(-r.fun, abs(dG(l1, l2, 0.0, 1.0, 1)))
    sarg = r.x if -r.fun >= abs(dG(l1, l2, 0.0, 1.0, 1)) else 1.0
    return dict(LGopt=fl(best), s_at=fl(sarg), grid_max=fl(A[i, j]), grid_at=(fl(z[i]), fl(z[j])),
                min_dG=fl(dG(l1, l2, Z, S, 1).min()))

pairs = [(0.5, 1.0), (1.0, 2.0), (1.0, 3.0), (2.0, 4.0), (3.0, 6.0)]
R['constants'] = {}
for (a, b) in pairs:
    c = constants(a, b); c = {k: fl(v) for k, v in c.items()}
    c.update(LGopt(a, b))
    c['W_at_1_quad'] = fl(np.trapezoid(G(a, b, 1.0, np.linspace(0, 1, 200001)), np.linspace(0, 1, 200001)))
    # first z at which W(z) exceeds D_G (old constant)
    zz = np.linspace(0, 1, 2000001); Wz = W(a, b, zz)
    idx = np.where(Wz > c['DG'])[0]
    c['z_cross'] = fl(zz[idx[0]]) if len(idx) else None
    R['constants'][f"{a},{b}"] = c

# ---------- verification of hypotheses, lambda=0.01, both pairs ----------
R['verif'] = {}
for (a, b) in [(1.0, 2.0), (0.5, 1.0)]:
    pb = Problem(a, b, 0.01)
    th = {k: fl(v) for k, v in pb.theory().items()}
    lam = pb.lam; c = constants(a, b)
    Mf1 = pb.f0+0.225*1.0
    th.update(f0=pb.f0, Mf1=Mf1, cond41=lam*c['AG']*Mf1, cond42=lam*c['LG']*Mf1,
              q11=lam*c['AG']*(pb.a1+2*pb.a2), lamU=lamU(pb),
              old_cond41=lam*c['DG']*Mf1)
    ny = Nystrom(pb, 400); ny.solve(1e-13)
    zf = np.linspace(0, 1, 4001)
    u = ny.ext(zf); du = ny.ext(zf, 1)
    th.update(uN_max=fl(u.max()), uN_argmax=fl(zf[u.argmax()]), duN_max=fl(np.abs(du).max()),
              duN_argmax=fl(zf[np.abs(du).argmax()]), u2_max=fl(np.abs(ny.ext(psi(u))).max()),
              uN_min_interior=fl(u[1:].min()), niter=len(ny.incs),
              incs=[fl(x) for x in ny.incs], d3_bc=fl(-lam*ny.Fv[-1]/(2*400)))
    R['verif'][f"{a},{b}"] = th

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

# ---------- mesh refinement + collocation, example (1,2), lam in {0.01, 10}; (0.5,1) lam=0.01 -------
R['mesh'] = {}
Ns = [25, 50, 100, 200, 400, 800, 1600]
for (a, b, lam) in [(1.0, 2.0, 0.01), (1.0, 2.0, 10.0), (0.5, 1.0, 0.01)]:
    pb = Problem(a, b, lam)
    t = time.time()
    sol, nout, bcres, rms = collocation(pb)
    zc = np.linspace(0, 1, 2001); ucol = sol.sol(zc)[0]
    rows = []; Us = {}
    for N in Ns:
        ny = Nystrom(pb, N); ny.solve(1e-15, minit=3); Us[N] = ny.U
        dN = fl(np.max(np.abs(ny.ext(zc)-ucol)))
        rows.append(dict(N=N, dN=dN, unorm=fl(np.max(np.abs(ny.ext(zc))))))
    nyx = Nystrom(pb, 2*Ns[-1]); nyx.solve(1e-15, minit=3); Us[2*Ns[-1]] = nyx.U
    for k, N in enumerate(Ns):
        rows[k]['eN'] = fl(np.max(np.abs(Us[N]-Us[2*N][::2])))
    for k in range(len(Ns)-1):
        rows[k]['EOC'] = fl(np.log2(rows[k]['eN']/rows[k+1]['eN']))
    for k in range(len(Ns)-1):
        rows[k+1]['EOCd'] = fl(np.log2(rows[k]['dN']/rows[k+1]['dN']))
    res = []
    for N in Ns:
        o, nyr = residual_bound(pb, N); o['d3_bc'] = fl(-pb.lam*nyr.Fv[-1]/(2*N)); res.append(o)
    R['mesh'][f"{a},{b},{lam}"] = dict(rows=rows, col_outer=nout, col_bc=[fl(x) for x in bcres],
                                       col_rms=rms, col_nodes=int(sol.x.size),
                                       ucol_norm=fl(np.max(np.abs(ucol))), residual=res,
                                       time=time.time()-t)
    print("mesh", a, b, lam, "done", time.time()-t, flush=True)

# ---------- manufactured exact solution ----------
def manufactured(l1, l2, lam, eps=0.5, a1=1/8, a2=1/10):
    w = np.pi/2
    uex = lambda z: eps*np.sin(w*z)
    Lfac = w**4+(l1**2+l2**2)*w**2+l1**2*l2**2
    g = lambda z: Lfac*uex(z)/lam-a1*uex(z)-a2*uex(psi(uex(z)))
    return Problem(l1, l2, lam, a1, a2, g, uex=uex), Lfac
R['exact'] = {}
for (a, b, lam) in [(1.0, 2.0, 1.0), (0.5, 1.0, 1.0)]:
    pb, Lfac = manufactured(a, b, lam)
    th = {k: fl(v) for k, v in pb.theory().items()}
    th['f0'] = pb.f0; th['Lfac'] = fl(Lfac)
    rows = []; Us = {}
    zf = np.linspace(0, 1, 20001)
    for N in Ns:
        ny = Nystrom(pb, N); ny.solve(1e-15, minit=3)
        Us[N] = ny.U
        rows.append(dict(N=N, err=fl(np.max(np.abs(ny.ext(zf)-pb.uex(zf)))),
                         errgrid=fl(np.max(np.abs(ny.U-pb.uex(ny.z)))), nit=len(ny.incs)))
    for k in range(len(Ns)-1):
        rows[k+1]['EOC'] = fl(np.log2(rows[k]['err']/rows[k+1]['err']))
    sol, nout, bcres, rms = collocation(pb)
    colerr = fl(np.max(np.abs(sol.sol(zf)[0]-pb.uex(zf))))
    res = []
    for N in Ns:
        o, _ = residual_bound(pb, N); res.append(o)
    R['exact'][f"{a},{b},{lam}"] = dict(theory=th, rows=rows, col_err=colerr, col_outer=nout,
                                        col_bc=[fl(x) for x in bcres], col_nodes=int(sol.x.size),
                                        residual=res, uex_lip=fl(0.5*np.pi/2))
    print("exact", a, b, "done", flush=True)

json.dump(R, open('results.json', 'w'), indent=1)
print("saved")
