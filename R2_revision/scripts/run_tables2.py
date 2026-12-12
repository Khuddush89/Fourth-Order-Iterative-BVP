"""Reproduces Tables (Picard iteration, dependence on lambda, dependence on (l1,l2)) and the
numbers on the role of the iterative term. Writes results2.json."""
import numpy as np, json, copy
from bvp_core import *
from scipy.optimize import brentq
fl = float
R = {}
def picard_stats(pb, N=400, tol=1e-12):
    ny = Nystrom(pb, N); ny.solve(tol)
    incs = ny.incs
    # asymptotic ratio: last ratio of increments both above 1e-13 (rounding level excluded)
    good = [i for i in range(1, len(incs)) if incs[i] > 1e-13 and incs[i-1] > 1e-13]
    rho = incs[good[-1]]/incs[good[-1]-1] if good else float('nan')
    return ny, len(incs), rho
R['conv'] = []
for lam in [0.01, 1, 10, 20, 40]:
    pb = Problem(1.0, 2.0, lam); th = pb.theory()
    q = th['qs']; c = constants(1.0, 2.0)
    nq = None
    if q < 1:
        n = 0
        while q**n*lam*c['AG']*pb.f0/(1-q) > 1e-12: n += 1
        nq = n
    ny, nit, rho = picard_stats(pb)
    # long run for the figure
    ny2 = Nystrom(pb, 400); ny2.solve(1e-30, maxit=60 if lam < 30 else 80)
    R['conv'].append(dict(lam=lam, q=fl(q), nq=nq, rho=fl(rho), nit=nit, incs=[fl(x) for x in ny2.incs],
                          incs_first=[fl(x) for x in ny.incs[:4]]))
R['lambda'] = []
for lam in [0.01, 1, 5, 10, 15, 20, 40, 60]:
    pb = Problem(1.0, 2.0, lam); th = pb.theory()
    ny, nit, rho = picard_stats(pb)
    zf = np.linspace(0, 1, 4001); u = ny.ext(zf)
    R['lambda'].append(dict(lam=lam, Ls=fl(th['Ls']), ks=fl(th['ks']), q=fl(th['qs']), nit=nit,
                            unorm=fl(np.abs(u).max()), dumax=fl(np.abs(ny.ext(zf, 1)).max()),
                            u2=fl(np.abs(ny.ext(psi(u))).max())))
R['ell'] = []
for (a, b) in [(0.5, 1.0), (1.0, 2.0), (1.0, 3.0), (2.0, 4.0), (3.0, 6.0)]:
    pb = Problem(a, b, 10.0); th = pb.theory()
    ny, nit, rho = picard_stats(pb)
    zf = np.linspace(0, 1, 4001)
    R['ell'].append(dict(pair=(a, b), Ls=fl(th['Ls']), ks=fl(th['ks']), q=fl(th['qs']), nit=nit,
                         unorm=fl(np.abs(ny.ext(zf)).max()), dumax=fl(np.abs(ny.ext(zf, 1)).max()),
                         lamU=fl(lamU(pb)), lamE=fl(th['lamE'])))
# role of the iterative term
def diff(lam):
    pb = Problem(1.0, 2.0, lam); ny = Nystrom(pb, 400); ny.solve(1e-13)
    pt = Problem(1.0, 2.0, lam, a2=0.0); nt = Nystrom(pt, 400); nt.solve(1e-13)
    zf = np.linspace(0, 1, 4001); u = ny.ext(zf); ut = nt.ext(zf)
    return fl(np.abs(u-ut).max()), fl(np.abs(u-ut).max()/np.abs(u).max()), fl(np.abs(u).max())
R['iter'] = {str(l): diff(l) for l in [10, 20, 40]}
def unorm(lam):
    pb = Problem(1.0, 2.0, lam); ny = Nystrom(pb, 400); ny.solve(1e-13)
    return ny.ext([1.0])[0]
R['lam_unit'] = fl(brentq(lambda l: unorm(l)-1, 20, 25, xtol=1e-8))
json.dump(R, open('results2.json', 'w'), indent=1)
for k in ['conv', 'lambda', 'ell']:
    for r in R[k]:
        print(k, {a: b for a, b in r.items() if a not in ('incs',)})
print(R['iter'], R['lam_unit'])
