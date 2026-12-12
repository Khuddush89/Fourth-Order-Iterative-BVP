"""Extra checks used in the response letter: thresholds obtained with the invalid constant
D_G=int G(s,s)ds, robustness of the residual sup w.r.t. the evaluation grid."""
import numpy as np, json, copy
from bvp_core import *
import run_all_helpers as H
out = {}
for (a,b) in [(1.0,2.0),(0.5,1.0)]:
    c = constants(a,b)
    pb = Problem(a,b,0.01)
    # thresholds with the invalid constant
    p2 = copy.copy(pb)
    lamE_old = 1/(c['DG']*0.225)
    from scipy.optimize import brentq
    def qold(lam):
        Ls = lam*c['DG']*pb.f0/(1-lam*c['DG']*0.225); ks = lam*c['LG']*(pb.f0+0.225*Ls)
        return lam*c['DG']*(pb.a1+pb.a2*(1+ks))-1
    lamU_old = brentq(qold, 1e-6, lamE_old*(1-1e-12))
    out[f"{a},{b}"] = dict(lamE_old=lamE_old, lamU_old=lamU_old, AG_minus_DG=c['AG']-c['DG'],
                           ratio=c['AG']/c['DG'])
for neval in [2001, 8001]:
    pb = Problem(1.0,2.0,10.0)
    o,_ = H.residual_bound(pb, 400, neval=neval)
    out[f"res_neval_{neval}"] = o
    w = np.pi/2; uex = lambda z: 0.5*np.sin(w*z)
    Lf = w**4+5*w**2+4
    g = lambda z: Lf*uex(z)-uex(z)/8-uex(psi(uex(z)))/10
    pe = Problem(1.0,2.0,1.0,1/8,1/10,g,uex=uex)
    o,_ = H.residual_bound(pe, 100, neval=neval)
    out[f"res_exact_neval_{neval}"] = o
print(json.dumps(out, indent=1))
json.dump(out, open('extra.json','w'), indent=1)
