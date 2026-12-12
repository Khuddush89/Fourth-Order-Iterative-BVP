"""Regenerates the figures affected by the revision:
fig_green_sections.pdf, fig_example.pdf, fig_convergence.pdf, fig_exact.pdf."""
import numpy as np, json, os
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from bvp_core import *
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'cm', 'font.size': 9,
                     'axes.grid': True, 'grid.alpha': 0.3, 'legend.fontsize': 7.5})
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'figures'); os.makedirs(OUT, exist_ok=True)
R = json.load(open('results.json')); R2 = json.load(open('results2.json'))
cols = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd', '#e377c2']
mk = ['o', 's', '^', 'D', 'v', 'P']

# ---------- Green sections (+ D_G line) ----------
l1, l2 = 1.0, 2.0; c = constants(l1, l2)
z = np.linspace(0, 1, 401)
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
for i, s in enumerate([0.2, 0.4, 0.6, 0.8, 1.0]):
    ax[0].plot(z, G(l1, l2, z, s), color=cols[i], marker=mk[i], markevery=40, ms=4, label=f'$s={s}$')
    ax[0].plot([s], [G(l1, l2, s, s)], marker='o', mfc='white', mec=cols[i], ms=7)
ax[0].set_xlabel('z'); ax[0].set_ylabel(r'$G(\mathrm{z},s)$'); ax[0].legend(ncol=2, loc='upper left')
ax[0].set_title('(a)', loc='left'); ax[0].set_xlim(0, 1); ax[0].set_ylim(0, None)
ax[1].plot(z, G(l1, l2, z, z), color=cols[0], marker='o', markevery=40, ms=4, label=r'$t\mapsto G(t,t)$, maximum $\Gamma_G$')
ax[1].plot(z, W(l1, l2, z), color=cols[1], marker='s', markevery=40, ms=4, label=r'$W(\mathrm{z})=\int_0^1G(\mathrm{z},s)\,ds$, maximum $A_G$')
ax[1].axhline(c['DG'], color='k', ls='--', lw=1, label=r'$D_G=\int_0^1G(s,s)\,ds$')
zc = R['constants']['1.0,2.0']['z_cross']
ax[1].axvline(zc, color='gray', ls=':', lw=1)
ax[1].fill_between(z, c['DG'], W(l1, l2, z), where=W(l1, l2, z) > c['DG'], color=cols[3], alpha=0.25, lw=0,
                   label=r'$W>D_G$ on $(z_c,1]$')
ax[1].text(zc+0.01, 0.003, r'$z_c$', fontsize=8)
ax[1].set_xlabel('z (or t)'); ax[1].legend(loc='upper left', fontsize=6.8, framealpha=1); ax[1].set_title('(b)', loc='left')
ax[1].set_xlim(0, 1); ax[1].set_ylim(0, 0.14)
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig_green_sections.png'), dpi=200); plt.close(fig)

# ---------- example, both pairs ----------
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
zf = np.linspace(0, 1, 401)
for i, (a, b) in enumerate([(1.0, 2.0), (0.5, 1.0)]):
    pb = Problem(a, b, 0.01); ny = Nystrom(pb, 400); ny.solve(1e-13); th = pb.theory()
    lab = rf'$(\ell_1,\ell_2)=({a:g},{b:g})$'
    ax[0].plot(zf, 1e4*ny.ext(zf), color=cols[i], label=r'$u_N$, '+lab)
    ax[0].axhline(1e4*th['Ls'], color=cols[i], ls='--', lw=1, label=r'$L_*$, '+lab)
    ax[1].plot(zf, 1e4*ny.ext(zf, 1), color=cols[i], label=r"$u_N'$, "+lab)
    ax[1].axhline(1e4*th['ks'], color=cols[i], ls='--', lw=1, label=r'$k_*$, '+lab)
ax[0].set_xlabel('z'); ax[0].set_ylabel(r'$u_N(\mathrm{z})\ [\times10^{-4}]$'); ax[0].set_title('(a)', loc='left')
ax[1].set_xlabel('z'); ax[1].set_ylabel(r"$u_N'(\mathrm{z})\ [\times10^{-4}]$"); ax[1].set_title('(b)', loc='left')
ax[0].legend(fontsize=6.3, loc='upper left', ncol=2, framealpha=1); ax[1].legend(fontsize=6.3, loc='upper right', ncol=2, framealpha=1)
ax[0].set_ylim(0, 17); ax[1].set_ylim(0, 44)
for a_ in ax: a_.set_xlim(0, 1)
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig_example.png'), dpi=200); plt.close(fig)

# ---------- convergence ----------
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
for i, r in enumerate(R2['conv']):
    inc = np.array(r['incs']); n = np.arange(1, len(inc)+1)
    keep = inc > 0
    ax[0].semilogy(n[keep], inc[keep], color=cols[i], marker=mk[i], ms=3, label=rf"$\lambda={r['lam']:g}$")
ax[0].set_xlabel('iteration $n$'); ax[0].set_ylabel(r'$\|U^{n+1}-U^n\|_\infty$'); ax[0].legend(); ax[0].set_title('(a)', loc='left')
keys = [('1.0,2.0,0.01', r'$(1,2),\lambda=0.01$'), ('1.0,2.0,10.0', r'$(1,2),\lambda=10$'), ('0.5,1.0,0.01', r'$(0.5,1),\lambda=0.01$')]
for i, (k, lab) in enumerate(keys):
    M = R['mesh'][k]; un = M['ucol_norm']
    Ns = [x['N'] for x in M['rows']]
    eN = [x.get('eN', np.nan)/un for x in M['rows']]; dN = [x['dN']/un for x in M['rows']]
    bN = [x['bound']/un for x in M['residual']]
    ax[1].loglog(Ns, eN, color=cols[i], marker='o', ms=4, label=r'$e_N/\|u\|_\infty$, '+lab)
    ax[1].loglog(Ns, dN, color=cols[i], marker='s', ms=4, ls='--', mfc='none', label=r'$d_N/\|u\|_\infty$, '+lab)
    ax[1].loglog(Ns, bN, color=cols[i], marker='x', ms=5, ls=':', label=r'$\beta_N/\|u\|_\infty$, '+lab)
Nr = np.array([25, 1600]); ax[1].loglog(Nr, 4e-5*(Nr/25.)**-2, 'k-', lw=1)
ax[1].text(40, 6e-7, 'slope $-2$', rotation=-22, fontsize=8)
ax[1].set_xlabel('$N$'); ax[1].set_ylabel('relative error'); ax[1].set_ylim(1e-8, 2e1); ax[1].legend(fontsize=5.2, ncol=3, loc='upper center', framealpha=1, columnspacing=0.6, handlelength=1.6)
ax[1].set_title('(b)', loc='left')
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig_convergence.png'), dpi=200); plt.close(fig)

# ---------- exact-solution test ----------
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
w = np.pi/2; uex = lambda z: 0.5*np.sin(w*z)
Lf = w**4+5*w**2+4
g = lambda z: Lf*uex(z)/1.0-uex(z)/8-uex(psi(uex(z)))/10
pe = Problem(1.0, 2.0, 1.0, 1/8, 1/10, g, uex=uex)
for i, N in enumerate([50, 100, 200, 400]):
    ny = Nystrom(pe, N); ny.solve(1e-15, minit=3)
    ax[0].semilogy(zf[1:], np.abs(ny.ext(zf[1:])-uex(zf[1:])), color=cols[i], label=f'$N={N}$')
ax[0].set_xlabel('z'); ax[0].set_ylabel(r'$|u_N(\mathrm{z})-u_{\rm ex}(\mathrm{z})|$'); ax[0].legend(ncol=2)
ax[0].set_title('(a)', loc='left'); ax[0].set_xlim(0, 1)
for i, (k, lab) in enumerate([('1.0,2.0,1.0', r'$(1,2)$'), ('0.5,1.0,1.0', r'$(0.5,1)$')]):
    E = R['exact'][k]; Ns = [x['N'] for x in E['rows']]
    ax[1].loglog(Ns, [x['err'] for x in E['rows']], color=cols[i], marker='o', ms=4, label=r'$\|u_N-u_{\rm ex}\|_\infty$, '+lab)
    ax[1].loglog(Ns, [x['bound'] for x in E['residual']], color=cols[i], marker='x', ms=6, ls=':', label=r'bound $\beta_N$, '+lab)
Nr = np.array([25, 1600]); ax[1].loglog(Nr, 3e-6*(Nr/25.)**-2, 'k-', lw=1)
ax[1].text(200, 8e-8, 'slope $-2$', rotation=-28, fontsize=8)
ax[1].set_xlabel('$N$'); ax[1].set_ylabel('error'); ax[1].legend(fontsize=6.5); ax[1].set_title('(b)', loc='left')
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig_exact.png'), dpi=200); plt.close(fig)
print('figures written')
