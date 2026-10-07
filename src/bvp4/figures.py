"""
Figures of Section 5 (vector PDF with rasterised 3D surfaces at 400 dpi; PNG copies).

    fig_green_3d.pdf         Fig. 1  G(z,s): shaded surface and contour map (l1 = 1, l2 = 2)
    fig_green_sections.pdf   Fig. 2  sections z -> G(z,s); diagonal G(t,t) and W(z)
    fig_dGdz.pdf             Fig. 3  dG/dz: shaded surface and sections, with L_G
    fig_example.pdf          Fig. 4  computed solution of the beam example (lam = 0.01) and its slope
    fig_convergence.pdf      Fig. 5  discrete Picard increments; mesh refinement
    fig_lambda.pdf           Fig. 6  solutions for several lam; surface (z, lam) -> u_lam(z)
    fig_ell_iter.pdf         Fig. 7  influence of (l1,l2); role of the iterative term
    fig_feedback.pdf         Fig. 8  surface of u_lam - u~_lam and relative influence of the feedback
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import cm, font_manager
from matplotlib.colors import LightSource, Normalize
from matplotlib.gridspec import GridSpec
import numpy as np
from scipy.optimize import brentq

from .green_function import green, green_dz, W, A_G, Gamma_G, L_G, max_abs_dGdz
from .solver import solve_nystrom
from .experiments import minimal_ball

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.normpath(os.path.join(HERE, "..", "..", "figures", "static"))
os.makedirs(FIG, exist_ok=True)

# ------------------------------------------------------------------ style
for path in ["/usr/share/texmf/fonts/opentype/public/lm/lmroman10-regular.otf",
             "/usr/share/texmf/fonts/opentype/public/lm/lmroman10-italic.otf",
             "/usr/share/texmf/fonts/opentype/public/lm/lmroman10-bold.otf"]:
    if os.path.exists(path):
        font_manager.fontManager.addfont(path)

INK, INK2, MUTED, GRID, AXIS = "#0b0b0b", "#3d3c39", "#6f6d68", "#dcdbd4", "#52514e"
# categorical slots in fixed order (validated palette), each series also has its own marker
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#4a3aa7", "#e34948"]
MARKERS = ["o", "s", "^", "D", "v", "P", "X", "*"]
CMAP_MAIN = plt.get_cmap("viridis")     # perceptually uniform sequential maps, shown with a colour bar
CMAP_AUX = plt.get_cmap("plasma")

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Latin Modern Roman", "DejaVu Serif"],
    "mathtext.fontset": "cm",
    "font.size": 10.5,
    "axes.labelsize": 11.5,
    "axes.titlesize": 11.5,
    "legend.fontsize": 9.5,
    "xtick.labelsize": 10,
    "ytick.labelsize": 10,
    "axes.edgecolor": AXIS,
    "axes.linewidth": 0.9,
    "axes.labelcolor": INK,
    "xtick.color": INK2,
    "ytick.color": INK2,
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "axes.grid": True,
    "grid.color": GRID,
    "grid.linewidth": 0.6,
    "grid.linestyle": "-",
    "lines.linewidth": 2.0,
    "lines.markersize": 6,
    "legend.frameon": True,
    "legend.framealpha": 0.95,
    "legend.edgecolor": "#bdbbb4",
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.04,
    "axes.unicode_minus": False,
})

L1, L2 = 1.0, 2.0


def save(fig, name):
    fig.savefig(os.path.join(FIG, name + ".pdf"), dpi=400)
    fig.savefig(os.path.join(FIG, name + ".png"), dpi=400)
    fig.savefig(os.path.join(FIG, name + ".svg"), dpi=400)
    plt.close(fig)


def panel_label(ax, text):
    ax.set_title(text, loc="left", fontsize=11.5, color=INK, pad=5)


def surface3d(ax, X, Y, F, cmap, elev, azim, zticks=None, light=(315, 42), wire=11,
              floor=True, box=(1, 1, 0.8)):
    """Shaded surface with a wire mesh and a filled-contour projection on the floor.
    Returns a ScalarMappable for the colour bar."""
    norm = Normalize(F.min(), F.max())
    rng = F.max() - F.min()
    ls = LightSource(azdeg=light[0], altdeg=light[1])
    # shading computed in normalised coordinates (unit box), so that both axes count equally
    dy, dx = 1.0 / (F.shape[0] - 1), 1.0 / (F.shape[1] - 1)
    inten = ls.hillshade(F, vert_exag=box[2] / rng, dx=dx, dy=dy)
    rgb = cmap(norm(F))
    rgb[..., :3] *= (0.58 + 0.42 * inten[..., None])
    off = F.min() - 0.30 * rng
    if floor:
        cfl = ax.contourf(X, Y, F, levels=18, zdir="z", offset=off, cmap=cmap, alpha=0.95)
        cfl.set_edgecolor("face")
        ax.contour(X, Y, F, levels=9, zdir="z", offset=off, colors="k", linewidths=0.35, alpha=0.55)
    ax.plot_surface(X, Y, F, facecolors=rgb, rcount=F.shape[0], ccount=F.shape[1], linewidth=0,
                    antialiased=True, shade=False, rasterized=True)
    if wire:
        ax.plot_wireframe(X, Y, F, rcount=wire, ccount=wire, color="k", linewidth=0.45, alpha=0.38)
    ax.set_zlim(off, F.max() + 0.03 * rng)
    if zticks is not None:
        ax.set_zticks(zticks)
    ax.set_box_aspect(box, zoom=1.1)
    ax.view_init(elev=elev, azim=azim)
    for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
        axis.pane.set_facecolor((0.945, 0.945, 0.94, 1.0))
        axis.pane.set_edgecolor((0.70, 0.70, 0.68, 1.0))
        axis._axinfo["grid"]["color"] = (0.80, 0.80, 0.78, 1.0)
        axis._axinfo["grid"]["linewidth"] = 0.5
    ax.tick_params(axis="both", labelsize=9.5, pad=1)
    ax.tick_params(axis="z", labelsize=9.5, pad=4)
    ax.xaxis.set_rotate_label(False)
    ax.yaxis.set_rotate_label(False)
    return cm.ScalarMappable(norm=norm, cmap=cmap)


# ------------------------------------------------------------------ Fig. 1
def fig_green_3d():
    t = np.linspace(0, 1, 161)
    Z, S = np.meshgrid(t, t, indexing="ij")
    Gv = green(Z, S, L1, L2)
    fig = plt.figure(figsize=(7.4, 3.6))
    gs = GridSpec(1, 3, width_ratios=[1.25, 1.0, 0.05], wspace=0.28, figure=fig)
    ax = fig.add_subplot(gs[0, 0], projection="3d")
    m = surface3d(ax, Z, S, Gv, CMAP_MAIN, elev=27, azim=-128, zticks=[0, 0.03, 0.06, 0.09])
    ax.plot(t, t, green(t, t, L1, L2) + 6e-4, color="#e34948", lw=2.0, zorder=10)
    ax.set_xlabel(r"$\mathrm{z}$", labelpad=3)
    ax.set_ylabel(r"$s$", labelpad=3)
    ax.zaxis.set_rotate_label(False)
    ax.set_zlabel(r"$G(\mathrm{z},s)$", labelpad=9, rotation=90)
    panel_label(ax, "(a)")

    ax2 = fig.add_subplot(gs[0, 1])
    levels = np.linspace(0, Gv.max(), 19)
    cf = ax2.contourf(Z, S, Gv, levels=levels, cmap=CMAP_MAIN)
    cf.set_edgecolor("face")
    cs = ax2.contour(Z, S, Gv, levels=[0.01, 0.03, 0.05, 0.07, 0.09], colors="k", linewidths=0.7)
    ax2.clabel(cs, fmt="%.2f", fontsize=8.5, inline=True, inline_spacing=3)
    ax2.plot([0, 1], [0, 1], color="#e34948", lw=1.7, ls=(0, (5, 3)))
    ax2.plot([1], [1], "o", ms=7.5, mfc="#e34948", mec="k", mew=0.9, clip_on=False, zorder=5)
    ax2.annotate(r"$\Gamma_G=G(1,1)$", xy=(1, 1), xycoords="data", xytext=(0.60, 1.035),
                 textcoords="axes fraction", ha="right", va="bottom", fontsize=10.5, color=INK,
                 arrowprops=dict(arrowstyle="-", color=INK, lw=0.8, shrinkB=5))
    ax2.set_xlabel(r"$\mathrm{z}$")
    ax2.set_ylabel(r"$s$")
    ax2.set_aspect("equal")
    ax2.grid(False)
    panel_label(ax2, "(b)")
    cax = fig.add_subplot(gs[0, 2])
    cb = fig.colorbar(cf, cax=cax, ticks=[0, 0.02, 0.04, 0.06, 0.08])
    cb.set_label(r"$G(\mathrm{z},s)$")
    cb.ax.tick_params(labelsize=9.5)
    save(fig, "fig_green_3d")


# ------------------------------------------------------------------ Fig. 2
def fig_green_sections():
    z = np.linspace(0, 1, 401)
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.1))
    ax = axs[0]
    for i, s in enumerate([0.2, 0.4, 0.6, 0.8, 1.0]):
        ax.plot(z, green(z, s, L1, L2), color=SERIES[i], marker=MARKERS[i], markevery=(i * 9, 50),
                label=fr"$s={s:g}$")
        ax.plot([s], [green(s, s, L1, L2)], marker=MARKERS[i], color=SERIES[i], ms=8.5, mfc="white", mew=1.6)
    ax.set_xlabel(r"$\mathrm{z}$")
    ax.set_ylabel(r"$G(\mathrm{z},s)$")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 0.13)
    ax.legend(loc="upper left", ncol=2, columnspacing=0.8, handlelength=1.8)
    panel_label(ax, "(a)")
    ax.text(0.98, 0.04, r"open markers: $(s,G(s,s))$", transform=ax.transAxes, ha="right",
            fontsize=9.5, color=INK2)

    ax = axs[1]
    ax.plot(z, green(z, z, L1, L2), color=SERIES[0], marker=MARKERS[0], markevery=(0, 50),
            label=r"$t\mapsto G(t,t)$, maximum $\Gamma_G$")
    ax.plot(z, W(z, L1, L2), color=SERIES[1], marker=MARKERS[1], markevery=(25, 50),
            label=r"$W(\mathrm{z})$, maximum $A_G$")
    ax.plot([1], [Gamma_G(L1, L2)], "o", color=SERIES[0], ms=8.5, mfc="white", mew=1.6)
    ax.plot([1], [A_G(L1, L2)], "s", color=SERIES[1], ms=8.5, mfc="white", mew=1.6)
    ax.set_xlabel(r"$\mathrm{z}$ (or $t$)")
    ax.set_xlim(0, 1.03)
    ax.set_ylim(0, 0.13)
    ax.legend(loc="upper left")
    panel_label(ax, "(b)")
    fig.tight_layout(w_pad=1.5)
    save(fig, "fig_green_sections")


# ------------------------------------------------------------------ Fig. 3
def fig_dGdz():
    t = np.linspace(0, 1, 161)
    Z, S = np.meshgrid(t, t, indexing="ij")
    D = green_dz(Z, S, L1, L2)
    fig = plt.figure(figsize=(7.6, 3.5))
    gs = GridSpec(1, 5, width_ratios=[1.25, 0.10, 0.045, 0.42, 1.0], wspace=0.06, figure=fig)
    ax = fig.add_subplot(gs[0, 0], projection="3d")
    m = surface3d(ax, Z, S, D, CMAP_AUX, elev=27, azim=-128, zticks=[0, 0.04, 0.08, 0.12])
    ax.set_xlabel(r"$\mathrm{z}$", labelpad=3)
    ax.set_ylabel(r"$s$", labelpad=3)
    panel_label(ax, r"(a)")
    cax = fig.add_subplot(gs[0, 2])
    cb = fig.colorbar(m, cax=cax, ticks=[0, 0.04, 0.08, 0.12])
    cax.set_title(r"$\partial_{\mathrm{z}}G$", fontsize=10.5, pad=6)
    cb.ax.tick_params(labelsize=9.5)

    ax = fig.add_subplot(gs[0, 4])
    z = np.linspace(0, 1, 401)
    for i, s in enumerate([0.2, 0.4, 0.6, 0.8, 1.0]):
        ax.plot(z, green_dz(z, s, L1, L2), color=SERIES[i], marker=MARKERS[i], markevery=(i * 9, 50),
                label=fr"$s={s:g}$")
    lg = L_G(L1, L2)
    mx, _ = max_abs_dGdz(L1, L2)
    ax.axhline(lg, color=INK, lw=1.3, ls=(0, (5, 3)))
    ax.text(0.99, lg - 0.005, fr"$L_G={lg:.4f}$", ha="right", va="top", fontsize=10, color=INK)
    ax.axhline(mx, color=INK2, lw=1.3, ls=(0, (1.2, 1.6)))
    ax.text(0.99, mx - 0.005, fr"$L_G^{{\rm opt}}={mx:.4f}$", ha="right", va="top", fontsize=10, color=INK)
    ax.set_xlabel(r"$\mathrm{z}$")
    ax.set_ylabel(r"$\partial_{\mathrm{z}}G(\mathrm{z},s)$")
    ax.set_xlim(0, 1)
    ax.set_ylim(-0.005, 0.30)
    ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.legend(loc="upper left", ncol=2, handlelength=1.5, columnspacing=0.8, fontsize=9)
    panel_label(ax, "(b)")
    save(fig, "fig_dGdz")


# ------------------------------------------------------------------ Fig. 4
def fig_example():
    lam = 0.01
    S = solve_nystrom(L1, L2, lam, N=400, tol=1e-14)
    Lm, km, _ = minimal_ball(lam)
    x = np.linspace(0, 1, 801)
    u, du = S(x), S.derivative(x)
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.95))
    ax = axs[0]
    ax.plot(x, u * 1e4, color=SERIES[0])
    ax.axhline(Lm * 1e4, color=INK, lw=1.3, ls=(0, (5, 3)))
    ax.text(0.02, Lm * 1e4 - 0.15, fr"a priori bound $L_*={Lm*1e4:.3f}\times10^{{-4}}$",
            va="top", fontsize=10, color=INK)
    ax.set_xlabel(r"$\mathrm{z}$")
    ax.set_ylabel(r"$u_N(\mathrm{z})\;[\times10^{-4}]$")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 5.3)
    panel_label(ax, "(a)")
    ax = axs[1]
    ax.plot(x, du * 1e4, color=SERIES[1])
    ax.axhline(km * 1e4, color=INK, lw=1.3, ls=(0, (5, 3)))
    ax.text(0.98, km * 1e4 - 0.5, fr"a priori bound $k_*={km*1e3:.3f}\times10^{{-3}}$",
            va="top", ha="right", fontsize=10, color=INK)
    ax.set_xlabel(r"$\mathrm{z}$")
    ax.set_ylabel(r"$u_N'(\mathrm{z})\;[\times10^{-4}]$")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 17.5)
    panel_label(ax, "(b)")
    fig.tight_layout(w_pad=1.5)
    save(fig, "fig_example")


# ------------------------------------------------------------------ Fig. 5
def fig_convergence():
    R = json.load(open(os.path.join(HERE, "..", "..", "results", "results.json")))
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.1))
    ax = axs[0]
    for i, lam in enumerate(["0.01", "1.0", "10.0", "20.0", "40.0"]):
        e = np.array(R["convergence"][lam]["errors"])
        n = np.arange(len(e))
        ax.semilogy(n, e, color=SERIES[i], marker=MARKERS[i], ms=4.5, lw=1.6,
                    label=fr"$\lambda={float(lam):g}$")
    ax.set_xlabel(r"iteration $n$")
    ax.set_ylabel(r"$\|U^{n+1}-U^n\|_\infty$")
    ax.set_ylim(1e-17, 30)
    ax.set_xlim(-1, 44)
    ax.legend(loc="upper right", handlelength=1.8)
    panel_label(ax, "(a)")

    ax = axs[1]
    for i, lam in enumerate(["0.01", "10.0"]):
        rows = R["mesh"][lam]["rows"]
        N = np.array([r["N"] for r in rows])
        nrm = R["mesh"][lam]["colloc_norm"]
        e = np.array([r["e_N"] for r in rows]) / nrm
        d = np.array([r["d_N"] for r in rows]) / nrm
        ax.loglog(N, e, color=SERIES[i], marker=MARKERS[i], ms=5.5, lw=1.8,
                  label=fr"$e_N/\|u\|_\infty$, $\lambda={float(lam):g}$")
        ax.loglog(N, d, color=SERIES[i], marker=MARKERS[i], ms=5.5, lw=1.5, mfc="white", mew=1.4,
                  ls=(0, (4, 2)), label=fr"$d_N/\|u\|_\infty$, $\lambda={float(lam):g}$")
    NN = np.array([25, 1600])
    ax.loglog(NN, 0.6 * (NN / 25.0) ** -2 * 1e-3, color=INK2, lw=1.2)
    ax.text(150, 2.4e-5, r"slope $-2$", color=INK, fontsize=10, rotation=-28)
    ax.set_xlabel(r"$N$")
    ax.set_ylabel("relative error")
    ax.legend(loc="lower left", fontsize=8.6, handlelength=2.3)
    panel_label(ax, "(b)")
    fig.tight_layout(w_pad=1.3)
    save(fig, "fig_convergence")


# ------------------------------------------------------------------ Fig. 6
def fig_lambda():
    x = np.linspace(0, 1, 401)
    fig = plt.figure(figsize=(7.6, 3.4))
    gs = GridSpec(1, 4, width_ratios=[1.0, 0.22, 1.25, 0.05], wspace=0.08, figure=fig)
    ax = fig.add_subplot(gs[0, 0])
    for i, lam in enumerate([1.0, 5.0, 10.0, 15.0, 20.0]):
        S = solve_nystrom(L1, L2, lam, N=400, tol=1e-12)
        ax.plot(x, S(x), color=SERIES[i], marker=MARKERS[i], markevery=(i * 9, 50),
                label=fr"$\lambda={lam:g}$")
    ax.set_xlabel(r"$\mathrm{z}$")
    ax.set_ylabel(r"$u_\lambda(\mathrm{z})$")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 0.9)
    ax.legend(loc="upper left", handlelength=1.8)
    panel_label(ax, "(a)")

    ax = fig.add_subplot(gs[0, 2], projection="3d")
    lams = np.linspace(0.5, 20.0, 60)
    xs = np.linspace(0, 1, 121)
    U = np.array([solve_nystrom(L1, L2, lam, N=200, tol=1e-12)(xs) for lam in lams])
    X, Lm = np.meshgrid(xs, lams)
    m = surface3d(ax, X, Lm, U, CMAP_MAIN, elev=25, azim=-130, zticks=[0, 0.2, 0.4, 0.6, 0.8])
    ax.set_xticks([0, 0.5, 1.0])
    ax.set_yticks([0, 5, 10, 15, 20])
    ax.set_xlabel(r"$\mathrm{z}$", labelpad=3)
    ax.yaxis.set_rotate_label(False)
    ax.set_ylabel(r"$\lambda$", labelpad=3, rotation=0)
    panel_label(ax, "(b)")
    cax = fig.add_subplot(gs[0, 3])
    cb = fig.colorbar(m, cax=cax)
    cb.set_label(r"$u_\lambda(\mathrm{z})$")
    cb.ax.tick_params(labelsize=9)
    save(fig, "fig_lambda")


# ------------------------------------------------------------------ Fig. 7
def fig_ell_iter():
    x = np.linspace(0, 1, 401)
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.15))
    ax = axs[0]
    for i, (a, b) in enumerate([(0.5, 1.0), (1.0, 2.0), (1.0, 3.0), (2.0, 4.0), (3.0, 6.0)]):
        S = solve_nystrom(a, b, 10.0, N=400, tol=1e-12)
        ax.plot(x, S(x), color=SERIES[i], marker=MARKERS[i], markevery=(i * 9, 50),
                label=fr"$(\ell_1,\ell_2)=({a:g},{b:g})$")
    ax.set_xlabel(r"$\mathrm{z}$")
    ax.set_ylabel(r"$u(\mathrm{z})$")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1.55)
    ax.legend(loc="upper left", handlelength=1.6, fontsize=8.6, ncol=2, columnspacing=0.8)
    panel_label(ax, r"(a)  $\lambda=10$")

    ax = axs[1]
    lam = 20.0
    S = solve_nystrom(L1, L2, lam, N=400, tol=1e-13)
    S0 = solve_nystrom(L1, L2, lam, f=lambda z, u, v: u / 8.0 + np.sin(z), N=400, tol=1e-13)
    ax.plot(x, S(x), color=SERIES[0], marker=MARKERS[0], markevery=(0, 50), label=r"$u(\mathrm{z})$")
    ax.plot(x, S.iterate2(x), color=SERIES[1], marker=MARKERS[1], markevery=(15, 50),
            label=r"$u^{[2]}=u\circ\psi\circ u$")
    ax.plot(x, S0(x), color=SERIES[2], marker=MARKERS[2], markevery=(30, 50), ls=(0, (4, 2)),
            label=r"$\tilde u$ (without $u^{[2]}$)")
    ax.set_xlabel(r"$\mathrm{z}$")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 0.95)
    ax.legend(loc="lower right", handlelength=2.2)
    panel_label(ax, r"(b)  $\lambda=20$")
    fig.tight_layout(w_pad=1.3)
    save(fig, "fig_ell_iter")


# ------------------------------------------------------------------ Fig. 8
def feedback_data(lams, xs, N=200):
    D, rel, norms = [], [], []
    for lam in lams:
        S = solve_nystrom(L1, L2, lam, N=N, tol=1e-12, maxit=5000)
        S0 = solve_nystrom(L1, L2, lam, f=lambda z, u, v: u / 8.0 + np.sin(z), N=N, tol=1e-12, maxit=5000)
        u, u0 = S(xs), S0(xs)
        D.append(u - u0)
        rel.append(np.max(np.abs(u - u0)) / np.max(np.abs(u)))
        norms.append(np.max(np.abs(u)))
    return np.array(D), np.array(rel), np.array(norms)


def fig_feedback():
    R = json.load(open(os.path.join(HERE, "..", "..", "results", "results.json")))
    lamU = R["thresholds"]["lambda_U"]
    lam1 = R["feedback"]["lambda_one"]
    xs = np.linspace(0, 1, 121)
    lams = np.linspace(0.5, 40.0, 72)
    D, rel, norms = feedback_data(lams, xs)
    fig = plt.figure(figsize=(7.6, 3.4))
    gs = GridSpec(1, 5, width_ratios=[1.25, 0.10, 0.045, 0.42, 1.0], wspace=0.06, figure=fig)
    ax = fig.add_subplot(gs[0, 0], projection="3d")
    X, Lm = np.meshgrid(xs, lams)
    m = surface3d(ax, X, Lm, D, CMAP_AUX, elev=25, azim=-130, zticks=[0, 0.2, 0.4, 0.6])
    ax.set_xticks([0, 0.5, 1.0])
    ax.set_yticks([0, 10, 20, 30, 40])
    ax.set_xlabel(r"$\mathrm{z}$", labelpad=3)
    ax.yaxis.set_rotate_label(False)
    ax.set_ylabel(r"$\lambda$", labelpad=3, rotation=0)
    panel_label(ax, "(a)")
    cax = fig.add_subplot(gs[0, 2])
    cb = fig.colorbar(m, cax=cax, ticks=[0, 0.2, 0.4, 0.6])
    cax.set_title(r"$u_\lambda-\tilde u_\lambda$", fontsize=10.5, pad=6)
    cb.ax.tick_params(labelsize=9.5)

    ax = fig.add_subplot(gs[0, 4])
    ax.plot(lams, 100 * rel, color=SERIES[0], marker=MARKERS[0], markevery=6)
    ax.axvline(lam1, color=INK2, lw=1.3, ls=(0, (1.2, 1.6)))
    ax.text(lam1 - 0.8, 27.0, r"$\|u_\lambda\|_\infty=1$", ha="right", va="center", fontsize=10, color=INK)
    ax.axvline(lamU, color=INK, lw=1.3, ls=(0, (5, 3)))
    ax.text(lamU + 0.8, 3.0, r"$\lambda_U$", ha="left", va="center", fontsize=11, color=INK)
    ax.set_xlabel(r"$\lambda$")
    ax.set_ylabel(r"relative difference (%)")
    ax.set_xlim(0, 40)
    ax.set_ylim(0, 30)
    panel_label(ax, "(b)")
    save(fig, "fig_feedback")


if __name__ == "__main__":
    fig_green_3d()
    fig_green_sections()
    fig_dGdz()
    fig_example()
    fig_convergence()
    fig_lambda()
    fig_ell_iter()
    fig_feedback()
    print("figures written to", FIG)
