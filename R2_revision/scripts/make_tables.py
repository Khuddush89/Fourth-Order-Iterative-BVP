"""Writes the LaTeX tables of the revised manuscript from results.json / results2.json."""
import json, math, os
R = json.load(open('results.json')); R2 = json.load(open('results2.json'))
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'results'); os.makedirs(OUT, exist_ok=True)
def sci(x, d=3):
    if x == 0: return '$0$'
    e = int(math.floor(math.log10(abs(x)))); m = x/10**e
    if round(m, d) >= 10: m /= 10; e += 1
    return f"${m:.{d}f}\\times10^{{{e}}}$"
def fx(x, d=7): return f"{x:.{d}f}"
def w(name, s): open(os.path.join(OUT, 'table_R2_'+name[4:]+'.tex'), 'w').write(s)

# --- constants table ---
rows = []
for k, lab in [('0.5,1.0', '(0.5,\\,1)'), ('1.0,2.0', '(1,\\,2)'), ('1.0,3.0', '(1,\\,3)'), ('2.0,4.0', '(2,\\,4)'), ('3.0,6.0', '(3,\\,6)')]:
    c = R['constants'][k]
    rows.append(f"${lab}$ & {c['AG']:.6f} & {c['DG']:.6f} & {c['Gamma']:.6f} & {c['LG']:.6f} & {c['LGopt']:.6f}\\\\")
w('tab_constants', "\n".join(rows)+"\n")

# --- verification table, lambda=0.01, two pairs ---
a, b = R['verif']['1.0,2.0'], R['verif']['0.5,1.0']
ra = R['mesh']['1.0,2.0,0.01']['residual']; rb = R['mesh']['0.5,1.0,0.01']['residual']
ra4 = [x for x in ra if x['N'] == 400][0]; rb4 = [x for x in rb if x['N'] == 400][0]
L = []
L.append(f"$A_G=W(1)$ & {fx(a['AG'])} & {fx(b['AG'])} & \\eqref{{AG}}\\\\")
L.append(f"$D_G=\\int_0^1G(s,s)\\,ds$ & {fx(a['DG'])} & {fx(b['DG'])} & not a bound, Remark~\\ref{{rem:AG}}\\\\")
L.append(f"$\\Gamma_G=G(1,1)$ & {fx(a['Gamma'])} & {fx(b['Gamma'])} & \\eqref{{Gmax}}\\\\")
cA = R['constants']['1.0,2.0']; cB = R['constants']['0.5,1.0']
L.append(f"$L_G$ & {fx(a['LG'])} & {fx(b['LG'])} & \\eqref{{LG}}\\\\")
L.append(f"$L_G^{{\\rm opt}}=\\max|\\partial_{{\\mathrm z}}G|$ & {fx(cA['LGopt'])} & {fx(cB['LGopt'])} & Remark~\\ref{{rem:LGsharp}}\\\\")
L.append(f"$\\alpha_1$, $\\alpha_2$, $f_0$ & \\multicolumn{{2}}{{c}}{{$0.125$, $0.1$, ${a['f0']:.6f}$}} & \\eqref{{H}}\\\\")
L.append(f"$M_f(1)=\\sin1+0.225$ & \\multicolumn{{2}}{{c}}{{${a['Mf1']:.6f}$}} & \\\\")
L.append(f"$\\lambda A_GM_f(1)$ & {sci(a['cond41'])} & {sci(b['cond41'])} & $\\le L=1$, \\eqref{{eq41}}\\\\")
L.append(f"$\\lambda L_GM_f(1)$ & {sci(a['cond42'])} & {sci(b['cond42'])} & $\\le k=1$, \\eqref{{eq42}}\\\\")
L.append(f"$q$ for $(L,k)=(1,1)$ & {sci(a['q11'])} & {sci(b['q11'])} & $<1$, \\eqref{{eq44}}\\\\")
L.append(f"$L_*$ & {sci(a['Ls'])} & {sci(b['Ls'])} & \\eqref{{Lstar}}\\\\")
L.append(f"$k_*$ & {sci(a['ks'])} & {sci(b['ks'])} & \\eqref{{Lstar}}\\\\")
L.append(f"$q_*$ & {sci(a['qs'])} & {sci(b['qs'])} & $<1$, \\eqref{{qstar}}\\\\")
L.append(f"$\\lambda_E$, $\\lambda_U$ & {a['lamE']:.2f}, {a['lamU']:.2f} & {b['lamE']:.2f}, {b['lamU']:.2f} & Remark~\\ref{{rem:range}}\\\\")
L.append("\\midrule\n\\multicolumn{4}{l}{Numerical approximation ($N=400$)}\\\\\n\\midrule")
L.append(f"$\\|u_N\\|_\\infty=u_N(1)$ & {sci(a['uN_max'])} & {sci(b['uN_max'])} & $<L_*$\\\\")
L.append(f"$\\max|u_N'|=u_N'(0)$ & {sci(a['duN_max'])} & {sci(b['duN_max'])} & $<k_*$\\\\")
L.append(f"$\\|u_N^{{[2]}}\\|_\\infty$ & {sci(a['u2_max'])} & {sci(b['u2_max'])} & $<\\|u_N\\|_\\infty$\\\\")
L.append(f"$\\min u_N$ & \\multicolumn{{2}}{{c}}{{$0$ (at $\\mathrm z=0$ only)}} & positive on $(0,1]$\\\\")
L.append(f"$r_N=\\|Tu_N-u_N\\|_\\infty$ & {sci(ra4['r'],4)} & {sci(rb4['r'],4)} & \\eqref{{rN}}\\\\")
L.append(f"$\\beta_N=r_N/(1-q_*)$ & {sci(ra4['bound'],4)} & {sci(rb4['bound'],4)} & $\\ge\\|u_N-u^*\\|_\\infty$, \\eqref{{apost}}\\\\")
w('tab_example', "\n".join(L)+"\n")

# --- mesh table ---
A = R['mesh']['1.0,2.0,0.01']['rows']; B = R['mesh']['1.0,2.0,10.0']['rows']
L = []
for x, y in zip(A, B):
    e1 = sci(x['eN']) if 'eN' in x else '--'; o1 = f"{x['EOC']:.3f}" if 'EOC' in x else '--'
    e2 = sci(y['eN']) if 'eN' in y else '--'; o2 = f"{y['EOC']:.3f}" if 'EOC' in y else '--'
    L.append(f"{x['N']} & {e1} & {o1} & {sci(x['dN'])} & {e2} & {o2} & {sci(y['dN'])}\\\\")
w('tab_mesh', "\n".join(L)+"\n")

# --- a posteriori table ---
L = []
keys = ['1.0,2.0,0.01', '1.0,2.0,10.0', '0.5,1.0,0.01']
for i, N in enumerate([25, 50, 100, 200, 400, 800, 1600]):
    cells = [str(N)]
    for k in keys:
        M = R['mesh'][k]; d = [x for x in M['rows'] if x['N'] == N][0]; r = [x for x in M['residual'] if x['N'] == N][0]
        assert r['inB']
        cells += [sci(d['dN']), sci(r['bound'])]
    L.append(" & ".join(cells)+"\\\\")
w('tab_apost', "\n".join(L)+"\n")

# --- exact solution table ---
L = []
E1 = R['exact']['1.0,2.0,1.0']; E2 = R['exact']['0.5,1.0,1.0']
for x1, r1, x2, r2 in zip(E1['rows'], E1['residual'], E2['rows'], E2['residual']):
    assert r1['inB'] and r2['inB'] and r1['bound'] >= x1['err'] and r2['bound'] >= x2['err']
    o1 = f"{x1['EOC']:.3f}" if 'EOC' in x1 else '--'; o2 = f"{x2['EOC']:.3f}" if 'EOC' in x2 else '--'
    L.append(f"{x1['N']} & {sci(x1['err'])} & {o1} & {sci(r1['bound'])} & {sci(x2['err'])} & {o2} & {sci(r2['bound'])}\\\\")
w('tab_exact', "\n".join(L)+"\n")

# --- Picard table ---
L = []
for r in R2['conv']:
    q = r['q']; qs = sci(q) if q < 1e-3 else f"{q:#.4g}"
    rho = r['rho']; rs = sci(rho) if rho < 1e-3 else f"{rho:#.4g}"
    L.append(f"{r['lam']:g} & {qs} & {r['nq'] if r['nq'] is not None else '--'} & {rs} & {r['nit']}\\\\")
w('tab_conv', "\n".join(L)+"\n")

# --- lambda table ---
def g4(x):
    return sci(x) if x < 1e-3 else f"{x:#.4g}"
L = []
for r in R2['lambda']:
    L.append(f"{r['lam']:g} & {g4(r['Ls'])} & {g4(r['ks'])} & {g4(r['q'])} & {r['nit']} & {g4(r['unorm'])} & {g4(r['dumax'])} & {g4(r['u2'])}\\\\")
w('tab_lambda', "\n".join(L)+"\n")

# --- ell table ---
L = []
labs = {(0.5, 1.0): '(0.5,\\,1)', (1.0, 2.0): '(1,\\,2)', (1.0, 3.0): '(1,\\,3)', (2.0, 4.0): '(2,\\,4)', (3.0, 6.0): '(3,\\,6)'}
for r in R2['ell']:
    L.append(f"${labs[tuple(r['pair'])]}$ & {r['Ls']:.6f} & {r['ks']:.6f} & {r['q']:.6f} & {r['nit']} & {r['unorm']:.6f} & {r['dumax']:.6f}\\\\")
w('tab_ell', "\n".join(L)+"\n")
print(open(os.path.join(OUT, 'table_R2_example.tex')).read())
for n in ['tab_constants','tab_mesh','tab_apost','tab_exact','tab_conv','tab_lambda','tab_ell']:
    print('---', n); print(open(os.path.join(OUT, 'table_R2_'+n[4:]+'.tex')).read())
