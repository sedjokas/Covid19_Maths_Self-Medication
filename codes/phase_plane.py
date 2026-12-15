"""
S-I phase plane at R0 = 2.5.
X* is computed from the closed form of Proposition prop:EEunique. Trajectories start
in a neighbourhood of X* (S, I scaled by 0.8-1.2, other compartments on the linear
care pathway), because from an epidemic seed the approach to X* passes through
troughs with I < 1e-9 lasting decades (fade-out in a finite population).
Output: figures/fig_phase_plane.png, results/phase_plane.json
"""
import json
import numpy as np
from model import BASELINE, alpha_for_R0, derived, simulate, R0
from uganda import FIGURES, RESULTS, style

p = dict(BASELINE, alpha=alpha_for_R0(BASELINE, 2.5))
K, L, w1, w2, Q, PH, PM = derived(p)
h = p['kappa'] * PH / Q; m = p['kappa'] * PM / Q
r = (p['phi_1'] * h + p['phi_2'] * m) / p['mu_1']
Sw = L / p['beta'] + 1 + h + m + r
R0v = R0(p)
I_s = (p['Lambda'] / p['mu_1']) / (Sw / (R0v - 1) + (K * L / p['beta'] - p['epsilon_1'] * h - p['epsilon_2'] * m) / p['mu_1'])
X = np.array([Sw * I_s / (R0v - 1), L / p['beta'] * I_s, I_s, h * I_s, m * I_s, r * I_s])
N0 = p['Lambda'] / p['mu_1']
plt = style()
fig, ax = plt.subplots(figsize=(5.5, 4))
starts = [(0.8, 1.2), (1.2, 0.8), (1.2, 1.2), (0.85, 0.85), (1.0, 1.2)]
res = []
for (fs, fi), col in zip(starts, plt.cm.tab10.colors):
    y0 = np.append(X * np.array([fs, fi, fi, fi, fi, 1.0]), 0.0)
    y0[5] = max(N0 - y0[:5].sum(), 0.0) if fs * X[0] + fi * X[1:5].sum() < N0 else X[5]
    t = np.linspace(0, 3e5, 30001)
    from scipy.integrate import solve_ivp
    from model import rhs
    sol = solve_ivp(lambda tt, yy: rhs(yy, tt, p), (0, t[-1]), y0, method='Radau', rtol=1e-9, atol=1e-14, t_eval=t)
    assert sol.success, sol.message
    s = sol.y.T
    res.append(dict(start=[fs, fi], final_rel_err=float(np.max(np.abs(s[-1, :6] - X) / X))))
    ax.plot(1000 * s[:, 0] / N0, 1000 * s[:, 2] / N0, color=col, lw=1)
    ax.plot(1000 * y0[0] / N0, 1000 * y0[2] / N0, 'o', color=col, ms=4)
ax.plot(1000 * X[0] / N0, 1000 * X[2] / N0, 'r*', ms=14, label='Endemic equilibrium $X^*$')
ax.set_xlabel('$S$ per 1,000'); ax.set_ylabel('$I$ per 1,000')
ax.set_title('Phase plane, $\\mathcal{R}_0=2.5$: convergence to $X^*$'); ax.legend()
fig.tight_layout(); fig.savefig(FIGURES / 'fig_phase_plane.png'); plt.close(fig)
out = dict(alpha=p['alpha'], R0=R0v, X_star_model_units=X.tolist(),
           S_star_per1000=1000 * X[0] / N0, I_star_per1000=1000 * X[2] / N0, runs=res)
json.dump(out, open(RESULTS / 'phase_plane.json', 'w'), indent=1)
print(out)
