"""
Direction of bifurcation and stability illustrations (Sections 3.4-3.5).

  * center-manifold coefficient a over phi_1 in [0.02, 0.95] and
    epsilon_1 = epsilon_2 in {0, 0.001, 0.02, 0.10, 0.30} (Figure 2a);
  * direct integration over 60,000 days from five initial conditions at
    phi_1 = 0.15, R0 = 0.988 (Figure 2b), and the relaxation eigenvalue;
  * S-I phase plane at R0 = 2.5 (alpha = 0.185), convergence to X* (Figure 3).

Output: figures/fig_coefficient_a.png, figures/fig_no_bistability.png,
figures/fig_phase_plane.png, data/bifurcation_coefficient_a.csv,
data/no_bistability_trajectories.csv, results/bifurcation_results.json
"""
import numpy as np

from model import BASELINE, R0, alpha_for_R0, center_manifold, simulate, rhs
from uganda import DATA, FIGURES, save_json, style

plt = style()
out = {}

# ---- Figure 2a: coefficient a
phi1 = np.linspace(0.02, 0.95, 60)
rows = []
fig, ax = plt.subplots(figsize=(6.5, 4.5))
for eps in [0.0, 0.001, 0.02, 0.10, 0.30]:
    a = [center_manifold(dict(BASELINE, phi_1=f, epsilon_1=eps, epsilon_2=eps))['a'] for f in phi1]
    rows += [(f, eps, v) for f, v in zip(phi1, a)]
    ax.plot(phi1, a, lw=2, label=f'$\\epsilon_1=\\epsilon_2={eps}$')
ax.axvline(BASELINE['phi_1'], color='gray', ls=':', lw=1.2, label='baseline $\\varphi_1=0.15$')
ax.set_xlabel('Hospital recovery rate $\\varphi_1$'); ax.set_ylabel('Center-manifold coefficient $a$')
ax.set_title('$a<0$ throughout: forward bifurcation only'); ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig(FIGURES / 'fig_coefficient_a.png'); plt.close(fig)
np.savetxt(DATA / 'bifurcation_coefficient_a.csv', np.array(rows), delimiter=',',
           header='phi_1,epsilon_1_eq_epsilon_2,a', comments='')
out['max_a'] = max(r[2] for r in rows)
assert out['max_a'] < 0

# ---- Figure 2b: no bistability near R0 = 1
p5 = dict(BASELINE, alpha=alpha_for_R0(BASELINE, 0.988))
out['scenario_no_bistability'] = dict(alpha=p5['alpha'], R0=R0(p5), phi_1=p5['phi_1'])
N = BASELINE['Lambda'] / BASELINE['mu_1']
ics = {'Minuscule': 0.001, 'Tiny': 0.01, 'Small': 0.05, 'Medium': 0.25, 'Large': 0.5}
t = np.logspace(-1, np.log10(60000), 3000)
traj = []
fig, ax = plt.subplots(figsize=(6.5, 4.5))
for name, frac in ics.items():
    y0 = [N * (1 - frac), N * frac / 2, N * frac / 2, 0, 0, 0, 0]
    s = simulate(p5, t, y0)
    traj.append(s)
    ax.plot(t, 1000 * s[:, 0] / s[:, :6].sum(axis=1), lw=2, label=f'{name} outbreak')
ax.set_xscale('log'); ax.set_xlabel('Time (days, log scale)'); ax.set_ylabel('Susceptible $S$ per 1,000')
ax.set_title(f'All trajectories reach the DFE ($\\mathcal{{R}}_0$ = {R0(p5):.3f})'); ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig(FIGURES / 'fig_no_bistability.png'); plt.close(fig)
np.savetxt(DATA / 'no_bistability_trajectories.csv',
           np.column_stack([t] + [s for s in traj]), delimiter=',',
           header='time,' + ','.join(f'{n}_{v}' for n in ics for v in 'SEIHMRD'), comments='')
out['final_S_spread'] = float(np.ptp([s[-1, 0] for s in traj]))

# relaxation eigenvalue at the DFE (living subsystem Jacobian, finite differences)
x0 = np.array([N, 0, 0, 0, 0, 0, 0.0])
J = np.zeros((6, 6)); h = 1e-7
for j in range(6):
    dx = np.zeros(7); dx[j] = h
    J[:, j] = (np.array(rhs(x0 + dx, 0, p5)) - np.array(rhs(x0 - dx, 0, p5)))[:6] / (2 * h)
lead = max(np.linalg.eigvals(J).real)
out['relaxation_eigenvalue'] = lead
out['relaxation_time_days'] = -1 / lead

# ---- Figure 3: phase plane at R0 = 2.5
p10 = dict(BASELINE, alpha=0.185)
xs = simulate(p10, np.linspace(0, 20000, 40001), [N - 1, 0, 1, 0, 0, 0, 0])[-1]
out['phase_plane'] = dict(alpha=0.185, R0=R0(p10), S_star=xs[0], I_star=xs[2])
fig, ax = plt.subplots(figsize=(5.5, 4))
starts = [(N - 0.5, 0.5), (0.8 * N, 0.15 * N), (0.5 * N, 0.4 * N), (0.3 * N, 2), (0.95 * N, 0.02 * N)]
for (S0, I0), col in zip(starts, plt.cm.tab10.colors):
    s = simulate(p10, np.linspace(0, 3000, 6001), [S0, 0, I0, 0, 0, N - S0 - I0, 0])
    ax.plot(s[:, 0], s[:, 2], color=col, lw=1.2); ax.plot(S0, I0, 'o', color=col, ms=4)
ax.plot(xs[0], xs[2], 'r*', ms=14, label='Endemic equilibrium $X^*$')
ax.set_xlabel('$S$ (model units)'); ax.set_ylabel('$I$ (model units)')
ax.set_title('Phase plane, $\\mathcal{R}_0=2.5$: convergence to $X^*$'); ax.legend()
fig.tight_layout(); fig.savefig(FIGURES / 'fig_phase_plane.png'); plt.close(fig)

save_json(out, 'bifurcation_results.json')
for k, v in out.items():
    print(k, v)
