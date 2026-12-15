"""
Direction of bifurcation and stability illustrations.

  * center-manifold coefficient a over phi_1 in [0.02, 0.95] and
    epsilon_1 = epsilon_2 in {0, 0.001, 0.02, 0.10, 0.30};
  * direct integration over 10^6 days from five initial conditions at
    phi_1 = 0.15, R0 = 0.988, and the relaxation eigenvalue;

Output: figures/fig_coefficient_a.png, figures/fig_no_bistability.png,
data/bifurcation_coefficient_a.csv,
data/no_bistability_trajectories.csv, results/bifurcation_results.json
"""
import numpy as np

from model import BASELINE, R0, alpha_for_R0, center_manifold, simulate, rhs
from uganda import DATA, FIGURES, save_json, style

plt = style()
out = {}

# ---- coefficient a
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

# ---- no bistability near R0 = 1
p5 = dict(BASELINE, alpha=alpha_for_R0(BASELINE, 0.988))
out['scenario_no_bistability'] = dict(alpha=p5['alpha'], R0=R0(p5), phi_1=p5['phi_1'])
N = BASELINE['Lambda'] / BASELINE['mu_1']
ics = {'Minuscule': 0.001, 'Tiny': 0.01, 'Small': 0.05, 'Medium': 0.25, 'Large': 0.5}
t = np.logspace(-1, 6, 3000)  # 10^6 days (relaxation time ~2.4e4 days)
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

save_json(out, 'bifurcation_results.json')
for k, v in out.items():
    print(k, v)
