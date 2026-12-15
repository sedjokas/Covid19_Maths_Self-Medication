"""
Capacity-constrained hospital admission.

Computes the critical effective capacity H_max^c of Eq. (9) for the baseline
and Uganda-calibrated parameters, and the exact endemic-equilibrium branches
for several capacities.

Output: results/capacity_results.json, figures/fig_capacity_bifurcation.png
"""
import numpy as np

from model import BASELINE, center_manifold, critical_capacity, endemic_branch, simulate
from uganda import N_STAR, SCALE, POP, fitted_parameters, save_json, FIGURES, style

plt = style()
pu, y0, _ = fitted_parameters()
pu_const = dict(pu, alpha=pu['alpha_hi'])
for k in ['alpha_hi', 'alpha_lo', 'k_sw', 't_sw']:
    pu_const.pop(k)

out = {}
I_values = np.geomspace(1e-8, 3, 600)
fig, axes = plt.subplots(1, 2, figsize=(10, 3.6))
for key, p, ax, title, ymax in [('baseline', dict(BASELINE), axes[0], '(a) Baseline parameters', 4),
                                ('uganda', pu_const, axes[1], '(b) Uganda-calibrated parameters', 1)]:
    cm = center_manifold(p)
    Hc = critical_capacity(p)
    ytop = 0
    out[key] = dict(alpha_c=cm['alpha_c'], a=cm['a'], v_H=cm['v_H'], v_M=cm['v_M'], H_max_c=Hc,
                    H_max_c_per1000=1000 * Hc / N_STAR, H_max_c_people_uganda=Hc * SCALE,
                    turning_point_R0={})
    for f, col in [(None, 'k'), (2, '#1f77b4'), (1, '#9467bd'), (0.5, '#ff7f0e'), (0.2, '#d62728')]:
        b = endemic_branch(p, None if f is None else f * Hc, I_values)
        out[key]['turning_point_R0'][str(f)] = b[:, 0].min()
        lab = 'No capacity limit' if f is None else ('$H_{\\max}=H_{\\max}^c$' if f == 1 else f'$H_{{\\max}}={f}\\,H_{{\\max}}^c$')
        ax.plot(b[:, 0], b[:, 1], color=col, label=lab)
        sel = b[:, 0] <= 1.05
        ytop = max(locals().get('ytop', 0), b[sel, 1].max() if sel.any() else 0)  # data-driven y-limit
    ax.plot([0.9, 1], [0, 0], 'k'); ax.axvline(1, color='grey', ls=':', lw=0.8)
    ax.set_xlim(0.97, 1.05); ax.set_ylim(0, 1.1 * ytop); ytop = 0
    ax.set_xlabel('$\\mathcal{R}_0$'); ax.set_ylabel('Endemic $I^*$ per 1,000'); ax.set_title(title)
    ax.legend(fontsize=7)
fig.tight_layout(); fig.savefig(FIGURES / 'fig_capacity_bifurcation.png'); plt.close(fig)

s = simulate(pu, np.linspace(0, 152, 1521), y0)
out['uganda_peak_H_people'] = s[:, 3].max() * SCALE
out['uganda_peak_H_per1000'] = 1000 * s[:, 3].max() * SCALE / POP
save_json(out, 'capacity_results.json')
for k, v in out.items():
    print(k, v)
