"""
Counterfactual care-pathway scenarios on the calibrated Uganda wave. Each scenario changes one group of
care-pathway parameters for the whole 153 days, keeping the fitted alpha(t).

Output: results/scenario_results.json, figures/fig_uganda_scenarios.png
"""
import numpy as np

from model import R0, simulate
from uganda import SCALE, fitted_parameters, save_json, FIGURES, style

SCENARIOS = [
    ('Fitted Delta wave (reference)', {}),
    ('Care-seeking: $\\gamma=0.10$', {'gamma': 0.10}),
    ('Care-seeking: $\\gamma=0.50$', {'gamma': 0.50}),
    ('Early discharge: $\\theta_1\\times3$', {'theta_1': 3 * 0.396}),
    ('Early discharge: $\\theta_1\\times6$', {'theta_1': 6 * 0.396}),
    ('No surveillance: $\\eta_M=0.8,\\ \\theta_2=0.005$', {'eta_M': 0.8, 'theta_2': 0.005}),
    ('Intensive surveillance: $\\eta_M=0.2,\\ \\theta_2=0.1188$', {'eta_M': 0.2, 'theta_2': 0.1188}),
    ('Integrated: $\\gamma=0.6,\\ \\eta_M=0.2,\\ \\theta_2=0.08$', {'gamma': 0.6, 'eta_M': 0.2, 'theta_2': 0.08}),
]


def main():
    p0, y0, _ = fitted_parameters()
    t = np.linspace(0, 152, 1521)  # day 152 = 31 October 2021
    plt = style()
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.4))
    out = []
    for (name, change), col in zip(SCENARIOS, plt.cm.tab10.colors):
        p = dict(p0, **change)
        s = simulate(p, t, y0)
        r = dict(name=name, change=change, R0=R0(p, p['alpha_hi']), deaths=s[-1, 6] * SCALE,
                 peak_M=s[:, 4].max() * SCALE, peak_H=s[:, 3].max() * SCALE)
        r['deaths_change_pct'] = 100 * (r['deaths'] / out[0]['deaths'] - 1) if out else 0.0
        out.append(r)
        lw = 2 if not change else 1.2
        axes[0].plot(t, s[:, 6] * SCALE, color=col, lw=lw, label=name)
        axes[1].plot(t, s[:, 4] * SCALE / 1e3, color=col, lw=lw)
        print(f"{name}: R0 = {r['R0']:.2f}, deaths = {r['deaths']:.0f} ({r['deaths_change_pct']:+.1f}%), "
              f"peak M = {r['peak_M']:.0f}, peak H = {r['peak_H']:.0f}")
    axes[0].set_title('(a) Cumulative deaths'); axes[0].set_ylabel('Deaths')
    axes[1].set_title('(b) Community-managed prevalence $M$'); axes[1].set_ylabel('Thousands of people')
    for ax in axes:
        ax.set_xlabel('Days since 1 June 2021')
    fig.legend(*axes[0].get_legend_handles_labels(), loc='lower center', ncol=3, fontsize=7, frameon=False)
    fig.tight_layout(rect=(0, 0.17, 1, 1)); fig.savefig(FIGURES / 'fig_uganda_scenarios.png'); plt.close(fig)
    save_json(out, 'scenario_results.json')


if __name__ == '__main__':
    main()
