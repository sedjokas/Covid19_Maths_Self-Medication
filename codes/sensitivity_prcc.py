"""
Global sensitivity analysis.

1,000 Latin hypercube samples of 15 parameters, each uniform within +/-25% of
its Uganda-calibrated value; partial rank correlation coefficients for R0,
cumulative deaths at day 153 and peak community-managed prevalence.

Output: results/prcc_results.json, figures/fig_prcc.png
"""
import numpy as np
from scipy.stats import qmc, rankdata, t as tdist

from model import R0, simulate
from uganda import SCALE, fitted_parameters, save_json, FIGURES, style

NAMES = ['alpha_hi', 'beta', 'gamma', 'kappa', 'theta_1', 'theta_2', 'pi_1', 'pi_2', 'phi_1',
         'phi_2', 'mu_2', 'epsilon_1', 'epsilon_2', 'eta_M', 'xi_H']
LABELS = {'alpha_hi': r'$\alpha_{hi}$', 'beta': r'$\beta$', 'gamma': r'$\gamma$', 'kappa': r'$\kappa$',
          'theta_1': r'$\theta_1$', 'theta_2': r'$\theta_2$', 'pi_1': r'$\pi_1$', 'pi_2': r'$\pi_2$',
          'phi_1': r'$\varphi_1$', 'phi_2': r'$\varphi_2$', 'mu_2': r'$\mu_2$',
          'epsilon_1': r'$\epsilon_1$', 'epsilon_2': r'$\epsilon_2$', 'eta_M': r'$\eta_M$', 'xi_H': r'$\xi_H$'}


def prcc(X, y):
    R = np.column_stack([rankdata(c) for c in X.T])
    ry = rankdata(y)
    res = []
    for j in range(X.shape[1]):
        Z = np.column_stack([np.ones(len(y)), np.delete(R, j, 1)])
        ex = R[:, j] - Z @ np.linalg.lstsq(Z, R[:, j], rcond=None)[0]
        ey = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
        r = np.corrcoef(ex, ey)[0, 1]
        dof = len(y) - 2 - (X.shape[1] - 1)
        tv = r * np.sqrt(dof / (1 - r ** 2))
        res.append((r, 2 * tdist.sf(abs(tv), dof)))
    return res


def main():
    p0, y0, _ = fitted_parameters()
    n = 1000
    U = qmc.LatinHypercube(d=len(NAMES), seed=1).random(n)
    X = np.zeros((n, len(NAMES)))
    Y = np.zeros((n, 3))
    t = np.linspace(0, 152, 305)  # day 152 = 31 October 2021
    for i in range(n):
        p = dict(p0)
        for j, k in enumerate(NAMES):
            v = p0[k] * (0.75 + 0.5 * U[i, j])
            p[k] = min(v, 0.99) if k == 'gamma' else v
            X[i, j] = p[k]
        s = simulate(p, t, y0)
        Y[i] = [R0(p, p['alpha_hi']), s[-1, 6] * SCALE, s[:, 4].max() * SCALE]

    outputs = ['R0', 'deaths_day153', 'peak_M']
    out = {o: {k: dict(prcc=r, p_value=pv) for k, (r, pv) in zip(NAMES, prcc(X, Y[:, m]))}
           for m, o in enumerate(outputs)}
    save_json(out, 'prcc_results.json')

    plt = style()
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.6), sharey=True)
    titles = ['(a) $\\mathcal{R}_0$', '(b) Cumulative deaths, day 153', '(c) Peak community-managed prevalence']
    for ax, o, title in zip(axes, outputs, titles):
        v = [out[o][k]['prcc'] for k in NAMES]
        col = ['#1f77b4' if out[o][k]['p_value'] < 0.01 else '#c7c7c7' for k in NAMES]
        ax.barh(range(len(NAMES)), v, color=col); ax.axvline(0, color='k', lw=0.6)
        ax.set_xlim(-1, 1); ax.set_xlabel('PRCC'); ax.set_title(title)
    axes[0].set_yticks(range(len(NAMES))); axes[0].set_yticklabels([LABELS[k] for k in NAMES])
    fig.tight_layout(); fig.savefig(FIGURES / 'fig_prcc.png'); plt.close(fig)
    for o in outputs:
        print(o, {k: round(out[o][k]['prcc'], 3) for k in NAMES})


if __name__ == '__main__':
    main()
