"""
Cross-country parameter transfer (Supplementary Material S1).

The contact rate alpha, the care-entry rate kappa, a common severity multiplier s
on (pi_1, pi_2, mu_2) and the initial infectious seed are re-fitted to the
cumulative-mortality curves of Mozambique, Senegal and Cameroon; all other
parameters, including beta, are held at their Uganda values.

Output: results/transfer_results.json, figures/fig_transfer_<country>.pdf
"""
import json

import numpy as np
from scipy.integrate import odeint
from scipy.optimize import differential_evolution

from model import rhs
from uganda import DATA, RHO, N_STAR, fitted_parameters, save_json, FIGURES, style

POPULATIONS = {'MOZ': 31178238, 'SEN': 16743930, 'CMR': 26545864}  # World Bank 2020
BOUNDS = [(0.02, 1.5), (0.05, 20.0), (0.02, 1.0), (0.0001, 0.5)]   # alpha, severity multiplier s, kappa, I0


def model_deaths(x, base, t, scale, c0):
    alpha, sev, kappa, I0 = x
    E0 = c0 / (RHO * base['beta'] * scale)
    q = dict(base, alpha=alpha, kappa=kappa, pi_1=base['pi_1'] * sev, pi_2=base['pi_2'] * sev,
             mu_2=base['mu_2'] * sev)
    sol = odeint(rhs, [N_STAR - E0 - I0, E0, I0, 0, 0, 0, 0], t, args=(q, None),
                 rtol=1e-8, atol=1e-11)
    return sol[:, 6] * scale


def rmse(x, deaths, *ctx):
    return np.sqrt(np.mean((model_deaths(x, *ctx) - deaths) ** 2))


def run_country(code, meta, base):
    deaths = np.array(meta['cum_deaths'], float)
    deaths = deaths - deaths[0]
    t = np.arange(len(deaths), dtype=float)
    scale = POPULATIONS[code] / N_STAR
    ctx = (base, t, scale, float(meta['new_cases_day0']))
    r = differential_evolution(rmse, BOUNDS, args=(deaths,) + ctx, seed=7, maxiter=300, popsize=25,
                               tol=1e-10, polish=True, updating='deferred', workers=5)
    fitted = model_deaths(r.x, *ctx)
    r2 = 1 - np.sum((deaths - fitted) ** 2) / np.sum((deaths - deaths.mean()) ** 2)
    nz = deaths > 0
    mape = 100 * np.mean(np.abs((fitted[nz] - deaths[nz]) / deaths[nz]))

    rng = np.random.default_rng(sum(map(ord, code)))
    band = np.array([model_deaths([r.x[0] * rng.uniform(0.85, 1.15), r.x[1] * rng.uniform(0.85, 1.15),
                                   r.x[2] * rng.uniform(0.85, 1.15), r.x[3]], *ctx) for _ in range(150)])
    lo, hi = np.percentile(band, [2.5, 97.5], axis=0)

    plt = style()
    fig, ax = plt.subplots(figsize=(4.2, 3.6))
    ax.fill_between(t, lo, hi, color='indianred', alpha=0.2, label='$\\pm15\\%$ band')
    ax.plot(t, deaths, 'k.', ms=5, label='Observed')
    ax.plot(t, fitted, 'r-', lw=2, label='Model ($\\alpha$, $\\kappa$, severity re-fitted)')
    ax.set_xlabel('Day'); ax.set_ylabel('Cumulative deaths')
    ax.set_title(f"{meta['name']} ($R^2$ = {r2:.3f})"); ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(FIGURES / f"fig_transfer_{meta['name']}.pdf"); plt.close(fig)

    print(f"{meta['name']}: alpha = {r.x[0]:.4f}, severity x{r.x[1]:.3f}, kappa = {r.x[2]:.4f}, "
          f"R2 = {r2:.4f}, MAPE = {mape:.1f}%")
    return dict(name=meta['name'], alpha=r.x[0], severity_multiplier=r.x[1], kappa=r.x[2], I0=r.x[3],
                R2=r2, MAPE=mape, RMSE_deaths=r.fun, population=POPULATIONS[code],
                window=[meta['dates'][0], meta['dates'][-1]])


def main():
    base, _, _ = fitted_parameters()
    for k in ['alpha_hi', 'alpha_lo', 'k_sw', 't_sw']:
        base.pop(k)
    data = json.load(open(DATA / 'transfer_data.json'))
    out = {code: run_country(code, meta, base) for code, meta in data.items()}
    out['mean_R2'] = float(np.mean([out[c]['R2'] for c in data]))
    print(f"mean R2 = {out['mean_R2']:.4f}")
    save_json(out, 'transfer_results.json')


if __name__ == '__main__':
    main()
