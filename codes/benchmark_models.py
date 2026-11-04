"""
Comparison with nested benchmark models (Section 4.4, Table 4).

SEIRD and a hospital-only SEIHRD model (no home-care compartment) are fitted to
the same Uganda daily-case series, with the same observation model and the same
six fitted quantities (alpha_hi, alpha_lo, k_sw, t_sw, kappa, I0); kappa is the
exit rate from I. AIC and BIC use the Gaussian likelihood with profiled variance.

Output: results/benchmark_results.json
"""
import json

import numpy as np
from scipy.integrate import odeint
from scipy.optimize import differential_evolution

from model import BASELINE as P
from uganda import days, cases, fit_mask, RHO, SCALE, N_STAR, E0, FIT_FILE, save_json

BOUNDS = [(0.05, 3.0), (0.005, 0.5), (0.02, 1.0), (1, 140), (0.02, 1.0), (0.001, 0.5)]


def alpha(x, t):
    return x[1] + (x[0] - x[1]) / (1 + np.exp(x[2] * (t - x[3])))


def seird(y, t, x):
    S, E, I, R = y
    lam = alpha(x, t) * I / (S + E + I + R)
    return [P['Lambda'] - P['mu_1'] * S - lam * S, lam * S - (P['mu_1'] + P['beta']) * E,
            P['beta'] * E - (P['mu_1'] + x[4]) * I, x[4] * I - P['mu_1'] * R]


def seihrd(y, t, x):
    S, E, I, H, R = y
    lam = alpha(x, t) * (I + P['xi_H'] * H) / (S + E + I + H + R)
    w = P['mu_1'] + P['phi_1'] + P['pi_1']
    return [P['Lambda'] - P['mu_1'] * S - lam * S, lam * S - (P['mu_1'] + P['beta']) * E,
            P['beta'] * E - (P['mu_1'] + x[4]) * I, P['gamma'] * x[4] * I - w * H,
            (1 - P['gamma']) * x[4] * I + P['phi_1'] * H - P['mu_1'] * R]


def rmse(x, f, n):
    y0 = [N_STAR - E0 - x[5], E0, x[5]] + [0.0] * (n - 3)
    s = odeint(f, y0, days, args=(x,), rtol=1e-8, atol=1e-11)
    c = RHO * P['beta'] * s[:, 1] * SCALE
    return np.sqrt(np.mean((c[fit_mask] - cases[fit_mask]) ** 2))


def criteria(r, k=6):
    n = int(fit_mask.sum())
    return dict(RMSE=r, AIC=n * np.log(r ** 2) + 2 * k, BIC=n * np.log(r ** 2) + k * np.log(n))


def main():
    fit = json.load(open(FIT_FILE))
    out = {'SEIHM-R-D': dict(**criteria(fit['rmse_cases']), infectious_exit_rate=fit['kappa'])}
    for name, f, n in [('SEIRD', seird, 4), ('SEIHRD', seihrd, 5)]:
        r = differential_evolution(rmse, BOUNDS, args=(f, n), seed=42, maxiter=200, popsize=15,
                                   tol=1e-9, polish=True, workers=2, updating='deferred')
        out[name] = dict(**criteria(r.fun), infectious_exit_rate=r.x[4], parameters=r.x)
    for k, v in out.items():
        print(f"{k}: RMSE = {v['RMSE']:.2f}, AIC = {v['AIC']:.1f}, BIC = {v['BIC']:.1f}, "
              f"1/kappa = {1 / v['infectious_exit_rate']:.1f} days")
    save_json(out, 'benchmark_results.json')


if __name__ == '__main__':
    main()
