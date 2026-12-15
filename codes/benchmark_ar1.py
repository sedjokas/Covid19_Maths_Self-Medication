"""
Benchmark models: SEIRD and SEIHRD fitted with the same Gaussian AR(1)
likelihood on the 7-day average (days 83-89 excluded), 8 estimated quantities each.
Output: results/benchmark_ar1_results.json
"""
import json
import numpy as np
from scipy.integrate import odeint
from scipy.optimize import differential_evolution, minimize

from model import BASELINE as P
from uganda import days, RHO, SCALE, N_STAR, E0, save_json, RESULTS, cases, fit_mask
from calibrate_ar1 import BOUNDS, ar1_nll, N_EST
from benchmark_models import seird, seihrd


def model_m(x, f, n):
    x = np.array(x, float).copy(); x[1] = x[0] * x[1]
    y0 = [N_STAR - E0 - x[5], E0, x[5]] + [0.0] * (n - 3)
    s = odeint(f, y0, days, args=(x,), rtol=1e-8, atol=1e-11)
    return RHO * P['beta'] * s[:, 1] * SCALE


def nll(x, f, n):
    x = np.array(x, float).copy(); x[1] = x[0] * x[1]      # ratio -> alpha_lo (decline enforced)
    y0 = [N_STAR - E0 - x[5], E0, x[5]] + [0.0] * (n - 3)
    s = odeint(f, y0, days, args=(x,), rtol=1e-8, atol=1e-11)
    m = RHO * P['beta'] * s[:, 1] * SCALE
    return ar1_nll(cases - m, x[6])


def main():
    fit = json.load(open(RESULTS / 'uganda_fit_results.json'))
    n = int(fit_mask.sum())
    crit = lambda L: dict(NLL=L, AIC=2 * L + 2 * N_EST, BIC=2 * L + N_EST * np.log(n))
    out = {'SEIHM-R-D': dict(**crit(fit['nll']), RMSE=fit['rmse_cases'], exit_rate_I=fit['kappa'], phi=fit['phi'])}
    for name, f, k in [('SEIRD', seird, 4), ('SEIHRD', seihrd, 5)]:
        r = differential_evolution(nll, BOUNDS, args=(f, k), seed=42, maxiter=300, popsize=20, tol=1e-10,
                                   polish=False, workers=8, updating='deferred')
        loc = minimize(nll, r.x, args=(f, k), method='Nelder-Mead', bounds=BOUNDS,
                       options=dict(maxiter=20000, maxfev=20000, xatol=1e-8, fatol=1e-9, adaptive=True))
        best = loc if loc.fun < r.fun else r
        rmse = float(np.sqrt(np.mean((model_m(best.x, f, k)[fit_mask] - cases[fit_mask]) ** 2)))
        out[name] = dict(**crit(float(best.fun)), RMSE=rmse, exit_rate_I=float(best.x[4]), phi=float(best.x[6]),
                         alpha_hi=float(best.x[0]), alpha_lo=float(best.x[0] * best.x[1]),
                         parameters=best.x)
    for k, v in out.items():
        print(f"{k}: NLL = {v['NLL']:.2f}, AIC = {v['AIC']:.1f}, BIC = {v['BIC']:.1f}, 1/kappa = {1 / v['exit_rate_I']:.1f} d")
    save_json(out, 'benchmark_ar1_results.json')


if __name__ == '__main__':
    main()
