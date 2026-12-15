"""
Sensitivity analysis: SEIRD and SEIHRD benchmarks fitted with the same negative-binomial
likelihood on raw daily cases (days 80-83 missing) and 7 fitted quantities each.
Output: results/benchmark_nb_results.json
"""
import json
import numpy as np
from scipy.integrate import odeint
from scipy.optimize import differential_evolution, minimize

from model import BASELINE as P
from uganda import days, RHO, SCALE, N_STAR, E0, save_json, RESULTS, raw_cases, raw_mask
from calibrate_nb import BOUNDS, nb_nll
from benchmark_models import seird, seihrd


def nll(x, f, n):
    x = np.array(x, float).copy(); x[1] = x[0] * x[1]      # ratio -> alpha_lo (decline enforced)
    y0 = [N_STAR - E0 - x[5], E0, x[5]] + [0.0] * (n - 3)
    s = odeint(f, y0, days, args=(x,), rtol=1e-8, atol=1e-11)
    m = RHO * P['beta'] * s[:, 1] * SCALE
    return nb_nll(raw_cases[raw_mask], m[raw_mask], np.exp(x[6]))


def main():
    fit = json.load(open(RESULTS / 'daily_nb' / 'uganda_fit_daily_main.json'))
    n = int(raw_mask.sum())
    crit = lambda L: dict(NLL=L, AIC=2 * L + 14, BIC=2 * L + 7 * np.log(n))
    out = {'SEIHM-R-D': dict(**crit(fit['nll']), exit_rate_I=fit['kappa'], nb_size=fit['nb_size'])}
    for name, f, k in [('SEIRD', seird, 4), ('SEIHRD', seihrd, 5)]:
        r = differential_evolution(nll, BOUNDS, args=(f, k), seed=42, maxiter=300, popsize=20, tol=1e-10,
                                   polish=False, workers=8, updating='deferred')
        loc = minimize(nll, r.x, args=(f, k), method='Nelder-Mead', bounds=BOUNDS,
                       options=dict(maxiter=20000, maxfev=20000, xatol=1e-8, fatol=1e-9, adaptive=True))
        best = loc if loc.fun < r.fun else r
        out[name] = dict(**crit(float(best.fun)), exit_rate_I=float(best.x[4]), nb_size=float(np.exp(best.x[6])),
                         alpha_hi=float(best.x[0]), alpha_lo=float(best.x[0] * best.x[1]),
                         parameters=best.x)
    for k, v in out.items():
        print(f"{k}: NLL = {v['NLL']:.2f}, AIC = {v['AIC']:.1f}, BIC = {v['BIC']:.1f}, 1/kappa = {1 / v['exit_rate_I']:.1f} d")
    save_json(out, 'benchmark_nb_results.json')


if __name__ == '__main__':
    main()
