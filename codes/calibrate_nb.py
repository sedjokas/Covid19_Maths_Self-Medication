"""
Sensitivity analysis: calibration to RAW daily reported cases with a
negative-binomial likelihood.

Observation model : C_t ~ NegBin(mean m_t = rho * beta * E(t) * SCALE, size r)
Fitted quantities : alpha_hi, f = alpha_lo/alpha_hi in [0.01, 1], k_sw, t_sw, kappa, I0, log r   (7)
                    (the ratio parametrisation enforces a DECLINE of the contact rate)
Missing data      : 20-23 August 2021 (days 80-83): three days without reports
                    followed by a bulk report of 21,324 cases (backlog of unknown dates).
Severity          : (pi_1, pi_2, mu_2) rescaled jointly by zeta so that the model's
                    death flow matches the observed 2,853 deaths, iterated to a fixed
                    point with re-fitting, as in calibrate_ar1.py.

Usage:  python calibrate_nb.py            -> main analysis, writes results/daily_nb/uganda_fit_daily_main.json
        python calibrate_nb.py redistrib  -> sensitivity: backlog redistributed proportionally
                                             over 1 June-19 August; writes results/daily_nb/uganda_fit_daily_redistrib.json
"""
import sys
import numpy as np
from scipy.optimize import differential_evolution, minimize
from scipy.special import gammaln

from model import BASELINE, R0, simulate
from uganda import (days, cases, deaths_net, fit_mask, SCALE, reported_cases, initial_state,
                    save_json, RESULTS, raw_cases, raw_mask, raw_redistributed)

MODE = sys.argv[1] if len(sys.argv) > 1 else 'main'
if MODE == 'redistrib':
    OBS, BACKLOG = raw_redistributed()
    MASK = raw_mask.copy(); MASK[83] = True        # 23 Aug keeps its typical value; 20-22 Aug stay missing
    MASK[80:83] = False
    OUT = 'daily_nb/uganda_fit_daily_redistrib.json'
else:
    OBS, BACKLOG = raw_cases.copy(), None
    MASK = raw_mask
    OUT = 'daily_nb/uganda_fit_daily_main.json'

BOUNDS = [(0.05, 3.0),    # alpha_hi
          (0.01, 1.0),    # f = alpha_lo / alpha_hi
          (0.02, 1.0),    # k_sw
          (1, 140),       # t_sw
          (0.02, 1.0),    # kappa
          (0.001, 0.5),   # I0 (model units)
          (np.log(0.1), np.log(500.0))]   # log NB size r
NAMES = ['alpha_hi', 'ratio_lo_hi', 'k_sw', 't_sw', 'kappa', 'I0', 'log_r']


def params(x, severity):
    p = dict(BASELINE)
    p.update(alpha_hi=x[0], alpha_lo=x[0] * x[1], k_sw=x[2], t_sw=x[3], kappa=x[4])
    p['pi_1'], p['pi_2'], p['mu_2'] = severity
    return p


def nb_nll(y, m, r):
    m = np.maximum(m, 1e-9)
    return -np.sum(gammaln(y + r) - gammaln(r) - gammaln(y + 1)
                   + r * np.log(r / (r + m)) + y * np.log(m / (r + m)))


def nll(x, severity):
    p = params(x, severity)
    sol = simulate(p, days, initial_state(x[5]))
    m = reported_cases(p, sol)
    if not np.all(np.isfinite(m)):
        return 1e12
    return nb_nll(OBS[MASK], m[MASK], np.exp(x[6]))


def fit(severity, x0=None):
    res = differential_evolution(nll, BOUNDS, args=(severity,), seed=42, maxiter=300, popsize=20,
                                 tol=1e-10, polish=False, workers=8, updating='deferred', x0=x0)
    loc = minimize(nll, res.x, args=(severity,), method='Nelder-Mead', bounds=BOUNDS,
                   options=dict(maxiter=20000, maxfev=20000, xatol=1e-8, fatol=1e-9, adaptive=True))
    return loc if loc.fun < res.fun else res


def main():
    severity = np.array([BASELINE['pi_1'], BASELINE['pi_2'], BASELINE['mu_2']])
    history, x0 = [], None
    for it in range(10):
        res = fit(severity, x0)
        x0 = res.x
        p = params(res.x, severity)
        sol = simulate(p, days, initial_state(res.x[5]))
        zeta = deaths_net[-1] / (sol[-1, 6] * SCALE)
        history.append(dict(iteration=it, nll=float(res.fun), zeta=float(zeta), R0_start=R0(p, res.x[0])))
        print(f"[{MODE}] pass {it}: NLL = {res.fun:.3f}, zeta = {zeta:.5f}, R0 = {R0(p, res.x[0]):.4f}", flush=True)
        severity = severity * zeta
        if abs(zeta - 1) < 1e-3:
            break
    # final fit at the converged severity
    res = fit(severity, x0)
    x = res.x
    p = params(x, severity)
    sol = simulate(p, days, initial_state(x[5]))
    m = reported_cases(p, sol)
    n = int(MASK.sum())
    out = dict(mode=MODE, alpha_hi=x[0], alpha_lo=x[0] * x[1], ratio_lo_hi=x[1], k_sw=x[2], t_sw=x[3], kappa=x[4], I0=x[5],
               nb_size=float(np.exp(x[6])), nll=float(res.fun), n_obs=n, n_fitted=7,
               AIC=2 * res.fun + 2 * 7, BIC=2 * res.fun + 7 * np.log(n),
               pi_1=severity[0], pi_2=severity[1], mu_2=severity[2],
               severity_factor_total=severity[0] / BASELINE['pi_1'],
               R0_start=R0(p, x[0]), R0_end=R0(p, x[0] * x[1]),
               rmse_cases=float(np.sqrt(np.mean((m[fit_mask] - cases[fit_mask]) ** 2))),   # vs 7-day average, descriptive
               deaths_model=float(sol[-1, 6] * SCALE), deaths_obs=float(deaths_net[-1]),
               total_cases_obs_all=float(raw_cases.sum()),
               total_cases_obs_used=float(OBS[MASK].sum()),
               total_cases_model_used=float(m[MASK].sum()),
               total_cases_model_all=float(m.sum()),
               backlog_redistributed=BACKLOG, iterations=history)
    save_json(out, OUT)
    for k in ['alpha_hi', 'alpha_lo', 'k_sw', 't_sw', 'kappa', 'I0', 'nb_size', 'nll', 'AIC', 'R0_start',
              'R0_end', 'rmse_cases', 'total_cases_obs_used', 'total_cases_model_used', 'total_cases_model_all']:
        print(k, out[k])


if __name__ == '__main__':
    main()
