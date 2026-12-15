"""
Calibration to the 7-day-average daily cases (main analysis) with a Gaussian
likelihood whose errors follow an AR(1) process, so that the autocorrelation induced by
smoothing is accounted for.

Residuals e_t = c_t - m_t on the fitted days, split into contiguous segments
(days 83-89 are excluded: the 7-day average spreads the 23 August backlog).
Exact AR(1) log-likelihood with the innovation variance profiled out:
    NLL = n/2 [log(2 pi s2) + 1] - 1/2 sum_seg log(1 - phi^2),
    s2  = [sum_seg (1-phi^2) e_1^2 + sum_t (e_t - phi e_{t-1})^2] / n.
Fitted: alpha_hi, f = alpha_lo/alpha_hi (decline enforced), k_sw, t_sw, kappa, I0, phi
(+ profiled variance: 8 estimated quantities for AIC/BIC).
Severity (pi_1, pi_2, mu_2) rescaled jointly by zeta so that the model matches the observed
2,853 deaths, iterated to a fixed point with re-fitting.

Usage:  python calibrate_ar1.py            -> main analysis  (results/uganda_fit_results.json)
        python calibrate_ar1.py redistrib  -> sensitivity: 7-day average recomputed after the
                                              backlog is redistributed over 1 June-19 August
                                              (results/uganda_fit_redistrib.json)
"""
import sys
import numpy as np
from scipy.optimize import differential_evolution, minimize

from model import BASELINE, R0, simulate
from uganda import (days, cases, deaths_net, fit_mask, SCALE, reported_cases, initial_state,
                    save_json, raw_cases, raw_redistributed)

MODE = sys.argv[1] if len(sys.argv) > 1 else 'main'
if MODE == 'redistrib':
    y, BACKLOG = raw_redistributed()
    # 7-day trailing average as in OWID; the first 6 days use the archived smoothed values
    sm = np.convolve(y, np.ones(7) / 7, mode='full')[:len(y)]
    OBS = np.where(np.arange(len(y)) >= 6, sm, cases)
    MASK = np.ones(len(y), bool)          # artefact removed by redistribution
    OUT = 'uganda_fit_redistrib.json'
else:
    OBS, BACKLOG, MASK = cases.copy(), None, fit_mask.copy()
    OUT = 'uganda_fit_results.json'

idx = np.where(MASK)[0]
SEGMENTS = np.split(idx, np.where(np.diff(idx) > 1)[0] + 1)

BOUNDS = [(0.05, 3.0),    # alpha_hi
          (0.01, 1.0),    # f = alpha_lo / alpha_hi
          (0.02, 1.0),    # k_sw
          (1, 140),       # t_sw
          (0.02, 1.0),    # kappa
          (0.001, 0.5),   # I0 (model units)
          (-0.9, 0.999)]  # phi (AR(1) coefficient)
NAMES = ['alpha_hi', 'ratio_lo_hi', 'k_sw', 't_sw', 'kappa', 'I0', 'phi']
N_EST = 8                 # 7 + profiled innovation variance


def params(x, severity):
    p = dict(BASELINE)
    p.update(alpha_hi=x[0], alpha_lo=x[0] * x[1], k_sw=x[2], t_sw=x[3], kappa=x[4])
    p['pi_1'], p['pi_2'], p['mu_2'] = severity
    return p


def ar1_nll(e_full, phi):
    q, n, logdet = 0.0, 0, 0.0
    for seg in SEGMENTS:
        e = e_full[seg]
        q += (1 - phi ** 2) * e[0] ** 2 + np.sum((e[1:] - phi * e[:-1]) ** 2)
        n += len(e)
        logdet += np.log(1 - phi ** 2)
    s2 = q / n
    return 0.5 * n * (np.log(2 * np.pi * s2) + 1) - 0.5 * logdet


def model_cases(x, severity):
    p = params(x, severity)
    return reported_cases(p, simulate(p, days, initial_state(x[5])))


def nll(x, severity):
    m = model_cases(x, severity)
    if not np.all(np.isfinite(m)):
        return 1e12
    return ar1_nll(OBS - m, x[6])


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
        res = fit(severity, x0); x0 = res.x
        p = params(res.x, severity)
        sol = simulate(p, days, initial_state(res.x[5]))
        zeta = deaths_net[-1] / (sol[-1, 6] * SCALE)
        history.append(dict(iteration=it, nll=float(res.fun), zeta=float(zeta), R0_start=R0(p, res.x[0])))
        print(f"[{MODE}] pass {it}: NLL = {res.fun:.3f}, zeta = {zeta:.5f}, R0 = {R0(p, res.x[0]):.4f}", flush=True)
        severity = severity * zeta
        if abs(zeta - 1) < 1e-3:
            break
    res = fit(severity, x0)
    x = res.x
    p = params(x, severity)
    sol = simulate(p, days, initial_state(x[5]))
    m = reported_cases(p, sol)
    n = int(MASK.sum())
    rmse = float(np.sqrt(np.mean((m[fit_mask] - cases[fit_mask]) ** 2)))
    out = dict(mode=MODE, likelihood='Gaussian AR(1), 7-day average', alpha_hi=x[0], alpha_lo=x[0] * x[1],
               ratio_lo_hi=x[1], k_sw=x[2], t_sw=x[3], kappa=x[4], I0=x[5], phi=x[6], nll=float(res.fun),
               n_obs=n, n_estimated=N_EST, AIC=2 * res.fun + 2 * N_EST, BIC=2 * res.fun + N_EST * np.log(n),
               pi_1=severity[0], pi_2=severity[1], mu_2=severity[2],
               severity_factor_total=severity[0] / BASELINE['pi_1'],
               R0_start=R0(p, x[0]), R0_end=R0(p, x[0] * x[1]), rmse_cases=rmse,
               deaths_model=float(sol[-1, 6] * SCALE), deaths_obs=float(deaths_net[-1]),
               total_cases_raw_obs=float(raw_cases.sum()),
               total_cases_raw_obs_excl_backlog_days=float(raw_cases[np.r_[0:80, 84:len(raw_cases)]].sum()),
               total_cases_model_all_days=float(m.sum()),
               total_cases_model_excl_backlog_days=float(m[np.r_[0:80, 84:len(m)]].sum()),
               backlog_redistributed=BACKLOG, iterations=history)
    save_json(out, OUT)
    for k in ['alpha_hi', 'alpha_lo', 'k_sw', 't_sw', 'kappa', 'I0', 'phi', 'nll', 'AIC', 'R0_start', 'R0_end',
              'rmse_cases', 'total_cases_raw_obs', 'total_cases_model_all_days',
              'total_cases_raw_obs_excl_backlog_days', 'total_cases_model_excl_backlog_days']:
        print(k, out[k])


if __name__ == '__main__':
    main()
