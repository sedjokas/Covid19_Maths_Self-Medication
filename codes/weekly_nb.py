"""
Sensitivity analysis: negative-binomial fit to WEEKLY raw case counts.

Weekly sums of the raw daily series (week 11 = days 77-83, which contains the
20-23 August reporting artefact, is excluded). Severity rates are fixed at the
values of the daily negative-binomial fit (calibrate_nb.py). Differential
evolution is run from three seeds to assess identifiability.

Requires: results/daily_nb/uganda_fit_daily_main.json (python calibrate_nb.py)
Output:   results/daily_nb/weekly_nb.json
"""
import json

import numpy as np
from scipy.optimize import differential_evolution

import calibrate_nb as C
from model import R0, simulate
from uganda import RESULTS, days, initial_state, reported_cases, raw_cases, save_json

f = json.load(open(RESULTS / 'daily_nb' / 'uganda_fit_daily_main.json'))
sev = np.array([f['pi_1'], f['pi_2'], f['mu_2']])
wk = np.arange(len(days)) // 7                     # week index 0..21 (week 21 = days 147-152, 6 days)
W = wk.max() + 1
obs_w = np.bincount(wk, weights=raw_cases, minlength=W)
keep = np.ones(W, bool)
keep[11] = False                                   # week 11 = days 77-83 (20-23 August artefact)


def nll(x):
    p = C.params(x, sev)
    m = reported_cases(p, simulate(p, days, initial_state(x[5])))
    mw = np.bincount(wk, weights=m, minlength=W)
    return C.nb_nll(obs_w[keep], mw[keep], np.exp(x[6]))


def main():
    runs = []
    for seed in (1, 2, 3):
        r = differential_evolution(nll, C.BOUNDS, seed=seed, maxiter=200, popsize=20, tol=1e-9,
                                   workers=8, updating='deferred')
        x = r.x
        p = C.params(x, sev)
        run = dict(seed=seed, nll=float(r.fun), alpha_hi=x[0], ratio=x[1], k_sw=x[2], t_sw=x[3],
                   kappa=x[4], I0=x[5], nb_size=float(np.exp(x[6])),
                   R0=R0(p, x[0]), Reff=R0(p, x[0] * x[1]))
        print(run, flush=True)
        runs.append(run)
    save_json(dict(note='Weekly negative-binomial fit (week 11 excluded), 3 seeds, '
                        'severity fixed at the daily negative-binomial values', runs=runs),
              'daily_nb/weekly_nb.json')


if __name__ == '__main__':
    main()
