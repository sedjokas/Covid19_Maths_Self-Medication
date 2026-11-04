"""
Uganda Delta-wave calibration (Section 4.2).

Six quantities (alpha_hi, alpha_lo, k_sw, t_sw, kappa, I0) are fitted to daily
reported cases by differential evolution. The severity parameters
(pi_1, pi_2, mu_2) are then rescaled jointly by the factor zeta of Eq. (10) so
that the model's own death flow reproduces the observed 2,853 deaths; the
transmission parameters are re-fitted after each rescaling, and the two steps
are iterated to a fixed point.

Output: results/uganda_fit_results.json
"""
import numpy as np
from scipy.optimize import differential_evolution

from model import BASELINE, R0, simulate
from uganda import (days, cases, deaths_net, fit_mask, SCALE, reported_cases,
                    initial_state, save_json, FIT_FILE)

BOUNDS = [(0.05, 3.0),    # alpha_hi
          (0.005, 0.5),   # alpha_lo
          (0.02, 1.0),    # k_sw
          (1, 140),       # t_sw
          (0.02, 1.0),    # kappa
          (0.001, 0.5)]   # I0


def params(x, severity):
    p = dict(BASELINE)
    p.update(alpha_hi=x[0], alpha_lo=x[1], k_sw=x[2], t_sw=x[3], kappa=x[4])
    p['pi_1'], p['pi_2'], p['mu_2'] = severity
    return p


def rmse(x, severity):
    p = params(x, severity)
    sol = simulate(p, days, initial_state(x[5]))
    c = reported_cases(p, sol)
    return np.sqrt(np.mean((c[fit_mask] - cases[fit_mask]) ** 2))


def main():
    severity = np.array([BASELINE['pi_1'], BASELINE['pi_2'], BASELINE['mu_2']])
    history = []
    for it in range(10):
        res = differential_evolution(rmse, BOUNDS, args=(severity,), seed=42, maxiter=200,
                                     popsize=15, tol=1e-9, polish=True, workers=2,
                                     updating='deferred')
        p = params(res.x, severity)
        sol = simulate(p, days, initial_state(res.x[5]))
        zeta = deaths_net[-1] / (sol[-1, 6] * SCALE)
        history.append(dict(iteration=it, rmse=res.fun, zeta=zeta, R0_start=R0(p, res.x[0])))
        print(f"iteration {it}: RMSE = {res.fun:.3f} cases/day, zeta = {zeta:.5f}, R0 = {R0(p, res.x[0]):.4f}")
        severity = severity * zeta
        if abs(zeta - 1) < 1e-3:
            break

    x = res.x
    p = params(x, severity)
    out = dict(alpha_hi=x[0], alpha_lo=x[1], k_sw=x[2], t_sw=x[3], kappa=x[4], I0=x[5],
               pi_1=severity[0], pi_2=severity[1], mu_2=severity[2],
               severity_factor_total=severity[0] / BASELINE['pi_1'],
               rmse_cases=res.fun, R0_start=R0(p, x[0]), R0_end=R0(p, x[1]),
               iterations=history)
    save_json(out, FIT_FILE.name)
    print(f"alpha_hi = {x[0]:.4f}, alpha_lo = {x[1]:.4f}, t_sw = {x[3]:.2f}, kappa = {x[4]:.4f}")
    print(f"pi_1 = {severity[0]:.3e}, pi_2 = {severity[1]:.3e}, mu_2 = {severity[2]:.3e}")
    print(f"R0 (start) = {out['R0_start']:.3f}, R_eff (end) = {out['R0_end']:.3f}, RMSE = {res.fun:.2f}")


if __name__ == '__main__':
    main()
