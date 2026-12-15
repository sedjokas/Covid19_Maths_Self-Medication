"""
Profile-likelihood 95% confidence intervals (Gaussian AR(1) likelihood) for the fitted
quantities, R0 and R_eff, conditional on the converged severity rates.
For each grid value of the profiled quantity, the other quantities (incl. the AR(1) coefficient)
are re-optimised (Nelder-Mead from the MLE). CI = {theta : profile NLL <= NLL_min + 1.92}.
Practical identifiability: a quantity is flagged if its profile does not rise above the
threshold on one side within the search range.
Output: results/profile_ar1.json
"""
import json
from multiprocessing import Pool
import numpy as np
from scipy.optimize import minimize

from model import R0
import calibrate_ar1 as C
from uganda import RESULTS, save_json

FIT = json.load(open(RESULTS / 'uganda_fit_results.json'))
SEV = np.array([FIT['pi_1'], FIT['pi_2'], FIT['mu_2']])
XHAT = np.array([FIT[k] for k in ['alpha_hi', 'ratio_lo_hi', 'k_sw', 't_sw', 'kappa', 'I0']] + [FIT['phi']])
NLL0 = C.nll(XHAT, SEV)
THR = 1.92


def r0_factor(x):          # R0 = alpha * factor(kappa)
    return R0(C.params(x, SEV), alpha=1.0)


def build(target, value, z):
    """Full parameter vector when `target` is fixed at `value`; z = the free coordinates."""
    if target in range(6):
        x = np.insert(z, target, value)
    elif target == 'R0':                 # alpha_hi = R0 / factor(kappa)
        x = np.insert(z, 0, 0.0); x[0] = value / r0_factor(x)
    elif target == 'Reff':               # alpha_lo = Reff / factor(kappa) -> ratio = alpha_lo / alpha_hi
        x = np.insert(z, 1, 0.0); x[1] = (value / r0_factor(x)) / x[0]
    return x


def free_bounds(target):
    idx = {'R0': 0, 'Reff': 1}.get(target, target)
    return [b for i, b in enumerate(C.BOUNDS) if i != idx], idx


def prof_point(args):
    target, value = args
    bnds, idx = free_bounds(target)
    z0 = np.delete(XHAT, idx)
    f = lambda z: C.nll(build(target, value, z), SEV)
    r = minimize(f, z0, method='Nelder-Mead', bounds=bnds,
                 options=dict(maxiter=6000, maxfev=6000, xatol=1e-7, fatol=1e-7, adaptive=True))
    return float(min(r.fun, f(np.clip(z0, *np.array(bnds).T))))


def grid(target):
    if target == 'R0':
        c = FIT['R0_start']; return np.linspace(0.75 * c, 1.25 * c, 31)
    if target == 'Reff':
        c = FIT['R0_end']; return np.linspace(0.75 * c, 1.25 * c, 31)
    c = XHAT[target]
    if target == 3:      # t_sw in days
        return np.linspace(c - 6, c + 6, 31)
    lo, hi = C.BOUNDS[target]
    return np.clip(np.linspace(0.5 * c, 1.5 * c, 31), lo, hi)


def ci(vals, prof):
    ok = prof <= NLL0 + THR
    inside = vals[ok]
    left_closed = prof[0] > NLL0 + THR
    right_closed = prof[-1] > NLL0 + THR
    def cross(i, j):
        a, b = prof[i] - NLL0 - THR, prof[j] - NLL0 - THR
        return vals[i] + (vals[j] - vals[i]) * a / (a - b) if a != b else vals[i]
    k = np.where(ok)[0]
    lo = cross(k[0] - 1, k[0]) if left_closed and k[0] > 0 else None
    hi = cross(k[-1], k[-1] + 1) if right_closed and k[-1] < len(vals) - 1 else None
    return lo, hi, bool(left_closed and right_closed)


if __name__ == '__main__':
    names = {0: 'alpha_hi', 1: 'ratio_lo_hi', 2: 'k_sw', 3: 't_sw', 4: 'kappa', 5: 'I0', 'R0': 'R0', 'Reff': 'R_eff'}
    jobs = [(t, v) for t in names for v in grid(t)]
    with Pool(8) as pool:
        vals = pool.map(prof_point, jobs)
    out = dict(nll_min=NLL0, threshold=THR, profiles={})
    i = 0
    for t, nm in names.items():
        g = grid(t); pr = np.array(vals[i:i + len(g)]); i += len(g)
        pr = np.minimum(pr, np.inf)
        lo, hi, ident = ci(g, pr)
        mle = {'R0': FIT['R0_start'], 'Reff': FIT['R0_end']}.get(t, XHAT[t] if t in range(6) else None)
        out['profiles'][nm] = dict(mle=mle, ci95=[lo, hi], identifiable_in_range=ident,
                                   min_profile_nll=float(pr.min()), grid=g.tolist(), profile=pr.tolist())
        print(f"{nm:9s} MLE {mle:.4g}  95% CI [{lo if lo is None else round(lo,4)}, {hi if hi is None else round(hi,4)}]"
              f"  closed={ident}  min profile - NLL0 = {pr.min() - NLL0:.3g}", flush=True)
    save_json(out, 'profile_ar1.json')
