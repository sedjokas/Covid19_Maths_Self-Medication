"""
Numerical evidence (Conjecture on the full model) for global stability
of the endemic equilibrium of the FULL model (mu_2, pi_i, eps_i > 0).
For random admissible parameter sets with R0 in (1.1, 4), integrate from 6
initial conditions spread over Omega (E+I>0) and compare the final state with
the closed-form X* of the manuscript. Independent of the model code in ../codes.
Output: sim_global_results.json
"""
import json
import numpy as np
from scipy.integrate import solve_ivp

rng = np.random.default_rng(7)

def par():
    p = dict(beta=rng.uniform(0.1, 0.5), gamma=rng.uniform(0.05, 0.9), kappa=rng.uniform(0.05, 1),
             th1=rng.uniform(0, 0.6), th2=rng.uniform(0, 0.2), pi1=rng.uniform(0, 0.05), pi2=rng.uniform(0, 0.02),
             ph1=rng.uniform(0.02, 0.3), ph2=rng.uniform(0.02, 0.2), mu1=10 ** rng.uniform(np.log10(5e-4), -2),
             mu2=rng.uniform(0, 0.01), e1=rng.uniform(0, 0.05), e2=rng.uniform(0, 0.05),
             eta=rng.uniform(0, 1), xi=rng.uniform(0, 1))
    p['Lam'] = p['mu1'] * 1000.0          # N0 = 1000
    return p

def derived(p):
    K = p['mu1'] + p['beta']; L = p['mu1'] + p['mu2'] + p['kappa']
    w1 = p['mu1'] + p['e1'] + p['ph1'] + p['pi1'] + p['th1']; w2 = p['mu1'] + p['e2'] + p['ph2'] + p['pi2'] + p['th2']
    Q = w1 * w2 - p['th1'] * p['th2']
    h = p['kappa'] * (p['gamma'] * w2 + (1 - p['gamma']) * p['th2']) / Q
    m = p['kappa'] * (p['gamma'] * p['th1'] + (1 - p['gamma']) * w1) / Q
    G = 1 + p['xi'] * h + p['eta'] * m
    return K, L, w1, w2, h, m, G

def Xstar(p, R0):
    K, L, w1, w2, h, m, G = derived(p)
    r = (p['ph1'] * h + p['ph2'] * m) / p['mu1']; Sw = L / p['beta'] + 1 + h + m + r
    I = (p['Lam'] / p['mu1']) / (Sw / (R0 - 1) + (K * L / p['beta'] - p['e1'] * h - p['e2'] * m) / p['mu1'])
    return np.array([Sw * I / (R0 - 1), L / p['beta'] * I, I, h * I, m * I, r * I])

def rhs(t, x, p, a):
    S, E, I, H, M, R = x; N = x.sum(); K, L, w1, w2, *_ = derived(p)
    lam = a * (I + p['eta'] * M + p['xi'] * H) / N
    return [p['Lam'] - p['mu1'] * S - lam * S + p['e1'] * H + p['e2'] * M, lam * S - K * E, p['beta'] * E - L * I,
            p['kappa'] * p['gamma'] * I + p['th2'] * M - w1 * H, p['kappa'] * (1 - p['gamma']) * I + p['th1'] * H - w2 * M,
            p['ph1'] * H + p['ph2'] * M - p['mu1'] * R]

def one(k):
    global rng
    rng = np.random.default_rng(1000 + k)
    p = par(); K, L, w1, w2, h, m, G = derived(p)
    R0 = rng.uniform(1.1, 4); a = R0 * K * L / (p['beta'] * G)
    xs = Xstar(p, R0)
    Tend = 300 / p['mu1']
    errs = []
    for j in range(6):
        x0 = rng.dirichlet(np.ones(6)) * 1000 * rng.uniform(0.3, 1.0)
        x0[1] += 1e-3 * (j == 0); x0[2] = max(x0[2], 1e-6)
        sol = solve_ivp(rhs, (0, Tend), x0, args=(p, a), method='LSODA', rtol=1e-8, atol=1e-12)
        errs.append(float(np.max(np.abs(sol.y[:, -1] - xs) / np.maximum(xs, 1e-12))))
    print(k, f"R0={R0:.2f} mu1={p['mu1']:.2e} max rel err {max(errs):.2e}", flush=True)
    return dict(R0=R0, mu1=p['mu1'], max_rel_err=max(errs), success=bool(max(errs) < 1e-3))

if __name__ == '__main__':
    from multiprocessing import Pool
    with Pool(8) as pool:
        results = pool.map(one, range(100))
    worst = max(r['max_rel_err'] for r in results)
    n_ok = sum(r['success'] for r in results)
    print(f"\n{n_ok}/{len(results)} parameter sets: all 6 trajectories within 0.1% of X* (worst {worst:.2e})")
    json.dump(dict(n_sets=len(results), n_converged=n_ok, worst_rel_err=worst, runs=results),
              open('sim_global_results.json', 'w'), indent=1)
