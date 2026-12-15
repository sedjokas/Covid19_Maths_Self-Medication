"""Parameter set 31 of sim_global.py: LSODA fails in deep troughs (I ~ 1e-19);
re-integrate the six trajectories with Radau (rtol 1e-9, atol 1e-16)."""
import numpy as np, sim_global as sg
from scipy.integrate import solve_ivp
k = 31
sg.rng = np.random.default_rng(1000 + k)
p = sg.par(); K, L, w1, w2, h, m, G = sg.derived(p)
R0 = sg.rng.uniform(1.1, 4); a = R0 * K * L / (p['beta'] * G); xs = sg.Xstar(p, R0)
print('R0 %.3f mu1 %.3e' % (R0, p['mu1'])); print('X*', xs)
Tend = 300 / p['mu1']
for j in range(6):
    x0 = sg.rng.dirichlet(np.ones(6)) * 1000 * sg.rng.uniform(0.3, 1.0)
    x0[1] += 1e-3 * (j == 0); x0[2] = max(x0[2], 1e-6)
    for meth, tol in [('Radau', (1e-9, 1e-16))]:
        sol = solve_ivp(sg.rhs, (0, Tend), x0, args=(p, a), method=meth, rtol=tol[0], atol=tol[1])
        err = np.max(np.abs(sol.y[:, -1] - xs) / np.maximum(xs, 1e-12))
        print(j, meth, sol.status, 'min I %.2e' % sol.y[2].min(), 'final', np.round(sol.y[:, -1], 6), 'rel err %.2e' % err)
