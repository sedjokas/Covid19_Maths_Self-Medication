"""
Optimal control and cost-effectiveness (Section 5.2-5.3, Theorem 5.1,
Appendix C, Table 6, Figure 10).

Controls: u1 = community surveillance of home-care patients
          (eta_M -> eta_M (1 - u1), theta_2 -> theta_2 + tau u1),
          u2 = awareness and access campaign (gamma -> gamma + u2).
Objective: J = int_0^T (A_I I + A_H H + A_M M + B1/2 u1^2 + B2/2 u2^2) dt.

The Hamiltonian, adjoint system and optimal-control characterization are
derived symbolically with sympy, and the optimality system is solved by the
forward-backward sweep method (RK4, h = 0.1 day).

Output: results/optimal_control_results.json, figures/fig_optimal_control.png
"""
import numpy as np
import sympy as sp
from scipy.integrate import odeint
from scipy.interpolate import interp1d

from model import alpha_t
from uganda import SCALE, fitted_parameters, save_json, FIGURES, style

WEIGHTS = dict(tau=0.1, A_I=1.0, A_H=1.0, A_M=1.0, B_1=0.1, B_2=0.1)
U_MAX = (0.9, 0.5)
T = 153.0
NAMES = ['Lambda', 'beta', 'theta_1', 'theta_2', 'pi_1', 'pi_2', 'phi_1', 'phi_2', 'mu_1', 'mu_2',
         'epsilon_1', 'epsilon_2', 'eta_M', 'xi_H', 'gamma', 'kappa']

# ---------------- symbolic optimality system ----------------
X = sp.symbols('S E I H M R', positive=True)
S, E, I, H, M, R = X
u1, u2, al = sp.symbols('u1 u2 alpha')
P = sp.symbols(' '.join(NAMES) + ' tau A_I A_H A_M B_1 B_2')
(Lam, be, th1, th2, pi1, pi2, ph1, ph2, mu1, mu2, e1, e2, eta, xi, ga, ka,
 tau, AI, AH, AM, B1, B2) = P
N = S + E + I + H + M + R
lam = al * (I + eta * (1 - u1) * M + xi * H) / N
w1 = mu1 + e1 + ph1 + pi1 + th1
w2 = mu1 + e2 + ph2 + pi2 + th2 + tau * u1
f = [Lam - mu1 * S - lam * S + e1 * H + e2 * M,
     lam * S - (mu1 + be) * E,
     be * E - (mu1 + mu2 + ka) * I,
     ka * (ga + u2) * I + (th2 + tau * u1) * M - w1 * H,
     ka * (1 - ga - u2) * I + th1 * H - w2 * M,
     ph1 * H + ph2 * M - mu1 * R]
LAM = sp.symbols('l1:7')
Ham = AI * I + AH * H + AM * M + B1 * u1 ** 2 / 2 + B2 * u2 ** 2 / 2 + sum(l * fi for l, fi in zip(LAM, f))
adjoint = [-sp.diff(Ham, x) for x in X]
u1_star = sp.solve(sp.diff(Ham, u1), u1)[0]
u2_star = sp.solve(sp.diff(Ham, u2), u2)[0]
args = (X, LAM, u1, u2, al, P)
F_state = sp.lambdify(args, f, 'numpy')
F_adj = sp.lambdify(args, adjoint, 'numpy')
F_u1 = sp.lambdify(args, u1_star, 'numpy')
F_u2 = sp.lambdify(args, u2_star, 'numpy')


def sweep(p, y0, mode, n=1531, max_iter=400, tol=1e-6):
    """Forward-backward sweep. mode = (use u1, use u2)."""
    t = np.linspace(0, T, n); h = t[1] - t[0]
    pv = [p[k] for k in NAMES] + [WEIGHTS[k] for k in ['tau', 'A_I', 'A_H', 'A_M', 'B_1', 'B_2']]
    a_t, a_h = alpha_t(p, t), alpha_t(p, t + h / 2)
    u = np.zeros((n, 2)); x = np.zeros((n, 6)); lm = np.zeros((n, 6))
    fs = lambda xx, ll, uu, a: np.array(F_state(xx, ll, uu[0], uu[1], a, pv), float)
    fa = lambda xx, ll, uu, a: np.array(F_adj(xx, ll, uu[0], uu[1], a, pv), float)
    for it in range(max_iter):
        u_old, x_old = u.copy(), x.copy()
        x[0] = y0[:6]
        for i in range(n - 1):
            um = (u[i] + u[i + 1]) / 2
            k1 = fs(x[i], lm[i], u[i], a_t[i]); k2 = fs(x[i] + h / 2 * k1, lm[i], um, a_h[i])
            k3 = fs(x[i] + h / 2 * k2, lm[i], um, a_h[i]); k4 = fs(x[i] + h * k3, lm[i], u[i + 1], a_t[i + 1])
            x[i + 1] = x[i] + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        lm[-1] = 0.0
        for i in range(n - 1, 0, -1):
            xm = (x[i] + x[i - 1]) / 2; um = (u[i] + u[i - 1]) / 2
            k1 = fa(x[i], lm[i], u[i], a_t[i]); k2 = fa(xm, lm[i] - h / 2 * k1, um, a_h[i - 1])
            k3 = fa(xm, lm[i] - h / 2 * k2, um, a_h[i - 1]); k4 = fa(x[i - 1], lm[i] - h * k3, u[i - 1], a_t[i - 1])
            lm[i - 1] = lm[i] - h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        c1 = np.array([F_u1(x[i], lm[i], 0, 0, a_t[i], pv) for i in range(n)], float)
        c2 = np.array([F_u2(x[i], lm[i], 0, 0, a_t[i], pv) for i in range(n)], float)
        new = np.column_stack([np.clip(c1, 0, U_MAX[0]) * mode[0], np.clip(c2, 0, U_MAX[1]) * mode[1]])
        u = 0.5 * (new + u_old)
        err = max(np.abs(u - u_old).sum() / max(np.abs(u).sum(), 1e-12),
                  np.abs(x - x_old).sum() / np.abs(x).sum())
        if it > 3 and err < tol:
            break
    return t, u, it + 1


def outcomes(p, y0, t, u):
    """Re-simulate with the controls, tracking deaths and cumulative infections."""
    fu = interp1d(t, u, axis=0, fill_value='extrapolate')
    tau = WEIGHTS['tau']

    def r(y, tt):
        S, E, I, H, M, R_, D, C = y
        uu = fu(tt); n = S + E + I + H + M + R_
        la = alpha_t(p, tt) * (I + p['eta_M'] * (1 - uu[0]) * M + p['xi_H'] * H) / n
        g = p['gamma'] + uu[1]; t2 = p['theta_2'] + tau * uu[0]
        w1 = p['mu_1'] + p['epsilon_1'] + p['phi_1'] + p['pi_1'] + p['theta_1']
        w2 = p['mu_1'] + p['epsilon_2'] + p['phi_2'] + p['pi_2'] + t2
        return [p['Lambda'] - p['mu_1'] * S - la * S + p['epsilon_1'] * H + p['epsilon_2'] * M,
                la * S - (p['mu_1'] + p['beta']) * E, p['beta'] * E - (p['mu_1'] + p['mu_2'] + p['kappa']) * I,
                p['kappa'] * g * I + t2 * M - w1 * H, p['kappa'] * (1 - g) * I + p['theta_1'] * H - w2 * M,
                p['phi_1'] * H + p['phi_2'] * M - p['mu_1'] * R_, p['pi_1'] * H + p['pi_2'] * M + p['mu_2'] * I,
                la * S]
    s = odeint(r, list(y0[:6]) + [0, 0], t, rtol=1e-9, atol=1e-12, hmax=0.5)
    cost = np.trapezoid(0.5 * WEIGHTS['B_1'] * u[:, 0] ** 2 + 0.5 * WEIGHTS['B_2'] * u[:, 1] ** 2, t)
    J = np.trapezoid(WEIGHTS['A_I'] * s[:, 2] + WEIGHTS['A_H'] * s[:, 3] + WEIGHTS['A_M'] * s[:, 4], t) + cost
    return s, dict(infections=s[-1, 7] * SCALE, deaths=s[-1, 6] * SCALE, peak_M=s[:, 4].max() * SCALE,
                   peak_H=s[:, 3].max() * SCALE, cost=cost, J=J)


def main():
    p, y0, _ = fitted_parameters()
    t = np.linspace(0, T, 1531)
    base_s, base = outcomes(p, y0, t, np.zeros((len(t), 2)))
    res = {'none': base}
    runs = {}
    for key, mode in [('A', (1, 0)), ('B', (0, 1)), ('C', (1, 1))]:
        tt, u, iters = sweep(p, y0, mode)
        s, o = outcomes(p, y0, tt, u)
        o.update(iterations=iters, infections_averted=base['infections'] - o['infections'],
                 deaths_averted=base['deaths'] - o['deaths'])
        o['ACER_per_million'] = o['cost'] / o['infections_averted'] * 1e6
        for j, name in enumerate(['u1', 'u2']):
            on = np.where(u[:, j] > 0.05)[0]
            o[f'{name}_below_5pct_after_day'] = float(tt[on.max()]) if len(on) else None
            o[f'{name}_at_max_until_day'] = float(tt[np.where(u[:, j] >= U_MAX[j] - 1e-3)[0].max()]) \
                if (u[:, j] >= U_MAX[j] - 1e-3).any() else None
        res[key] = o; runs[key] = (u, s)
    # incremental cost-effectiveness after removing dominated strategies
    order = sorted(['A', 'B', 'C'], key=lambda k: res[k]['infections_averted'])
    frontier = []
    for k in order:
        while frontier and res[frontier[-1]]['cost'] >= res[k]['cost']:
            frontier.pop()
        frontier.append(k)
    prev = None
    for k in frontier:
        res[k]['ICER_per_million'] = res[k]['ACER_per_million'] if prev is None else \
            (res[k]['cost'] - res[prev]['cost']) / (res[k]['infections_averted'] - res[prev]['infections_averted']) * 1e6
        prev = k
    res['cost_effectiveness_frontier'] = frontier
    res['weights'] = dict(WEIGHTS, u1_max=U_MAX[0], u2_max=U_MAX[1], T=T)
    save_json(res, 'optimal_control_results.json')
    for k in ['none', 'A', 'B', 'C']:
        print(k, {kk: (round(v, 4) if isinstance(v, float) else v) for kk, v in res[k].items()})
    print('frontier', frontier)

    plt = style()
    lab = {'A': 'Strategy A: surveillance only', 'B': 'Strategy B: awareness only', 'C': 'Strategy C: combined'}
    col = {'A': '#1f77b4', 'B': '#ff7f0e', 'C': '#2ca02c'}
    fig, ax = plt.subplots(1, 3, figsize=(12, 3.4))
    for k, (u, s) in runs.items():
        if u[:, 0].max() > 0:
            ax[0].plot(t, u[:, 0], color=col[k], label=lab[k])
        if u[:, 1].max() > 0:
            ax[0].plot(t, u[:, 1], '--', color=col[k], label=lab[k] if k == 'B' else None)
        ax[1].plot(t, (s[:, 2] + s[:, 3] + s[:, 4]) * SCALE / 1e3, color=col[k], label=lab[k].split(':')[0])
        ax[2].plot(t, s[:, 6] * SCALE, color=col[k], label=lab[k].split(':')[0])
    ax[1].plot(t, (base_s[:, 2] + base_s[:, 3] + base_s[:, 4]) * SCALE / 1e3, 'k', label='No control')
    ax[2].plot(t, base_s[:, 6] * SCALE, 'k', label='No control')
    ax[0].set_title('(a) Optimal controls ($u_1$ solid, $u_2$ dashed)'); ax[0].set_ylabel('Control level')
    ax[1].set_title('(b) Active infections $I+H+M$'); ax[1].set_ylabel('Thousands of people')
    ax[2].set_title('(c) Cumulative deaths'); ax[2].set_ylabel('Deaths')
    for a in ax:
        a.set_xlabel('Days since 1 June 2021'); a.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(FIGURES / 'fig_optimal_control.png'); plt.close(fig)


if __name__ == '__main__':
    main()
