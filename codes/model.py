"""
SEIHM-R-D model: right-hand side, basic reproduction number, center-manifold
coefficients, capacity-constrained extension, and exact endemic branches.

Equation and section numbers refer to the manuscript
"Not Everyone Goes to the Hospital: Bifurcation Analysis, Calibration, and
Optimal Control of Community and Hospital Care Pathways for COVID-19 in
Resource-Limited Settings".
"""
import os

import numpy as np
from scipy.integrate import odeint
from scipy.optimize import brentq

# Baseline parameters (per day), see the parameter table of the manuscript.
BASELINE = {
    'Lambda': (0.304/0.00576)/(66.45*365),  # Lambda = mu_1*N0, N0 = 52.78
    'alpha': 0.035,       # contact rate (assumed)
    'beta': 1 / 5.1,      # E -> I, 5.1-day incubation (McAloon et al. 2020; Lauer et al. 2020)
    'gamma': 0.20,        # proportion hospitalized (WHO-China Joint Mission 2020)
    'kappa': 0.100,       # I -> care states (assumed)
    'theta_1': 0.396,     # hospital -> community (assumed)
    'theta_2': 0.0396,    # community -> hospital (assumed)
    'pi_1': 0.0196,       # death rate, hospitalized (assumed; order of magnitude from Verity et al. 2020)
    'pi_2': 0.009,        # death rate, community-managed (assumed)
    'phi_1': 0.15,        # recovery, hospitalized (Alimohamadi et al. 2022)
    'phi_2': 1 / 14,      # recovery, community-managed (Tenforde et al. 2020)
    'mu_1': 1/(66.45*365),  # natural death rate, life expectancy 66.45 y (World Bank 2021)
    'mu_2': 0.0008,       # disease death rate in I (Verity et al. 2020)
    'epsilon_1': 0.001,   # H -> S (assumed)
    'epsilon_2': 0.001,   # M -> S (assumed)
    'eta_M': 0.50,        # relative infectiousness, community-managed (assumed)
    'xi_H': 0.10,         # relative infectiousness, hospitalized (assumed)
}


# Sensitivity analysis (Supplementary Material S2): hospital live-exit rate set to
# phi_1 + theta_1 = 0.106 per day (Ugandan length-of-stay data), a share f = 0.3 of
# live exits returning home before recovery. Enabled with LOS_SENSITIVITY=1;
# results and figures are then written to results_los/ and figures_los/.
LOS_SENSITIVITY = os.environ.get('LOS_SENSITIVITY') == '1'
if LOS_SENSITIVITY:
    _f = 0.3
    BASELINE['theta_1'] = _f * 0.106
    BASELINE['phi_1'] = (1 - _f) * 0.106


def omegas(p):
    """Total exit rates from H and M."""
    w1 = p['mu_1'] + p['epsilon_1'] + p['phi_1'] + p['pi_1'] + p['theta_1']
    w2 = p['mu_1'] + p['epsilon_2'] + p['phi_2'] + p['pi_2'] + p['theta_2']
    return w1, w2


def derived(p):
    """K, L, omega_1, omega_2, script-D, P_H, P_M."""
    K = p['mu_1'] + p['beta']
    L = p['mu_1'] + p['mu_2'] + p['kappa']
    w1, w2 = omegas(p)
    Dcal = w1 * w2 - p['theta_1'] * p['theta_2']
    P_H = p['gamma'] * w2 + (1 - p['gamma']) * p['theta_2']
    P_M = p['gamma'] * p['theta_1'] + (1 - p['gamma']) * w1
    return K, L, w1, w2, Dcal, P_H, P_M


def R0(p, alpha=None):
    """Basic reproduction number, Eq. (3)."""
    a = p['alpha'] if alpha is None else alpha
    K, L, w1, w2, Dcal, P_H, P_M = derived(p)
    return a * p['beta'] * (Dcal + p['kappa'] * p['xi_H'] * P_H
                            + p['kappa'] * p['eta_M'] * P_M) / (K * L * Dcal)


def alpha_for_R0(p, target):
    """Contact rate giving a target R0 (R0 is linear in alpha)."""
    return target / R0(p, alpha=1.0)


def center_manifold(p):
    """
    Critical contact rate alpha_c (Eq. 4), eigenvector components (Eqs. 5-6)
    and Castillo-Chavez--Song coefficients a, b (Eq. 7).
    """
    K, L, w1, w2, Dcal, P_H, P_M = derived(p)
    alpha_c = K * L * Dcal / (p['beta'] * (Dcal + p['kappa'] * p['xi_H'] * P_H
                                           + p['kappa'] * p['eta_M'] * P_M))
    w_E = L / p['beta']
    w_H = p['kappa'] * P_H / Dcal
    w_M = p['kappa'] * P_M / Dcal
    w_R = (p['phi_1'] * w_H + p['phi_2'] * w_M) / p['mu_1']
    v_E = p['beta'] / K
    v_H = alpha_c * v_E * (w2 * p['xi_H'] + p['theta_1'] * p['eta_M']) / Dcal
    v_M = alpha_c * v_E * (p['theta_2'] * p['xi_H'] + w1 * p['eta_M']) / Dcal
    B = 1 + p['xi_H'] * w_H + p['eta_M'] * w_M
    A_prime = w_E + 1 + w_H + w_M + w_R
    S0 = p['Lambda'] / p['mu_1']
    a = -(2 * alpha_c * v_E / S0) * B * A_prime
    b = v_E * B
    return dict(alpha_c=alpha_c, a=a, b=b, w_E=w_E, w_H=w_H, w_M=w_M, w_R=w_R,
                v_E=v_E, v_H=v_H, v_M=v_M)


def critical_capacity(p):
    """Critical effective bed capacity H_max^c, Eq. (9), in model units."""
    c = center_manifold(p)
    return 2 * p['kappa'] * p['gamma'] * c['w_H'] * (c['v_M'] - c['v_H']) / abs(c['a'])


def alpha_t(p, t):
    """Contact rate: constant, or the logistic decline fitted for Uganda."""
    if 'alpha_hi' in p:
        return p['alpha_lo'] + (p['alpha_hi'] - p['alpha_lo']) / (1 + np.exp(p['k_sw'] * (t - p['t_sw'])))
    return p['alpha']


def rhs(y, t, p, H_max=None):
    """System (2); with H_max, the capacity-constrained admission of Eq. (8)."""
    S, E, I, H, M, R, D = y
    N = S + E + I + H + M + R
    lam = alpha_t(p, t) * (I + p['eta_M'] * M + p['xi_H'] * H) / N
    w1, w2 = omegas(p)
    g = p['gamma'] if H_max is None else p['gamma'] * H_max / (H + H_max)
    return [p['Lambda'] - p['mu_1'] * S - lam * S + p['epsilon_1'] * H + p['epsilon_2'] * M,
            lam * S - (p['mu_1'] + p['beta']) * E,
            p['beta'] * E - (p['mu_1'] + p['mu_2'] + p['kappa']) * I,
            p['kappa'] * g * I + p['theta_2'] * M - w1 * H,
            p['kappa'] * (1 - g) * I + p['theta_1'] * H - w2 * M,
            p['phi_1'] * H + p['phi_2'] * M - p['mu_1'] * R,
            p['pi_1'] * H + p['pi_2'] * M + p['mu_2'] * I]


def simulate(p, t, y0, H_max=None):
    """LSODA integration (scipy odeint)."""
    return odeint(rhs, y0, t, args=(p, H_max), rtol=1e-8, atol=1e-11)


def endemic_branch(p, H_max, I_values):
    """
    Exact endemic-equilibrium branch. For each I* > 0, solve the
    H, M equations for H*, recover E*, S*, R*, and the contact rate that makes
    this state an equilibrium. Returns rows (R0, I*, H*, M*), prevalences per 1,000.
    """
    K, L, w1, w2, *_ = derived(p)
    out = []
    for I in I_values:
        if H_max is None:
            g = lambda H: p['gamma']
        else:
            g = lambda H: p['gamma'] * H_max / (H + H_max)
        f = lambda H: (p['kappa'] * g(H) * I
                       + p['theta_2'] * (p['kappa'] * (1 - g(H)) * I + p['theta_1'] * H) / w2 - w1 * H)
        upper = 10 * p['kappa'] * I / (w1 - p['theta_1'] * p['theta_2'] / w2) + 1e-12
        H = brentq(f, 0, upper)
        M = (p['kappa'] * (1 - g(H)) * I + p['theta_1'] * H) / w2
        E = L * I / p['beta']
        S = (p['Lambda'] + p['epsilon_1'] * H + p['epsilon_2'] * M - K * E) / p['mu_1']
        if S <= 0:
            break
        R = (p['phi_1'] * H + p['phi_2'] * M) / p['mu_1']
        N = S + E + I + H + M + R
        alpha = K * E * N / (S * (I + p['eta_M'] * M + p['xi_H'] * H))
        out.append((R0(p, alpha), 1000 * I / N, 1000 * H / N, 1000 * M / N))
    return np.array(out)
