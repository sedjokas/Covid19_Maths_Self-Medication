"""
Benchmark models fitted to the same Uganda case series: SEIRD and a hospital-only
SEIHRD model (no community-managed compartment). The contact rate follows the same
logistic decline as the SEIHM-R-D model; x[4] is the exit rate from I.
Used by benchmark_ar1.py (main comparison) and benchmark_nb.py (sensitivity).
"""
import numpy as np

from model import BASELINE as P


def alpha(x, t):
    return x[1] + (x[0] - x[1]) / (1 + np.exp(x[2] * (t - x[3])))


def seird(y, t, x):
    S, E, I, R = y
    lam = alpha(x, t) * I / (S + E + I + R)
    return [P['Lambda'] - P['mu_1'] * S - lam * S, lam * S - (P['mu_1'] + P['beta']) * E,
            P['beta'] * E - (P['mu_1'] + x[4]) * I, x[4] * I - P['mu_1'] * R]


def seihrd(y, t, x):
    S, E, I, H, R = y
    lam = alpha(x, t) * (I + P['xi_H'] * H) / (S + E + I + H + R)
    w = P['mu_1'] + P['phi_1'] + P['pi_1']
    return [P['Lambda'] - P['mu_1'] * S - lam * S, lam * S - (P['mu_1'] + P['beta']) * E,
            P['beta'] * E - (P['mu_1'] + x[4]) * I, P['gamma'] * x[4] * I - w * H,
            (1 - P['gamma']) * x[4] * I + P['phi_1'] * H - P['mu_1'] * R]
