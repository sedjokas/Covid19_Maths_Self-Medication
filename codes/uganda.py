"""
Shared setup for the Uganda Delta-wave analyses: data, observation
model, population scaling, paths, and loading of the calibrated parameters.
"""
import csv
import json
from pathlib import Path

import numpy as np

from model import BASELINE, LOS_SENSITIVITY

HERE = Path(__file__).resolve().parent
DATA = HERE / 'data'
RESULTS = HERE / ('results_los' if LOS_SENSITIVITY else 'results')
FIGURES = HERE.parent / ('figures_los' if LOS_SENSITIVITY else 'figures')
RESULTS.mkdir(exist_ok=True)
FIGURES.mkdir(exist_ok=True)

# ---- Uganda surveillance data, 1 June - 31 October 2021 (Our World in Data) ----
_rows = list(csv.DictReader(open(DATA / 'uganda_calib_data.csv')))
days = np.array([float(r['day']) for r in _rows])
dates = [r['date'] for r in _rows]
cases = np.array([float(r['new_cases_smoothed']) for r in _rows])
cum_deaths = np.array([float(r['cum_deaths']) for r in _rows])
deaths_net = cum_deaths - cum_deaths[0]

# 23-29 August 2021 (days 83-89): the 7-day average spreads a single-day dump of
# 21,324 cases reported on 23 August (after zero reports on 20-22 August; JHU CSSE).
# These days are excluded from the fitting objective.
ARTIFACT_DAYS = set(range(83, 90))
fit_mask = np.array([d not in ARTIFACT_DAYS for d in days])

POP = 42_900_000          # UBOS mid-2021 projection (42.9 million), World Population Day brochure 2021
RHO = 0.05                # assumed case-ascertainment fraction
N_STAR = BASELINE['Lambda'] / BASELINE['mu_1']   # model disease-free population
SCALE = POP / N_STAR      # model units -> people
E0 = cases[0] / (RHO * BASELINE['beta'] * SCALE)  # anchored to the day-0 case count

FIT_FILE = RESULTS / 'uganda_fit_results.json'


def reported_cases(p, sol):
    """Observation model: reported cases = rho * beta * E * SCALE."""
    return RHO * p['beta'] * sol[:, 1] * SCALE


def initial_state(I0):
    return [N_STAR - E0 - I0, E0, I0, 0.0, 0.0, 0.0, 0.0]


def fitted_parameters():
    """Calibrated Uganda parameter set and initial state (requires calibrate_ar1.py)."""
    fit = json.load(open(FIT_FILE))
    p = dict(BASELINE)
    p.update(alpha_hi=fit['alpha_hi'], alpha_lo=fit['alpha_lo'], k_sw=fit['k_sw'],
             t_sw=fit['t_sw'], kappa=fit['kappa'],
             pi_1=fit['pi_1'], pi_2=fit['pi_2'], mu_2=fit['mu_2'])
    return p, initial_state(fit['I0']), fit


def save_json(obj, name):
    def clean(o):
        if isinstance(o, dict):
            return {k: clean(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [clean(v) for v in o]
        if isinstance(o, (np.floating, np.integer)):
            return float(o)
        if isinstance(o, np.ndarray):
            return clean(o.tolist())
        return o
    (RESULTS / name).parent.mkdir(parents=True, exist_ok=True)
    with open(RESULTS / name, 'w') as f:
        json.dump(clean(obj), f, indent=2)


def style():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False,
                         'axes.spines.right': False, 'savefig.dpi': 300,
                         'figure.facecolor': 'white', 'savefig.facecolor': 'white'})
    return plt


# ---- Raw daily series (JHU CSSE, the source of the OWID series) ----
_raw = list(csv.DictReader(open(DATA / 'uganda_raw_daily_JHU.csv')))
raw_cases = np.array([float(r['new_cases']) for r in _raw])
raw_deaths = np.array([float(r['new_deaths']) for r in _raw])
assert [r['date'] for r in _raw] == dates, 'raw and smoothed series must cover the same days'
# 20-22 August: no reports; 23 August: bulk report of 21,324 cases (backlog of unknown dates).
RAW_MISSING = set(range(80, 84))          # days 80-83 = 20-23 August 2021
raw_mask = np.array([d not in RAW_MISSING for d in days])


def raw_redistributed():
    """Sensitivity: spread the 23 August backlog back over 1 June-19 August
    in proportion to the reported counts; the backlog is the 23 August count
    minus the median of the 7 reporting days on either side."""
    y = raw_cases.copy()
    neighbours = np.r_[raw_cases[73:80], raw_cases[84:91]]
    typical = float(np.median(neighbours))
    backlog = y[83] - typical
    y[83] = typical
    w = y[:80] / y[:80].sum()
    y[:80] += backlog * w
    return y, backlog
