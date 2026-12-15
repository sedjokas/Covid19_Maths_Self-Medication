"""
Sensitivity of the optimal-control cost-effectiveness ranking
to the illustrative weights B1, B2, tau and the control bounds u_max.
Uses optimal_control.sweep() and outcomes() unchanged; only the
module-level WEIGHTS / U_MAX are overridden for each setting.
Output: results/oc_weight_sweep.json and results/oc_weight_sweep.csv
"""
import csv, json, sys
from multiprocessing import Pool
import numpy as np
import optimal_control as oc
from uganda import fitted_parameters

BASE = dict(B_1=0.1, B_2=0.1, tau=0.1, u1max=0.9, u2max=0.5)
SETTINGS = [('baseline', {})]
SETTINGS += [(f'B1={b1},B2={b2}', dict(B_1=b1, B_2=b2)) for b1, b2 in
             [(0.1, 0.01), (0.1, 1.0), (0.01, 0.1), (1.0, 0.1), (1.0, 1.0), (0.01, 0.01)]]
SETTINGS += [(f'tau={t}', dict(tau=t)) for t in (0.05, 0.2)]
SETTINGS += [(f'umax=({a},{b})', dict(u1max=a, u2max=b)) for a, b in [(0.5, 0.5), (0.9, 0.2), (0.6, 0.3)]]


def run(setting):
    name, change = setting
    s = dict(BASE, **change)
    oc.WEIGHTS.update(B_1=s['B_1'], B_2=s['B_2'], tau=s['tau'])
    oc.U_MAX = (s['u1max'], s['u2max'])
    p, y0, _ = fitted_parameters()
    t = np.linspace(0, oc.T, 1531)
    _, base = oc.outcomes(p, y0, t, np.zeros((len(t), 2)))
    res = {}
    for key, mode in [('A', (1, 0)), ('B', (0, 1)), ('C', (1, 1))]:
        tt, u, iters = oc.sweep(p, y0, mode)
        _, o = oc.outcomes(p, y0, tt, u)
        o['infections_averted'] = base['infections'] - o['infections']
        o['deaths_averted'] = base['deaths'] - o['deaths']
        o['ACER'] = o['cost'] / o['infections_averted'] * 1e6
        o['iterations'] = iters
        res[key] = o
    order = sorted('ABC', key=lambda k: res[k]['infections_averted'])
    frontier = []
    for k in order:                       # remove strongly dominated strategies
        while frontier and res[frontier[-1]]['cost'] >= res[k]['cost']:
            frontier.pop()
        frontier.append(k)
    return dict(setting=name, **s, frontier=frontier,
                lowest_ACER=min('ABC', key=lambda k: res[k]['ACER']),
                lowest_J=min('ABC', key=lambda k: res[k]['J']), results=res)


if __name__ == '__main__':
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 4) as pool:
        out = pool.map(run, SETTINGS)
    json.dump(out, open('results/oc_weight_sweep.json', 'w'), indent=1, default=float)
    with open('results/oc_weight_sweep.csv', 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['setting', 'B1', 'B2', 'tau', 'u1max', 'u2max', 'lowest_ACER', 'lowest_J', 'frontier']
                   + [f'{k}_{m}' for k in 'ABC' for m in ('averted_pct', 'deaths_averted', 'cost', 'ACER', 'J')])
        for r in out:
            base_inf = r['results']['A']['infections'] + r['results']['A']['infections_averted']
            w.writerow([r['setting'], r['B_1'], r['B_2'], r['tau'], r['u1max'], r['u2max'], r['lowest_ACER'],
                        r['lowest_J'], '>'.join(r['frontier'])]
                       + [v for k in 'ABC' for v in (round(100 * r['results'][k]['infections_averted'] / base_inf, 1),
                                                       round(r['results'][k]['deaths_averted']),
                                                       round(r['results'][k]['cost'], 4),
                                                       round(r['results'][k]['ACER'], 3),
                                                       round(r['results'][k]['J'], 3))])
    for r in out:
        print(r['setting'], 'lowest ACER:', r['lowest_ACER'], 'lowest J:', r['lowest_J'], 'frontier:', r['frontier'])
