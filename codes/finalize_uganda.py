"""
Uganda calibration outputs: goodness of fit, perturbation-ensemble
intervals, sensitivity of deaths to the rescaled severity parameters,
identifiability of gamma, and Figures 5-6.

Output: results/uganda_final_results.json and figures/fig_uganda_*.png,
figures/fig_comp_*.pdf
"""
import numpy as np
from scipy.optimize import minimize

from model import R0, simulate
from uganda import (days, cases, deaths_net, fit_mask, SCALE, POP, N_STAR,
                    reported_cases, initial_state, fitted_parameters, save_json,
                    FIGURES, style)

plt = style()
p, y0, fit = fitted_parameters()
t = np.linspace(0, days[-1], 1531)
sol = simulate(p, t, y0)
sol_d = simulate(p, days, y0)
c_fine = reported_cases(p, sol)
c_days = reported_cases(p, sol_d)

rmse = np.sqrt(np.mean((c_days[fit_mask] - cases[fit_mask]) ** 2))
i_obs = np.argmax(np.where(fit_mask, cases, -1))
i_mod = np.argmax(c_fine)
res = dict(rmse_cases=rmse, n_fit_days=int(fit_mask.sum()),
           peak_obs=cases[i_obs], peak_obs_day=days[i_obs],
           peak_model=c_fine[i_mod], peak_model_day=t[i_mod],
           peak_rel_error_pct=100 * (c_fine[i_mod] - cases[i_obs]) / cases[i_obs],
           deaths_model=sol_d[-1, 6] * SCALE, deaths_obs=deaths_net[-1],
           R0_start=R0(p, p['alpha_hi']), R0_end=R0(p, p['alpha_lo']))

# ---- Perturbation ensemble: alpha_hi, alpha_lo, t_sw, kappa and the common
# severity multiplier perturbed uniformly by +/-15%, re-simulated without re-fitting.
rng = np.random.default_rng(42)
N_ENS = 500
case_curves, death_curves = np.zeros((N_ENS, len(t))), np.zeros((N_ENS, len(t)))
for k in range(N_ENS):
    q = dict(p)
    for name in ['alpha_hi', 'alpha_lo', 't_sw', 'kappa']:
        q[name] = p[name] * rng.uniform(0.85, 1.15)
    s = rng.uniform(0.85, 1.15)
    for name in ['pi_1', 'pi_2', 'mu_2']:
        q[name] = p[name] * s
    sk = simulate(q, t, y0)
    case_curves[k] = reported_cases(q, sk)
    death_curves[k] = sk[:, 6] * SCALE
peaks = case_curves.max(axis=1)
peak_days = t[case_curves.argmax(axis=1)]
res.update(peak_ci=np.percentile(peaks, [2.5, 97.5]),
           peak_day_ci=np.percentile(peak_days, [2.5, 97.5]),
           deaths_ci=np.percentile(death_curves[:, -1], [2.5, 97.5]))

# ---- Joint +/-20% perturbation of the rescaled severity parameters
sev = []
for f in [0.8, 1.0, 1.2]:
    q = dict(p, pi_1=p['pi_1'] * f, pi_2=p['pi_2'] * f, mu_2=p['mu_2'] * f)
    d = simulate(q, days, y0)[-1, 6] * SCALE
    sev.append(dict(factor=f, deaths=d, error_pct=100 * (d - deaths_net[-1]) / deaths_net[-1],
                    R0=R0(q, q['alpha_hi'])))
res['severity_sensitivity'] = sev

# ---- Identifiability of gamma: re-fit the transmission parameters for each gamma
def refit_rmse(g):
    def obj(x):
        q = dict(p, alpha_hi=x[0], alpha_lo=x[1], k_sw=x[2], t_sw=x[3], kappa=x[4], gamma=g)
        s = simulate(q, days, initial_state(x[5]))
        c = reported_cases(q, s)
        return np.sqrt(np.mean((c[fit_mask] - cases[fit_mask]) ** 2))
    x0 = [p['alpha_hi'], p['alpha_lo'], p['k_sw'], p['t_sw'], p['kappa'], fit['I0']]
    return minimize(obj, x0, method='Nelder-Mead', options=dict(maxiter=3000, xatol=1e-6, fatol=1e-6)).fun
res['gamma_identifiability'] = {f'{g:.2f}': refit_rmse(g) for g in [0.05, 0.10, 0.20, 0.30, 0.50]}

# ---- Peak community-managed / hospital prevalence
per1000 = 1000.0 / N_STAR
iM = np.argmax(sol[:, 4])
res.update(peak_M_per1000=sol[iM, 4] * per1000, H_at_peak_M_per1000=sol[iM, 3] * per1000,
           MH_ratio=sol[iM, 4] / sol[iM, 3])
save_json(res, 'uganda_final_results.json')
for k, v in res.items():
    print(k, v)

# ---- Figures
lo, hi = np.percentile(case_curves, [2.5, 97.5], axis=0)
fig, ax = plt.subplots(figsize=(6.5, 4.2))
ax.fill_between(t, lo, hi, color='steelblue', alpha=0.2, label='Perturbation ensemble (95%)')
ax.plot(t, c_fine, 'r-', lw=2, label='Model')
ax.plot(days[fit_mask], cases[fit_mask], 'k.', ms=5, label='Observed (7-day average)')
ax.plot(days[~fit_mask], cases[~fit_mask], 'x', color='gray', ms=6, label='Reporting artefact (excluded)')
ax.set_xlabel('Days since 1 June 2021'); ax.set_ylabel('Daily reported cases')
ax.set_title('Uganda Delta wave: daily cases'); ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig(FIGURES / 'fig_uganda_daily_cases.png'); plt.close(fig)

lo, hi = np.percentile(death_curves, [2.5, 97.5], axis=0)
fig, ax = plt.subplots(figsize=(6.5, 4.2))
ax.fill_between(t, lo, hi, color='indianred', alpha=0.2, label='Perturbation ensemble (95%)')
ax.plot(t, sol[:, 6] * SCALE, 'r-', lw=2, label='Model')
ax.plot(days, deaths_net, 'k.', ms=5, label='Observed')
ax.set_xlabel('Days since 1 June 2021'); ax.set_ylabel('Cumulative deaths')
ax.set_title('Uganda Delta wave: cumulative deaths'); ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig(FIGURES / 'fig_uganda_cumulative_deaths.png'); plt.close(fig)

S, E, I, H, M, R = [sol[:, k] * per1000 for k in range(6)]
panels = [('fig_comp_susceptible.pdf', 'Susceptible', [(S, 'S', 'b')]),
          ('fig_comp_exposed_infected.pdf', 'Exposed & infectious', [(E, 'E', 'orange'), (I, 'I', 'g')]),
          ('fig_comp_hosp_community.pdf', 'Hospitalized & community-managed', [(H, 'H (hospitalized)', 'purple'), (M, 'M (community-managed)', 'brown')])]
for name, title, curves in panels:
    fig, ax = plt.subplots(figsize=(5, 3.8))
    for y, lab, col in curves:
        ax.plot(t, y, color=col, lw=2, label=lab)
    ax.set_xlabel('Days since 1 June 2021'); ax.set_ylabel('per 1,000'); ax.set_title(title)
    if len(curves) > 1:
        ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(FIGURES / name); plt.close(fig)
fig, ax = plt.subplots(figsize=(5, 3.8))
ax.plot(t, R, color='teal', lw=2, label='R (per 1,000)')
ax.set_xlabel('Days since 1 June 2021'); ax.set_ylabel('R per 1,000', color='teal')
ax2 = ax.twinx(); ax2.spines['right'].set_visible(True)
ax2.plot(t, sol[:, 6] * SCALE, 'k--', lw=2, label='D (cumulative deaths)')
ax2.set_ylabel('Cumulative deaths (people)')
h1, l1 = ax.get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels()
ax.legend(h1 + h2, l1 + l2, fontsize=8, loc='upper left'); ax.set_title('Recovered & deaths')
fig.tight_layout(); fig.savefig(FIGURES / 'fig_comp_recovered_deaths.pdf'); plt.close(fig)
