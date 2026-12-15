"""
Independent verification of the mathematical results of the manuscript
(R0, endemic equilibrium and its uniqueness, Castillo-Chavez--Song
coefficients a and b, capacity correction Delta a, Lyapunov identities,
adjoint system and optimal-control characterization).

Written directly from the equations of the manuscript, without importing the
model code in ../codes, so that it is an independent check.   Run:  python3 verify_math.py
"""
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import fsolve

rng = np.random.default_rng(2026)
ok = lambda c: "PASS" if c else "FAIL"
report = []

def log(name, cond, extra=""):
    report.append((name, ok(cond), extra))
    print(f"[{ok(cond)}] {name} {extra}")

# ------------------------------------------------------------------ symbols
S, E, I, H, M, R = X = sp.symbols('S E I H M R', positive=True)
(Lam, al, be, ga, ka, th1, th2, pi1, pi2, ph1, ph2,
 mu1, mu2, e1, e2, eta, xi) = PAR = sp.symbols(
    'Lambda alpha beta gamma kappa theta1 theta2 pi1 pi2 phi1 phi2 mu1 mu2 eps1 eps2 eta xi',
    positive=True)
N = S + E + I + H + M + R
n = I + eta * M + xi * H
w1 = mu1 + e1 + ph1 + pi1 + th1
w2 = mu1 + e2 + ph2 + pi2 + th2
K = mu1 + be
L = mu1 + mu2 + ka
Q = w1 * w2 - th1 * th2
PH = ga * w2 + (1 - ga) * th2
PM = ga * th1 + (1 - ga) * w1
Gam = 1 + xi * ka * PH / Q + eta * ka * PM / Q
R0_formula = al * be * (Q + ka * xi * PH + ka * eta * PM) / (K * L * Q)

f = sp.Matrix([Lam - mu1 * S - al * S * n / N + e1 * H + e2 * M,
               al * S * n / N - K * E,
               be * E - L * I,
               ka * ga * I + th2 * M - w1 * H,
               ka * (1 - ga) * I + th1 * H - w2 * M,
               ph1 * H + ph2 * M - mu1 * R])

def rand_par(R0_target=None):
    """Random admissible parameter set (per day)."""
    p = {Lam: rng.uniform(0.1, 2), be: rng.uniform(0.1, 0.5), ga: rng.uniform(0.05, 0.9),
         ka: rng.uniform(0.05, 1), th1: rng.uniform(0, 0.6), th2: rng.uniform(0, 0.2),
         pi1: rng.uniform(0, 0.05), pi2: rng.uniform(0, 0.02), ph1: rng.uniform(0.02, 0.3),
         ph2: rng.uniform(0.02, 0.2), mu1: rng.uniform(1e-4, 0.01), mu2: rng.uniform(0, 0.01),
         e1: rng.uniform(0, 0.05), e2: rng.uniform(0, 0.05), eta: rng.uniform(0, 1),
         xi: rng.uniform(0, 1), al: 1.0}
    if R0_target is not None:
        p[al] = R0_target / float(R0_formula.subs(p))
    return p

# ------------------------------------------------------------- 1. R0 (NGM)
infected = [E, I, H, M]
DFE = {S: Lam / mu1, E: 0, I: 0, H: 0, M: 0, R: 0}
Fm = sp.zeros(4, 4)
Fm[0, :] = sp.Matrix([[sp.diff(al * S * n / N, x) for x in infected]]).subs(DFE)
Vm = -(f.extract([1, 2, 3, 4], [0]).jacobian(infected).subs(DFE) - Fm)
NGM = sp.simplify(Fm * Vm.inv())
# F has rank one, so rho(F V^-1) = (F V^-1)_{11}
log("R0: rho(FV^-1) equals Eq. (R0)", sp.simplify(NGM[0, 0] - R0_formula) == 0)
log("R0: F V^-1 has rank one", NGM.rank() == 1)

# Check the numbers quoted in the manuscript (baseline Table 2 and Uganda fit)
base = {Lam: 0.304, al: 0.035, be: 1 / 5.1, ga: 0.20, ka: 0.100, th1: 0.396, th2: 0.0396,
        pi1: 0.0196, pi2: 0.009, ph1: 0.15, ph2: 1 / 14, mu1: 0.00576, mu2: 0.0008,
        e1: 0.001, e2: 0.001, eta: 0.50, xi: 0.10}
uga = dict(base); uga.update({al: 0.31085890007258193, ka: 0.609725953905496,
                              pi1: 0.0003887875328008957, pi2: 0.00017852488751061537,
                              mu2: 1.5868878889832478e-05})
for lbl, p, a_, target in [("baseline alpha=0.185", base, 0.185, 2.4996),
                           ("baseline alpha=0.0731224", base, 0.07312236808937943, 0.988),
                           ("Uganda alpha_hi", uga, uga[al], 2.0982),
                           ("Uganda alpha_lo", uga, 0.08903332185939773, 0.6010)]:
    v = float(R0_formula.subs({**p, al: a_}))
    log(f"R0 value, {lbl}", abs(v - target) < 5e-4, f"= {v:.4f}")

# ---------------------------------------- 2. endemic equilibrium, closed form
h = ka * PH / Q; m = ka * PM / Q
r = (ph1 * h + ph2 * m) / mu1
q = L / be + 1 + h + m + r                       # = Sigma_w
c1 = (K * L / be - e1 * h - e2 * m) / mu1
R0s = sp.Symbol('R0s', positive=True)
Istar = (Lam / mu1) / (q / (R0s - 1) + c1)
def X_star(p):
    R0v = float(R0_formula.subs(p))
    Iv = float(Istar.subs(p).subs(R0s, R0v))
    hv, mv, rv, qv = [float(z.subs(p)) for z in (h, m, r, q)]
    return np.array([qv * Iv / (R0v - 1), float((L / be).subs(p)) * Iv, Iv, hv * Iv, mv * Iv, rv * Iv]), R0v
fnum = sp.lambdify([X, PAR], list(f), 'numpy')
max_res = 0; uniq_ok = True; c1_pos = True
for k in range(200):
    p = rand_par(R0_target=rng.uniform(1.05, 5))
    pv = [p[s] for s in PAR]
    xs, R0v = X_star(p)
    res = np.max(np.abs(fnum(xs, pv))) / max(1, np.max(np.abs(xs)))
    max_res = max(max_res, res)
    c1_pos &= float(c1.subs(p)) > 0
    if k < 25:   # uniqueness: Newton from many random interior starts
        S0 = float(p[Lam] / p[mu1])
        for _ in range(20):
            x0 = rng.dirichlet(np.ones(6)) * S0 * rng.uniform(0.2, 1)
            sol, info, ier, _ = fsolve(lambda x: fnum(x, pv), x0, full_output=True, xtol=1e-12)
            if ier == 1 and np.all(sol > 1e-9) and np.max(np.abs(fnum(sol, pv))) < 1e-8:
                uniq_ok &= np.allclose(sol, xs, rtol=1e-5, atol=1e-8)
log("Endemic equilibrium: closed form solves f(X*)=0 (200 random sets)", max_res < 1e-9,
    f"max scaled residual {max_res:.1e}")
log("Uniqueness: every interior root found by Newton equals X*", uniq_ok)
log("Uniqueness proof: coefficient KL/beta - eps1 h - eps2 m > 0", c1_pos)
# no interior equilibrium when R0 <= 1
none_ok = True
for k in range(10):
    p = rand_par(R0_target=rng.uniform(0.3, 1.0)); pv = [p[s] for s in PAR]
    S0 = float(p[Lam] / p[mu1])
    for _ in range(20):
        sol, info, ier, _ = fsolve(lambda x: fnum(x, pv), rng.dirichlet(np.ones(6)) * S0,
                                   full_output=True, xtol=1e-12)
        if ier == 1 and np.all(sol > 1e-7) and np.max(np.abs(fnum(sol, pv))) < 1e-9:
            none_ok = False
log("No interior equilibrium for R0 <= 1 (Newton search)", none_ok)

# ------------------------------- 3. eigenvectors and CCS coefficients a, b
ac = K * L * Q / (be * (Q + ka * xi * PH + ka * eta * PM))
wE, wH, wM = L / be, ka * PH / Q, ka * PM / Q
wR = (ph1 * wH + ph2 * wM) / mu1
vE = be / K
vH = ac * vE * (w2 * xi + th1 * eta) / Q
vM = ac * vE * (th2 * xi + w1 * eta) / Q
J = f.jacobian(X).subs(DFE).subs(al, ac)
# w_S from the S row (free component, cancels in a)
wS = sp.symbols('w_S')
wvec = sp.Matrix([wS, wE, 1, wH, wM, wR])
wS_val = sp.solve((J * wvec)[0], wS)[0]
wvec = wvec.subs(wS, wS_val)
vvec = sp.Matrix([[0, vE, 1, vH, vM, 0]])
a_ccs = sum(vvec[k] * sum(wvec[i] * wvec[j] * sp.diff(f[k], X[i], X[j])
                          for i in range(6) for j in range(6)) for k in range(6))
b_ccs = sum(vvec[k] * sum(wvec[i] * sp.diff(f[k], X[i], al) for i in range(6)) for k in range(6))
a_ccs = a_ccs.subs(DFE).subs(al, ac)
b_ccs = b_ccs.subs(DFE).subs(al, ac)
a_formula = -2 * ac * vE / (Lam / mu1) * Gam * (wE + 1 + wH + wM + wR)
b_formula = vE * Gam
Jw = J * wvec; vJ = vvec * J
fa = sp.lambdify([PAR], [a_ccs, a_formula, b_ccs, b_formula] + list(Jw) + list(vJ), 'numpy')
errs = []; aneg = True; vw_pos = True
for k in range(300):
    p = rand_par(); vals = np.array(fa([p[s] for s in PAR]), float)
    errs.append(max(abs(vals[0] - vals[1]) / abs(vals[1]), abs(vals[2] - vals[3]) / abs(vals[3])))
    errs.append(np.max(np.abs(vals[4:])))
    aneg &= vals[0] < 0 and vals[2] > 0
log("CCS: J w = 0 and v J = 0 at alpha_c; a, b match Eq. (ab) (300 random sets)",
    max(errs) < 1e-8, f"max rel. err {max(errs):.1e}")
log("CCS: a < 0 and b > 0 for all 300 random admissible sets", aneg)
# w_S cancellation: a does not depend on w_S
a_generic = sum(vvec[k] * sum(sp.Matrix([wS, wE, 1, wH, wM, wR])[i] * sp.Matrix([wS, wE, 1, wH, wM, wR])[j]
                              * sp.diff(f[k], X[i], X[j]) for i in range(6) for j in range(6))
                for k in range(6)).subs(DFE)
log("CCS: a is independent of w_S (cancellation)", sp.simplify(sp.diff(a_generic, wS)) == 0)
vw = (vvec * wvec)[0]
log("Normalisation: v.w > 0 with v_I = w_I = 1 (so rescaling to v.w = 1 keeps signs)",
    all(float(vw.subs(rand_par()).subs(al, 1)) > 0 for _ in range(50)))

# ------------------------------------------------ 4. capacity correction
Hmax = sp.Symbol('H_max', positive=True)
geff = ga * Hmax / (H + Hmax)
fc = sp.Matrix(f)
fc[3] = ka * geff * I + th2 * M - w1 * H
fc[4] = ka * (1 - geff) * I + th1 * H - w2 * M
a_cap = sum(vvec[k] * sum(wvec[i] * wvec[j] * sp.diff(fc[k], X[i], X[j])
                          for i in range(6) for j in range(6)) for k in range(6)).subs(DFE).subs(al, ac)
Da_formula = 2 * ka * ga * wH / Hmax * (vM - vH)
Jc = fc.jacobian(X).subs(DFE).subs(al, ac)
log("Capacity: Jacobian at the DFE unchanged", sp.simplify(Jc - J) == sp.zeros(6, 6))
fdA = sp.lambdify([PAR, Hmax], [a_cap - a_ccs - Da_formula, Da_formula], 'numpy')
e_ = max(abs(fdA([rand_par()[s] for s in PAR], 0.01)[0]) for _ in range(100))
log("Capacity: a_ext - a equals Delta a of Eq. (hmax_critical)", e_ < 1e-8, f"max abs err {e_:.1e}")
log("Capacity: v_M - v_H = alpha_c v_E [eta(w1-th1) - xi(w2-th2)]/Q",
    sp.simplify(vM - vH - ac * vE * (eta * (w1 - th1) - xi * (w2 - th2)) / Q) == 0)
# numbers quoted in the paper
for lbl, p, target in [("baseline", base, 0.1118), ("Uganda", uga, 0.2549)]:
    pv = dict(p)
    a_v = float(a_formula.subs(pv)); Hc = float((2 * ka * ga * wH * (vM - vH)).subs(pv)) / abs(a_v)
    log(f"H_max^c per 1,000 of N0, {lbl}", abs(1000 * Hc / float((Lam / mu1).subs(pv)) - target) < 5e-4,
        f"= {1000 * Hc / float((Lam / mu1).subs(pv)):.4f}")

# ------------------------------------------------ 5. DFE Lyapunov identity
cH0 = al * (w2 * xi + th1 * eta) / Q
cM0 = al * (th2 * xi + w1 * eta) / Q
V0 = E + K / be * I + cH0 * H + cM0 * M
dV0 = sum(sp.diff(V0, x) * f[i] for i, x in enumerate(X))
target = K * L / be * (R0_formula - 1) * I - al * n * (N - S) / N
log("DFE Lyapunov: V0' = (KL/beta)(R0-1) I - alpha n (N_L - S)/N_L (exact identity)",
    sp.simplify(dV0 - target) == 0)

# ------------------------------- 6. EE Lyapunov, reduced model (constant N)
# mu2 = pi1 = pi2 = eps1 = eps2 = 0, on the invariant hyperplane N_L = S0 = Lambda/mu1.
def g(x):
    return x - 1 - np.log(x)
def reduced_check(p, ntest=4000):
    p = dict(p); p.update({mu2: 0, pi1: 0, pi2: 0, e1: 0, e2: 0})
    P = {str(s): float(v) for s, v in p.items()}
    S0 = P['Lambda'] / P['mu1']; bh = P['alpha'] / S0
    W1 = P['mu1'] + P['phi1'] + P['theta1']; W2 = P['mu1'] + P['phi2'] + P['theta2']
    Kv = P['mu1'] + P['beta']; Lv = P['mu1'] + P['kappa']; Qv = W1 * W2 - P['theta1'] * P['theta2']
    xs, R0v = X_star(p)
    Ss, Es, Is, Hs, Ms = xs[:5]
    cI = Kv / P['beta']
    cH = bh * Ss * (P['xi'] * W2 + P['eta'] * P['theta1']) / Qv
    cM = bh * Ss * (P['xi'] * P['theta2'] + P['eta'] * W1) / Qv
    worst = -np.inf
    for _ in range(ntest):
        z = rng.dirichlet(np.ones(6)) * S0       # random point with N_L = S0
        s_, e_, i_, h_, m_ = z[:5]
        nn = i_ + P['eta'] * m_ + P['xi'] * h_
        dS = P['Lambda'] - P['mu1'] * s_ - bh * s_ * nn
        dE = bh * s_ * nn - Kv * e_
        dI = P['beta'] * e_ - Lv * i_
        dH = P['kappa'] * P['gamma'] * i_ + P['theta2'] * m_ - W1 * h_
        dM = P['kappa'] * (1 - P['gamma']) * i_ + P['theta1'] * h_ - W2 * m_
        dV = ((1 - Ss / s_) * dS + (1 - Es / e_) * dE + cI * (1 - Is / i_) * dI
              + cH * (1 - Hs / h_) * dH + cM * (1 - Ms / m_) * dM)
        worst = max(worst, dV / (Ss + Es + Is))
    return worst, R0v
worst_k = -np.inf
for k in range(40):
    p = rand_par(R0_target=rng.uniform(1.1, 4))
    pr = dict(p); pr.update({mu2: 0, pi1: 0, pi2: 0, e1: 0, e2: 0})
    pr[al] = 1.0; pr[al] = rng.uniform(1.1, 4) / float(R0_formula.subs(pr))
    wk, _ = reduced_check(pr, 1500)
    worst_k = max(worst_k, wk)
log("EE Lyapunov (reduced model, Kirchhoff weights): V' <= 0 at 60,000 random states",
    worst_k <= 1e-12, f"max scaled V' = {worst_k:.2e}")

# Kirchhoff balance at vertex I holds automatically (symbolic, reduced model)
bh_, Ss_ = sp.symbols('bhat S_star', positive=True)
red = {mu2: 0, pi1: 0, pi2: 0, e1: 0, e2: 0}
W1r, W2r, Qr = w1.subs(red), w2.subs(red), Q.subs(red)
cHs = bh_ * Ss_ * (xi * W2r + eta * th1) / Qr
cMs = bh_ * Ss_ * (xi * th2 + eta * W1r) / Qr
PHr, PMr = PH.subs(red), PM.subs(red)
lhs_I = bh_ * Ss_ + ka * (ga * cHs + (1 - ga) * cMs)            # per unit I*
rhs_I = (K / be) * L.subs(red)
ee_cond = sp.solve(sp.Eq(bh_ * Ss_ * (1 + ka * (xi * PHr + eta * PMr) / Qr), K * L.subs(red) / be), Ss_)[0]
log("Kirchhoff balance at vertex I holds at the EE (symbolic)",
    sp.simplify((lhs_I - rhs_I).subs(Ss_, ee_cond)) == 0)

# ------------------------------------------------ 7. adjoints and u*
u1, u2, tau, AI, AH, AM, B1, B2 = sp.symbols('u1 u2 tau A_I A_H A_M B_1 B_2', real=True)
p_ = sp.symbols('p1:7')
nu = I + eta * (1 - u1) * M + xi * H
w2u = w2 + tau * u1
fu = [Lam - mu1 * S - al * S * nu / N + e1 * H + e2 * M,
      al * S * nu / N - K * E,
      be * E - L * I,
      ka * (ga + u2) * I + (th2 + tau * u1) * M - w1 * H,
      ka * (1 - ga - u2) * I + th1 * H - w2u * M,
      ph1 * H + ph2 * M - mu1 * R]
Ham = AI * I + AH * H + AM * M + B1 / 2 * u1 ** 2 + B2 / 2 * u2 ** 2 + sum(pi * fi for pi, fi in zip(p_, fu))
c = al * nu * S / N ** 2
paper = [(p_[0] - p_[1]) * al * nu * (N - S) / N ** 2 + mu1 * p_[0],
         -(p_[0] - p_[1]) * c + K * p_[1] - be * p_[2],
         -AI + (p_[0] - p_[1]) * (al * S / N - c) + L * p_[2] - ka * (ga + u2) * p_[3] - ka * (1 - ga - u2) * p_[4],
         -AH + (p_[0] - p_[1]) * (al * xi * S / N - c) - e1 * p_[0] + w1 * p_[3] - th1 * p_[4] - ph1 * p_[5],
         -AM + (p_[0] - p_[1]) * (al * eta * (1 - u1) * S / N - c) - e2 * p_[0] - (th2 + tau * u1) * p_[3]
         + w2u * p_[4] - ph2 * p_[5],
         -(p_[0] - p_[1]) * c + mu1 * p_[5]]
adj_ok = all(sp.simplify(-sp.diff(Ham, x) - pa) == 0 for x, pa in zip(X, paper))
log("Adjoint system of Appendix C equals -dH/dx (all six)", adj_ok)
u1s = sp.solve(sp.diff(Ham, u1), u1)[0]
u2s = sp.solve(sp.diff(Ham, u2), u2)[0]
log("u1* interior formula (Eq. u1)", sp.simplify(u1s - M / B1 * (tau * (p_[4] - p_[3])
                                       + al * eta * S / N * (p_[1] - p_[0]))) == 0)
log("u2* interior formula (Eq. u2)", sp.simplify(u2s - ka * I / B2 * (p_[4] - p_[3])) == 0)
log("Hamiltonian strictly convex in (u1,u2) for B1,B2>0",
    sp.hessian(Ham, (u1, u2)) == sp.Matrix([[B1, 0], [0, B2]]))
log("State equations affine in (u1,u2)",
    all(sp.diff(fi, u, 2) == 0 and sp.diff(fi, u1, u2) == 0 for fi in fu for u in (u1, u2)))

# ------------------------------------------------ summary
print("\nSUMMARY:", sum(r_[1] == "PASS" for r_ in report), "of", len(report), "checks passed")
with open('verify_math_report.txt', 'w') as fh:
    for r_ in report:
        fh.write(f"[{r_[1]}] {r_[0]} {r_[2]}\n")
