import numpy as np
from scipy.optimize import linprog


def solve_2regime_4d_lp(t=0.75, n_train=3500, n_oos=10000, seed=20261205):
    M = 1.0 / (2.0 * t + 1.0)
    s_max = np.sqrt(t)
    b_val = (1.0 - t) / s_max

    def regime_idx(a):
        return 0 if (t - a * a) < 1e-5 else 1

    def phi_base(r, x, a, req):
        a_prev = min(1.0, t + r * a)
        lb_xp = req / a_prev
        d_a = t - a * a
        h_cap = max(0.0, (1.0 - t) - r * a)
        h_req1 = max(0.0, req - 0.5)
        h_req2 = max(0.0, 0.5 - req)
        h_x1 = max(0.0, M - x)
        h_x2 = max(0.0, x - M)
        return np.array([
            1.0,
            r, x, a, req, lb_xp, d_a,
            r * x, x * a, r * a, r * req, a * req, x * req,
            lb_xp * a, lb_xp * x, lb_xp * d_a,
            r * r, x * x, a * a, req * req, lb_xp * lb_xp,
            h_cap, h_cap * x, h_cap * req,
            h_req1, h_req2, h_x1, h_x2,
            d_a * req, d_a * x
        ], dtype=float)

    n_b = len(phi_base(0.0, 0.0, 0.0, 0.0))
    n_vars = 2 * n_b

    def full_phi(r, x, a, req):
        vec = np.zeros(n_vars, dtype=float)
        reg = regime_idx(a)
        vec[reg * n_b : (reg + 1) * n_b] = phi_base(r, x, a, req)
        return vec

    rng = np.random.default_rng(seed)
    transitions = []

    pat10 = ["b", "b", "s", "s", "b", "s", "s", "b", "s", "s"]
    alphas10 = [b_val if c == "b" else s_max for c in pat10]
    x10 = [2.0 / 3.0, 2.0 / 3.0, 0.0, 1.0 / 3.0, 1.0, 0.0, 0.0, 1.0, 1.0 / 3.0, 0.0]
    reqs10 = []
    for i in range(10):
        im2 = (i - 2) % 10
        im1 = (i - 1) % 10
        e_m2_m1 = min(1.0, t + alphas10[im2] * alphas10[im1])
        d_m1 = t - alphas10[im1] ** 2
        reqs10.append(max(0.0, 1.0 - e_m2_m1 * x10[im2] - d_m1 * x10[im1]))

    for i in range(10):
        im1 = (i - 1) % 10
        ip1 = (i + 1) % 10
        transitions.append((alphas10[im1], x10[im1], alphas10[i], reqs10[i], x10[i], alphas10[ip1], reqs10[ip1]))

    choices = [0.0, b_val, 0.5, s_max]
    for _ in range(n_train):
        r = rng.choice(choices) if rng.random() < 0.5 else rng.uniform(0.0, s_max)
        a = rng.choice(choices) if rng.random() < 0.5 else rng.uniform(0.0, s_max)
        ap = rng.choice(choices) if rng.random() < 0.5 else rng.uniform(0.0, s_max)
        x = rng.choice([0.0, 1.0 / 3.0, M, 2.0 / 3.0, 1.0]) if rng.random() < 0.4 else rng.uniform(0.0, 1.2)
        req = rng.choice([0.0, 1.0 / 3.0, 0.5, 2.0 / 3.0, 1.0]) if rng.random() < 0.5 else rng.uniform(0.0, 1.0)
        a_prev = min(1.0, t + r * a)
        min_xp = req / a_prev
        xp = min_xp if rng.random() < 0.5 else min_xp + rng.uniform(0.0, 0.8)
        reqp = max(0.0, 1.0 - a_prev * x - (t - a * a) * xp)
        transitions.append((r, x, a, req, xp, ap, reqp))

    A_ub = np.zeros((len(transitions), n_vars + 1))
    b_ub = np.zeros(len(transitions))
    for idx, (r, x, a, req, xp, ap, reqp) in enumerate(transitions):
        dphi = full_phi(a, xp, ap, reqp) - full_phi(r, x, a, req)
        A_ub[idx, :n_vars] = -dphi
        A_ub[idx, n_vars] = 1.0
        b_ub[idx] = xp - M

    c_obj = np.zeros(n_vars + 1)
    c_obj[n_vars] = -1.0
    bounds = [(-10.0, 10.0)] * n_vars + [(-1.0, 1.0)]
    bounds[0] = (0.0, 0.0)

    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    w_opt = res.x[:n_vars]
    z_opt = res.x[n_vars]

    orbit_margins = []
    for i in range(10):
        r, x, a, req, xp, ap, reqp = transitions[i]
        m_val = (xp - M) + float((full_phi(a, xp, ap, reqp) - full_phi(r, x, a, req)) @ w_opt)
        orbit_margins.append(m_val)

    viol_oos, min_oos = 0, 999.0
    for _ in range(n_oos):
        r = rng.choice(choices) if rng.random() < 0.4 else rng.uniform(0.0, s_max)
        a = rng.choice(choices) if rng.random() < 0.4 else rng.uniform(0.0, s_max)
        ap = rng.choice(choices) if rng.random() < 0.4 else rng.uniform(0.0, s_max)
        x = rng.uniform(0.0, 1.5)
        req = rng.uniform(0.0, 1.0)
        a_prev = min(1.0, t + r * a)
        min_xp = req / a_prev
        xp = min_xp if rng.random() < 0.5 else min_xp + rng.uniform(0.0, 1.0)
        reqp = max(0.0, 1.0 - a_prev * x - (t - a * a) * xp)
        m_val = (xp - M) + float((full_phi(a, xp, ap, reqp) - full_phi(r, x, a, req)) @ w_opt)
        if m_val < min_oos:
            min_oos = m_val
        if m_val < -1e-7:
            viol_oos += 1

    return z_opt, orbit_margins, viol_oos, min_oos


if __name__ == "__main__":
    z_opt, orbit_margins, viol_oos, min_oos = solve_2regime_4d_lp()
    print(f"2-Regime 4D LP z*={z_opt:+.8f}, min_orbit={min(orbit_margins):+.8f}, OOS_viol={viol_oos}/10000, OOS_min={min_oos:+.8f}")
