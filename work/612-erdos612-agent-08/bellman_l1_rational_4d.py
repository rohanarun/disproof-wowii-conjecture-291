import numpy as np
from scipy.optimize import linprog


def phi_low_rat(r, x, a, req, t=0.75):
    a_prev = min(1.0, t + r * a)
    lb_xp = req / a_prev
    d_a = t - a * a
    rem_debt = max(0.0, 1.0 - a_prev * x - d_a * lb_xp)
    return np.array([
        x,
        lb_xp,
        d_a,
        req,
        r,
        a,
        x * lb_xp,
        x * d_a,
        lb_xp * d_a,
        rem_debt,
        x * x,
        lb_xp * lb_xp,
    ], dtype=float)


def build_samples(n, seed, t=0.75):
    M = 1.0 / (2.0 * t + 1.0)
    s_max = np.sqrt(t)
    b_val = (1.0 - t) / s_max
    rng = np.random.default_rng(seed)
    choices = [0.0, b_val, 0.5, s_max]
    out = []
    for _ in range(n):
        r = rng.choice(choices) if rng.random() < 0.45 else rng.uniform(0.0, s_max)
        a = rng.choice(choices) if rng.random() < 0.45 else rng.uniform(0.0, s_max)
        ap = rng.choice(choices) if rng.random() < 0.45 else rng.uniform(0.0, s_max)
        x = rng.choice([0.0, 1.0 / 3.0, M, 2.0 / 3.0, 1.0]) if rng.random() < 0.4 else rng.uniform(0.0, 1.2)
        req = rng.choice([0.0, 1.0 / 3.0, 0.5, 2.0 / 3.0, 1.0]) if rng.random() < 0.45 else rng.uniform(0.0, 1.0)
        a_prev = min(1.0, t + r * a)
        min_xp = req / a_prev
        xp = min_xp if rng.random() < 0.5 else min_xp + rng.uniform(0.0, 0.8)
        reqp = max(0.0, 1.0 - a_prev * x - (t - a * a) * xp)
        out.append((r, x, a, req, xp, ap, reqp))
    return out


def run_l1_sweep(t=0.75, n_train=2500, n_oos=10000, lambdas=(0.0, 0.01, 0.05, 0.1)):
    M = 1.0 / (2.0 * t + 1.0)
    s_max = np.sqrt(t)
    b_val = (1.0 - t) / s_max

    train_data = build_samples(n_train, 20261205, t=t)
    oos_data = build_samples(n_oos, 987654321, t=t)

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

    orbit_trans = []
    for i in range(10):
        im1 = (i - 1) % 10
        ip1 = (i + 1) % 10
        orbit_trans.append((alphas10[im1], x10[im1], alphas10[i], reqs10[i], x10[i], alphas10[ip1], reqs10[ip1]))

    all_train = orbit_trans + train_data
    d_feat = len(phi_low_rat(0.0, 0.0, 0.0, 0.0, t=t))
    n_tr = len(all_train)

    results = []
    for lam in lambdas:
        ncols = 2 * d_feat + n_tr
        rows_A = []
        rows_b = []
        for idx_e, (r, x, a, req, xp, ap, reqp) in enumerate(all_train):
            dphi = phi_low_rat(a, xp, ap, reqp, t=t) - phi_low_rat(r, x, a, req, t=t)
            row = np.zeros(ncols)
            row[:d_feat] = -dphi
            row[2 * d_feat + idx_e] = -1.0
            rows_A.append(row)
            rows_b.append(xp - M)
        for k in range(d_feat):
            r1 = np.zeros(ncols)
            r1[k] = 1.0
            r1[d_feat + k] = -1.0
            rows_A.append(r1)
            rows_b.append(0.0)
            r2 = np.zeros(ncols)
            r2[k] = -1.0
            r2[d_feat + k] = -1.0
            rows_A.append(r2)
            rows_b.append(0.0)

        c_obj = np.zeros(ncols)
        c_obj[d_feat : 2 * d_feat] = lam
        c_obj[2 * d_feat :] = 1.0

        bounds = [(-5.0, 5.0)] * d_feat + [(0.0, 10.0)] * d_feat + [(0.0, None)] * n_tr
        res = linprog(c_obj, A_ub=np.array(rows_A), b_ub=np.array(rows_b), bounds=bounds, method="highs")
        w_opt = res.x[:d_feat]

        oos_margins = np.array([
            (xp - M) + float((phi_low_rat(a, xp, ap, reqp, t=t) - phi_low_rat(r, x, a, req, t=t)) @ w_opt)
            for (r, x, a, req, xp, ap, reqp) in oos_data
        ])
        n_viol = int(np.sum(oos_margins < -1e-7))
        min_m = float(np.min(oos_margins))
        nonzero_w = int(np.sum(np.abs(w_opt) > 1e-4))
        results.append((lam, n_viol, min_m, nonzero_w, d_feat))
    return results


if __name__ == "__main__":
    for lam, n_viol, min_m, nonzero_w, d_feat in run_l1_sweep():
        print(f"lam={lam:4.2f}: OOS_violations={n_viol:4d}/10000, min_margin={min_m:+.6f}, active_w={nonzero_w}/{d_feat}")
