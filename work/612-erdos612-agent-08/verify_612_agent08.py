import numpy as np
from scipy.optimize import linprog
import sympy as sp


def build_A_float(alphas, t):
    p = len(alphas)
    A = np.zeros((p, p), dtype=float)
    for i in range(p):
        A[i, i] = t - alphas[i] ** 2
        j = (i + 1) % p
        cap_edge = min(1.0, t + alphas[i] * alphas[j])
        A[i, j] = cap_edge
        A[j, i] = cap_edge
    return A


def dual_max_float(alphas, t):
    p = len(alphas)
    A = build_A_float(alphas, t)
    rhs = np.full(p, 2.0 * t + 1.0)
    res = linprog(-np.ones(p), A_ub=A, b_ub=rhs, bounds=(0.0, None), method="highs")
    return (-res.fun) if res.success else 0.0


def verify_exact_witnesses():
    # 1. t = 2/3, p = 7 (bbssbss)
    t1 = sp.Rational(2, 3)
    s1 = sp.sqrt(t1)
    b1 = (1 - t1) / s1
    pat1 = ["b", "b", "s", "s", "b", "s", "s"]
    a1 = [b1 if c == "b" else s1 for c in pat1]
    A1 = sp.zeros(7, 7)
    for i in range(7):
        A1[i, i] = sp.simplify(t1 - a1[i] ** 2)
        j = (i + 1) % 7
        v = sp.simplify(t1 + a1[i] * a1[j])
        val = sp.Integer(1) if v >= 1 else v
        A1[i, j] = val
        A1[j, i] = val
    x1 = sp.Matrix([sp.Rational(3, 4), sp.Rational(3, 4), 0, sp.Rational(1, 4), 1, sp.Rational(1, 4), 0])
    assert sp.simplify(A1 * x1 - sp.ones(7, 1)) == sp.zeros(7, 1)
    assert sp.simplify(sum(x1) - sp.Rational(7, 1) / (2 * t1 + 1)) == 0

    # 2. t = 3/4, p = 10 (bbssbssbss)
    t2 = sp.Rational(3, 4)
    s2 = sp.sqrt(t2)
    b2 = (1 - t2) / s2
    pat2 = ["b", "b", "s", "s", "b", "s", "s", "b", "s", "s"]
    a2 = [b2 if c == "b" else s2 for c in pat2]
    A2 = sp.zeros(10, 10)
    for i in range(10):
        A2[i, i] = sp.simplify(t2 - a2[i] ** 2)
        j = (i + 1) % 10
        v = sp.simplify(t2 + a2[i] * a2[j])
        val = sp.Integer(1) if v >= 1 else v
        A2[i, j] = val
        A2[j, i] = val
    x2 = sp.Matrix([sp.Rational(2, 3), sp.Rational(2, 3), 0, sp.Rational(1, 3), 1, 0, 0, 1, sp.Rational(1, 3), 0])
    assert sp.simplify(A2 * x2 - sp.ones(10, 1)) == sp.zeros(10, 1)
    assert sp.simplify(sum(x2) - sp.Rational(10, 1) / (2 * t2 + 1)) == 0


if __name__ == "__main__":
    verify_exact_witnesses()
    rng = np.random.default_rng(2026120508)
    min_ratio = 999.0
    for t in [0.5, 2.0 / 3.0, 0.75, 0.85]:
        s_max = np.sqrt(t)
        for p in [5, 7, 10]:
            for _ in range(100):
                a = rng.uniform(0.0, s_max, size=p)
                r = dual_max_float(a, t) / p
                if r < min_ratio:
                    min_ratio = r
    print(f"Exact witnesses verified. Min dual_max/p in sample: {min_ratio:.10f}")
