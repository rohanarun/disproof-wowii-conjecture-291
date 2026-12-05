# Erdős Problem #612 — 1D Tridiagonal Lemma Progress & Verification (`work/612-erdos612-agent-08`)

## 1. Target Problem & Reduction
For a connected $K_{k+1}$-free graph $G$ on $n$ vertices with minimum degree $d \ge 1$ and diameter $D$, let $t = \frac{k-1}{k} \in [\frac{1}{2}, 1)$ and $T = 2t + 1$. Under the Motzkin–Straus BFS-layer reduction, the 1D tridiagonal inequality requires proving
$$\sum_{i=0}^{D} x_i \ge \frac{D - O(1)}{2t+1}$$
for $\alpha_0, \dots, \alpha_D \in [0, \sqrt{t}]$ and $x_0, \dots, x_D \ge 0$ with $d_i = t - \alpha_i^2$ and $a_{i,i+1} = \min(1, t + \alpha_i \alpha_{i+1})$.

## 2. Verified Computations & Findings
- **Exact primal/dual tight equality witnesses:**
  - At $t = \frac{2}{3}$ ($T = \frac{7}{3}$) on period $p = 7$ (`bbssbss`), $\max \sum y_j = 7$ and the exact primal vector $x = \left[\frac{3}{4}, \frac{3}{4}, 0, \frac{1}{4}, 1, \frac{1}{4}, 0\right]$ satisfies $Ax = \mathbf{1}$ with $\sum x_i = 3 = \frac{7}{7/3}$.
  - At $t = \frac{3}{4}$ ($T = \frac{5}{2}$) on period $p = 10$ (`bbssbssbss`), $\max \sum y_j = 10$ and the exact primal vector $x = \left[\frac{2}{3}, \frac{2}{3}, 0, \frac{1}{3}, 1, 0, 0, 1, \frac{1}{3}, 0\right]$ satisfies $Ax = \mathbf{1}$ with $\sum x_i = 4 = \frac{10}{5/2}$.
- **Adversarial LP & DE search:** Across $38{,}400$ random, binary/extreme, and perturbed `bbss(bss)^k` cycles ($t \in [0.5, 0.95]$, $p \in \{5, 6, 7, 8, 9, 10, 12, 15\}$), the minimum observed ratio $\max \sum y / p$ remained $\ge 1.0$.
- **Boundary behavior of `PURE5`:** Enforcing non-negativity $y \ge 0$ when applying the zero-sum stencil $\left[+\frac{1}{2}, -1, +1, -1, +\frac{1}{2}\right]$ restricts step size to $\varepsilon \le \min(y_{j-1}, y_{j+1})$, causing stalls when $y_{j-1} = 0$ or $y_{j+1} = 0$ even when feasible LP duals with $\sum y_j \ge p$ exist.

## 3. 2-Regime 4D Bellman LP Split ($d_a = 0$ vs. $d_a > 0$, $t = 3/4$)
- Splitting the 4D state $(r, x, a, \text{req})$ at $t = \frac{3}{4}$ ($M = \frac{2}{5} = 0.4$) into regime $0$ ($d_a \approx 0$, $a \approx \frac{\sqrt{3}}{2}$) and regime $1$ ($d_a > 0$, $a < \frac{\sqrt{3}}{2}$) with rational lower bound $\text{lb}_{x'} = \text{req} / \min(1, t + ra)$ and cap/debt hinges yields worst-case sample margin $z^* = -0.004844$ and `112 / 10,000` out-of-sample violations (`min_margin = -0.078312`).
- Enforcing exact zero-margin equality along all 10 steps of `bbssbssbss` with a residual-debt switching surface gives $z^* = -0.006637$ on the training set (`858 / 10,000` out-of-sample violations), confirming a structural kink at $a = \sqrt{t}$ and motivating regularized low-degree rational terms or Matching-KKT structure.

## 4. Matching-KKT Stationarity & Collapse Analysis on $C_p$
- Differentiating the primal-dual Lagrangian $L(x, \mu; \alpha) = \mathbf{1}^{\mathsf{T}} x + \mu^{\mathsf{T}}(\mathbf{1} - A(\alpha)x)$ with respect to $\alpha_i$ away from cap kinks gives
  $$\frac{\partial L}{\partial \alpha_i} = 2\alpha_i \mu_i x_i - \alpha_{i-1}(\mu_{i-1}x_i + \mu_i x_{i-1})\,\mathbf{1}_{\{\alpha_{i-1}\alpha_i < 1-t\}} - \alpha_{i+1}(\mu_i x_{i+1} + \mu_{i+1}x_i)\,\mathbf{1}_{\{\alpha_i\alpha_{i+1} < 1-t\}}.$$
- When $x_i = 0$ and $\alpha_i < s = \sqrt{t}$, $\frac{\partial L}{\partial \alpha_i} \le 0$, pushing $\alpha_i$ upward toward $s$ or until a cap kink $\alpha_i \alpha_{i\pm 1} = 1 - t$ is reached. When both incident edges are capped ($\alpha_{i-1}\alpha_i > 1-t$ and $\alpha_i\alpha_{i+1} > 1-t$) with $\mu_i x_i > 0$, $\frac{\partial L}{\partial \alpha_i} = 2\alpha_i \mu_i x_i > 0$, pushing $\alpha_i$ downward toward a cap kink or $0$.
- Constant $\alpha_i \equiv \sqrt{1 - t}$ saturates every edge at $a_{i,i+1} = 1$ with $F(\alpha) = \frac{p}{2t+1}$, while `b`/`s` pairs sit on the cap boundary $b s = 1 - t$. Because local KKT stationarity alone permits interior stationary points with mixed uncapped/capped neighbors, global collapse relies on pairing stationarity with the dual lower bound $\max_{Ay \le (2t+1)\mathbf{1}, y \ge \mathbf{0}} \sum y_j \ge p$.

## 5. L1-Regularized Low-Degree Rational 4D Bellman Basis ($t = 3/4$)
- Using a compact $12$-term low-degree basis in $(x, \text{lb}_{x'}, d_a, \text{req}, r, a)$ with $\text{lb}_{x'} = \text{req} / \min(1, t + ra)$ and $\text{rem\_debt} = \max(0, 1 - a_{\text{prev}} x - d_a\,\text{lb}_{x'})$ under $\ell_1$ regularization ($\min \sum_e \xi_e + \lambda \sum_k |w_k|$) reduces out-of-sample violations across $10{,}000$ transitions from `112 / 10,000` down to `83` ($\lambda = 0.00$), `82` ($\lambda = 0.01$), `79` ($\lambda = 0.05$, worst OOS margin `-0.020252`), and `90` ($\lambda = 0.10$, `9 / 12` active weights, worst OOS margin `-0.018016`).
