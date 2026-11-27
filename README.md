# Disproof of Written on the Wall II Conjecture 291

**Author:** Rohan Arun (Super Powers AI)

Written on the Wall II Conjecture 291 asserts that for every finite simple connected graph $G$ with $|V(G)| > 2$,
$$\gamma_t(G) \le k(G) + \operatorname{freq}(t_{\min})$$
where $\gamma_t(G)$ is the total domination number, $k(G)$ is the number of Havel–Hakimi steps until a zero appears, and $\operatorname{freq}(t_{\min})$ is the number of vertices attaining the minimum triangle count.

On the $12$-vertex, $21$-edge book-based graph $G_6$:
* $\gamma_t(G_6) = 4$ (verified exhaustively over all subsets; `{a, b, x2, q}` dominates all vertices and no $3$-vertex set dominates all vertices).
* $k(G_6) = 2$.
* Minimum triangle count is $0$ (attained uniquely at leaf $\ell$), so $\operatorname{freq}(t_{\min}) = 1$.
* $4 \le 2 + 1 = 3$ is false.

```bash
lean Counterexample.lean
python3 verify.py
```
