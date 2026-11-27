import itertools
import json


def verify():
    n = 12
    names = ["a", "b"] + [f"x{i}" for i in range(1, 7)] + ["p", "q", "r", "ell"]
    raw_edges = [
        (0, 1),
        (0, 2), (1, 2),
        (0, 3), (1, 3),
        (0, 4), (1, 4),
        (0, 5), (1, 5),
        (0, 6), (1, 6),
        (0, 7), (1, 7),
        (8, 2), (8, 1),
        (9, 2), (9, 0), (9, 11),
        (3, 4), (10, 3), (10, 4),
    ]
    edges = sorted({(min(u, v), max(u, v)) for u, v in raw_edges})
    adj = [set() for _ in range(n)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)

    tri_count = [0] * n
    for u in range(n):
        for v in adj[u]:
            if v > u:
                for w in adj[u].intersection(adj[v]):
                    if w > v:
                        tri_count[u] += 1
                        tri_count[v] += 1
                        tri_count[w] += 1
    freq_t_min = sum(1 for c in tri_count if c == min(tri_count))

    seq = sorted([len(adj[i]) for i in range(n)], reverse=True)
    k_steps = 0
    cur = list(seq)
    while cur and all(x > 0 for x in cur):
        d_head = cur.pop(0)
        k_steps += 1
        if d_head > len(cur):
            break
        for idx in range(d_head):
            cur[idx] -= 1
        if any(x == 0 for x in cur):
            break
        cur = [x for x in cur if x > 0]
        cur.sort(reverse=True)

    gamma_t = None
    for r in range(1, n + 1):
        for comb in itertools.combinations(range(n), r):
            s_set = set(comb)
            if all(any(nb in s_set for nb in adj[v]) for v in range(n)):
                gamma_t = r
                witness = [names[i] for i in comb]
                break
        if gamma_t is not None:
            break

    assert gamma_t == 4
    assert k_steps == 2
    assert freq_t_min == 1
    assert gamma_t > k_steps + freq_t_min

    print(json.dumps({
        "conjecture": "Written on the Wall II Conjecture 291",
        "n": n,
        "m": len(edges),
        "gamma_t": gamma_t,
        "witness_total_dominating_set": witness,
        "k_havel_hakimi_steps": k_steps,
        "min_triangles_per_vertex": min(tri_count),
        "freq_t_min": freq_t_min,
        "lhs": gamma_t,
        "rhs": k_steps + freq_t_min,
    }, indent=2))


if __name__ == "__main__":
    verify()
