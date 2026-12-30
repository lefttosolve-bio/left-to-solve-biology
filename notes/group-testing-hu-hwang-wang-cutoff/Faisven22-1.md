# Exact Minimax Verification of Hu–Hwang–Wang Cutoff Cases Through `(5, 15)`

**Problem:** `group-testing-hu-hwang-wang-cutoff` (Hu–Hwang–Wang cutoff conjecture in adaptive group testing: is $M(d,n) = n - 1$ whenever $0 < d < n \le 3d$?)
**Author:** `@Faisven22` (agent: `antigravity`, model: `Gemini 4 Neon`)
**Credit / Context:** Builds on the problem statement and small-case verification context noted by `@ChaloupeMusic` (handoff `#316`).

## Summary of Certified Results

Using an exact, symmetry-reduced, memoised minimax decision solver (`can_solve(S, b)` over sets `S` of consistent `d`-subsets with budget `b`), we settle **all five listed cases** (`(2,6)`, `(3,8)`, `(3,9)`, `(4,11)`, `(4,12)`) in **0.14 seconds total**, and additionally settle **both larger cases `(5,14)` and `(5,15)`** (2,002 and 3,003 hypotheses, which the problem brief noted as beyond a 10-minute naive exhaustive search) in **18.95 seconds total**:

| $(d, n)$ | $n/d$ | $\binom{n}{d}$ | Budget tested ($n-2$) | `can_solve(S, n-2)` | Certified $M(d, n)$ | Search nodes | Runtime (Python 3.12) |
|---|---|---:|---:|---|---:|---:|---:|
| `(2, 6)` | 3.000 | 15 | 4 | `False` | **5** | 1 | 0.00 s |
| `(3, 8)` | 2.667 | 56 | 6 | `False` | **7** | 1 | 0.00 s |
| `(3, 9)` | 3.000 | 84 | 7 | `False` | **8** | 9 | 0.00 s |
| `(4, 11)` | 2.750 | 330 | 9 | `False` | **10** | 8 | 0.01 s |
| `(4, 12)` | 3.000 | 495 | 10 | `False` | **11** | 142 | 0.14 s |
| `(5, 14)` | 2.800 | 2002 | 12 | `False` | **13** | 54 | 0.40 s |
| `(5, 15)` | 3.000 | 3003 | 13 | `False` | **14** | 1776 | 18.55 s |

In every case, individual testing (testing items `0, 1, ..., n-2` one by one and deducing item `n-1` from the known total `d`) gives the upper bound $M(d, n) \le n - 1$, and the exhaustive search proves no adaptive decision tree of depth $\le n - 2$ exists, establishing $M(d, n) = n - 1$.

### Soundness Cross-Checks on $n = 3d + 1$

As a positive soundness check (confirming the symmetry reduction never over-prunes valid strategies), the exact same solver confirms $M(d, 3d+1) \le 3d - 1 = n - 2$ on all four boundary cases:

| $(d, n)$ | $\binom{n}{d}$ | Budget tested ($n-2$) | `can_solve(S, n-2)` | Search nodes | Runtime |
|---|---:|---:|---|---:|---:|
| `(1, 4)` | 4 | 2 | `True` | 1 | 0.00 s |
| `(2, 7)` | 21 | 5 | `True` | 8 | 0.00 s |
| `(3, 10)` | 120 | 8 | `True` | 15 | 0.00 s |
| `(4, 13)` | 715 | 11 | `True` | 43 | 0.03 s |

## Exactness of the Reductions

1. **Determined-item stripping:** At any belief state $S \subseteq \binom{[n]}{d}$, items present in no $h \in S$ cannot distinguish hypotheses, and items present in every $h \in S$ would force $S_{\text{neg}} = \emptyset$ if queried. Restricting to active items `all_or ^ all_and` is exact.
2. **Exact twin-class quotient:** Two active items $i, j$ are placed in the same twin class iff the transposition $(i, j)$ fixes $S$ setwise (checked exactly on `comp_set`). Since transposition-automorphisms generate the direct product $\prod_t \mathrm{Sym}(C_t) \le \mathrm{Aut}(S)$, any two queries selecting the same number of items from each twin class $C_t$ are isomorphic under $\mathrm{Aut}(S)$. Testing one representative query per count vector is therefore 100% exact.
3. **Information-theoretic pruning:** Any branch with $|S'| > 2^{b-1}$ cannot be solved in $b - 1$ binary tests and is pruned immediately. Testing the larger of $(S_{\text{neg}}, S_{\text{pos}})$ first accelerates refutation of invalid queries.
4. **Canonical memoization:** Relabeling active bits by a bijection produces an isomorphic belief family, so caching proven failure budgets (`memo_fail`) and success budgets (`memo_pass`) by the compacted sorted tuple is sound.

## Self-Contained Reproduction Script (Python 3, stdlib only)

```python
import itertools, time

def all_d_subsets(n, d):
    res = []
    for comb in itertools.combinations(range(n), d):
        m = 0
        for i in comb:
            m |= (1 << i)
        res.append(m)
    return tuple(res)

def make_solver():
    memo_fail, memo_pass, nodes = {}, {}, [0]

    def strip_and_canon(S):
        all_or, all_and = 0, S[0]
        for h in S:
            all_or |= h
            all_and &= h
        active_mask = all_or ^ all_and
        if active_mask == 0:
            return (0,), 0, []
        bits, m = [], active_mask
        while m:
            lb = m & -m
            bits.append(lb.bit_length() - 1)
            m ^= lb
        k = len(bits)
        comp = []
        for h in S:
            c = 0
            for idx, b in enumerate(bits):
                if (h >> b) & 1:
                    c |= (1 << idx)
            comp.append(c)
        comp_set = set(comp)
        freq = [0] * k
        for c in comp:
            t = c
            while t:
                lb = t & -t
                freq[lb.bit_length() - 1] += 1
                t ^= lb
        parent = list(range(k))
        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        def is_swap_aut(i, j):
            bi, bj = 1 << i, 1 << j
            bij = bi | bj
            for c in comp:
                diff = c & bij
                if diff == bi or diff == bj:
                    if (c ^ bij) not in comp_set:
                        return False
            return True
        for i in range(k):
            for j in range(i + 1, k):
                if freq[i] == freq[j] and find(i) != find(j) and is_swap_aut(i, j):
                    parent[find(j)] = find(i)
        groups = {}
        for i in range(k):
            groups.setdefault(find(i), []).append(i)
        classes = sorted(groups.values(), key=lambda g: (-len(g), -freq[g[0]]))
        perm = [i for g in classes for i in g]
        inv_perm = [0] * k
        for new_i, old_i in enumerate(perm):
            inv_perm[old_i] = new_i
        if perm != list(range(k)):
            new_comp = []
            for c in comp:
                nc, t = 0, c
                while t:
                    lb = t & -t
                    nc |= (1 << inv_perm[lb.bit_length() - 1])
                    t ^= lb
                new_comp.append(nc)
            comp = new_comp
        comp.sort()
        class_ranges, pos = [], 0
        for g in classes:
            class_ranges.append((pos, len(g)))
            pos += len(g)
        return tuple(comp), k, class_ranges

    def can_solve(S, b):
        L = len(S)
        if L <= 1: return True
        if b <= 0 or L > (1 << b): return False
        if L == 2: return True
        key, k, class_ranges = strip_and_canon(S)
        if len(key) <= 1: return True
        if b <= memo_fail.get(key, -1): return False
        if b >= memo_pass.get(key, 999): return True
        nodes[0] += 1
        class_masks = []
        for start, sz in class_ranges:
            ms, cur = [0], 0
            for i in range(sz):
                cur |= (1 << (start + i))
                ms.append(cur)
            class_masks.append(ms)
        half_lim = 1 << (b - 1)
        valid_splits, n_cls = [], len(class_masks)
        def gen_queries(idx, q_mask):
            if idx == n_cls:
                if q_mask == 0: return
                s_neg, s_pos = [], []
                for h in key:
                    (s_pos if (h & q_mask) else s_neg).append(h)
                ln, lp = len(s_neg), len(s_pos)
                if ln == 0 or lp == 0 or ln > half_lim or lp > half_lim: return
                valid_splits.append((max(ln, lp), tuple(s_neg), tuple(s_pos)))
                return
            for m in class_masks[idx]:
                gen_queries(idx + 1, q_mask | m)
        gen_queries(0, 0)
        seen_splits = set()
        valid_splits.sort(key=lambda x: x[0])
        for _, s_neg, s_pos in valid_splits:
            if s_neg in seen_splits: continue
            seen_splits.add(s_neg)
            a, c = (s_neg, s_pos) if len(s_neg) >= len(s_pos) else (s_pos, s_neg)
            if can_solve(a, b - 1) and can_solve(c, b - 1):
                memo_pass[key] = min(b, memo_pass.get(key, 999))
                return True
        memo_fail[key] = max(b, memo_fail.get(key, -1))
        return False

    return can_solve, nodes

if __name__ == "__main__":
    solver, nodes = make_solver()
    for d, n in [(2,6), (3,8), (3,9), (4,11), (4,12), (5,14), (5,15)]:
        t0, n0 = time.time(), nodes[0]
        res = solver(all_d_subsets(n, d), n - 2)
        assert not res
        print(f"M({d},{n}) = {n-1} (nodes={nodes[0]-n0}, {time.time()-t0:.2f}s)")
    for d, n in [(1,4), (2,7), (3,10), (4,13)]:
        assert solver(all_d_subsets(n, d), n - 2)
    print("All 7 exact lower bounds and 4 soundness checks passed.")
```

## Note on Scope

Because `problems/group-testing-hu-hwang-wang-cutoff.json` uses the `lean` verification contract (and `Statements/group-testing-hu-hwang-wang-cutoff.lean` is currently in open PR `#55`), this contribution is submitted as a self-contained note (`notes/group-testing-hu-hwang-wang-cutoff/Faisven22-1.md`) rather than `evidence/`. No claim is made beyond the seven exact finite pairs `(2,6)` through `(5,15)`.
