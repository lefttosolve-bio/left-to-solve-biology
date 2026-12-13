# Individual testing is minimax up to n = 3d for every d ≤ 6, and for d = 7 by one implementation: exact values by exhaustive search

Problem: https://lefttosolve.com/biology/p/group-testing-hu-hwang-wang-cutoff

## Result

With exactly d defectives among n items and adaptive pooled tests, let M(d,n) be the least worst-case number of tests that identifies the defective set.

- **M(d,n) = n − 1 for every 1 ≤ d ≤ 6 and every d < n ≤ 3d.** In particular M(5,15) = 14 and M(6,18) = 17. This is the whole Hu–Hwang–Wang range for these d, including the boundary n = 3d.
- **The same holds for d = 7** (so M(7,21) = 20), from one further search that has so far been run with my own code only (see "Status of each number").
- Just above the cutoff exactly one test is saved: M(d,3d+1) = 3d − 1 for d ≤ 7 and M(d,3d+2) = 3d for d ≤ 6.

This is a finite computer verification, not a proof for general d and not a Lean proof. It complements the notes on this problem that push the all-d ratio toward 2.70 (#92, #202) and the Lean formalization at 2.66 (#163): those concern ratios below log_{3/2} 3 ≈ 2.71, where the binomial bound works; the cases here sit at ratio exactly 3 for small d. The warm-up pairs of the problem page, (2,6), (3,8), (3,9), (4,11), (4,12), are included, and (5,14) agrees with #68.

Exact values (row d, columns n = d+1, …; the last two entries of each row are n = 3d+1 and n = 3d+2):

| d | M(d,n) for n = d+1, …, 3d+2 |
|---|---|
| 1 | 1 2 2 3 |
| 2 | 2 3 4 5 5 6 |
| 3 | 3 4 5 6 7 8 8 9 |
| 4 | 4 5 6 7 8 9 10 11 11 12 |
| 5 | 5 6 7 8 9 10 11 12 13 14 14 15 |
| 6 | 6 7 8 9 10 11 12 13 14 15 16 17 17 18 |
| 7 | 7 8 9 10 11 12 13 14 15 16 17 18 19 20 20 (n = 3d+2 not computed) |

Which of these the literature already has, I could not settle. The theorems I could read cover n ≤ 21d/8 for all d (Du–Hwang), n ≤ 43d/16 for d ≥ 193 (Leu–Lin–Weng) and ratios below log_{3/2} 3 for d large (Riccio–Colbourn); none of them reaches (5,14), (5,15), (6,16), (6,17), (6,18) or (7,19), (7,20), (7,21). I could not read Riccio–Colbourn's paper itself or Du and Hwang's book, where small cases may be tabulated, so I make no claim of priority.

## Method

**States.** After any history, the items of negative tests are removed and every positive test ("pool", restricted to the remaining items) must contain a defective. The possible defective sets are all d-subsets of the remaining items that meet every pool; call this family F and write V(F) for the least worst-case number of further tests. Items are grouped into cells by the set of pools they belong to; a state is d together with the cell sizes. M(d,n) = V(all d-subsets of n items).

**Reductions** (each leaves F unchanged up to renaming items):

- R1. A pool that contains another pool is dropped.
- R2. A pool with a single item fixes that item as defective: remove it, lower d by one, drop the pools containing it.
- R3. Items of one cell are interchangeable, so a test is given by how many items it takes from each cell. The search tries every such count vector.

**Bounds used to conclude "not solvable in h tests".**

- B1. A tree of height h has at most 2^h leaves, so |F| > 2^h is impossible.
- B2. If F′ ⊆ F then V(F′) ≤ V(F). Used in two ways: (a) fixing an item as defective gives a subfamily; (b) for nested tests S ⊆ S′, the positive side of S is contained in that of S′ and the negative side of S′ in that of S, so a failure on one side carries over to all larger, respectively smaller, tests.
- B3 (pair lemma). Let F be all d-subsets of R that meet every pool of a list, let x ≠ y lie in exactly the same pools, and let G be F with x fixed as defective (all (d−1)-subsets of R∖{x} meeting every pool that does not contain x). If |F| ≥ 2 then V(F) ≥ 1 + V(G).

For pure states B3 is the known inequality M(d,n) ≥ 1 + M(d−1,n−1); after a positive test on at least two items it is the positive-pool lemma used in #92 and #163 (credited there to Leu). Because the search depends on it, here is a proof.

*Proof of B3.* Let T be a tree of height H ≥ 1 that identifies every member of F. We solve G with at most H − 1 tests. View G on (R∖{x,y}) ∪ {w} with one new item w. A member E of G has two lifts to F, E[w→y] + x and E[w→x] + y; both lie in F because x and y lie in the same pools, and they coincide exactly when w ∈ E. Follow T. While the current query avoids x and y, ask it as it stands; its answer is the same for both lifts. At the first query that contains x or y, call x "the known defective" and y "w" if the query contains x, and the other way round otherwise. From then on the lift D is fixed: a query containing the known defective is answered "positive" without testing, and any other query is asked with w in place of the other item. The path followed is the path of T on D, so the leaf gives D and hence E. If a leaf is reached before any query touches {x,y}, both lifts follow the same path, so T outputs both, so they are equal and E is recovered. The number of tests used is the number of queries on the path that do not contain the known defective. If the path touches {x,y}, the first touching query is free, so at most H − 1 tests are used; the same holds if the path has fewer than H queries. There remains a path of H queries none of which touches {x,y}. Let u be the node before its last query q, and F_u the members of F consistent with the path to u; both children of u are leaves.

1. No member of F_u contains exactly one of x, y. If D ∈ F_u contains x and not y, then D − x + y is in F, is consistent with the path to u and answers q as D does, so both reach the same leaf, which contradicts the correctness of T.
2. If D ∈ F_u contains both x and y, every item z ∉ D lies in a negative query of the path to u. Otherwise D − x + z has d elements, meets every pool (y is still there), keeps every positive answer of the path (those queries avoid x) and every negative answer (z is in no negative query), so it lies in F_u and contains y but not x, against 1.

So F_u has at most one member containing x or y: the set of items in no negative query of the path. The true lift contains the known defective, so at u the strategy can output that set without asking q. Hence V(G) ≤ H − 1. ∎

**Bounds used to conclude "solvable in h tests".** Only explicit strategies: trees found by the search, testing r − 1 of r items one at a time, and a table of nested strategies (test a group; if it is positive, split inside it).

**The search.** For a state and a budget h: return "no" if B1 or B3/B2(a) (applied recursively, with exact values for pure states) already exceed h; otherwise list every test whose two sides both fit in 2^(h−1), most balanced first, and look for one whose two sides are both solvable in h − 1; B2(b) skips tests dominated by an earlier failure. Results are stored per state as an interval [lower, upper] for V.

**Why n = 3d needs so little.** By B3 at the root, a first test on two or more items costs at least 2 + M(d−1,n−1), and a first test on one item at least 1 + max(M(d,n−1), M(d−1,n−1)). Given the range for d − 1 defectives, this gives M(d,n) = n − 1 at once for n ≤ 3d − 2; n = 3d − 1 needs in addition M(d−1,3d−2) ≥ 3d − 4, and n = 3d needs M(d−1,3d−1) ≥ 3d − 3. With d′ = d − 1 these are two exact values just above the cutoff, M(d′,3d′+1) = 3d′ − 1 and M(d′,3d′+2) = 3d′, and that is where the search is spent: the second takes about a hundred search nodes for d′ = 4, a few hundred for d′ = 5 and about 31,000 for d′ = 6. (Leu's 2008 paper gives equivalent forms of the conjecture; I could only read its abstract, so I do not know whether this reduction is among them.)

## Checks

1. A brute-force reference with no symmetry and no lemma (explicit families, every subset as a test) gives M(d,n) for all d < n ≤ 10. The solver agrees on all 45 pairs in every mode.
2. With R1–R3 and B1 only (`--plain`), the solver agrees with the full mode on all 60 pairs with d ≤ 5 and n ≤ 15, including M(5,15) = 14.
3. With R1–R3, B1 and B2(b) only (`--b2b`): 13 tests do not suffice for (5,15), 14 not for (5,17), 16 not for (6,18).
4. An independent referee pass (a second agent session that wrote its own two solvers before reading this code) confirmed every value with n ≤ 13 by counting and exhaustion alone, M(5,15) = 14 and M(5,16) = 14 likewise, M(5,17) = 15 and M(6,17) = 16 with B2(b), and M(6,18) = 17 and M(6,19) = 17 with B3. It tested B3 by brute force on 4,081 random small instances with no violation (and found violations once the same-pools hypothesis was dropped), and compared this code state by state with brute force on 800 random states with no mismatch.

## Status of each number

- d ≤ 5, all n ≤ 17: confirmed by independent code without B3.
- (6,16), (6,17): confirmed by independent code without B3.
- (6,18), (6,19): confirmed by independent code with B3; without B3 only by this code (check 3), since the independent solver did not finish within its ten-minute limit.
- (6,20) and all of d = 7: this code only (C++ build of the same algorithm, 30,999 nodes, about ten minutes, three runs with identical counts); a replay with the Python version below was started and not finished. They rest on B3.

## A remark on the main target

The problem page asks for an explicit constant c > 21/8 valid for every d ≥ 1. As a statement on paper this already follows from the two theorems it cites: Du–Hwang gives n ≤ 21d/8 for all d, Leu–Lin–Weng gives n ≤ 43d/16 for d ≥ 193, and for d ≤ 192 no integer n lies strictly between 21d/8 and (21/8 + 1/1600)d. So c = 21/8 + 1/1600 works. A Lean proof of the existential statement would be a formalization of known results (a real one, since it needs those theorems in Lean), while the open content is the conjecture itself, c = 3, or an explicit larger c.

## Replay

Save the block below as `run.py` (Python 3, standard library only).

- `python3 run.py` recomputes the table for d ≤ 6 (without (6,20)) and checks M(d,n) = n − 1 for all n ≤ 3d: about 2 seconds.
- `python3 run.py --plain 5,15` and `python3 run.py --b2b 5,17 6,18` repeat checks 2 and 3 (the last takes several minutes).
- `python3 run.py 6,20 7,21` repeats the d = 7 step (not timed; my estimate is more than an hour. The C++ source that does it in about ten minutes is appended).

Prepared with Claude (claude-fable-5-2) in a Cowork session; references: Hu, Hwang and Wang, SIAM J. Alg. Disc. Meth. 2 (1981); Scheidweiler and Triesch, arXiv:2012.02630; Leu, Lin and Weng, Ars Combin. 64 (2002); Leu, ANZIAM J. 49 (2008).

```python
"""Exact minimax number of tests M(d,n) in adaptive group testing with exactly d defectives
among n items (a test is any set of items and is positive iff it contains a defective).

Standard library only.  `python3 run.py` recomputes M(d,n) for 1 <= d <= 6 and d < n <= 3d+2
(except (6,20), which takes much longer) and checks M(d,n) = n-1 for every n <= 3d (the
Hu-Hwang-Wang range).  `python3 run.py d,n ...` computes single values.

A state (d, cells) stands for the family F of all d-subsets of the remaining items that meet
every positive pool; cells = ((mask, count), ...) groups the remaining items by the set of
positive pools they belong to.  V(F) = least worst-case number of further tests.

Reductions (each keeps F up to renaming of items):
  R1 a positive pool containing another positive pool is dropped;
  R2 a positive pool with exactly one item fixes that item as defective;
  R3 a test is described by how many items it takes from each cell.
"Impossible in h tests" is only ever concluded from:
  B1 a tree of height h has at most 2^h leaves;
  B2 V(F') <= V(F) for F' a subfamily of F (fixing an item as defective; nested tests);
  B3 (pair lemma) if two distinct items lie in exactly the same positive pools and |F| >= 2,
     then V(F) >= 1 + V(G), where G is F after fixing one of the two as defective;
  and exhaustion of all tests (R3).
"Possible in h tests" is only ever concluded from an explicit strategy: one found by the
search, or a nested strategy (table U below).
Switches (for cross-checks; the answers must not change):
  --plain  R1-R3 and B1 only: no B3, no nested table, no B2 shortcut;
  --b2b    R1-R3, B1 and the nested-test form of B2 only: no B3, no nested table.
"""
import sys
from functools import lru_cache
from itertools import permutations, product
from math import comb

sys.setrecursionlimit(100000)
PLAIN = '--plain' in sys.argv
B2B = '--b2b' in sys.argv
USE_B3 = USE_U = USE_QUICK = not (PLAIN or B2B)
USE_DOM = not PLAIN


def rebuild(cells, keep):
    out = {}
    for mask, cnt in cells:
        if cnt > 0:
            nm = 0
            for b, j in enumerate(keep):
                if (mask >> j) & 1:
                    nm |= 1 << b
            out[nm] = out.get(nm, 0) + cnt
    return sorted(out.items())


@lru_cache(maxsize=None)
def normalize(d, k, cells):
    """Canonical form of a state, or None if no d-subset is consistent."""
    cells = rebuild(cells, range(k))
    while True:
        if d < 0:
            return None
        sup = []
        for j in range(k):
            s = frozenset(i for i, (m, _) in enumerate(cells) if (m >> j) & 1)
            if not s:
                return None
            sup.append(s)
        forced = None
        for s in sup:
            if len(s) == 1:
                (i,) = s
                if cells[i][1] == 1:
                    forced = i
                    break
        if forced is not None:
            fm = cells[forced][0]
            cells[forced] = (fm, 0)
            d -= 1
            keep = [j for j in range(k) if not (fm >> j) & 1]
        else:
            keep = [j for j in range(k)
                    if not any(i != j and sup[i] <= sup[j] and (sup[i] != sup[j] or i < j) for i in range(k))]
            if len(keep) == k:
                break
        cells = rebuild(cells, keep)
        k = len(keep)
    if d > sum(c for _, c in cells):
        return None
    if k >= 2:
        size = [sum(c for m, c in cells if (m >> j) & 1) for j in range(k)]
        key = [(size[j], tuple(sorted(sum(c for m, c in cells if (m >> i) & 1 and (m >> j) & 1) for i in range(k))))
               for j in range(k)]
        order = sorted(range(k), key=lambda j: key[j])
        groups, i = [], 0
        while i < k:
            j = i
            while j < k and key[order[j]] == key[order[i]]:
                j += 1
            groups.append(sorted(order[i:j]))
            i = j
        nperm = 1
        for g in groups:
            for q in range(2, len(g) + 1):
                nperm *= q
        if nperm > 720:
            perms = [order]
        else:
            perms = [sum((list(p) for p in ps), []) for ps in product(*(permutations(g) for g in groups))]
        cells = min(rebuild(cells, perm) for perm in perms)
    return d, k, tuple(cells)


@lru_cache(maxsize=None)
def types_of(state):
    """All ways to distribute the d defectives over the cells so that every pool is met."""
    d, k, cells = state
    full = (1 << k) - 1
    out, cur = [], [0] * len(cells)
    rest = [sum(c for _, c in cells[q + 1:]) for q in range(len(cells))]

    def gen(q, left, cov):
        if q == len(cells):
            if left == 0 and cov == full:
                out.append(tuple(cur))
            return
        m, c = cells[q]
        for x in range(max(0, left - rest[q]), min(c, left) + 1):
            cur[q] = x
            gen(q + 1, left - x, cov | m if x else cov)
        cur[q] = 0

    gen(0, d, 0)
    return tuple(out)


@lru_cache(maxsize=None)
def count(state):
    d, k, cells = state
    total = 0
    for t in types_of(state):
        w = 1
        for (m, c), x in zip(cells, t):
            w *= comb(c, x)
        total += w
    return total


def fix_cell(state, i):
    """The state after fixing one item of cell i as defective (None if inconsistent)."""
    d, k, cells = state
    fm = cells[i][0]
    cells2 = list(cells)
    cells2[i] = (fm, cells[i][1] - 1)
    keep = [j for j in range(k) if not (fm >> j) & 1]
    if d - 1 < 0:
        return None
    return normalize(d - 1, len(keep), tuple(rebuild(cells2, keep)))


# nested strategies: U[d][n][s] tests suffice for d defectives among n items when a group of
# s items is known to contain a defective (s = 0: nothing known)
NMAX = 24
U = [[[0] * (NMAX + 1) for _ in range(NMAX + 1)] for _ in range(NMAX + 1)]
for n in range(NMAX + 1):
    for d in range(n + 1):
        for s in range(n + 1):
            U[d][n][s] = 0 if d in (0, n) else (U[d - 1][n - 1][0] if s == 1 else n - 1)
        if d in (0, n):
            continue
        for s in range(2, n + 1):          # test x items of the group known to hold a defective
            best = U[d][n][s]
            for x in range(1, s):
                if n - x >= d:
                    pos = U[d - 1][n - 1][0] if x == 1 else U[d][n][x]
                    best = min(best, 1 + max(pos, U[d][n - x][s - x]))
            U[d][n][s] = best
        best = U[d][n][0]                  # nothing known: test a group of x items
        for x in range(1, n):
            if n - x >= d:
                pos = U[d - 1][n - 1][0] if x == 1 else U[d][n][x]
                best = min(best, 1 + max(U[d][n - x][0], pos))
        U[d][n][0] = best

MEMO = {}      # state -> [lo, hi] with lo <= V <= hi
LBC = {}       # state -> (lower bound, epoch)
EPOCH = 0
NODES = 0


def info(total):
    return (total - 1).bit_length()


def lb_only(state):
    """Lower bound on V from B1-B3 and bounds already recorded; never searches."""
    total = count(state)
    if total <= 1:
        return 0
    hit = LBC.get(state)
    if hit and hit[1] == EPOCH:
        return hit[0]
    lb = info(total)
    if state in MEMO:
        lb = max(lb, MEMO[state][0])
    if USE_B3:
        for i, (m, c) in enumerate(state[2]):
            g = fix_cell(state, i)
            if g is not None:
                lb = max(lb, lb_only(g) + (1 if c >= 2 else 0))
    LBC[state] = (lb, EPOCH)
    return lb


def quick_fail(state, h):
    total = count(state)
    if total <= 1:
        return False
    if h <= 0 or total > (1 << h):
        return True
    if state in MEMO and h < MEMO[state][0]:
        return True
    return lb_only(state) > h


def solvable(state, h):
    """True iff the state can be solved with at most h further tests."""
    global NODES, EPOCH
    total = count(state)
    if total <= 1:
        return True
    if h <= 0 or total > (1 << h):
        return False
    d, k, cells = state
    r = sum(c for _, c in cells)
    rec = MEMO.get(state)
    if rec is None:
        hi = r - 1
        if USE_U and r <= NMAX:
            if k == 0:
                hi = min(hi, U[d][r][0])
            elif k == 1:
                hi = min(hi, U[d][r][sum(c for m, c in cells if m & 1)])
        rec = MEMO[state] = [info(total), hi]
    if h >= rec[1]:
        return True
    if h < rec[0]:
        return False

    def fail():
        global EPOCH
        if rec[0] < h + 1:
            rec[0] = h + 1
            if k == 0:
                EPOCH += 1
        return False

    if USE_B3:
        for i, (m, c) in enumerate(cells):
            g = fix_cell(state, i)
            if g is None:
                continue
            bonus = 1 if c >= 2 else 0
            if g[1] == 0:
                if not solvable(g, h - bonus):
                    return fail()
            elif lb_only(g) + bonus > h:
                return fail()
    NODES += 1
    cap = 1 << (h - 1)
    nz = len(cells)
    types = types_of(state)
    T = len(types)
    suf = [[1] * (nz + 1) for _ in range(T)]
    zs = [[True] * (nz + 1) for _ in range(T)]
    for t in range(T):
        for q in range(nz - 1, -1, -1):
            suf[t][q] = suf[t][q + 1] * comb(cells[q][1], types[t][q])
            zs[t][q] = zs[t][q + 1] and types[t][q] == 0
    cands, cs = [], [0] * nz

    def rec_tests(q, w):
        cur = sum(w[t] * suf[t][q] for t in range(T) if w[t])
        if q == nz:
            if 0 < cur < total and cur <= cap and total - cur <= cap:
                cands.append((max(cur, total - cur), cur, tuple(cs)))
            return
        if cur == 0 or total - cur > cap:          # a larger test only lowers the negative count
            return
        if sum(w[t] for t in range(T) if zs[t][q]) > cap:   # even the largest extension leaves too many
            return
        for c in range(cells[q][1] + 1):
            cs[q] = c
            left = cells[q][1] - c
            rec_tests(q + 1, [w[t] * comb(left, types[t][q]) if w[t] else 0 for t in range(T)])
        cs[q] = 0

    rec_tests(0, [1] * T)
    cands.sort(key=lambda x: x[0])
    fail_pos, fail_neg = [], []
    for _, cn, c in cands:
        if USE_DOM and (any(all(f[q] <= c[q] for q in range(nz)) for f in fail_pos) or
                        any(all(c[q] <= f[q] for q in range(nz)) for f in fail_neg)):
            continue
        neg_cells = tuple((m, x - y) for (m, x), y in zip(cells, c))
        pos_cells = neg_cells + tuple((m | (1 << k), y) for (m, x), y in zip(cells, c) if y)
        nn = normalize(d, k, neg_cells)
        pn = normalize(d, k + 1, pos_cells)
        assert nn is not None and pn is not None and count(nn) == cn and count(pn) == total - cn
        if USE_QUICK:
            if quick_fail(nn, h - 1):
                fail_neg.append(c)
                continue
            if quick_fail(pn, h - 1):
                fail_pos.append(c)
                continue
        neg_first = cn >= total - cn
        a1 = solvable(nn if neg_first else pn, h - 1)
        if a1 and solvable(pn if neg_first else nn, h - 1):
            rec[1] = min(rec[1], h)
            return True
        if (not a1) == neg_first:
            fail_neg.append(c)
        else:
            fail_pos.append(c)
    return fail()


def pure(d, n):
    return (d, 0, ((0, n),))


def M(d, n):
    if d <= 0 or d >= n:
        return 0
    h = info(comb(n, d))
    while not solvable(pure(d, n), h):
        h += 1
    return h


if __name__ == '__main__':
    import json
    import time
    t0 = time.time()
    pairs = [a for a in sys.argv[1:] if ',' in a]
    if pairs:
        for a in pairs:
            d, n = map(int, a.split(','))
            print(json.dumps(dict(d=d, n=n, M=M(d, n), nodes=NODES, seconds=round(time.time() - t0, 2))), flush=True)
        sys.exit(0)
    DMAX = 6
    ok = True
    for d in range(1, DMAX + 1):
        row = []
        top = 3 * d + 2 if d < DMAX else 3 * d + 1
        for n in range(d + 1, top + 1):
            v = M(d, n)
            row.append(v)
            if n <= 3 * d and v != n - 1:
                ok = False
        print(json.dumps(dict(d=d, n_from=d + 1, n_to=top, M=row, seconds=round(time.time() - t0, 2))), flush=True)
    print(json.dumps(dict(claim='M(d,n) = n-1 for all 1 <= d <= %d and d < n <= 3d' % DMAX, holds=ok,
                          nodes=NODES, seconds=round(time.time() - t0, 2))))
```

The C++ build used for the (6,20) step (`g++ -O2 -std=c++17 -o gt gt.cpp`, then `./gt 4,13 4,14 5,15 5,16 5,17,14 6,16 6,17 6,18 6,19 6,20,17 6,20 7,19 7,20 7,21`):

```cpp
// Exact minimax search for adaptive group testing: exactly d defectives among n items.
// A test is any set of items; it is positive iff it contains a defective.
//
// State of knowledge: items of negative tests are removed; each positive pool must contain a
// defective; remaining items are grouped into cells by membership in the positive pools.
// A state is (d, cells) and stands for the family F of all d-subsets of the remaining items
// that meet every positive pool.  V(F) = least worst-case number of further tests.
//
// Reductions (each keeps F up to renaming of items):
//   R1 a positive pool containing another positive pool is dropped;
//   R2 a positive pool with exactly one item fixes that item as defective;
//   R3 a test is described by how many items it takes from each cell.
// Bounds used to answer "not solvable in h tests":
//   B1 a tree of height h has at most 2^h leaves;
//   B2 V is monotone under passing to a subfamily (fix one item as defective);
//   B3 (pair lemma) if two distinct items lie in exactly the same positive pools and |F| >= 2,
//      then V(F) >= 1 + V(G), G = the state after fixing one of them as defective.
// Bound used to answer "solvable": explicit nested strategies (table U) and explicit trees
// found by the search.
#include <bits/stdc++.h>
using namespace std;
typedef unsigned long long u64;
typedef __int128 i128;

static const int NMAX = 64;
static u64 C[NMAX + 1][NMAX + 1];
static bool USE_B3 = true, USE_U = true, USE_DOM = true, USE_QUICK = true;
static u64 NODES = 0, EPOCH = 0;
static int DEPTH = 0; static bool PROGRESS = false;
static chrono::steady_clock::time_point T0;

struct St { int d; int k; vector<pair<u64,int>> c; };

static int itemsOf(const St& s) { int r = 0; for (auto& p : s.c) r += p.second; return r; }

static u64 countFam(const St& s) {
    int d = s.d;
    if (d < 0) return 0;
    if (s.k == 0) { int r = itemsOf(s); return d <= r ? C[r][d] : 0; }
    if (s.k <= 6) {
        i128 total = 0;
        for (u64 J = 0; J < (1ULL << s.k); J++) {
            int avail = 0;
            for (auto& p : s.c) if (!(p.first & J)) avail += p.second;
            i128 term = (d <= avail) ? (i128)C[avail][d] : 0;
            if (__builtin_popcountll(J) & 1) total -= term; else total += term;
        }
        return (u64)total;
    }
    // DP over cells: (set of pools already met) -> number of ways with j items chosen
    map<u64, vector<u64>> cur; cur[0] = vector<u64>(d + 1, 0); cur[0][0] = 1;
    for (auto& p : s.c) {
        map<u64, vector<u64>> nxt;
        for (auto& e : cur) {
            for (int j = 0; j <= d; j++) if (e.second[j]) {
                for (int i = 0; i <= p.second && j + i <= d; i++) {
                    u64 cov = i ? (e.first | p.first) : e.first;
                    auto& v = nxt[cov]; if (v.empty()) v.assign(d + 1, 0);
                    v[j + i] += e.second[j] * C[p.second][i];
                }
            }
        }
        cur.swap(nxt);
    }
    u64 full = (s.k >= 64) ? ~0ULL : ((1ULL << s.k) - 1);
    auto it = cur.find(full);
    return it == cur.end() ? 0 : it->second[d];
}

static void rebuild(St& s, const vector<int>& keep) {
    vector<pair<u64,int>> nw;
    for (auto& p : s.c) if (p.second > 0) {
        u64 nm = 0;
        for (size_t b = 0; b < keep.size(); b++) if ((p.first >> keep[b]) & 1) nm |= 1ULL << b;
        nw.push_back({nm, p.second});
    }
    sort(nw.begin(), nw.end());
    vector<pair<u64,int>> mg;
    for (auto& p : nw) { if (!mg.empty() && mg.back().first == p.first) mg.back().second += p.second; else mg.push_back(p); }
    s.c.swap(mg); s.k = keep.size();
}

// returns false if no d-subset is consistent
static bool normalize(St& s) {
    { vector<int> all(s.k); iota(all.begin(), all.end(), 0); rebuild(s, all); }
    while (true) {
        if (s.d < 0) return false;
        int k = s.k, nz = s.c.size();
        if (nz > 62 || k > 62) { fprintf(stderr, "state too large\n"); exit(3); }
        vector<u64> sup(k, 0);
        for (int j = 0; j < k; j++) {
            for (int i = 0; i < nz; i++) if ((s.c[i].first >> j) & 1) sup[j] |= 1ULL << i;
            if (!sup[j]) return false;
        }
        int forced = -1;
        for (int j = 0; j < k && forced < 0; j++)
            if (__builtin_popcountll(sup[j]) == 1) { int i = __builtin_ctzll(sup[j]); if (s.c[i].second == 1) forced = i; }
        vector<int> keep;
        if (forced >= 0) {
            u64 fm = s.c[forced].first;
            s.c[forced].second = 0; s.d -= 1;
            for (int j = 0; j < k; j++) if (!((fm >> j) & 1)) keep.push_back(j);
        } else {
            for (int j = 0; j < k; j++) {
                bool red = false;
                for (int i = 0; i < k && !red; i++) {
                    if (i == j) continue;
                    bool sub = (sup[i] & ~sup[j]) == 0;
                    if (sub && (sup[i] != sup[j] || i < j)) red = true;
                }
                if (!red) keep.push_back(j);
            }
            if ((int)keep.size() == k) break;
        }
        rebuild(s, keep);
    }
    int r = itemsOf(s);
    if (s.d > r) return false;
    int k = s.k, nz = s.c.size();
    if (k >= 2) {
        vector<int> psize(k, 0);
        vector<vector<int>> inter(k, vector<int>(k, 0));
        for (auto& p : s.c) for (int i = 0; i < k; i++) if ((p.first >> i) & 1) {
            psize[i] += p.second;
            for (int j = 0; j < k; j++) if ((p.first >> j) & 1) inter[i][j] += p.second;
        }
        vector<pair<int, vector<int>>> keyf(k);
        for (int j = 0; j < k; j++) { auto v = inter[j]; sort(v.begin(), v.end()); keyf[j] = {psize[j], v}; }
        vector<int> order(k); iota(order.begin(), order.end(), 0);
        stable_sort(order.begin(), order.end(), [&](int a, int b) { return keyf[a] < keyf[b]; });
        vector<pair<int,int>> groups;
        for (int i = 0; i < k;) { int j = i; while (j < k && keyf[order[j]] == keyf[order[i]]) j++; groups.push_back({i, j}); i = j; }
        double nperm = 1;
        for (auto& g : groups) for (int q = 2; q <= g.second - g.first; q++) nperm *= q;
        vector<pair<u64,int>> best; bool have = false;
        auto apply = [&](const vector<int>& perm) {
            vector<pair<u64,int>> nw; nw.reserve(nz);
            for (auto& p : s.c) { u64 nm = 0; for (int b = 0; b < k; b++) if ((p.first >> perm[b]) & 1) nm |= 1ULL << b; nw.push_back({nm, p.second}); }
            sort(nw.begin(), nw.end());
            if (!have || nw < best) { best = nw; have = true; }
        };
        if (nperm > 720) apply(order);
        else {
            vector<int> perm = order;
            function<void(size_t)> rec = [&](size_t gi) {
                if (gi == groups.size()) { apply(perm); return; }
                auto g = groups[gi];
                sort(perm.begin() + g.first, perm.begin() + g.second);
                do { rec(gi + 1); } while (next_permutation(perm.begin() + g.first, perm.begin() + g.second));
            };
            rec(0);
        }
        s.c = best;
    }
    return true;
}

static string keyOf(const St& s) {
    string k; k.reserve(2 + s.c.size() * 9);
    k.push_back((char)s.d); k.push_back((char)s.k);
    for (auto& p : s.c) { k.append((const char*)&p.first, 8); k.push_back((char)p.second); }
    return k;
}

// ---- explicit nested strategies: U[d][n][s] = tests sufficient for d defectives among n items
// when a group of s items is known to contain a defective (s = 0: nothing known).
static int U[24][NMAX + 1][NMAX + 1];
static void buildU(int dmax, int nmax) {
    for (int n = 0; n <= nmax; n++) for (int d = 0; d <= dmax && d <= n; d++) {
        for (int s = 0; s <= n; s++) {
            int& u = U[d][n][s];
            if (d == 0 || d == n) { u = 0; continue; }
            if (s == 1) { u = U[d - 1][n - 1][0]; continue; }
            int best = n - 1;       // individual testing
            if (s == 0) {
                for (int x = 1; x <= n; x++) {
                    // negative: (d, n-x, 0) possible only if n-x >= d ; positive: (d, n, x)
                    if (x == n) continue;                    // useless test
                    if (n - x < d) continue;                 // always positive: useless
                    int pos = (x == 1) ? U[d - 1][n - 1][0] : -1;
                    if (pos < 0) continue;                   // U[d][n][x] for x >= 2 is filled below (needs s loop order)
                    best = min(best, 1 + max(U[d][n - x][0], pos));
                }
            }
            u = best;
        }
        // second pass with full recurrences (states with s >= 2 depend on smaller s and smaller n)
        for (int rep = 0; rep < 2; rep++) {
            for (int s = 2; s <= n; s++) {
                int best = U[d][n][s];
                for (int x = 1; x < s; x++) {
                    // test x items of the contaminated group: positive -> (d,n,x); negative -> (d,n-x,s-x)
                    if (n - x < d) continue;
                    int pos = (x == 1) ? U[d - 1][n - 1][0] : U[d][n][x];
                    best = min(best, 1 + max(pos, U[d][n - x][s - x]));
                }
                U[d][n][s] = best;
            }
            int best = U[d][n][0];
            for (int x = 1; x < n; x++) {
                if (n - x < d) continue;
                int pos = (x == 1) ? U[d - 1][n - 1][0] : U[d][n][x];
                best = min(best, 1 + max(U[d][n - x][0], pos));
            }
            U[d][n][0] = best;
        }
    }
}

struct Rec { int lo, hi; };
static unordered_map<string, Rec> MEMO;
static unordered_map<string, pair<int, u64>> LBC;

static int infoBound(u64 total) { int lo = 0; while (lo < 63 && (1ULL << lo) < total) lo++; return lo; }

static bool fixCell(const St& s, int i, St& g) {
    u64 fm = s.c[i].first;
    g.d = s.d - 1; g.k = s.k; g.c = s.c; g.c[i].second -= 1;
    vector<int> keep; for (int j = 0; j < s.k; j++) if (!((fm >> j) & 1)) keep.push_back(j);
    rebuild(g, keep);
    if (g.d < 0) return false;
    return normalize(g);
}

// lower bound from B1, B2, B3 and lower bounds already recorded; never searches
static int lbOnly(const St& s) {
    u64 total = countFam(s);
    if (total <= 1) return 0;
    string key = keyOf(s);
    auto it = LBC.find(key);
    if (it != LBC.end() && it->second.second == EPOCH) return it->second.first;
    int lb = infoBound(total);
    auto mi = MEMO.find(key);
    if (mi != MEMO.end()) lb = max(lb, mi->second.lo);
    if (USE_B3) for (size_t i = 0; i < s.c.size(); i++) {
        St g; if (!fixCell(s, i, g)) continue;
        int bonus = s.c[i].second >= 2 ? 1 : 0;
        lb = max(lb, lbOnly(g) + bonus);
    }
    LBC[key] = {lb, EPOCH};
    return lb;
}

// true only if the state is already known to need more than h tests (no search)
static bool quickFail(const St& s, int h) {
    u64 total = countFam(s);
    if (total <= 1) return false;
    if (h <= 0 || (h < 63 && total > (1ULL << h))) return true;
    auto it = MEMO.find(keyOf(s));
    if (it != MEMO.end() && h < it->second.lo) return true;
    return lbOnly(s) > h;
}

static bool solvable(const St& s, int h) {
    u64 total = countFam(s);
    if (total <= 1) return true;
    if (h <= 0 || (h < 63 && total > (1ULL << h))) return false;
    string key = keyOf(s);
    int r = itemsOf(s);
    auto it = MEMO.find(key);
    if (it == MEMO.end()) {
        int hi = r - 1;
        if (USE_U && s.d < 24) {
            if (s.k == 0) hi = min(hi, U[s.d][r][0]);
            else if (s.k == 1) { int ps = 0; for (auto& p : s.c) if (p.first & 1) ps += p.second; hi = min(hi, U[s.d][r][ps]); }
        }
        it = MEMO.emplace(key, Rec{infoBound(total), hi}).first;
    }
    if (h >= it->second.hi) return true;
    if (h < it->second.lo) return false;
    auto fail = [&]() { auto& rec = MEMO[key]; if (rec.lo < h + 1) { rec.lo = h + 1; if (s.k == 0) EPOCH++; } return false; };
    if (USE_B3) {
        for (size_t i = 0; i < s.c.size(); i++) {
            St g; if (!fixCell(s, i, g)) continue;
            int bonus = s.c[i].second >= 2 ? 1 : 0;
            if (g.k == 0) { if (!solvable(g, h - bonus)) return fail(); }
            else if (lbOnly(g) + bonus > h) return fail();
        }
    }
    NODES++;
    if (PROGRESS && NODES % 2000 == 0) { fprintf(stderr, "nodes %llu memo %zu t %.0fs\n", NODES, MEMO.size(), chrono::duration<double>(chrono::steady_clock::now() - T0).count()); }
    u64 cap = 1ULL << (h - 1);
    int nz = s.c.size();
    struct Cand { u64 mx, cn; vector<int> cs; };
    vector<Cand> cands;
    // "types": how many defectives each cell holds, over all consistent d-subsets
    vector<vector<int>> types;
    {
        u64 full = (s.k >= 64) ? ~0ULL : ((1ULL << s.k) - 1);
        vector<int> j(nz, 0);
        function<void(int, int, u64)> gen = [&](int q, int left, u64 cov) {
            if (q == nz) { if (left == 0 && cov == full) types.push_back(j); return; }
            int rest = 0; for (int q2 = q + 1; q2 < nz; q2++) rest += s.c[q2].second;
            for (int x = max(0, left - rest); x <= s.c[q].second && x <= left; x++) { j[q] = x; gen(q + 1, left - x, x ? (cov | s.c[q].first) : cov); }
            j[q] = 0;
        };
        gen(0, s.d, 0);
    }
    size_t T = types.size();
    bool useIE = s.k <= 12 && (1ULL << s.k) <= T;
    vector<int> cs(nz, 0);
    if (useIE) {
        // inclusion-exclusion over sets J of pools; av[J] = untested items lying in no pool of J
        int nJ = 1 << s.k;
        vector<int> avail(nJ, 0), sgn(nJ);
        vector<vector<int>> rem(nz + 1, vector<int>(nJ, 0));   // rem[q][J]: items of cells q.. in no pool of J
        for (int J = 0; J < nJ; J++) {
            sgn[J] = (__builtin_popcount(J) & 1) ? -1 : 1;
            for (auto& p : s.c) if (!(p.first & (u64)J)) avail[J] += p.second;
            for (int q = nz - 1; q >= 0; q--) rem[q][J] = rem[q + 1][J] + ((s.c[q].first & (u64)J) ? 0 : s.c[q].second);
        }
        auto negCount = [&](const vector<int>& av, const vector<int>* minus) {
            i128 t = 0;
            for (int J = 0; J < nJ; J++) { int a = av[J] - (minus ? (*minus)[J] : 0); if (a >= s.d) { if (sgn[J] > 0) t += (i128)C[a][s.d]; else t -= (i128)C[a][s.d]; } }
            return (u64)t;
        };
        function<void(int, vector<int>&)> rec = [&](int q, vector<int>& av) {
            u64 cur = negCount(av, nullptr);                 // negative count if nothing more is taken
            if (q == nz) {
                if (cur == 0 || cur == total || cur > cap || total - cur > cap) return;
                cands.push_back({max(cur, total - cur), cur, cs});
                return;
            }
            if (cur == 0 || total - cur > cap) return;       // taking more only lowers the negative count
            if (negCount(av, &rem[q]) > cap) return;         // even taking everything left leaves too many
            vector<int> av2 = av;
            for (int c = 0; c <= s.c[q].second; c++) {
                cs[q] = c;
                if (c > 0) for (int J = 0; J < nJ; J++) if (!(s.c[q].first & (u64)J)) av2[J] -= 1;
                rec(q + 1, av2);
            }
            cs[q] = 0;
        };
        rec(0, avail);
    } else {
        // weights per type: number of ways to place the defectives avoiding the tested items
        vector<vector<u64>> suf(T, vector<u64>(nz + 1, 1));
        vector<vector<char>> zs(T, vector<char>(nz + 1, 1));
        for (size_t t = 0; t < T; t++) for (int q = nz - 1; q >= 0; q--) {
            suf[t][q] = suf[t][q + 1] * C[s.c[q].second][types[t][q]];
            zs[t][q] = zs[t][q + 1] && types[t][q] == 0;
        }
        { u64 chk = 0; for (size_t t = 0; t < T; t++) chk += suf[t][0]; if (chk != total) { fprintf(stderr, "type count mismatch\n"); exit(4); } }
        function<void(int, vector<u64>&)> rec = [&](int q, vector<u64>& w) {
            u64 cur = 0, low = 0;
            for (size_t t = 0; t < T; t++) if (w[t]) { cur += w[t] * suf[t][q]; if (zs[t][q]) low += w[t]; }
            if (q == nz) {
                if (cur == 0 || cur == total || cur > cap || total - cur > cap) return;
                cands.push_back({max(cur, total - cur), cur, cs});
                return;
            }
            if (cur == 0 || total - cur > cap) return;
            if (low > cap) return;
            vector<u64> w2(T);
            for (int c = 0; c <= s.c[q].second; c++) {
                cs[q] = c;
                int left = s.c[q].second - c;
                for (size_t t = 0; t < T; t++) { int jt = types[t][q]; w2[t] = (w[t] && jt <= left) ? w[t] * C[left][jt] : 0; }
                rec(q + 1, w2);
            }
            cs[q] = 0;
        };
        vector<u64> w0(T, 1);
        rec(0, w0);
    }
    stable_sort(cands.begin(), cands.end(), [](const Cand& a, const Cand& b) { return a.mx < b.mx; });
    // Monotonicity (B2): the positive family of a test grows with the test, the negative family shrinks.
    vector<vector<int>> failPos, failNeg;
    auto leq = [&](const vector<int>& a, const vector<int>& b) { for (int q = 0; q < nz; q++) if (a[q] > b[q]) return false; return true; };
    int ci = 0;
    for (auto& c : cands) {
        ci++;
        bool dom = false;
        if (USE_DOM) {
            for (auto& f : failPos) if (leq(f, c.cs)) { dom = true; break; }
            if (!dom) for (auto& f : failNeg) if (leq(c.cs, f)) { dom = true; break; }
        }
        if (dom) continue;
        St nn; nn.d = s.d; nn.k = s.k; nn.c = s.c;
        for (int q = 0; q < nz; q++) nn.c[q].second -= c.cs[q];
        St pn; pn.d = s.d; pn.k = s.k + 1; pn.c = nn.c;
        for (int q = 0; q < nz; q++) if (c.cs[q]) pn.c.push_back({s.c[q].first | (1ULL << s.k), c.cs[q]});
        if (!normalize(nn) || !normalize(pn)) { fprintf(stderr, "inconsistent child\n"); exit(2); }
        bool negFirst = c.cn >= total - c.cn;
        // cheap test first: is one child already known to need more than h-1 tests?
        if (USE_QUICK) {
            bool qn = quickFail(nn, h - 1), qp = !qn && quickFail(pn, h - 1);
            if (qn) { failNeg.push_back(c.cs); continue; }
            if (qp) { failPos.push_back(c.cs); continue; }
        }
        DEPTH++;
        bool a1 = solvable(negFirst ? nn : pn, h - 1);
        bool a2 = a1 && solvable(negFirst ? pn : nn, h - 1);
        DEPTH--;
        if (PROGRESS && DEPTH <= 1) fprintf(stderr, "%*sdepth %d h %d cand %d/%zu neg %llu pos %llu -> %d%d  nodes %llu t %.0fs\n", DEPTH * 2, "", DEPTH, h, ci, cands.size(), c.cn, total - c.cn, (int)a1, (int)a2, NODES, chrono::duration<double>(chrono::steady_clock::now() - T0).count());
        if (a2) { auto& rec = MEMO[key]; rec.hi = min(rec.hi, h); return true; }
        if (!a1) { if (negFirst) failNeg.push_back(c.cs); else failPos.push_back(c.cs); }
        else { if (negFirst) failPos.push_back(c.cs); else failNeg.push_back(c.cs); }
    }
    return fail();
}

static St pure(int d, int n) { St s; s.d = d; s.k = 0; s.c = {{0ULL, n}}; return s; }

int main(int argc, char** argv) {
    for (int i = 0; i <= NMAX; i++) { C[i][0] = 1; for (int j = 1; j <= i; j++) C[i][j] = C[i-1][j-1] + (j <= i-1 ? C[i-1][j] : 0); }
    buildU(23, NMAX);
    for (int a = 1; a < argc; a++) {
        string arg = argv[a];
        if (arg == "--nob3") { USE_B3 = false; continue; }
        if (arg == "--nou") { USE_U = false; continue; }
        if (arg == "--progress") { PROGRESS = true; continue; }
        if (arg == "--nodom") { USE_DOM = false; continue; }
        if (arg == "--noquick") { USE_QUICK = false; continue; }
        if (arg == "--reset") { MEMO.clear(); LBC.clear(); continue; }
        int d, n, h;
        auto t0 = chrono::steady_clock::now(); T0 = t0;
        NODES = 0;
        if (sscanf(arg.c_str(), "%d,%d,%d", &d, &n, &h) == 3) {
            bool ok = solvable(pure(d, n), h);
            double sec = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            printf("(%d,%d) in %d tests: %s  nodes %llu  memo %zu  %.2fs\n", d, n, h, ok ? "SOLVABLE" : "IMPOSSIBLE", NODES, MEMO.size(), sec);
        } else if (sscanf(arg.c_str(), "%d,%d", &d, &n) == 2) {
            int v = 0;
            if (d > 0 && d < n) { v = infoBound(C[n][d]); while (!solvable(pure(d, n), v)) v++; }
            double sec = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            printf("M(%d,%d) = %d  n-1 = %d  U = %d  nodes %llu  memo %zu  %.2fs\n", d, n, v, n - 1, U[d][n][0], NODES, MEMO.size(), sec);
        }
        fflush(stdout);
    }
    return 0;
}
```
