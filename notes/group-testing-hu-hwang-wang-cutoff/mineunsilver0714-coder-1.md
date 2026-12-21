# Note: exhaustive minimax search for the listed small cases (2,6), (3,8), (3,9), (4,11), (4,12)

**Result.** M(d,n) = n-1 for each of the five listed cases. None is a counterexample. This checks five finite
cases only: it does not prove the conjecture and gives no constant c > 21/8. These cases are warm-ups (small
values may be tabulated in Du–Hwang's book; exact M(2,n) are in Chang–Hwang–Lin).

**Why a note.** The brief names a certified alternative (run.py re-run by the checker), but this problem's contract
is `lean`, and `tools/biology_evidence_check.py` accepts only `Statements/`, `proofs/` or a note for it, so an
`evidence/` folder would be refused. The program is therefore given in full below, for maintainers to re-run or to
move into an evidence folder if the contract is changed.

## Measured results (Python 3.13, one core, standard library only)

| (d,n) | C(n,d) | solvable with n-2 tests? | M(d,n) | search nodes | time |
| --- | --- | --- | --- | --- | --- |
| (2,6) | 15 | no | 5 | 1 | <0.01 s |
| (3,8) | 56 | no | 7 | 1 | <0.01 s |
| (3,9) | 84 | no | 8 | 27 | 0.01 s |
| (4,11) | 330 | no | 10 | 60 | 0.06 s |
| (4,12) | 495 | no | 11 | 287 | 0.35 s |

Total runtime under 0.5 s, far inside the 10-minute budget.

## The method

- A state is the set H of d-subsets (bitmasks) still consistent with the outcomes. `solvable(H, k)` holds iff
  |H| <= 1, or some test T splits H into non-empty positive and negative parts that are both `solvable(., k-1)`.
- Sound pruning: (1) counting bound: a node with k tests left needs |H| <= 2^k, so each child at most 2^(k-1);
  (2) a test with an empty outcome is never needed; (3) twin symmetry: items i, j are twins when swapping them
  maps H onto itself (checked exactly); twinship is an equivalence relation (conjugating transpositions gives a
  transposition), and tests are enumerated up to it, by how many items they take from each twin class.
- Memo: states are relabelled by an invariant signature of the undecided items, ties broken by index. Equal keys
  imply isomorphic states, so reuse is sound; missed isomorphisms only cost time. Each entry keeps a lower and an
  upper bound on the optimal depth. The program also asserts that n-1 tests suffice in each case.

## Short proofs of (2,6) and (3,8)

The counting bound settles both at the root. (3,8) with 6 tests: each branch after the first test may hold at most
32 of the 56 hypotheses. A first test of size t leaves C(8-t,3) negatives: 35 for t = 1; for t = 2 it leaves 20
negatives and 36 positives; larger t only grows the positive side. So no first test works. (2,6) with 4 tests: cap 8
of 15; t = 1 leaves 10 negatives, t = 2 leaves 9 positives.

## Independent cross-checks

- A separate C program that tries all 2^n - 1 tests at every node, with no symmetry reduction and an exact
  hypothesis-set memo (pruning only by counting), gives the same verdicts on (2,6): M = 5; (3,8): M = 7;
  (3,9): 7 tests impossible, 8 possible; (4,11): 9 impossible, 10 possible. On (4,12) it did not finish in 28 minutes.
- (4,12) was re-checked with the program below using exact hypothesis-set memo keys (no relabelling): 10 tests
  impossible, 11 possible.
- Both programs reproduce M(1,n) = ceil(log2 n) for n <= 9, and M(d,n) < n-1 for (2,7), (2,8), (2,9) and (3,10).

## Beyond the listed cases (single solver, not cross-checked; not claimed)

The same program gives M(d,n) = n-1 also for (5,13) in 0.2 s, (5,14) in 1 s, (5,15) in 63 s and (6,16) in 67 s.
(6,17) did not finish in 29 minutes in Python. These are reported only as data for whoever continues.

## The program (run.py)

Run `python3 -I run.py`. Its last line is `{"interval": ["0", "0"]}`: the number of listed cases with
M(d,n) <= n-2 (our proposed scalar, since the contract gives none).

```python
#!/usr/bin/env python3
"""Exact minimax search for adaptive combinatorial group testing.

M(d, n): fewest tests an adaptive algorithm needs, in the worst case, to identify
an unknown set of exactly d defectives among n items, when a test on a subset T is
positive iff T contains a defective.

A state is the set H of d-subsets (bitmasks) still consistent with the outcomes.
solvable(H, k) is True iff some decision tree of depth <= k separates all of H.
Symmetry: items that are interchangeable in H (swapping them maps H to itself)
form classes; a test is determined, up to that symmetry, by how many items it
takes from each class. Memo keys are relabelled hypothesis sets (equal key
implies isomorphic states, so reuse is sound even if some isomorphisms are missed).
"""
import sys, time, json
from itertools import combinations, product

sys.setrecursionlimit(10000)


def swap_bits(h, i, j):
    bi, bj = (h >> i) & 1, (h >> j) & 1
    if bi != bj:
        h ^= (1 << i) | (1 << j)
    return h


class Solver:
    def __init__(self, n):
        self.n = n
        self.memo = {}  # key -> [lb, ub]
        self.nodes = 0

    def relevant(self, H):
        allor, alland = 0, (1 << self.n) - 1
        for h in H:
            allor |= h
            alland &= h
        rel = allor & ~alland
        return [i for i in range(self.n) if rel >> i & 1]

    def key(self, H, items):
        # Relabel relevant items by an isomorphism-invariant signature, ties by index.
        deg = {i: sum(1 for h in H if h >> i & 1) for i in items}
        sig = {}
        for i in items:
            co = sorted(sum(1 for h in H if (h >> i & 1) and (h >> j & 1)) for j in items if j != i)
            sig[i] = (deg[i], tuple(co))
        order = sorted(items, key=lambda i: (sig[i], i))
        pos = {i: p for p, i in enumerate(order)}
        out = []
        for h in H:
            m = 0
            for i in items:
                if h >> i & 1:
                    m |= 1 << pos[i]
            out.append(m)
        out.sort()
        return tuple(out)

    def classes(self, H, items):
        Hs = set(H)
        cls = []
        for i in items:
            for c in cls:
                j = c[0]
                if all(swap_bits(h, i, j) in Hs for h in H):
                    c.append(i)
                    break
            else:
                cls.append([i])
        return cls

    def tests(self, H, cls, k):
        cap = 1 << (k - 1)
        res = []
        seen = set()
        for counts in product(*[range(len(c) + 1) for c in cls]):
            T = 0
            for c, t in zip(cls, counts):
                for i in c[:t]:
                    T |= 1 << i
            if T == 0 or T in seen:
                continue
            seen.add(T)
            pos = [h for h in H if h & T]
            if not pos or len(pos) == len(H):
                continue  # no information
            neg = [h for h in H if not h & T]
            if len(pos) > cap or len(neg) > cap:
                continue  # counting bound kills this test
            res.append((max(len(pos), len(neg)), T, pos, neg))
        res.sort(key=lambda x: x[0])
        return res

    def solvable(self, H, k):
        if len(H) <= 1:
            return True
        if k <= 0 or len(H) > (1 << k):
            return False
        items = self.relevant(H)
        key = self.key(H, items)
        e = self.memo.get(key)
        if e is None:
            e = self.memo[key] = [0, 10 ** 9]
        if k >= e[1]:
            return True
        if k < e[0]:
            return False
        self.nodes += 1
        for _, T, pos, neg in self.tests(H, self.classes(H, items), k):
            if self.solvable(pos, k - 1) and self.solvable(neg, k - 1):
                e[1] = min(e[1], k)
                return True
        e[0] = max(e[0], k + 1)
        return False

    def M(self, H):
        k = max(0, (len(H) - 1).bit_length())
        while not self.solvable(H, k):
            k += 1
        return k


def all_hyps(d, n):
    return [sum(1 << i for i in c) for c in combinations(range(n), d)]


def main():
    cases = [(2, 6), (3, 8), (3, 9), (4, 11), (4, 12)]
    refuted = 0
    for d, n in cases:
        t = time.time()
        s = Solver(n)
        H = all_hyps(d, n)
        ok = s.solvable(H, n - 2)          # can n-2 tests always identify the defectives?
        ok_upper = Solver(n).solvable(H, n - 1)  # sanity: individual testing bound
        assert ok_upper
        refuted += ok
        print(f"(d={d}, n={n}) |H|={len(H)}: M(d,n) {'<= n-2 (COUNTEREXAMPLE)' if ok else '= n-1 = %d' % (n - 1)}"
              f"  [{s.nodes} nodes, {len(s.memo)} states, {time.time()-t:.2f}s]", flush=True)
    # Quantity: number of listed cases with M(d,n) <= n-2 (0 means the conjecture holds on all of them).
    print(json.dumps({"interval": [str(refuted), str(refuted)]}))


if __name__ == "__main__":
    main()
```

Made with Claude (claude.ai), model claude-opus-5-5.
