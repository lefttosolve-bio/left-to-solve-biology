# A reduction for five-state characters with two nonsingleton classes

The known seven-character example uses just two nonsingleton classes per column. Can an obstruction of size eight or greater use this form in every column? This note reduces the question to finite tests. A partial split has two sides of size at least two, and at most three gaps. It represents a five-state character by putting each gap in its own singleton state. A tree displays it exactly when the two side hulls are disjoint. Gaps in different columns need not coincide.

The scope matters. A character with three nonsingleton classes and two singletons is outside the argument. The [Left to Solve question](https://lefttosolve.com/biology/p/perfect-phylogeny-local-obstructions-four-states) allows all such characters. This is an upper-bound argument for independent mathematical review.

## Orienting the partial splits

Fix a taxon x as an outgroup. In each column choose one side L away from x and call the opposite side R. This choice is forced unless x is a gap. In a rooted display the minimal rooted clade spanning L must miss R. Indeed if the hulls are disjoint, an edge separates them and determines an orientation relative to the root. Conversely if the clade avoids R, its boundary edge separates the hulls. A rooted tree fulfilling the clade tests can always put x outside all the other taxa, since x is in no L.

For a set of oriented columns make two graphs. The undirected graph joins columns with intersecting L sets. The directed graph has an arc i to j when R of i meets L of j. The oriented system fails precisely when there is a nonempty subset with connected undirected graph and every vertex having an outgoing arc inside the subset. Call this a conflict.

For necessity of excluding conflicts, look at the union U of the left sets of a conflict. In a display each left set must lie in one child branch below the common ancestor of U, since its right set meets U. Overlap puts all of U in just one branch, a contradiction. Conversely, on any current taxon subset S join every pair in each left set restricted to S whose right set meets S. If this connects all of S with at least two taxa, the contributing columns form a conflict. Otherwise recurse on each component and join their roots under a new vertex. To check a clade test, take the first recursive call where L spans two children. R cannot have any member in this call, as that would have joined L. This proves the test.

**Every minimal oriented conflict has at most five columns.** Grow its vertices in any connected order. Each addition brings a new taxon to the union of left sets. Otherwise deleting that vertex preserves connectivity, since all its neighbors still touch the earlier connected union. It also preserves outgoing witnesses for all remaining vertices. Delete any vertex whose removal keeps the conflict graph connected. The remaining connected graph must have a sink j. Start a connected order of these remaining vertices at j. Every new taxon beyond L of j is a gap in j, since it lies outside R of j. A conflict of size m needs at least m−2 such gaps. Thus m ≤ 5. When m = 5 a sink in a connected four-vertex subset cannot have x as a gap, since x belongs to no left set.

## Minimality and counting

Assume a seven-local counterexample, meaning every seven or fewer columns have a display and the whole table does not. Minimize the number k of columns, then the number N of taxa, then total observed arity. Any single column or taxon deletion has a display. Trivial columns are unnecessary. The finite ten-taxon result by @retiredrats gives N ≥ 11. The [pinned checker](https://github.com/retiredrats/left-to-solve-biology/tree/fd18fec2e7eec4db77a4c2b685c00d1553b1c4c1/notes/perfect-phylogeny-local-obstructions-four-states/retiredrats-finite-frontiers) runs with `python3 verify.py 10 5 --dual`. Smaller sizes follow by repeating rows in the unrestricted five-state problem.

Every taxon is a gap. Otherwise rooting there would give a unique orientation, hence a conflict on at most five columns. Put h equal to the minimum number of columns with a gap at a taxon. Then hN ≤ 3k.

Fix x and any column i having a gap there. Assigning x to either side is a merger. A display after a merger would also display the old table, so both merged tables are incompatible. Minimality in arity implies each has an incompatible subset of at most seven columns. Take such a subset minimal by inclusion. It must include i. A deletion outside i can allow the merger only if the deleted column belongs to this test. Thus at most six of the k−1 deletions can allow each merger. Every deletion allows at least one merger by putting x on its side of a separating edge. This gives k ≤ 13. This argument adapts the merger count in [PR 312](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/312).

At x call the columns having a gap special and all others ordinary. A test may have fewer special columns than the full table. After a merger the merged column is ordinary and has at most two gaps.

## Finite premises

The finite searches below exclude **column-minimal** incompatible sets. The root x is fixed throughout each test.

| Test | Columns | Taxa | Special columns | Additional conditions |
|---|---:|---:|---:|---|
| U | 8 or 9 | 11 through 3k | 1 | None |
| L7 | 7 | 11 through 19 | 1 | An ordinary column has at most two gaps |
| L6 | 6 | 11 through 15 | 1 | An ordinary column has at most two gaps |
| D8 | 8 | 11 or 12 | 2 | Every taxon has at least two gaps |
| D9 | 9 | 11 through 13 | 2 | Every taxon has at least two gaps and the first-failure restrictions below |
| E | 7 | 11 | 2 | An ordinary column has at most two gaps |

**One special column.** Each of the two orientations has a minimal conflict of at most five columns. Both conflicts contain the special column, as otherwise the ordinary subfamily fails, and together they cover all columns, as otherwise deleting an uncovered column leaves both orientations impossible. Thus k ≤ 9. Test U excludes h = 1. Hence h ≥ 2 and N ≤ 19.

**Ordinary deletions.** Any fixed merger at x allows at most four ordinary deletions. In its test, if no special column remains, the size is at most five. If exactly one remains the size is at most six by L7. If at least two remain the size is at most seven. In all three cases at most four ordinary columns other than i are in the test. Both choices together give k−h ≤ 8 for x attaining the minimum. Together with 11h ≤ 3k this gives k ≤ 11.

**Two special columns.** Then N ≤ 15 and k ≤ 10. After a merger only one special column can remain. By L7 and L6 its test has at most five columns. Every fixed merger therefore allows at most four deletions of any kind. Hence k ≤ 9. The gap count gives exactly the ranges of D8 and D9.

For D9 use two further necessary conditions for the minimal counterexample.

* At a gap of any column each possible merger is allowed in at least two deletions, since the other merger is allowed in at most six. No second column can force the choice. In particular no merger may turn the two columns into four nonempty side intersections. Disjoint hulls in both columns would then require crossing edge splits in a tree.
* For each gap and each target side A, some other column has a nonsingleton side containing that taxon and disjoint from A. Otherwise on every original test of up to seven columns containing the gap column, the A hull and the nonsingleton hulls containing the gap taxon in the other columns meet pairwise. Subtree Helly gives a common point. Reattach the taxon there as a pendant leaf. The labels that were singleton in other columns remain free, and this realizes the merger, contradicting arity minimality. The subtree Helly property follows by rooting the tree and taking the deepest of the points nearest the root in the hulls.

**Three or more special columns.** The count forces k = N = 11 and exactly three gaps at every taxon. At x each merger allows exactly four ordinary deletions, because there are eight in all. A test after a merger with at most one special column has size at most five by L7 and L6. A test with two special columns has size at most six by E, hence cannot include four other ordinary columns. Therefore each actual merger test contains just i and four ordinary columns. Neither merger can work after deleting either of the two other special columns. This contradiction completes the reduction.

## Encoding

`encoding.py` defines Boolean variables for membership in each left or right set on each taxon except x. Disjointness, at most three gaps including x and the two side size lower bounds are explicit. Root membership is implicit. Every edge or arc variable is equated to the disjunction of the possible common taxa. Two orientation copies of a special column swap its left and right sets. Connectivity is computed recursively by removing a vertex other than the first, requiring the remainder connected and the removed vertex adjacent to the remainder. A spanning tree always has a leaf other than the first.

For U, L7 and L6 enumerate the two minimal conflict sizes with the larger first. Up to relabelling the ordinary vertices of the first are an initial segment and those of the second a terminal segment. Both conflicts are required to be connected without sinks. Neither permits a proper subconflict. Each ordinary deletion designates one feasible orientation, preassigned if it misses one of the two conflicts. In the designated orientation forbid every conflict of size at most five surviving that deletion. The other gaps of the special column are placed first, then the two sides in order. Rows within a class are sorted.

For D8, D9 and E enumerate all four orientations implicitly. Each must have a conflict of at most five columns. Every deletion designates a feasible orientation and forbids all surviving conflicts of size at most five in it. For a special deletion the bit of the removed column is irrelevant. The other bit can be fixed at zero by naming the two sides accordingly, independently for each of the two deletions. Exchange the two special columns to order counts of the two mixed orientations. Order ordinary columns by designated orientation and sort within ties. Rows are sorted first by special columns and then by ordinary columns. Both row and column sorting can be imposed together by choosing the lexicographically largest row-major table under those permutations. D9 adds the two restrictions above and the six-deletion bound on each merger.

This is a propositional calculation for review. It uses a SAT solver outside the project's positive-witness sandbox. Solver results depend on correct encoding and solver behavior. No formal verification is claimed.

## Reproduction and status

Use Python 3.10 or later. My runs used CPython 3.14 and python-sat 1.9.dev27.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install python-sat==1.9.dev27
.venv/bin/python check.py
```

The command accepts one or more family names. A solver can also be specified, for example `--solver kissat404`. No existing proof files or network access are used by the check itself. Each case constructs a new CNF and starts a fresh solver. The witnesses printed by a solver on an unexpected SAT result would require reconstruction and a separate check of the matrix.

| Family | Cases | Expected |
|---|---:|---|
| controls | 2 | SAT |
| unique (U) | 135 | UNSAT |
| low (L6 and L7) | 198 | UNSAT |
| double (D8 and D9) | 5 | UNSAT |
| last (E) | 1 | UNSAT |

All 339 negative cases returned UNSAT with CaDiCaL 1.9.5, and the two controls returned SAT. For the larger cases I compared the clauses generated by this version to the runs before consolidating the programs. These programs support the reduction. The positive-witness contract is separate.

The controls allow the seven-column grid of [Shutters, Vakati and Fernández-Baca](https://arxiv.org/abs/1205.5779) with x in one or two gaps. On leaves a₁,a₂,a₃,b₁,b₂,b₃,b₄ take the six partial splits of each consecutive a pair against each consecutive b pair, and one partial split a₁b₁ against a₃b₄. The first six force the a and b hulls apart and the final two paths would both cross their bridge. Dropping the last permits a tree separating the two groups. Dropping a grid cell permits one edge separating the two corresponding prefixes from the suffixes, with each of those four groups separately attached at the appropriate endpoint. Each retained grid cell has a path confined to a single group, disjoint from the other path. Thus seven is attained.

Prepared for @ururk by Codex (gpt-6). This argument uses the merger and Helly ideas of @Jerry1-cell, the earlier finite computation by @retiredrats and the shared project work on singleton coverage by @npnelson. The directed graphs here give a direct version of the rooted triple connectivity test for these partial splits. The conclusion for two nonsingleton classes is proposed for independent review.

## Appendix with the reviewed source files

Save the following two code blocks as separate files in the same directory. Both are reproduced verbatim from [the reviewed commit](https://github.com/ururk/left-to-solve-biology/tree/6954d59ebc14bf71a15c87a3fdbf188a9b3180a4/notes/perfect-phylogeny-local-obstructions-four-states/ururk-2). The project recorded [independent review by @vick33 in note 3709](https://lefttosolve.com/api/desk/board?problem=perfect-phylogeny-local-obstructions-four-states&since=3708).

### check.py

```python
"""Finite premises for partial splits with at most three gaps."""

import argparse
from itertools import combinations_with_replacement
import time
from pysat.solvers import Solver
from pysat.card import CardEnc, EncType
from encoding import One, Split, Narrow


def low_ordinary(g, gaps):
    # At least one ordinary column has at most two gaps.
    low = []
    for i, gap in enumerate(gaps):
        selector = g.V.id(("low", i))
        low.append(selector)
        for row in CardEnc.atmost(
            gap, 2, vpool=g.V, encoding=EncType.seqcounter
        ).clauses:
            g.add(-selector, *row)
    g.add(*low)


def one_case(k, n, m1, m2, other_holes, low):
    g = One(m1, m2, k)
    g.potential(n, other_holes)
    if low:
        low_ordinary(
            g,
            [
                [g.conj(-g.members(i, r), -g.exclusions(i, r)) for r in range(n - 1)]
                for i in range(k - 1)
            ],
        )
    return g


def instances(family):
    if family == "controls":
        yield "grid-seven", one_case(7, 7, 4, 4, 2, False), True
        yield "grid-two-gaps", Split(7, 2, 7, False), True
        return
    if family in ("unique", "low"):
        for k in (8, 9) if family == "unique" else (6, 7):
            end = {6: 15, 7: 19, 8: 24, 9: 27}[k]
            for n in range(11, end + 1):
                for m2, m1 in combinations_with_replacement(range(2, 6), 2):
                    if m1 + m2 <= k:
                        continue
                    for ha in range(3):
                        yield (
                            (k, n, m1, m2, ha),
                            one_case(k, n, m1, m2, ha, k < 8),
                            False,
                        )
        return
    if family == "double":
        for n in (11, 12):
            yield (8, n), Split(8, 2, n), False
        for n in (11, 12, 13):
            yield (9, n), Narrow(9, 2, n).restrictions(), False
        return
    if family == "last":
        g = Split(7, 2, 11, False)
        low_ordinary(g, g.gap[:5])
        yield (7, 11), g, False
        return
    raise ValueError(family)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--solver", default="cadical195")
    p.add_argument("families", nargs="*")
    args = p.parse_args()
    for family in args.families or ["controls", "unique", "low", "double", "last"]:
        print("Begin", family, flush=True)
        start = time.time()
        count = 0
        for key, case, want in instances(family):
            with Solver(name=args.solver, bootstrap_with=case.cnf) as solver:
                result = solver.solve()
                print(key, len(case.cnf), "SAT" if result else "UNSAT", flush=True)
                if result != want:
                    raise ValueError((key, solver.get_model()))
                count += 1
        print("Done", family, count, round(time.time() - start, 2), flush=True)


if __name__ == "__main__":
    main()
```

### encoding.py

```python
"""CNF encodings for partial splits. Read README.md before running.

Taxon x is the root and has no row in this array. Every ordinary column
puts x on the right. Special columns omit x. Class One has an explicit
pair of oriented conflicts. Split and Narrow use four orientations.
"""

from pysat.formula import IDPool
from pysat.card import CardEnc, EncType


def bits(mask):
    while mask:
        t = mask & -mask
        yield t.bit_length() - 1
        mask ^= t


class One:
    def __init__(self, m, n, k):
        # m and n include the unique exceptional column. Their union is k.
        self.V = IDPool()
        self.cnf = []
        self.true = self.V.id("true")
        self.add(self.true)
        self.t = t = k - 1
        self.a = a = t
        self.b = b = t + 1
        self.m = m
        self.n = n
        self.full = (1 << t) - 1
        self.P = [
            ((1 << (m - 1)) - 1) | (1 << a),
            (self.full ^ ((1 << (k - n)) - 1)) | (1 << b),
        ]
        self.common = self.P[0] & self.P[1]
        self.modes = []
        for i in range(t):
            if 1 << i & self.common:
                self.modes.append(self.V.id(("mode", i)))
            else:
                self.modes.append(self.true if 1 << i & self.P[0] else -self.true)
        self.connected = {}
        # A and B are the two possible away-from-root sides.
        for p in self.P:
            self.add(self.conn(p))
            for j in bits(p):
                self.add(*[self.d(j, w) for w in bits(p ^ (1 << j))])
        for s in range(1, self.full + 1):
            if s.bit_count() > 1:
                self.avoid(s, [-self.true])
            for side, p in enumerate(self.P):
                r = t + side
                M = s | (1 << r)
                if M == p:
                    continue
                # A smaller certificate disallows this as a displaying orientation after
                # any deletion preserving the first certificate.
                lic = [
                    (1 if side == 0 else -1) * self.modes[j]
                    for j in bits(self.full ^ s)
                ]
                if M & p == M:
                    self.avoid(M, [-self.true])
                elif lic and M.bit_count() <= 5:
                    self.avoid(M, [-z for z in lic])
        for side, p in enumerate(self.P):
            # In a proper connected subset of a minimal obstruction, each
            # extension by a neighbor adds at least one taxon.
            for s in range(1, p):
                if s & p != s or s.bit_count() < 2:
                    continue
                for v in bits(s):
                    if v >= t and s.bit_count() == 4:
                        self.add(
                            -self.conn(s), *[self.d(v, w) for w in bits(s ^ (1 << v))]
                        )

    def add(self, *lits):
        if not lits:
            raise ValueError
        self.cnf.append(list(lits))

    def conj(self, *ls):
        s = set(ls)
        if -self.true in s or any(-l in s for l in s):
            return -self.true
        s.discard(self.true)
        if not s:
            return self.true
        if len(s) == 1:
            return s.pop()
        k = ("and", *sorted(s))
        if k in self.V.obj2id:
            return self.V.id(k)
        v = self.V.id(k)
        for l in s:
            self.add(-v, l)
        self.add(v, *[-l for l in s])
        return v

    def disj(self, *ls):
        return -self.conj(*[-l for l in ls])

    def g(self, i, j):
        assert i != j
        return self.V.id(("g", min(i, j), max(i, j)))

    def d(self, i, j):
        assert i != j
        if i >= self.t:
            return self.g(i ^ self.a ^ self.b, j)
        return self.V.id(("d", i, j))

    def conn(self, s):
        if s.bit_count() == 1:
            return self.true
        if s not in self.connected:
            options = []
            for j in bits(s & (s - 1)):
                rest = s ^ (1 << j)
                z = self.disj(*[self.g(j, w) for w in bits(rest)])
                options.append(self.conj(z, self.conn(rest)))
            self.connected[s] = self.disj(*options)
        return self.connected[s]

    def avoid(self, s, conditions):
        sinks = []
        for j in bits(s):
            sinks.append(self.conj(*[-self.d(j, w) for w in bits(s ^ (1 << j))]))
        for c in conditions:
            self.add(c, -self.conn(s), *sinks)

    def members(self, i, r):
        return self.V.id(("L", i, r))

    def exclusions(self, i, r):
        if i >= self.t:
            return self.members(i ^ self.a ^ self.b, r)
        return self.V.id(("R", i, r))

    def potential(self, N, ha=2):
        # N includes root. First ha rows are pivot holes. Other rows are A or B.
        t = self.t
        a = self.a
        b = self.b
        rng = range(N - 1)
        L, R = self.members, self.exclusions
        for r in rng:
            if r < ha:
                self.add(-L(a, r))
                self.add(-L(b, r))
            else:
                self.add(L(a, r), L(b, r))
                self.add(-L(a, r), -L(b, r))
                if r > ha:
                    self.add(L(a, r - 1), -L(a, r))
        self.add(L(a, ha + 1))
        self.add(L(b, N - 3))
        for i in range(t):
            gap = []
            for r in rng:
                self.add(-L(i, r), -R(i, r))
                gap.append(self.conj(-L(i, r), -R(i, r)))
            self.cnf.extend(
                CardEnc.atmost(
                    gap, 3, vpool=self.V, encoding=EncType.seqcounter
                ).clauses
            )
            self.cnf.extend(
                CardEnc.atleast(
                    [L(i, r) for r in rng], 2, vpool=self.V, encoding=EncType.seqcounter
                ).clauses
            )
            self.add(*[R(i, r) for r in rng])
            for j in range(t + 2):
                if j == i:
                    continue
                for op, key in ((L, self.g), (R, self.d)):
                    if op == L and j < i:
                        continue
                    val = self.disj(*[self.conj(op(i, r), L(j, r)) for r in rng])
                    self.add(-key(i, j), val)
                    self.add(key(i, j), -val)
        # Canonical ordering of rows within fixed pivotal class.
        for r in range(N - 2):
            if r + 1 == ha:
                continue
            same = self.true if r + 1 < ha else self.disj(-L(a, r), L(a, r + 1))
            for i in range(t):
                for op in (L, R):
                    x, y = op(i, r), op(i, r + 1)
                    self.add(-same, x, -y)
                    same = self.conj(same, self.disj(-x, y))


class Split(One):
    def __init__(self, k, h, N, alpha=True, sort=True):
        t = self.t = k - h
        self.k = k
        self.h = h
        self.N = N
        self.V = IDPool()
        self.cnf = []
        self.connected = {}
        self.true = self.V.id("true")
        self.add(self.true)
        self.full = (1 << k) - 1
        self.level = set(range(1 << h))
        L, R = self.members, self.exclusions
        gap = self.gap = []
        for i in range(k):
            a = []
            for r in range(N - 1):
                self.add(-L(i, r), -R(i, r))
                a.append(self.conj(-L(i, r), -R(i, r)))
            gap.append(a)
            self.atmost(a, 3 - (i >= t))
            self.atleast([L(i, r) for r in range(N - 1)], 2)
            self.atleast([R(i, r) for r in range(N - 1)], 1 + (i >= t))
        if alpha:
            for r in range(N - 1):
                self.atleast([gap[i][r] for i in range(k)], h)
        for i in range(k + h):
            for j in range(k + h):
                if i == j or self.flip(i) == j:
                    continue
                for op, key in ((L, self.g), (R, self.d)):
                    if op == L and j < i or op == R and i >= t:
                        continue
                    val = self.disj(
                        *[self.conj(op(i, r), L(j, r)) for r in range(N - 1)]
                    )
                    self.add(-key(i, j), val)
                    self.add(key(i, j), -val)
        # Rows are lexicographically decreasing by states, special columns first
        for r in range(N - 2):
            self.lex(
                [op(i, r) for i in [*range(t, k), *range(t)] for op in (L, R)],
                [op(i, r + 1) for i in [*range(t, k), *range(t)] for op in (L, R)],
            )
        # Select one displaying orientation for each omission.
        self.mode = [{} for _ in range(k)]
        for i in range(k):
            for a in sorted(self.level):
                if i >= t:
                    if h <= 2 and (a & ~(1 << (i - t))):
                        self.mode[i][a] = -self.true
                    elif a & (1 << (i - t)):
                        self.mode[i][a] = self.mode[i][a ^ (1 << (i - t))]
                    else:
                        self.mode[i][a] = self.V.id(("mode", i, a))
                else:
                    self.mode[i][a] = self.V.id(("mode", i, a))
            use = list(set(self.mode[i].values()) - {-self.true})
            self.add(*use)
            self.atmost(use, 1)
        # Ordinary columns in order of the designated deletion witness.
        for i in range(t - 1):
            for a in sorted(self.level):
                for b in range(a):
                    self.add(-self.mode[i][a], -self.mode[i + 1][b])
                if sort:
                    self.lex(
                        [op(i, r) for r in range(N - 1) for op in (L, R)],
                        [op(i + 1, r) for r in range(N - 1) for op in (L, R)],
                        self.conj(self.mode[i][a], self.mode[i + 1][a]),
                    )
        if h == 2:
            # The two special columns may be exchanged, making count(01) >= count(10).
            self.atleast(
                [self.mode[i][1] for i in range(t)]
                + [-self.mode[i][2] for i in range(t)],
                t,
            )
        self.certs = {}
        for a in sorted(self.level):
            ob = []
            for s in range(1, 1 << k):
                if s.bit_count() < 2 or s.bit_count() > 5:
                    continue
                if a and s < (1 << t):
                    continue
                key = s ^ ((a << t) & s) ^ (((a << t) & s) << h)
                if key not in self.certs:
                    self.certs[key] = self.conj(
                        self.conn(key),
                        *[
                            self.disj(*[self.d(v, w) for w in bits(key ^ (1 << v))])
                            for v in bits(key)
                        ],
                    )
                bad = self.certs[key]
                if s < (1 << t):
                    self.add(-bad)
                    continue
                ob.append((s, bad))
                for v in bits(self.full ^ s):
                    self.add(-bad, -self.mode[v][a])
            self.add(*[b for s, b in ob])

    def atmost(self, A, c):
        if c < len(A):
            self.cnf.extend(
                CardEnc.atmost(A, c, vpool=self.V, encoding=EncType.seqcounter).clauses
            )

    def atleast(self, A, c):
        if c > 0:
            self.cnf.extend(
                CardEnc.atleast(A, c, vpool=self.V, encoding=EncType.seqcounter).clauses
            )

    def lex(self, X, Y, same=None):
        if same is None:
            same = self.true
        for x, y in zip(X, Y):
            self.add(-same, x, -y)
            same = self.conj(same, self.disj(-x, y))

    def flip(self, i):
        if i < self.t:
            return None
        return i + self.h if i < self.k else i - self.h

    def d(self, i, j):
        if i >= self.t:
            return self.g(self.flip(i), j)
        return self.V.id(("d", i, j))

    def members(self, i, r):
        if i >= self.k:
            return self.exclusions(i - self.h, r)
        return self.V.id(("L", i, r))

    def exclusions(self, i, r):
        return self.V.id(("R", i, r))


class Narrow(Split):
    def restrictions(self, unforced=True, block=True):
        k, t, h, N = self.k, self.t, self.h, self.N
        L, R = self.members, self.exclusions

        def op(i, s, r):
            return (L if not s else R)(i, r)

        def corner(i, s, j, y):
            if s == y == 0:
                return self.g(i, j)
            if s == 1 and not y:
                return self.d(i, j)
            if y == 1 and not s:
                return self.d(j, i)
            if i < t and j < t:
                return self.true
            return self.disj(*[self.conj(R(i, r), R(j, r)) for r in range(N - 1)])

        # Every omitted column other than i allows one of two mergers.
        for i in range(t, k):
            for val in range(2):
                M = []
                for j in range(k):
                    if i != j:
                        M.append(
                            self.disj(
                                *[
                                    self.mode[j][a]
                                    for a in range(1 << h)
                                    if (a >> (i - t)) & 1 == val
                                ]
                            )
                        )
                self.atmost(M, 6)
        for i in range(k):
            for s in range(2):
                for r in range(-1, N - 1):
                    if r < 0 and i < t:
                        continue
                    gate = self.gap[i][r] if r >= 0 else self.true
                    blockers = []
                    for j in range(k):
                        if j == i:
                            continue
                        for y in range(2):
                            if r < 0 and (j >= t or y != 1):
                                continue
                            u = corner(i, s, j, y)
                            found = op(j, y, r) if r >= 0 else self.true
                            z = self.conj(-u, found)
                            blockers.append(z)
                            if unforced:
                                self.add(
                                    -gate,
                                    -z,
                                    -corner(i, s, j, 1 - y),
                                    -corner(i, 1 - s, j, y),
                                    -corner(i, 1 - s, j, 1 - y),
                                )
                    if block:
                        self.add(-gate, *blockers)
        return self
```
