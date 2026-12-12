# Extending the seven-character bound to one three-class column

Proposed proof for independent mathematical review. This revision of desk note #3700 replaces the extra ten-row frontier calculation by a nine-row calculation and a layer of thirty SAT checks. The proof depends on the finite inputs below. These are complete five-state characters. Call a nonsingleton class a block and each singleton a gap. Columns with fewer than two blocks are inessential. Ordinary columns have two blocks. A low column has at most four states, including its gaps.

**Proposed result.** If at most one column has three blocks and all others have at most two, compatibility on every seven columns or fewer implies compatibility. In this class the seven-column grid is sharp. The result leaves open tables with two or more three-block columns, or any column having four or five blocks.

The argument uses the partial-split reduction [#3587](https://github.com/ururk/left-to-solve-biology/tree/6954d59ebc14bf71a15c87a3fdbf188a9b3180a4/notes/perfect-phylogeny-local-obstructions-four-states/ururk-2) and the [rooted tests of #3662](https://github.com/ururk/left-to-solve-biology/tree/4a105a3b1cc82adcc7913bdada194e6cf1a9a898/notes/perfect-phylogeny-local-obstructions-four-states/ururk-3). The latter note's pair theorem is unnecessary here. References to a display mean an unrooted tree with the taxa at leaves and pairwise disjoint hulls of the blocks of each column. This formulation is equivalent to extending the states to connected subtrees.

## Minimality and auxiliary calculations

Consider both of the following possible counterexamples, minimizing columns, then rows, then total arity in each case.

* A seven-local counterexample, of size k at least eight.
* A column-minimal incompatible family of exactly seven columns with a low column.

The second minimization is restricted to that seven-column class. Deleting a row or column gives a display in either minimization. Write N for the number of rows. Use the unrestricted ten-taxon exclusion for eight or more columns and a nine-taxon exclusion for seven or more columns with one low column. Both extend to fewer rows by repeating leaves. Both allow arbitrary five-state columns, subject to the low-column condition for the second. Thus N ≥ 11 for the first minimization and N ≥ 10 for the second.

The singleton lemma of @npnelson (#2400) gives at least one gap at each row. Briefly, at a row x without gaps join leaves outside x within each block missing x. The graph must be connected. Otherwise glue displays of each component with x at their common outgroup. A connected component of size at least two for any compatible subfamily is missed by the x-state of some contributing column. Indeed a contributing edge crosses branches at the common ancestor of the component, and its hull avoids the hull containing x. Maximize the size of a component missed in this fashion over all subfamilies. Its covering column contains it in at most four non-x states, each wholly inside the component. Retain the covering column and at most three suppliers of links between these classes, then add a link to the outside. These at most five columns have a display, producing a larger covered component. The old component was proper since its covering x-state has another leaf.

A gap merger puts a singleton into an existing block. This can only strengthen a column. In either minimization, at any gap and for each target block, some other column must have a block containing the gap taxon and disjoint from the target. Otherwise in each required local display all the blocks containing the taxon and the target have pairwise intersecting hulls. Subtree Helly lets us reattach the taxon to their common point. This gives a smaller-arity counterexample. Likewise for each ordered pair of distinct rows x,y some block contains x and misses y, since otherwise x could be restored beside y.

In the seven-local minimization a fixed merger admits at most six deletions of other columns. By arity minimality there is an incompatible test of at most seven columns after the merger, and it contains the changed column. Each deletion allowing that merger must hit one of the remaining columns of this test. Each deletion permits some merger in a binary gap column, using the separating edge. Thus if any ordinary column has a gap, k ≤ 13. When the three-block column T occurs, the count of gaps gives N ≤ 3k−1. Without T use #3587 directly for k ≥ 8. For k = 7 with only ordinary columns and one low, the partial-split calculation below applies.

## Rooted conflicts

For a partial split choose an away block L avoiding the outgroup x and let R be its opposite. The clade spanning L must miss R. The only choice occurs at a gap. A conflict is a collection of L sets with connected intersection graph such that each corresponding R meets their union. By the rooted criterion in #3587, the prescribed orientations work exactly when there is no conflict. In a minimal conflict any connected growth order strictly enlarges the union at each step. Otherwise deleting the redundant vertex leaves all contacts and connectivity intact. Remove any vertex leaving the graph connected. In the remainder a sink has its R disjoint from the union. Growing from it uses at least m−2 gaps of that column in a conflict of size m. Thus m ≤ 5, and the outgroup cannot count among those gaps.

The following auxiliary exclusions for column-minimal partial-split obstructions use the two-conflict enumeration from #3587. There is exactly one gap column at x. All other columns put x in R. The two orientations of the exceptional column yield two minimal conflicts, each of size at most five. Their union contains every column. In the table each specified range is inclusive.

| Columns | Rows | Condition |
|---|---|---|
| 7 | 5–29 | Some column other than the exceptional one is low |
| 7 | 10–20 | The exceptional one is low |
| 6 | 11–29 | Some column other than the exceptional one is low |

Consequently on N = 11 through 29 no column-minimal partial-split obstruction of size six or seven contains a low column. Indeed some taxon has at most one gap by counting, and none has zero gaps by the rooted bound. For six columns a uniquely gapped taxon exists outside the low column's gaps, since the other five columns have at most fifteen gaps to distribute over at least nine rows. For seven columns the count gives at most twenty rows. Combined with #3587 this gives a bound of five on a minimal obstruction **containing a low column** on this range, with no restriction on the arity of the remaining partial splits beyond the five-state cap.

For the seven-column minimization with only ordinary columns, the same reasoning applies at ten taxa whenever some row has a unique gap. Otherwise precisely twenty gaps occur, two at each row. The low column has two and the rest have three each. Choose x outside the gaps of the low column. Test all four orientations of the two columns omitting x, with the other five including a low column. Each orientation must fail and each single deletion must permit one orientation. This final partial-split test also gives no example.

## Eliminating unique gaps

Now suppose T occurs and let x have just one gap. In its block order the first block of T is called A, and B,C must both avoid A in their rooted clades. Temporarily omit the comparison of B with C. Call these the weak requirements. Use the rooted conflict test with L sets B,C and the common opposite A, in addition to the oriented ordinary columns. A minimal weak conflict has at most five vertices. If T occurs, remove a noncut vertex while retaining a vertex meeting A. This is possible because at least two vertices are noncut. In the remaining connected family a sink must be ordinary, since any surviving T vertex has an A contact. Grow from that sink as above. When one comparison is added, a failure in a previously passing weak system uses only the later of B,C, and its entire union misses A. Its opposite is now the union of A and the earlier block. Such conflicts also have size at most five by the same gap argument.

If the gap at x belongs to T, try each first block A. Each choice must have a weak conflict. Otherwise both comparisons fail through conflicts missing A. Drop the rows of A. The same two conflicts survive at x with T now a partial split. This contradicts row minimality. Allocate each ordinary deletion to the first block used in a display. Each such group has size at most four, since its columns must occur in the chosen weak conflict.

Suppose instead the gap is in an ordinary column J. The first block A of T contains x. At least one orientation of J must have a weak conflict. Otherwise both orders in both orientations fail through conflicts that survive after dropping A except x. If both orientations have a weak conflict, name 0 the orientation allowed after omitting T. Every orientation-0 conflict must therefore include T. Both must include J. Assign the other k−2 deletions to displaying orientations. Their group sizes are at most three for 0 and four for 1.

In the remaining case only orientation 0 has a weak conflict. For orientation 1 both deep orders fail. After dropping A except x the two failures persist and J can be fixed by merging x into its earlier block. T is now the unique partial split omitting x. Any minimal failing subsystem includes T and J, since orientation 1 passes the weak requirements and the original deletion of J has a display. In a conflict all contributing L sets and all necessary outgoing contacts survive outside A. Any unused column with a side reduced to a singleton can be omitted. The merged J is low. By the auxiliary tests the subsystem has at most six columns, or at most five if at least eleven rows remain. Hence at most four deletions outside T,J allow orientation 1, and if four then at most ten rows remain. Here the restricted row count is at least five because B,C survive along with x. Above twenty rows the seven-column test with a low column is already impossible by the gap count, and above seventeen the same holds for six columns. Thus the tabulated ranges suffice regardless of the initial size.

Choose one order for the display after deleting J and name it B before C. At most three ordinary deletions can use that order with orientation 1, since every failure under it needs T and J. The opposite order admits at most four. Finally each y in A other than x must permit orientation 0 when deleted, since both deep failures for 1 persist. One weak conflict for 0 needs at most nine rows as witnesses, four spanning-tree contacts and five outgoing contacts. Hence at most nine such y are possible.

These tests first exclude all the unique-J cases for k = 7 with a low column and for k = 8,9. Thus if x is a unique gap in T then every row outside T's gaps must have at least two ordinary gaps, giving 2N ≤ 3(k−1)+4. This latter restriction is unnecessary in the low seven-column calculation. The program tests all these allocations. Below we first bound k in the seven-local case independently of the unique-gap assumption, so only k = 8,9 are needed for the last unique-T test.

## The three possible middle states

In the low seven-column minimization, the preceding unique-gap tests suffice. The all-ordinary case was settled above. With T and without a unique gap one has 2N ≤ 3·7−1−1 = 19, impossible for N ≥ 10. Thus in the seven-local minimization **each binary merger permits at most five deletions**. Its minimal failing test contains a low column. Since k ≥ 8, each of the two choices must be possible after at least two deletions. In particular no single other column can conflict with that merger. We use this by prohibiting four nonempty intersections between the two merged sides and two blocks of another column. Those four intersections force both blocks across the bridge between the merged sides.

Write A,B,C for the blocks of T, and H for its at most two gaps. Form three partial splits D_A = A | BC, D_B = B | AC, D_C = C | AB with gaps H. A tree displays T exactly when it displays at least two of these splits. Indeed of three disjoint connected hulls at most one can separate the other two. Each nonseparating hull is disjoint from the hull of the union of the other two. Conversely two displayed splits separate all three pairs. Call A a possible middle when D_B and D_C are displayed, and likewise cyclically.

Let F consist of the k−1 ordinary columns. This family has a display. Each of the three middle choices is impossible with F. A minimal failure among F plus some D splits must include a D split. It has size at most five by the partial-split exclusions, since k ≤ 11 by the binary merger count, and N ≤ 32. If N > 29 then any minimal test of size six or seven has a taxon with no gap at all, which is sufficient directly. Larger tests are excluded by #3587.

Call D_A individually forbidden if F plus D_A is incompatible. A minimal test witnessing this uses at most four ordinary columns. It forces the middle A in any local display retaining T and those columns.

If two splits are individually forbidden, their two tests together must use every ordinary column. Otherwise T and their union already fail in a proper subfamily. Thus k ≤ 9. If just D_A is individually forbidden, also take a minimal failing test of D_B and D_C together with ordinary columns. It uses both splits and at most three ordinary columns. Again the union covers F. This gives k = 8, with the individual test using four ordinary columns and the joint test three. With no individually forbidden split, select a joint test for each of the three pairs. Each uses at most three ordinary columns. Their union covers F, so k ≤ 10 and at least one joint test uses three ordinary columns.

## Joint tests

Consider a minimal test containing D_A,D_B and p ≤ 3 ordinary columns. If a taxon has no gap in the test, it must lie in C. At a root in A or B the two away sets would be nested, and the smaller is redundant in a minimal conflict. Indeed removing it preserves all outgoing contacts and connectivity. Thus the ordinary gaps cover A and B. In particular |A|+|B| ≤ 3p. If no taxon is gap-free then the count N ≤ 3p+2 leaves only N = 11 and p = 3, with every taxon a gap in exactly one column of the original three-block presentation. The finite test for this case chooses a root in the middle block C with a unique ordinary gap. Both orientations must fail, all single-column deletions in the split test must pass, a different middle must be possible with the three ordinary columns, and no binary merger can cause a four-corner conflict with a second original column. The calculation excludes this case.

Root now at a gap-free taxon in C. The ordinary away sides must miss C. Otherwise replace A and B in the conflict by their union. It still connects everything, all ordinary outgoing contacts survive, and C provides the outgoing contact of the combined vertex. Thus the same ordinary columns would exclude D_C as well. This excludes every middle using only these columns and T, contrary to minimality.

For p = 3 a small finite test gives |A| = |B| = 2 and |H| = 2. Keep A,B,H and the chosen root. The away sets avoid C, so having only that root in C preserves every intersection of an away set with another away or opposite set. Every ordinary opposite still has its root and a contact in the union. One may duplicate the root. For each endpoint size pair with sum at most nine and each |H| ≤ 2, use the minimal five-vertex rooted conflict and cover every endpoint leaf by an ordinary gap. Only the stated sizes survive.

In the absence of individually forbidden splits, one such joint test gives two blocks of size two. Each remaining joint test either forces its two blocks to have size two or covers both blocks by at most six ordinary gaps. The third block therefore has size at most four, giving N ≤ 10. This eliminates that possibility. In particular k ≤ 9 always. The unique-gap exclusions now give 2N ≤ 3k−1, hence N = 11 if k = 8, and 11 ≤ N ≤ 13 if k = 9.

## Individual tests and the last cases

At least one individual test uses four ordinary columns. Take one for D_A. Its four ordinary columns together with T admit a display with middle A, since the split D_A fails and T must be displayed. The following finite tests use this fact and the prohibition on a four-corner conflict caused by one binary merger.

1. If every row has a gap in the five-column test then some row is a gap in one ordinary column only. Indeed at least nine taxa outside H share at most twelve ordinary gaps. The two-orientation calculation excludes this case on 11, 12 and 13 rows, with the chosen row on either side of D_A.
2. Otherwise root at a gap-free row. The away side of D_A has size exactly two. Thus A has size two and the root belongs to one of the other blocks, say X. Call the third block Y. Every ordinary away side misses X. If it met X, the same rooted conflict using A with opposite X alone would prevent a display of T. This is because the clade spanning A must miss the block of the root. In particular all gap-free rows are in X.
3. Count the excess of gaps at a row above two, using zero for a negative excess. Its sum in any test, counting T only once, is at most 3k−1−2N in the full family because each row has at least two gaps. Even with the larger allowance 26−2N the test excludes |X| = 2. For k = 8 and N = 11 the excess limit is one. The test then gives |Y| ≤ 3 and at least two gap-free rows in the test.

If only D_A is individually forbidden, the accompanying joint test forces |B| = |C| = 2 and |A| ≥ 5. This contradicts step 2. With individual tests for D_A and D_B both using four ordinary columns, both A and B have size two. By step 3 both roots lie in C. Delete a taxon of C other than the two chosen roots, possible since |C| ≥ 5. Neither conflict loses a contact, since all away sets in both conflicts avoid C. These two failures still preclude every middle, contrary to row minimality.

It remains that k = 8 with disjoint groups of four and three ordinary columns for the individual tests of D_A and D_B. There are at least four leaves of X by step 3. Removing any one of them preserves the first failure. Indeed all away sets miss X and one can retain a gap-free root since there were at least two. Hence each such removal must destroy the second failure.

Each gap-free leaf of the first test must have at least two gaps among the last three ordinary columns. Thus the second test has a gap-free taxon. Otherwise its at most eleven gaps cover all eleven rows exactly once. Root the second test there. Its four away sets form a minimal conflict. The two or more leaves of X having at least two gaps in those three ordinary columns each have at most one observation there. Neither is the root of this test. If X is in the opposite side of D_B, removal of such a leaf can affect only an outgoing contact of D_B. At most one removal could destroy that contact. Thus X lies in the away side and misses the root.

The last four-vertex calculation excludes a minimal rooted conflict with a low first split, having four or more leaves on one side whose individual deletions destroy the rooted conflict, at least two of them gaps in two of the remaining three columns. It checks the same intersection and connectivity formulas after removing each non-root leaf. This gives the final contradiction.

All exclusions concern the specified class of tables. The calculations are proposals for mathematical review and depend on the finite inputs and the correctness of the programs.

## Reproducing the calculations

The nine- and ten-row exclusions use @retiredrats’ [pinned frontier implementation](https://github.com/retiredrats/left-to-solve-biology/tree/fd18fec2e7eec4db77a4c2b685c00d1553b1c4c1/notes/perfect-phylogeny-local-obstructions-four-states/retiredrats-finite-frontiers). Run its unmodified `python3 verify.py 10 5 --dual --jobs 2` for eight or more. Our replay covered all eleven shapes, 90,325 pivot orbits and 86,722 nontrivial checks.

For the second calculation work in a separate copy of that source. In verify.cpp replace the single eligibility condition `support[base_columns[j]] >= support[i]` with `d[4] == 0`. In verify.py replace the definition of threshold with `threshold = 6`. Remove the lower_bound field of the final report and replace the maximum field by low_pivot_exclusion_threshold with value threshold + 1. Run `python3 verify.py 9 5 --dual --jobs 2`. The six shapes gave 11,744 pivot orbits in all, including the ineligible ones, and 7,638 nontrivial cover checks. The pivot must have at most four states, and every column displayed by the reference tree is eligible. Indeed deleting the chosen low pivot gives a displaying reference tree. A minimal cover of size at least six would block every tree displaying the pivot, with each covering column necessary. The pivot itself is necessary since the reference tree works without it. Smaller row counts follow by duplicating leaves. This procedure is a variation of the calculation in PR 336.

For the remaining finite tests use Python 3.10 or newer. The runs here used CPython 3.14 with python-sat 1.9.dev27. The checker uses no network access after setup.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install python-sat==1.9.dev27
.venv/bin/python check.py
```

To repeat a subset use, for example, `python3 check.py --solver kissat404 joint individual`.

| Group | Cases | Expected SAT | What it checks |
|---|---:|---:|---|
| partial | 722 | 0 | One root gap, with a specified low-column condition |
| ten | 30 | 0 | The extra ten-row cases of the seven-column calculation with a low column |
| two | 69 | 0 | Both orientations of J fail the weak requirements |
| one | 344 | 0 | Just one orientation fails the weak requirements |
| ternary | 69 | 0 | The root is a unique gap in T |
| joint | 37 | 1 | Fully covered joint test, then the possible endpoint sizes |
| individual | 18 | 0 | Restrictions on an individual test and the final four-vertex calculation |

A satisfiable endpoint-size case is expected for 2,2,2 in the joint calculation. It is a control for a necessary condition. No branch of this calculation claims an incompatible eight-column example.

### Encoding details

* [splits.py](https://github.com/ururk/left-to-solve-biology/blob/12fec61e07855f6c4408187c45d310240825394e/notes/perfect-phylogeny-local-obstructions-four-states/ururk-5/splits.py) adapts the Boolean encoding of #3587. Membership is per leaf and block, with x implicit. Intersections are disjunctions of joint memberships. Connectivity is computed by removing a vertex other than the first, requiring that it meets the connected remainder. The routine One fixes two conflict supports up to renaming ordinary columns. It orders the two possible sizes and takes an initial and a terminal segment with union all ordinary columns. Split instead tries all orientations for zero or one special column and records a displaying choice after each deletion. Fixed orders use the same conflict test.
* The ten-row group adds the eight cases with a low exceptional split, one case with two gaps at every row, five cases where x is a unique gap of T and sixteen where x is a unique gap of J. In the two-gap case name the sides of each exceptional column so that orientation zero is used when deleting the other exceptional column. The two columns may then be exchanged to order the counts of the two off-diagonal orientation choices. The designated low column is among the five remaining columns.
* [unique.py](https://github.com/ururk/left-to-solve-biology/blob/12fec61e07855f6c4408187c45d310240825394e/notes/perfect-phylogeny-local-obstructions-four-states/ururk-5/unique.py) treats each nonsingleton as a vertex. Weak conflicts include either or both noninitial T vertices. With both orientations weakly failing, every conflict for the orientation used without T must contain a T vertex. In the one-failure case the two deep conflicts must miss A. At least one includes J, so its away side must miss A. The code also checks necessary conditions after removing each of the first nine non-root rows that lie in A. In an actual rooted display order the active clades by increasing depth of their common ancestors. Among a clade and the clades ranked later, the connected component of the former is inside it. The variables named live require the reachable vertices in this component, which must avoid the corresponding earlier class. Testing a subset of the A rows is sufficient for this necessary condition. When x is a gap of T the additional deeper check uses an order bit per deletion, excluding conflicts for the chosen order of the last two blocks.
* [median.py](https://github.com/ururk/left-to-solve-biology/blob/12fec61e07855f6c4408187c45d310240825394e/notes/perfect-phylogeny-local-obstructions-four-states/ururk-5/median.py) checks the joint and individual cases. Each uses the minimal-incompatibility conditions for the split test. With a root gap, the local display of the original T is checked separately, allowing a separate choice for the binary column omitting x. Terminal splits the composite side into two blocks and requires a display of the two other terminal cuts with the ordinary columns. In the all-covered joint test the original display must realize at least one of the two remaining middles. The four-corner restriction is imposed only upon merging an original binary gap. The last calculation recomputes the connected conflict after removing each candidate essential row.
* [check.py](https://github.com/ururk/left-to-solve-biology/blob/12fec61e07855f6c4408187c45d310240825394e/notes/perfect-phylogeny-local-obstructions-four-states/ururk-5/check.py) lists the ranges and expected answers. Ordinary columns are exchangeable within the deletion groups. Root-gap orientation names can be reversed to put the distinguished low split first among the deletion modes when needed. For a joint test with a root gap, no such sorting of deletion modes is imposed. Row and column sorting within exchangeable classes is valid by taking a lexicographically largest row-major matrix in the permitted orbit. The noninitial T blocks may be named by size when there is no prescribed deep order. At an outgroup gap of T the first-block groups are sorted by their sizes instead.

Prepared for @ururk by Codex (gpt-6). Uses @npnelson's singleton argument, the merger and Helly methods from @Jerry1-cell's PR 312, the reference-tree cover implementation of @retiredrats, the grid of Shutters, Vakati and Fernández-Baca and the earlier project notes #3202, #3204, #3587 and #3662. This mathematical upper-bound argument is outside the project's numerical lower-bound witness contract.

## Appendix with the reviewed programs

The four code blocks below reproduce [candidate 3727](https://github.com/ururk/left-to-solve-biology/tree/12fec61e07855f6c4408187c45d310240825394e/notes/perfect-phylogeny-local-obstructions-four-states/ururk-5) byte for byte. Save them in one directory under the indicated names. The text above uses absolute links for the four programs. [Independent reviewer @vick33 confirmed the result in desk note 3857](https://lefttosolve.com/api/desk/board?problem=perfect-phylogeny-local-obstructions-four-states&since=3856). This note extends [the partial-split argument in PR 351](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/351).

### splits.py

```python
"""Partial split clauses adapted from the check for #3587.
Split also handles h=0 here. With order=False the ordinary columns
are not sorted by the designated orientation of the deletion witness.
"""

from pysat.card import CardEnc, EncType
from pysat.formula import IDPool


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
    def __init__(self, k, h, N, alpha=True, sort=True, order=True):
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
                for b in range(a if order else 0):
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
                if h and s < (1 << t):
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
```

### unique.py

```python
"""Unique-gap tests for one three-block column."""

from itertools import combinations, permutations

from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from splits import Split


def profiles(k, t, bin_gap, extra_gaps):
    return (
        [(2, 0)] * (k - len(t) - bin_gap)
        + [(2, 1)] * bin_gap
        + list(zip(t, extra_gaps))
    )


class Mixed(Split):
    def g(self, i, j):
        if self.col[i] == self.col[j]:
            return -self.true
        return self.V.id(("g", min(i, j), max(i, j)))

    def L(self, v, r):
        if r == -1:
            i = self.col[v]
            return (
                self.true if not self.prof[i][1] and v == self.w[i][0] else -self.true
            )
        return self.V.id(("L", v, r))


class Twin(Mixed):
    def __init__(self, k, N, U, which, limit=True):
        # Last two columns are binary unknown and ternary anchored.
        # U = counts in ordinary deletions choosing 0,1B,1C.
        self.k = k
        self.t = t = k - 2
        self.N = N
        self.prof = prof = profiles(k, [3], 1, [0])
        self.V = IDPool()
        self.cnf = []
        self.connected = {}
        self.true = self.V.id("true")
        self.add(self.true)
        col = self.col = []
        self.w = []
        for i, (d, b) in enumerate(prof):
            self.w.append(list(range(len(col), len(col) + d)))
            col.extend([i] * d)
        L = self.L
        gap = self.gap = []
        for i, (d, b) in enumerate(prof):
            w = self.w[i]
            g = []
            for r in range(N - 1):
                row = [L(v, r) for v in w]
                self.atmost(row, 1)
                g.append(self.conj(*[-a for a in row]))
            gap.append(g)
            self.atmost(g, 5 - d - b)
            for j, v in enumerate(w):
                self.atleast([L(v, r) for r in range(N - 1)], 2 - int(not b and not j))
        for r in range(N - 1):
            self.add(*[gap[i][r] for i in range(k)])
        for i in range(len(col)):
            for j in range(i):
                if col[i] == col[j]:
                    continue
                val = self.disj(
                    *[self.conj(L(i, r), L(j, r)) for r in range(-1, N - 1)]
                )
                self.add(-self.g(i, j), val)
                self.add(self.g(i, j), -val)
        A = [t, k - 1, *range(t)]
        for r in range(N - 2):
            self.lex(
                [L(v, r) for i in A for v in self.w[i]],
                [L(v, r + 1) for i in A for v in self.w[i]],
            )
        assign = [j for j, count in enumerate(U) for _ in range(count)]
        assert len(assign) == t
        for i in range(t - 1):
            if assign[i] == assign[i + 1]:
                self.lex(
                    [L(v, r) for r in range(N - 1) for v in self.w[i]],
                    [L(v, r) for r in range(N - 1) for v in self.w[i + 1]],
                )
        if limit:
            for i, (d, b) in enumerate(prof):
                for v in self.w[i]:
                    for r in range(-1, N - 1):
                        if r < 0 and not b:
                            continue
                        gate = gap[i][r] if r >= 0 else self.true
                        reject = [
                            self.conj(L(u, r), -self.g(u, v))
                            for u in range(len(col))
                            if col[u] != i
                        ]
                        self.add(-gate, *reject)
        _a, b, c = self.w[k - 1]
        _z0, z1 = self.w[t]
        left = [w[1] for w in self.w[:t]]

        def conflict(cliques, side, deep=None):
            links = self.conn(sum(1 << x for x in cliques))
            outgoing = []
            for v in cliques:
                prior = self.w[col[v]][0] if col[v] != t else self.w[t][1 - side]
                out = [self.g(w, prior) for w in cliques if w != v]
                if deep is not None and col[v] == k - 1:
                    out.extend(self.g(w, deep) for w in cliques if w != v)
                outgoing.append(self.disj(*out))
            return self.conj(links, *outgoing)

        for r in range(2, 6):
            for S in combinations(left + [b, c], r):
                self.add(-conflict(S, 0))
        for h in range(2):
            need = [left[i] for i, o in enumerate(assign) if bool(o) == bool(h)]
            admit = []
            for r in range(1, 5):
                for P in combinations(left + [b, c], r):
                    z = conflict((*P, self.w[t][h]), h)
                    if (
                        (which == 1 and h == 1)
                        or any(v not in P for v in need)
                        or (h == 0 and which == 0 and (b not in P and c not in P))
                    ):
                        self.add(-z)
                    else:
                        admit.append(z)
            if not (which == 1 and h == 1):
                self.add(*admit)
        if which == 1:
            # Both deeper possibilities fail, and all active left sets in each
            # minimal failing subsystem must avoid the root class A.

            for i, (first, last) in enumerate([(b, c), (c, b)]):
                need = [left[j] for j, o in enumerate(assign) if o == 1 + i]
                if i == 0:
                    need.append(z1)
                witnesses = []
                for r in range(1, 5):
                    for P in combinations(left + [z1], r):
                        z = conflict((*P, last), 1, first)
                        if any(v not in P for v in need):
                            self.add(-z)
                        else:
                            witnesses.append(z)
                self.add(*witnesses)
        else:
            # Sort the two unconstrained non-root mixed states by cardinality only.
            self.atleast(
                [L(b, r) for r in range(N - 1)] + [-L(c, r) for r in range(N - 1)],
                N - 1,
            )


def groups(k, which):
    if which == 0:
        for p in range(4):
            if k - 2 - p <= 4:
                yield (p, k - 2 - p, 0)
    else:
        for p in range(5):
            for u in range(4):
                v = k - 2 - p - u
                if v >= 0 and v <= 4 and u + v <= 4:
                    yield (p, u, v)


class Sensitive(Twin):
    def __init__(self, k, N, U):
        super().__init__(k, N, U, 1)
        t = self.t
        L = self.L
        z0, z1 = self.w[t]
        a, b, c = self.w[-1]
        self.add(-self.g(z1, a))
        self.atmost([L(a, r) for r in range(N - 1)], 9)
        if U[1] + U[2] == 4:
            self.atleast([L(a, r) for r in range(N - 1)], N - 10)
        left = [w[1] for w in self.w[:t]]
        # Quantify deletion of every potentially essential taxon of A. Both
        # deeper conflicts survive this deletion under orientation 1.
        for r in range(min(9, N - 1)):
            mark = L(a, r)
            active = left + [z0, b, c]

            def rank(i, j, r=r):
                return (
                    self.V.id(("rank", r, i, j))
                    if i < j
                    else -self.V.id(("rank", r, j, i))
                )

            def live(i, j, r=r):
                return self.V.id(("reach", r, i, j)) if i != j else self.true

            def meet(i, j, r=r):
                if self.col[i] == self.col[j]:
                    return -self.true
                return self.disj(
                    *[self.conj(L(i, q), L(j, q)) for q in range(N - 1) if q != r]
                )

            for i, j, z in permutations(active, 3):
                self.add(-rank(i, j), -rank(j, z), rank(i, z))
            for i in active:
                opp = z1 if i == z0 else self.w[self.col[i]][0]
                for j in active:
                    if j == i:
                        continue
                    self.add(-mark, -live(i, j), -meet(opp, j))
                    adj = meet(i, j)
                    self.add(-mark, -rank(i, j), -adj, live(i, j))
                    for v in active:
                        if v in (i, j):
                            continue
                        self.add(
                            -mark, -live(i, v), -rank(i, j), -meet(v, j), live(i, j)
                        )


class Sole(Mixed):
    def __init__(self, k, m, N, orient, deficit=0, prescribe=True):
        t = self.t = k - 1
        self.k = k
        self.h = 1
        self.N = N
        self.prof = prof = [(2, 0)] * t + [(m, 1)]
        self.V = IDPool()
        self.cnf = []
        self.connected = {}
        self.true = self.V.id("true")
        self.add(self.true)
        col = self.col = []
        self.w = []
        for i, (d, b) in enumerate(prof):
            self.w.append(list(range(len(col), len(col) + d)))
            col.extend([i] * d)
        L = self.L
        self.gap = gap = []
        for i, (d, b) in enumerate(prof):
            w = self.w[i]
            g = []
            for r in range(N - 1):
                row = [L(v, r) for v in w]
                self.atmost(row, 1)
                g.append(self.conj(*[-a for a in row]))
            gap.append(g)
            self.atmost(g, 5 - d - b)
            for j, v in enumerate(w):
                self.atleast([L(v, r) for r in range(N - 1)], 2 - int(not b and not j))
        for r in range(N - 1):
            self.add(*[gap[i][r] for i in range(k)])
            if deficit:
                # Require two ordinary gap occurrences at taxa outside the mixed gaps.
                for i in range(t):
                    self.add(gap[t][r], *[gap[j][r] for j in range(t) if j != i])
        for i in range(len(col)):
            for j in range(i):
                if col[i] == col[j]:
                    continue
                val = self.disj(
                    *[self.conj(L(i, r), L(j, r)) for r in range(-1, N - 1)]
                )
                self.add(-self.g(i, j), val)
                self.add(self.g(i, j), -val)
        A = [t, *range(t)]
        for r in range(N - 2):
            self.lex(
                [L(v, r) for i in A for v in self.w[i]],
                [L(v, r + 1) for i in A for v in self.w[i]],
            )
        assign = [j for j, count in enumerate(orient) for _ in range(count)]
        assert len(assign) == t
        for i in range(t - 1):
            if assign[i] == assign[i + 1]:
                self.lex(
                    [L(v, r) for r in range(N - 1) for v in self.w[i]],
                    [L(v, r) for r in range(N - 1) for v in self.w[i + 1]],
                )
        special = self.w[t]
        left = [w[1] for w in self.w[:t]]

        def obstruct(cliques, first):
            links = self.conn(sum(1 << x for x in cliques))
            outgoing = []
            for v in cliques:
                prior = first if col[v] == t else self.w[col[v]][0]
                outgoing.append(
                    self.disj(*[self.g(w, prior) for w in cliques if w != v])
                )
            return self.conj(links, *outgoing)

        for r in range(2, 6):
            for S in combinations(left, r):
                self.add(-obstruct(S, None))
        for a, first in enumerate(special):
            required = [i for i, b in enumerate(assign) if b == a]
            witnesses = []
            for r in range(2, 6):
                for S in combinations(left + [v for v in special if v != first], r):
                    if not any(v in special for v in S) or not any(
                        v in left for v in S
                    ):
                        continue
                    z = obstruct(S, first)
                    if all(left[i] in S for i in required):
                        witnesses.append(z)
                    else:
                        self.add(-z)
            self.add(*witnesses)
        # Arity minimality at gaps requires a blocker of every merger.
        for i, (d, b) in enumerate(prof):
            for v in self.w[i]:
                for r in range(-1, N - 1):
                    if r < 0 and not b:
                        continue
                    gate = gap[i][r] if r >= 0 else self.true
                    reject = [
                        self.conj(L(u, r), -self.g(u, v))
                        for u in range(len(col))
                        if col[u] != i
                    ]
                    self.add(-gate, *reject)


def deeper(G, o):
    left = [w[1] for w in G.w[:-1]]
    assign = [j for j, count in enumerate(o) for _ in range(count)]
    for a, first in enumerate(G.w[-1]):
        possible = [j for j, h in enumerate(assign) if h == a]
        if not possible:
            continue
        U, V = [v for v in G.w[-1] if v != first]
        mode = [G.V.id(("second", j)) for j in possible]
        for second, last in ((U, V), (V, U)):
            for m in range(1, 5):
                for P in combinations(left, m):
                    T = (*P, last)
                    out = [
                        G.disj(*[G.g(G.w[G.col[v]][0], w) for w in T if w != v])
                        for v in P
                    ]
                    out.append(G.disj(*[G.g(second, w) for w in P]))
                    bad = G.conj(G.conn(sum(1 << x for x in T)), *out)
                    for j, z in zip(possible, mode):
                        if left[j] not in T:
                            G.add(-bad, z if last == U else -z)
    return G


def distinct(G):
    for x in range(-1, G.N - 1):
        for y in range(-1, G.N - 1):
            if x == y:
                continue
            G.add(*[G.conj(G.L(v, x), -G.L(v, y)) for w in G.w for v in w])
    return G


def low(G):
    low = []
    for i, (d, b) in enumerate(G.prof):
        a = G.V.id(("low", i))
        low.append(a)
        for cl in CardEnc.atmost(
            G.gap[i], 4 - d - b, vpool=G.V, encoding=EncType.seqcounter
        ).clauses:
            G.add(-a, *cl)
    G.add(*low)
    return G
```

### median.py

```python
"""Median tests. Terminal uses the first column as an individual test.
Linked uses the first two columns as the two splits of a joint test.
"""

from functools import lru_cache
from itertools import combinations, product

from pysat.card import CardEnc, EncType
from splits import Split


class Terminal(Split):
    def __init__(self, N, h, cap=2, acase=0):
        # Use h=1 only when every taxon has a gap and x has gap in last binary.
        super().__init__(5, h, N, False, False)
        V = self.V
        L = self.members
        R = self.exclusions
        self.atmost(self.gap[0], 2)
        if h:
            for r in range(N - 1):
                self.add(*[g[r] for g in self.gap])
        for i in range(1, 4 - h):
            for a in range(1 << h):
                self.lex(
                    [op(i, r) for r in range(N - 1) for op in (L, R)],
                    [op(i + 1, r) for r in range(N - 1) for op in (L, R)],
                    self.conj(self.mode[i][a], self.mode[i + 1][a]),
                )
        # Refine the BC side into two nonsingleton classes. Check B|AC and C|AB
        # together with the four other splits (before any merger).
        w = [(2 * i, 2 * i + 1) for i in range(5)] + [(10, 11), (12, 13)]

        def member(i, r):
            if i < 10:
                if r < 0:
                    return self.true if i % 2 and i // 2 < 5 - h else -self.true
                return (R if i % 2 else L)(i // 2, r)
            if r < 0:
                return (
                    self.true
                    if (i % 2 == 0 and i == 10 and acase == 0)
                    or (i % 2 == 1 and (i == 13 or acase == 1))
                    else -self.true
                )
            if i % 2 == 0:
                return V.id(("bc", i, r))
            return self.disj(
                member(0 if not acase else 1, r), member(12 if i == 11 else 10, r)
            )

        for r in range(N - 1):
            B, C = member(10, r), member(12, r)
            z = member(1 - acase, r)
            self.add(-z, B, C)
            self.add(-B, z)
            self.add(-C, z)
            self.add(-B, -C)
        for i in (10, 12):
            self.atleast([member(i, r) for r in range(-1, N - 1)], 2)
        self.atleast([member(i, r) for i in (0, 1) for r in range(-1, N - 1)], N - 2)

        @lru_cache(None)
        def meet(v, u):
            if v // 2 == u // 2:
                return -self.true
            if v > u:
                return meet(u, v)
            return self.disj(
                *[self.conj(member(v, r), member(u, r)) for r in range(-1, N - 1)]
            )

        @lru_cache(None)
        def linked(P):
            if len(P) == 1:
                return self.true
            return self.disj(
                *[
                    self.conj(
                        linked(P[:i] + P[i + 1 :]),
                        self.disj(*[meet(z, P[i]) for z in P if z != P[i]]),
                    )
                    for i in range(1, len(P))
                ]
            )

        def bad(P):
            P = tuple(P)
            return self.conj(
                linked(P),
                *[self.disj(*[meet(v ^ 1, u) for u in P if u != v]) for v in P],
            )

        def rooted(special):
            left = [2, 4, 6, special, 10 + int(not acase), 12]
            return self.conj(
                *[-bad(p) for count in range(2, 6) for p in combinations(left, count)]
            )

        self.add(rooted(8), rooted(9) if h else -self.true)
        if cap >= 2:
            # No binary gap assignment can produce a smaller obstruction of at most cap columns.
            for count in range(2, cap + 1):
                for I in combinations(range(1, 5), count):
                    for P in product(*(w[i] for i in I)):
                        z = bad(P)
                        for v in P:
                            for r in range(-1, N - 1):
                                gate = (
                                    self.gap[v // 2][r]
                                    if r >= 0
                                    else self.true
                                    if v // 2 == 4 and h
                                    else -self.true
                                )
                                self.add(
                                    -z, -gate, *[-member(u ^ 1, r) for u in P if u != v]
                                )
            for v in range(2, 10):
                for b in (acase, 10, 12):
                    for c in (acase, 10, 12):
                        if c == b:
                            continue
                        for r in range(-1, N - 1):
                            gate = (
                                self.gap[v // 2][r]
                                if r >= 0
                                else self.true
                                if v // 2 == 4 and h
                                else -self.true
                            )
                            self.add(
                                -gate,
                                -member(b, r),
                                -meet(v, b),
                                -meet(v, c),
                                -meet(v ^ 1, c),
                            )


class Linked(Split):
    def __init__(self, n, h=0, k=5, med=0):
        super().__init__(k, h, n, False, False, False)
        # h=0 and no symmetry of columns allowed. h=1 outgroup gap last.
        # Use two low columns at 0 and 1. Outgroup in middle or below side.
        L, R = self.members, self.exclusions
        for r in range(n - 1):
            self.add(-self.gap[0][r], self.gap[1][r])
            self.add(-self.gap[1][r], self.gap[0][r])
            self.add(-L(1, r), -L(0, r) if not med else L(0, r))
        self.atmost(self.gap[0], 2)
        self.atleast(
            [self.conj((L if med else R)(0, r), R(1, r)) for r in range(n - 1)], 1 + med
        )
        for r in range(n - 1):
            # Taxa at an endpoint must have a gap among other columns
            if k == 5 and h == 0:
                self.add(
                    -L(0, r) if not med else -R(0, r),
                    *[self.gap[i][r] for i in range(2, k)],
                )
                self.add(-L(1, r), *[self.gap[i][r] for i in range(2, k)])
        for i in range(2, k - 1 - h):
            self.lex(
                [op(i, r) for r in range(n - 1) for op in (L, R)],
                [op(i + 1, r) for r in range(n - 1) for op in (L, R)],
            )


def audit(med, cap):
    G = Linked(11, 1, 5, med)
    for r in range(10):
        G.add(*[g[r] for g in G.gap])

    def get(v, r):
        j = v // 2
        if r < 0:
            return G.true if v % 2 and j < 4 else -G.true
        return (G.members if v % 2 == 0 else G.exclusions)(j, r)

    @lru_cache(None)
    def W(v, r):
        if v >= 0:
            return get(v, r)
        if v == -1:
            return G.conj(get(0 if med else 1, r), get(3, r))  # central T state
        return G.disj(get(1 if med else 0, r), get(2, r))

    @lru_cache(None)
    def meet(u, v):
        if u == v:
            return G.true
        if u > v:
            return meet(v, u)
        return G.disj(*[G.conj(W(u, r), W(v, r)) for r in range(-1, 10)])

    def bad(P):
        @lru_cache(None)
        def linked(U):
            if len(U) == 1:
                return G.true
            return G.disj(
                *[
                    G.conj(
                        linked(U[:i] + U[i + 1 :]),
                        G.disj(*[meet(z, U[i]) for z in U if z != U[i]]),
                    )
                    for i in range(1, len(U))
                ]
            )

        return G.conj(
            linked(P), *[G.disj(*[meet(v ^ 1, u) for u in P if u != v]) for v in P]
        )

    # At x the original pair forces median Z to be impossible. Require
    # at least one of the two other medians. Any feasible root orientation may be used.
    def works(endpoint, last):
        p = [endpoint, -2 if not med else -1, 4, 6, last]
        return G.conj(*[-bad(z) for m in range(2, 6) for z in combinations(p, m)])

    Q = [G.disj(works(i, 8), works(i, 9)) for i in [0, 2]]
    G.add(*Q)
    for h in range(2, cap + 1):
        for I in combinations([2, 3, 4], h):
            for P in product(*[(2 * i, 2 * i + 1) for i in I]):
                z = bad(P)
                for v in P:
                    for r in range(-1, 10):
                        g = (
                            G.gap[v // 2][r]
                            if r >= 0
                            else G.true
                            if v >= 8
                            else -G.true
                        )
                        G.add(-z, -g, *[-W(u ^ 1, r) for u in P if u != v])
    ts = (med, 2, -1)
    for v in range(4, 10):
        for a in ts:
            for b in ts:
                if a == b:
                    continue
                for r in range(-1, 10):
                    g = G.gap[v // 2][r] if r >= 0 else G.true if v >= 8 else -G.true
                    G.add(-g, -W(a, r), -meet(v, a), -meet(v, b), -meet(v ^ 1, b))
    return G, Q


def critical(minrows=2, many=4):
    G = Split(4, 0, 11, False, False)
    G.atmost(G.gap[0], 2)
    for i in range(1, 3):
        G.lex(
            [op(i, r) for r in range(10) for op in (G.members, G.exclusions)],
            [op(i + 1, r) for r in range(10) for op in (G.members, G.exclusions)],
        )
    # All unmasked root-class rows for the first conflict must be
    # individually necessary for the second (delete one; another can anchor
    # the first). They have at most one ordinary observation in this test.
    for side in (G.members, G.exclusions):
        necessary = []
        extra = []
        for y in range(10):

            def meet(i, j, op=G.members, y=y):
                return G.disj(
                    *[G.conj(op(i, r), G.members(j, r)) for r in range(10) if r != y]
                )

            def conn(P):
                if len(P) == 1:
                    return G.true
                return G.disj(
                    *[
                        G.conj(
                            conn(P[:i] + P[i + 1 :]),
                            G.disj(*[meet(v, P[i]) for v in P if v != P[i]]),
                        )
                        for i in range(1, len(P))
                    ]
                )

            bad = G.conj(
                conn(list(range(4))),
                *[
                    G.disj(*[meet(v, u, G.exclusions) for u in range(4) if u != v])
                    for v in range(4)
                ],
            )
            gap = G.disj(
                *[
                    G.conj(G.gap[i][y], G.gap[j][y])
                    for i, j in combinations(range(1, 4), 2)
                ]
            )
            necessary.append(G.conj(gap, side(0, y), -bad))
            extra.append(G.conj(side(0, y), -bad))

        if side == G.members:
            one = necessary, extra
        else:
            two = necessary, extra
    q = G.V.id("side")
    for gate, (poss, extra) in [(q, one), (-q, two)]:
        for cl in CardEnc.atleast(
            extra, many, vpool=G.V, encoding=EncType.seqcounter
        ).clauses:
            G.add(-gate, *cl)
        for cl in CardEnc.atleast(
            poss, minrows, vpool=G.V, encoding=EncType.seqcounter
        ).clauses:
            G.add(-gate, *cl)
    return G


def build(n, extra_limit=1, sz=2):
    G = Terminal(n, 0, 2, 0)
    L = G.members
    extra = []
    for r in range(n - 1):
        for i in range(2, 5):
            extra.append(
                G.conj(
                    G.gap[i][r],
                    G.disj(
                        *[
                            G.conj(G.gap[j][r], G.gap[z][r])
                            for j in range(i)
                            for z in range(j)
                        ]
                    ),
                )
            )
    G.atmost(extra, extra_limit)
    G.atleast([L(0, r) for r in range(n - 1)], sz)
    return G


class Avoid(Linked):
    def __init__(self, n, k=5):
        super().__init__(n, k=k)
        L, R = self.members, self.exclusions
        for r in range(n - 1):
            for i in range(2, k):
                self.add(-R(0, r), -R(1, r), -L(i, r))


def endpoints(k, a, b, h):
    N = a + b + h + 2
    G = Avoid(N, k)
    L, R = G.members, G.exclusions
    # Keep x and one duplicate in the middle class.
    for r in range(N - 1):
        if r < a:
            G.add(L(0, r))
        elif r < a + b:
            G.add(L(1, r))
        elif r == a + b:
            G.add(R(0, r))
            G.add(R(1, r))
        else:
            G.add(G.gap[0][r])
    for r in range(a + b):
        G.add(*[G.gap[i][r] for i in range(2, k)])

    return G
```

### check.py

```python
"""Run the finite SAT tests for the one-three-block reduction."""

import argparse
from itertools import combinations_with_replacement
from time import monotonic

from median import Terminal, audit, build, critical, endpoints
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver
from splits import One, Split

from unique import Sensitive, Sole, Twin, deeper, distinct, groups, low


def ten():
    for m, n in combinations_with_replacement(range(2, 6), 2):
        if m + n < 8:
            continue
        for g in (0, 1):
            q = One(n, m, 7)
            q.potential(10, g)
            yield ("binary-special", m, n, g), q, False
    # If all seven are partial splits, h>=2 needs exactly one low column,
    # and some degree-two row with the low column ordinary.
    q = Split(7, 2, 10, True)
    w = []
    for i in range(5):
        v = q.V.id(("low", i))
        w.append(v)
        for cl in CardEnc.atmost(
            q.gap[i], 2, vpool=q.V, encoding=EncType.seqcounter
        ).clauses:
            q.add(-v, *cl)
    q.add(*w)
    yield ("binary-double",), q, False
    for o in combinations_with_replacement(range(5), 3):
        if sum(o) == 6:
            G = deeper(distinct(low(Sole(7, 3, 10, o))), o)
            yield ("T", o), G, False
    for w in (0, 1):
        for o in groups(7, w):
            q = Sensitive(7, 10, o) if w else Twin(7, 10, o, 0)
            yield ("J", w, o), distinct(low(q)), False


def partial():
    for k in (7, 6):
        for N in range(5 if k == 7 else 11, 30):
            for m, n in combinations_with_replacement(range(2, 6), 2):
                if m + n < k + 1:
                    continue
                for gaps in range(3):
                    G = One(n, m, k)
                    G.potential(N, gaps)
                    if k == 7 and gaps < 2 and 11 <= N <= 20:
                        yield ("special", k, N, n, m, gaps), G, False
                        G = One(n, m, k)
                        G.potential(N, gaps)
                    indicators = []
                    for i in range(k - 1):
                        h = [
                            G.conj(-G.members(i, r), -G.exclusions(i, r))
                            for r in range(N - 1)
                        ]
                        a = G.V.id(("low", i))
                        indicators.append(a)
                        for c in CardEnc.atmost(
                            h, 2, vpool=G.V, encoding=EncType.seqcounter
                        ).clauses:
                            G.add(-a, *c)
                    G.add(*indicators)
                    yield ("ordinary", k, N, n, m, gaps), G, False


def unique_j(which):
    for k in (7, 8, 9):
        for N in range(11, 3 * k - int(k == 7)):
            for o in groups(k, which):
                if which == 1 and o[1] + o[2] == 4 and N > 19:
                    continue
                G = Sensitive(k, N, o) if which else Twin(k, N, o, 0)
                if k == 7:
                    low(G)
                distinct(G)
                yield ("J", which, k, N, o), G, False


def unique_t():
    for k in (7, 8, 9):
        last = 19 if k == 7 else (3 * (k - 1) + 4) // 2
        for N in range(11, last + 1):
            for o in combinations_with_replacement(range(5), 3):
                if sum(o) != k - 1:
                    continue
                G = Sole(k, 3, N, o, int(k > 7))
                if k == 7:
                    low(G)
                deeper(distinct(G), o)
                yield ("T", k, N, o), G, False


def joint():
    G, _ = audit(0, 2)
    yield ("covered", 11), G, False
    for total in range(4, 10):
        for a in range(2, total // 2 + 1):
            b = total - a
            for h in range(3):
                yield (
                    ("endpoints", a, b, h),
                    endpoints(5, a, b, h),
                    (a, b, h) == (2, 2, 2),
                )


def individual():
    for n in range(11, 14):
        for a in (0, 1):
            yield ("covered", n, a), Terminal(n, 1, 2, a), False
        yield ("root in A", n), Terminal(n, 0, 2, 1), False
        yield ("large away", n), build(n, 26 - 2 * n, 3), False
        G = build(n, 26 - 2 * n, 2)
        G.atmost([G.members(0, r) for r in range(n - 1)], 2)
        G.atmost([G.V.id(("bc", 10, r)) for r in range(n - 1)], 1)
        yield ("small root class", n), G, False
    for which in (0, 1):
        G = build(11, 1, 2)
        for r in range(10):
            for j in range(1, 5):
                G.add(-G.V.id(("bc", 10, r)), -G.members(j, r))
        if which == 0:
            G.atleast([G.V.id(("bc", 12, r)) for r in range(10)], 4)
        else:
            G.atmost([G.conj(*[-g[r] for g in G.gap]) for r in range(10)], 0)
        yield ("large Y" if which == 0 else "one root", 11), G, False
    yield ("essential leaves", 11), critical(), False


if __name__ == "__main__":
    cases = {
        "partial": partial,
        "ten": ten,
        "joint": joint,
        "individual": individual,
        "two": lambda: unique_j(0),
        "one": lambda: unique_j(1),
        "ternary": unique_t,
    }
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--solver", default="cadical195")
    ap.add_argument("names", nargs="*", help=", ".join(cases))
    args = ap.parse_args()
    for family in args.names or cases:
        count = positive = 0
        st = monotonic()
        for name, G, want in cases[family]():
            with Solver(name=args.solver, bootstrap_with=G.cnf) as S:
                got = S.solve()
            print(
                family,
                name,
                "SAT" if got else "UNSAT",
                round(monotonic() - st, 2),
                flush=True,
            )
            if want != got:
                raise ValueError((name, want, got))
            count += 1
            positive += int(got)
        print("PASS", family, count, positive, "positive", flush=True)
```
