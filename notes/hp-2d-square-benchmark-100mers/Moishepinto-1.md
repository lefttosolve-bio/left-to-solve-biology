# S100a at 49 contacts — a smaller search and a Lean audit

**Moishepinto · Research note for independent review · 26 December 2026**

For the [S100a sequence in the square HP benchmark](https://lefttosolve.com/biology/p/hp-2d-square-benchmark-100mers), let K contain the 55 H sites and the nine P sites flanked by H. Count the sides of its bounding rectangle in lattice sites and write them as w ≤ h.

**Partial result.** If a legal fold scores at least 49 contacts, then K must be connected, w must be at least 6, and h at most 14. The following 25 sizes are all that remain under this reduction. Some may be impossible for other reasons.

| Short side w | Long sides h left to check |
|---|---|
| 6 | 11 through 14 |
| 7 | 10 through 14 |
| 8 | 8 through 14 |
| 9 | 9 through 13 |
| 10 | 10 through 12 |
| 11 | 11 |

The program below checks the exclusions. Lean proves the 48-contact witness, the perimeter and projection bounds, the count of 25 sizes conditional on the strip result, and the impossibility of four specific 49-contact H assignments from a longer replay. **The enumeration is external to Lean.** There is no proof here that those four records cover the 25 sizes. This note requests review of a partial verification and claims no new global optimum, settlement or priority for the earlier computation.

## Credit and scope

The 48-contact benchmark goes back to [Lesh, Mitzenmacher and Whitesides](https://www.cs.mcgill.ca/~sue/papers/hp-model.pdf). The explicit walk used here comes from [mrcoven94, #472](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/472). See also [#564](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/564) for earlier bounds and row methods. **bigdog69-lab reported the full S100a exclusion earlier**, in [the update to #775](https://github.com/lefttosolve-bio/left-to-solve-biology/issues/775#issuecomment-7731185533). I used [the pinned source, including the final 49-contact scan](https://github.com/bigdog69-lab/left-to-solve-biology/tree/1b412d999bb003055c409b74d331110a0bb080db/research/hp-100mers), its geometric arguments, and its control walks. [#921](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/921) is the related S100b submission.

Other relevant work includes [tomduenas, #976](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/976), [JustinFleenor, #1228](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1228), [drdedge, #1242](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1242), and [the project board](https://lefttosolve.com/api/desk/board?problem=hp-2d-square-benchmark-100mers). S-Cassini-5895 reported independent scans and shortcuts in notes 19184, 19310, 20077, 20175, 20211 and 20297. In particular the final color test on disconnected components comes from note 20077. justinehler quantified the one-CPU bottleneck in note 20968.

The contribution here is the small two-color placement checker for these strips, the combined reduction, the checks against independent inputs and the Lean development. The earlier computational work already treats the excluded shapes. All statements concern the stated lattice model.

## Reproduce the result

This note contains the complete sources in five named blocks. Save the raw note as `Moishepinto-1.md` in an empty directory. Review the sources and use the following commands. Lean needs only Std. The strip checker reads no data files, performs integer computations and requires NumPy 2 with `bitwise_count`. Use Python 3.12 on 64-bit Linux with assertions enabled.

```sh
python3 -I - <<'PY'
from pathlib import Path
s = Path("Moishepinto-1.md").read_text()
for name in ("Strips.py", "Certificate.lean", "Controls.py", "Small.py", "Negative.py"):
    lang = "lean" if name.endswith(".lean") else "python"
    tag = "### " + name + "\n\n" + chr(96)*3 + lang + "\n"
    assert s.count(tag) == 1
    text = s.split(tag,1)[1].split("\n" + chr(96)*3,1)[0]
    with open(name,"x") as f:
        f.write(text + "\n")
PY
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -I Strips.py
python3 -I Small.py
python3 -I Controls.py
export LEAN_PATH="$PWD" LEAN_NUM_THREADS=1
lean -DautoImplicit=false -DwarningAsError=true -o Certificate.olean Certificate.lean
leanchecker -v Certificate
python3 -I Negative.py
```

A successful strip run finishes with PASS and leaves the other boxes open. An unresolved fully assigned marked set stops the program with an error. A killed process, timeout or resource error establishes nothing. The checker never prints an enclosure for the global optimum.

### Local measurements

The checker for these exclusions processed 157,835,031 connected board representations in 402.825 seconds wall time with a peak recorded RSS of 1,163,688 KiB. I used one pinned CPU, a 2,000,000 KiB virtual memory limit, no network, Python 3.12.16 and NumPy 2.3.5. The project image pins NumPy 2.2.6. These are local timings. The separate Lean compilation and replay took 28.83 seconds. Neither run includes the old large native search.

| Connected case | Row paths before final height and reflection tests | Boards passed to the placement checker | Unresolved |
|---|---:|---:|---:|
| Width at most 4 | 0 | 0 | 0 |
| Width 5 | 37,922,476 | 13,027,593 | 0 |
| Width 6, height 15 or 16 | 3,167,875,820 | 89,206,461 | 0 |
| Width 7, height 15 | 175,986,608 | 55,600,977 | 0 |

The width-six graph counts all heights before pruning. Board counts include symmetry ties and smaller boards padded into a strip. These are counts of representations. The first and last entries of each final statistics vector give boards submitted to placement and unresolved terminal assignments. The other entries track successive filters, recursive visits, surviving visits and maximum depth.

## Why these cases suffice for the stated reduction

### Geometry

For a finite set A let p(A) be half the number of exposed sides. It equals twice the area minus the number of adjacent pairs, and also the number of horizontal runs plus the number of vertical runs. In S100a there are 39 consecutive HH bonds. With C nonconsecutive contacts, p(H) = 110 − 39 − C = 71 − C. So an improvement requires p(H) ≤ 22.

The nine singleton P residues Q have one-based indices 8, 19, 25, 38, 44, 55, 58, 87 and 98. Each has at least two H neighbors. Adding them to H cannot increase p, even within each component of K. Every extreme Q has an H in its extreme row or column, so the H and K boxes coincide. A connected K fills both coordinate projections, giving w + h ≤ 22 and wh ≥ 64. An H-free row inside the box contains a Q, which requires H immediately above and below. Thus two such rows cannot be consecutive. If h ≥ 15, then w ≤ 7. At w = 7 only h = 15 is possible. The three connected tests and the empty width-four graph exhaust the cases claimed.

### Disconnected K

The seven consecutive blocks of H or Q have lengths 4, 12, 2, 30, 7, 5 and 4. Every component contains whole blocks. A component with H half-perimeter budget t has area at most floor(t²/4) by the projection bound on the corresponding K component. This bound also holds for unions, by summing the separate bounds. Only one component can have budget below four and it needs at least three. If there were three or more components, group them into three nonempty parts with budgets a ≥ 3 and b,c ≥ 4. At a + b + c ≤ 22 their combined area is at most 62, proved independently by Lean.

Of the 63 unordered bipartitions, 25 meet both area bounds. Bound the larger component's budget by subtracting the minimum required by the smaller. Its short side is at most nine. A four-H-neighbor site must be an H with no P chain neighbor, called plain below. The suffix calculation minimizes further four-neighbor sites at each required number of candidate Q sites. Only two cuts survive that test. Separating colors kills both orientations of the cut isolating residues 7–10. Isolating residues 32–33 leaves 48 row lists in each phase. On each, too few distinct H of one color can touch a candidate Q. This works because the sequence contains no HPHPH and all 18 H neighbors of the nine Q in the chain are distinct.

### Row calculation

Python uses zero-based indices. The chain alternates colors. The H quotas are 28 and 27, the required Q counts are 4 and 5, and exactly 13 and 14 H labels respectively are plain. Both choices of first color are tried. In the general graph, adding row y below x costs the runs of y plus the new vertical starts in y outside x. With k sites in the latest row, d units left and j more nonempty rows, at most d − j new vertical runs can start. The area left is bounded by j times the smaller of the strip width and k + d − j. The code maximizes over j.

A non-H vacancy with at least two H neighbors is an X candidate. Credit it when two neighbors are already known. A pending bit tracks either a vacancy with exactly one known H neighbor or an H with all three known neighbors H. The next row finalizes both counts. No pending bit can gain a neighbor after the last row. The ten-entry suffix table gives a lower bound on the additional number of interiors for each demand from zero to nine, ignoring color. The colored recurrence swaps roles on descent and charges pending sites to the preceding row. A nonempty row transition consumes H, and a blank transition forces a nonempty successor. Every state depends on a strictly shorter unfinished search.

A board can be reflected horizontally, vertically or both. With both phases available, one representative has its first row no greater than its reverse, its last row and the reverse of the last row. Ties are retained. A suffix is skipped for length only if its greatest possible height is insufficient or adding a row would exceed the case limit.

### The tight 7 by 15 box

Here p(K) = p(H) = 22. Every K row and column is an interval. Every Q has exactly two H neighbors and no Q neighbor, so every X has exactly two H neighbors, including vacancies outside K. A gap inside an H row must be a horizontal Q with H on both sides. Its column has no other K. Such gaps cannot be adjacent or share an H. Dually a vertical gap requires a row containing just a vertical Q. Across such a row the bordering H masks intersect in exactly one column.

For two consecutive nonempty H rows, their spans have horizontal distance at most one. Connectivity provides a K edge between the rows. At most one endpoint can be Q and then it has a horizontal H neighbor. The transition remembers the last nonempty H row, whether the preceding row was blank, and the columns which have ended or contain a horizontal gap. It prohibits reopening a closed column. A column appearing again across a single blank row is handled before it is closed. The final mask and closed columns must cover the width. These are necessary conditions. The checker can retain additional boards.

### Why the packed placement test preserves a real fold

Each physical color uses one 64-bit mask. For strips of width 5 or 6, send (x,y) to x + 7y modulo 128 and keep the quotient by two as the bit. The low bit is the color. The four labeled moves add ±1 or ±7 before division. At 7 by 15, use the 8 by 16 torus with bit 4(y mod 16) + floor((x mod 8)/2) within each color. In both encodings the interior is injective and its one-step exterior collar is disjoint from it. For width 5 the interior indices lie between 0 and 116 and the side margins occupy unused residues modulo 7 before wrapping (−1 maps to 127). The exterior end rows map to 121–125 and 119–123. At width 6 the interior ends at 110, the side margins share the unused residue 6 modulo 7 before wrapping, and the end rows map to 121–126 and 112–117. On the torus the unused row and column provide the collar. Different exterior sites may coincide. The checker counts common vacant neighbors only in the interior. The ordinary P immediately next to an H cannot project onto an occupied interior site. More distant P are allowed every bit before propagation. No injectivity test is imposed on projected ordinary P positions. Restricting an ordinary P next to an H to avoid a saturated Q set is safe by the same collar property.

An H with exactly three H neighbors has only one possible P neighbor. If r such H share an interior vacancy, at least max(0,r−2) of them must be plain. The groups are disjoint. If this and the four-neighbor count use the plain quota, every group pays exactly its minimum. A group of two or more then requires Q at that vacancy, with no bond available to an H outside the group. A plain site must be an interior or a member of an overfull group. Independently, an X of H-degree two chosen as Q needs both its H neighbors. If an H touches k such X, at least max(0,k−1) incidences must be dropped. An omitted X can remove at most two. If no omission is available, both endpoints of every such candidate need a Q bond.

The sweep retains all nonreversing walks in the projected graph, keeping four incoming directions. Reversing an immediately preceding physical step would violate injectivity. The sweep may admit extra walks because of collisions in the projection. Every subset of the four H role classes of a color must have at least as many available sites as labels. Equality reserves them. The same test applies to all Q of each color. A marked singleton reserves its site. Every stipulated H site must be used, so a site available to only one H forces that assignment. In the code, array positions 5 through 99 represent residues 6 through 100. Dropping the first five P positions only relaxes the search. The checker branches on every bit of a smallest nonsingleton marked domain. It has no node cutoff. If no such domain remains, the checker stops as unresolved unless a necessary condition already failed.

All mask shifts use explicit unsigned words. Wraparound implements the projection and extraction of a lowest set bit. Arithmetic counts use Python integers or arrays bounded by the mask and batch sizes. The largest possible degree-two excess is 3 × 28 = 84, and the comparison uses signed 16-bit values. Cumulative branch lengths use NumPy's promoted integer sums. Timing does not affect any decision.

## What the Lean audit establishes

The file uses only Std. The kernel evaluates the translated mrcoven94 witness and checks the 39/48 split. `Shape.marked` proves the perimeter comparison by relabeling precisely the nine Q. `Shape.grid` counts directed east and north edges. `Shape.projection_bound` obtains a missing outward edge for every distinct occupied row and column, without assuming connectivity. `Shape.box_bound` proves both inequalities for a box with full projections.

Four complete H records came from a separate placement checker applied to 13,348,246 inputs captured in a longer replay of the credited native enumeration. They occur in three masks of sizes 8 by 10 and 8 by 9. These four are specific to that search order and propagation. `Audit.accounting` checks the H indices, distinct sites, 88 total H adjacencies and 39 chain bonds for each. `Audit.recorded_impossible` derives a contradiction from any legal embedding, including after any distance-preserving change of coordinates. Only three small patterns of fixed H positions are needed.

| Record | Fixed H positions needed | Contradiction forced by the walk |
|---|---:|---|
| A | 9 | P75 and P91 both occupy (−1,3) |
| B | 8 | The chain from H90 to H97 has to visit the occupied crossing at (−1,6) |
| C and D | 9 | P66 and P76 both occupy (5,0) |

`Shape.census` checks the 25 entries. `Shape.reduce_boxes` takes `StripResult` as an explicit premise. `Shape.finish_if_covered` has a second premise, `ResidualCoverage`, about completeness on the remaining sizes. Neither is introduced as an axiom. The second premise has no short certificate here. A reader can audit every claim about the four supplied records without relying on their provenance.

### Tests and independent checks

Lean 4.33.1 compiled the combined source with warnings treated as errors. A separate leanchecker replay succeeded. The printed axiom sets contain only subsets of propext, Classical.choice and Quot.sound. Negative.py checks that corrupting one anchor in each record and changing the witness score to 49 each cause rejection.

Small.py independently generates all connected row- and column-convex K sets with full projections in four small rectangles, then selects every allowed subset of degree-two Q sites with disjoint H neighbors. The exact transition function accepts all 13,495 pairs and agrees on both colors of X and interior counts. Of these, 1,164 have an H-free row or column.

Controls.py includes two synthetic walks with an exterior excursion. An optional first argument is the path to `tests/walk.txt.gz` in the pinned reference directory. I checked all 22,788 supplied walks for legality and score. Including the synthetic ones, 524 oriented placements fit the three tested rectangles, counting duplicates. Each retained its true positions under the tested propagation and pinning schedules. A known legal board also reaches the intended unresolved stop for each nonempty test phase.

As a separate check, I reran JustinFleenor's [#1228 source at a84226b](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1228/commits/a84226bb12df767f06db92b08b6d2413cdca473c) after deleting only the final odd-depth swap of l0 and l1 at lines 676–677, as [drdedge suggested](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1228#issuecomment-7946848740). The preceding loop already accounts for row parity. That local variant exhausted 202 buckets, rejected all 28,656 final cases and returned [48,49] in 443.59 seconds. This is a separate reproduction of an existing bound. The strip argument and Lean file do not depend on that run.

## Complete sources

The SHA-256 digests below apply after extraction with a final newline.

```text
b188b94acf65d036f051295953d8c67ae1f6ba3180d49c0a46829c62a06beef8  Strips.py
9459f57297fb301bcac704fc69295fbd0ea25a523192a8ad8de37c189e4ca208  Certificate.lean
afe40a5aedf653578eaab112d0b148edd05b27b29d73402295db7f445a847a44  Controls.py
f9b7608ed054b0d0781964e725634d7f563b42af44564b02303a1a9061b39467  Small.py
9177c351d4b1364543efb644abfdd07689f9a7ada475e45a9c3f1bc583e65c72  Negative.py
```

### Strips.py

```python
import numpy as np
import gc
import resource
from functools import cache
from time import process_time

def language(w):
    N = 1 << w
    n = [x.bit_count() for x in range(N)]
    a = [n[x & 1365] for x in range(N)]
    b = [n[x] - a[x] for x in range(N)]
    area = [[max((j * min(w, i + p - j) for j in range(p + 1))) for p in range(23)] for i in range(w + 1)]

    @cache
    def choices(x, m, d):
        out = []
        for y in range(int(not x), N):
            mm = m - n[y]
            dd = d - n[y & ~(y << 1)] - n[y & ~x]
            if dd < 0 or mm < 0 or mm > area[n[y]][dd]:
                continue
            left, right = (y << 1 & N - 1, y >> 1)
            ready = ~y & (left & right | (left | right) & x)
            pending = y & left & right & x | ~(y | ready) & (left | right | x)
            out.append((y, pending, mm, dd, a[ready], b[ready]))
        return out

    @cache
    def bound(x, t, m, d):
        if not m:
            return (0,) + (70,) * 9
        values = [70] * 10
        for y, u, r, k, g0, g1 in choices(x, m, d):
            q = g0 + g1 + n[t & y & ~x]
            z = n[t & y & x]
            c = bound(y, u, r, k)
            for j in range(10):
                v = z + c[j - q if j > q else 0]
                if v < values[j]:
                    values[j] = v
        return tuple(values)
    edges = [(), ()]
    paths = [0, 1]

    @cache
    def extend(x, t, m, d, h, q0, q1, i0, i1):
        if not m:
            assert h == q0 == q1 == 0
            return 1
        out = []
        for y, u, r, k, g0, g1 in choices(x, m, d):
            hh = h - a[y]
            if not 0 <= hh <= r:
                continue
            z = t & y & x
            j0 = i0 - b[z]
            j1 = i1 - a[z]
            if j0 < 0 or j1 < 0:
                continue
            e = t & y & ~x
            l0 = max(0, q0 - g0 - b[e])
            l1 = max(0, q1 - g1 - a[e])
            if bound(y, u, r, k)[l0 + l1] > j0 + j1:
                continue
            child = extend(y, u, r, k, r - hh, l1, l0, j1, j0)
            if child:
                out.append((y, child))
        if not out:
            return 0
        edges.append(out)
        paths.append(sum((paths[c] for y, c in out)))
        return len(edges) - 1
    if w == 9:
        separated(bound, extend, edges, paths)
        for f in (bound, extend, choices):
            f.cache_clear()
        return
    roots = [extend(0, 0, 55, 22, *v) for v in [(28, 4, 5, 13, 14), (27, 5, 4, 14, 13)]]
    print(w, [paths[i] for i in roots], len(edges), bound.cache_info(), extend.cache_info(), process_time(), flush=True)
    for f in (choices, bound, extend):
        f.cache_clear()
    return (roots, edges, paths)

def separated(bound, extend, edges, paths):
    blocks = []
    for i in M:
        if i - 1 not in M:
            blocks.append([])
        blocks[-1].append(i)
    assert [len(z) for z in blocks] == [4, 12, 2, 30, 7, 5, 4]
    assert max((a * a // 4 + b * b // 4 + c * c // 4 for a in range(3, 23) for b in range(4, 23) for c in range(4, 23 - a - b))) < len(M)

    def rows(k, x=0):
        if k == 1:
            yield x
        for r, f in edges[k]:
            yield from rows(f, x << 11 | r << 1)

    def near(v):
        a, b, c, d = (v >> 1, v << 1, v >> 11, v << 11)
        return (a | b | c | d, a & b | c & d | (a | b) & (c | d))

    def minp(v):
        return next((j for j in range(23) if j * j >= 4 * len(v)))
    passed = 0
    for number in range(1, 64):
        small, large = sorted(([i for j, z in enumerate(blocks) if number >> j & 1 == side for i in z] for side in (0, 1)), key=len)
        d = 22 - minp(small)
        if minp(large) > d:
            continue
        passed += 1
        h = [i for i in large if i in H]
        q = [i for i in large if i in Q]
        p = [i for i in h if roles[i][1:] == (0, 0)]
        if bound(0, 0, len(h), d)[len(q)] > len(p):
            continue
        want = [sum((i % 2 == c and roles[i][1] for i in h)) for c in (0, 1)]
        for phase in (0, 1):

            def a(z):
                return sum((i % 2 == phase for i in z))
            k = extend(0, 0, len(h), d, a(h), a(q), len(q) - a(q), a(p), len(p) - a(p))
            print('split', number, 'phase', phase, 'colored paths', paths[k], flush=True)
            for mask in rows(k):
                x = near(mask)[1] & ~mask
                hits = near(x)[0] & mask
                n = (hits & int('55' * 64, 16)).bit_count()
                assert sorted((n, hits.bit_count() - n))[0] < min(want) or sorted((n, hits.bit_count() - n))[1] < max(want)
    print('area admissible', passed, bound.cache_info(), extend.cache_info(), process_time())

def tight(w, height):
    N = 1 << w
    allcols = N - 1
    n = [x.bit_count() for x in range(N)]
    a = [n[x & 1365] for x in range(N)]
    b = [n[x] - a[x] for x in range(N)]
    span = [(1 << r.bit_length()) - (r & -r) if r else 0 for r in range(N)]
    holes = [r ^ span[r] for r in range(N)]
    allow = [r for r in range(1, N) if not holes[r] & (holes[r] << 1 | holes[r] << 2)]

    @cache
    def nextrows(x, t, closed, last):
        out = []
        for y in allow:
            if closed & span[y] or last & holes[y]:
                continue
            if x and (not (span[x] | span[x] >> 1 | span[x] << 1) & span[y]):
                continue
            if last and (not x) and (n[last & y] != 1):
                continue
            L, R = (y << 1 & N - 1, y >> 1)
            z = ~y & (L & R | (L | R) & x)
            if L & R & x & ~y:
                continue
            u = y & L & R & x | ~(y | z) & (L | R | x)
            v = t & y & ~x
            j = t & y & x
            end = closed | last & ~y | holes[y]
            out.append((y, u, end, y, a[z] + b[v], b[z] + a[v], b[j], a[j]))
        if x:
            out.append((0, x, closed, x, 0, 0, 0, 0))
        return out

    @cache
    def bound(x, t, closed, last, m, r):
        if not r:
            return (0,) + (70,) * 9 if m == 0 and x and (closed | x == allcols) else (70,) * 10
        values = [70] * 10
        for y, u, f, l, q0, q1, i0, i1 in nextrows(x, t, closed, last):
            s = m - n[y]
            if s < r // 2 or s > (w - n[f]) * (r - 1):
                continue
            c = bound(y, u, f, l, s, r - 1)
            if c[0] > 27:
                continue
            q = q0 + q1
            j = i0 + i1
            for k in range(10):
                v = j + c[k - q if k > q else 0]
                if v < values[k]:
                    values[k] = v
        return tuple(values)
    print(w, bound(0, 0, 0, 0, 55, height), bound.cache_info(), process_time(), flush=True)
    edges = [(), ()]
    paths = [0, 1]

    @cache
    def extend(x, t, closed, last, m, r, h, q0, q1, i0, i1):
        if not r:
            assert x and closed | x == allcols and (h == m == q0 == q1 == 0)
            return 1
        out = []
        for y, u, f, l, g0, g1, z0, z1 in nextrows(x, t, closed, last):
            s = m - n[y]
            hh = h - a[y]
            if s < r // 2 or s > (w - n[f]) * (r - 1) or (not 0 <= hh <= s):
                continue
            j0 = i0 - z0
            j1 = i1 - z1
            if j0 < 0 or j1 < 0:
                continue
            l0 = max(0, q0 - g0)
            l1 = max(0, q1 - g1)
            if bound(y, u, f, l, s, r - 1)[l0 + l1] > j0 + j1:
                continue
            child = extend(y, u, f, l, s, r - 1, s - hh, l1, l0, j1, j0)
            if child:
                out.append((y, child))
        if not out:
            return 0
        edges.append(out)
        paths.append(sum((paths[c] for y, c in out)))
        return len(edges) - 1
    roots = [extend(0, 0, 0, 0, 55, height, *v) for v in [(28, 4, 5, 13, 14), (27, 5, 4, 14, 13)]]
    print(w, [paths[i] for i in roots], len(edges), bound.cache_info(), extend.cache_info(), process_time(), flush=True)
    for f in (nextrows, bound, extend):
        f.cache_clear()
    return (roots, edges, paths)
S = 'PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHHPPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH'
assert len(S) == 100
H = [i for i in range(100) if S[i] == 'H']
Q = [i for i in range(1, 99) if S[i - 1:i + 2] == 'HPH']
M = sorted(H + Q)
roles = {i: (sum((j in H for j in (i - 1, i + 1))), sum((j in Q for j in (i - 1, i + 1))), sum((0 <= j < 100 and j not in M for j in (i - 1, i + 1)))) for i in H}
groups = [[[i for i in H if i % 2 == c and k == int(roles[i][2] > 0) + 2 * roles[i][1]] for k in range(4)] for c in (0, 1)]

def union(it):
    x = next(it)
    for v in it:
        x = x | v
    return x

def mask(z):
    return np.uint64(sum((1 << k for k in z)))
ALL = np.uint64(2 ** 64 - 1)
cnt = np.bitwise_count

def expand(roots, edges, w, low, high):
    rev = np.array([int(f'{i:0{w}b}'[::-1], 2) for i in range(1 << w)], np.int32)
    offset = np.array([0] + [len(e) for e in edges], np.int32).cumsum(dtype=np.int32)
    rows, children = np.array([v for e in edges for v in e], np.int32).T.copy()
    tallest = [0, 0]
    for e in edges[2:]:
        tallest.append(1 + max((tallest[y] for r, y in e)))
    zmax = np.array(tallest, np.int32)
    lut = np.array([[[sum((1 << (stride * y + x) // 2 for x in range(w) if (y + x) % 2 == c and r >> x & 1)) for r in range(1 << w)] for c in range(2)] for y in range(high)], dtype=np.uint64)

    def step(y, path, first, even, odd):
        for start in range(0, len(path), 32768):
            sl = slice(start, start + 32768)
            nodes = path[sl]
            beg, end = (offset[nodes], offset[nodes + 1])
            deg = end - beg
            idx = np.repeat(np.arange(len(nodes), dtype=np.int32), deg)
            loc = np.arange(len(idx), dtype=np.int32) + (end - deg.cumsum(dtype=np.int32))[idx]
            r, n = (rows[loc], children[loc])
            e, o = (even[sl][idx] | lut[y, 0, r], odd[sl][idx] | lut[y, 1, r])
            t = first[sl][idx]
            done = np.flatnonzero((n == 1) & (y + 1 >= low) & (y + 1 <= high) & (r >= t) & (rev[r] >= t))
            if len(done):
                yield (e[done], o[done])
            live = np.flatnonzero((n != 1) & (zmax[n] >= low - y - 1) & (y + 1 < high))
            if len(live):
                assert y + 1 < high
                yield from step(y + 1, n[live], t[live], e[live], o[live])
    for c, root in enumerate(roots):
        v = [(r, f) for r, f in edges[root] if r <= rev[r]]
        if v:
            r, f = np.array(v, np.int32).T
            buf = []
            size = 0
            for e, o in step(1, f, r, lut[0, 0, r], lut[0, 1, r]):
                buf.append((e, o))
                size += len(e)
                if size >= 30000:
                    yield (c, [np.concatenate(a) for a in zip(*buf)])
                    buf = []
                    size = 0
            if buf:
                yield (c, [np.concatenate(a) for a in zip(*buf)])
evenrow = np.uint64(1085102592571150095)
lsb = np.uint64(1229782938247303441)
msb = np.uint64(9838263505978427528)

def ltor(x, k):
    ev = evenrow if k == 0 else ~evenrow
    v = x & ev
    return x & ~ev | (v & ~lsb) >> 1 | (v & lsb) << 3

def rtor(x, k):
    ev = evenrow if k == 0 else ~evenrow
    v = x & ~ev
    return x & ev | (v & ~msb) << 1 | (v & msb) >> 3

def dirs(v, c):
    if stride == 8:
        return (ltor(v, c), rtor(v, c), v << 4 | v >> 60, v >> 4 | v << 60)
    if c:
        return (v, v << 1 | v >> 63, v << 4 | v >> 60, v >> 3 | v << 61)
    return (v >> 1 | v << 63, v, v << 3 | v >> 61, v >> 4 | v << 60)

def nbr(v, c):
    a, b, d, e = dirs(v, c)
    return a | b | d | e

def deg(v, c):
    a, b, d, e = dirs(v, c)
    return [ALL, a | b | d | e, a & b | d & e | (a | b) & (d | e), a & b & (d | e) | d & e & (a | b), a & b & d & e]

def domains(phase, h):
    h = h[::1 - 2 * phase]
    n = len(h[0])
    adj = [deg(h[1 - c], phase ^ 1 ^ c) for c in (0, 1)]
    xx = [adj[c][2] & ~h[c] & cover[c ^ phase] for c in (0, 1)]
    rigid = [h[c] & adj[c][3] & ~adj[c][4] for c in (0, 1)]
    valid = np.ones(n, np.bool_)
    D = [None] * 100
    for c in (0, 1):
        k = c ^ phase
        core = h[c] & adj[c][4]
        r = deg(rigid[c], k)
        need = cnt(core) + cnt(r[3] & cover[1 - k] & ~h[1 - c]) + cnt(r[4] & cover[1 - k] & ~h[1 - c])
        valid &= need <= len(groups[c][0])
        plain = core | rigid[c] & nbr(r[3] & cover[1 - k] & ~h[1 - c], 1 - k)
        plain = np.where(need == len(groups[c][0]), plain, h[c])
        tight = need == len(groups[c][0])
        x = xx[1 - c]
        num = cnt(x)
        countQ = sum((i & 1 == 1 - c for i in Q))
        available = np.where(num == countQ, ~x, ALL)
        mandatory = np.where(num == countQ, x, np.uint64(0)) & ~adj[1 - c][3]
        required = nbr(mandatory, 1 - k)
        valid &= num >= countQ
        pairs = deg(x & ~adj[1 - c][3], 1 - k)
        extra = sum((cnt(pairs[j] & h[c]) for j in (2, 3, 4)))
        valid &= extra.astype(np.int16) + 2 * countQ <= 2 * num.astype(np.int16)
        ordinary = nbr(available & ~h[1 - c] & np.where(tight, ~(r[2] & cover[1 - k]), ALL), 1 - k)
        qtouch = nbr(x, 1 - k) & (rigid[c] | nbr(x & np.where(tight, ~(r[2] & cover[1 - k]), ALL), 1 - k))
        for i in H:
            if i % 2 != c:
                continue
            m, q, p = roles[i]
            v = h[c] & adj[c][m]
            if q + p:
                v &= ~adj[c][5 - p - q]
            else:
                v &= plain
            if q:
                v &= qtouch
            else:
                v &= ~required
            if p:
                v &= ordinary
            D[i] = v
        for i in Q:
            if i % 2 == c:
                D[i] = xx[c]
        for i in range(c, 100, 2):
            if i not in M:
                D[i] = ~h[c] if i - 1 in H or i + 1 in H else np.full(n, ALL)
    return (D, valid)

def reserve(D, phase, valid):
    for c in (0, 1):
        g = groups[c]
        u = {1 << j: union((D[i] for i in z)) for j, z in enumerate(g) if z}
        ban = [np.uint64(0)] * 4
        for r in range(1, 16):
            a, b = (r & r - 1, r & -r)
            if b not in u:
                continue
            if a:
                if a not in u:
                    continue
                u[r] = u[a] | u[b]
            m = sum((len(z) for j, z in enumerate(g) if r >> j & 1))
            size = cnt(u[r])
            valid &= size >= m
            if r == 15:
                continue
            held = np.where(size == m, u[r], np.uint64(0))
            for j in range(4):
                if not r >> j & 1:
                    ban[j] |= held
        for j, z in enumerate(g):
            for i in z:
                D[i] = D[i] & ~ban[j]
        q = [i for i in Q if i % 2 == c]
        x = union((D[i] for i in q))
        valid &= cnt(x) >= len(q)
        spare = np.where(cnt(x) == len(q), ~x, ALL)
        for i in range(c, 100, 2):
            if i not in M and (i + 1 in H or i - 1 in H):
                D[i] = D[i] & spare
    for i in M:
        valid &= D[i] != 0
    return valid

def arcs(D, phase, valid):
    for direction in [1, -1]:
        start = 5 if direction == 1 else 99
        a = b = d = e = D[start]
        for i in range(start + direction, 100 if direction == 1 else 4, direction):
            k = i + 1 & 1 ^ phase
            v = D[i]
            if stride == 8:
                x = a | d | e
                y = b | d | e
                z = a | b | d
                t = a | b | e
                a = ltor(x, k) & v
                b = rtor(y, k) & v
                d = (z << 4 | z >> 60) & v
                e = (t >> 4 | t << 60) & v
            elif k:
                x = a | d | e
                y = b | d | e
                z = a | b | d
                t = a | b | e
                a = x & v
                b = (y << 1 | y >> 63) & v
                d = (z << 4 | z >> 60) & v
                e = (t >> 3 | t << 61) & v
            else:
                x = a | d | e
                y = b | d | e
                z = a | b | d
                t = a | b | e
                a = (x >> 1 | x << 63) & v
                b = y & v
                d = (z << 3 | z >> 61) & v
                e = (t >> 4 | t << 60) & v
            D[i] = a | b | d | e
        valid &= D[i] != 0
    return valid

def singles(D, phase, h, valid):
    for c in (0, 1):
        seen = rep = pin = np.uint64(0)
        for i in M:
            if i & 1 != c:
                continue
            x = D[i]
            v = np.where(cnt(x) == 1, x, np.uint64(0))
            valid &= pin & v == 0
            pin = pin | v
            if i in H:
                rep = rep | seen & x
                seen = seen | x
        valid &= seen == h[c ^ phase]
        for i in M:
            if i & 1 != c:
                continue
            x = D[i]
            x = np.where(cnt(x) == 1, x, x & ~pin)
            if i in H:
                z = x & ~rep
                valid &= cnt(z) <= 1
                x = np.where(z != 0, z, x)
            valid &= x != 0
            D[i] = x
    return valid

def solve(c, h):
    D, v = domains(c, h)
    stats[0] += len(v)

    def visit(h, D, v, depth):
        stats[4] += len(v)
        if depth == 0:
            v = reserve(D, c, v)
            idx = np.flatnonzero(v)
            stats[1] += len(idx)
            if not len(idx):
                return
            D = [x[idx] for x in D]
            h = [x[idx] for x in h]
            v = v[idx]
        for it in range(3 if depth == 0 else 2):
            v = arcs(D, c, v)
            v = singles(D, c, h, v)
            v = reserve(D, c, v)
            idx = np.flatnonzero(v)
            if depth == 0 and it == 0:
                stats[2] += len(idx)
            if not len(idx):
                return
            D = [x[idx] for x in D]
            h = [x[idx] for x in h]
            v = v[idx]
        if not depth:
            stats[3] += len(v)
        stats[5] += len(v)
        stats[6] = max(stats[6], depth)
        scores = np.array([cnt(D[i]) for i in M])
        assert np.all(scores > 0)
        scores[scores == 1] = 128
        pick = scores.argmin(axis=0)
        jj = np.arange(len(v))
        f = scores[pick, jj]
        found = f == 128
        if found.any():
            stats[7] += int(found.sum())
            raise AssertionError(('unresolved', c, [int(t[found][0]) for t in h], [int(t[found][0]) for t in D]))
        idx = np.repeat(jj, f)
        best = np.array([D[i] for i in M])[pick, jj]
        B = [t[idx] for t in D]
        A = np.array([B[i] for i in M])
        for k in range(f.max()):
            a = np.flatnonzero(f > k)
            loc = np.cumsum(f)[a] - 1 - k
            bit = best[a] & -best[a]
            A[pick[a], loc] = bit
            best[a] ^= bit
        for t, i in enumerate(M):
            B[i] = A[t]
        assert np.all(best == 0)
        visit([t[idx] for t in h], B, v[idx], depth + 1)
    visit(h, D, v, 0)

def setup(w, high):
    global stride, cover, stats
    stats = [0] * 8
    stride = 7 if w < 7 else 8
    cover = [mask(((y * stride + x) // 2 for y in range(high) for x in range(w) if (y + x) % 2 == c)) for c in (0, 1)]

def certify(w, low, high):
    setup(w, high)
    roots, edges, paths = language(w) if w < 7 else tight(7, 15)
    if w == 4:
        assert not any(roots)
        return
    for j, (c, h) in enumerate(expand(roots, edges, w, low, high)):
        solve(c, h)
        if j % 400 == 0:
            print('batch', w, j, stats, process_time(), flush=True)
    print('done', w, stats, 'seconds', process_time(), 'maxrss', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, flush=True)
if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions')
    assert len(H) == 55 and len(Q) == 9 and (len(M) == 64)
    assert 'HPHPH' not in S and sum((i + 1 in H for i in H)) == 39
    language(9)
    for t in [(4, 0, 0), (5, 1, 17), (6, 15, 16), (7, 15, 15)]:
        gc.collect()
        certify(*t)
    print('PASS: disconnected K, connected short side <=5, connected long side >=15. Other boxes remain open here.')
```

### Certificate.lean

```lean
import Std

/-!
S100a in the 2D square HP model. No imported search verdicts.
The coordinates are a translation of the mrcoven94 witness in PR 472.
The theorem exact_reduction states what remains to be established by
the external perimeter search. three_groups proves a separate arithmetic bound.
-/
namespace S100a

abbrev Point := Int × Int
abbrev Site := Char × Point

def residues := "PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHHPPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH".toList

def touches (a b : Site) : Bool :=
  (a.2.1 - b.2.1).natAbs + (a.2.2 - b.2.2).natAbs == 1

def chain : List Site → Bool
  | [] => true
  | [_] => true
  | a :: b :: t => touches a b && chain (b :: t)

def legal (xs : List Site) : Prop :=
  xs.map Prod.fst = residues ∧ (xs.map Prod.snd).Nodup ∧ chain xs = true

def contribution (a b : Site) : Nat :=
  if a.1 == 'H' && b.1 == 'H' && touches a b then 1 else 0

def later (a : Site) : List Site → Nat
  | [] => 0
  | b :: t => contribution a b + later a t

def contacts : List Site → Nat
  | [] => 0
  | a :: t => later a (t.drop 1) + contacts t

def edges : List Site → Nat
  | [] => 0
  | a :: t => later a t + edges t

def bonded : List Char → Nat
  | [] => 0
  | [_] => 0
  | a :: b :: t => (if a == 'H' && b == 'H' then 1 else 0) + bonded (b :: t)

def exposed (xs : List Site) : Int :=
  4 * ((xs.map Prod.fst).count 'H' : Int) - 2 * (edges xs : Int)

def witness : List Site := [
  ('P', 0, 1), ('P', 0, 2), ('P', 0, 3), ('P', 0, 4), ('P', 0, 5),
  ('P', 0, 6), ('H', 1, 6), ('P', 1, 7), ('H', 2, 7), ('H', 2, 6),
  ('P', 2, 5), ('P', 1, 5), ('P', 1, 4), ('P', 2, 4), ('P', 3, 4),
  ('H', 3, 5), ('H', 3, 6), ('H', 3, 7), ('P', 3, 8), ('H', 4, 8),
  ('H', 4, 7), ('H', 4, 6), ('H', 5, 6), ('H', 6, 6), ('P', 6, 7),
  ('H', 5, 7), ('H', 5, 8), ('P', 5, 9), ('P', 6, 9), ('P', 7, 9),
  ('P', 7, 8), ('H', 8, 8), ('H', 9, 8), ('P', 9, 9), ('P', 10, 9),
  ('H', 10, 8), ('H', 10, 7), ('P', 11, 7), ('H', 11, 6), ('H', 10, 6),
  ('H', 9, 6), ('H', 9, 7), ('H', 8, 7), ('P', 7, 7), ('H', 7, 6),
  ('H', 8, 6), ('H', 8, 5), ('H', 9, 5), ('H', 10, 5), ('H', 10, 4),
  ('H', 9, 4), ('H', 8, 4), ('H', 8, 3), ('H', 8, 2), ('P', 7, 2),
  ('H', 7, 3), ('H', 6, 3), ('P', 5, 3), ('H', 5, 4), ('H', 6, 4),
  ('H', 7, 4), ('H', 7, 5), ('H', 6, 5), ('H', 5, 5), ('H', 4, 5),
  ('P', 4, 4), ('P', 4, 3), ('P', 3, 3), ('P', 3, 2), ('P', 4, 2),
  ('P', 5, 2), ('P', 5, 1), ('P', 5, 0), ('P', 6, 0), ('P', 7, 0),
  ('P', 7, 1), ('H', 8, 1), ('H', 9, 1), ('H', 9, 2), ('H', 9, 3),
  ('H', 10, 3), ('H', 10, 2), ('H', 10, 1), ('P', 10, 0), ('P', 11, 0),
  ('H', 11, 1), ('P', 12, 1), ('H', 12, 2), ('H', 11, 2), ('H', 11, 3),
  ('P', 12, 3), ('P', 13, 3), ('P', 13, 4), ('P', 14, 4), ('P', 14, 5),
  ('P', 13, 5), ('H', 12, 5), ('P', 12, 4), ('H', 11, 4), ('H', 11, 5)]

set_option maxHeartbeats 2000000 in
set_option maxRecDepth 5000 in
theorem lower_bound : legal witness ∧ contacts witness = 48 := by
  unfold legal
  decide +kernel

theorem partition (xs : List Site) (h : chain xs = true) :
    edges xs = contacts xs + bonded (xs.map Prod.fst) := by
  induction xs with
  | nil => rfl
  | cons a t ih =>
    cases t with
    | nil => rfl
    | cons b s =>
      change (touches a b && chain (b :: s)) = true at h
      obtain ⟨ha,hb⟩ := Bool.and_eq_true_iff.mp h
      have eq := ih hb
      rw [List.map_cons] at eq
      rw [edges, contacts, later, List.drop_succ_cons, List.drop_zero, List.map_cons, List.map_cons, bonded]
      unfold contribution
      rw [ha, Bool.and_true]
      omega

theorem identity (xs : List Site) (h : legal xs) :
    exposed xs + 2 * (contacts xs : Int) = 142 := by
  have q := partition xs h.2.2
  rw [h.1, show bonded residues = 39 by decide +kernel] at q
  unfold exposed
  rw [h.1, show residues.count 'H' = 55 by decide +kernel]
  omega

theorem exact_reduction :
    (∀ xs : List Site, legal xs → contacts xs ≤ 48) ↔
    (∀ xs : List Site, legal xs → 44 < exposed xs) := by
  constructor
  · intro b xs h
    have := identity xs h
    specialize b xs h
    omega
  · intro b xs h
    have := identity xs h
    specialize b xs h
    omega

theorem witness_boundary : exposed witness = 46 := by
  have h := identity witness lower_bound.1
  rw [lower_bound.2] at h
  omega

-- Group areas are bounded by the squares of their half-perimeters divided
-- by four. The hypotheses below are the numeric part of the component cut.
theorem three_groups (a b c : Nat) (ha : 3 ≤ a) (hb : 4 ≤ b) (hc : 4 ≤ c)
    (h : a + b + c ≤ 22) :
    (a * a) / 4 + (b * b) / 4 + (c * c) / 4 ≤ 62 := by
  obtain ⟨x, rfl⟩ := Nat.exists_eq_add_of_le ha
  obtain ⟨y, rfl⟩ := Nat.exists_eq_add_of_le hb
  obtain ⟨z, rfl⟩ := Nat.exists_eq_add_of_le hc
  have xx : x * x ≤ 11 * x := Nat.mul_le_mul_right x (by omega)
  have yy : y * y ≤ 11 * y := Nat.mul_le_mul_right y (by omega)
  have zz : z * z ≤ 11 * z := Nat.mul_le_mul_right z (by omega)
  simp only [Nat.add_mul, Nat.mul_add]
  omega

end S100a
#print axioms S100a.lower_bound
#print axioms S100a.identity
#print axioms S100a.exact_reduction
#print axioms S100a.witness_boundary
#print axioms S100a.three_groups

/-!
Local collision lemmas for the four all-H assignments below.
The hypotheses are local lattice constraints. These lemmas do not enumerate
the other H placements. The inequality for P66 and P75 follows since there
are nine steps, each changing x-y by one. The y=6 crossing in the second
case follows since a unit-step walk from height 8 to height 4 passes 6.
-/
namespace Collision

def step (x y a b : Int) : Prop :=
  (x = a - 1 ∧ y = b) ∨ (x = a + 1 ∧ y = b) ∨
  (x = a ∧ y = b - 1) ∨ (x = a ∧ y = b + 1)

def misses (x y a b : Int) : Prop := x ≠ a ∨ y ≠ b

theorem first (x66 y66 x75 y75 x76 y76 x91 y91 : Int)
    (near65 : step x66 y66 4 0)
    (away64 : misses x66 y66 3 0)
    (away62 : misses x66 y66 4 1)
    (near77 : step x76 y76 0 4)
    (away78 : misses x76 y76 1 4)
    (away16 : misses x76 y76 0 5)
    (away90 : misses x76 y76 0 3)
    (near76 : step x75 y75 x76 y76)
    (away77 : misses x75 y75 0 4)
    (nine : (x66-y66) - (x75-y75) ≤ 9)
    (near90 : step x91 y91 0 3)
    (away79 : misses x91 y91 1 3)
    (away89 : misses x91 y91 0 2)
    (skip77 : misses x91 y91 0 4) :
    x75 = -1 ∧ y75 = 3 ∧ x91 = x75 ∧ y91 = y75 := by
  have a : x66 - y66 = 5 := by
    unfold step at near65
    unfold misses at away64 away62
    omega
  have b : x76 = -1 ∧ y76 = 4 := by
    unfold step at near77
    unfold misses at away78 away16 away90
    omega
  have c : x91 = -1 ∧ y91 = 3 := by
    unfold step at near90
    unfold misses at away79 away89 skip77
    omega
  unfold step at near76
  unfold misses at away77
  omega

theorem second (x66 y66 x76 y76 x : Int)
    (near77 : step x76 y76 1 7)
    (away78 : misses x76 y76 2 7)
    (away90 : misses x76 y76 1 8)
    (away64 : misses x76 y76 1 6)
    (near65 : step x66 y66 0 6)
    (away16 : misses x66 y66 0 5)
    (skip64 : misses x66 y66 1 6)
    (separate : misses x66 y66 x76 y76)
    (budget : (x-1).natAbs + x.natAbs ≤ 3)
    (no65 : x ≠ 0) (no64 : x ≠ 1) (no63 : x ≠ 2) :
    x66 = -1 ∧ y66 = 6 ∧ x = x66 := by
  have a : x76 = 0 ∧ y76 = 7 := by
    unfold step at near77
    unfold misses at away78 away90 away64
    omega
  unfold step at near65
  unfold misses at away16 skip64 separate
  omega

-- Two different H labellings share these positions. From P92 to H97
-- and from P91 to P96 there are five steps in each case.
theorem third (x66 y66 x76 y76 x91 y91 x92 y92 x96 y96 : Int)
    (near90 : step x91 y91 3 0)
    (avoid77 : misses x91 y91 4 0)
    (avoid89 : misses x91 y91 2 0)
    (avoid79 : misses x91 y91 3 1)
    (near91 : step x92 y92 x91 y91)
    (avoid90 : misses x92 y92 3 0)
    (cost92 : (x92-6).natAbs + (y92-2).natAbs ≤ 5)
    (near97 : step x96 y96 6 2)
    (avoid64 : misses x96 y96 5 2)
    (avoid50 : misses x96 y96 6 3)
    (cost96 : (x96-x91).natAbs + (y96-y91).natAbs ≤ 5)
    (near77 : step x76 y76 4 0)
    (skip90 : misses x76 y76 3 0)
    (avoid78 : misses x76 y76 4 1)
    (skip92 : misses x76 y76 x92 y92)
    (near65 : step x66 y66 5 1)
    (skip78 : misses x66 y66 4 1)
    (skip64 : misses x66 y66 5 2)
    (skip96 : misses x66 y66 x96 y96) :
    x66 = 5 ∧ y66 = 0 ∧ x76 = x66 ∧ y76 = y66 := by
  have h91 : x91 = 3 ∧ y91 = -1 := by
    unfold step at near90
    unfold misses at avoid77 avoid89 avoid79
    omega
  have h92 : x92 = 4 ∧ y92 = -1 := by
    unfold step at near91
    unfold misses at avoid90
    omega
  have h96 : x96 = 6 ∧ y96 = 1 := by
    unfold step at near97
    unfold misses at avoid64 avoid50
    omega
  have h66 : x66 = 5 ∧ y66 = 0 := by
    unfold step at near65
    unfold misses at skip78 skip64 skip96
    omega
  unfold step at near77
  unfold misses at skip90 avoid78 skip92
  omega

end Collision
#print axioms Collision.first
#print axioms Collision.second
#print axioms Collision.third

/-! Indices in this file and in the recorded examples are one-based. -/
namespace Audit
open S100a
abbrev Walk := Nat → Point
def D (a b : Point) : Nat := (a.1-b.1).natAbs + (a.2-b.2).natAbs
def atPos (xs : List Site) (i : Nat) : Point := (xs.map Prod.snd).getD (i-1) (0,0)
structure Valid (p : Walk) : Prop where
  unit (i : Nat) (h : 1 ≤ i ∧ i < 100) : D (p i) (p (i+1)) = 1
  sep (i j : Nat) (h : 1 ≤ i ∧ i ≤ 100 ∧ 1 ≤ j ∧ j ≤ 100 ∧ i ≠ j) : p i ≠ p j

theorem adjacent (xs : List Site) (j : Nat) (h : chain xs = true) (k : j + 1 < xs.length) :
    D xs[j].2 xs[j+1].2 = 1 := by
  induction j generalizing xs with
  | zero =>
    match xs with
    | [] | [_] => simp at k
    | a :: b :: rest =>
      have e : touches a b = true := (Bool.and_eq_true_iff.mp h).1
      exact of_decide_eq_true (by simpa [D,touches] using e)
  | succ j ih =>
    match xs with
    | [] | [_] => simp at k
    | a :: b :: rest =>
      have e : chain (b :: rest) = true := (Bool.and_eq_true_iff.mp h).2
      exact ih (b::rest) e (by simp at k ⊢; omega)

theorem readWalk (xs : List Site) (h : legal xs) : Valid (atPos xs) := by
  have l : xs.length = 100 := by
    have r := congrArg List.length h.1
    rw [List.length_map,show residues.length = 100 by decide +kernel] at r
    exact r
  have l' : (xs.map Prod.snd).length = 100 := by simpa only [List.length_map]
  constructor
  · intro i bounds
    have q := adjacent xs (i-1) h.2.2 (by omega)
    unfold atPos
    rw [show i + 1 - 1 = i - 1 + 1 by omega]
    simp only [List.getD_eq_getElem?_getD, List.getElem?_eq_getElem (show i - 1 < (xs.map Prod.snd).length by omega),
      List.getElem?_eq_getElem (show i - 1 + 1 < (xs.map Prod.snd).length by omega),
      Option.getD_some, List.getElem_map]
    exact q
  · intro i j bounds e
    have z : i - 1 = j - 1 := (List.getD_inj (show i-1 < (xs.map Prod.snd).length by omega)
      (show j-1 < (xs.map Prod.snd).length by omega) h.2.1).mp e
    omega

variable {p : Walk}
theorem triangle (a b c : Point) : D a c ≤ D a b + D b c := by
  unfold D
  omega

theorem Valid.travel (v : Valid p) (a b : Nat) (h : 1 ≤ a ∧ a ≤ b ∧ b ≤ 100) :
    D (p a) (p b) ≤ b-a := by
  induction b with
  | zero => omega
  | succ i ih =>
    by_cases hi : a = i+1
    · simp [hi, D]
    have q := ih (by omega)
    have e := v.unit i (by omega)
    have k := triangle (p a) (p i) (p (i+1))
    omega

theorem Valid.cross (v : Valid p) (a b : Nat) (z : Int)
    (h : 1 ≤ a ∧ a ≤ b ∧ b ≤ 100) (u : (p a).2 ≥ z) (d : (p b).2 ≤ z) :
    ∃ i, a ≤ i ∧ i ≤ b ∧ (p i).2 = z := by
  induction b with
  | zero => omega
  | succ b ih =>
    by_cases e : (p (b+1)).2 = z
    · exact ⟨b+1, by omega, by omega, e⟩
    have g : a ≤ b := by
      apply Classical.byContradiction
      intro r
      have y : a = b+1 := by omega
      rw [y] at u
      omega
    have step := v.unit b (by omega)
    unfold D at step
    obtain ⟨i,q,r,s⟩ := ih (by omega) (by omega)
    exact ⟨i,q,by omega,s⟩

def AStep (a b : Point) := Collision.step a.1 a.2 b.1 b.2
def Apart (a b : Point) := Collision.misses a.1 a.2 b.1 b.2
theorem Valid.move (v : Valid p) (a b : Nat)
    (h : 1 ≤ a ∧ a ≤ 100 ∧ 1 ≤ b ∧ b ≤ 100 ∧ (a+1=b ∨ b+1=a)) :
    AStep (p a) (p b) := by
  unfold AStep Collision.step
  rcases h.2.2.2.2 with m | m
  · have k := v.unit a (by omega)
    rw [m] at k
    unfold D at k
    omega
  · have k := v.unit b (by omega)
    rw [m] at k
    unfold D at k
    omega

theorem Valid.avoid (v : Valid p) (i j : Nat)
    (h : 1 ≤ i ∧ i ≤ 100 ∧ 1 ≤ j ∧ j ≤ 100 ∧ i ≠ j) :
    Apart (p i) (p j) := by
  have n := v.sep i j h
  unfold Apart Collision.misses
  by_cases a : (p i).1 = (p j).1
  · exact Or.inr (fun b => n (Prod.ext a b))
  · exact Or.inl a
end Audit

/-!
These exclusions quantify over all injective unit walks. No assumption on an
untested part of the chain or on a gap solver is needed. The numeric anchors
are one-based and match the four terminal rows in the independent replay.
-/
namespace Audit
open S100a
variable {p : Walk}

abbrev Partial := List (Nat × Point)
def Fits (p : Walk) (r : Partial) := ∀ t ∈ r, p t.1 = t.2

def patchA : Partial := [
 (65,4,0),(64,3,0),(62,4,1),(77,0,4),(78,1,4),(16,0,5),
 (90,0,3),(79,1,3),(89,0,2)]
def patchB : Partial := [
 (77,1,7),(78,2,7),(90,1,8),(64,1,6),(65,0,6),(16,0,5),
 (63,2,6),(97,0,4)]
def patchC : Partial := [
 (90,3,0),(77,4,0),(89,2,0),(79,3,1),(97,6,2),(64,5,2),
 (50,6,3),(78,4,1),(65,5,1)]

theorem hit {r : Partial} (h : Fits p r) (i : Nat) (x y : Int)
    (e : (i,x,y) ∈ r) : p i = (x,y) := h (i,x,y) e

theorem Valid.stopA (v : Valid p) (h : Fits p patchA) : False := by
  have a := hit h 65 4 0 (by decide)
  have b := hit h 64 3 0 (by decide)
  have c := hit h 62 4 1 (by decide)
  have d := hit h 77 0 4 (by decide)
  have e := hit h 78 1 4 (by decide)
  have f := hit h 16 0 5 (by decide)
  have g := hit h 90 0 3 (by decide)
  have m := hit h 79 1 3 (by decide)
  have n := hit h 89 0 2 (by decide)
  have length := v.travel 66 75 (by decide)
  unfold D at length
  obtain ⟨_,_,x,y⟩ := Collision.first (p 66).1 (p 66).2 (p 75).1 (p 75).2
       (p 76).1 (p 76).2 (p 91).1 (p 91).2
       (a ▸ v.move 66 65 (by decide) : AStep (p 66) (4,0))
       (b ▸ v.avoid 66 64 (by decide) : Apart (p 66) (3,0))
       (c ▸ v.avoid 66 62 (by decide) : Apart (p 66) (4,1))
       (d ▸ v.move 76 77 (by decide) : AStep (p 76) (0,4))
       (e ▸ v.avoid 76 78 (by decide) : Apart (p 76) (1,4))
       (f ▸ v.avoid 76 16 (by decide) : Apart (p 76) (0,5))
       (g ▸ v.avoid 76 90 (by decide) : Apart (p 76) (0,3))
       (v.move 75 76 (by decide))
       (d ▸ v.avoid 75 77 (by decide) : Apart (p 75) (0,4))
       (by omega)
       (g ▸ v.move 91 90 (by decide) : AStep (p 91) (0,3))
       (m ▸ v.avoid 91 79 (by decide) : Apart (p 91) (1,3))
       (n ▸ v.avoid 91 89 (by decide) : Apart (p 91) (0,2))
       (d ▸ v.avoid 91 77 (by decide) : Apart (p 91) (0,4))
  exact v.sep 91 75 (by decide) (Prod.ext x y)

theorem Valid.stopB (v : Valid p) (h : Fits p patchB) : False := by
  have a := hit h 77 1 7 (by decide)
  have b := hit h 78 2 7 (by decide)
  have c := hit h 90 1 8 (by decide)
  have d := hit h 64 1 6 (by decide)
  have e := hit h 65 0 6 (by decide)
  have f := hit h 16 0 5 (by decide)
  have g := hit h 63 2 6 (by decide)
  have k := hit h 97 0 4 (by decide)
  obtain ⟨j,u,w,y⟩ := v.cross 90 97 6 (by decide) (by rw [c]; decide) (by rw [k]; decide)
  have l := v.travel 90 j (by omega)
  have r := v.travel j 97 (by omega)
  rw [c] at l
  rw [k] at r
  have bound : ((p j).1-1).natAbs + (p j).1.natAbs ≤ 3 := by
    simp only [D,y] at l r
    omega
  have block (i : Nat) (x : Int) (le : 1 ≤ i ∧ i < 90) (b0 : p i = (x,6)) : (p j).1 ≠ x := by
    intro hx
    apply v.sep j i (by omega)
    rw [b0]
    exact Prod.ext hx y
  obtain ⟨_,hy,hx⟩ := Collision.second (p 66).1 (p 66).2 (p 76).1 (p 76).2 (p j).1
    (a ▸ v.move 76 77 (by decide) : AStep (p 76) (1,7))
    (b ▸ v.avoid 76 78 (by decide) : Apart (p 76) (2,7))
    (c ▸ v.avoid 76 90 (by decide) : Apart (p 76) (1,8))
    (d ▸ v.avoid 76 64 (by decide) : Apart (p 76) (1,6))
    (e ▸ v.move 66 65 (by decide) : AStep (p 66) (0,6))
    (f ▸ v.avoid 66 16 (by decide) : Apart (p 66) (0,5))
    (d ▸ v.avoid 66 64 (by decide) : Apart (p 66) (1,6))
    (v.avoid 66 76 (by decide)) bound
    (block 65 0 (by decide) e) (block 64 1 (by decide) d) (block 63 2 (by decide) g)
  exact v.sep j 66 (by omega) (Prod.ext hx (y.trans hy.symm))

theorem Valid.stopC (v : Valid p) (h : Fits p patchC) : False := by
  have a := hit h 90 3 0 (by decide)
  have b := hit h 77 4 0 (by decide)
  have c := hit h 89 2 0 (by decide)
  have d := hit h 79 3 1 (by decide)
  have e := hit h 97 6 2 (by decide)
  have f := hit h 64 5 2 (by decide)
  have g := hit h 50 6 3 (by decide)
  have m := hit h 78 4 1 (by decide)
  have n := hit h 65 5 1 (by decide)
  have l := v.travel 92 97 (by decide)
  have r := v.travel 91 96 (by decide)
  rw [e] at l
  unfold D at l r
  obtain ⟨_,_,x,y⟩ := Collision.third (p 66).1 (p 66).2 (p 76).1 (p 76).2 (p 91).1 (p 91).2
      (p 92).1 (p 92).2 (p 96).1 (p 96).2
      (a ▸ v.move 91 90 (by decide) : AStep (p 91) (3,0))
      (b ▸ v.avoid 91 77 (by decide) : Apart (p 91) (4,0))
      (c ▸ v.avoid 91 89 (by decide) : Apart (p 91) (2,0))
      (d ▸ v.avoid 91 79 (by decide) : Apart (p 91) (3,1))
      (v.move 92 91 (by decide))
      (a ▸ v.avoid 92 90 (by decide) : Apart (p 92) (3,0))
      (by omega)
      (e ▸ v.move 96 97 (by decide) : AStep (p 96) (6,2))
      (f ▸ v.avoid 96 64 (by decide) : Apart (p 96) (5,2))
      (g ▸ v.avoid 96 50 (by decide) : Apart (p 96) (6,3))
      (by omega)
      (b ▸ v.move 76 77 (by decide) : AStep (p 76) (4,0))
      (a ▸ v.avoid 76 90 (by decide) : Apart (p 76) (3,0))
      (m ▸ v.avoid 76 78 (by decide) : Apart (p 76) (4,1))
      (v.avoid 76 92 (by decide))
      (n ▸ v.move 66 65 (by decide) : AStep (p 66) (5,1))
      (m ▸ v.avoid 66 78 (by decide) : Apart (p 66) (4,1))
      (f ▸ v.avoid 66 64 (by decide) : Apart (p 66) (5,2))
      (v.avoid 66 96 (by decide))
  exact v.sep 76 66 (by decide) (Prod.ext x y)
end Audit

namespace Audit
open S100a
def order0 : Partial := [
    (7,1,9),(9,2,8),(10,1,8),(16,0,5),(17,1,5),
    (18,2,5),(20,2,7),(21,3,7),(22,4,7),(23,4,8),
    (24,3,8),(26,4,9),(27,5,9),(32,5,8),(33,5,7),
    (36,5,6),(37,5,5),(39,6,4),(40,5,4),(41,4,4),
    (42,4,5),(43,4,6),(45,3,5),(46,3,4),(47,2,4),
    (48,2,3),(49,2,2),(50,3,2),(51,3,3),(52,4,3),
    (53,5,3),(54,6,3),(56,7,2),(57,6,2),(59,5,1),
    (60,5,2),(61,4,2),(62,4,1),(63,3,1),(64,3,0),
    (65,4,0),(77,0,4),(78,1,4),(79,1,3),(80,1,2),
    (81,1,1),(82,2,1),(83,2,0),(86,1,0),(88,0,1),
    (89,0,2),(90,0,3),(97,0,6),(99,1,7),(100,1,6)]

def order1 : Partial := [
    (7,2,0),(9,1,1),(10,1,2),(16,0,5),(17,1,5),
    (18,2,5),(20,2,3),(21,2,2),(22,2,1),(23,3,1),
    (24,3,0),(26,4,1),(27,5,1),(32,6,1),(33,6,2),
    (36,6,3),(37,6,4),(39,7,5),(40,6,5),(41,6,6),
    (42,7,6),(43,7,7),(45,6,8),(46,6,7),(47,5,7),
    (48,5,6),(49,5,5),(50,5,4),(51,5,3),(52,5,2),
    (53,4,2),(54,3,2),(56,4,3),(57,4,4),(59,3,5),
    (60,4,5),(61,4,6),(62,3,6),(63,2,6),(64,1,6),
    (65,0,6),(77,1,7),(78,2,7),(79,3,7),(80,4,7),
    (81,4,8),(82,5,8),(83,5,9),(86,4,9),(88,3,8),
    (89,2,8),(90,1,8),(97,0,4),(99,1,3),(100,1,4)]

def order2 : Partial := [
    (7,7,5),(9,6,6),(10,6,7),(16,3,8),(17,2,8),
    (18,1,8),(20,0,7),(21,1,7),(22,2,7),(23,3,7),
    (24,3,6),(26,1,6),(27,0,6),(32,0,3),(33,0,4),
    (36,0,5),(37,1,5),(39,3,5),(40,4,5),(41,4,6),
    (42,4,7),(43,4,8),(45,5,7),(46,5,6),(47,5,5),
    (48,6,5),(49,6,4),(50,6,3),(51,5,3),(52,5,4),
    (53,4,4),(54,3,4),(56,1,4),(57,1,3),(59,2,2),
    (60,3,2),(61,3,3),(62,4,3),(63,4,2),(64,5,2),
    (65,5,1),(77,4,0),(78,4,1),(79,3,1),(80,2,1),
    (81,1,1),(82,1,2),(83,0,2),(86,0,1),(88,1,0),
    (89,2,0),(90,3,0),(97,6,2),(99,7,3),(100,7,4)]

def order3 : Partial := [
    (7,7,5),(9,6,6),(10,6,7),(16,3,8),(17,3,7),
    (18,3,6),(20,1,6),(21,1,7),(22,2,7),(23,2,8),
    (24,1,8),(26,0,7),(27,0,6),(32,0,3),(33,0,4),
    (36,0,5),(37,1,5),(39,3,5),(40,4,5),(41,4,6),
    (42,4,7),(43,4,8),(45,5,7),(46,5,6),(47,5,5),
    (48,6,5),(49,6,4),(50,6,3),(51,5,3),(52,5,4),
    (53,4,4),(54,3,4),(56,1,4),(57,1,3),(59,2,2),
    (60,3,2),(61,3,3),(62,4,3),(63,4,2),(64,5,2),
    (65,5,1),(77,4,0),(78,4,1),(79,3,1),(80,2,1),
    (81,1,1),(82,1,2),(83,0,2),(86,0,1),(88,1,0),
    (89,2,0),(90,3,0),(97,6,2),(99,7,3),(100,7,4)]

def records := [order0,order1,order2,order3]
def hindices := ((List.range 100).filter fun i => residues[i]? == some 'H').map (· + 1)
def shadow (r : Partial) : List Site := r.map fun t => ('H',t.2)
def countChain : Partial → Nat
  | [] => 0
  | [_] => 0
  | a :: b :: xs =>
    (if b.1 = a.1+1 ∧ D a.2 b.2 = 1 then 1 else 0) + countChain (b :: xs)

set_option maxRecDepth 5000 in
set_option maxHeartbeats 5000000 in
theorem accounting : ∀ r ∈ records, r.map Prod.fst = hindices ∧
    r.length = 55 ∧ (r.map Prod.snd).Nodup ∧ edges (shadow r) = 88 ∧
    countChain r = 39 := by decide +kernel

def dominated (r : Partial) : Prop :=
    (∀ t ∈ patchA, t ∈ r) ∨ (∀ t ∈ patchB, t ∈ r) ∨ (∀ t ∈ patchC, t ∈ r)
theorem coversRecords : ∀ r ∈ records, dominated r := by
  unfold dominated
  decide +kernel

def Preserves (f : Point → Point) : Prop := ∀ a b, D (f a) (f b) = D a b
theorem Valid.image {p : Walk} (v : Valid p) (f : Point → Point) (hf : Preserves f) :
    Valid (f ∘ p) := by
  constructor
  · intro i h
    exact (hf _ _).trans (v.unit i h)
  · intro i j h e
    change f (p i) = f (p j) at e
    have k := hf (p i) (p j)
    rw [e] at k
    simp [D] at k
    apply v.sep i j h
    apply Prod.ext <;> omega

theorem recorded_impossible (xs : List Site) (h : legal xs) (r : Partial)
    (hr : r ∈ records) (f : Point → Point) (hf : Preserves f) :
    ¬ Fits (f ∘ atPos xs) r := by
  intro a
  have v := (readWalk xs h).image f hf
  rcases coversRecords r hr with ha|hb|hc
  · exact v.stopA (fun t k => a t (ha t k))
  · exact v.stopB (fun t k => a t (hb t k))
  · exact v.stopC (fun t k => a t (hc t k))

/-- This is the precise coverage obligation of an external search. It is
    a proposition, with no proof or axiom asserting it here. -/
def Coverage : Prop :=
  ∀ xs, legal xs → exposed xs ≤ 44 →
    ∃ r ∈ records, ∃ f, Preserves f ∧ Fits (f ∘ atPos xs) r

theorem optimal_if_covered (cover : Coverage) :
    (∃ xs, legal xs ∧ contacts xs = 48) ∧ (∀ xs, legal xs → contacts xs ≤ 48) := by
  refine ⟨⟨witness,lower_bound⟩, exact_reduction.mpr ?_⟩
  intro xs h
  apply Classical.byContradiction
  intro q
  obtain ⟨r,hr,f,hf,m⟩ := cover xs h (by omega)
  exact recorded_impossible xs h r hr f hf m

end Audit
#print axioms Audit.readWalk
#print axioms Audit.Valid.stopA
#print axioms Audit.Valid.stopB
#print axioms Audit.Valid.stopC
#print axioms Audit.accounting
#print axioms Audit.coversRecords
#print axioms Audit.recorded_impossible
#print axioms Audit.optimal_if_covered

namespace Shape
open S100a

-- The relabeling uses one-based sequence indices. Its effect on the
-- two totals below is evaluated on the literal sequence by the kernel.
def recolor (i : Nat) (c : Char) : Char :=
  if i ∈ [8,19,25,38,44,55,58,87,98] then 'H' else c
def ink (i : Nat) (s : Site) : Site := (recolor i s.1,s.2)
def paint (i : Nat) : List Site → List Site
  | [] => []
  | a::xs => ink i a :: paint (i+1) xs
def letters (i : Nat) : List Char → List Char
  | [] => []
  | a::xs => recolor i a :: letters (i+1) xs

theorem sameLetters (xs : List Site) (i : Nat) :
    (paint i xs).map Prod.fst = letters i (xs.map Prod.fst) := by
  induction xs generalizing i with
  | nil => rfl
  | cons a t ih => simp only [paint,List.map_cons,letters,ih,ink]

theorem sameSites (xs : List Site) (i : Nat) :
    (paint i xs).map Prod.snd = xs.map Prod.snd := by
  induction xs generalizing i with
  | nil => rfl
  | cons a t ih => simp only [paint,List.map_cons,ih,ink]

theorem sameChain (xs : List Site) (i : Nat) : chain (paint i xs) = chain xs := by
  induction xs generalizing i with
  | nil => rfl
  | cons a t ih =>
    cases t with
    | nil => rfl
    | cons b s =>
      change (touches a b && chain (paint (i+1) (b::s))) = (touches a b && chain (b::s))
      rw [ih]

theorem retains (a b : Site) (i j : Nat) :
    contribution a b ≤ contribution (ink i a) (ink j b) := by
  have e : touches (ink i a) (ink j b) = touches a b := rfl
  unfold contribution
  rw [e]
  split
  · rename_i h
    simp only [Bool.and_eq_true,beq_iff_eq] at h
    simp [ink,recolor,h.1.1,h.1.2,h.2]
  · omega

theorem laterMono (a : Site) (xs : List Site) (i j : Nat) :
    later a xs ≤ later (ink i a) (paint j xs) := by
  induction xs generalizing j with
  | nil => exact Nat.le_refl _
  | cons b s ih =>
    simp only [later,paint]
    exact Nat.add_le_add (retains a b i j) (ih (j+1))

theorem contactsMono (xs : List Site) (i : Nat) :
    contacts xs ≤ contacts (paint i xs) := by
  induction xs generalizing i with
  | nil => exact Nat.le_refl _
  | cons a t ih =>
    cases t with
    | nil => exact Nat.le_refl _
    | cons b s => exact Nat.add_le_add (laterMono a s i (i+1+1)) (ih (i+1))

theorem marked (xs : List Site) (h : legal xs) :
    ((paint 1 xs).map Prod.snd).Nodup ∧
    ((paint 1 xs).map Prod.fst).count 'H' = 64 ∧
    exposed (paint 1 xs) ≤ exposed xs := by
  have hc : chain (paint 1 xs) = true := (sameChain xs 1).trans h.2.2
  have hb := partition (paint 1 xs) hc
  have s : (paint 1 xs).map Prod.fst = letters 1 residues := by rw [sameLetters,h.1]
  have n : ((paint 1 xs).map Prod.fst).count 'H' = 64 := by rw [s]; decide +kernel
  rw [s,show bonded (letters 1 residues) = 57 by decide +kernel] at hb
  refine ⟨by rw [sameSites]; exact h.2.1, n, ?_⟩
  have a := identity xs h
  have b := contactsMono xs 1
  unfold exposed at *
  rw [n]
  omega

end Shape
#print axioms Shape.marked

namespace Shape
open S100a

def east (p : Point) : Point := (p.1+1,p.2)
def north (p : Point) : Point := (p.1,p.2+1)
def points : List Site → List Point
  | [] => []
  | a :: t => if a.1 = 'H' then a.2 :: points t else points t

theorem ptFacts (xs : List Site) :
    points xs ⊆ xs.map Prod.snd ∧ (points xs).length = (xs.map Prod.fst).count 'H' ∧
    ((xs.map Prod.snd).Nodup → (points xs).Nodup) := by
  induction xs with
  | nil => simp [points]
  | cons a t ih =>
    rw [points, List.map_cons,List.map_cons,List.count_cons]
    by_cases h : a.1 = 'H'
    · rw [if_pos h, if_pos (beq_iff_eq.mpr h)]
      refine ⟨List.cons_subset_cons _ ih.1, by simp [ih.2.1], ?_⟩
      intro k
      rw [List.nodup_cons] at k ⊢
      exact ⟨fun ha => k.1 (ih.1 ha),ih.2.2 k.2⟩
    · rw [if_neg h, if_neg (fun e => h (beq_iff_eq.mp e))]
      exact ⟨fun _ k => List.mem_cons_of_mem _ (ih.1 k),ih.2.1,
        fun k => ih.2.2 (List.nodup_cons.mp k).2⟩

-- Count the directed hits from a list of sources against a fixed list.
def hits (f : Point → Point) (target : List Point) : List Point → Nat
  | [] => 0
  | a :: t => target.count (f a) + hits f target t

theorem addTarget (f : Point → Point) (a : Point) (s t : List Point) :
    hits f (a :: s) t = hits f s t + (t.map f).count a := by
  induction t with
  | nil => simp [hits]
  | cons b t ih =>
    rw [hits, hits, ih,List.map_cons,List.count_cons,List.count_cons]
    simp only [beq_iff_eq]
    simp only [eq_comm]
    omega

theorem single (a b : Site) (ha : a.1 = 'H') (hb : b.1 = 'H') :
    contribution a b =
       (if east a.2 = b.2 then 1 else 0) + (if east b.2 = a.2 then 1 else 0) +
       (if north a.2 = b.2 then 1 else 0) + (if north b.2 = a.2 then 1 else 0) := by
  simp [contribution,ha,hb,touches,east,north,Prod.ext_iff]
  repeat' first | omega | split

theorem laterEdges (a : Site) (t : List Site) (ha : a.1 = 'H') :
    later a t = (points t).count (east a.2) + ((points t).map east).count a.2 +
      (points t).count (north a.2) + ((points t).map north).count a.2 := by
  induction t with
  | nil => simp [later,points]
  | cons b t ih =>
    rw [later,ih,points]
    by_cases hb : b.1 = 'H'
    · rw [if_pos hb, single a b ha hb]
      simp only [List.map_cons,List.count_cons,beq_iff_eq]
      simp only [eq_comm]
      omega
    · rw [if_neg hb]
      simp [contribution,hb]

theorem noEdges (a : Site) (t : List Site) (h : a.1 ≠ 'H') : later a t = 0 := by
  induction t with
  | nil => rfl
  | cons b t ih => simp [later,contribution,h,ih]

theorem grid (xs : List Site) :
    edges xs = hits east (points xs) (points xs) + hits north (points xs) (points xs) := by
  induction xs with
  | nil => rfl
  | cons a t ih =>
    rw [edges,ih,points]
    by_cases ha : a.1 = 'H'
    · rw [if_pos ha,laterEdges _ _ ha,hits,hits,addTarget,addTarget]
      have ne : a.2 ≠ east a.2 := by
        intro e
        have : a.2.1 = a.2.1+1 := congrArg Prod.fst e
        omega
      have nn : a.2 ≠ north a.2 := by
        intro e
        have : a.2.2 = a.2.2+1 := congrArg Prod.snd e
        omega
      simp [ne,nn]
      omega
    · rw [if_neg ha,noEdges _ _ ha,Nat.zero_add]

end Shape

namespace Shape
open S100a

def tips (f : Point → Point) (t s : List Point) :=
  s.filter fun a => !(t.contains (f a))

theorem once (v : Point) (s : List Point) (hs : s.Nodup) : s.count v ≤ 1 := by
  induction s with
  | nil => simp
  | cons b t ih =>
    rw [List.nodup_cons] at hs
    rw [List.count_cons]
    by_cases e : b = v
    · subst b
      rw [List.count_eq_zero.mpr hs.1]
      split <;> omega
    · simpa [e] using ih hs.2

theorem boundary (f : Point → Point) (s t : List Point) (hs : s.Nodup) :
    hits f s t + (tips f s t).length ≤ t.length := by
  induction t with
  | nil => simp [hits,tips]
  | cons b t ih =>
    unfold tips at *
    rw [hits,List.filter_cons,List.length_cons]
    by_cases hb : f b ∈ s
    · rw [if_neg (by simp [hb])]
      have := once (f b) s hs
      omega
    · rw [if_pos (by simp [hb]),List.length_cons,List.count_eq_zero.mpr hb]
      omega

theorem ceiling (s : List Point) (lev : Point → Int) :
    ∃ z : Int, ∀ a ∈ s, lev a < z := by
  induction s with
  | nil => exact ⟨0, by simp⟩
  | cons b t ih =>
    obtain ⟨z,h⟩ := ih
    refine ⟨max (lev b + 1) z, ?_⟩
    intro a ha
    rcases List.mem_cons.mp ha with e|k
    · subst a; omega
    · have := h a k
      omega

theorem reaches (f : Point → Point) (proj lev : Point → Int)
    (up : ∀ x, lev (f x) = lev x + 1) (same : ∀ x, proj (f x) = proj x)
    (s : List Point) (z : Int) (bound : ∀ x ∈ s, lev x < z)
    (k : Nat) (a : Point) (ha : a ∈ s) (left : z ≤ lev a + k) :
    ∃ b ∈ tips f s s, proj b = proj a := by
  induction k generalizing a with
  | zero =>
    have := bound a ha
    omega
  | succ k ih =>
    by_cases hf : f a ∈ s
    · obtain ⟨b,hb,e⟩ := ih (f a) hf (by rw [up]; omega)
      exact ⟨b,hb,e.trans (same a)⟩
    · exact ⟨a, List.mem_filter.mpr ⟨ha,by simp [hf]⟩,rfl⟩

theorem axis (f : Point → Point) (proj lev : Point → Int)
    (up : ∀ x, lev (f x) = lev x + 1) (same : ∀ x, proj (f x) = proj x)
    (s : List Point) (hs : s.Nodup) (l : List Int) (hl : l.Nodup) (used : l ⊆ s.map proj) :
    hits f s s + l.length ≤ s.length := by
  have u : l ⊆ (tips f s s).map proj := by
    intro i hi
    obtain ⟨a,ha,rfl⟩ := List.mem_map.mp (used hi)
    obtain ⟨z,bound⟩ := ceiling s lev
    exact List.mem_map.mpr (reaches f proj lev up same s z bound (z-lev a).toNat a ha (by omega))
  have w := hl.length_le_of_subset u
  rw [List.length_map] at w
  have := boundary f s s hs
  omega

def K (xs : List Site) : List Point := points (paint 1 xs)

-- The projections may be arbitrary lists of distinct occupied coordinates.
-- No connectivity hypothesis is needed.
theorem projection_bound (xs : List Site) (h : legal xs) (improve : 49 ≤ contacts xs)
    (cols rows : List Int) (hc : cols.Nodup) (hr : rows.Nodup)
    (uc : cols ⊆ (K xs).map Prod.fst) (ur : rows ⊆ (K xs).map Prod.snd) :
    (K xs).length = 64 ∧ cols.length + rows.length ≤ 22 := by
  obtain ⟨n,c,e⟩ := marked xs h
  have z := identity xs h
  obtain ⟨_,len,nd⟩ := ptFacts (paint 1 xs)
  have k : (K xs).Nodup := nd n
  have a := axis east Prod.snd Prod.fst (fun _ => rfl) (fun _ => rfl) (K xs) k rows hr ur
  have b := axis north Prod.fst Prod.snd (fun _ => rfl) (fun _ => rfl) (K xs) k cols hc uc
  unfold K at *
  unfold exposed at e z
  rw [c,grid] at e
  omega
end Shape
#print axioms Shape.grid
#print axioms Shape.projection_bound

namespace Shape
open S100a Audit

def spanFrom (a : Int) (n : Nat) : List Int :=
  (List.range n).map fun i : Nat => a + (i : Int)
def axes (xs : List Site) (u v : List Int) : Prop :=
  u.Nodup ∧ v.Nodup ∧ u ⊆ (K xs).map Prod.fst ∧ v ⊆ (K xs).map Prod.snd ∧
  ∀ p ∈ K xs, p.1 ∈ u ∧ p.2 ∈ v
def Box (xs : List Site) (w h : Nat) : Prop :=
  ∃ a b : Int, axes xs (spanFrom a w) (spanFrom b h) ∨
               axes xs (spanFrom a h) (spanFrom b w)

theorem card (u v : List Int) :
    (u.flatMap (fun a => v.map fun b => (a,b))).length = u.length*v.length := by
  induction u with
  | nil => simp
  | cons a t ih =>
    rw [List.flatMap_cons,List.length_append,List.length_map,ih,List.length_cons,Nat.add_mul]
    omega

theorem area (xs : List Site) (l : legal xs) (inc : 49 ≤ contacts xs)
    (u v : List Int) (a : axes xs u v) :
    u.length + v.length ≤ 22 ∧ 64 ≤ u.length*v.length := by
  obtain ⟨du,dv,x,y,b⟩ := a
  obtain ⟨size,per⟩ := projection_bound xs l inc u v du dv x y
  have nd : (K xs).Nodup := (ptFacts (paint 1 xs)).2.2 (marked xs l).1
  have sub : K xs ⊆ u.flatMap (fun a => v.map fun b => (a,b)) := by
    intro p k
    have q := b p k
    exact List.mem_flatMap.mpr ⟨p.1,q.1,List.mem_map.mpr ⟨p.2,q.2,rfl⟩⟩
  have e := nd.length_le_of_subset sub
  rw [size,card] at e
  exact ⟨per,e⟩

theorem box_bound (xs : List Site) (l : legal xs) (inc : 49 ≤ contacts xs)
    (w h : Nat) (b : Box xs w h) : w+h ≤ 22 ∧ 64 ≤ w*h := by
  obtain ⟨x,y,r|r⟩ := b
  · simpa only [spanFrom,List.length_map,List.length_range] using area xs l inc _ _ r
  · simpa only [spanFrom,List.length_map,List.length_range,Nat.add_comm h w,Nat.mul_comm h w]
      using area xs l inc _ _ r

def remaining : List (Nat × Nat) :=
  [(6,11),(6,12),(6,13),(6,14),
   (7,10),(7,11),(7,12),(7,13),(7,14),
   (8,8),(8,9),(8,10),(8,11),(8,12),(8,13),(8,14),
   (9,9),(9,10),(9,11),(9,12),(9,13),
   (10,10),(10,11),(10,12),(11,11)]

set_option maxHeartbeats 1200000 in
theorem census : remaining.length = 25 ∧ remaining.Nodup ∧
    ∀ w ∈ List.range 15, ∀ h ∈ List.range 15,
    ((w,h) ∈ remaining ↔ 6 ≤ w ∧ w ≤ h ∧ w+h ≤ 22 ∧ 64 ≤ w*h) := by
  decide +kernel

/-- This is the part supported outside Lean by Strips.py and the geometry
    argument. Using a Prop keeps the external obligation explicit. -/
def StripResult : Prop :=
  ∀ xs, legal xs → 49 ≤ contacts xs →
  ∃ w h, Box xs w h ∧ 6 ≤ w ∧ w ≤ h ∧ h ≤ 14

theorem reduce_boxes (cut : StripResult) (xs : List Site)
    (l : legal xs) (inc : 49 ≤ contacts xs) :
    ∃ z ∈ remaining, Box xs z.1 z.2 := by
  obtain ⟨w,h,b,i,j,k⟩ := cut xs l inc
  have t := box_bound xs l inc w h b
  have g := census.2.2 w (List.mem_range.mpr (by omega)) h (List.mem_range.mpr (by omega))
  exact ⟨(w,h), g.mpr ⟨i,j,t⟩,b⟩

/-- Completeness over the residual boxes is still required. -/
def ResidualCoverage : Prop :=
  ∀ xs, legal xs → 49 ≤ contacts xs →
    (∃ z ∈ remaining, Box xs z.1 z.2) →
    ∃ r ∈ records, ∃ f, Preserves f ∧ Fits (f ∘ atPos xs) r

theorem finish_if_covered (cut : StripResult) (rest : ResidualCoverage) :
    (∃ xs, legal xs ∧ contacts xs = 48) ∧ (∀ xs, legal xs → contacts xs ≤ 48) := by
  apply optimal_if_covered
  intro xs l e
  have := identity xs l
  have inc : 49 ≤ contacts xs := by omega
  exact rest xs l inc (reduce_boxes cut xs l inc)
end Shape
#print axioms Shape.box_bound
#print axioms Shape.census
#print axioms Shape.reduce_boxes
#print axioms Shape.finish_if_covered
```

### Controls.py

```python
"""Audit the packed operations against literal steps and legal walks.

python3 -I Controls.py
Passing a path to the credited walk.txt.gz adds the eligible published cases.
"""
from pathlib import Path
import gzip
import itertools
import runpy
import sys
import numpy as np

if not __debug__:
    raise RuntimeError("Keep assertions enabled")
api = runpy.run_path(str(Path(__file__).with_name("Strips.py")))
S, H, Q, M = [api[t] for t in ("S", "H", "Q", "M")]
steps = [(-1,0),(1,0),(0,1),(0,-1)]
moves = "UUUUURURDDLDRRUUUURDDRRULUURRDRRURDDRDLLULLDRDRRDLLDDLULLURRULLLDDLDRRDDRRURRUURDDDRURULURRURULLDLU"

def code(w, x, y):
    if w == 7:
        return 4*(y % 16)+(x % 8)//2
    return ((7*y+x) % 128)//2

def walk(m):
    p = [(0,0)]
    for t in m:
        u,v = steps["LRUD".index(t)]
        x,y = p[-1]
        p.append((x+u,y+v))
    return p

def dist(p, q):
    return abs(p[0]-q[0])+abs(p[1]-q[1])

def count(p):
    assert len(p) == len(set(p)) == 100
    assert all(dist(a,b)==1 for a,b in zip(p,p[1:]))
    return sum(j-i>1 and dist(p[i],p[j])==1 for i,j in itertools.combinations(H,2))

def snake(w):
    # Two disjoint snakes. The internal P detour deliberately leaves the box.
    a = [(0,y) for y in range(-6,0)]
    b = [(x if y%2==0 else w-1-x,y) for y in range(12) for x in range(w)][:59]
    assert b[-1][0] == 1
    r = b[-1][1]
    c = [(x,r) for x in range(0,-6,-1)] + [(x,r+1) for x in range(-5,0)]
    d = [(x if y%2==0 else w-1-x,y+r+1) for y in range(5) for x in range(w)][:24]
    p = a+b+c+d
    count(p)
    return p

def fits(p,w,h):
    a,b = [min(p[i][j] for i in H) for j in (0,1)]
    q = [(x-a,y-b) for x,y in p]
    if all(0<=q[i][0]<w and 0<=q[i][1]<h for i in M):
        for flip in (False,True):
            for rev in (False,True):
                yield [(w-1-x if flip else x, h-1-y if rev else y) for x,y in q]

def shifts(w,h):
    api['setup'](w,h)
    for c in range(2):
        z = [(x,y) for y in range(-8,h+8) for x in range(-8,w+8) if (x+y)%2 == c]
        v = np.array([1<<code(w,x,y) for x,y in z],np.uint64)
        for d,(dx,dy) in zip(api['dirs'](v,c),steps,strict=True):
            expect = np.array([1<<code(w,x+dx,y+dy) for x,y in z],np.uint64)
            assert np.array_equal(d,expect)
        core = {code(w,x,y) for y in range(h) for x in range(w) if (x+y)%2 == c}
        rim = {code(w,x,y) for y in range(-1,h+1) for x in range(-1,w+1)
               if ((x in (-1,w)) != (y in (-1,h))) and (x+y)%2 == c}
        assert core.isdisjoint(rim)

def audit(w,h,paths):
    shifts(w,h)
    for c in (0,1):
        sub = [p for p in paths if sum(p[0])%2 == c]
        if not sub:
            continue
        bit = np.array([[1<<code(w,*p[i]) for p in sub] for i in range(100)],np.uint64)
        occ = [np.bitwise_or.reduce(bit[[i for i in H if (i%2)^c==k]],axis=0) for k in (0,1)]
        for j in (0, 3, 16, 49, 64):
            D,v = api['domains'](c,occ)
            for i in M[:j]:
                assert np.all(D[i]&bit[i])
                D[i] = bit[i].copy()
            api['reserve'](D,c,v)
            assert v.all()
            for _ in range(4):
                api['arcs'](D,c,v)
                api['singles'](D,c,occ,v)
                api['reserve'](D,c,v)
                assert v.all()
                assert np.all(np.array(D) & bit)
        # Feed a real H set to the same exhaustive routine used for exclusions.
        # It must stop on an unresolved completion instead of printing PASS.
        try:
            api['solve'](c,[x[:1] for x in occ])
        except AssertionError as err:
            assert err.args[0][0] == 'unresolved'
        else:
            raise AssertionError('valid board incorrectly eliminated')
    print('control box',w,h,'oriented walks',len(paths),flush=True)

assert count(walk(moves)) == 48
sample = [snake(5),snake(6)]
if len(sys.argv) == 2:
    with gzip.open(sys.argv[1], 'rt') as f:
        for line in f:
            n,m = line.split()
            p = walk(m)
            assert count(p)==int(n)
            sample.append(p)
print('valid input walks including two synthetic controls',len(sample))
for w,h in [(5,17),(6,16),(7,15)]:
    legal = [q for p in sample for q in fits(p,w,h)]
    assert legal
    audit(w,h,legal)
print('PASS')
```

### Small.py

```python
"""Exhaust the small tight boxes by independently listing K, then deleting Q.

For each allowed pair (K,Q) compare the exact geometric part of the packed
checker and its local counts with uncompressed sets. The S100a totals are
deliberately not applied to the toy boxes.
"""
from pathlib import Path
import runpy
import sys
import itertools
import io
import contextlib

if not __debug__:
    raise RuntimeError('Keep assertions enabled')

api = runpy.run_path(str(Path(__file__).with_name('Strips.py')))

def get_transition(width, height):
    # Observe the local function on return. Nothing in Strips.py is patched.
    keep = []
    def observe(frame, event, arg):
        if frame.f_code is api['tight'].__code__ and event == 'return':
            keep.append(frame.f_locals['nextrows'])
    with contextlib.redirect_stdout(io.StringIO()):
        sys.setprofile(observe)
        try:
            api['tight'](width,height)
        finally:
            sys.setprofile(None)
    return keep[0]

def neighbors(p):
    x,y = p
    return {(x+1,y),(x-1,y),(x,y+1),(x,y-1)}

def counts(z):
    a = sum((i+j)%2==0 for i,j in z)
    return [a,len(z)-a]

def test(w,h):
    front = get_transition(w,h)
    masks = [set(range(i,j)) for i in range(w) for j in range(i+1,w+1)]
    rect = set(itertools.product(range(w),range(h)))
    adj = {p:neighbors(p) for p in rect}
    nk = tests = hollow = 0
    for rows in itertools.product(masks,repeat=h):
        if not all(r&s for r,s in zip(rows,rows[1:])):
            continue
        cols = [[y for y,row in enumerate(rows) if x in row] for x in range(w)]
        if any(not col or col[-1]-col[0]+1!=len(col) for col in cols):
            continue
        K = {(x,y) for y,row in enumerate(rows) for x in row}
        nk += 1
        sites = sorted(p for p in K if len(adj[p]&K)==2)
        def mark(i,used,Q):
            if i==len(sites):
                yield Q
                return
            p = sites[i]
            yield from mark(i+1,used,Q)
            if p not in used and not (adj[p]&K&used):
                yield from mark(i+1,used|{p}|(adj[p]&K),Q|{p})
        for Q in mark(0,set(),set()):
            H = K-Q
            if len({p[0] for p in H})<w or len({p[1] for p in H})<h:
                hollow += 1
            xset = {p for p in rect-H if len(adj[p]&H)>=2}
            inset = {p for p in H if adj[p]<=H}
            X,I = [0,0],[0,0]
            state = (0,0,0,0)
            for y in range(h):
                bits = sum(1<<x for x in range(w) if (x,y) in H)
                move = [v for v in front(*state) if v[0]==bits]
                assert len(move)==1, (w,h,rows,Q,y)
                state = move[0][:4]
                for c in range(2):
                    X[c^(y%2)] += move[0][4+c]
                    I[c^(y%2)] += move[0][6+c]
            assert (state[0]|state[2]) == (1<<w)-1
            assert X==counts(xset) and I==counts(inset)
            tests += 1
    print('grid',w,h,'K',nk,'marked pairs',tests,'empty H line',hollow,flush=True)

for pair in [(3,3),(3,4),(4,3),(4,4)]:
    test(*pair)
print('PASS')
```

### Negative.py

```python
"""Check that Lean rejects intentionally damaged records and a wrong witness score."""
from pathlib import Path
import os, subprocess, tempfile, re
here = Path(__file__).resolve().parent
s = (here/'Certificate.lean').read_text()
if not __debug__:
    raise RuntimeError("Keep assertions enabled")
assert (here/'Certificate.olean').is_file()
source = ['import Certificate', 'open Audit S100a']
for j,patch in enumerate('ABCC'):
    anchor = s.split('def patch'+patch+' : Partial := [')[1].split(']')[0].strip().split(')')[0]+')'
    literal = s.split('def order'+str(j)+' : Partial := [')[1].split(']')[0]
    assert literal.count(anchor) == 1
    broken = literal.replace(anchor,anchor.split(',')[0]+',90,90)')
    source.append('def damaged%d : Partial := ['%j+broken+']')
    source.append('example : dominated damaged%d := by unfold dominated; decide +kernel'%j)
source += ['example : contacts witness = 49 := by decide +kernel']
with tempfile.TemporaryDirectory() as name:
    d = Path(name)
    (d/'Damage.lean').write_text('\n'.join(source)+'\n')
    env = dict(os.environ, LEAN_PATH=str(here))
    r = subprocess.run(['lean','-DmaxRecDepth=5000','-DmaxHeartbeats=5000000','Damage.lean'],
                       capture_output=True,text=True,env=env,cwd=d)
    msg=r.stdout+r.stderr
    errors=[line for line in msg.splitlines() if 'error:' in line]
    for line in errors:
        print(line)
    assert r.returncode!=0 and len(errors)==5
    assert all('false' in line.lower() or 'decide' in line for line in errors)
print('PASS: Lean rejected all four single-anchor mutations and the false witness score.')
```
