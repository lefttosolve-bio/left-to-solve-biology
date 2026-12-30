# Individual testing is minimax through the inclusive ratio 27/10

With exactly d positives among n items, 0 < d < n, identifying every positive requires n−1 tests in the worst case whenever 10n ≤ 27d. The final section gives the 2.70 proof and verifier. It uses the 43/16 and 2.69 certificates reproduced below. The full Hu–Hwang–Wang conjecture extends to 3. Priority is unverified.

## Exact worst-case counts for five small instances

There are n samples and exactly d positives. A pooled test returns one bit indicating whether its pool contains any positive. Each successive pool may depend on previous answers. The goal is to identify all positive samples with the fewest tests in the worst case. [Left to Solve contract](https://lefttosolve.com/biology/p/group-testing-hu-hwang-wang-cutoff) · [Hu–Hwang–Wang conjecture and definitions](https://arxiv.org/pdf/2012.02630)

| Positives d | Samples n | Minimum worst-case tests |
|---:|---:|---:|
| 2 | 6 | 5 |
| 3 | 8 | 7 |
| 3 | 9 | 8 |
| 4 | 11 | 10 |
| 4 | 12 | 11 |

Save the first code block as `run.py` and run `python3 run.py` to replay all five minimax searches. Each row gives its elapsed time. The final interval is for (4,12). The contract lists all five as computational warm-ups. The general cutoff conjecture remains open.

## Verification

Each state tracks all d-subsets consistent with previous answers. The recursive predicate asks whether a decision tree of at most h further tests can identify the correct subset. A state with at most one hypothesis succeeds. If there are more than 2^h hypotheses it fails because each leaf identifies at most one. Otherwise the predicate tries the possible pools and succeeds exactly when both outcome branches can be solved at depth h−1. A constant-outcome test can be dropped. All counts and bit masks use exact integers.

Items in the same cell of the history partition occurred in precisely the same past pools. Permuting them preserves the entire hypothesis set, so every new pool is equivalent to a representative specified by how many items it takes from each cell. After either answer, splitting the cells by membership in that pool preserves the invariant. The implementation enumerates all possible counts independently in every cell. The cache only reuses an answer for identical inputs.

Each search rules out depth n−2. An explicit matching upper bound tests n−1 individual items and infers the status of the last from the known d. The larger instance takes around one second on the local Mac under CPython 3.12. A separate all-pools implementation tries all pools without symmetry pruning for every 2 ≤ n ≤ 7 and every 1 ≤ d < n. It checks that the optimized solver accepts the reference optimum and rejects one fewer test.

## Exact replay

Prepared using OpenAI Codex (GPT-6). The following Python 3.12 program uses only the standard library.

```python
"""Exhaustive decision-tree feasibility for noiseless adaptive group tests."""
from functools import lru_cache
from itertools import combinations, product
import json
from time import monotonic


def feasible(n, d, depth):
    hypotheses = [sum(1 << i for i in indices)
                  for indices in combinations(range(n), d)]
    all_candidates = (1 << len(hypotheses)) - 1
    universe = (1 << n) - 1
    # negative[test] has a bit for every hypothesis disjoint from the pool.
    negative = [all_candidates]
    for item in range(n):
        avoids = sum(1 << j for j, hypothesis in enumerate(hypotheses)
                     if not hypothesis & (1 << item))
        negative.extend([mask & avoids for mask in negative])

    @lru_cache(maxsize=65536)
    def prefixes(cell):
        options = [0]
        while cell:
            bit = cell & -cell
            options.append(options[-1] | bit)
            cell ^= bit
        return options

    @lru_cache(maxsize=100000)
    def fits(candidates, cells, remaining):
        count = candidates.bit_count()
        if count <= 1:
            return True
        if count > 1 << remaining:
            return False
        capacity = 1 << (remaining - 1)
        for pieces in product(*(prefixes(cell) for cell in cells)):
            pool = sum(pieces)
            no = candidates & negative[pool]
            no_count = no.bit_count()
            if not 0 < no_count < count or max(no_count, count - no_count) > capacity:
                continue
            yes = candidates ^ no
            # Items with identical test histories are interchangeable.
            next_cells = tuple(part for cell, chosen in zip(cells, pieces)
                               for part in (chosen, cell ^ chosen) if part)
            branches = (yes, no) if count - no_count >= no_count else (no, yes)
            if all(fits(branch, next_cells, remaining - 1) for branch in branches):
                return True
        return False

    outcome = fits(all_candidates, (universe,), depth)
    fits.cache_clear()
    return outcome


if __name__ == '__main__':
    for d, n in [(2, 6), (3, 8), (3, 9), (4, 11), (4, 12)]:
        start = monotonic()
        if feasible(n, d, n - 2):
            raise ValueError(f'Found a shallower decision tree for {(d,n)}')
        # The matching upper bound follows by testing n-1 single items.
        print(json.dumps(dict(d=d, n=n, minimum=n-1, seconds=round(monotonic()-start, 3))), flush=True)
    print(json.dumps(dict(interval=[str(n-1), str(n-1)])))
```

## Individual testing is optimal through 43/16

Suppose exactly d of n items are positive, with 0 < d < n. Each adaptive query tests any subset and returns whether it contains a positive. Write M(d,n) for the minimum worst-case number of queries needed to identify every positive. Whenever 16n ≤ 43d, we obtain M(d,n) = n−1. This includes M(25,67) = 66 and the boundary case M(16,43) = 42. The conjectured cutoff is 3. [Problem](https://lefttosolve.com/biology/p/group-testing-hu-hwang-wang-cutoff)

Testing n−1 items individually always suffices since the known count determines the last item. For d ≥ 193 the matching lower bound throughout this range is the theorem of Leu, Lin and Weng. The computation below supplies the remaining 31,176 integer pairs with 1 ≤ d ≤ 192. Riccio and Colbourn previously reported computing the all-d cutoff 251/95. Priority for the inclusive 43/16 result is unverified. [Leu, Lin and Weng](https://scholars.ncu.edu.tw/zh/publications/note-on-a-conjecture-for-group-testing/) · [Riccio and Colbourn, p. 673](https://doi.org/10.11650/twjm/1500407300)

### How the finite certificate works

1. A binary tree of height h can distinguish at most 2^h possibilities. After a first query of size k, there are C(n−k,d) possible positive sets on its negative branch and C(n,d)−C(n−k,d) on its positive branch. Minimize the larger branch over k to obtain an initial lower bound.
2. A singleton first query costs at least 1 + max(M(d,n−1), M(d−1,n−1)). For any larger first query, Lemma 2.7 of Leu gives a lower bound of 1 + M(d−1,n−1) on the remaining cost after a positive answer. Add the first query and take the minimum of the two bounds. A useless query can be discarded. Applying this inequality in increasing order of n propagates lower bounds to larger instances. [Leu, Lemma 2.7](https://doi.org/10.1017/S1446181108000175)
3. For each listed step, try every query through the specified number of levels. Negative tests remove their items. Each previous positive test must contain a positive among its remaining members. Inclusion–exclusion gives the exact number of compatible d-subsets. A test only needs one representative for each choice of how many items it takes from every class of items with identical previous memberships. For a fixed choice from all other classes, increasing the count from the last class can only decrease the negative-branch count and increase the positive-branch count. This justifies both shortcuts in the inner loop.
4. A positive test with just one available member forces that item to be positive. Give these forced statuses to the algorithm for free and discard the constraints they satisfy. Queries containing a fixed positive can be answered immediately. If r positives remain among s available items and all constraints are satisfied, the residual cost is at least the previously certified M(r,s) lower bound. Otherwise, restrict to the subfamily with a positive in the intersection of all remaining positive tests. If that intersection is a singleton, fixing it gives the lower bound M(r−1,s−1). If it has at least two items, Lemma 2.7 gives 1 + M(r−1,s−1). Every member of this subfamily is consistent with the history.
5. A branch is impossible at the given height if it exceeds the leaf capacity or a residual lower bound exceeds its remaining tests. All choices at a node must fail on at least one outcome to certify an obstruction. An unresolved branch is treated as potentially feasible. Each of the 197 listed steps is checked against the preceding table before any new bound is inserted. The last loop explicitly checks n−1 for every finite pair, including equality in 16n ≤ 43d.

Save the following block as `verify_boundary.py` and run `python3 verify_boundary.py`. It needs only the standard library. A separate implementation used labelled item masks and removed redundant positive constraints to generate and check the bounds. The full proof uses the Python certificate and the published results.

```python
"""Verify conditional lower bounds for adaptive noiseless group testing."""
from functools import lru_cache
from itertools import product
from math import comb


def hypotheses(n, d):
    return comb(n, d) if 0 <= d <= n else 0


def elementary():
    table = {}
    for n in range(2, 517):
        for d in range(1, min(n, 193)):
            total = comb(n, d)
            # The larger first branch is minimized where negative counts
            # cross half the total. Include empty and uninformative pools.
            best = total
            for size in range(n+1):
                negative = hypotheses(n-size, d)
                best = min(best, max(negative, total-negative))
                if 2*negative <= total:
                    break
            table[d,n] = 1+(best-1).bit_length()
    return table


def propagate(table, first=2):
    for n in range(first, 517):
        for d in range(1, min(n, 193)):
            a = table.get((d,n-1), 0)
            b = table.get((d-1,n-1), 0)
            table[d,n] = max(table[d,n], min(1+max(a,b), 2+b))


def rejects(table, d, n, height, depth):
    # cells[mask] is the number of available items belonging to exactly
    # those earlier positive queries. Items in negative queries are removed.
    @lru_cache(maxsize=10000)
    def count(cells):
        result = 0
        for missed in range(len(cells)):
            available = sum(size for mask,size in enumerate(cells) if not mask & missed)
            term = hypotheses(available, d)
            result += -term if missed.bit_count()%2 else term
        return result

    def conditional_lower(cells):
        nitems = sum(cells)
        nt = len(cells).bit_length()-1
        forced = set()
        # A positive query with only one available member forces that item.
        for j in range(nt):
            parts = [m for m,size in enumerate(cells) if size and m & (1<<j)]
            if len(parts)==1 and cells[parts[0]]==1:
                forced.add(parts[0])
        remaining = (1<<nt)-1
        for mask in forced:
            remaining &= ~mask
        need, free = d-len(forced), nitems-len(forced)
        if not 0 < need < free:
            return 0
        if not remaining:
            return table.get((need,free), 0)
        # Requiring a positive in the intersection restricts to a subfamily.
        common = sum(size for m,size in enumerate(cells)
                     if m not in forced and (m & remaining)==remaining)
        if common:
            return table.get((need-1,free-1), 0) + int(common>=2)
        return 0

    def impossible(cells, h, levels):
        total = count(cells)
        if total<=1:
            return False
        if total>1<<h or conditional_lower(cells)>h:
            return True
        if not levels or total<=1<<(h-levels):
            return False
        large = max(range(len(cells)), key=cells.__getitem__)
        rest = [i for i,x in enumerate(cells) if x and i!=large]
        cap = 1<<(h-1)
        for counts in product(*(range(cells[i]+1) for i in rest)):
            left = list(cells)
            for i,x in zip(rest,counts):
                left[i]-=x
            def avoiding(k):
                left[large]=cells[large]-k
                return count(tuple(left))
            lo, hi = 0, cells[large]
            while lo<hi:
                mid=(lo+hi)//2
                if avoiding(mid)>cap:
                    lo=mid+1
                else:
                    hi=mid
            for k in range(lo,cells[large]+1):
                no=avoiding(k)
                if total-no>cap:
                    break
                if no>cap or impossible(tuple(left),h-1,levels-1):
                    continue
                taken=tuple(a-b for a,b in zip(cells,left))
                if not impossible(tuple(left)+taken,h-1,levels-1):
                    return False
        return True
    return impossible((n,),height,depth)


# Each row lists d, n, excluded height, and prefix depth.
ANCHORS = [
    (7, 27, 20, 2), (8, 33, 24, 2), (9, 36, 27, 4), (10, 40, 30, 2),
    (11, 43, 33, 3), (11, 44, 33, 2), (12, 47, 36, 2), (13, 50, 39, 3),
    (13, 53, 40, 2), (14, 56, 43, 4), (14, 57, 43, 2), (15, 60, 46, 2),
    (16, 63, 49, 4), (16, 64, 49, 2), (17, 67, 52, 2), (17, 69, 53, 4),
    (19, 73, 58, 5), (20, 74, 60, 2), (21, 75, 62, 3), (22, 76, 64, 3),
    (23, 77, 66, 3), (18, 71, 55, 2), (18, 73, 56, 2), (19, 76, 59, 2),
    (20, 79, 62, 5), (21, 80, 64, 2), (22, 81, 66, 2), (23, 82, 68, 2),
    (24, 83, 70, 3), (25, 84, 72, 3), (26, 85, 74, 3), (19, 77, 59, 2),
    (20, 80, 62, 2), (21, 83, 65, 2), (22, 86, 68, 5), (22, 87, 68, 2),
    (22, 89, 69, 3), (24, 93, 74, 5), (23, 93, 72, 2), (24, 96, 75, 2),
    (25, 99, 78, 5), (25, 100, 78, 2), (26, 103, 81, 2), (27, 106, 84, 5),
    (27, 107, 84, 2), (26, 106, 82, 2), (25, 105, 80, 3), (24, 104, 78, 5),
    (19, 97, 66, 2), (27, 109, 85, 2), (28, 112, 88, 5), (28, 113, 88, 2),
    (27, 112, 86, 2), (26, 111, 84, 3), (23, 107, 77, 2), (29, 116, 91, 2),
    (30, 119, 94, 4), (31, 122, 97, 5), (32, 123, 99, 2), (33, 124, 101, 2),
    (34, 125, 103, 3), (35, 126, 105, 3), (36, 127, 107, 3), (37, 128, 109, 3),
    (30, 120, 94, 2), (31, 123, 97, 2), (31, 125, 98, 3), (33, 129, 103, 5),
    (34, 130, 105, 2), (35, 131, 107, 2), (36, 132, 109, 2), (37, 133, 111, 3),
    (38, 134, 113, 3), (39, 135, 115, 3), (40, 136, 117, 3), (32, 127, 100, 2),
    (32, 129, 101, 2), (33, 132, 104, 2), (34, 135, 107, 5), (34, 136, 107, 2),
    (35, 139, 110, 2), (36, 142, 113, 5), (36, 143, 113, 2), (35, 142, 111, 2),
    (34, 141, 109, 2), (33, 140, 107, 3), (36, 145, 114, 2), (37, 148, 117, 5),
    (37, 149, 117, 2), (36, 148, 115, 2), (35, 147, 113, 2), (34, 146, 111, 3),
    (31, 142, 104, 3), (38, 152, 120, 2), (39, 155, 123, 4), (40, 158, 126, 5),
    (41, 159, 128, 2), (42, 160, 130, 2), (43, 161, 132, 2), (44, 162, 134, 3),
    (45, 163, 136, 3), (46, 164, 138, 3), (47, 165, 140, 3), (39, 156, 123, 2),
    (40, 159, 126, 2), (40, 161, 127, 3), (42, 165, 132, 5), (41, 165, 130, 2),
    (42, 168, 133, 2), (43, 171, 136, 5), (43, 172, 136, 2), (44, 175, 139, 2),
    (44, 177, 140, 5), (45, 179, 142, 2), (44, 178, 140, 2), (43, 177, 138, 2),
    (42, 176, 136, 2), (41, 175, 134, 3), (38, 171, 127, 2), (35, 167, 120, 3),
    (45, 181, 143, 2), (46, 184, 146, 4), (47, 187, 149, 5), (48, 188, 151, 2),
    (49, 189, 153, 2), (50, 190, 155, 2), (51, 191, 157, 2), (52, 192, 159, 3),
    (53, 193, 161, 3), (54, 194, 163, 3), (55, 195, 165, 3), (46, 185, 146, 2),
    (47, 188, 149, 2), (48, 191, 152, 2), (49, 194, 155, 5), (49, 195, 155, 2),
    (49, 197, 156, 2), (50, 200, 159, 5), (50, 201, 159, 2), (51, 204, 162, 2),
    (52, 207, 165, 4), (52, 208, 165, 2), (53, 211, 168, 2), (53, 213, 169, 4),
    (55, 217, 174, 5), (54, 217, 172, 2), (55, 220, 175, 2), (56, 223, 178, 5),
    (56, 224, 178, 2), (57, 227, 181, 2), (57, 229, 182, 5), (58, 231, 184, 2),
    (58, 233, 185, 2), (59, 236, 188, 3), (59, 237, 188, 2), (60, 240, 191, 2),
    (61, 243, 194, 3), (62, 247, 197, 2), (62, 249, 198, 4), (63, 252, 201, 5),
    (63, 253, 201, 2), (64, 256, 204, 2), (65, 259, 207, 4), (65, 260, 207, 2),
    (66, 263, 210, 2), (66, 265, 211, 4), (67, 269, 214, 2), (68, 272, 217, 3),
    (69, 276, 220, 2), (70, 279, 223, 3), (71, 283, 226, 2), (71, 285, 227, 2),
    (72, 288, 230, 3), (73, 292, 233, 2), (74, 295, 236, 3), (75, 299, 239, 2),
    (75, 301, 240, 4), (76, 305, 243, 2), (77, 308, 246, 2), (79, 315, 252, 2),
    (80, 321, 256, 2), (81, 324, 259, 3), (82, 328, 262, 2), (83, 331, 265, 2),
    (84, 337, 269, 2), (86, 344, 275, 2), (88, 351, 281, 2), (90, 360, 288, 2),
    (92, 367, 294, 2), (93, 373, 298, 2), (29, 115, 91, 6), (32, 139, 105, 6),
    (27, 132, 93, 6), (38, 151, 120, 6), (45, 180, 143, 6), (27, 108, 85, 7),
    (36, 144, 114, 7),
]

def verify():
    table=elementary()
    propagate(table)
    for d,n,h,depth in ANCHORS:
        if table[d,n] <= h:
            if not rejects(table,d,n,h,depth):
                raise ValueError(f"Unverified step {(d,n,h,depth)}")
            table[d,n]=h+1
            propagate(table,n+1)
    checked=0
    for d in range(1,193):
        for n in range(d+1,43*d//16+1):
            if table[d,n]!=n-1:
                raise ValueError(f"Unverified case {(d,n,table[d,n])}")
            checked+=1
    print(f"Verified {checked} finite cases, including M(25,67) = {table[25,67]}.")
    print(f"Checked the inclusive 43/16 cutoff through d=192 using {len(ANCHORS)} listed steps.")

if __name__=="__main__":
    verify()
```

## Inclusive cutoff of 2.69

Write n(d) = floor(269d/100). For 1 ≤ d ≤ 229 the following script checks M(d,n)=n−1 for all 44,393 pairs d < n ≤ n(d). It replays the previous certificate and 42 additional decision-tree obstructions. The last one rules out height 104 with 33 positives among 131 items. Propagating that bound gives M(58,156)=155. The labelled-item search and the separate membership-count verifier both exclude that height.

For larger d, define W(d,n,q) = 4^q C(n−q,d−q). The finite Hu–Hwang–Wang inequality bounds M(d,n) below by the smaller of n−1 and 2q + ceil(log2 C(n−q,d−q)), for 0 < q ≤ d < n. Thus 4W(d,n,q) > 2^n suffices. The strict comparison accounts for the ceiling. [Theorem 1.1 in Riccio and Colbourn](https://doi.org/10.11650/twjm/1500407300)

For each integer d from 230 through 729, take n=n(d) and q=floor((4d−n)/3). All 500 strict comparisons pass with exact integers. The block (d,n,q)=(500,1345,218) separately satisfies W ≥ 2^1345. Vandermonde’s identity gives W(d+500,n+1345,q+218) ≥ W(d,n,q) W(500,1345,218). To see this, count just the choices taking d−q elements from the first block and 282 elements from the second. Since n(d+500)=n(d)+1345, the strict inequality persists on each of the 500 residue classes. Individual optimality at n(d) implies individual optimality for every smaller n>d by Lemma 2.3 of Leu. [Leu, Lemma 2.3](https://doi.org/10.1017/S1446181108000175)

Save the preceding 43/16 verifier as `verify_boundary.py`. Save the block below as `submit269.py` in the same folder and run `python3 submit269.py`. It checks both certificates and the large-d reduction. The full argument is computer-assisted.

```python
"""Run beside verify_boundary.py from the preceding proof."""
from math import comb
import verify_boundary as earlier


def endpoint(d):
    return 269*d//100


def weight(d,n,q):
    return 4**q*comb(n-q,d-q)


def close_table(table, first):
    for n in range(first,617):
        for d in range(1,min(n,230)):
            a=table.get((d,n-1),0)
            b=table.get((d-1,n-1),0)
            table[d,n]=max(table[d,n],min(1+max(a,b),2+b))


def verify():
    earlier.verify()
    if weight(500,1345,218)<2**1345:
        raise ValueError("Block check failed")
    for d in range(230,730):
        n=endpoint(d)
        q=(4*d-n)//3
        if not (0<q<=d and 4*weight(d,n,q)>2**n):
            raise ValueError(("tail",d))
    table={}
    for n in range(2,617):
        for d in range(1,min(n,230)):
            total=comb(n,d)
            best=total
            for k in range(1,n+1):
                no=comb(n-k,d)
                best=min(best,max(no,total-no))
                if 2*no<=total:
                    break
            table[d,n]=1+(best-1).bit_length()
    for d,n,h,_ in earlier.ANCHORS:
        table[d,n]=max(table[d,n],h+1)
    close_table(table,2)
    for d,n,h,depth in EXTRA:
        if table[d,n]<=h:
            if not earlier.rejects(table,d,n,h,depth):
                raise ValueError(("step",d,n,h,depth))
            table[d,n]=h+1
            close_table(table,n+1)
    return [(d,n,table[d,n]) for d in range(1,230)
            for n in range(d+1,endpoint(d)+1) if table[d,n]<n-1]

EXTRA = [
    (71, 282, 226, 4), (76, 304, 243, 4), (78, 311, 249, 3), (79, 317, 253, 4),
    (82, 327, 262, 4), (83, 333, 266, 4), (85, 340, 272, 3), (87, 347, 278, 3),
    (88, 353, 282, 3), (89, 356, 285, 3), (91, 363, 291, 3), (92, 369, 295, 3),
    (94, 376, 301, 3), (96, 383, 307, 3), (97, 389, 311, 3), (98, 392, 314, 3),
    (100, 399, 320, 3), (101, 405, 324, 3), (103, 412, 330, 3), (105, 421, 337, 3),
    (107, 428, 343, 3), (109, 435, 349, 3), (113, 451, 362, 3), (114, 457, 366, 3),
    (17, 66, 52, 5), (26, 102, 81, 7), (35, 138, 110, 7), (42, 167, 133, 7),
    (43, 173, 137, 7), (49, 196, 156, 7), (51, 203, 162, 7), (52, 209, 166, 6),
    (56, 225, 179, 7), (58, 232, 185, 6), (60, 239, 191, 5), (61, 245, 195, 6),
    (65, 261, 208, 6), (67, 268, 214, 6), (69, 275, 220, 5), (73, 291, 233, 5),
    (74, 297, 237, 5),
    (33, 131, 104, 8),
]

if __name__=="__main__":
    missing=verify()
    if missing:
        raise ValueError(missing)
    print("Verified the inclusive cutoff 269/100.")
```

## Inclusive cutoff of 2.70

For every pair of integers 0 < d < n with 10n ≤ 27d, the worst-case minimum M(d,n) equals n−1. The upper bound follows by testing n−1 individuals. For example, 10 positives among 27 items require 26 tests, and 90 among 243 require 242. The conjecture goes up to 3.

For 1 ≤ d ≤ 590 the verifier below checks all 296,121 integer pairs in the claimed range. It begins with the preceding 2.69 certificate and the first-query lower bounds explained above. Each subsequent certificate row rules out a specified decision-tree height. The argument below explains how lower bounds for a family consistent with earlier tests can also certify bounds at other rows.

**Disclosing one positive.** Work on the available items after removing all items in negative tests. The feasible family consists of all d-subsets hitting each of a list of required positive pools. Suppose x and y are different items with identical memberships in every required pool. Let G be the residual problem obtained by fixing x positive and removing that item. If G has positive minimax cost, the cost of the original family is at least 1 + M(G).

To prove this, take an original algorithm of height H and simulate it on an unknown solution of G. Until the first query touching x or y, ask its queries unchanged. At that first query, assign the fixed positive to a touched member of the pair and answer positive for free. The simulator can choose between the two names at this point because their initial memberships agree and no earlier query touched either. Subsequent queries use this fixed assignment, and the final answer is relabelled back. This saves one test on every path that touches the pair.

If the algorithm finishes before depth H without touching the pair, the simulation already uses at most H−1 tests. Otherwise, after H−1 such queries, consider a final query that also avoids the pair. Every compatible solution with at least one of x,y positive must contain both. Indeed, swapping a single positive between x and y would give two indistinguishable solutions even after the last query. Fix any compatible solution containing both. Every negative item must already occur in an earlier negative query: otherwise exchange x for that negative item. The initial positive pools remain hit because y has the same memberships as x, and all previous answers are preserved. This would give a compatible solution with just one of x,y positive. Consequently all negatives are already determined, and the simulation can finish before the final query. Thus G can always be solved in at most H−1 tests.

**Using a history.** The membership-count array lists how many available items have each membership mask in the earlier positive queries. A negative answer removes all queried items. A positive answer adds a membership bit. The checker simplifies redundant pools and forced singleton positives. It counts the remaining hypotheses exactly by inclusion–exclusion and represents every query by the counts it takes from the membership classes. Disclosing one positive from a class satisfies every positive pool containing that class. When the class has at least two members, the preceding argument charges one additional test if the residual lower bound is positive. With a single required pool of size p, the checker also uses the preceding Leu bound and the subfamily on at most p+d−1 items in which every d-subset necessarily hits the pool. If a branch with a positive answer is impossible at some query size, the positive family for a larger nested query contains it, so those larger sizes are ruled out as well.

A history whose height h is ruled out gives an ordinary lower bound of h+1 by restricting the original problem to that history. It also gives h+1 when only its smallest recorded positive pool, of size p, is required to be hit: that family contains the history family. A larger required pool contains the corresponding restricted family after relabelling.

**Transferring a conditional bound.** Suppose L is a certified lower bound for d₀ positives on n₀ items with a required positive pool of size p, with n₀>p. It gives L+d−d₀ on d ≥ d₀ positives when n−d ≥ n₀−d₀ and the required pool is at least p. Restrict to a fixed p-subset of that pool and fix the excess n−d−(n₀−d₀) negatives outside it. Among the remaining items outside the p-subset, disclose d−d₀ positives in succession. Before each disclosure there are at least two interchangeable outside items because at least n₀−p remain after all disclosures. Applying the preceding argument at each step gives the bound; the terminal residual family has positive cost for the stored histories. The implementation uses the cases where the negative counts agree or differ by one and stores prefix maxima of L−d₀. Every numerical update follows a verified certificate row, a subfamily inclusion, or the first-query inequality.

**Large populations.** Put n(d)=floor(27d/10) and W(d,n,q)=4^q C(n−q,d−q). As in the 2.69 proof, 4W > 2^n suffices by the Hu–Hwang–Wang inequality. For each of the 1,100 integers 591 ≤ d ≤ 1690, this holds with n=n(d) and q=floor((4d−n)/3). The block (1100,2970,476) satisfies W ≥ 2^2970. Vandermonde’s identity gives a lower bound on the combined W by multiplying the two W values: use the term that takes d−q items from the original block and 624 from the added block. As n(d+1100)=n(d)+2970, induction covers every d ≥ 591. Optimality at n(d) descends to smaller n>d by Leu’s Lemma 2.3. [Hu–Hwang–Wang bound as Theorem 1.1 in Riccio and Colbourn](https://doi.org/10.11650/twjm/1500407300) · [Leu, Lemma 2.3](https://doi.org/10.1017/S1446181108000175)

Save the next block as `submit270.py` beside `submit269.py` and `verify_boundary.py` from the preceding sections. Run `python3 submit270.py` using standard Python. The ordinary rows give (d,n,excluded height,prefix depth). History rows give (d,excluded height,prefix depth,membership counts...). The final loop checks each finite pair and reports any unresolved ones. The full 2.70 proof is computer-assisted.

```python
"""Replay the finite 2.70 screen alongside submit269.py and verify_boundary.py."""
from collections import defaultdict, deque
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb
import submit269
from verify_boundary import ANCHORS

MAX_D = 590
MAX_N = 27*MAX_D//10


class Bounds:
    def __init__(self):
        self.rows = [[0]*(MAX_D+1) for _ in range(MAX_N+1)]
        self.known_pools = defaultdict(dict)
        self.transfers = defaultdict(dict)
        self.pool_cache = {}
        for n in range(2,MAX_N+1):
            total = 1
            for d in range(1,min(n,MAX_D+1)):
                total = total*(n-d+1)//d
                if 100*n <= 269*d:
                    self.rows[n][d] = n-1
                    continue
                best = negative = total
                k = 0
                while 2*negative > total:
                    negative = negative*(n-k-d)//(n-k)
                    k += 1
                    best = min(best,max(negative,total-negative))
                self.rows[n][d] = 1+(best-1).bit_length()
        for d,n,h,_ in ANCHORS + submit269.EXTRA:
            self.rows[n][d] = max(self.rows[n][d],h+1)
        for n in range(2,MAX_N+1):
            for d in range(1,min(n,MAX_D+1)):
                self.rows[n][d] = max(self.rows[n][d],self.recurrence(d,n))

    def ordinary(self,d,n):
        return self.rows[n][d] if 0<d<n<=MAX_N and d<=MAX_D else 0

    def recurrence(self,d,n):
        row = self.rows[n-1]
        return min(1+max(row[d],row[d-1]),2+row[d-1])

    def pool_bound(self,d,n,size):
        key = (d,n,size)
        if key in self.pool_cache:
            return self.pool_cache[key]
        bounds = self.known_pools.get((d,n),{})
        best = max((h for p,h in bounds.items() if p<=size),default=0)
        for delta in (n-d,n-d-1):
            for p in range(2,min(size,8)+1):
                index = self.transfers.get((delta,p))
                if index:
                    i = d
                    while i:
                        if i in index:
                            best = max(best,index[i]+d)
                        i -= i & -i
        self.pool_cache[key] = best
        return best

    def add(self,d,n,value,pool=0):
        if pool:
            record = self.known_pools[d,n]
            record[pool] = max(record.get(pool,0),value)
            if n>pool:
                index = self.transfers[n-d,pool]
                i = d
                while i<=MAX_D:
                    index[i] = max(index.get(i,value-d),value-d)
                    i += i & -i
            self.pool_cache.clear()
        if value <= self.rows[n][d]:
            return
        self.rows[n][d] = value
        queue = deque([(d,n)])
        while queue:
            count,size = queue.popleft()
            if size==MAX_N:
                continue
            for k in (count,count+1):
                if k>MAX_D or k>=size+1:
                    continue
                lower = self.recurrence(k,size+1)
                if lower>self.rows[size+1][k]:
                    self.rows[size+1][k] = lower
                    queue.append((k,size+1))


@lru_cache(maxsize=16000)
def normalize(cells):
    # Each old positive test is a bit set of occupied membership classes.
    tests = []
    for j in range(len(cells).bit_length()-1):
        parts = sum(1<<i for i,x in enumerate(cells) if x and i&(1<<j))
        if not parts:
            return None
        tests.append(parts)
    kept = []
    for parts in sorted(set(tests),key=int.bit_count):
        if not any(parts&q==q for q in kept):
            kept.append(parts)
    forced = 0
    for parts in kept:
        if parts.bit_count()==1 and cells[parts.bit_length()-1]==1:
            forced |= parts
    kept = [q for q in kept if not q&forced]

    def size(parts):
        result = 0
        while parts:
            bit = parts & -parts
            result += cells[bit.bit_length()-1]
            parts -= bit
        return result

    keys = {q:(size(q),tuple(sorted(size(q&r) for r in kept))) for q in kept}
    kept.sort(key=keys.__getitem__)
    merged = [0]*(1<<len(kept))
    for i,x in enumerate(cells):
        if x and not forced&(1<<i):
            mask = sum(1<<j for j,q in enumerate(kept) if q&(1<<i))
            merged[mask] += x
    return forced.bit_count(),tuple(merged)


@lru_cache(maxsize=120000)
def family_size(d,cells):
    if len(cells)==1:
        return comb(cells[0],d) if 0<=d<=cells[0] else 0
    half = len(cells)//2
    outside,inside = cells[:half],cells[half:]
    merged = tuple(x+y for x,y in zip(outside,inside))
    return family_size(d,merged)-family_size(d,outside)


def rejects(table,d,initial,height,depth):
    @lru_cache(maxsize=20000)
    def disclose(d,cells):
        n = sum(cells)
        if not 0<d<n:
            return 0
        if len(cells)==1:
            return table.ordinary(d,n)
        if len(cells)==2:
            p = cells[1]
            return max(table.pool_bound(d,n,p),
                       table.ordinary(d-1,n-1)+int(p>=2),
                       table.ordinary(d,min(n,p+d-1)))
        best = 0
        for mask,size in enumerate(cells):
            if not size or not mask&1:
                continue
            keep = [i for i in range(len(cells).bit_length()-1) if not mask&(1<<i)]
            child = [0]*(1<<len(keep))
            for k,x in enumerate(cells):
                if x:
                    new = sum(1<<j for j,i in enumerate(keep) if k&(1<<i))
                    child[new] += x
            child[0] -= 1
            value = disclose(d-1,tuple(child))
            if value:
                best = max(best,value+int(size>=2))
        return best

    def impossible(d,cells,h,levels):
        state = normalize(cells)
        if state is None:
            return False
        fixed,merged = state
        return visit(d-fixed,merged,h,levels)

    @lru_cache(maxsize=60000)
    def visit(d,cells,h,levels):
        total = family_size(d,cells)
        if total<=1:
            return False
        if total>1<<h or disclose(d,cells)>h:
            return True
        if not levels:
            return False
        large = max(range(len(cells)),key=cells.__getitem__)
        rest = [i for i,x in enumerate(cells) if x and i!=large]
        cap = 1<<(h-1)
        for parts in product(*(range(cells[i]+1) for i in rest)):
            left = list(cells)
            for i,k in zip(rest,parts):
                left[i] -= k
            def avoiding(k):
                left[large] = cells[large]-k
                return family_size(d,tuple(left))
            lo,hi = 0,cells[large]
            while lo<hi:
                mid = (lo+hi)//2
                if avoiding(mid)>cap:
                    lo = mid+1
                else:
                    hi = mid
            for k in range(lo,cells[large]+1):
                negative = avoiding(k)
                if total-negative>cap:
                    break
                if negative>cap:
                    continue
                absent = tuple(left)
                taken = tuple(a-b for a,b in zip(cells,absent))
                present = absent+taken
                if levels>=4:
                    if impossible(d,present,h-1,1):
                        break
                    if impossible(d,absent,h-1,1):
                        continue
                if impossible(d,absent,h-1,levels-1):
                    continue
                if impossible(d,present,h-1,levels-1):
                    break
                return False
        return True

    return impossible(d,initial,height,depth)


def verify():
    if submit269.verify():
        raise ValueError("Earlier certificate failed")
    if submit269.weight(1100,2970,476)<2**2970:
        raise ValueError("Induction block failed")
    for d in range(591,1691):
        n = 27*d//10
        q = (4*d-n)//3
        if not 0<q<=d or 4*submit269.weight(d,n,q)<=2**n:
            raise ValueError(("induction base",d))
    table = Bounds()
    for d,n,h,depth in ORDINARY:
        if table.ordinary(d,n)<=h:
            if not rejects(table,d,(n,),h,depth):
                raise ValueError(("ordinary",d,n,h,depth))
            table.add(d,n,h+1)
    for d,h,depth,*sizes in HISTORIES:
        cells = tuple(sizes)
        n = sum(cells)
        p = min((sum(x for i,x in enumerate(cells) if i&(1<<j))
                 for j in range(len(cells).bit_length()-1)),default=0)
        prior = table.pool_bound(d,n,p) if p else table.ordinary(d,n)
        if prior<=h:
            if not rejects(table,d,cells,h,depth):
                raise ValueError(("history",d,cells,h,depth))
        table.add(d,n,h+1,p)
    checked = 0
    missing = []
    for d in range(1,591):
        for n in range(d+1,27*d//10+1):
            checked += 1
            value = table.ordinary(d,n)
            if value>n-1:
                raise ValueError(("inconsistent",d,n,value))
            if value<n-1:
                missing.append((Fraction(n,d),d,n,value))
    missing.sort()
    print("Finite pairs:",checked,"Unresolved:",len(missing))
    print("M(10,27) =",table.ordinary(10,27))
    print("First unresolved:",missing[:1])
    return missing


ORDINARY = [tuple(map(int, row.split())) for row in """
6 23 17 3
8 30 23 3
208 831 670 3
209 834 673 3
213 853 687 3
214 856 690 3
217 869 700 3
218 872 703 3
219 876 706 3
220 879 709 3
223 892 719 3
224 895 722 3
225 899 725 3
226 902 728 3
227 908 732 3
228 911 735 3
229 915 738 3
230 918 741 3
230 921 742 3
231 924 745 3
233 931 751 3
234 934 754 3
234 937 755 3
235 940 758 3
236 944 761 3
237 947 764 3
238 950 767 3
238 953 768 3
239 956 771 3
240 960 774 3
241 963 777 3
242 966 780 3
242 967 780 3
242 969 781 3
243 972 784 3
244 976 787 3
245 979 790 3
246 983 793 3
246 985 794 3
247 988 797 3
248 992 800 3
249 995 803 3
250 999 806 3
250 1001 807 3
251 1004 810 3
252 1008 813 3
253 1011 816 3
254 1015 819 3
255 1018 822 3
255 1021 823 3
256 1024 826 3
257 1027 829 3
258 1031 832 3
259 1034 835 3
259 1037 836 3
260 1040 839 3
261 1043 842 3
262 1047 845 3
263 1050 848 3
263 1053 849 3
264 1056 852 3
265 1060 855 3
266 1063 858 3
267 1066 861 3
267 1069 862 3
268 1072 865 3
269 1076 868 3
270 1079 871 3
271 1085 875 3
272 1088 878 3
273 1092 881 3
274 1095 884 3
275 1099 887 3
275 1101 888 3
277 1108 894 3
278 1111 897 3
279 1115 900 3
279 1117 901 3
281 1124 907 3
283 1131 913 3
283 1133 914 3
285 1140 920 3
287 1147 926 3
288 1153 930 3
289 1156 933 3
291 1163 939 3
292 1169 943 3
295 1179 952 3
296 1185 956 3
298 1192 962 3
300 1201 969 3
302 1208 975 3
306 1224 988 3
308 1231 994 3
312 1247 1007 3
191 763 615 4
196 785 632 4
200 801 645 4
202 808 651 4
203 811 654 4
206 824 664 4
210 840 677 4
212 847 683 4
213 850 686 4
216 863 696 4
221 885 713 4
222 888 716 4
232 927 748 4
236 943 761 4
246 982 793 4
256 1021 825 4
12 46 36 5
14 53 42 5
16 60 48 5
162 649 522 5
168 672 541 5
174 695 560 5
178 711 573 5
179 717 577 5
182 727 586 5
183 733 590 5
185 740 596 5
187 749 603 5
189 756 609 5
191 765 616 5
193 772 622 5
195 779 628 5
197 788 635 5
199 795 641 5
201 804 648 5
204 814 657 5
205 815 659 5
206 816 661 5
207 817 663 5
204 817 658 5
207 827 667 5
210 837 676 5
211 843 680 5
214 853 689 5
215 854 691 5
216 855 693 5
217 856 695 5
215 859 693 5
216 865 697 5
219 875 706 5
220 881 710 5
223 891 719 5
224 892 721 5
225 893 723 5
226 894 725 5
227 895 727 5
225 898 725 5
226 904 729 5
229 914 738 5
230 920 742 5
233 930 751 5
234 931 753 5
235 932 755 5
236 933 757 5
235 937 757 5
239 953 770 5
240 959 774 5
244 975 787 5
249 997 804 5
2 8 5 3
2 11 6 3
4 15 11 3
3 15 9 3
4 18 12 3
5 22 15 3
4 22 13 3
5 25 16 3
4 26 14 3
6 29 19 3
6 32 20 3
5 33 18 3
8 36 25 3
6 36 21 3
9 39 28 3
8 39 26 3
7 39 24 3
9 42 29 3
6 40 22 3
8 42 27 3
11 46 34 3
9 45 30 3
12 49 37 3
11 49 35 3
10 49 33 3
12 52 38 3
11 52 36 3
10 52 34 3
12 55 39 3
11 55 37 3
10 55 35 3
14 59 44 3
12 58 40 3
11 58 38 3
14 62 45 3
12 61 41 3
16 66 50 3
14 65 46 3
13 65 44 3
12 65 42 3
16 69 51 3
14 68 47 3
13 68 45 3
17 72 54 3
16 72 52 3
14 71 48 3
17 75 55 3
16 75 53 3
19 79 60 3
17 78 56 3
16 78 54 3
20 82 63 3
19 82 61 3
17 81 57 3
16 81 55 3
20 85 64 3
19 85 62 3
17 84 58 3
20 88 65 3
22 92 70 3
20 91 66 3
22 95 71 3
20 94 67 3
24 99 76 3
20 97 68 3
25 102 79 3
23 104 76 3
24 107 79 3
24 110 80 3
28 115 89 3
26 114 85 3
24 113 81 3
29 118 92 3
28 118 90 3
29 121 93 3
29 124 94 3
31 128 99 3
29 127 95 3
31 131 100 3
33 135 105 3
30 133 99 3
34 138 108 3
32 137 104 3
32 142 106 3
32 145 107 3
37 151 118 3
34 149 112 3
38 154 121 3
37 154 119 3
34 152 113 3
38 157 122 3
36 156 118 3
38 160 123 3
40 164 128 3
37 162 122 3
39 166 127 3
41 170 132 3
38 168 126 3
43 174 137 3
40 172 131 3
44 180 141 3
41 178 135 3
45 183 144 3
43 182 140 3
45 186 145 3
43 185 141 3
47 190 150 3
45 189 146 3
47 193 151 3
44 191 145 3
46 195 150 3
48 199 155 3
45 197 149 3
50 203 160 3
47 201 154 3
51 206 163 3
49 205 159 3
51 209 164 3
48 207 158 3
52 212 167 3
50 211 163 3
52 215 168 3
49 213 162 3
51 217 167 3
54 222 174 3
56 226 179 3
52 223 171 3
55 228 178 3
57 232 183 3
54 230 177 3
58 235 186 3
56 234 182 3
58 238 187 3
55 236 181 3
60 242 192 3
57 240 186 3
60 245 193 3
61 248 196 3
58 246 190 3
60 250 195 3
63 255 202 3
59 252 194 3
61 256 199 3
65 262 208 3
65 264 209 3
62 262 203 3
65 267 210 3
67 271 215 3
63 268 207 3
66 273 214 3
69 278 221 3
65 275 213 3
67 279 218 3
70 284 225 3
66 281 217 3
68 285 222 3
71 290 229 3
73 294 234 3
69 291 226 3
71 295 231 3
74 300 238 3
70 297 230 3
72 301 235 3
76 307 244 3
73 307 239 3
76 312 246 3
74 313 243 3
77 318 250 3
76 320 249 3
78 324 254 3
81 329 261 3
79 330 258 3
82 335 265 3
80 336 262 3
82 340 267 3
83 346 271 3
87 352 280 3
84 352 275 3
87 357 282 3
86 359 281 3
88 363 286 3
87 365 285 3
88 368 288 3
92 374 297 3
90 375 294 3
92 379 299 3
91 381 298 3
93 385 303 3
94 391 307 3
97 396 314 3
95 397 311 3
98 402 318 3
98 407 320 3
103 414 331 3
99 413 324 3
103 419 333 3
101 420 330 3
103 424 335 3
104 430 339 3
108 436 348 3
105 436 343 3
108 441 350 3
108 446 352 3
114 454 365 3
109 452 356 3
113 458 365 3
111 459 362 3
113 463 367 3
112 465 366 3
113 468 369 3
118 475 380 3
115 475 375 3
118 480 382 3
116 481 379 3
118 485 384 3
119 491 388 3
123 497 397 3
120 497 392 3
123 502 399 3
123 507 401 3
129 515 414 3
124 513 405 3
128 519 414 3
126 520 411 3
128 524 416 3
128 529 418 3
133 536 429 3
130 536 424 3
133 541 431 3
133 546 433 3
134 552 437 3
138 558 446 3
136 559 443 3
138 563 448 3
138 568 450 3
144 576 463 3
140 575 456 3
142 579 461 3
141 581 460 3
143 585 465 3
144 591 469 3
148 597 478 3
145 597 473 3
147 601 478 3
148 607 482 3
154 615 495 3
149 613 486 3
152 618 493 3
151 620 492 3
152 623 495 3
153 629 499 3
158 636 510 3
155 636 505 3
157 640 510 3
157 645 512 3
162 652 523 3
159 652 518 3
162 657 525 3
162 662 527 3
163 668 531 3
168 675 542 3
165 675 537 3
167 679 542 3
167 684 544 3
169 691 550 3
172 696 557 3
170 697 554 3
171 700 557 3
173 707 563 3
177 713 572 3
174 713 567 3
176 717 572 3
177 723 576 3
182 730 587 3
178 729 580 3
181 734 587 3
180 736 586 3
181 739 589 3
182 745 593 3
187 752 604 3
184 752 599 3
186 756 604 3
186 761 606 3
191 768 617 3
188 768 612 3
191 773 619 3
191 778 621 3
192 784 625 3
197 791 636 3
194 791 631 3
195 794 634 3
196 800 638 3
201 807 649 3
198 807 644 3
201 812 651 3
199 813 648 3
200 816 651 3
202 823 657 3
206 829 666 3
203 829 661 3
205 833 666 3
206 839 670 3
211 846 681 3
207 845 674 3
210 850 681 3
210 855 683 3
215 862 694 3
211 861 687 3
216 868 698 3
213 868 693 3
214 871 696 3
219 878 707 3
215 877 700 3
220 884 711 3
217 884 706 3
219 888 711 3
223 894 720 3
219 893 713 3
225 901 726 3
221 900 719 3
225 906 728 3
223 907 725 3
224 910 728 3
229 917 739 3
225 916 732 3
230 923 743 3
227 923 738 3
229 927 743 3
233 933 752 3
229 932 745 3
231 939 751 3
234 944 758 3
232 945 755 3
233 948 758 3
235 955 764 3
240 962 775 3
236 961 768 3
238 965 773 3
239 971 777 3
244 978 788 3
240 977 781 3
243 982 788 3
242 984 787 3
243 987 790 3
244 993 794 3
249 1000 805 3
246 1000 800 3
247 1003 803 3
248 1009 807 3
250 1016 813 3
253 1021 820 3
252 1025 820 3
254 1032 826 3
258 1038 835 3
256 1039 832 3
257 1042 835 3
258 1048 839 3
260 1055 845 3
262 1059 850 3
262 1064 852 3
264 1071 858 3
267 1076 865 3
265 1077 862 3
266 1080 865 3
268 1087 871 3
269 1093 875 3
271 1097 880 3
272 1103 884 3
273 1109 888 3
276 1114 895 3
276 1119 897 3
277 1125 901 3
282 1132 912 3
279 1132 907 3
280 1135 910 3
281 1141 914 3
283 1148 920 3
285 1152 925 3
285 1157 927 3
287 1164 933 3
291 1170 942 3
289 1171 939 3
289 1173 940 3
291 1180 946 3
293 1187 952 3
294 1190 955 3
295 1196 959 3
297 1203 965 3
300 1208 972 3
298 1209 969 3
299 1212 972 3
301 1219 978 3
306 1226 989 3
302 1225 982 3
303 1228 985 3
305 1235 991 3
306 1241 995 3
309 1246 1002 3
309 1251 1004 3
310 1257 1008 3
314 1263 1017 3
312 1264 1014 3
313 1267 1017 3
314 1273 1021 3
316 1280 1027 3
317 1283 1030 3
318 1289 1034 3
320 1296 1040 3
323 1301 1047 3
322 1305 1047 3
324 1312 1053 3
330 1320 1066 3
326 1319 1059 3
326 1321 1060 3
328 1328 1066 3
146 582 469 5
151 604 486 5
157 627 505 5
156 621 501 5
161 643 518 5
166 665 535 5
172 688 554 5
165 659 531 5
170 681 548 5
176 704 567 5
164 653 527 5
170 676 546 5
176 699 565 5
180 720 580 5
186 743 599 5
180 715 578 5
184 736 593 5
190 759 612 5
195 781 629 5
189 753 608 5
194 775 625 5
199 797 642 5
205 820 661 5
198 791 638 5
208 830 670 5
217 868 700 5
227 907 732 5
25 96 77 6
49 191 154 6
56 220 177 6
40 155 125 6
47 184 148 6
54 213 171 6
62 243 196 6
31 119 96 6
53 207 167 6
60 236 190 6
22 83 67 6
128 513 412 6
134 536 431 6
140 559 450 6
144 575 463 6
149 597 480 6
153 613 493 6
159 636 512 6
153 608 491 6
159 631 510 6
163 647 523 6
168 669 540 6
174 692 559 6
178 708 572 6
184 731 591 6
182 724 585 6
187 746 602 6
193 769 621 6
186 740 598 6
192 763 617 6
197 785 634 6
202 807 651 6
196 779 630 6
206 823 664 6
212 846 683 6
200 795 643 6
216 862 696 6
221 884 713 6
40 160 127 7
32 125 100 7
23 89 71 7
38 148 119 7
45 177 142 7
66 264 211 7
72 287 230 7
65 258 207 7
58 229 184 7
52 201 163 7
78 310 249 7
71 281 226 7
64 252 203 7
29 112 90 7
84 333 268 7
76 303 243 7
90 356 287 7
94 377 302 7
100 400 321 7
106 423 340 7
111 445 357 7
117 468 376 7
123 491 395 7
116 462 372 7
121 484 389 7
97 382 309 7
127 507 408 7
132 529 425 7
103 405 328 7
138 552 444 7
109 428 347 7
114 450 364 7
131 523 421 7
136 545 438 7
119 472 381 7
120 473 383 7
142 568 457 7
125 495 400 7
126 496 402 7
148 591 476 7
130 517 417 7
136 540 436 7
142 563 455 7
124 489 396 7
146 584 470 7
130 512 415 7
134 533 430 7
135 534 432 7
140 556 449 7
141 557 451 7
146 579 468 7
151 601 485 7
156 623 502 7
139 550 445 7
145 573 464 7
150 595 481 7
151 596 483 7
155 617 498 7
161 640 517 7
165 661 532 7
171 684 551 7
149 589 477 7
154 611 494 7
155 612 496 7
159 633 511 7
160 634 513 7
164 655 528 7
170 678 547 7
176 701 566 7
153 605 490 7
159 628 509 7
164 650 526 7
168 671 541 7
169 672 543 7
170 673 545 7
174 694 560 7
175 695 562 7
176 696 564 7
180 717 579 7
168 666 539 7
173 688 556 7
174 689 558 7
179 711 575 7
180 712 577 7
184 733 592 7
189 755 609 7
200 800 645 7
18 69 55 7
96 385 308 5
80 320 256 5
64 255 204 5
87 349 279 5
71 284 227 5
95 379 304 5
102 408 327 5
78 313 250 5
86 343 275 5
64 250 202 5
93 372 298 5
100 401 321 5
72 280 227 5
108 431 346 5
77 307 246 5
84 336 269 5
91 365 292 5
99 395 317 5
106 424 340 5
70 273 221 5
77 302 244 5
83 330 265 5
90 359 288 5
97 388 311 5
104 417 334 5
112 447 359 5
76 296 240 5
82 324 261 5
89 353 284 5
95 381 305 5
103 411 330 5
110 440 353 5
117 469 376 5
123 492 395 5
116 463 372 5
108 433 347 5
101 404 324 5
94 375 301 5
88 347 280 5
81 318 257 5
121 485 389 5
114 456 366 5
107 427 343 5
100 398 320 5
93 369 297 5
87 341 276 5
127 508 408 5
120 479 385 5
112 449 360 5
105 420 337 5
133 531 427 5
98 391 314 5
125 501 402 5
93 364 295 5
118 472 379 5
111 443 356 5
138 553 444 5
131 524 421 5
104 414 333 5
124 495 398 5
98 386 312 5
116 465 373 5
137 547 440 5
110 437 352 5
129 517 415 5
104 409 331 5
122 488 392 5
142 569 457 5
135 540 434 5
116 460 371 5
148 592 476 5
128 511 411 5
110 432 350 5
141 563 453 5
120 481 386 5
103 403 327 5
133 533 428 5
146 585 470 5
114 453 365 5
126 504 405 5
96 374 304 5
139 556 447 5
152 608 489 5
108 425 344 5
119 475 382 5
132 527 424 5
145 579 466 5
158 631 508 5
101 396 321 5
114 448 363 5
125 498 401 5
137 549 441 5
150 601 483 5
107 419 340 5
119 470 380 5
131 521 420 5
143 572 460 5
156 624 502 5
162 647 521 5
149 595 479 5
136 543 437 5
125 493 399 5
113 442 359 5
167 669 538 5
154 617 496 5
141 565 454 5
173 692 557 5
160 640 515 5
147 588 473 5
166 663 534 5
123 486 393 5
153 611 492 5
171 685 551 5
129 509 412 5
158 633 509 5
177 708 570 5
117 458 372 5
164 656 528 5
135 532 431 5
170 679 547 5
122 480 389 5
140 554 448 5
175 701 564 5
128 503 408 5
181 724 583 5
134 526 427 5
187 747 602 5
139 548 444 5
144 570 461 5
150 593 480 5
131 518 419 5
137 541 438 5
143 564 457 5
149 587 476 5
147 580 470 5
152 602 487 5
159 626 508 5
156 618 500 5
162 641 519 5
168 664 538 5
173 686 555 5
202 802 649 5
207 819 664 5
213 842 683 5
84 328 266 6
90 351 285 6
117 463 374 6
98 383 311 6
104 406 330 6
21 77 63 6
142 558 453 6
166 657 532 6
172 680 551 6
177 702 568 6
176 696 564 6
182 719 583 6
186 735 596 6
191 757 613 6
19 70 57 6
195 773 626 6
45 172 140 7
37 142 115 7
58 224 182 7
70 275 222 7
64 247 201 7
76 298 241 7
69 269 218 7
81 320 258 7
""".splitlines() if row]

HISTORIES = [tuple(map(int, row.split())) for row in """
67 213 2 265 3
40 126 3 158 3
33 102 2 126 3
33 103 3 129 3
32 101 3 128 3
32 102 4 131
78 250 1 312 4
78 251 2 316
79 252 3 315 2
72 229 1 285 3
71 227 1 283 4
71 228 4 287
84 269 1 335 4
84 270 2 339
85 271 3 338 2
65 206 1 256 3
64 204 1 254 4
64 205 4 258
78 248 1 308 3
77 246 1 306 4
77 247 4 310
90 288 1 358 4
90 289 2 362
91 290 3 361 2
98 311 3 383 3
97 309 3 381 4
97 310 4 385
96 307 1 382 3
95 305 1 380 4
95 306 2 384
96 307 3 383 2
71 225 3 279 3
70 223 3 278 3
70 224 4 281
103 328 3 404 4
103 329 4 408
102 326 1 405 3
101 324 1 403 4
101 325 2 407
102 326 3 406 2
101 323 2 401 3
88 282 3 352 3
88 283 4 355
76 242 3 301 3
75 240 3 300 3
75 241 4 303
109 347 3 427 4
109 348 4 431
108 345 1 428 3
107 344 2 430
108 345 3 429 2
107 342 2 424 3
81 258 2 321 3
80 257 1 323
81 258 2 322 2
81 259 3 323 3
81 260 4 326
49 155 2 193 4
49 155 2 194 3
49 156 3 195 4
49 157 4 199
86 276 1 346
87 277 2 345 2
36 113 2 141 4
36 112 1 138 4
36 113 2 142 3
36 114 3 143 4
36 115 4 147
55 174 2 217 3
92 294 2 366 3
91 293 1 368
92 294 2 367 2
92 295 3 368 3
92 296 4 371
98 313 2 389 3
98 314 3 390 4
98 315 4 394
97 312 1 391
98 313 2 390 2
42 132 2 164 4
42 131 1 161 4
42 132 2 165 3
42 133 3 166 4
42 134 4 170
109 350 3 436 3
109 351 4 439
66 211 3 263 4
66 212 4 267
116 371 3 460 3
115 369 3 459 3
115 370 4 462
24 73 2 90 3
23 72 3 92 3
23 73 4 95
72 230 3 286 4
72 231 4 290
133 426 1 528 3
132 424 1 526 4
132 425 4 530
132 423 2 524 3
132 424 3 527 3
136 433 4 532 3
136 434 5 535
54 171 3 212 4
54 172 4 216
83 265 2 330 3
114 364 2 451 3
113 363 1 453
114 364 2 452 2
113 362 2 450 3
112 361 1 452
113 362 2 451 2
113 363 3 452 3
113 364 4 455
89 285 3 355 3
89 286 4 358
119 382 1 474 4
119 383 4 478
95 303 2 376 3
64 206 2 261
65 207 3 260 2
131 419 2 518 3
131 420 3 521 3
130 418 3 520 3
130 419 4 523
100 320 2 397 4
100 320 2 398 3
100 321 3 399 4
100 322 4 403
137 439 1 544 3
136 437 1 542 4
136 438 4 546
136 437 3 543 3
35 110 3 137 4
35 111 4 141
106 339 2 420 4
106 339 2 421 3
106 340 3 422 4
106 341 4 426
142 456 1 566 3
148 475 1 589 3
147 474 1 591
147 472 2 585 3
112 358 2 444 3
76 243 3 302 4
76 244 4 306
75 242 2 306
76 243 3 305 2
117 375 2 465 4
117 375 2 466 3
117 376 3 467 4
117 377 4 471
41 129 1 160 4
41 130 2 164
42 131 3 163 2
40 127 3 159 4
40 128 4 163
82 262 3 326 3
82 263 4 329
123 394 2 489 3
123 395 3 490 4
123 396 4 494
122 393 1 491
123 394 2 490 2
129 413 2 512 3
129 413 2 513 2
135 433 1 537 3
134 431 1 535 4
134 432 4 539
93 298 3 371 3
93 299 4 374
141 452 1 560 3
140 450 1 558 4
140 451 2 562
141 452 3 561 2
146 469 3 582 3
152 488 1 605 3
151 486 1 603 4
151 487 2 607
152 488 3 606 2
104 333 2 414 3
158 507 1 628 3
157 505 1 626 4
157 506 2 630
158 507 3 629 2
110 353 3 439 3
110 354 4 442
57 181 2 226 3
121 388 2 481 4
121 388 2 482 3
121 389 3 483 4
121 390 4 487
127 407 2 504 4
127 407 2 505 3
127 408 3 506 4
127 409 4 510
138 443 2 550 3
138 444 3 551 4
138 445 4 555
137 442 1 552
138 443 2 551 2
144 462 2 573 3
144 463 3 574 4
144 464 4 578
143 461 1 575
144 462 2 574 2
155 499 3 620 3
155 500 4 623
162 520 1 644 3
161 518 1 642 4
161 519 2 646
162 520 3 645 2
167 537 1 666 3
166 535 1 664 4
166 536 2 668
167 537 3 667 2
115 368 3 456 3
115 369 4 459
114 366 3 455 3
114 367 4 458
125 401 2 498 3
131 421 3 522 4
131 422 4 526
142 457 1 567 4
142 458 4 571
148 476 1 590 4
148 477 4 594
154 494 2 612 3
154 494 2 613 2
159 512 1 635 4
159 513 4 639
165 531 1 658 4
165 532 2 662
166 533 3 661 2
170 548 1 680 4
170 549 2 684
171 550 3 683 2
177 569 1 705 3
176 567 1 703 4
176 568 2 707
177 569 3 706 2
27 84 2 105 4
27 83 1 102 4
27 84 2 106 3
27 85 3 107 4
27 86 4 111
33 104 3 130 4
33 105 4 134
32 103 2 134
33 104 3 133 2
44 139 2 174 3
49 157 1 198 4
49 158 2 202
66 212 1 266 4
66 213 2 270
72 231 1 289 4
72 232 2 293
89 286 1 357 4
89 287 2 361
100 322 1 402 4
100 323 2 406
106 342 2 429
117 378 2 474
130 417 3 516 4
130 418 4 520
129 414 2 514 3
146 470 3 583 4
146 471 4 587
163 525 3 652 3
163 526 4 655
169 544 3 675 3
169 545 4 678
181 582 1 721 3
180 580 1 719 4
180 581 2 723
181 582 3 722 2
187 601 1 744 3
186 599 1 742 4
186 600 4 746
47 148 3 184 3
46 147 4 186 3
46 148 5 189
45 144 3 183 3
45 145 4 185 3
45 146 5 188
44 143 2 185 3
44 144 3 188
45 145 4 187 2
53 162 5 194 3
53 163 6 197
40 125 3 155 3
44 135 5 163 3
44 136 6 166
60 190 3 236 3
59 189 4 238 3
59 190 5 241
58 186 3 235 3
58 187 4 237 3
58 188 5 240
66 204 5 246 3
66 205 6 249
75 237 4 292 3
75 238 5 295
71 228 1 287 3
78 244 5 297 3
78 245 6 300
58 179 5 216 3
58 180 6 219
32 100 3 124 4
32 101 4 128
37 112 5 134 3
37 113 6 137
70 219 5 267 3
70 220 6 270
81 256 4 315 3
84 263 5 320 3
84 264 6 323
44 140 1 177 3
44 141 4 179 3
44 142 5 182
43 136 1 170 4
43 136 1 171 3
43 138 3 176 3
43 139 4 179
57 182 1 229 3
57 183 4 231 3
57 184 5 234
64 198 5 239 3
64 199 6 242
71 224 1 275 4
71 225 2 279
71 226 3 281 3
70 224 1 281 3
76 238 5 290 3
76 239 6 293
87 275 4 338 3
84 268 3 333 3
83 267 4 335 3
83 268 5 338
82 264 1 332 3
90 282 5 343 3
90 283 6 346
25 77 3 96 3
24 75 1 96 3
23 73 1 95 3
23 74 2 98
24 75 3 97 2
24 76 4 98 3
24 77 5 101
23 75 3 101
24 76 4 100 2
30 89 5 105 3
30 90 6 108
37 117 1 148 3
36 115 1 146 4
36 116 2 150
37 117 3 149 2
37 118 4 150 3
37 119 5 153
36 117 3 153
37 118 4 152 2
36 115 3 147 3
50 160 4 202 3
50 161 5 205
49 157 3 199 3
48 156 2 201 3
48 157 3 204
63 201 3 252 3
63 202 4 254 3
63 203 5 257
69 215 5 261 3
69 216 6 264
77 246 2 307 3
76 244 2 305 4
76 245 3 309
77 246 4 308 2
75 241 1 303 3
82 257 5 313 3
82 258 6 316
92 292 4 360 3
92 293 5 363
91 290 4 359 3
91 291 5 362
94 297 5 364 3
94 298 6 367
95 304 3 378 3
94 303 2 380 3
94 304 3 383
95 305 4 382 2
101 318 5 388 3
101 319 6 391
84 267 4 330 3
82 263 2 328 4
82 264 3 332
83 265 4 331 2
87 274 5 335 3
87 275 6 338
71 224 3 276 3
69 220 3 275 3
69 221 4 277 3
69 222 5 280
75 234 5 284 3
75 235 6 287
56 178 1 222 4
56 178 3 223 3
56 179 4 224 4
56 180 5 228
55 176 3 222 3
55 177 4 225
54 175 2 224 3
54 176 3 227
63 194 5 233 3
63 195 6 236
103 328 4 405 3
104 331 5 408 3
104 332 6 411
43 137 4 172 4
43 138 5 176
42 134 1 169 4
42 135 2 173
43 136 3 172 2
42 134 3 170 3
50 152 5 181 3
50 153 6 184
89 283 3 350 3
87 279 1 349 3
87 280 4 351 3
87 281 5 354
94 295 5 359 3
94 296 6 362
80 251 5 306 3
80 252 6 309
109 347 4 428 3
110 350 5 431 3
110 351 6 434
30 95 4 121 3
30 96 5 124
36 108 5 128 3
36 109 6 131
62 198 4 248 3
62 199 5 251
61 195 3 245 3
60 192 2 242 3
59 191 1 244
60 192 2 243 2
60 193 3 244 3
60 194 4 247
59 192 2 246 3
59 193 3 249
80 256 3 320 3
80 257 4 322 3
80 258 5 325
79 254 3 319 3
79 255 4 322
79 255 4 321 3
79 256 5 324
48 153 3 193 3
48 154 4 196
47 152 2 195 3
47 153 3 198
47 150 2 190 3
46 149 1 192
47 150 2 191 2
47 151 3 192 3
47 152 4 195
46 149 1 192 3
70 220 3 270 3
68 217 4 271 3
68 218 5 274
67 215 4 270 3
67 216 5 273
66 212 3 267 3
65 211 2 269 3
65 212 3 272
86 275 3 343 3
86 276 4 345 3
86 277 5 348
85 273 3 342 3
85 274 4 345
85 274 4 344 3
85 275 5 347
35 111 1 140 4
35 112 2 144
36 113 3 143 2
35 111 3 141 3
34 107 1 135 3
34 109 3 140 3
34 110 4 143
54 172 1 215 4
54 173 2 219
55 174 3 218 2
55 175 4 219 3
55 176 5 222
54 172 3 216 3
53 171 2 218 3
53 172 3 221
53 170 3 215 3
53 171 4 218
52 169 2 217 3
52 170 3 220
73 234 4 293 3
73 235 5 296
72 231 3 290 3
72 232 4 292 3
72 233 5 295
96 303 4 371 3
91 291 2 362 3
91 292 3 365 3
91 293 4 367 3
91 294 5 370
90 290 3 364 3
90 291 4 367
90 291 4 366 3
90 292 5 369
101 320 4 393 3
97 311 3 388 3
97 312 4 390 3
97 313 5 393
96 309 3 387 3
96 310 4 390
96 310 4 389 3
96 311 5 392
104 327 5 398 3
104 328 6 401
79 253 4 316 3
79 254 5 319
78 250 3 313 3
78 251 4 315 3
78 252 5 318
77 248 3 312 3
77 249 4 315
76 247 2 314 3
76 248 3 317
60 192 4 241 3
60 193 5 244
58 189 1 243
59 190 2 242 2
59 190 4 240 3
59 191 5 243
107 339 4 416 3
104 332 3 411 3
103 330 1 411 3
103 329 2 408 3
103 331 4 413 3
103 332 5 416
102 328 3 410 3
102 329 4 413
102 329 4 412 3
102 330 5 415
110 346 5 421 3
110 347 6 424
41 130 1 163 4
41 131 2 167
42 132 3 166 2
41 130 1 164 3
40 129 2 166 3
40 130 3 169
40 127 2 161 3
40 128 3 162 4
40 129 4 166
40 128 3 163 3
39 126 1 163 3
85 272 4 339 3
85 273 5 342
84 270 4 338 3
84 271 5 341
83 268 4 337 3
83 269 5 340
110 351 3 434 3
113 358 4 439 3
108 347 1 433 3
108 346 2 430 3
108 348 4 435 3
108 349 5 438
107 345 3 432 3
107 346 4 435
107 346 4 434 3
107 347 5 437
65 208 3 261 3
64 207 2 263 3
64 208 3 266
64 205 2 258 3
63 204 1 260
64 205 2 259 2
64 206 3 260 3
64 207 4 263
63 205 2 262 3
63 206 3 265
89 286 1 358 3
90 289 4 361 3
90 290 5 364
89 287 4 360 3
89 288 5 363
116 371 4 459 3
114 367 2 457 4
114 368 3 461
115 369 4 460 2
119 378 5 464 3
119 379 6 467
23 71 3 88 4
23 72 4 92
22 69 3 89 3
29 85 5 99 3
29 86 6 102
48 152 4 190 3
48 153 5 193
47 150 4 189 3
47 151 5 192
45 146 2 187 4
45 147 3 191
71 227 1 284 3
70 226 2 286 3
70 227 3 289
69 223 1 283
70 224 2 282 2
70 225 3 283 3
70 226 4 286
69 224 2 285 3
69 225 3 288
96 308 4 384 3
96 309 5 387
95 306 4 383 3
95 307 5 386
94 301 1 374 4
94 302 2 378
94 301 1 375 3
94 304 4 382 3
94 305 5 385
102 327 4 407 3
102 328 5 410
101 325 4 406 3
101 326 5 409
107 338 5 413 3
107 339 6 416
77 247 4 309 3
77 248 5 312
76 244 3 306 3
75 243 2 308 3
75 244 3 311
53 169 4 212 3
53 170 5 215
52 166 3 209 3
51 165 2 211 3
51 166 3 214
51 163 2 206 3
50 162 1 208 3
107 344 4 429 3
107 345 5 432
113 357 5 436 3
113 358 6 439
83 266 4 332 3
83 267 5 335
82 263 1 329 3
81 262 2 331 3
81 263 3 334
81 260 2 326 3
80 259 1 328
81 260 2 327 2
81 261 3 328 3
81 262 4 331
80 260 2 330 3
80 261 3 333
117 371 4 455 3
112 360 3 449 3
112 361 4 451 3
112 362 5 454
111 356 1 442 4
111 357 2 446
111 356 1 443 3
111 357 2 444 4
111 358 3 448
111 359 4 451
111 358 3 448 3
111 359 4 450 3
111 360 5 453
28 88 1 112 3
27 86 1 110 4
27 87 2 114
27 88 3 117
27 86 3 111 3
26 84 1 111 3
59 188 4 235 3
59 189 5 238
57 184 2 233 4
57 185 3 237
56 181 1 231 3
88 283 4 354 3
88 284 5 357
86 278 1 351
87 279 2 350 2
86 279 2 353 3
86 280 3 356
122 388 4 477 3
118 380 4 474 3
118 381 5 477
117 377 3 471 3
117 378 4 473 3
117 379 5 476
125 395 5 482 3
125 396 6 485
128 407 4 500 3
125 400 3 495 3
124 399 4 497 3
124 400 5 500
123 396 1 494 3
123 397 4 496 3
123 398 5 499
131 414 5 505 3
131 415 6 508
94 302 4 376 4
94 303 5 380
93 299 1 373 4
93 300 2 377
94 301 3 376 2
93 299 1 374 3
62 201 2 256 3
62 202 3 259
130 417 3 517 3
135 429 5 526 3
135 430 6 529
99 318 3 397 3
99 319 4 400
99 319 4 399 3
99 320 5 402
98 316 3 396 3
98 317 4 399
97 315 2 398 3
97 316 3 401
136 436 3 540 3
135 435 2 542 3
140 446 5 548 3
140 447 6 551
33 105 1 133 4
33 106 2 137
34 107 3 136 2
34 108 4 137 3
34 109 5 140
33 105 3 134 3
70 222 2 274 4
70 223 3 278
70 224 4 280 3
70 225 5 283
68 220 2 279 3
68 221 3 282
68 218 2 273 4
68 219 3 277
68 218 2 274 3
67 217 1 276 3
105 337 1 419 4
105 338 2 423
106 339 3 422 2
105 337 3 420 3
105 338 4 422 3
105 339 5 425
104 335 3 419 3
104 336 4 422
141 454 2 565 3
146 465 5 571 3
146 466 6 574
150 480 5 592 3
150 481 6 595
110 354 1 442 3
110 354 1 441 4
110 355 2 445
111 356 3 444 2
110 355 4 444 3
110 356 5 447
74 239 2 302 3
74 240 3 305
74 237 2 297 3
73 237 2 301 3
73 238 3 304
116 373 1 464 4
116 374 2 468
117 375 3 467 2
116 372 2 462 3
116 373 3 465 3
116 374 4 467 3
116 375 5 470
115 371 3 464 3
115 372 4 467
115 372 4 466 3
115 373 5 469
39 125 2 160 3
39 126 3 163
40 127 4 162 2
39 124 3 157 3
39 125 4 160
38 122 1 157 3
38 121 1 154 3
37 119 1 152 4
37 120 2 156
38 121 3 155 2
38 122 4 156 3
38 123 5 159
38 123 1 158 4
38 124 6 162
81 260 4 325 3
81 261 5 328
79 256 2 323 4
79 257 3 327
122 392 1 488 3
121 390 1 486 4
121 391 2 490
122 392 3 489 2
122 393 4 490 3
122 394 5 493
121 390 3 487 3
121 391 4 489 3
121 392 5 492
128 412 1 514
128 411 1 511 3
128 412 4 512 4
128 413 5 516
127 410 2 513
128 411 3 512 2
134 425 5 520 3
134 426 6 523
88 281 4 349 3
88 282 5 352
87 279 4 348 3
87 280 5 351
85 276 1 350
86 277 2 349 2
84 273 2 346 3
84 274 3 349
133 428 1 533 3
133 427 2 530 3
133 429 4 535 3
133 430 5 538
140 444 5 543 3
140 445 6 546
46 146 4 183 3
46 147 5 186
44 142 2 181 4
44 143 3 185
43 139 1 179 3
91 295 1 373
92 296 2 372 2
92 296 4 370 3
92 297 5 373
90 292 2 368 4
90 293 3 372
140 449 3 556 3
139 448 4 558 3
139 449 5 561
138 445 1 555 3
138 446 4 557 3
138 447 5 560
146 463 5 566 3
146 464 6 569
146 468 3 579 3
145 467 2 581 3
150 478 5 587 3
150 479 6 590
99 317 4 394 3
99 318 5 397
98 315 4 393 3
98 316 5 396
96 312 1 395
97 313 2 394 2
97 313 4 392 3
97 314 5 395
150 484 2 603 3
150 485 3 606
151 486 4 605 2
150 482 2 598 3
149 482 2 602 3
149 483 3 605
150 484 4 604 2
157 499 5 611 3
157 500 6 614
50 161 2 204 4
50 162 3 208
104 334 4 416 3
104 335 5 419
102 331 1 418
103 332 2 417 2
103 332 4 415 3
103 333 5 418
101 327 1 412
102 328 2 411 2
101 328 2 414 3
101 329 3 417
157 504 3 624 3
156 503 2 626 3
156 504 3 629
157 505 4 628 2
156 502 3 622 4
156 503 4 626
156 502 3 623 3
155 501 2 625 3
155 502 3 628
156 503 4 627 2
154 499 2 624 3
154 500 3 627
155 501 4 626 2
163 518 5 634 3
163 519 6 637
109 351 4 438 3
109 352 5 441
107 348 1 440
108 349 2 439 2
108 349 4 437 3
108 350 5 440
56 180 2 227 4
56 181 3 231
56 179 3 225 3
55 177 4 224 3
55 178 5 227
55 178 1 226 4
55 179 6 230
115 370 4 461 3
115 371 5 464
114 367 1 458 3
120 386 1 480 4
120 387 2 484
121 388 3 483 2
120 386 3 481 3
120 387 4 483 3
120 388 5 486
119 384 3 480 3
119 385 4 483
62 199 2 250 4
62 200 3 254
61 197 2 250 3
61 198 3 253
61 196 3 247 3
61 197 4 250
126 405 1 503 4
126 406 2 507
127 407 3 506 2
126 405 3 504 3
126 406 4 506 3
126 407 5 509
125 403 3 503 3
125 404 4 506
125 404 4 505 3
125 405 5 508
132 425 1 528 4
132 426 5 532
131 422 1 525 4
131 423 2 529
132 424 3 528 2
131 422 3 526 3
131 423 4 528 3
131 424 5 531
139 440 5 537 3
139 441 6 540
69 220 4 274 3
69 221 5 277
67 216 2 272 4
67 217 3 276
137 440 2 546 3
137 441 3 549 3
137 442 4 551 3
137 443 5 554
144 457 5 559 3
144 458 6 562
143 460 1 572 3
142 459 2 574
143 460 3 573 2
143 461 4 574 3
143 462 5 577
142 458 3 571 3
142 459 4 573 3
142 460 5 576
150 476 5 582 3
150 477 6 585
76 241 4 298 3
76 242 5 301
75 239 4 297 3
75 240 5 300
74 237 4 296 3
74 238 5 299
73 235 2 295 4
73 236 3 299
74 237 4 298 2
72 233 2 294 4
72 234 3 298
71 230 1 292 3
149 480 2 596 4
149 481 3 600
150 482 4 599 2
148 477 1 594 3
155 493 5 604 3
155 494 6 607
156 500 3 618 3
154 497 2 619 3
154 498 3 622
155 499 4 621 2
160 510 5 626 3
160 511 6 629
81 258 4 320 3
81 259 5 323
80 256 4 319 3
80 257 5 322
78 252 2 317 4
78 253 3 321
161 517 3 640 3
160 516 2 642 3
160 517 3 645
161 518 4 644 2
159 514 2 641 3
159 515 3 644
160 516 4 643 2
159 512 2 636 3
167 531 5 650 3
167 532 6 653
165 533 2 664 3
165 534 3 667
166 535 4 666 2
172 548 5 672 3
172 549 6 675
87 277 4 343 3
87 278 5 346
86 275 4 342 3
86 276 5 345
85 273 4 341 3
85 274 5 344
84 271 2 340 4
84 272 3 344
85 273 4 343 2
83 269 2 339 4
83 270 3 343
92 294 4 365 3
92 295 5 368
91 292 4 364 3
91 293 5 367
89 288 2 362 4
89 289 3 366
88 285 1 360 3
97 311 4 387 3
97 312 5 390
96 309 4 386 3
96 310 5 389
95 307 2 385 4
95 308 3 389
96 309 4 388 2
94 305 2 384 4
94 306 3 388
103 330 4 410 3
103 331 5 413
102 328 4 409 3
102 329 5 412
100 324 2 408 3
100 325 3 411
109 349 4 433 3
109 350 5 436
108 347 4 432 3
108 348 5 435
106 343 2 431 3
106 344 3 434
106 341 2 426 3
105 341 2 430 3
105 342 3 433
112 363 1 457
113 364 2 456 2
113 364 4 454 3
113 365 5 457
111 361 1 456
112 362 2 455 2
119 383 4 477 3
119 384 5 480
117 380 1 479
118 381 2 478 2
118 381 4 476 3
118 382 5 479
125 402 4 500 3
125 403 5 503
124 400 4 499 3
124 401 5 502
122 395 1 496
123 396 2 495 2
122 396 2 498 3
122 397 3 501
130 419 4 522 3
130 420 5 525
129 416 3 519 3
129 417 4 522
136 438 2 544 4
136 439 3 548
137 440 4 547 2
135 436 2 545
136 437 3 544 2
135 436 4 544 3
135 437 5 547
141 455 2 568
142 456 3 567 2
141 455 4 567 3
141 456 5 570
140 452 3 564 3
140 453 4 567
140 453 4 566 3
140 454 5 569
147 473 1 588 3
146 471 1 586 4
146 472 2 590
147 473 3 589 2
147 474 4 590 3
147 475 5 593
153 487 5 597 3
153 488 6 600
156 499 4 615 3
153 493 1 614
153 492 3 611 3
153 493 4 612 4
153 494 5 616
159 506 5 620 3
159 507 6 623
162 518 4 638 3
158 509 1 633 3
158 510 4 635 3
158 511 5 638
165 525 5 643 3
165 526 6 646
168 537 4 661 3
165 530 3 656 3
164 529 2 658 3
164 530 3 661
165 531 4 660 2
164 528 3 655 3
164 529 4 658
163 527 4 657 3
163 528 5 660
162 524 1 654 3
171 544 5 666 3
171 545 6 669
173 554 4 683 3
170 547 3 678 3
169 546 2 680 3
169 547 3 683
170 548 4 682 2
176 561 5 688 3
176 562 6 691
175 565 2 703 3
175 566 3 706
176 567 4 705 2
175 563 2 698 3
174 563 2 702 3
174 564 3 705
175 565 4 704 2
182 580 5 711 3
182 581 6 714
22 67 3 83 3
27 79 5 92 3
27 80 6 95
27 83 2 103 3
26 81 2 101 4
26 82 3 105
26 82 1 104 4
26 83 4 108
26 82 3 105 3
31 99 1 128 3
31 98 1 125 3
30 96 1 123 4
30 97 2 127
31 98 3 126 2
31 99 4 127 3
31 100 5 130
31 100 1 129 4
31 101 6 133
39 123 4 154 3
39 124 5 157
36 116 1 150 3
43 137 3 173 3
42 136 5 175 3
42 137 6 178
49 156 3 196 3
48 154 4 195 3
48 155 5 198
48 155 1 197 4
48 156 6 201
54 173 4 218 3
54 174 5 221
54 174 1 220 4
54 175 6 224
63 199 4 246 3
63 200 5 249
62 197 4 245 3
62 198 5 248
61 195 4 244 3
61 196 5 247
59 191 2 242 4
59 192 3 246
58 188 1 240 3
69 218 4 269 3
69 219 5 272
66 211 3 264 3
65 209 4 263 3
65 210 5 266
65 210 1 265 4
65 211 6 269
72 230 3 287 3
71 228 4 286 3
71 229 5 289
71 229 1 288 4
71 230 6 292
80 254 4 314 3
80 255 5 317
79 252 4 313 3
79 253 5 316
76 246 5 311 3
76 247 6 314
86 273 4 337 3
86 274 5 340
85 271 4 336 3
85 272 5 339
82 265 2 334 3
82 266 3 337
90 288 4 358 3
90 289 5 361
88 284 2 356 4
88 285 3 360
94 302 3 377 3
93 301 2 379 3
93 302 3 382
92 298 1 376 3
102 326 4 404 3
102 327 5 407
101 324 4 403 3
101 325 5 406
99 320 2 401 4
99 321 3 405
98 318 2 401 3
98 319 3 404
108 345 4 427 3
108 346 5 430
107 343 4 426 3
107 344 5 429
105 339 2 424 4
105 340 3 428
104 337 2 424 3
104 338 3 427
113 362 4 449 3
113 363 5 452
112 360 4 448 3
112 361 5 451
110 356 2 446 4
110 357 3 450
109 354 2 446 3
109 355 3 449
118 379 4 471 3
118 380 5 474
116 376 1 473
117 377 2 472 2
117 377 4 470 3
117 378 5 473
115 373 2 468 4
115 374 3 472
124 398 4 494 3
124 399 5 497
123 396 4 493 3
123 397 5 496
121 393 1 495
122 394 2 494 2
129 415 4 516 3
129 416 5 519
128 412 3 513 3
127 411 2 515 3
127 412 3 518
127 409 2 510 3
126 408 1 512
127 409 2 511 2
127 410 3 512 3
127 411 4 515
126 409 2 514 3
126 410 3 517
135 434 4 539 3
135 435 5 542
134 432 4 538 3
134 433 5 541
132 427 1 535
133 428 2 534 2
132 428 2 537 3
132 429 3 540
140 451 4 561 3
140 452 5 564
139 449 4 560 3
139 450 5 563
145 468 2 584
146 469 3 583 2
145 468 4 583 3
145 469 5 586
144 465 3 580 3
144 466 4 583
144 466 4 582 3
144 467 5 585
152 489 4 607 3
152 490 5 610
151 487 4 606 3
151 488 5 609
150 485 4 605 3
150 486 5 608
157 506 4 629 3
157 507 5 632
156 504 4 628 3
156 505 5 631
162 522 3 649 3
162 523 4 651 3
162 524 5 654
161 520 3 648 3
161 521 4 651
161 521 4 650 3
161 522 5 653
168 541 1 672 3
168 542 4 674 3
168 543 5 677
167 539 3 671 3
167 540 4 674
167 540 4 673 3
167 541 5 676
176 564 3 696 3
174 561 2 697 3
174 562 3 700
175 563 4 699 2
173 556 1 689 3
173 559 4 696 3
173 560 5 699
172 556 1 693 3
181 576 5 705 3
181 577 6 708
179 578 2 719 3
179 579 3 722
180 580 4 721 2
179 576 2 714 3
178 576 2 718 3
178 577 3 721
179 578 4 720 2
186 593 5 727 3
186 594 6 730
186 599 2 743 3
185 597 2 742 3
185 598 3 745
186 599 4 744 2
185 595 2 737 3
184 595 2 741 3
184 596 3 744
185 597 4 743 2
191 610 5 749 3
191 611 6 752
47 147 5 181 3
49 152 6 185 3
49 153 7 188
40 124 5 152 3
38 119 4 148 3
42 129 6 156 3
42 130 7 159
53 166 5 204 3
51 161 4 200 3
55 171 6 208 3
55 172 7 211
64 202 5 249 3
66 207 6 253 3
66 208 7 256
83 263 5 324 3
83 264 6 327
82 261 5 323 3
82 262 6 326
84 266 6 327 3
84 267 7 330
49 155 4 193 3
68 216 4 268 3
68 217 5 271
67 214 4 267 3
67 215 5 270
65 210 2 266 3
66 213 5 269 3
66 214 6 272
89 282 5 347 3
89 283 6 350
88 280 5 346 3
88 281 6 349
90 285 6 350 3
90 286 7 353
36 113 4 141 3
41 125 6 150 3
41 126 7 153
56 176 4 217 3
55 174 4 216 3
55 175 5 219
74 235 4 291 3
74 236 5 294
73 233 4 290 3
73 234 5 293
71 229 2 289 3
94 299 5 369 3
94 300 6 372
93 297 5 368 3
93 298 6 371
96 304 6 373 3
96 305 7 376
82 259 5 318 3
82 260 6 321
62 195 4 240 3
61 193 4 239 3
61 194 5 242
65 202 5 245 3
65 203 6 248
41 131 5 166 3
41 132 6 169
88 278 5 341 3
88 279 6 344
111 354 5 437 3
111 355 6 440
111 355 6 439 3
111 356 7 442
93 295 5 363 3
93 296 6 366
95 300 6 367 3
95 301 7 370
49 153 4 188 3
48 151 4 187 3
48 152 5 190
52 160 5 193 3
52 161 6 196
72 229 4 284 3
70 226 5 285 3
70 227 6 288
97 309 4 382 3
100 316 5 387 3
100 317 6 390
96 307 4 381 3
96 308 5 384
102 321 6 391 3
102 322 7 394
76 245 5 308 3
76 246 6 311
83 265 4 329 3
83 266 5 332
82 264 5 331 3
82 265 6 334
115 367 5 453 3
115 368 6 456
114 365 5 452 3
114 366 6 455
117 372 6 457 3
117 373 7 460
31 95 5 116 3
33 100 6 120 3
33 101 7 123
58 186 5 234 3
58 187 6 237
55 180 1 233
56 181 2 232 2
56 182 3 233 3
56 183 4 236
90 286 4 353 3
89 284 4 352 3
89 285 5 355
93 293 5 358 3
93 294 6 361
87 281 5 353 3
87 282 6 356
94 301 4 374 3
92 297 2 373 3
92 297 2 372 4
92 298 3 376
93 299 4 375 2
93 300 5 376 3
93 301 6 379
64 203 3 252 3
64 205 5 257 3
64 206 6 260
100 320 4 397 3
99 318 4 396 3
99 319 5 399
31 102 1 136
32 103 2 135 2
69 222 5 279 3
69 223 6 282
106 339 4 420 3
105 337 4 419 3
105 338 5 422
103 333 2 418 3
103 333 2 417 4
103 334 3 421
104 335 4 420 2
104 336 5 421 3
104 337 6 424
111 356 4 442 3
110 354 4 441 3
110 355 5 444
109 352 2 440 4
109 353 3 444
110 354 4 443 2
109 352 2 441 3
74 238 2 299 3
74 238 2 298 4
74 239 3 302
75 240 4 301 2
75 241 5 302 3
75 242 6 305
117 375 4 465 3
122 387 6 474 3
122 388 7 477
37 121 1 159
80 258 5 324 3
80 259 6 327
125 399 5 492 3
123 394 4 488 3
127 404 6 496 3
127 405 7 499
86 277 5 347 3
86 278 6 350
45 144 5 182 3
45 145 6 185
91 294 5 369 3
91 295 6 372
100 318 4 392 3
100 319 5 395
99 316 4 391 3
99 317 5 394
103 325 5 397 3
103 326 6 400
51 163 5 205 3
51 164 6 208
49 159 3 204 3
49 160 4 207
106 337 4 415 3
106 338 5 418
105 335 4 414 3
105 336 5 417
108 342 5 419 3
108 343 6 422
104 333 4 413 3
104 334 5 416
110 352 4 436 3
110 353 5 439
115 364 6 445 3
115 365 7 448
57 182 5 228 3
57 183 6 231
115 369 4 458 3
115 370 5 461
113 365 2 457 3
113 365 2 456 4
113 366 3 460
114 367 4 459 2
114 368 5 460 3
114 369 6 463
121 388 4 481 3
120 386 4 480 3
120 387 5 483
63 201 5 251 3
63 202 6 254
62 199 5 250 3
62 200 6 253
60 195 3 249 3
60 196 4 252
127 405 2 498 4
127 406 3 502
127 407 4 504 3
126 405 4 503 3
126 406 5 506
124 401 2 501 4
124 402 3 505
125 403 4 504 2
124 401 2 502 3
68 218 5 273 3
68 219 6 276
66 214 1 271 4
66 215 2 275
67 216 3 274 2
67 216 5 272 3
67 217 6 275
73 235 5 295 3
73 236 6 298
79 254 5 318 3
79 255 6 321
77 250 3 317 3
77 251 4 320
84 271 5 340 3
84 272 6 343
95 307 5 385 3
95 308 6 388
101 326 5 408 3
101 327 6 411
107 345 5 431 3
107 346 6 434
112 362 5 453 3
112 363 6 456
121 386 4 476 3
121 387 5 479
120 384 4 475 3
120 385 5 478
124 393 5 481 3
124 394 6 484
119 382 4 474 3
119 383 5 477
127 405 4 499 3
126 403 4 498 3
126 404 5 501
129 410 5 503 3
129 411 6 506
125 401 4 497 3
125 402 5 500
131 420 4 520 3
128 414 2 518 3
128 415 3 521
129 416 4 520 2
129 417 5 521 3
129 418 6 524
136 437 4 542 3
134 433 2 540 4
134 434 3 544
135 435 4 543 2
134 433 2 541 3
142 456 4 565 3
141 454 4 564 3
141 455 5 567
148 470 6 575 3
148 471 7 578
26 81 3 102 3
33 98 6 115 3
33 99 7 118
30 98 1 130
30 96 1 124 3
30 97 2 127 3
38 121 5 153 3
38 122 6 156
44 140 5 176 3
44 141 6 179
50 159 5 199 3
50 160 6 202
49 157 5 198 3
49 158 6 201
55 176 5 221 3
55 177 6 224
60 193 5 243 3
60 194 6 246
66 212 5 266 3
66 213 6 269
64 208 3 265 3
64 209 4 268
72 231 5 289 3
72 232 6 292
70 227 1 287 4
70 228 2 291
71 229 3 290 2
78 250 5 312 3
78 251 6 315
84 269 5 335 3
84 270 6 338
83 267 5 334 3
83 268 6 337
81 263 3 333 3
81 264 4 336
89 286 5 357 3
89 287 6 360
87 282 1 355 4
87 283 2 359
88 284 3 358 2
95 305 5 380 3
95 306 6 383
94 303 5 379 3
94 304 6 382
100 322 5 402 3
100 323 6 405
106 341 5 425 3
106 342 6 428
105 339 5 424 3
105 340 6 427
111 358 5 447 3
111 359 6 450
116 375 5 469 3
116 376 6 472
122 394 5 492 3
122 395 6 495
128 413 5 515 3
128 414 6 518
134 430 3 533 3
132 426 1 532 3
133 430 5 537 3
133 431 6 540
142 454 4 560 3
145 461 5 565 3
145 462 6 568
139 447 3 555 3
139 448 4 558
145 466 3 578 3
145 467 4 581
151 485 3 601 3
159 509 4 628 3
161 514 5 632 3
161 515 6 635
158 507 4 627 3
158 508 5 630
163 519 6 636 3
163 520 7 639
166 531 5 654 3
164 526 4 650 3
167 534 6 657 3
167 535 7 660
170 545 4 673 3
172 550 5 677 3
169 543 4 672 3
169 544 5 675
173 553 6 680 3
173 554 7 683
52 162 5 198 3
45 148 1 194
46 149 2 193 2
46 150 3 194 3
46 151 4 197
56 171 6 204 3
56 172 7 207
70 221 5 272 3
69 219 5 271 3
69 220 6 274
72 226 6 276 3
72 227 7 279
58 181 5 221 3
52 168 4 214 3
52 169 5 217
51 166 2 214 3
62 190 6 227 3
62 191 7 230
76 240 5 295 3
76 241 6 298
75 238 5 294 3
75 239 6 297
78 245 6 299 3
78 246 7 302
81 257 5 317 3
81 258 6 320
84 264 6 322 3
84 265 7 325
64 200 5 244 3
64 201 6 247
57 185 2 237 3
56 184 1 239
57 185 2 238 2
57 186 3 239 3
57 187 4 242
68 209 6 250 3
68 210 7 253
38 123 2 159 3
39 126 5 162 3
39 127 6 165
39 127 1 164 4
39 128 7 168
38 125 1 165
38 124 1 162 3
37 119 2 153 3
37 120 3 156 3
37 121 1 159 3
87 276 5 340 3
87 277 6 343
86 274 5 339 3
86 275 6 342
88 279 6 343 3
88 280 7 346
66 210 4 261 3
63 204 4 259 3
63 205 5 262
62 202 2 259 3
74 228 6 273 3
74 229 7 276
51 158 5 192 3
51 159 6 195
44 142 1 182 3
55 167 6 198 3
55 168 7 201
75 236 5 289 3
75 237 6 292
69 223 2 281 4
69 224 3 285
70 225 4 284 2
69 223 2 282 3
68 221 2 282 3
68 222 3 284 3
68 223 4 287
79 245 6 295 3
79 246 7 298
78 248 4 307 3
77 246 4 306 3
77 247 5 309
75 242 2 304 4
75 243 3 308
76 244 4 307 2
75 242 2 305 3
74 241 3 307 3
74 242 4 310
74 240 4 304 3
74 241 5 307
73 238 2 304 3
73 239 3 306 3
73 240 4 309
86 266 6 319 3
86 267 7 322
54 170 4 210 3
57 177 5 215 3
57 178 6 218
51 164 2 208 3
51 164 2 207 4
51 165 3 211
52 166 4 210 2
52 167 5 211 3
52 168 6 214
49 161 1 210
50 162 2 209 2
50 163 3 210 3
50 164 4 213
50 162 4 207 3
50 163 5 210
49 160 2 207 3
49 158 1 200 4
49 159 4 204
49 158 3 201 3
48 157 2 204 3
49 161 6 209 3
49 162 7 212
62 188 6 222 3
62 189 7 225
86 272 5 334 3
86 273 6 337
80 259 2 327 3
80 259 2 326 4
80 260 3 330
81 261 4 329 2
81 262 5 330 3
81 263 6 333
90 281 6 340 3
90 282 7 343
60 189 4 233 3
63 196 5 238 3
63 197 6 241
55 178 1 227 3
56 181 4 230 3
56 182 5 233
55 179 2 230 3
54 176 2 227 3
54 177 3 229 3
54 178 4 232
55 180 6 232 3
55 181 7 235
54 174 2 221 3
54 176 4 226 3
54 177 5 229
92 291 5 357 3
92 292 6 360
88 282 4 351 3
88 283 5 354
86 278 2 349 4
86 279 3 353
87 280 4 352 2
86 278 2 350 3
85 277 3 352 3
85 278 4 355
96 300 6 363 3
96 301 7 366
97 308 5 379 3
101 317 6 385 3
101 318 7 388
62 200 2 253 3
62 200 2 252 4
62 201 3 256
63 202 4 255 2
63 203 5 256 3
63 204 6 259
61 198 2 253 3
60 197 1 255
61 198 2 254 2
61 199 3 255 3
61 200 4 258
61 198 4 252 3
61 199 5 255
60 196 2 252 3
60 194 1 245 4
60 195 4 249
60 194 3 246 3
59 193 2 249 3
59 194 3 251 3
59 195 4 254
60 197 6 254 3
60 198 7 257
102 325 5 401 3
102 326 6 404
106 334 6 407 3
106 335 7 410
31 100 1 130 3
31 101 2 133 3
42 125 6 146 3
42 126 7 149
68 219 2 275 4
68 220 3 279
69 221 4 278 2
68 219 2 276 3
67 217 2 274 4
67 218 3 278
67 218 1 277 4
67 219 4 281
66 216 1 278
67 217 4 275 3
66 214 1 272 3
66 215 2 275 3
65 212 2 272 3
65 213 3 274 3
65 214 4 277
66 216 6 277 3
66 217 7 280
108 344 5 424 3
108 345 6 427
112 353 6 430 3
112 354 7 433
114 363 5 447 3
113 361 5 446 3
113 362 6 449
115 366 6 450 3
115 367 7 453
73 236 2 297 4
73 237 3 301
73 236 4 298 3
72 233 1 295 3
72 234 2 298 3
72 235 3 300 3
72 236 4 303
71 232 2 297 3
71 233 3 300
70 229 2 294
71 230 3 293 2
71 231 4 294 3
71 232 5 297
70 229 2 294 3
70 230 3 296 3
70 231 4 299
71 233 6 299 3
71 234 7 302
39 125 5 159 3
39 126 6 162
36 117 1 153 3
35 115 2 152 3
35 116 3 155
36 118 5 155 3
36 119 6 158
49 146 6 170 3
49 147 7 173
88 275 6 333 3
88 276 7 336
84 272 2 342 4
84 273 3 346
94 294 6 356 3
94 295 7 359
43 139 5 178 3
43 140 6 181
43 140 1 180 4
43 141 7 184
42 138 1 181
42 137 1 178 3
54 163 6 192 3
54 164 7 195
89 288 1 363 3
89 290 3 368 3
89 291 4 371
100 313 6 379 3
100 314 7 382
102 323 5 396 3
102 324 6 399
95 308 2 387 4
95 309 3 391
95 309 1 390 4
95 310 4 394
95 308 2 388 3
106 332 6 402 3
106 333 7 405
48 155 1 198 3
47 153 2 198 3
46 152 1 200
47 153 2 199 2
47 154 3 200 3
47 155 4 203
48 157 6 203 3
48 158 7 206
60 182 6 215 3
60 183 7 218
107 340 5 418 3
107 341 6 421
101 327 2 411 3
101 327 2 410 4
101 328 3 414
102 329 4 413 2
102 330 5 414 3
102 331 6 417
111 349 6 424 3
111 350 7 427
56 180 5 227 3
56 181 6 230
53 172 4 220 3
53 173 5 223
53 173 1 222 4
53 174 6 226
53 173 5 223 3
52 170 2 220 3
53 174 6 225 3
53 175 7 228
118 376 5 463 3
118 377 6 466
114 367 4 457 3
114 368 5 460
122 385 6 469 3
122 386 7 472
123 393 5 485 3
123 394 6 488
127 402 6 491 3
127 403 7 494
59 191 1 243 3
58 189 2 243 3
57 188 1 245
58 190 3 245 3
58 191 4 248
59 193 6 248 3
59 194 7 251
71 218 6 260 3
71 219 7 263
129 412 5 508 3
129 413 6 511
131 417 6 512 3
131 418 7 515
65 211 5 268 3
65 212 6 271
65 212 6 270 4
65 213 7 274
64 209 1 268 3
64 210 6 271
63 206 2 265 3
64 210 6 270 3
64 211 7 273
70 227 1 288 3
71 230 4 291 3
71 231 5 294
70 228 2 291 3
69 225 2 288 3
68 224 1 290
69 226 3 290 3
69 227 4 293
70 229 6 293 3
70 230 7 296
77 249 4 314 3
77 250 5 317
75 245 3 313 3
75 246 4 316
76 247 5 315 2
76 248 6 316 3
76 249 7 319
75 244 4 310 3
75 245 5 313
74 242 2 310 3
73 241 1 312
74 243 3 312 3
74 244 4 315
75 246 6 315 3
75 247 7 318
82 266 2 337 3
81 265 1 339
82 266 2 338 2
82 267 3 339 3
82 268 4 342
93 290 6 350 3
93 291 7 353
90 290 5 363 3
90 291 6 366
87 284 1 362
88 285 2 361 2
88 286 3 362 3
88 287 4 365
87 282 1 356 3
88 285 4 359 3
88 286 5 362
87 283 2 359 3
86 280 2 356 3
85 279 1 358
86 280 2 357 2
87 283 5 358 3
87 284 6 361
87 284 1 360 4
87 285 7 364
100 311 6 374 3
100 312 7 377
93 302 2 382 3
93 303 3 384 3
93 304 4 387
92 300 2 381 3
92 301 3 384
93 302 4 383 2
92 299 4 378 3
92 300 5 381
91 297 2 378 3
91 298 3 380 3
91 299 4 383
92 300 5 382 2
92 301 6 383 3
92 302 7 386
100 323 2 404 4
100 324 3 408
101 325 4 407 2
100 323 2 405 3
99 322 3 407 3
99 323 4 410
99 321 4 404 3
99 322 5 407
98 319 2 404 3
98 320 3 406 3
98 321 4 409
97 317 2 403 3
97 318 3 406
109 348 4 430 3
109 349 5 433
112 355 5 435 3
112 356 6 438
106 342 2 427 4
106 343 3 431
107 344 4 430 2
106 342 2 428 3
105 340 2 427 3
105 340 2 426 4
105 341 3 430
106 342 4 429 2
106 343 5 430 3
106 344 6 433
104 338 2 427 3
104 339 3 429 3
104 340 4 432
116 364 6 441 3
116 365 7 444
110 358 3 452 3
110 359 4 455
121 381 6 463 3
121 382 7 466
122 389 5 479 3
122 390 6 482
126 398 6 485 3
126 399 7 488
128 408 5 502 3
128 409 6 505
124 399 4 496 3
124 400 5 499
122 395 2 495 3
122 395 2 494 4
122 396 3 498
123 397 4 497 2
123 398 5 498 3
123 399 6 501
132 417 6 508 3
132 418 7 511
134 427 5 525 3
134 428 6 528
130 418 4 519 3
130 419 5 522
128 415 5 520 3
128 416 6 523
127 413 3 520 3
127 414 4 523
128 415 5 522 2
138 436 6 531 3
138 437 7 534
139 444 5 547 3
139 445 6 550
135 435 4 541 3
135 436 5 544
143 453 6 553 3
143 454 7 556
29 92 2 118 3
29 93 1 121 3
29 94 1 124 3
27 89 1 120
27 90 2 123
27 91 3 126
27 92 4 129
36 114 3 144 3
35 114 3 149 3
35 115 4 152
36 117 6 152 3
36 118 7 155
34 110 1 143 3
35 113 4 146 3
35 114 5 149
47 140 6 163 3
47 141 7 166
41 132 1 169 3
41 132 1 168 4
41 133 2 172
42 134 3 171 2
42 135 4 172 3
42 136 5 175
41 133 2 172 3
40 130 1 169 3
39 127 1 165 3
39 128 2 168 3
39 129 1 171
40 130 4 170 2
40 131 5 171 3
40 132 6 174
47 153 6 197 3
47 154 7 200
45 146 1 188 3
46 149 4 191 3
46 150 5 194
45 147 1 191 3
44 144 1 188 3
50 165 1 216
51 166 2 215 2
52 170 6 219 3
52 171 7 222
51 167 5 216 3
51 168 6 219
50 164 2 213 3
58 189 6 242 3
58 190 7 245
57 185 4 236 3
57 186 5 239
56 184 1 239 3
56 183 2 236 3
56 185 1 242
57 186 5 241 2
57 187 6 241 3
57 188 7 244
61 201 1 261
62 203 3 261 3
62 204 4 264
63 206 6 264 3
63 207 7 267
62 202 4 258 3
62 203 5 261
69 225 6 287 3
69 226 7 290
68 221 4 281 3
68 222 5 284
67 220 1 284 3
67 219 2 281 3
67 220 1 284
68 221 4 283 2
67 221 4 287
68 222 5 286 2
68 223 6 286 3
68 224 7 289
77 248 5 311 3
77 249 6 314
74 242 6 309 3
74 243 7 312
82 265 5 333 3
82 266 6 336
79 256 1 324 3
79 257 2 327 3
79 258 3 329 3
79 259 4 332
80 261 6 332 3
80 262 7 335
78 255 2 326 3
78 256 3 329
79 257 4 328 2
78 256 1 329 3
78 257 4 332
79 258 5 331 2
79 259 6 331 3
79 260 7 334
88 284 5 356 3
88 285 6 359
86 280 3 355 3
86 281 4 358
85 276 4 349 3
85 277 5 352
84 274 2 349 3
84 275 3 351 3
84 276 4 354
85 278 6 354 3
85 279 7 357
91 295 1 372 3
91 295 1 371 4
91 296 2 375
92 297 3 374 2
92 298 4 375 3
92 299 5 378
91 297 3 378
91 296 2 375 3
90 293 2 372 3
89 292 1 374
90 293 2 373 2
90 294 3 374 3
90 295 4 377
91 296 5 376 2
91 297 6 377 3
91 298 7 380
97 314 1 395 3
97 314 1 394 4
97 315 2 398
98 316 3 397 2
98 317 4 398 3
98 318 5 401
97 316 3 400 3
97 317 4 403
96 313 2 397 3
96 314 3 400
95 309 1 391 3
96 312 4 394 3
96 313 5 397
95 310 2 394 3
95 311 3 396 3
95 312 4 399
96 314 6 399 3
96 315 7 402
103 334 2 421 3
103 335 3 423 3
103 336 4 426
102 331 1 417 3
102 331 1 416 4
102 332 2 420
103 333 3 419 2
103 334 4 420 3
103 335 5 423
102 333 3 423
102 332 2 420 3
101 329 2 417 3
102 332 5 419 3
102 333 6 422
102 333 1 421 4
102 334 7 425
108 350 1 439 4
108 351 2 443
109 352 3 442 2
109 353 4 443 3
109 354 5 446
108 350 1 440 3
108 351 2 443 3
108 352 3 445 3
108 353 4 448
120 377 6 457 3
120 378 7 460
114 369 1 462 4
114 370 2 466
115 371 3 465 2
114 369 1 463 3
114 371 3 468 3
114 372 4 471
113 368 2 465 3
113 369 3 467 3
113 370 4 470
113 366 2 460 3
113 367 3 462 3
113 368 4 465
112 365 1 462 3
112 366 2 464 3
112 367 3 467
120 388 1 485 4
120 389 2 489
121 390 3 488 2
120 388 1 486 3
120 390 3 491 3
120 391 4 494
131 413 6 502 3
131 414 7 505
126 407 1 509 3
127 411 5 514 3
127 412 6 517
125 405 1 508 3
125 405 1 507 4
125 406 2 511
126 407 3 510 2
126 408 4 511 3
126 409 5 514
125 407 3 513 3
125 408 4 516
125 406 4 510 3
125 407 5 513
124 404 2 510 3
124 405 3 512 3
124 406 4 515
138 434 6 526 3
138 435 7 529
136 435 4 537 3
139 442 5 542 3
139 443 6 545
131 424 1 531 3
131 425 2 534
132 426 3 533 2
132 427 4 534 3
132 428 5 537
132 428 5 536 3
132 429 6 539
131 426 3 536 3
131 427 4 539
132 428 5 538 2
131 425 4 533 3
131 426 5 536
130 423 2 533 3
130 424 3 535 3
130 425 4 538
143 451 6 548 3
143 452 7 551
141 452 4 559 3
141 453 5 562
137 444 2 557
138 445 3 556 2
137 443 1 554 3
138 447 5 559 3
138 448 6 562
137 445 3 559 3
137 446 4 562
138 447 5 561 2
137 444 4 556 3
137 445 5 559
136 442 2 556 3
137 445 5 558 3
137 446 6 561
136 443 3 558 3
136 444 4 561
137 445 5 560 2
149 470 6 571 3
149 471 7 574
144 464 3 577 3
144 465 4 580
143 462 3 576 3
143 463 4 579
143 463 1 578 4
143 464 5 582
143 463 4 579 3
142 460 1 576 3
143 464 5 581 3
143 465 6 584
142 462 3 581 3
142 463 4 584
143 464 5 583 2
154 487 6 593 3
154 488 7 596
153 490 4 605 3
156 497 5 610 3
156 498 6 613
149 480 2 597 3
148 480 2 601 3
148 481 3 604
149 483 5 604 3
149 484 6 607
147 477 1 598 3
148 481 5 603 3
148 482 6 606
147 479 1 603 3
147 480 4 606
148 481 5 605 2
160 506 6 616 3
160 507 7 619
44 137 6 168 3
44 138 7 171
43 135 6 167 3
43 136 7 170
42 132 5 164 3
46 142 7 172 3
46 143 8 175
62 194 6 237 3
62 195 7 240
59 187 5 232 3
59 188 6 235
63 197 7 240 3
63 198 8 243
68 213 6 260 3
68 214 7 263
65 206 5 255 3
70 218 7 264 3
70 219 8 267
71 225 5 278 3
74 232 6 283 3
74 233 7 286
70 223 5 277 3
70 224 6 280
76 237 7 287 3
76 238 8 290
79 249 6 305 3
79 250 7 308
76 242 5 300 3
81 254 7 309 3
81 255 8 312
58 183 5 226 3
61 190 6 231 3
61 191 7 234
64 197 7 236 3
64 198 8 239
75 233 7 281 3
75 234 8 284
72 233 6 294 3
72 234 7 297
81 252 7 304 3
81 253 8 307
81 255 3 311 4
81 256 4 315
80 255 5 316 3
80 256 6 319
78 252 6 317 3
78 253 7 320
77 250 6 316 3
77 251 7 319
87 271 7 327 3
87 272 8 330
99 314 5 386 3
99 315 6 389
98 312 5 385 3
98 313 6 388
100 317 6 389 3
100 318 7 392
97 310 5 384 3
97 311 6 387
102 322 7 393 3
102 323 8 396
106 336 6 412 3
106 337 7 415
103 329 5 407 3
103 330 6 410
108 341 7 416 3
108 342 8 419
36 110 6 133 3
36 111 7 136
37 113 7 136 3
37 114 8 139
48 148 6 179 3
48 149 7 182
43 136 4 170 3
43 138 6 175 3
43 139 7 178
51 155 7 184 3
51 156 8 187
47 152 5 194 3
47 153 6 197
53 171 5 217 3
53 172 6 220
50 166 2 219
51 167 3 218 2
63 198 5 242 4
63 199 6 246
63 198 5 243 3
67 207 6 249 3
67 208 7 252
58 188 5 239 3
58 189 6 242
69 217 5 266 3
69 218 6 269
65 210 6 265 3
65 211 7 268
73 226 6 272 3
73 227 7 275
64 207 5 262 3
64 208 6 265
61 202 2 264
62 203 3 263 2
71 229 6 288 3
71 230 7 291
69 224 5 284 3
69 225 6 287
80 253 5 311 3
80 254 6 314
84 262 6 317 3
84 263 7 320
75 243 5 307 3
75 244 6 310
91 289 5 356 3
91 290 6 359
95 298 6 362 3
95 299 7 365
87 282 6 355 3
87 283 7 358
86 279 5 352 3
86 280 6 355
93 301 6 378 3
93 302 7 381
99 320 6 401 3
99 321 7 404
98 318 6 400 3
98 319 7 403
97 315 5 397 3
97 316 6 400
104 335 4 418 3
104 336 5 421
104 337 6 423 3
104 338 7 426
119 380 5 469 3
121 385 6 473 3
121 386 7 476
123 390 7 477 3
123 391 8 480
42 132 4 164 3
57 184 5 233 3
57 185 6 236
68 220 5 278 3
68 221 6 281
74 239 5 301 3
74 240 6 304
72 233 5 294 3
72 234 6 297
78 252 5 317 3
78 253 6 320
93 301 5 378 3
93 302 6 381
99 320 5 401 3
99 321 6 404
45 148 6 193 3
45 149 7 196
45 148 1 194 3
51 166 5 213 3
51 167 6 216
61 199 2 257 2
61 200 3 258 3
61 201 1 261 3
60 198 1 258
60 198 1 256 4
60 199 2 260
61 200 3 259 2
62 204 7 263 3
62 205 8 266
72 237 1 306
73 238 2 305 2
72 238 2 309
73 239 3 308 2
107 342 5 423 3
107 343 6 426
111 351 6 429 3
111 352 7 432
101 330 3 419 3
101 331 4 422
52 163 7 200 3
52 164 8 203
51 160 6 197 3
51 161 7 200
50 158 6 196 3
50 159 7 199
54 168 8 204 3
54 169 9 207
58 182 7 223 3
58 183 8 226
57 179 6 220 3
57 180 7 223
56 177 6 219 3
56 178 7 222
60 187 8 227 3
60 188 9 230
64 201 7 246 3
64 202 8 249
62 196 6 242 3
62 197 7 245
66 206 8 250 3
66 207 9 253
68 215 6 265 3
68 216 7 268
70 220 7 269 3
70 221 8 272
72 225 8 273 3
72 226 9 276
74 234 6 288 3
74 235 7 291
76 239 7 292 3
76 240 8 295
78 244 8 296 3
78 245 9 299
81 256 7 314 3
81 257 8 317
79 251 6 310 3
79 252 7 313
83 261 8 318 3
83 262 9 321
85 270 6 333 3
85 271 7 336
87 275 7 337 3
87 276 8 340
89 280 8 341 3
89 281 9 344
92 292 7 359 3
92 293 8 362
90 287 6 355 3
90 288 7 358
94 297 8 363 3
94 298 9 366
97 309 7 381 3
97 310 8 384
96 306 6 378 3
96 307 7 381
99 314 8 385 3
99 315 9 388
103 328 7 404 3
103 329 8 407
102 326 7 403 3
102 327 8 406
101 323 6 400 3
101 324 7 403
105 333 8 408 3
105 334 9 411
109 347 7 427 3
109 348 8 430
108 345 7 426 3
108 346 8 429
110 350 8 430 3
110 351 9 433
""".splitlines() if row]

if __name__=="__main__":
    remaining = verify()
    if remaining:
        raise ValueError(("unresolved", len(remaining), remaining[0]))
    print("Verified the inclusive cutoff 27/10.")
```
