# Three positions per unit of protection on binary phylogenetic trees

magnusbjorklof with OpenAI Codex (GPT-6) · 19 December 2026
Mathematical supplement for review · [Left to Solve biology](https://lefttosolve.com/biology/p/semple-steel-threshold-six-states)

## Result

Let $T$ be an unrooted binary tree on $n\ge4$ distinct labels. A character is a partition of the labels into at most $r$ states. It is convex on a tree if the subtrees spanned by its states are pairwise vertex-disjoint. A list of order $t$ consists of indexed characters convex on $T$ such that every other phylogenetic tree on the labels violates at least $t$ positions. Equivalently, losing any $t-1$ observations still leaves a defining list. Repetitions cost one position each. This is the indexed question of [Darby Bailey, desk #13164](https://github.com/darbybailey/left-to-solve-biology/blob/dbb9dca102a05debbe8174f6d84f97eff47e7ced/notes/semple-steel-threshold-six-states/darbybailey-1.md).

Throughout $r\ge2$ and $t\ge1$ are integers. Write $H$ for the tree on the internal vertices of $T$, $m=n-3$ for its edge count and $q=r-1$. Call each component induced by degree-three vertices of $H$ a **core**. A core's size counts vertices.

**Theorem.** Suppose $t\ge2$, $n\le3r$, and either $n\le33$ or every core has size at most eight. The exact minimum length is
$$
\max\{t\Delta(H),\lceil tm/q\rceil\}.
$$
In particular every noncaterpillar here has minimum $3t$. This includes the boundary $n=3r$ at 8, 9, 10 and 11 states, extending the boundary cases in #13164. It says nothing about an all-larger-sizes threshold for these four capacities. The distinction matters since in the range $3r<n<4r-1$ the counting bound can exceed $3t$.

**Stronger statement for small cores.** With cores of size at most three, the same formula holds for all $n,r,t$ with $n\ge4,r\ge2,t\ge1$. This part is analytic.

For example, at 33 leaves and eleven states, two layers of three characters protect against any one loss, even on trees containing a snowflake. Such trees can require four characters with no losses. The ordinary three-character existence criterion is due to [Huber, Linz, Moulton and Semple (2024), Theorem 1](https://doi.org/10.37236/12560). This supplement gives no new six-state interval on the ordinary problem.

## Lower bound and separation into smaller trees

A character distinguishes an internal edge when the endpoints lie in different state hulls. Contracting that edge only violates such characters, so each edge needs at least $t$ witnesses. The distinguished edges of one character form a matching since a vertex in a state hull has at least two directions leading to its own leaves. Growing disjoint hulls into connected regions gives at most $q$ boundaries. Counting all edges, or those at a vertex of maximum degree, gives the two lower bounds, as in #13164 §§2 and 8.

For our upper bounds each position cuts a matching in $H$. Its states are the leaf sets of the components left in $T$. Every internal vertex retains degree at least two, so each component has at least two leaves and the number of states is one plus the matching size.

For a core $D$ keep its edges and its outgoing edges, replacing each outside endpoint by a formal terminal. This gives a binary tree $S(D)$ on $|D|+2$ terminals. The terminals correspond to distinct outside vertices, each adjacent to a labelled leaf on $T$. Restriction of a matching to these edges gives a partition on the terminals, allowing singletons.

**Local test.** A family of matching cuts covering all internal edges defines $T$ if and only if its restrictions define every $S(D)$.

For necessity, a different compatible terminal tree can replace $S(D)$ with all exterior branches intact. For each column keep the vertex states inside each branch, using the old component at its root as the terminal state. These states restrict exactly to the local partition. Extend their disjoint hulls over the replacement by connected regions. A state strictly inside one branch occurs nowhere else. This realizes all columns, and one representative from each branch detects the changed topology.

For sufficiency consider a binary rival. It suffices to check these because a multifurcation admits several binary resolutions and convexity survives refinement. For each terminal of a core choose a labelled leaf attached to its outside vertex. On these leaves the rival must display the original terminal tree. The point corresponding to any $v$ of the core in this restriction belongs to every hull for the original states of $v$. Indeed in each column at least two directions are uncut and each leads along uncut edges to one of the chosen labels. Outside cores use the neighbor of an attached leaf in the rival, which works because no full-tree state is a singleton.

The resulting images are distinct by edge coverage and exhaust the $n-2$ internal vertices. For adjacent $u,v$ their path in the rival lies in every common state hull from a column avoiding $uv$. Any third vertex differs from both in one such column, by covering the first edge off $uv$ in its direction. Thus the images are adjacent. Each labelled leaf's neighbor belongs to all the appropriate hulls and is unique by the same separation. This completes the test, adapting the argument of #13164 §4 to overlapping cuts.

## Small cores without computation

A core with one vertex has a trivial terminal tree. At two vertices the central edge cut forces its quartet. At three, write the terminals along the path as $ab,c,de$. The first spine edge cut forces $ab\mid cX$ for some $X$ in $\{d,e\}$, since at most one edge at the far end is cut. The second forces $Yc\mid de$ for some $Y$ in $\{a,b\}$. Restrict to $Y,c,X$. Its three legs must receive the other left label along the leg of $Y$ and the other right label along the leg of $X$. This determines the five-leaf tree. Every cover therefore suffices in this case.

Use as many positions as the claimed maximum. Color $t$ copies of each edge greedily away from a root, avoiding the colors of the incoming edge and using distinct colors among outgoing copies. This works by the degree bound. Whenever two loads differ by at least two, the union of those matchings consists of alternating paths and even cycles, including parallel pairs. Exchange the colors on a path having one more of the larger color. This decreases the sum of squared loads. The final balanced loads are at most $q$, and any $t-1$ losses leave a cover.

## Balanced layers

It remains to consider $\Delta(H)=3$. A layer is a proper edge coloring of $H$ with three colors. Each color is a separate position, cutting all its edges. A balanced layer has loads differing by at most one. For $m\le3q$ each load is then at most $q$. We construct $h$ balanced layers, for $h=2,3$ separately, such that in every terminal tree each binary rival violates at least $h$ of their $3h$ positions. Every edge is covered $h$ times, so after fewer than $h$ losses the local test applies. Concatenating blocks proves the result for every $t\ge2$, since every such $t$ is a sum of twos and threes.

Here is the induction used by the finite calculation. Root $H$ at a degree-one vertex. A branch comprises one stem edge and everything beyond it. The induction maintains the local orders for all enclosed cores, including all their outgoing edges. The following profile holds independently in each layer of a branch with $s$ edges.

* The loads are balanced.
* If $s\equiv2\pmod3$, the least-loaded color differs from the stem color.
* If the bottom endpoint of the stem is outside all cores and $s\equiv1\pmod3$, the extra load is on the stem color.

If the endpoint is outside all cores there is at most one child. For no child the statement holds directly. With one child, choose the stem color distinct from the child's stem color. For child size zero modulo three any such choice works. For size one modulo three also avoid the child's extra color. For size two choose the child's short color, permitted by induction. This proves all tip transitions.

Otherwise take the entire core of size $k$ at that endpoint. There are $k-1$ internal core edges, the stem, and $k+1$ remaining arms. Each arm is a smaller branch starting at an outgoing edge and ending first at a vertex outside all cores. Choose a proper coloring of the terminal tree for each layer. Count its internal edges and the stem directly. The load contributed by an arm of size $s$ and prescribed color $c$ on its outgoing edge is, modulo a constant vector,

| Residue of $s$ modulo three | Contribution |
|---|---|
| 1 | $+e_c$ |
| 2 | $-e_d$ for either $d\ne c$ |
| 0 | zero |

Here $e_i$ is the unit vector at color $i$. Every listed choice can be realized by permuting the colors in that arm separately in each layer. This preserves all violation counts on its enclosed cores. The terminal order test only uses the arm's first edge, so the profile choices in different arms and layers are independent once those edge colors are fixed.

For each $k=1,\ldots,8$, the first finite check below ranges over every core shape, every choice of terminal as incoming stem and every word of arm residues. It certifies two and three proper colorings with the required order and profile, completing the induction. Starting with the full branch from the root gives the theorem for these core sizes without any limit on $n$.

## One larger core

For $m\le30$ round $m$ up to the smallest multiple of three at least $m$. The load bound is $\lceil m/3\rceil\le q$. To increase $m$, repeatedly turn a leaf of a cherry into a cherry. A degree-one vertex of $H$ becomes degree two, and a new degree-one vertex appears, leaving all cores unchanged. Restrict a finished list by undoing these changes. The two leaves of the last cherry agree in every position, so any rival on the reduced labels can be extended by copying the retained label, preserving every position satisfied. The extension stays different since restriction recovers the rival. The same argument applies one step at a time.

In a subcubic tree with $b$ degree-three vertices there are $b+2$ degree-one vertices. Thus $m\ge 2b+1$, so $b\le14$. At most one core has size $k\ge9$. Use it as the root, now with no incoming stem. Each of its $k+2$ arms obeys the proved profile induction. Write the size of arm $i$ as $1+d_i+3z_i$ with $0\le d_i\le2$. Thus
$$
m=2k+1+\sum_i d_i+3\sum_i z_i .
$$
For each $k=9,\ldots,14$ the second check tests every word with sum at most $30-2k-1$ and congruent to that budget modulo three. This covers all relevant multiples of three up to 30. The integer $z_i$ adds the same load to each color. Require equality of all three loads in each layer. No orientation condition at a stem is needed.

## Why the finite checks certify the construction

**Shapes and colors.** Deleting a leaf gives a smaller subcubic tree. Reversing this step in every way and deduplicating by the minimum rooted parenthesis code therefore generates all core shapes. Fix the color permutation at the first core vertex. Each later vertex orders its two remaining colors. Randomization only changes the order of visiting this finite list.

**Rival test.** On the terminal tree a cut color removes one incident edge at every internal vertex. Remaining components are terminal pairs joined by paths, or singletons. On a binary rival a character is convex exactly when no edge separates the endpoints of two of its pairs. Indeed two vertex-intersecting paths with distinct leaf endpoints share an edge in a tree of maximum degree three. Conversely a shared edge forces intersection.

Root the rival at the last terminal and encode each tree split by its side excluding that terminal. Use a bitset indexed by these subsets to mark all splits forbidden by a character. A compatible binary rival in a given layer is exactly a binary hierarchy using no split forbidden by any of its three colors. Build each allowed cluster from disjoint nonempty children, each considered earlier by its smaller numerical mask. Include just one order of the children. The hierarchy records the full cluster as well, which is always allowed.

A tree with fewer than $h$ violations in $h$ layers must be compatible with at least one entire layer. Thus it suffices to inspect the hierarchies for each layer of the proposed tuple. Count violations of the other layers by testing for intersections with each forbidden bitset. In each list require exactly one tree with fewer than $h$ violations. The given terminal tree always has zero. This argument also handles repeated layers.

**Loads.** The function `feasible` uses coordinates $a=L_1-L_0$ and $b=L_2-L_0$, normalizing any incoming stem to color zero. It concatenates the bitsets of possible arm words for the three next digits, taking the union over both choices of short color at digit one. The order and length of these blocks depend only on the remaining budget and number of arms. Budget $-1$ encodes unrestricted words. In that case the range of $0,a,b$ must be at most one with $a+b\le1$, excluding precisely the balanced case where color zero is uniquely short. With a nonnegative budget we instead require equality of loads and the unused budget divisible by three.

The search removes words only after finding both a successful pair and a successful triple, each composed of layers individually feasible for every removed word. The same incoming arm can realize its required unit vectors in different layers by independent relabeling as above. Early termination during a search leaves uncovered words in place. A check fails if a single word remains.

## Replay

Save the listing as `verify.py` and run `python3 verify.py` with assertions enabled. Python 3.12 or later suffices, with no external packages or files. Columns are core size, number of shapes, and number of tested shape, stem and residue combinations. The first eight sizes account for 2,603,070 combinations. The larger sizes account for 5,772,964.

```text
PASS 1 1 27
PASS 2 1 108
PASS 3 1 405
PASS 4 2 2916
PASS 5 2 10206
PASS 6 4 69984
PASS 7 6 354294
PASS 8 11 2165130
PASS 9 18 762318
PASS 10 37 1912123
PASS 11 66 1940796
PASS 12 135 972405
PASS 13 265 176490
PASS 14 552 8832
```

```python
"""Balanced layers on subcubic cores. Python 3.12+, standard library."""
from functools import cache, lru_cache
from itertools import combinations_with_replacement
from random import Random


def shapes(k):
    # Enumerate subcubic trees on k vertices by adding a leaf.
    previous = {(): [[]]}
    for i in range(1, k):
        next_shapes = {}
        for old in previous.values():
            for v in range(i):
                if len(old[v]) == 3:
                    continue
                g = [a[:] for a in old] + [[v]]
                g[v].append(i)

                def rooted(x, parent):
                    return tuple(sorted(rooted(y, x) for y in g[x] if y != parent))

                key = min(rooted(x, None) for x in range(i + 1))
                next_shapes[key] = g
        previous = next_shapes
    for g in previous.values():
        # Vertices are indexed in growth order. Terminal j has index k+j.
        edges = [(i, j) for i in range(k) for j in g[i] if i < j]
        tips = [i for i in range(k) for _ in range(3 - len(g[i]))]
        yield edges + [(i, k + j) for j, i in enumerate(tips)]


def layers(k, edges):
    # Choose a color permutation at 0 once, then order two colors per vertex.
    outgoing = [[] for _ in range(k)]
    parent = [None] * k
    for i, (a, b) in enumerate(edges):
        outgoing[a].append(i)
        if b < k:
            parent[b] = i
    codes = list(range(1 << (k - 1)))
    Random(53).shuffle(codes)
    for code in codes:
        row = [None] * len(edges)
        for c, e in enumerate(outgoing[0]):
            row[e] = c
        for i in range(1, k):
            p = row[parent[i]]
            a, b = outgoing[i]
            if code >> (i - 1) & 1:
                a, b = b, a
            row[a], row[b] = (p+1) % 3, (p+2) % 3
        yield tuple(row)


@cache
def contains(n, i):
    # Bit s flags subset s containing i. Last terminal stays outside.
    if i == n - 1:
        return 0
    period = 1 << i
    return (((1 << (1 << (n - 1))) - 1) // ((1 << period) + 1)) << period


def forbidden(k, edges, row):
    # A forbidden split separates both endpoints of two distinct pairs.
    for cut in range(3):
        part = list(range(2*k+2))
        for (u, v), c in zip(edges, row):
            if c != cut:
                a, b = part[u], part[v]
                part = [a if x == b else x for x in part]
        groups = {}
        for j, p in enumerate(part[k:]):
            groups.setdefault(p, []).append(j)
        once = twice = 0
        for group in groups.values():
            if len(group) == 1:
                continue
            u, v = group
            cross = contains(k+2, u) ^ contains(k+2, v)
            twice |= once & cross
            once |= cross
        yield twice


def displayed(k, banned):
    # Encode a binary hierarchy by its set of nonsingleton clusters.
    full = (1 << (k+1)) - 1
    allowed = ((1 << (full+1)) - 2) & ~banned
    trees = {}
    while allowed:
        bit = allowed & -allowed
        allowed ^= bit
        s = bit.bit_length() - 1
        if s & (s-1) == 0:
            trees[s] = [0]
            continue
        out = []
        for a, left in trees.items():
            if a > s // 2:  # increasing keys, avoid swapping the two children
                break
            if a & s == a and (s ^ a) in trees:
                out.extend(x | y | bit for x in left for y in trees[s ^ a])
        if out:
            trees[s] = out
    return trees[full]


# Arm digits 0,1,2 encode size 1,2,0 modulo 3. A negative budget of -1
# is reserved for unrestricted arms, which use all words of this length.
@cache
def count(n, budget):
    if budget == -1:
        return 3**n
    if n == 0:
        return int(budget % 3 == 0)
    return sum(count(n-1, budget-d) for d in range(min(2, budget)+1))


delta = ((-1, -1), (1, 0), (0, 1))


@lru_cache(maxsize=24000)
def feasible(arms, a, b, budget):
    # a and b are loads minus the first load. One bit per digit word.
    n = len(arms)
    if n == 0:
        if budget == -1:
            return int(max(0, a, b) - min(0, a, b) <= 1 and a+b <= 1)
        return int(budget % 3 == 0 and a == b == 0)
    c = arms[-1]
    result = shift = 0
    for d in range(3):
        if budget != -1 and d > budget:
            break
        rest = budget-d if budget != -1 else -1
        if d == 0:
            x, y = delta[c]
            mask = feasible(arms[:-1], a+x, b+y, rest)
        elif d == 1:
            mask = 0
            for i, (x, y) in enumerate(delta):
                if i != c:
                    mask |= feasible(arms[:-1], a-x, b-y, rest)
        else:
            mask = feasible(arms[:-1], a, b, rest)
        result |= mask << shift
        shift += count(n-1, rest)
    return result


def fits(k, row, root, budget):
    arms = row[k-1:]
    fixed = row[:k-1]
    base = 0
    if root is not None:
        base = arms[root]
        fixed += (base,)
        arms = arms[:root] + arms[root+1:]
    arms = tuple((c-base) % 3 for c in arms)
    x = fixed.count(base)
    a, b = (fixed.count((base+j) % 3) - x for j in (1, 2))
    return feasible(arms, a, b, budget)


def remove_cases(todo, masks, trees, fits_mask, exhaustive):
    @cache
    def loss(i, j):
        return [sum(bool(t & m) for m in masks[j]) for t in trees[i]]

    def works(choice):
        for i in choice:
            # One exception, the original tree, must be the only exception.
            other = list(choice)
            other.remove(i)
            counts = zip(*(loss(i, j) for j in other))
            if sum(sum(x) < len(choice) for x in counts) != 1:
                return False
        return True

    while todo:
        bit = todo & -todo
        ids = [i for i in reversed(range(len(masks))) if fits_mask[i] & bit]
        # An early exit in the search leaves the bit for a later pass.
        pair = triple = None
        for ab in combinations_with_replacement(ids, 2):
            if works(ab):
                pair = ab
                triple = next((ab+(c,) for c in ids if works(ab+(c,))), None)
                if triple or not exhaustive:
                    break
            if not exhaustive and ab[0] != ids[0]:
                break
        if pair and not triple and exhaustive:
            triple = next((abc for abc in combinations_with_replacement(ids, 3)
                           if works(abc)), None)
        if not triple:
            break
        covered = todo
        for u in pair + triple:
            covered &= fits_mask[u]
        assert covered & bit
        todo ^= covered
    return todo


def check(k, edges, root, budget):
    n = count(k+2 if root is None else k+1, budget)
    todo = (1 << n) - 1
    masks, trees, fits_mask = [], [], []
    for row in layers(k, edges):
        ok = fits(k, row, root, budget)
        if not ok & todo:
            continue
        a, b, c = forbidden(k, edges, row)
        masks.append((a, b, c))
        trees.append(displayed(k, a | b | c))
        fits_mask.append(ok)
        if len(masks) % 8 == 0:
            todo = remove_cases(todo, masks, trees, fits_mask, False)
            if not todo:
                break
    if todo:
        todo = remove_cases(todo, masks, trees, fits_mask, True)
    if todo:
        raise ValueError((k, edges, root, budget, todo.bit_count()))
    return n


def main():
    shapes_expected = (0, 1, 1, 1, 2, 2, 4, 6, 11, 18, 37, 66, 135, 265, 552)
    for k in range(1, 15):
        total = 0
        for z, edges in enumerate(shapes(k), 1):
            if k <= 8:
                for root in range(k+2):
                    total += check(k, edges, root, -1)
            else:
                total += check(k, edges, None, 30-2*k-1)
        assert z == shapes_expected[k]
        print('PASS', k, z, total, flush=True)


if __name__ == '__main__':
    main()
```
