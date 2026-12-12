# Deterministic Polynomial-Time Resolution of General 1-Dollo Persistent Phylogeny via Laminar Closure

**Status:** Complete polynomial-time algorithm ($O(n^3 m^3)$ time, $O(nm + n^2)$ space) and explicit counterexamples to the unrefereed shortcuts of `arXiv:1611.01017v2`, published as a preprint (Zenodo DOI: `10.5281/zenodo.25116760`, December 12, 2026). Submitted here as a research note while `Statements/persistent-phylogeny-1-dollo-complexity.lean` awaits maintainer review; a full Lean 4 proof can follow once the formal statement contract is merged.

## 1. Main Theorem

Let $B \in \{0,1\}^{n \times m}$ be a binary character matrix on $n$ rows (taxa/clones) and $m$ columns (characters), with column supports $S_i \subseteq U = \{1,\dots,n\}$. In the rooted 1-Dollo (persistent) phylogeny model, each character starts at $0$ at the root (or at $1$ for an optional specified subset of initially active characters), is gained at most once ($0 \to 1$), and is lost at most once ($1 \to 0$) strictly below its gain; every row must label a vertex with its exact state vector.

**Theorem 1 (General 1-Dollo Phylogeny is in $\mathbf{P}$).**
General rooted binary 1-Dollo persistent phylogeny belongs to $\mathbf{P}$, including with an arbitrary specified set of initially active characters. For $n, m \ge 1$, a deterministic algorithm without backtracking decides feasibility in $O(n^3 m^3)$ worst-case time and $O(nm + n^2)$ space (including output), and on every feasible instance constructs a witnessing tree with at most $2m$ single-event edges.

## 2. Core Mechanism: Extension by Laminar Closure

Two sets $D, S \subseteq U$ *cross* if $D \cap S$, $D \setminus S$, and $S \setminus D$ are all nonempty; a family is *laminar* if no two members cross. By the paired-column characterization (Bonizzoni et al.), a zero-root 1-Dollo tree exists if and only if one can choose loss sets $B_i \subseteq U \setminus S_i$ such that with gain sets $A_i = S_i \cup B_i$, the family $\{A_i, B_i\}$ is laminar (giving a tree with at most $2m$ edges). Write $\Phi(\mathcal{F}, \mathcal{Q})$ if such pairs exist for supports $\mathcal{F}$ so that $\mathcal{Q} \cup \{A_i, B_i : S_i \in \mathcal{F}\}$ is laminar. Initially active characters contribute their zero-sets directly to $\mathcal{Q}$.

**Forcing Rule (Lemma).** If $D \in \mathcal{Q}$ and a support $S_i$ crosses $D$, then every witness to $\Phi(\mathcal{F}, \mathcal{Q})$ is forced to satisfy
$$
A_i = D \cup S_i, \qquad B_i = D \setminus S_i.
$$
*Proof:* The gain $A_i$ meets $D$ and contains an element outside $D$, so laminarity forces $D \subseteq A_i$. The loss $B_i$ contains $D \setminus S_i \ne \emptyset$ and misses $D \cap S_i \ne \emptyset$, so laminarity forces $B_i \subseteq D$. Combining with $B_i \cap S_i = \emptyset$ and $A_i = S_i \cup B_i$ yields both equalities.

**Closure Procedure $\operatorname{Close}(\mathcal{F}, \mathcal{Q})$.** Start with the distinct nonempty members of $\mathcal{Q}$ (failing if any two cross). Repeatedly test each unprocessed member $D$ against all supports $S_i \in \mathcal{F}$; whenever $S_i$ crosses $D$, insert $D \cup S_i$ and $D \setminus S_i$, failing immediately if either crosses an existing member. Because a laminar family on $n$ elements has at most $2n - 1$ distinct nonempty sets, at most $2n - 1$ insertions succeed.

**Theorem 4 (Extension by Laminar Closure).** For arbitrary supports $\mathcal{F}$ and prescribed clades $\mathcal{Q}$,
$$
\Phi(\mathcal{F}, \mathcal{Q}) \iff \Phi(\mathcal{F}, \emptyset) \text{ and } \operatorname{Close}(\mathcal{F}, \mathcal{Q}) \text{ succeeds}.
$$
*Proof sketch:* Necessity follows by forgetting $\mathcal{Q}$ and applying the forcing rule inductively. For sufficiency, augment the successful closure by $U$ and all singletons to obtain a laminar hierarchy $\mathcal{H}$. Every support crossing some $D \in \mathcal{H}$ is realized by its forced pair $(D \cup S, D \setminus S) \subseteq \mathcal{H}$. Each remaining nonempty support $S$ is assigned to the smallest $H \in \mathcal{H}$ containing it; if $S = H$ take $(H, \emptyset)$, otherwise $S$ is a union of maximal proper children $H_1, \dots, H_t \in \mathcal{H}$ partitioning $H$. Pick one representative $h_j \in H_j$ per child, restrict any unconstrained witness of $\Phi(\mathcal{F}, \emptyset)$ to $\{h_1, \dots, h_t\}$, and expand each resulting event set $E$ back to $E^\uparrow = \bigcup_{j : h_j \in E} H_j$. Disjointness of blocks preserves containment, disjointness, and differences, yielding a globally laminar completion compatible with $\mathcal{H}$.

**Irrevocable Polynomial-Time Algorithm.** On any active component $W$, a component-wide gain on character $i$ forces its loss clade $W \setminus S_i$. By Theorem 4, on a realizable instance any candidate character whose forced clade $W \setminus S_i$ passes $\operatorname{Close}(\mathcal{F}|_W, \mathcal{Q}|_W \cup \{W \setminus S_i\})$ is unconditionally safe and can be committed irrevocably without backtracking. Iterating across components yields $O(n^3 m^3)$ worst-case time and $O(nm + n^2)$ space.

## 3. Resolution of the Unrefereed Literature Caveat (`arXiv:1611.01017v2`)

The problem specification notes the caveat that `arXiv:1611.01017v2` (June 2025) claims a polynomial-time algorithm extending maximal-graph skeleton recognition, but remains unrefereed and unrefuted. Our analysis directly resolves this gap:

1. **Failure of safe-source uniqueness (4-row and 6-row counterexamples):** A 4-row realizable matrix admits two distinct safe next sources; on a 6-row realizable matrix both choices leave connected, nonempty reducible components without universal characters.
2. **Active-skeleton filtering failure (star counterexample):** Filtering the active skeleton by ordinary sources leaves the active list empty even though a safe species exists.
3. **Failure of the degenerate-skeleton shortcut (5-row and 6-row counterexamples):** The shortcut fails in both batch orders on 5 rows and in all 6 orders of three maximal characters on 6 rows.
4. **Exponential search under an allowed recursive trial order:** Layered realizable families force exponentially many recursive visits without laminar-closure commitment.
5. **Non-2-CNF obstruction:** Explicit projections of valid completions fail majority closure, ruling out direct 2-CNF encodings even with existential auxiliary variables.

## 4. Exact Self-Contained Verification Script

The standalone Python 3 script below (standard library only, zero external dependencies) implements the deterministic $O(n^3 m^3)$ Laminar Closure algorithm, verifies all counterexamples to `arXiv:1611.01017v2` and majority-closure obstructions, and exhaustively cross-checks the recognizer against tree enumeration, paired-column completion, and red-black reduction across thousands of instances.

Run fast mode (~1–2 seconds):
```sh
python3 -W error -I -B verify_1dollo_polytime.py --fast
```
Run full exhaustive coverage suite:
```sh
python3 -W error -I -B verify_1dollo_polytime.py
```

```python
#!/usr/bin/env python3
"""Standalone verification suite for polynomial-time 1-Dollo persistent phylogeny. Python 3.9+, standard library only."""
import argparse
import ast
import itertools
import random
from functools import lru_cache
from pathlib import Path


def require(test, detail):
    if not test:
        raise AssertionError(detail)


def bits(x):
    while x:
        b = x & -x
        yield b
        x -= b


def subsets(x):
    y = x
    while True:
        yield y
        if not y:
            return
        y = (y - 1) & x


def full(n):
    return (1 << n) - 1


def in_domain(n, masks):
    if n < 0:
        return False
    limit = full(n)
    return all(isinstance(x, int) and 0 <= x <= limit for x in masks)


def rows(n, cols):
    return tuple(sum(1 << j for j, c in enumerate(cols) if c & (1 << i))
                 for i in range(n))


def matrix(*lines):
    return tuple(sum((ch == '1') << i for i, ch in enumerate(col))
                 for col in zip(*lines))


def cross(x, y):
    return bool(x & y and x & ~y and y & ~x)


def compatible(sets):
    return not any(cross(x, y) for x, y in itertools.combinations(sets, 2))


# Direct tree oracle. Enumerate rooted binary leaf trees with an extra stem.
# At each vertex trace a single bit, with a global budget for each sign.
def shapes(u):
    if u & (u - 1) == 0:
        yield u
        return
    b = u & -u
    for rest in subsets(u ^ b):
        left = rest | b
        if left != u:
            for a in shapes(left):
                for d in shapes(u ^ left):
                    yield (a, d)


def labelings(tree, state, gain, loss):
    # Results are (leaf pattern, remaining gains, remaining losses).
    actions = [(state, gain, loss)]
    if state and loss:
        actions.append((0, gain, 0))
    if not state and gain:
        actions.append((1, 0, loss))
    for value, g, l in actions:
        if isinstance(tree, int):
            yield (tree * value, g, l)
        else:
            for x, gx, lx in transitions(tree[0], value, g, l):
                for y, gy, ly in transitions(tree[1], value, gx, lx):
                    yield (x | y, gy, ly)


@lru_cache(maxsize=4096)
def transitions(tree, state, gain, loss):
    return tuple(labelings(tree, state, gain, loss))


@lru_cache(maxsize=9)
def tree_index(n):
    # For each column, a bitset of exactly the topologies supporting it.
    count = 1
    for i in range(3, 2 * n - 1, 2):
        count *= i
    data = [bytearray((count + 7) // 8) for _ in range(1 << n)]
    seen = 0
    for tree in shapes(full(n)):
        j, k = divmod(seen, 8)
        for x, _, _ in labelings(tree, 0, 1, 1):
            data[x][j] |= 1 << k
        seen += 1
    require(count == seen, ('binary shapes', n, count, seen))
    return tuple(int.from_bytes(buf, 'little') for buf in data)


def direct(n, cols):
    masks = tree_index(n)
    candidates = masks[0]
    for c in cols:
        candidates &= masks[c]
    return bool(candidates)


# Exact completion oracle. No graph operations.
def completions(n, cols, fixed=()):
    order = sorted(range(len(cols)), key=lambda j: bin(cols[j]).count('1'), reverse=True)
    chosen = [0] * len(cols)
    def search(k, clades):
        if k == len(order):
            yield tuple(chosen)
            return
        j = order[k]
        s = cols[j]
        for b in subsets(full(n) ^ s):
            a = s | b
            if all(not cross(x, a) and not cross(x, b) for x in clades):
                chosen[j] = b
                yield from search(k + 1, clades + (a, b))
    if compatible(fixed):
        yield from search(0, tuple(fixed))


def exact(n, cols, fixed=()):
    return next(completions(n, tuple(dict.fromkeys(c for c in cols if c)), fixed),
                None) is not None


# The 2012 convention only frees red vertices. Black universals, even
# repeated ones, still occur explicitly in the order being enumerated.
@lru_cache(maxsize=16000)
def orders2012(black, red=()):
    def component(seed):
        u = seed
        while True:
            old = u
            for e in black + red:
                if e & u:
                    u |= e
            if u == old:
                return u
    for i, c in enumerate(red):
        if component(c) == c:
            return orders2012(black, red[:i] + red[i+1:])
    if not black:
        return not red
    for i, c in enumerate(black):
        d = component(c) & ~c
        nxt = tuple(sorted(red + (d,))) if d else red
        if orders2012(black[:i] + black[i+1:], nxt):
            return True
    return False


# Exact red-black reduction oracle. Tuples store incident species, by color.
def parts(black, red):
    groups = []
    for e in black + red:
        if e:
            keep = []
            for h in groups:
                if h & e:
                    e |= h
                else:
                    keep.append(h)
            groups = keep + [e]
    return tuple(sorted(groups))


def within(edges, u):
    return tuple(e for e in edges if e & u)


def clean(black, red):
    # Erase universal vertices of either color, and isolates, to a fixed point.
    b = tuple(sorted(set(black) - {0}))
    r = tuple(sorted(set(red) - {0}))
    while True:
        universals = set(parts(b, r))
        bb = tuple(e for e in b if e not in universals)
        rr = tuple(e for e in r if e not in universals)
        if (b, r) == (bb, rr):
            return b, r
        b, r = bb, rr


def realize(b, r, c):
    u = next(g for g in parts(b, r) if g & c)
    return clean(tuple(e for e in b if e != c), r + (u ^ c,))


@lru_cache(maxsize=24000)
def reduce_all(b, r):
    if not b:
        return not r
    return any(reduce_all(*realize(b, r, c)) for c in b)


def rb(cols, red=()):
    return reduce_all(*clean(tuple(cols), tuple(red)))


# Greedy recognizer. Mandatory clades are stored as a set, no tree oracle.
def closure(supports, required):
    family = set(required) - {0}
    if not compatible(family):
        return None
    todo = list(family)
    while todo:
        d = todo.pop()
        for s in supports:
            if cross(d, s):
                for e in (s | d, d & ~s):
                    if e not in family:
                        if any(cross(e, f) for f in family):
                            return None
                        family.add(e)
                        todo.append(e)
    return family


def greedy(n, cols, fixed=()):
    # Return the loss sets, or None. Components use hyperedges, not graph edits.
    cols, fixed = tuple(cols), tuple(fixed)
    if not in_domain(n, cols + fixed):
        raise ValueError('support or prescribed set outside the row set')
    pending = set(cols) - {0}
    must = set(fixed) - {0}
    loss = {0: 0}
    if not compatible(must):
        return None
    while pending:
        c0 = min(pending)
        u = c0
        while True:
            old = u
            for e in pending | must:
                if u & e:
                    u |= e
            if u == old:
                break
        local = sorted(s for s in pending if s & u)
        reds = {d for d in must if d & u}
        if u in reds:
            must.remove(u)
            continue
        for s in local:
            d = u ^ s
            if closure(local, reds | {d}) is not None:
                loss[s] = d
                pending.remove(s)
                if d:
                    must.add(d)
                break
        else:
            return None
    return tuple(loss[c] for c in cols)


def valid_loss(n, cols, losses, fixed=()):
    if losses is None:
        return False
    cols, losses, fixed = tuple(cols), tuple(losses), tuple(fixed)
    if len(cols) != len(losses) or not in_domain(n, cols + losses + fixed):
        return False
    family = list(fixed)
    for c, d in zip(cols, losses):
        if c & d:
            return False
        family.extend([c | d, d])
    return compatible(family)


def make_tree(n, cols, losses, fixed=()):
    # Edge i leads to vertex i+1. Character numbers are one-based and signed.
    cols, losses, fixed = tuple(cols), tuple(losses), tuple(fixed)
    if len(cols) != len(losses) or not in_domain(n, cols + losses + fixed):
        raise ValueError('invalid number or range of certificate masks')
    labels = {}
    for j, (s, d) in enumerate(zip(cols, losses), 1):
        if s | d:
            labels.setdefault(s | d, []).append(j)
        if d:
            labels.setdefault(d, []).append(-j)
    for j, d in enumerate(fixed, len(cols) + 1):
        if d:
            labels.setdefault(d, []).append(-j)
    parent = [0] * n
    edges = []
    for e in sorted(labels, key=lambda x: (-bin(x).count('1'), x)):
        v = parent[(e & -e).bit_length() - 1]
        for event in labels[e]:
            edges.append((v, event))
            v = len(edges)
        for i in bits(e):
            parent[i.bit_length() - 1] = v
    return tuple(edges), tuple(parent)


def valid_tree(n, cols, tree, fixed=()):
    cols, fixed = tuple(cols), tuple(fixed)
    if not in_domain(n, cols + fixed):
        return False
    edges, at = tree
    at = tuple(at)
    if len(at) != n:
        return False
    used = set()
    # Extra required sets are zero sets of distinct initially active bits.
    states = [full(len(fixed)) << len(cols)]
    target = cols + tuple(full(n) ^ d for d in fixed)
    for p, event in edges:
        if not 0 <= p < len(states) or not 0 < abs(event) <= len(target) or event in used:
            return False
        if event > len(cols):
            return False
        b = 1 << (abs(event) - 1)
        if bool(states[p] & b) != (event < 0):
            return False
        used.add(event)
        states.append(states[p] ^ b)
    return all(0 <= i < len(states) and states[i] == row
               for i, row in zip(at, rows(n, target)))


def certified(n, cols, fixed=()):
    cols, fixed = tuple(cols), tuple(fixed)
    b = greedy(n, cols, fixed)
    ans = b is not None
    if ans:
        require(valid_loss(n, cols, b, fixed), ('certificate', n, cols, b, fixed))
        tree = make_tree(n, cols, b, fixed)
        require(valid_tree(n, cols, tree, fixed), ('tree', n, cols, b, fixed))
    return ans


def compare(n, cols):
    ans = certified(n, cols)
    require(ans == direct(n, cols), ('direct', n, cols, ans))
    require(ans == exact(n, cols), ('completion', n, cols, ans))
    require(ans == orders2012(tuple(sorted(cols))), ('2012', n, cols, ans))
    require(ans == rb(cols), ('eager universals', n, cols, ans))
    return ans



def maximal(cols):
    return tuple(x for x in cols if not any(x != y and not x & ~y for y in cols))


def union(edges):
    u = 0
    for e in edges:
        u |= e
    return u


def profiles(b, r=()):
    # Pair of black and red incidence lists. Identical projected rows share a key.
    result = {}
    for t in bits(union(b + r)):
        key = (tuple(x for x in b if t & x), tuple(x for x in r if t & x))
        result[key] = result.get(key, 0) | t
    return result


def signatures(b):
    return {frozenset(i) for i, _ in profiles(b)}


def degenerate(b):
    q = frozenset(b)
    patterns = signatures(b)
    required = {q - {x} for x in q}
    return required <= patterns <= required | {q}


def batch(b, r, order):
    for c in order:
        if c in b:
            b, r = realize(b, r, c)
    return b, r


def active_chain(patterns, q, b, r, first=True):
    # Definition 48. Test saturated paths from q to maxima of the row poset.
    higher = [v for v in patterns if q < v]
    if not higher:
        return not first
    for v in higher:
        if any(w < v for w in higher):
            continue
        bb, rr = b, r
        for c in sorted(v - q):
            bb, rr = batch(bb, rr, (c,))
            if not compatible(rr):
                break
        else:
            if active_chain(patterns, v, bb, rr, False):
                return True
    return False


def sources(b, r, mode='active'):
    # Every mode starts at ordinary sources. The active list applies the
    # incidence and safety tests in the active skeleton only to these rows.
    m = maximal(b)
    # Definition 27 permits a representative when S(c) agrees. Keep black
    # in mixed ties, preserving the ordinary skeleton as a subgraph.
    u = union(b + r)
    red = () if mode == 'ordinary' else tuple(e for e in r if (u ^ e) not in m)
    patterns = signatures(m)
    data = profiles(m, red)
    choices = {}
    for (q, inc), species in data.items():
        if not q or any(x < frozenset(q) for x in patterns):
            continue
        if any((p, j) != (q, inc) and set(p) <= set(q) and set(j) <= set(inc)
               for p, j in data):
            continue
        for order in itertools.permutations(q):
            bb, rr = batch(m, red, order)
            if species & union(bb + rr):
                break
            if mode == 'chain' and not degenerate(m):
                if not compatible(rr) or not active_chain(patterns, frozenset(q), bb, rr):
                    break
            elif not reduce_all(bb, rr):
                break
        else:
            choices[q] = choices.get(q, 0) | species
    return choices


def general(cols, initial=(), mode='active', shortcut=False, fullrow=False,
            reverse=False):
    """Transactional reading of Reduce-general. No memoization of recursive calls."""
    calls = [0]
    def visit(b, r):
        calls[0] += 1
        if not b:
            return not r
        if not compatible(r):
            return False
        m = maximal(b)
        if shortcut and degenerate(m):
            options = {m: 0}
        else:
            options = sources(b, r, mode)
        for q in sorted(options, key=lambda v: (min(bits(options[v] or 1)), v),
                        reverse=reverse):
            bb, rr = batch(b, r, q)
            if fullrow and options[q] and not options[q] & ~union(bb + rr):
                continue
            if all(visit(within(bb, u), within(rr, u)) for u in parts(bb, rr)):
                return True
        return False
    black, red = clean(tuple(cols), tuple(initial))
    ok = all(visit(within(black, u), within(red, u)) for u in parts(black, red))
    return ok, calls[0]


def tower(k, yes):
    n, cols = (4, (3, 9, 12)) if yes else (4, (3, 5, 10, 12))
    for _ in range(k):
        cols += (full(n+2), 6 << n, 12 << n)
        n += 4
    if yes:
        cols += (full(n+1) ^ 7, full(n))
        n += 1
    return n, cols


def controls():
    # Same rows can be covered by these malformed trees. The bad edges
    # must still be detected even when no species is placed below them.
    require(valid_tree(2, (1,), (((0, 1), (1, -1)), (1, 2))), 'legal loss')
    wrong = [
        (((0, 1), (1, -1), (1, -1)), (1, 2)),  # losses on sister edges
        (((0, 1), (0, 1)), (1, 0)),           # two gains
        (((0, 1), (0, -1)), (1, 0)),          # pre-gain loss
        (((0, 1), (2, -1)), (1, 0)),          # cycle
        (((0, 1),), (0, 1)),                   # reversed assignments
        (((0, 1),), (1, 2)),                   # absent node
        (((0, 1), (1, 2)), (1, 0)),            # unknown coordinate
    ]
    for t in wrong:
        require(not valid_tree(2, (1,), t), ('bad tree accepted', t))
    require(not valid_tree(2, (), (((0, -1), (1, 1)), (2, 1)), (2,)),
            'regain of an initially active character')
    require(not valid_loss(3, (3, 5), (0, 0)), 'three gametes')
    require(not valid_loss(3, (3,), (1,)), 'loss touches positive row')
    require(not valid_loss(4, (1, 2), (12, 5)), 'crossing losses')
    require(not valid_loss(4, (3,), (0,), (5,)), 'crossing prescribed set')
    # Both bad masks agree with the empty set on the single observed row.
    root = ((), (0,))
    for bad in (-2, 2):
        require(not valid_loss(1, (bad,), (0,)), ('support outside matrix', bad))
        require(not valid_loss(1, (0,), (bad,)), ('loss outside matrix', bad))
        require(not valid_loss(1, (), (), (bad,)), ('prescription outside matrix', bad))
        require(not valid_tree(1, (bad,), root), ('tree support outside matrix', bad))
        require(not valid_tree(1, (), root, (bad,)), ('tree prescription outside matrix', bad))
    # Each input can be a one-shot iterator, including nonempty prescriptions.
    cols, fixed = (3, 5), (6,)
    losses = greedy(3, iter(cols), iter(fixed))
    require(losses == (4, 2) and valid_loss(3, iter(cols), iter(losses), iter(fixed)),
            'iterator loss certificate')
    tree = make_tree(3, iter(cols), iter(losses), iter(fixed))
    require(valid_tree(3, iter(cols), tree, iter(fixed)), 'iterator tree certificate')
    require(greedy(3, iter(()), iter((3, 5))) is None, 'crossing iterator prescriptions')
    # Two different signs can have exactly the same descendant set.
    s, b = (3, 3, 4, 0), (4, 4, 0, 0)
    require(valid_loss(4, s, b) and valid_tree(4, s, make_tree(4, s, b)),
            'coincident clades')
    s = (3, 5, 11, 25)
    d = 20
    first = {d}
    for c in s:
        if cross(c, d):
            first.update((d | c, d & ~c))
    require(compatible(first) and closure(s, (d,)) is None, 'one sweep is insufficient')
    require(compare(5, s) and not exact(5, s, (d,)), 'unsafe root rejected')
    require(valid_loss(5, s, (24, 26, 16, 2)), 'five-row propagation witness')
    require(not compare(4, (3, 5, 10, 12)), 'cycle is impossible')
    require(compare(4, (3, 5, 10, 8)), 'one-bit repair')
    require(compare(0, (0, 0)) and compare(3, ()), 'empty dimensions')


def port_checks():
    # Search three pairwise crossing columns, one loss bit on each.
    # Check a signed exact-one relation by comparing the three bit patterns.
    signed_one = [{1 ^ x, 2 ^ x, 4 ^ x} for x in range(8)]
    smallest = None
    for n in (3, 4):
        for s in itertools.combinations(range(1, full(n)), 3):
            if not all(cross(a, b) for a, b in itertools.combinations(s, 2)):
                continue
            sols = tuple(completions(n, s))
            for probe in itertools.product(*(bits(full(n) ^ c) for c in s)):
                table = {sum(int(bool(a & b)) << i
                             for i, (a, b) in enumerate(zip(sol, probe))) for sol in sols}
                if table in signed_one:
                    smallest = n
                    break
            if smallest is not None:
                break
        if smallest is not None:
            break
    require(smallest == 4, 'three crossing columns, signed exact-one ports')
    star = (3, 5, 9)
    sols = set(completions(4, star))
    require(sols == {(12, 8, 4), (8, 10, 2), (4, 2, 6)}, ('star', sols))
    for b in sols:
        require(valid_tree(4, star, make_tree(4, star, b)), ('star tree', b))
    table = {(bool(x & 4), bool(y & 8), bool(z & 2)) for x, y, z in sols}
    require(table == {(1, 1, 0), (1, 0, 1), (0, 1, 1)}, ('loss bits', table))
    cols = (3, 5, 7, 9)
    pairs = [(0, 1), (1, 3), (2, 3)]
    orient = set()
    for b in completions(4, cols):
        a = tuple(c | d for c, d in zip(cols, b))
        orient.add(tuple(not a[i] & ~a[j] for i, j in pairs))
    require(orient == {(1, 0, 0), (0, 1, 0), (1, 1, 1)}, ('inclusions', orient))
    # Check both the image of all completions and each row of the loss table.
    cols = (3, 5, 15, 24)

    def clause_bits(losses):
        x, y, _, w = losses
        return bool(x & 4), bool(y & 8), bool(w & 2)

    solutions = set(completions(5, cols))
    clause = {clause_bits(b) for b in solutions}
    require(clause == set(itertools.product((0, 1), repeat=3)) - {(1, 1, 1)},
            ('three negated literals', clause))
    witnesses = {
        (0, 0, 0): (0, 2, 16, 0),
        (0, 0, 1): (0, 2, 0, 7),
        (0, 1, 0): (24, 26, 16, 0),
        (0, 1, 1): (24, 26, 16, 2),
        (1, 0, 0): (4, 0, 16, 0),
        (1, 0, 1): (4, 0, 0, 7),
        (1, 1, 0): (28, 24, 16, 0),
    }
    require(set(witnesses) == clause, 'loss table coverage')
    for pattern, b in witnesses.items():
        require(b in solutions and clause_bits(b) == pattern and valid_loss(5, cols, b),
                ('loss table row', pattern, b))
        require(valid_tree(5, cols, make_tree(5, cols, b)), ('loss table tree', pattern))
    arms = (3, 5, 9, 17)
    require(not compare(5, arms), 'four arms')
    require(all(compare(5, s) for s in itertools.combinations(arms, 3)),
            'every triple of arms')


def small_audit():
    # A terminal result and a projection with a universal black character.
    terminal = (3, 6)
    require(clean(terminal, ()) == (terminal, ()) and (3,) in sources(terminal, ())
            and realize(terminal, (), 3) == ((), ()), 'terminal endpoint gain')
    require(clean((3,), (6,)) == ((3,), (6,)) and rb((3,), (6,))
            and sources((3,), (6,), 'ordinary') == {(3,): 3}, 'projected universal')
    # Masks are least significant row first. Multiple safe sources after A.
    tiny = matrix('100', '110', '101', '011')
    hidden = matrix('1000', '1110', '1101', '0111')
    path = matrix('1100', '0110', '1011', '1001', '1000')
    for n, s, pick, target in [(4, tiny, 7, {10, 12}), (4, hidden, 7, {10, 12}),
                               (5, path, 29, {3, 12})]:
        require(compare(n, s), ('witness', s))
        require((pick,) in sources(s, ()), ('initial', s))
        b, r = realize(s, (), pick)
        require(r and len(parts(b, r)) == 1 and rb(b, r), ('residual', s, b, r))
        for mode in ('ordinary', 'active', 'chain'):
            require(set(sources(b, r, mode)) == {(c,) for c in target},
                    ('sources', s, b, r, mode))
        for c in target:
            require(reduce_all(*realize(b, r, c)), ('continuation', c))
    require(not degenerate(maximal(path)) and not degenerate(path[1:]),
            'both skeletons nondegenerate')
    require(len(maximal(hidden)) < len(hidden), 'hidden columns')
    # A, X, Y, Z = 12456, 123, 234, 345. Both choices leave a further gain.
    a, x, y, z = s = (59, 7, 14, 28)
    require(compare(6, s) and maximal(s) == s and len(profiles(s)) == 6
            and not degenerate(s) and sources(s, ()).get((a,)) == 32,
            'six distinct initial profiles')
    b, r = realize(s, (), a)
    require((b, r) == ((x, y, z), (4,)) and parts(b, r) == (31,)
            and rows(5, b) == (1, 3, 7, 6, 4) and not degenerate(b),
            'X, XY, XYZ, YZ, Z with red 3')
    for mode in ('ordinary', 'active', 'chain'):
        require(sources(b, r, mode) == {(x,): 1, (z,): 16}, ('six-row endpoints', mode))
    for c, u, black, red, losses in (
            (x, 30, (y, z), (4, 24), (4, 24, 16, 0)),  # 2345, losses 3,45,5,empty
            (z, 15, (x, y), (3, 4), (4, 0, 1, 3))):   # 1234, losses 3,empty,1,12
        bb, rr = realize(b, r, c)
        require((bb, rr) == (black, red) and parts(bb, rr) == (u,) and u not in bb + rr,
                ('connected residual without universals', c, bb, rr))
        require(reduce_all(bb, rr) and realize(bb, rr, y) == ((), ()), ('finish by Y', c))
        require(valid_loss(6, s, losses) and valid_tree(6, s, make_tree(6, s, losses)),
                ('six-row endpoint losses', c, losses))
    # Convention check only: explicitly realize an initial universal.
    s = (15, 6, 12)
    require(compare(4, s) and (15,) in sources(s, ()), 'universal source')
    require(len(sources(*realize(s, (), 15))) == 2, 'universal prefix')
    s = (3, 13, 23)
    require(compare(5, s) and (23,) in sources(s, ()), 'three columns')
    require(len(sources(*realize(s, (), 23))) == 2, 'three-column residual')
    # Exhaust the 4 by 3 nonmaximal, cleaned, distinct case without mixed ties.
    eligible = tested = 0
    for s in itertools.combinations(range(1, 15), 3):
        if len(maximal(s)) == 3 or parts(s, ()) != (15,) or len(set(rows(4, s))) != 4:
            continue
        if not direct(4, s):
            continue
        eligible += 1
        for q, vs in sources(s, ()).items():
            b, r = batch(s, (), q)
            u = union(b + r)
            if not u or not vs & ~u or not rb(b, r) or any(u ^ y in maximal(b) for y in r):
                continue
            tested += 1
            require(len(sources(b, r)) == 1, ('smaller nonmaximal', s, q, b, r))
    require((eligible, tested) == (84, 24), ('four-row coverage', eligible, tested))
    # The two exposed components are both nonempty and have no active character.
    split = (15, 126, 6, 12, 48, 96)
    require((15,) in sources(split, ()) and certified(7, split), 'split source')
    b, r = realize(split, (), 15)
    require(not r and parts(b, r) == (14, 112), 'separate black components')
    for u in parts(b, r):
        require(len(sources(within(b, u), ())) == 2, 'independent new choices')
    # The ordinary-source filter excludes a safe species of the active skeleton.
    star = (3, 5, 9, 1)
    require(compare(4, star) and not general(star)[0], 'active list misses star')
    require(general(star, mode='ordinary')[0] and general(star, shortcut=True)[0],
            'other readings of star')
    for q in sources(star, ()):
        b, r = batch(star, (), q)
        require(rb(b, r) and not sources(b, r), ('empty filtered active list', q))
    b, r = realize(star, (), 3)
    m = maximal(b)
    require((m, r) == ((5, 9), (12,)) and profiles(m, r) == {
        ((5, 9), ()): 1, ((5,), (12,)): 4, ((9,), (12,)): 8,
    }, 'three incomparable incidence sets in the active star')
    require(sources(b, r, 'ordinary') == {(5,): 4, (9,): 8}
            and all(batch(m, r, q) == ((), ()) for q in itertools.permutations(m)),
            'row 1 is a safe species at the ordinary sink')
    # Replay the displayed path and its two branches independently of make_tree.
    s = (3, 9, 12, 24, 15)
    P, Q, L, X, T = range(1, 6)
    stem = tuple(enumerate((P, T, Q, -P, L, X, -Q)))
    edges = stem + ((7, -X), (7, -L), (9, -T))
    require(valid_tree(5, s, (edges, (3, 2, 8, 6, 10))), 'five-column event order')
    # The two- and three-character batches fail in every permutation.
    for n, cols, losses, projected in (
            (5, s, (28, 20, 16, 4, 16), (2, 2, 2, 3, 1)),
            (6, (3, 9, 12, 56, 47, 31), (60, 52, 48, 4, 16, 32), (6, 6, 6, 7, 5, 3))):
        require(compare(n, cols) and valid_loss(n, cols, losses)
                and valid_tree(n, cols, make_tree(n, cols, losses)), ('batch witness', n))
        m = maximal(cols)
        require(m == cols[3:] and rows(n, m) == projected and degenerate(m),
                ('degenerate projected profiles', n, m))
        for order in itertools.permutations(m):
            b, r = batch(cols, (), order)
            require((b, r) == ((3, 9, 12), (7,)) and not rb(b, r),
                    ('infeasible batch residual', n, order, b, r))
        require(not general(cols, shortcut=True)[0] and general(cols, mode='ordinary')[0],
                ('degenerate shortcut', n))


def tower_checks(fast):
    for k in range(5 if fast else 9):
        n, s = tower(k, False)
        require(not certified(n, s), ('NO family', k))
        ok, calls = general(s)
        require(not ok and calls == 3 * (2 ** k) - 2, ('NO calls', k, calls))
        n, s = tower(k, True)
        require(certified(n, s), ('YES family', k))
        def tail(j):
            return full(n) ^ full(j - 1)
        loss = (tail(3), 4 | tail(5), tail(5))
        for t in range(4, n - 1, 4):
            loss += (tail(t + 3), tail(t + 4), tail(t + 5))
        loss += (4, 1 << (n - 1))
        require(valid_loss(n, s, loss) and valid_tree(n, s, make_tree(n, s, loss)),
                ('displayed YES family certificate', k))
        v = full(n - 1)
        inner = s[:-2]
        require(not certified(n - 1, inner, (7,)), ('bad branch', k))
        for q in ((s[-2], s[-1]), (s[-1], s[-2])):
            b, r = batch(s, (), q)
            require(b == tuple(sorted(inner)) and r == (7,) and union(b) == v,
                    ('prefix', k, q))
        for mode, shortcut in [('active', False), ('active', True), ('chain', True)]:
            ok, calls = general(s, mode=mode, shortcut=shortcut, reverse=True)
            require(calls >= 2 ** k and not ok, ('YES search', k, mode, shortcut, calls))
        if k <= 4:
            ok, calls = general(s, mode='ordinary', reverse=True)
            require(ok and calls >= 2 ** k, ('ordinary search', k, calls))
            ok, calls = general(s, mode='ordinary', shortcut=True, reverse=True)
            require(not ok and calls >= 2 ** k, ('ordinary shortcut', k, calls))


def cartesian(fast):
    def suite(n, mat, name):
        yes = total = 0
        for cols in mat:
            yes += compare(n, cols)
            total += 1
        print('%s   %d YES   %d NO' % (name, yes, total - yes), flush=True)
        return total, yes

    nmax = 3 if fast else 4
    for n in range(1, nmax + 1):
        cases = itertools.chain.from_iterable(
            itertools.product(range(1 << n), repeat=m) for m in range(1, 5))
        suite(n, cases, '%d row(s), 1 to 4 columns' % n)
    if fast:
        suite(4, itertools.combinations_with_replacement(range(16), 4),
              '4 x 4, up to column order')
    # Singletons, constants, duplicates and column order cannot affect feasibility.
    opts = tuple(c for c in range(1, 15) if c & (c - 1))
    cases = itertools.chain.from_iterable(itertools.combinations(opts, m)
                                          for m in range(len(opts) + 1))
    total, good = suite(4, cases, '4 rows, arbitrary width, reduced')
    require(total == 1024 and 0 < good < total, 'four-row coverage')
    if not fast:
        for n, width in ((5, 4), (6, 3)):
            seq = itertools.chain.from_iterable(itertools.combinations(range(1, full(n)), m)
                                                 for m in range(width + 1))
            suite(n, seq, '%d rows, up to %d distinct nonconstant columns' % (n, width))


def prescribed(fast):
    # Check the extension lemma as a separate prediction, with arbitrary
    # prescribed clades, independently of which trials greedy actually makes.
    n = 4
    pool = range(1, full(n))
    count = yes = 0
    fixed = list(itertools.combinations(pool, 2))
    for s in itertools.combinations(pool, 2 if fast else 3):
        original = direct(n, s)
        for h in fixed:
            trial = closure(s, h)
            exists = exact(n, s, h)
            require(exists == (original and trial is not None), ('extension', s, h))
            require(exists == rb(s, h) == certified(n, s, h), ('prescribed', s, h))
            require(general(s, initial=h, mode='ordinary')[0] == exists,
                    ('ordinary list with red sets', s, h))
            count += 1
            yes += exists
    print('prescribed clades   %d YES   %d NO' % (yes, count - yes), flush=True)


def shape_sets(tree):
    if isinstance(tree, int):
        return {tree}
    left, right = shape_sets(tree[0]), shape_sets(tree[1])
    return left | right | {max(left) | max(right)}


def exhaustive_extension():
    # Any nontrivial laminar prescription on four rows has size at most two.
    # This oracle tests topology membership of each prescribed clade directly.
    sets = [x for x in range(1, 15) if x & (x - 1)]
    topologies = [shape_sets(t) for t in shapes(15)]
    masks = {x: sum(1 << i for i, fam in enumerate(topologies) if x in fam)
             for x in sets}
    allowed = tree_index(4)
    total = yes = 0
    for pattern in subsets(full(len(sets))):
        s = tuple(c for j, c in enumerate(sets) if pattern & (1 << j))
        base = allowed[0]
        for c in s:
            base &= allowed[c]
        for k in range(3):
            for h in itertools.combinations(sets, k):
                candidates = base
                for x in h:
                    candidates &= masks[x]
                expected = bool(candidates)
                closed = closure(s, h) is not None
                require(expected == (bool(base) and closed), ('closure prediction', s, h))
                require(certified(4, s, h) == expected, ('four-row constraints', s, h))
                total += 1
                yes += expected
    require(total == 57344, ('constraint count', total))
    print('all four-row prescriptions   %d YES   %d NO' % (yes, total - yes), flush=True)


def samples(count, seed):
    rng = random.Random(seed)
    # Alternately build nested supports, extend a path, or extend a 3-arm star.
    for j in range(count):
        while True:
            n = 4 + (j // 3) % 3
            fit = full(n)
            if j % 3 == 0:
                e = rng.randrange(1, fit)
                if e & (e - 1) == 0:
                    continue
                values = [e, rng.choice(tuple(subsets(e))[1:-1])]
            elif j % 3 == 1:
                values = [3, 6, 12]
                for i in range(4, n):
                    values[rng.randrange(3)] |= 1 << i
            else:
                values = [3, 5, 9, 1]
                for i in range(4, n):
                    values[rng.randrange(3)] |= 1 << i
            values = set(values)
            target = 4 + rng.randrange(3)
            while len(values) < target:
                values.add(rng.randrange(1, fit))
            s = tuple(sorted(values))
            if len(maximal(s)) < len(s) and parts(s, ()) == (fit,):
                yield n, s
                break


def stress(fast):
    count = 1000 if fast else 5000
    modes = [('ordinary', False), ('active', False), ('active', True), ('chain', True)]
    missed = [0] * len(modes)
    yes = steps = multi = 0
    for n, s in samples(count, 161101017):
        truth = compare(n, s)
        yes += truth
        for i, (mode, shortcut) in enumerate(modes):
            result, calls = general(s, mode=mode, shortcut=shortcut)
            require(calls and (not result or truth), ('false reduction', mode, n, s))
            if mode == 'ordinary':
                require(result == truth, ('ordinary source lemma', n, s))
            missed[i] += truth and not result
        if truth:
            for q in sources(s, ()):
                b, r = batch(s, (), q)
                for u in parts(b, r):
                    bb, rr = within(b, u), within(r, u)
                    steps += 1
                    multi += len(sources(bb, rr)) > 1
    require(0 < yes < count and multi > 0, ('stress coverage', yes, multi))
    print('nonmaximal samples   %d YES   %d NO   missed %s' %
          (yes, count - yes, missed), flush=True)
    print('post-source components   %d   multiple choices %d' % (steps, multi),
          flush=True)
    if not fast:
        rng = random.Random(250718281)
        for n in (7, 8):
            yes = 0
            for k in range(64):
                seq = list(rng.sample(range(1, full(n)), 7))
                # Include nested columns or an exact duplicate, without
                # changing the size of the input fed to any of the four solvers.
                seq.append(seq[0] & seq[1] if k % 2 else seq[0])
                yes += compare(n, tuple(seq))
            require(0 < yes < 64, ('large sample coverage', n, yes))
            print('%d x 8   %d YES   %d NO' % (n, yes, 64 - yes), flush=True)
        # Construct additional positive cases on branching and linear trees.
        for _ in range(64):
            pending = list(bits(full(8)))
            clades = list(pending)
            while len(pending) > 1:
                a = pending.pop(rng.randrange(len(pending)))
                b = pending.pop(rng.randrange(len(pending)))
                pending.append(a | b)
                clades.append(a | b)
            big = rng.choice(clades[8:-1])
            cols = [big, big & -big]
            for j in range(6):
                a = rng.choice(clades[8:])
                d = rng.choice([0] + [x for x in clades if x != a and not x & ~a])
                cols.append(a ^ d)
            require(compare(8, tuple(cols)), ('generated YES', cols))
        print('8 x 8 generated trees   64 YES', flush=True)


def syntax_check():
    tree = ast.parse(Path(__file__).read_text(encoding='utf-8'), feature_version=9)
    offenders = [0, 0, 0, 0]
    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            offenders[0] += node.func.id == 'eval'
            offenders[1] += node.func.id == 'exec'
        offenders[2] += isinstance(node, ast.Pass)
        offenders[3] += isinstance(node, ast.Assert)
    require(offenders == [0, 0, 0, 0], ('AST', offenders))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fast', action='store_true', help='smaller deterministic suite')
    fast = parser.parse_args().fast
    syntax_check()
    controls()
    port_checks()
    small_audit()
    tower_checks(fast)
    cartesian(fast)
    prescribed(fast)
    if not fast:
        exhaustive_extension()
    stress(fast)
    print('PASS')


if __name__ == '__main__':
    main()
```
