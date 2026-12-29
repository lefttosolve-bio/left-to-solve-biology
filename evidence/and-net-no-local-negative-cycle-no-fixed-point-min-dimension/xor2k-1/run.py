"""Exhaustive proof for and-nets. Bit i of a vertex set denotes vertex i."""
import json
from itertools import permutations, product


def bits(mask):
    while mask:
        yield (mask & -mask).bit_length() - 1
        mask &= mask - 1


def same_graph(old, colors, h, c):
    # Explicitly verify the permutation before discarding a graph.
    size = len(h)
    groups = [[j for j in range(size) if c[j] == x] for x in sorted(set(c))]
    idx = sorted(range(size), key=colors.__getitem__)
    for p in product(*(permutations(t) for t in groups)):
        q = [0] * size
        for i, j in zip(idx, sum(p, ())):
            q[i] = j
        if all(h[q[i]] == sum(1 << q[j] for j in bits(r))
               for i, r in enumerate(old)):
            return True
    return False


def graphs(n):
    """Undirected incompatibility graphs up to relabeling."""
    gs = [()]
    for k in range(n):
        seen = {}
        nxt = []
        for g in gs:
            for a in range(1 << k):
                # The last vertex can be chosen to have maximum degree.
                d = a.bit_count()
                if any(r.bit_count() + ((a >> j) & 1) > d for j, r in enumerate(g)):
                    continue
                h = tuple(r + (((a >> j) & 1) << k) for j, r in enumerate(g)) + (a,)
                if k + 1 == n and not all(h):
                    continue
                # Refinement only selects candidates for isomorphism testing.
                c = [r.bit_count() for r in h]
                for _ in range(k + 1):
                    s = [(c[i], tuple(sorted(c[j] for j in bits(r))))
                         for i, r in enumerate(h)]
                    mp = {v: i for i, v in enumerate(sorted(set(s)))}
                    if len(mp) == len(set(c)):
                        break
                    c = list(map(mp.get, s))
                bucket = seen.setdefault(tuple(sorted(s)), [])
                if not any(same_graph(old, oc, h, c) for old, oc in bucket):
                    bucket.append((h, c))
                    nxt.append(h)
        gs = nxt
    return gs


def posets(h):
    """Enumerate strict positive ancestor sets in a topological ordering."""
    n = len(h)
    order = sorted(range(n), key=lambda i: h[i].bit_count())
    anc = [0] * n

    def rec(k):
        if k == n:
            yield tuple(anc)
            return
        i = order[k]
        opts = [j for j in order[:k] if not h[j] & ~h[i]]

        def sub(t, a):
            if t == len(opts):
                anc[i] = a
                yield from rec(k + 1)
                return
            j = opts[t]
            yield from sub(t + 1, a)
            if not anc[j] & ~a:
                yield from sub(t + 1, a | (1 << j))

        yield from sub(0, 0)

    yield from rec(0)


def independent_sets(h):
    """Every maximal independent set, by a direct check on all subsets."""
    for s in range(1 << len(h)):
        if all(bool(r & s) != bool((s >> i) & 1) for i, r in enumerate(h)):
            yield s


def complete(h, anc, pairs, ban, counts):
    """Search completions of forced arcs. All arc masks here are incoming."""
    n = len(h)
    neg = [sum(1 << j for j in bits(pairs[i]) if (ban[j] >> i) & 1)
           for i in range(n)]
    pos = list(anc)
    for i, row in enumerate(anc):
        for j in bits(row):
            pos[i] &= ~anc[j]  # retain covers
    allowed = [r & ~b for r, b in zip(h, ban)]

    def cycle(i, start, path, parity, one, zero):
        # Trace arcs backwards, starting at the least vertex of the cycle.
        for j in bits((neg[i] | pos[i]) & ~((1 << start) - 1)):
            k = 1 << j
            if (path & k) and j != start:
                continue
            p = parity ^ bool(neg[i] & k)
            o = one | (pos[i] & ~k)
            z = zero | (neg[i] & ~k)
            if o & z:
                continue
            if j == start:
                if p:
                    return [(i, k)]
            else:
                hit = cycle(j, start, path | k, p, o, z)
                if hit:
                    hit.append((i, k))
                    return hit

    def rec():
        counts[2] += 1
        for i in range(n):
            hit = cycle(i, i, 1 << i, False, 0, 0)
            if not hit:
                continue
            # A common variable must be required both high and low.
            # Add both blocking arcs, restoring the old rows after recursion.
            for v, pred in hit:
                for u, prev in hit:
                    for j in bits(anc[v] & ~pred & allowed[u] & ~prev):
                        saved = pos[v], neg[u]
                        pos[v] |= 1 << j
                        neg[u] |= 1 << j
                        if saved == (pos[v], neg[u]):
                            raise ArithmeticError("inconsistent local cycle")
                        rec()
                        pos[v], neg[u] = saved
            return
        # If a minimal conflict has no arc yet, cover both possibilities.
        for i in range(n):
            for j in bits(pairs[i] & ~neg[i] & ((1 << i) - 1)):
                if not (neg[j] >> i) & 1:
                    if not (allowed[i] >> j) & 1 or not (allowed[j] >> i) & 1:
                        raise ArithmeticError("missed forced direction")
                    neg[i] |= 1 << j
                    rec()
                    neg[i] ^= 1 << j
                    neg[j] |= 1 << i
                    rec()
                    neg[j] ^= 1 << i
                    return
        raise ArithmeticError(("surviving network", pos, neg))

    rec()

def test(h, maximal, anc, counts):
    n = len(h)
    full = (1 << n) - 1
    sinks = full
    for row in anc:
        sinks &= ~row
    if sinks.bit_count() > len(maximal):
        return
    candidates = [[] for _ in h]
    opts = []
    for s in maximal:
        choices = []
        for i in bits(full ^ s):
            if not anc[i] & ~s and h[i] & ~s:
                choices.append(i)
                candidates[i].append(s)
        if not choices:
            return
        opts.append((len(choices), s, choices))
    order = sorted(bits(sinks), key=lambda i: len(candidates[i]))
    if not candidates[order[0]]:
        return
    opts.sort()
    pairs = [sum(1 << j for j in bits(r) if not anc[j] & r and not anc[i] & h[j])
             for i, r in enumerate(h)]
    ban = [0] * n
    forced = [0] * n
    needs = [[] for _ in h]

    def cover(t):
        # Each remaining set requires some outside component to output 1.
        while t < len(opts):
            _, s, choices = opts[t]
            if not any(not h[i] & s & ~ban[i] for i in choices):
                break
            t += 1
        if t == len(opts):
            counts[1] += 1
            complete(h, anc, pairs, ban, counts)
            return
        for i in choices:
            old = ban[i]
            b = old | s
            if (not h[i] & ~b or forced[i] & s or
                    any(not r & ~b for r in needs[i])):
                continue
            ban[i] = b
            add = pairs[i] & s & ~old
            for j in bits(add):
                forced[j] |= 1 << i
            cover(t + 1)
            for j in bits(add):
                forced[j] ^= 1 << i
            ban[i] = old

    def choose(k, used):
        # A positive sink i has a witness s with f(s) = s union {i}.
        if k == len(order):
            cover(0)
            return
        i = order[k]
        for s in candidates[i]:
            if s in used or s & forced[i] or any(not r & ~s for r in needs[i]):
                continue
            ban[i] = s
            add = pairs[i] & s
            for j in bits(add):
                forced[j] |= 1 << i
            good = True
            for j in bits(full ^ s ^ (1 << i)):
                if not anc[j] & ~s:
                    needs[j].append(h[j] & s)
                    if not h[j] & s & ~ban[j]:
                        good = False
            if good:
                choose(k + 1, used + (s,))
            for j in bits(full ^ s ^ (1 << i)):
                if not anc[j] & ~s:
                    needs[j].pop()
            for j in bits(add):
                forced[j] ^= 1 << i
            ban[i] = 0

    choose(0, ())


def exclude(n, step=1, offset=0):
    counts = [0, 0, 0]
    gs = graphs(n)
    for h in gs[offset::step]:
        maximal = list(independent_sets(h))
        for anc in posets(h):
            counts[0] += 1
            test(h, maximal, anc, counts)
    return len(gs), counts


def verify_upper():
    # Ruet, arXiv:1512.01573, Lemma 1 and Section 3.4.
    # i, i+4, i+8 stand for i, i'', i' respectively.
    p, q = [0] * 12, [0] * 12
    for i in range(4):
        p[i + 4] = 1 << i
        p[i + 8] = (1 << i) | (1 << (i + 4))
        j = (i - 2) % 4
        q[i] = (1 << j) | (1 << (j + 4)) | (1 << (8 + (i - 1) % 4))
    if any(a & b for a, b in zip(p, q)):
        raise ArithmeticError("overlapping inputs")
    values = [sum(1 << i for i in range(12)
                  if p[i] & x == p[i] and not q[i] & x) for x in range(4096)]
    for x, y in enumerate(values):
        if x == y:
            raise ArithmeticError(("fixed point", x))
        # Reachability by even and odd numbers of negative edges.
        even, odd = [1 << i for i in range(12)], [0] * 12
        for j in range(12):
            z = values[x ^ (1 << j)]
            for i in bits(y ^ z):
                if ((y >> i) ^ (x >> j)) & 1:
                    odd[j] |= 1 << i
                else:
                    even[j] |= 1 << i
        for k in range(12):
            bit = 1 << k
            for i in range(12):
                if even[i] & bit:
                    even[i] |= even[k]
                    odd[i] |= odd[k]
                if odd[i] & bit:
                    even[i] |= odd[k]
                    odd[i] |= even[k]
            if odd[k] & bit:
                raise ArithmeticError(("negative closed walk", x, k))
        if any((row >> i) & 1 for i, row in enumerate(odd)):
            raise ArithmeticError(("negative cycle", x))
    # Positive control for the lower-bound search. In this example p is
    # already transitively closed. Reconstruct H directly from the rows.
    h = [0] * len(p)
    for i, row in enumerate(p):
        for j, other in enumerate(p):
            if any(q[k] & (other | (1 << j)) for k in bits(row | (1 << i))):
                h[i] |= 1 << j
                h[j] |= 1 << i
    try:
        test(h, list(independent_sets(h)), p, [0, 0, 0])
    except ArithmeticError as err:
        if err.args != (("surviving network", p, q),):
            raise
    else:
        raise ArithmeticError("lost known example")
    return len(p)


# Recomputed totals guard against accidentally skipping part of the search.
EXPECTED = {
    1: (0, [0, 0, 0]),
    2: (1, [1, 0, 0]),
    3: (2, [3, 2, 2]),
    4: (7, [23, 8, 20]),
    5: (23, [198, 54, 74]),
    6: (122, [3124, 642, 1196]),
    7: (888, [68045, 14054, 20277]),
    8: (11302, [2323146, 609818, 1025585]),
}


if __name__ == "__main__":
    upper = verify_upper()
    for size in range(1, 9):
        if exclude(size) != EXPECTED[size]:
            raise ArithmeticError(("unexpected search counts", size))
    print(json.dumps({"interval": [str(size + 1), str(upper)]}))
