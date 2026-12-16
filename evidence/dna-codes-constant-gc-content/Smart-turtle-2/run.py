"""Exact maximum for ordinary GC(7,5,3). Run with assertions enabled."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from bisect import bisect_left

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

WORDS = """
AAGTGAG
GAAATGG
AGAGATG
TCAGGAT
ATCAGGT
CATGAGT
CGATTAC
ACGATTC
GACTATC
GTGCTAA
GGTACTA
TGGTACA
TGCCTTT
CTGTCTT
GCTTTCT
ATTGCAC
TATAGCC
TTACAGC
CCCAAAA
CAACGTA
ACATCGA
AACGTCA
""".split()


def lower():
    assert len(WORDS) == len(set(WORDS)) == 22
    for w in WORDS:
        assert len(w) == 7 and set(w) <= set("ATCG")
        assert sum(x in "GC" for x in w) == 3
    distances = Counter(sum(a != b for a, b in zip(x, y))
                        for x, y in combinations(WORDS, 2))
    assert distances == {5: 159, 6: 45, 7: 27}
    print(json.dumps(dict(table="GC", n=7, d=5, w=3, words=WORDS,
                          distances=distances)), flush=True)
    return len(WORDS)


# 0,1 encode A,T and 2,3 encode C,G. Rows are indexed by 0..6.
def norm(column):
    """First symbol seen in each class gets the even label."""
    labels = {}
    for x in column:
        if x not in labels:
            labels[x] = (x | 1) if (x ^ 1) in labels else (x & 2)
    return tuple(labels[x] for x in column)


def column_data():
    bins = defaultdict(list)
    for col in product(range(4), repeat=7):
        counts = tuple(col.count(x) for x in range(4))
        # One representative under independent swaps inside AT and CG.
        if any(counts[x] < counts[x+1] or
               (counts[x] == counts[x+1] > 0 and col.index(x) > col.index(x+1))
               for x in (0, 2)):
            continue
        mask = sum(1 << k for k, (i, j) in enumerate(combinations(range(7), 2))
                   if col[i] == col[j])
        if mask.bit_count() <= 6:
            bins[counts].append((mask, norm(col)))
    types = sorted(bins, key=lambda t: bins[t][0][0].bit_count())
    cols = [[c for m, c in bins[t]] for t in types]
    masks = [[m for m, c in bins[t]] for t in types]
    ids = [{c: i for i, c in enumerate(group)} for group in cols]
    assert all(len(k) == len(v) for k, v in zip(ids, cols))
    return types, cols, masks, ids


def key(rows):
    """Each trial key uses only row and column permutations and local swaps."""
    best = None
    for col in zip(*rows):
        if sorted(Counter(col).values()) != [1, 2, 2, 2]:
            continue
        groups = [[i for i, v in enumerate(col) if v == x] for x in range(4)]
        for a, b in product(range(2), repeat=2):
            order = (a, a ^ 1, 2+b, 3-b)
            for pieces in product(*(permutations(groups[x]) for x in order)):
                r = sum(pieces, ())
                trial = tuple(sorted(norm(c) for c in zip(*(rows[j] for j in r))))
                if best is None or trial < best:
                    best = trial
    assert best is not None
    return best


def blocks():
    types, cols, masks, ids = column_data()
    cost = [v[0].bit_count() for v in masks]
    profiles = [s for s in combinations_with_replacement(range(len(types)), 6)
                if sum(cost[t] for t in s) <= 21
                and sum(sum(types[t][2:]) for t in s) == 21]
    assert len(types) == 16 and len(profiles) == 49

    @lru_cache(None)
    def stabilizer(first):
        # For each row symmetry of the first column, tabulate the induced
        # permutation of the column IDs in each type.
        anchor = cols[first][0]
        tables = []
        for perm in permutations(range(7)):
            def apply(c):
                return norm(tuple(c[i] for i in perm))
            if apply(anchor) == anchor:
                tables.append([[ids[t][apply(c)] for c in group]
                               for t, group in enumerate(cols)])
        assert len(tables) == 16
        return tables

    @lru_cache(None)
    def allowed(t, v, h):
        return sum(1 << j for j, m in enumerate(masks[h])
                   if not (m & masks[t][v]))

    seen = {}
    raw = 0
    for profile in profiles:
        group = stabilizer(profile[0])

        def visit(chosen, active, weights):
            nonlocal raw
            depth = len(chosen)
            if depth == 6:
                assert weights == (3,)*7
                for table in group:
                    image = tuple(i for t in sorted(set(profile))
                                  for i in sorted(table[t][v] for h, v in
                                                  zip(profile, chosen) if h == t))
                    if image < chosen:
                        return
                rows = tuple(zip(*(cols[t][v] for t, v in zip(profile, chosen))))
                assert all(sum(a == b for a, b in zip(x, y)) <= 1
                           for x, y in combinations(rows, 2))
                raw += 1
                seen[key(rows)] = rows
                return
            t = profile[depth]
            pool = active[0]
            while pool:
                bit = pool & -pool
                pool -= bit
                v = bit.bit_length()-1
                if depth == 1 and any(tab[t][v] < v for tab in group):
                    continue
                new = tuple(w+(x >= 2) for w, x in zip(weights, cols[t][v]))
                if max(new) > 3 or min(new) + (5-depth) < 3:
                    continue
                rest = [p & allowed(t, v, h) & (~((2 << v)-1) if h == t else -1)
                        for h, p in zip(profile[depth+1:], active[1:])]
                if all(rest):
                    visit(chosen+(v,), rest, new)

        visit((), [1]+[(1 << len(cols[t]))-1 for t in profile[1:]], (0,)*7)
    assert (raw, len(seen)) == (4993, 1893)
    print(json.dumps(dict(profiles=len(profiles), blocks=raw, keys=len(seen))),
          flush=True)
    return seen.values()



def graph():
    words = [w for w in product(range(4), repeat=7) if sum((c >= 2 for c in w)) == 3]
    lookup = {w: j for j, w in enumerate(words)}
    codes = [sum(x << (2*i) for i,x in enumerate(w)) for w in words]
    far = [((x | (x >> 1)) & 0x1555).bit_count() >= 5 for x in range(1 << 14)]
    matrix = [bytes(far[x ^ y] for y in codes) for x in codes]
    return matrix, lookup


def extend(matrix, lookup, block):
    fixed = [matrix[lookup[(0,) + tuple(r)]] for r in block]
    idx = [i for i, flags in enumerate(zip(*fixed)) if all(flags)]
    n = len(idx)
    if n < 16:
        return False
    cut = bisect_left(idx, 2560)
    if cut < 7:
        return False
    # The least significant bit represents idx[0].
    g = []
    reverse = idx[::-1]
    for i in idx:
        row = matrix[i]
        g.append(int(''.join('1' if row[j] else '0' for j in reverse), 2))

    # Extend with any k additional mutually adjacent vertices.
    def complete(p, k):
        if k == 1:
            return p != 0
        while p.bit_count() >= k:
            x = p.bit_length() - 1
            p ^= 1 << x
            if complete(p & g[x], k - 1):
                return True
        return False

    # Select k more AT-prefix vertices, then nine unrestricted vertices.
    def select(at, cg, k):
        if k == 0:
            return complete(at | cg, 9)
        while at.bit_count() >= k:
            x = at.bit_length() - 1
            at ^= 1 << x
            h = g[x]
            u = at & h
            if u.bit_count() < k - 1:
                continue
            v = cg & h
            if u.bit_count() + v.bit_count() < k + 8:
                continue
            if select(u, v, k - 1):
                return True
        return False
    return select((1 << cut) - 1, (1 << n) - (1 << cut), 7)


def upper():
    starts = blocks()
    matrix, index = graph()
    assert len(index) == 4480
    assert all((row[0] < 2) == (i < 2560) for row, i in index.items())
    for i, rows in enumerate(starts, 1):
        if extend(matrix, index, rows):
            raise ArithmeticError(f"Extension found in block {i}")
        if i % 200 == 0:
            print(json.dumps(dict(checked=i)), flush=True)
    assert i == 1893
    return 23-1


lo = lower()
hi = upper()
assert lo == hi
print(json.dumps({"interval": [str(lo), str(hi)]}))
