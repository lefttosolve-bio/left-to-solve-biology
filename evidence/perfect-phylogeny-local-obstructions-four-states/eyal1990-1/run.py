"""Count exact binary displays for a chain of seven-state characters."""
from collections import Counter
import json


def build(lengths):
    # Number leaves in group order: a, b, then a nonempty list Z.
    groups = []
    n = 0
    for d in [*lengths, 1]:
        groups.append((n, n+1, set(range(n+2, n+2+d))))
        n += d+2
    taxa = set(range(n))
    columns = []

    def add(*blocks):
        parts = [s for s in blocks if s]
        parts.extend({x} for x in sorted(taxa - set.union(*parts)))
        assert len(parts) <= 7 and sum(map(len, parts)) == n
        c = [0]*n
        for state, part in enumerate(parts, 1):
            for x in part:
                c[x] = state
        columns.append(c)

    add({0, 1}, taxa - {0, 1})
    for j, d in enumerate(lengths):
        a, b, z = groups[j]
        u, v, w = groups[j+1]
        prev = groups[j-1][2] if j else set()
        path = [a, *sorted(z)]
        for i in range(d):
            add(set(path[i:i+2]), set(range(a))-prev, prev, set(range(v, n)))
        tail = set(range(max(w)+1, n))
        add({max(z), u}, set(range(a)) | {b, v}, w, tail - {max(w)+2})
    end = {n-3, n-1}
    add(end, taxa - end)
    return columns


def splits(columns):
    # Each character gets an 8-bit lane. Seen states use only the low 7 bits.
    n, k = len(columns[0]), len(columns)
    rows = [sum(1 << (8*j+x-1) for j, x in enumerate(row)) for row in zip(*columns)]
    low = sum(1 << (8*j) for j in range(k))
    high = low << 7
    def search(i, a, b, side):
        cross = a & b
        # Remove each lane's lowest bit without a borrow across lane boundaries.
        rest = cross & ((cross | high) - low)
        bad = (rest + high - low) & high
        if bad & (bad-1):
            return
        if i == n:
            if side:
                yield side, bad.bit_length()//8-1
            return
        yield from search(i+1, a | rows[i], b, side | (1 << i))
        yield from search(i+1, a, b | rows[i], side)
    return list(search(1, 0, rows[0], 0))


def solve(n, edges, omit):
    counts = {}
    by_min = [[] for _ in range(n+1)]
    for s, defect in edges:
        if defect != -1 and defect != omit:
            continue
        first = (s & -s).bit_length()
        count = 0
        if s & (s-1) == 0:
            count = 1
        else:
            for a in by_min[first]:
                if a & s == a:
                    b = a ^ s
                    if b in counts:
                        count += counts[a]*counts[b]
        if count:
            counts[s] = count
            by_min[first].append(s)
    root = (1 << n)-2
    return counts.get(root, 0)


def displays(cols, lengths):
    # Use the canonical transition between the two spines at a bridge.
    n = len(cols[0])
    groups = []
    i = 0
    for d in [*lengths, 1]:
        groups.append((i, i+1, list(range(i+2, i+2+d))))
        i += d+2

    def join(seq):
        item = seq[0]
        for t in seq[1:]:
            item = item, t
        return item

    left = [0, 1]
    right = [1]
    for j, (a, b, z) in enumerate(groups[:-1]):
        u, v, w = groups[j+1]
        left.extend([(join(z), u), v])
        right.extend([v, (a, join(z))])
    right.extend([n-3, n-1])
    yield join(right), [0, 1]
    for j, (a, b, z) in enumerate(groups[:-1]):
        prefix, suffix = left[:2*j+2], right[2*j+3:]
        guard = groups[j+1][1]
        for t in range(len(z)):
            before = [join(z[:t])] if t else []
            yield join(prefix+before+[guard, join(z[t:])]+suffix), [z[t]] + ([a] if j and not t else [])
        yield join(prefix+[join(z), guard]+suffix), [guard]
    yield join(left+[n-1]), [n-3, n-1]


def witness(tree, columns, omit, holes):
    n = len(columns[0])
    pairs = []

    def visit(t):
        if type(t) is int:
            return t
        x, y = map(visit, t)
        pairs.append([x, y])
        return n + len(pairs) - 1

    root = visit(tree)
    assert root == 2*n-2
    assert sorted(v for pair in pairs for v in pair) == list(range(root))
    assert all(max(pair) < n+i for i, pair in enumerate(pairs))

    # Fitch sets, followed by a top-down choice of one optimal labeling.
    internals = bytearray()
    retained = [(j, None) for j in range(len(columns)) if j != omit]
    for j, hole in retained + [(omit, x) for x in holes]:
        col = columns[j]
        masks = [1 << (v-1) for v in col]
        if hole is not None:
            masks[hole] = 127
        for x, y in pairs:
            a, b = masks[x], masks[y]
            masks.append((a & b) or (a | b))
        labels = bytearray(root+1)
        labels[root] = masks[root].bit_length()
        for i in range(root, n-1, -1):
            p = labels[i]
            for x in pairs[i-n]:
                labels[x] = p if masks[x] & (1 << (p-1)) else masks[x].bit_length()
        expected = col.copy()
        if hole is not None:
            expected[hole] = labels[hole]
            assert expected[hole] != col[hole] and set(expected) == set(col)
        assert list(labels[:n]) == expected
        # Removing edges that change label leaves one component per state.
        changes = sum(labels[n+i] != labels[v]
                      for i, pair in enumerate(pairs) for v in pair)
        assert changes == len(set(col))-1
        if hole is None:
            internals.extend(labels[n:])
    return pairs, internals


def decode(cols):
    freq = Counter(max(Counter(c).values()) for c in cols if len(set(c)) == 7)
    n = len(cols[0])
    return sorted(n-size-5 for size, multiplicity in freq.items() if multiplicity >= 2)


def lengths_for(word):
    q = len(word)//2
    assert len(word) == 2*q and word.count(2) == word.count(1) == q
    return [1] + word + [1]*(5*q//2+4)


def family(word):
    lengths = lengths_for(word)
    cols = build(lengths)
    assert decode(cols) == [sum(x+2 for x in lengths[:j])
                            for j,d in enumerate(lengths) if d == 2]
    return cols


def check(word):
    cols = family(word)
    n = len(cols[0])
    assert all(len(c) == n and 1 <= min(c) <= max(c) <= 7 for c in cols)
    edges = sorted(splits(cols), key=lambda e: e[0].bit_count())
    assert solve(n, edges, -1) == 0
    counts, trees = [], []
    data = bytearray()
    fixed = []
    for j, (tree, holes) in enumerate(displays(cols, lengths_for(word))):
        count = solve(n, edges, j)
        assert count > 0
        counts.append(count)
        pairs, labels = witness(tree, cols, j, holes)
        fixed.extend(holes)
        trees.append(pairs)
        data.extend(labels)
    assert len(trees) == len(cols) and sorted(fixed) == list(range(n))
    return counts, trees, data


if __name__ == "__main__":
    import base64
    import zlib
    from itertools import combinations
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    for q in range(1, 5):
        seen = set()
        for twos in combinations(range(2*q), q):
            word = [1 + (j in twos) for j in range(2*q)]
            cols = family(word)
            code = tuple(decode(cols))
            assert code not in seen
            seen.add(code)
            if q <= 2:
                check(word)

    word = [1, 2, 2, 1, 2, 1]*6
    cols = family(word)
    counts, trees, data = check(word)
    k = len(cols)
    print("Taxa", len(cols[0]), "characters", k, "tree counts", sorted(Counter(counts).items()))
    def pack(raw):
        return base64.b64encode(zlib.compress(raw, 6)).decode("ascii")
    cert = dict(matrix=list(zip(*cols)), counts=counts,
                trees=pack(json.dumps(trees, separators=(",", ":")).encode("ascii")),
                labels=pack(data))
    print(json.dumps(cert, separators=(",", ":")))
    print(json.dumps({"interval": [str(k), str(k)]}))
