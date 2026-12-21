"""Eight-taxon checks for four-state perfect phylogeny. Python 3.10+."""
from functools import cache
from itertools import combinations, combinations_with_replacement, product
import json

N = 8
X = (1 << N) - 1
ROOT = X - 1  # reference leaf 0 is the outgroup


def bits(mask):
    while mask:
        yield mask & -mask
        mask &= mask - 1


@cache
def trees(s):
    """Enumerate all rooted binary trees on s as nested pairs and split sets."""
    if (s & (s - 1)) == 0:
        return [(s, ())]
    sub = s & (s - 1)
    a = sub
    out = []
    while a:
        for (u, p), (v, q) in product(trees(a), trees(s ^ a)):
            out.append(((u, v), p + q + (() if s == ROOT else (s,))))
        a = (a - 1) & sub
    return out


def partitions(s, cap):
    if not s:
        yield ()
    elif cap:
        b = s
        while b:
            if b & (s & -s):
                for rest in partitions(s ^ b, cap - 1):
                    yield (b,) + rest
            b = (b - 1) & s


def rejects(part, cut):
    return sum(bool(b & cut and b & ~cut) for b in part) >= 2


def has_large_cover(rows, need):
    # A cover is minimal iff every chosen column still has a private hit.
    if len(rows) < need:
        return False
    cols = 0
    for row in rows:
        cols |= row
    patterns = {sum(1 << j for j, r in enumerate(rows) if r & b)
                for b in bits(cols)}
    all_rows = (1 << len(rows)) - 1
    patterns.discard(all_rows)
    by_row = {j: {s for s in patterns if s & j} for j in bits(all_rows)}

    def search(open_rows, candidates, private):
        if open_rows.bit_count() + len(private) < need:
            return False
        if not open_rows:
            return True
        options = min((by_row[j] & candidates for j in bits(open_rows)), key=len)
        for s in options:
            candidates.remove(s)
            new = [m & ~s for m in private]
            if 0 not in new and search(open_rows & ~s, candidates.copy(),
                                       new + [open_rows & s]):
                return True
        return False

    return search(all_rows, patterns, [])


def eight():
    pp = list(partitions(X, 4))
    tt = trees(ROOT)
    assert len(tt) == 10395 and len(pp) == 2795
    assert len({tuple(sorted(t)) for _, t in tt}) == len(tt)
    assert len({tuple(sorted(p)) for p in pp}) == len(pp)
    cuts = {s for _, t in tt for s in t}
    bad = {s: sum(1 << j for j, p in enumerate(pp) if rejects(p, s)) for s in cuts}
    failed = []
    for _, t in tt:
        mask = 0
        for s in t:
            mask |= bad[s]
        failed.append(mask)
    trials = controls = 0
    profiles = set()
    for pivot, p in enumerate(pp):
        sizes = tuple(sorted((b.bit_count() for b in p), reverse=True))
        if len(sizes) < 2 or sizes[1] < 2:
            continue
        if sizes in profiles or p[0].bit_count() != sizes[0]:
            continue
        profiles.add(sizes)
        color = {t: str(i) for i, b in enumerate(p) for t in bits(b)}

        def code(tree):
            if isinstance(tree, int):
                return color[tree]
            a, b = sorted(map(code, tree))
            return '(' + a + b + ')'

        targets, refs = [], {}
        for (tree, _), f in zip(tt, failed):
            if f & (1 << pivot):
                refs[code(tree)] = f
            else:
                targets.append(f)
        for base in refs.values():
            trials += 1
            rows = []
            for s in sorted({f & ~base for f in targets}, key=int.bit_count):
                if not any(s & r == r for r in rows):
                    rows.append(s)
            if has_large_cover(rows, 4 if len(p) < 4 else 5):
                raise RuntimeError((p, base))
            if len(p) == 4 and has_large_cover(rows, 4):
                controls += 1
    counts = len(tt), len(pp), len(profiles), trials, controls
    assert counts == (10395, 2795, 11, 7690, 1700)
    print("Eight-taxon checks passed", counts)



# Explicit trees, evaluated by vertex hulls for the checks on six leaves.
def generate(n):
    if n == 3:
        yield ((0, -1), (1, -1), (2, -1))
        return
    for old in generate(n - 1):
        v = 2 - n
        for i, (a, b) in enumerate(old):
            yield old[:i] + old[i+1:] + ((a, v), (v, b), (n-1, v))


def adjacency(edges):
    adj = {}
    for a, b in edges:
        adj.setdefault(a, set()).add(b)
        adj.setdefault(b, set()).add(a)
    return adj


def flood(adj, start, allowed):
    seen = {start}
    todo = [start]
    while todo:
        cur = todo.pop()
        for v in adj[cur] & allowed - seen:
            seen.add(v)
            todo.append(v)
    return seen


def find_path(adj, s, t, prev=None):
    if s == t:
        return {s}
    for v in adj[s]:
        if v != prev:
            tail = find_path(adj, v, t, s)
            if tail:
                return tail | {s}


def classes(column):
    return [frozenset(i for i, c in enumerate(column) if c == val)
            for val in sorted(set(column))]


class Tree:
    def __init__(self, edges, n):
        self.edges = edges
        self.adj = adj = adjacency(edges)
        leaves = set(range(n))
        self.paths = {(u, v): find_path(adj, u, v)
                      for u, v in product(leaves, repeat=2)}
        self.splits = {frozenset(flood(adj, u, adj.keys() - {v}) & leaves)
                       for edge in edges for u, v in (edge, edge[::-1])}
        assert len(self.splits) == 2 * len(edges)

    @cache
    def hull(self, block):
        u = next(iter(block))
        return set.union(*(self.paths[u, v] for v in block))

    @cache
    def displays(self, col):
        used = set()
        for b in classes(col):
            h = self.hull(b)
            if used & h:
                return False
            used.update(h)
        return True

    def labels(self, col):
        assert self.displays(col)
        lab = {v: col[next(iter(b))] for b in classes(col) for v in self.hull(b)}
        while len(lab) < len(self.adj):
            lab.update({v: lab[u] for u in sorted(lab) for v in self.adj[u] if v not in lab})
        for val in set(col):
            subset = {v for v in lab if lab[v] == val}
            assert subset == flood(self.adj, next(iter(subset)), subset)
        assert tuple(lab[i] for i in range(len(col))) == col
        return lab


@cache
def leaf_trees(n):
    t = [Tree(e, n) for e in generate(n)]
    assert len({frozenset(a.splits) for a in t}) == len(t)
    return t


def test_grid():
    cols = []
    for p, q in product(range(2), repeat=2):
        c = [3] * 3 + [4] * 3
        c[p:p+2] = [1, 1]
        c[3+q:5+q] = [2, 2]
        cols.append(tuple(c))
    cols.append((1, 3, 2, 1, 4, 2))
    ts = leaf_trees(6)
    assert not any(all(t.displays(c) for c in cols) for t in ts)
    res = dict(taxa=["A1", "A2", "A3", "B1", "B2", "B3"],
               matrix=list(zip(*cols)), deletion_trees=[],
               description="Vertices 0..5 denote taxa. Columns indexed from zero. "
                           "Each tree labels every vertex on the retained columns in order.")
    for j in range(len(cols)):
        kept = cols[:j] + cols[j+1:]
        valid = [t for t in ts if all(t.displays(c) for c in kept)]
        t = valid[0]
        labels = [t.labels(c) for c in kept]
        res["deletion_trees"].append(dict(
            omitted=j, edges=t.edges,
            labels={str(v): [d[v] for d in labels] for v in sorted(t.adj)},
            binary_displays=len(valid)))
    assert len(ts) == 105
    assert [t["binary_displays"] for t in res["deletion_trees"]] == [1,1,1,1,9]
    return res


def configurations():
    # 0 and 1 designate the two anchor sides. A pair is a distinguishing
    # column's reaches, in x,y order. None is type S with xy=0 and span=1.
    yield "I", (0, 1), (1, 0)
    yield "II", (0, 1), None
    yield "III", (0, 0), (1, 1)


def required(typ, side):
    return {i for i, s in enumerate(typ) if s == side} if typ else {1}


def allowed(typ, side):
    return required(typ, side) | {2, 3}


def cells(h, g, side):
    return [(side, u, v) for u, v in product(allowed(h, side), allowed(g, side))]


def seeds(h, g, side):
    for size in (1, 2):
        for rows in combinations(cells(h, g, side), size):
            if all(required(typ, side) <= {r[j] for r in rows}
                   for j, typ in enumerate((h, g), 1)):
                yield rows


def valid(rows):
    for j in (1, 2):
        for c in (2, 3):
            if len({r[0] for r in rows if r[j] == c}) > 1:
                return False
    return True


def analyze(rows, g):
    data = ((2, 0, 0), (3, 1, int(g is not None))) + rows
    shore = {i for i, r in enumerate(data) if r[0] == 0}
    columns = tuple(zip(*data))
    ts = [t for t in leaf_trees(len(data)) if all(t.displays(c) for c in columns)]
    freq = [sum(frozenset(shore | {i for i in (0, 1) if p & 1 << i}) in t.splits
                for t in ts) for p in range(4)]
    if not ((freq[0] and freq[3]) or (freq[1] and freq[2])):
        return
    assert len(ts) == 2 and len(data) == 6
    # The four sets are exactly the traces of h in the two sides.
    assert len(set((r[0], r[1]) for r in rows)) == 4
    for i in range(2, 6):
        hit = {0}
        for _ in range(6):
            for col in columns:
                for block in classes(col):
                    if i not in block and hit & block:
                        hit |= block
        assert hit == set(range(6)) - {i}
    return tuple(freq)


def test_seeds():
    for name, h, g in configurations():
        ns = passes = ext = 0
        for a, b in product(seeds(h, g, 0), seeds(h, g, 1)):
            rows = a + b
            if not valid(rows):
                continue
            ns += 1
            freq = analyze(rows, g)
            if not freq:
                continue
            assert freq == ((0, 1, 1, 0) if name == "III" else (1, 0, 0, 1))
            passes += 1
            for extra in cells(h, g, 0) + cells(h, g, 1):
                if extra not in rows and valid(rows + (extra,)):
                    ext += 1
                    assert not analyze(rows + (extra,), g)
        print(name, ns, "seeds,", passes, "pass,", ext, "extensions, 0 pass")
        assert (ns, passes, ext) == (16 if name == "III" else 85, 4, 16)


def corner_check(m):
    """Two-gap placement counts of section 5, with y private.

    Low two bits represent AA, AB. High two bits represent BA, BB.
    A mask describes the corners a column does not block.
    """
    def intersection(p):
        r = 15
        for c in p:
            r &= c
        return r

    def forced(mask):
        return sum(t for t in (3,12) if t & mask == t)

    def releases(mask):
        # If both cuts with the same x-side are unblocked, both work
        # by gluing, independently of any displayed cuts already known.
        return [s for s in range(1,16) if not s & ~mask and
                not forced(mask) & ~s]

    count = assignments = 0
    for p in combinations_with_replacement((15,14,13,11,7,9),m):
        definite = [j for j,c in enumerate(p) if c not in (15,9)]
        if not definite or forced(intersection(p)):
            continue
        choices = [releases(intersection(p[:j]+p[j+1:])) for j in range(m)]
        good = False
        for a in product(*choices):
            if any(sum(bool(s&t) for s in a)>3 for t in (3,12,5,10)):
                continue
            good = True
            assignments += 1
            keep = intersection(p)
            assert keep in (6,9)
            for h in definite:
                possible = 0
                for g in range(m):
                    if h == g or p[h]&p[g] != keep:
                        continue
                    present = 0
                    for j,s in enumerate(a):
                        if j not in (h,g):
                            present |= s
                    if present & keep == keep:
                        possible += 1
                assert possible >= m-4
        count += int(good)
    print("Corner test", m, count, assignments)
    return count, assignments


def validate_output(res):
    """Check all printed edges and vertex labels on decoding the witness."""
    rows = res["matrix"]
    assert len(rows)==len(res["taxa"])==6
    assert all(len(r)==5 and all(1<=x<=4 for x in r) for r in rows)
    trees_out = res["deletion_trees"]
    assert [t["omitted"] for t in trees_out] == list(range(5))
    for j,t in enumerate(trees_out):
        adj = adjacency(t["edges"])
        lab = {int(v):r for v,r in t["labels"].items()}
        assert len(t["edges"]) == len(lab)-1
        assert set(lab) == set(adj) == flood(adj,0,set(adj))
        assert {k for k in adj if len(adj[k]) == 1} == set(range(6))
        assert all(len(r)==4 and all(1<=x<=4 for x in r) for r in lab.values())
        for i in range(6):
            assert lab[i] == rows[i][:j]+rows[i][j+1:]
        for idx in range(4):
            for value in (1,2,3,4):
                nodes = {v for v,r in lab.items() if r[idx]==value}
                assert nodes and nodes == flood(adj, min(nodes), nodes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    eight()
    assert corner_check(5) == (48,1640)
    assert corner_check(6) == (52,1040)
    test_seeds()
    witness = json.dumps(test_grid(),separators=(",",":"))
    validate_output(json.loads(witness))
    print(witness)
    print(json.dumps({"interval":["5","5"]}))
