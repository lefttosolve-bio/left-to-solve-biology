"""Exact transfer and gap insertion bounds for the square lattice."""

import json
from fractions import Fraction as F
from math import prod
from collections import Counter
import sys
import resource
import time
import os

if not __debug__:
    raise SystemExit(1)

for var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[var] = "1"

start_ns = time.monotonic_ns()
import numpy as np


def log(*args):
    print(
        (time.monotonic_ns() - start_ns) // 10**6,
        "ms",
        resource.getrusage(0).ru_maxrss,
        "KiB peak",
        *args,
        file=sys.stderr,
        flush=True,
    )


C = F("4.00253176")
L = F("4.00253176000338")
R = F("3.94")
LOW_WIDTH = 13


def canon(s):
    labels = {0: 0}
    return tuple(labels.setdefault(t, len(labels)) for t in s)


def transfer(w):
    # k old sites followed by w-k new sites (left padded).
    ids = {}
    nodes = []

    def add(k, s):
        if (k, s) not in ids:
            ids[k, s] = len(nodes)
            nodes.append((k, s))
        return ids[k, s]

    def survives(s, m):
        return not set(s[:m]).difference((0,) + s[m:])

    def starts(s):
        for i in range(w):
            if not survives(s, i):
                break
            yield add(w - i, canon(s[i:] + (0,) * i))

    add(0, (1,) * w)
    graph = []
    for k, s in nodes:
        active = any(s[k:])
        # End this row and choose the next start, or stay on this row.
        end = ()
        if active and s[-1] and survives(s, k):
            end = tuple(starts((0,) * k + s[k:]))
        no = yes = -1
        if active and survives(s, 1):
            no = add(max(k - 1, 0), canon(s[1:] + (0,)))
        below = s[0] if k else 0
        left = s[-1] if active else 0
        label = left or below or w + 1
        if k or survives(s, 1) or s[0] == left:
            new = tuple(label if below and t == below else t for t in s[1:])
            yes = add(max(k - 1, 0), canon(new + (label,)))
        graph.append((no, yes, end))
    return graph


def core_bound():
    g = transfer(LOW_WIDTH)
    n = len(g)
    p, q = R.numerator, R.denominator
    # -1 denotes the final, permanently zero rejection slot.
    no = np.fromiter((i for i, j, t in g), np.intp, n)
    yes = np.fromiter((j for i, j, t in g), np.intp, n)
    pos = np.fromiter((k for k, (_, _, t) in enumerate(g) if t), np.intp)
    counts = np.fromiter((len(t) for _, _, t in g if t), np.intp)
    offsets = counts.cumsum() - counts
    arcs = np.fromiter((v0 for _, _, t in g for v0 in t), np.intp)
    assert len(arcs) == int(counts.sum()) and counts.max() <= LOW_WIDTH
    x = np.full(n + 1, 10**13, np.int64)
    x[-1] = 0
    for _ in range(115):
        bound = int(x.max())
        assert (LOW_WIDTH + 2) * bound < 2**63 and q * bound + p < 2**63
        y = x[no] + (x[yes] * q + p - 1) // p
        y[pos] += np.add.reduceat(x[arcs], offsets)
        x[:-1] = y
    # Independently check every proposed coordinate in Python integers.
    x = x.tolist()
    assert min(x) >= 0 and x[-1] == 0
    slack = 10**30
    for h, (i, j, t) in enumerate(g):
        gap = p * (x[h] - x[i] - sum(x[k] for k in t)) - q * x[j]
        assert gap >= p * len(t)
        if t:
            slack = min(slack, gap // (p * len(t)))
    core = -(-x[0] // slack)
    log("row transfer", n, "states, core bound", core)
    return core


def lower_bound():
    core = core_bound()
    assert core > 0
    z = 1 / R
    row = (
        z
        + z * z * sum((1 + z) ** j for j in range(53))
        + z * z * (1 + z) ** 52 * z / (1 - z)
    )
    side = (
        z
        + z * z * sum((1 + z) ** j for j in range(38))
        + z * z * (1 + z) ** 37 * z / (1 - z)
    )
    chunk = (1 + z) ** 24 * (51 + 27**2 * (row + side * side * core))
    m = 3271
    assert LOW_WIDTH == 27 - 14 and 1 < R < C < L
    assert 14 * chunk * R**m < C**m
    w = [F(3, 4) * L ** (d - 14) for d in range(1, 15)]
    assert sum(w) <= 1
    assert all(weight / L**d == w[-1] / L**14 for d, weight in enumerate(w, 1))
    assert 1 + w[-1] / L**14 > (L / C) ** m
    assert L > F("4.00253176000268")


def check_chunk(segment, height, width, cutoff, graph):
    margin = width - (width + 1) // 2 - 1
    core = [u for u in segment if segment[0] + margin <= u <= segment[-1] - margin]
    if not core:
        assert segment[-1] - segment[0] + 1 <= 2 * margin + width
        return 0
    blocks = []
    for u in core:
        if not blocks or height[u] != height[blocks[-1][-1]]:
            blocks.append([])
        blocks[-1].append(u)
    for row in blocks:
        assert all(u in row for u in range(row[0] + width, row[-1] - width + 1))
    if len(blocks) > 1:
        for row in (blocks[0], [-u for u in reversed(blocks[-1])]):
            assert all(u in row for u in range(row[0] + width, row[-1] - margin + 1))
    state = 0
    for a, b in zip(blocks, blocks[1:]):
        d = b[0] - a[-1]
        assert height[b[0]] == height[a[-1]] + 1 and cutoff < d <= width
        state = graph[state][2][d - cutoff - 1]
        if b is not blocks[-1]:
            for u in range(b[0], b[-1] + 1):
                state = graph[state][int(u in b)]
                assert state >= 0
    return max(0, len(blocks) - 2)


def check_lift(s, width, graph):
    h = {0: 0}
    queue = [0]
    for u in queue:
        for d in (-width, -1, 1, width):
            v0 = u + d
            if v0 in s and v0 not in h:
                h[v0] = h[u] + (d if abs(d) == width else 0) // width
                queue.append(v0)
    assert set(h) == s
    t = sorted(s)
    gaps = [(a, b) for a, b in zip(t, t[1:]) if h[a] != h[b]]
    if graph:
        cutoff = (width + 1) // 2
        ends = [0] + [t.index(b) for a, b in gaps if b - a <= cutoff] + [len(t)]
        moves = sum(
            check_chunk(t[i:j], h, width, cutoff, graph) for i, j in zip(ends, ends[1:])
        )
    else:
        moves = 0
    for mask in range(1 << len(gaps)):
        lengths = []
        out = {(u, h[u]) for u in t}
        for k, (a, b) in enumerate(gaps):
            if mask >> k & 1:
                lengths.append(b - a)
                out.update((u, h[a]) for u in range(a + 1, b + 1))
        seen = set()
        dupe = set()
        for u, _ in out:
            if u in seen:
                dupe.add(u)
            seen.add(u)
        assert len(dupe) == len(lengths)
        for u, d in zip(sorted(dupe), lengths):
            (y,) = [j for i, j in out if i == u - d]
            for i in range(u - d + 1, u + 1):
                out.remove((i, y))
        assert out == set(h.items())
    return moves, 1 << len(gaps)


def small_lifts():
    for width, target in ((3, 19045), (5, 35391), (27, 37036)):
        animals = {frozenset([0])}
        graph = transfer(width // 2) if width < 27 else None
        checks = moves = 0
        for n in range(1, 9):
            nxt = set()
            for s in animals:
                m, t = check_lift(s, width, graph)
                moves += m
                checks += t
                if n < 8:
                    for u in s:
                        for d in (-width, -1, 1, width):
                            if u + d not in s:
                                a = s | {u + d}
                                nxt.add(frozenset(i - min(a) for i in a))
            animals = nxt
        assert checks == target
        if graph:
            assert moves > 0


# Packed geometry adapted from TheBeems (#400) and mrcoven94-2 (#478).
_U = np.uint64
_LOW = _U(0x1111111111111111)
_REJECT = _U(2**64 - 1)
_END = _U(2**64 - 2)
_CHUNK = 131072
_FIRST = np.zeros(67, dtype=np.uint64)
_residues = [pow(16, row, 67) for row in range(16)]
if len(set(_residues)) != 16 or 0 in _residues:
    raise ArithmeticError("ambiguous first-row lookup")
_FIRST[_residues] = np.arange(16, dtype=np.uint64)


def _same(words, label):
    """Mark the low bit of each nibble with the given label."""
    difference = words ^ (_LOW * label)
    pairs = difference | (difference >> _U(1))
    return _LOW & ~(pairs | (pairs >> _U(2)))


def _forget(rest, label, continued=False):
    """Repair the label after deleting frontier sites, or record closure."""
    matches = _same(rest, label)
    first = np.maximum(_U(1), _FIRST[(matches & (_U(0) - matches)) % _U(67)])
    relabeled = rest ^ (matches * (label ^ first))
    closed = np.where((rest != 0) | continued, _REJECT, _END)
    return np.where(label == 0, rest, np.where(matches == 0, closed, relabeled))


def _cell(words, row, occupied):
    shift = _U(4 * row)
    field = _U(15) << shift
    left = (words >> shift) & _U(15)
    if not occupied:
        return _forget(words & ~field, left)
    below = (words >> _U(4 * (row - 1))) & _U(15)
    small = np.minimum(left, below)
    large = np.maximum(left, below)
    merged = words ^ (_same(words, large) * (large ^ small))
    joined = np.where(small != 0, merged, words)
    label = np.where(small != 0, small, np.where(large != 0, large, _U(row)))
    return (joined & ~field) | (label << shift)


def _update(words, width, layer, choice):
    if layer == 0:
        pair = _U((choice & 1) | ((choice & 2) << 3))
        old_pair = words & _U(255)
        removed = (old_pair != 0) & ((old_pair & pair) == 0)
        result = _forget(words & ~_U(255), removed.astype(np.uint64), pair != 0)
        return np.where(result < _END, result | pair, result)
    if layer < width - 3:
        return _cell(words, layer + 1, choice != 0)

    middle = _cell(words, width - 2, (choice & 2) != 0)
    result = _cell(middle, width - 1, (choice & 1) != 0)
    result[middle == _REJECT] = _REJECT
    result[middle == _END] = _REJECT if choice & 1 else _END
    if choice == 0:
        result[words == 0] = _REJECT
    return result


def _partitions(run_count):
    """Enumerate noncrossing partitions as indices of first runs."""

    def visit(prefix, exposed):
        if len(prefix) == run_count:
            yield prefix
            return
        fresh = len(prefix)
        yield from visit(prefix + (fresh,), exposed + (fresh,))
        for i, first_run in enumerate(exposed):
            yield from visit(prefix + (first_run,), exposed[: i + 1])

    return np.array(list(visit((), ())), dtype=np.intp)


def _initial(width):
    # Consecutive occupied sites form a run. At the column boundary, all
    # runs in one component constitute one block of a noncrossing partition.
    groups = [[] for _ in range((width + 1) // 2 + 1)]
    for occupancy in range(1, 1 << width):
        starts = []
        fields = []
        while occupancy:
            row = (occupancy & -occupancy).bit_length() - 1
            tail = occupancy >> row
            length = ((tail + 1) & ~tail).bit_length() - 1
            starts.append(max(1, row))
            fields.append(((1 << (4 * length)) - 1) // 15 << (4 * row))
            occupancy ^= ((1 << length) - 1) << row
        groups[len(starts)].append((starts, fields))

    sections = [np.zeros(1, dtype=np.uint64)]
    for run_count, group in enumerate(groups[1:], 1):
        packed = np.asarray(group, dtype=np.uint64)
        starts, fields = packed[:, 0], packed[:, 1]
        blocks = _partitions(run_count)
        words = np.zeros((len(group), len(blocks)), dtype=np.uint64)
        for run in range(run_count):
            words |= starts[:, blocks[:, run]] * fields[:, run, None]
        sections.append(words.ravel())
    initial = np.concatenate(sections)
    initial.sort()
    return initial


def _image_set(images):
    words = images.flatten()
    words.sort()
    words = words[: np.searchsorted(words, _END)]
    distinct = np.ones(len(words), dtype=np.bool_)
    distinct[1:] = words[1:] != words[:-1]
    return words[distinct]


def _indices(images, new):
    indices = np.full(len(images), -2, dtype=np.int32)
    for start in range(0, len(images), _CHUNK):
        words = images[start : start + _CHUNK]
        active = words < _END
        keys = words[active]
        targets = np.searchsorted(new, keys)
        if np.any(targets >= len(new)) or np.any(new[targets] != keys):
            raise ValueError(f"unlisted frontier in source chunk starting at {start}")
        chunk = indices[start : start + _CHUNK]
        chunk[active] = targets
        chunk[words == _END] = -1
    return indices


def geometry(W):
    """Yield (old, new, arcs) at each layer in one width-W cycle.

    The word arrays are sorted uint64. For each occupancy option, its int32
    array gives the destination index at each source, or -1 / -2 for
    termination / rejection. On either seam pair the option is s + 2*p.
    """
    if not 4 <= W <= 16:
        raise ValueError("the packed strip width must be between 4 and 16")
    initial = old = _initial(W)
    for layer in range(W - 2):
        pair = layer in (0, W - 3)
        images = np.empty((4 if pair else 2, len(old)), dtype=np.uint64)
        for choice, image in enumerate(images):
            for start in range(0, len(old), _CHUNK):
                stop = start + _CHUNK
                image[start:stop] = _update(old[start:stop], W, layer, choice)
        new = initial if layer == W - 3 else _image_set(images)
        if len(new) > np.iinfo(np.int32).max:
            raise OverflowError("frontier count exceeds signed index range")
        arcs = [_indices(image, new) for image in images]
        del images, image
        yield old, new, arcs
        old = new


W = 16
D = W - 1


# All parameters are integers in units of 10^-7, except the explicit
# rational seam charge, run normalization and final bound below.
def units(*values):
    return [F(k, 10**7) for k in values]


a, g, e, b = units(13000243, 3491063, 4111809, 2911540)
pr = units(
    10000000, 7720000, 7820000, 8860000, 9509493, 8554179, 7790000, 4740000, 7930000
)
discount = F(9296457, 10**7)
t = F(782, 1000)
zhalf = units(2672568, 2427533, 2374036, 2345332, 2329495, 2320700, 2319210)
hhalf = units(8930000, 9690000, 10040000, 10220000, 10310000, 10360000, 10380000)
vhalf = units(9490000, 10050000, 10360000, 10520000, 10610000, 10650000, 10670000)
z = [F(1), *zhalf, *reversed(zhalf)]
h = [F(1), *hhalf, *reversed(hhalf)]
v = [F(1), t, *vhalf, *reversed(vhalf[:-1]), t]
c1, c2 = pr[7] / pr[1], pr[7] / pr[2]


def allows(i, u):
    if i >= 6:
        return u not in (1, 2)
    if i in (1, 2):
        return u == 0 or (u > 2 and not (i & (u - 2)))
    return i == 0 or u not in (1, 2) or not ((i - 2) & u)


def partitions(n, prefix=(), exposed=()):
    if len(prefix) == n:
        yield prefix
        return
    fresh = len(prefix)
    yield from partitions(n, prefix + (fresh,), exposed + (fresh,))
    for i, r in enumerate(exposed):
        yield from partitions(n, prefix + (r,), exposed[: i + 1])


def initial(width):
    yield 0
    for mask in range(1, 1 << width):
        runs = []
        while mask:
            r = (mask & -mask).bit_length() - 1
            m = mask >> r
            size = ((m + 1) & ~m).bit_length() - 1
            runs.append((max(1, r), ((16**size - 1) // 15) << (4 * r)))
            mask ^= (2**size - 1) << r
        for part in partitions(len(runs)):
            yield sum(runs[k][0] * field for k, (_, field) in zip(part, runs))


def move(word, width, layer, option):
    # -1 accepts, -2 rejects.  Relabel after losing a representative.
    def forget(x, label):
        if not label:
            return x
        mask = same(x, label)
        if not mask:
            return -2 if x else -1
        first = max(1, ((mask & -mask).bit_length() - 1) // 4)
        return x ^ (mask * (label ^ first))

    def same(x, label):
        unit = (16**width - 1) // 15
        diff = x ^ (unit * label)
        bits = diff | (diff >> 1)
        return unit & ~(bits | (bits >> 2))

    def cell(x, r, occupied):
        shift = 4 * r
        old = x >> shift & 15
        x &= ~(15 << shift)
        if not occupied:
            return forget(x, old)
        below = x >> (shift - 4) & 15
        if old and below and old != below:
            x ^= same(x, max(old, below)) * (old ^ below)
            old = min(old, below)
        return x | ((old or below or r) << shift)

    if layer == 0:
        pair = (option & 1) | ((option & 2) << 3)
        x = word & ~255
        if word & 255 and not (word & pair):
            x = forget(x, 1)
            if x < 0:
                return -2 if pair else x
        return x | pair
    if layer < width - 3:
        return cell(word, layer + 1, option)
    if word == option == 0:
        return -2
    x = cell(word, width - 2, option & 2)
    if x < 0:
        return -2 if option & 1 else x
    return cell(x, width - 1, option & 1)


def groups(words, j):
    assert len(words) < 2**26

    def occ(r):
        return ((words >> (4 * r) & 15) != 0).astype(np.int8)

    status = 2 * occ(0) + occ(D)
    if j == 0:
        sub = occ(1)
    elif j == D - 2:
        sub = 2 * occ(D - 2) + occ(D - 1)
    else:
        sub = 2 * occ(j) + occ(j + 1)
    key = 4 * status + sub
    order = key.argsort(kind="stable").astype(np.int32)
    edges = np.r_[0, np.bincount(key, minlength=16).cumsum()]
    rank = np.empty(len(words), np.int32)
    sizes = []
    for k in range(4):
        n = int(edges[4 * k + 4] - edges[4 * k])
        rank[order[edges[4 * k] : edges[4 * k + 4]]] = np.arange(n, dtype=np.int32)
        sizes.append(n)
    assert rank[0] == 0 and words[0] == 0 and len(words) < 2**26
    return sizes, rank, order, edges, status


def flags(occupied):
    return (3, 4) if occupied else (0, 1, 2)


def sizes_of(counts):
    return {
        (u, w): n
        for s, n in enumerate(counts)
        for u in flags(s // 2)
        for w in flags(s % 2)
    }


def graph():
    layers = []
    src = initial = None
    for j, (old, new, arcs) in enumerate(geometry(W)):
        if not j:
            initial = src = groups(old, 0)
        dst = initial if j == D - 2 else groups(new, j + 1)
        n, _, order, edges, _ = src
        m, rank, _, _, status = dst
        pieces = []
        for s in range(4):
            for r in range(4):
                i = 4 * s + r
                if edges[i] == edges[i + 1]:
                    continue
                offset = edges[4 * s]
                sl = slice(int(edges[i] - offset), int(edges[i + 1] - offset))
                ix = order[edges[i] : edges[i + 1]]
                for o, arc in enumerate(arcs):
                    dest = (
                        2 * (o % 2) + s % 2
                        if not j
                        else s // 2 * 2 + o % 2
                        if j == D - 2
                        else s
                    )
                    raw = arc[ix]
                    assert np.all((raw < 0) | (status[raw] == dest))
                    links = rank[raw]
                    links[raw < 0] = m[dest] - 1 - raw[raw < 0]
                    assert links.min() >= 0 and links.max() <= m[dest] + 1
                    pieces.append((s, r, sl, o, links))
        layers.append((j, sizes_of(n), sizes_of(m), pieces))
        src = dst
    log("graph", [sum(p[1].values()) for p in layers])
    return layers


def common(o, r):
    return z[o // 2] * (h[1] if (o // 2 and r % 2) else 1) * (t if o == 3 else 1)


def ordinary(old, o, r):
    # 3 contributes only to a singleton. 4 admits every length.
    # The two paths share an occupied geometry but have different prices.
    if not o % 2:
        mask = r % 2 + 2 * (o // 2)
        yield (
            (0, pr[mask + 2] ** 2 if mask else 1)
            if old == 2
            else ((0, 2, 0, 1, 1)[old], 1)
        )
    elif old == 4:
        yield 4, e
    elif old < 3:
        fee = a * (pr[old] * pr[4 + 2 * old] if old else 1)
        yield 3, fee * ((discount**2 if old else 1) - g / e)
        yield 4, fee * g / e


def weights(j, r, o, u, w):
    if j == 0:
        for k, f in ordinary(u, o, r):
            yield (k, w), common(o, r) * f
    elif j == D - 2:
        for k, f in ordinary(w, o, r):
            yield (u, k), common(o, r) * (v[D - 1] if o // 2 and r // 2 else 1) * f
    else:
        yield (
            (u, w),
            z[j + 1] * (h[j + 1] if r % 2 else 1) * (v[j + 1] if r // 2 else 1)
            if o
            else F(1),
        )


BITS = 24
ONE = 1 << BITS


def ceilrat(r):
    return -(-r.numerator // r.denominator)


def coef(r):
    assert isinstance(r, F) and 0 <= r <= 2
    return ceilrat(ONE * r)


def times(x, k):
    assert 0 <= k <= 2 * ONE
    if k == ONE:
        return x
    if int(x.max(initial=0)) * k < 2**64 - ONE:
        # The unsigned product including the ceiling offset fits.
        val = x.view(np.uint64) * k
        val += ONE - 1
        val >>= BITS
        return val.view(np.int64)
    return (x >> BITS) * k + (((x & (ONE - 1)) * k + (ONE - 1)) >> BITS)


def prepare(layer, only=None):
    j, n, m, pieces = layer
    entries = []
    for s, r, sl, o, links in pieces:
        for u in flags(s // 2):
            if only is not None and u != only:
                continue
            for w in flags(s % 2):
                for key, price in weights(j, r, o, u, w):
                    entries.append(((u, w), sl, key, links, coef(price)))
    if only is not None:
        n = {k: i for k, i in n.items() if k[0] == only}
        m = {k: i for k, i in m.items() if k[0] == only}
    return n, m, entries


def blank(n):
    return {k: np.zeros(size + 2, np.int64) for k, size in n.items()}


def safe(x, forward=False):
    assert all(len(a) < 2**27 for a in x.values())
    assert all(
        a.dtype == np.int64 and a.min() >= 0 and a.max() < 2**58 for a in x.values()
    )
    if forward:
        assert sum(len(a) + int((a >> 24).sum()) for a in x.values()) < 2**35


def apply(op, x, forward, unit):
    n, m, entries = op
    assert unit in (FUNIT, GUNIT)
    safe(x if forward else {k: x[k] for k in {e[2] for e in entries}}, forward)
    if not forward:
        for a0 in x.values():
            a0[-2:] = (unit, 0)
    y = blank(m if forward else n)
    for key, sl, dest, links, k in entries:
        assert 0 <= k <= 2 * ONE
        if forward:
            val = x[key][sl]
            if k != ONE:
                val = times(val, k)
            np.add.at(y[dest], links, val)
        else:
            val = np.take(x[dest], links, mode="clip")
            if k != ONE:
                val = times(val, k)
            y[key][sl] += val
    for a0 in y.values():
        a0[-2:] = 0
    return y


FUNIT = 1 << 45
GUNIT = 1 << 34


def dominate(path, forward, iterations=19):
    unit = FUNIT if forward else GUNIT
    route = path if forward else [path[0]] + path[:0:-1]
    sizes = route[0][0 if forward else 1]
    x = blank(sizes)
    coefs = (
        [-1146729380, 5308589430, -8069121339, 4007261289]
        if forward
        else [-1136621226, 5256899037, -7992978774, 3972700963]
    )
    acc = blank(sizes)
    for step in range(iterations):
        for op in route:
            x = apply(op, x, forward, unit)
        for key, arr in x.items():
            assert 0 <= arr.min() and arr.max() < 2**51
            arr[:-2] += (arr[:-2] * 7 + 199999) // 200000 + (10556 if forward else 688)
        if forward:
            x[0, 0][0] += unit
        if step >= iterations - 4:
            for key in sizes:
                # Floor the signed product divided by 10**8 without forming it.
                k = coefs[step - iterations + 4]
                assert abs(k) < 81 * 10**8 and x[key].max() < 2**52
                acc[key] += (x[key] // 100000000) * k + (
                    x[key] % 100000000
                ) * k // 100000000
        if step % 5 == 4:
            log("iterate", forward, step + 1)
    del x, arr
    guess = acc
    safe(guess, forward)
    y = guess
    for op in route:
        y = apply(op, y, forward, unit)
    if forward:
        y[0, 0][0] += unit
    slack = min(int((guess[k][:-2] - y[k][:-2]).min()) for k in sizes)
    log("checked", forward, slack, max(int(arr.max()) for arr in guess.values()))
    assert slack >= 0
    return guess


def restrict(n, u):
    return {key: m for key, m in n.items() if key[0] == u}


def bottom(layer, kind, i=0, j=0):
    # i is the gap history before a start, or the number of vacancies
    # already processed after the mark. j is the test on this end.
    _, n, m, pieces = layer
    entries = []
    if kind == "start":
        m = restrict(m, 3)
    if kind == "more":
        n, m = restrict(n, 3), restrict(m, 3)
    if kind == "end":
        n = restrict(n, i or 3)
    for s, r, sl, o, links in pieces:
        for u in flags(s // 2):
            if kind == "start":
                if u != i or not o % 2:
                    continue
                if j == 7 and o // 2:
                    continue
                adjustment = c2 if j == 3 else 1
                moves = [(3, pr[i] * adjustment)]
            if kind == "more":
                if u != 3 or not o % 2:
                    continue
                moves = [(3, b / e)]
            if kind == "end":
                if u != (i or 3):
                    continue
                if o % 2:
                    if not i or not allows(j, i):
                        continue
                    moves = [
                        (3, a * (pr[7] if j == 3 else pr[i]) * (discount**2 - g / e)),
                        (4, a * (pr[7] if j == 3 else pr[i]) * g / e),
                    ]
                else:
                    mask = r + 2 * (o // 2)
                    if i == 2 and not allows(j, 2 + mask if mask else 0):
                        continue
                    if j == 7 and i < 2 and o // 2:
                        continue
                    factor = (
                        (c1 if o // 2 or r else 1) * (t if o // 2 else 1)
                        if j == 6 and i == 1
                        else t
                        if j == 8 and i == 2 and o // 2
                        else c2
                        if j == 8 and i == 1 and o // 2
                        else 1
                    )
                    moves = [((i + 1) % 3, factor)]
            for w in flags(s % 2):
                for d0, f in moves:
                    entries.append(((u, w), sl, (d0, w), links, coef(f * common(o, r))))
    return n, m, entries


def compact(x):
    return np.concatenate([x[k][:-2] for k in sorted(x)])


def starts(layer, path, x):
    def start(y, i=0, j=0):
        return compact(apply(bottom(layer, "start", i, j), y, True, FUNIT))

    wide, one, two = (start(x, i) for i in range(3))
    ans = np.empty((9, len(wide)), np.uint32)
    extra = [{} for _ in range((len(wide) + BLOCK - 1) // BLOCK)]

    def save(i, values):
        assert values.min() >= 0 and values.max() < 2**48
        ans[i] = values & (2**32 - 1)
        for b0, block in enumerate(extra):
            a0 = values[b0 * BLOCK : (b0 + 1) * BLOCK]
            idx = np.flatnonzero(a0 >= 2**32)
            if idx.size:
                block[i] = idx, a0[idx]

    save(0, wide + one + two)
    save(3, wide + start(x, 2, 3))
    save(4, wide + one)
    save(5, wide)

    del wide, one, two
    _, n, m, pieces = layer

    def vac(y, bits, rebate=None):
        # One column with a seam vacancy. Optionally discount an adjacent one.
        filtered = [p for p in pieces if p[3] in bits]
        n0, m0, ops = prepare((0, n, m, filtered))
        if rebate:
            ops = []
            for piece in filtered:
                if rebate == "edge":
                    factor = t if piece[3] == 2 else 1
                elif rebate == "either":
                    factor = c1 if piece[1] or piece[3] else 1
                else:
                    assert rebate == "second"
                    factor = c2 if piece[3] == 2 else 1
                for key, sl, dst, links, k in prepare((0, n, m, [piece]))[2]:
                    ops.append((key, sl, dst, links, ceilrat(k * factor)))
        for n1, m1, moves in [(n0, m0, ops), *path[1:]]:
            # A history without an incoming move has exactly zero mass.
            live = [move for move in moves if move[0] in y]
            targets = {move[2]: m1[move[2]] for move in live}
            y = apply((n1, targets, live), y, True, FUNIT)
        y[0, 0][0] += FUNIT
        return y

    both = (0, 2)
    tmp = vac(x, both)
    save(6, start(vac(vac(tmp, both, "edge"), both, "either")))
    tmp = vac(x, (0,))
    save(1, start(vac(tmp, both)))
    save(7, start(vac(tmp, (0,)), 0, 7))
    # No seam occupation four steps back.
    del tmp
    x = {k: y for k, y in x.items() if k[0] < 3}
    tmp = vac(x, (0,))
    save(2, start(vac(vac(tmp, both), both)))
    del tmp
    tmp = vac(x, both, "edge")
    save(8, start(vac(vac(tmp, both, "second"), both)))
    log("starts", ans.shape)
    return ans, extra


def ending(layers, rev, right, j):
    layer = layers[0]
    x = right
    if j in (2, 8):
        _, n, m, pieces = layer
        filtered = [p for p in pieces if not p[0] // 2 and not p[3] % 2]
        y = apply(prepare((0, n, m, filtered)), right, False, GUNIT)
        y = {k: v0 for k, v0 in y.items() if k[0] == 0}
        for op in rev[0]:
            y = apply(op, y, False, GUNIT)
        x = {**right, **y}
    for i in (2, 1, 0):
        x = apply(bottom(layer, "end", i, j), x, False, GUNIT)
        for op in rev[i or 3]:
            x = apply(op, x, False, GUNIT)
        x = {**right, **x}
    y = {k: a0 for k, a0 in x.items() if k[0] == 3}
    if j == 7:
        # Layer 1 has row one as its lower neighbour.
        for s, r, sl, o, _ in layers[1][3]:
            if s // 2 and r // 2:
                for w in flags(s % 2):
                    y[3, w][sl] = 0
    return y


BLOCK = 16384


def dots(packed, x):
    A, extra = packed
    y = compact(x)
    assert y.min() >= 0 and y.max() < 2**59 and y.size < 2**23
    assert A.shape == (9, len(y))
    sums = [0] * len(A)
    mask = (1 << 24) - 1
    shifts = (0, 24) if y.max() < 2**48 else (0, 24, 48)
    for offset in range(0, len(y), BLOCK):
        sl = slice(offset, offset + BLOCK)
        data = A[:, sl].astype(np.int64)
        for i, (idx, values) in extra[offset // BLOCK].items():
            data[i, idx] = values
        ydigits = [(y[sl] >> j) & mask for j in shifts]
        for i in (0, 24):
            part = (data >> i) & mask
            for j, digit in enumerate(ydigits):
                for r, total in enumerate(part @ digit):
                    sums[r] += int(total) << (i + 24 * j)
    return sums


def compute(layers):
    path = [prepare(layer) for layer in layers]
    A = starts(layers[0], path, dominate(path, True))
    right = dominate(path, False)
    rev = {u: [prepare(layer, u) for layer in layers[:0:-1]] for u in (0, 1, 2, 3)}
    more = [bottom(layers[0], "more")] + rev[3]
    records = []
    envelope = None
    for j in range(9):
        x = ending(layers, rev, right, j)
        row = []
        for length in range(1, 8):
            row.append(dots(A, x))
            for op in more:
                x = apply(op, x, False, GUNIT)
        safe(x)
        if envelope is None:
            envelope = x
        else:
            scale = 2 if j == 7 else 1
            price = coef(1 / (scale * pr[j]))
            for k in x:
                candidate = times(x[k], price) * scale
                np.maximum(envelope[k], candidate, out=envelope[k])
        records.append(row)
        log("marked", j)
    x = envelope
    for length in range(8, 32):
        totals = dots(A, x)
        for j, row in enumerate(records):
            row.append([pr[j] * q for q in totals])
        y = x
        for op in more:
            y = apply(op, y, False, GUNIT)
        if all((y[k][:-2] <= x[k][:-2]).all() for k in x):
            log("tail", length)
            return records
        x = y
    raise ArithmeticError("no tail")


# Quantify the loss in the directional AM-GM step on a finite subfamily.
def reflection_gain(H, span, rebate):
    scale = 1 << 66
    layers = []
    states = list(initial(H))
    first = states
    for j in range(H - 2):
        images = []
        dest = set()
        for o in range(4 if j in (0, H - 3) else 2):
            rows = [0, 1] if j == 0 else [H - 2, H - 1] if j == H - 3 else [j + 1]
            for i, x in enumerate(states):
                y = move(x, H, j, o)
                if y == -2:
                    continue
                if y >= 0:
                    dest.add(y)
                price = F(1)
                below = rows[0] and (x >> (4 * rows[0] - 4) & 15)
                for r0 in rows:
                    occupied = o & (2 if r0 in (1, H - 2) else 1)
                    if occupied and r0:
                        price *= z[r0]
                        if x >> (4 * r0) & 15:
                            price *= h[r0]
                        if below:
                            price *= v[r0]
                    below = occupied
                images.append((i, y, o, int(scale * price)))
        nxt = sorted(dest) if j < H - 3 else first
        rank = {x: i for i, x in enumerate(nxt)}
        rank[-1] = -1
        layers.append(
            (len(states), len(nxt), [(i, rank[y], o, k) for i, y, o, k in images])
        )
        states = nxt

    def step(vec, seam, bit=None, forward=False, finish=False):
        for j in range(H - 2) if forward else reversed(range(H - 2)):
            n, m, links = layers[j]
            out = [0] * (m if forward else n)
            for i, y, o, k in links:
                if j == 0 and (o % 2 != seam or (bit is not None and o // 2 != bit)):
                    continue
                if forward:
                    if y >= 0:
                        out[y] += (vec[i] * k) // scale
                elif y >= 0:
                    out[i] += (vec[y] * k) // scale
                elif finish:
                    out[i] += k
            vec = out
        return vec

    # At most span unmarked columns at either extreme, bottom vacant.
    right = [0] * len(first)
    left = right.copy()
    left[0] = scale
    for _ in range(span):
        right = step(right, 0, finish=True)
        left = step(left, 0, forward=True)
        left[0] += scale
    zero = [0] * len(first)

    def add(x, y, f=1):
        k = int(scale * f)
        return [u + v0 * k // scale for u, v0 in zip(x, y)]

    def vacant(j, r0):
        return (j == 1 and r0 == 2) or (j == 2 and r0 == 3) or (j == 7 and r0 <= 2)

    def fee(j, r0):
        # For index 6 apply c1 unconditionally in the final dot product.
        if j == 6 and r0 == 2 or j == 8 and r0 == 3:
            return t
        if j == 8 and r0 == 2:
            return c2
        return 1

    def gap_step(x, j, r0, forward=False, bit=None):
        f = fee(j, r0)
        if vacant(j, r0):
            return zero if bit else step(x, 0, 0, forward)
        if f == 1 or bit == 0:
            return step(x, 0, bit, forward)
        return add(zero if bit else step(x, 0, 0, forward), step(x, 0, 1, forward), f)

    marks = {}
    for i in range(9):
        x = left
        for r0 in (3, 2, 1):
            x = gap_step(x, i, r0, True)
            x[0] += scale
        for l in range(1, 5):
            x = step(x, 1, 0 if i == 7 and l == 1 else None, True)
            marks[l, i] = x

    def price(mask):
        return pr[2 + mask] if mask else F(1)

    # The inward code of a short-side child may be 7 instead of 2.
    short = {k: zero for k in (1, 2, 7)}
    wide = [zero] * 4
    for mask in range(4):
        x = step(right, 0, mask // 2, finish=True)
        x = step(x, 0, mask % 2, finish=not mask)
        x = step(x, 0, finish=not mask)
        out = price(mask)
        j0 = 2 + mask if mask else 0
        for m in range(1, 9):
            x = step(x, 1)
            fee0 = a if m == 1 else a * g * e ** (m - 2)
            for k in (1, 2, 7):
                u = discount * out if m == 1 else out
                loss = (1 - u) ** 2 / 2 + u * rebate[m, k, j0]
                short[k] = add(short[k], x, fee0 * loss)
            for inward in range(4):
                i0 = 2 + inward if inward else 0
                u = price(inward)
                loss = (u - out) ** 2 / 2 + u * out * rebate[m, i0, j0]
                wide[inward] = add(wide[inward], x, fee0 * loss)

    # d >= 7 has disjoint observation windows.
    merged = zero
    for mask, x in enumerate(wide):
        x = step(step(step(x, 0), 0, mask % 2), 0, mask // 2)
        merged = add(merged, x)
    far = zero
    for _ in range(span):
        far = add(merged, step(far, 0))

    gain = {}
    for j in range(9):
        total = zero
        for d in range(2, 8):
            if d <= 3:
                if not allows(j, d - 1):
                    continue
                k = 7 if j == 3 else d - 1
                x = add(zero, short[k], pr[k])
                rmax = d - 1
            elif d == 7:
                x, rmax = far, 3
            else:
                if d == 4 and j in (2, 8):
                    continue
                x = zero
                for mask, y in enumerate(wide):
                    y = step(y, 0)
                    y = gap_step(y, j, d - 2, bit=mask % 2)
                    y = gap_step(y, j, d - 3, bit=mask // 2)
                    x = add(x, y)
                rmax = d - 4
            for r0 in range(rmax, 0, -1):
                x = gap_step(x, j, r0)
            total = add(total, x)
        if j == 7:
            total = [0 if x & 240 else y for x, y in zip(first, total)]
        for (l, i), x in marks.items():
            pay = c1 ** ((i == 6) + (j == 6))
            gain[l, i, j] = pay * F(sum(u * v0 for u, v0 in zip(x, total)), scale**2)
    return gain


upper = F("4.157807")


def upper_bound():
    assert all(r > 0 for r in [a, g, e, b, discount, *pr, *z, *v, *h])
    assert z[1:] == z[:0:-1] and h[1:] == h[:0:-1] and v[1:] == v[:0:-1]
    assert t <= 1 and 0 < c1 <= 1 and 0 < c2 <= 1 and g / e < discount**2 <= 1
    records = compute(graph())
    stop = len(records[0])
    assert len(records) == 9 and all(len(row) == stop for row in records)
    assert stop >= 8
    left = (0, 1, 2, 3, 4, 5, 7)
    right = (0, 3, 4, 5, 6, 8)
    beta = F("0.29084")

    def ratio(l, i, j, gain):
        u, w = records[i][l - 1][j], records[j][l - 1][i]
        X = (a if l == 1 else a * g * e ** (l - 2)) * pr[i] * pr[j]
        if l == 1:
            X *= discount ** (int(i in (1, 2, 7)) + int(j in (6, 8)))
        avg = F(u + w, 2 * FUNIT * GUNIT) * (e / b) ** (l - 1)
        if i == 7 and l == 1:
            assert avg >= 1
            avg = F(1)
        elif gain and l <= 4:
            avg -= gain[l, i, j] + gain[l, j, i]
        assert avg > 0
        return beta**l * avg / X

    Q = F("1.1417")
    rebate = {
        (l, i, j): max(F(0), 1 - ratio(l, i, j, None) / Q)
        for l in range(1, 9)
        for i in left
        for j in right
    }
    gain = reflection_gain(10, 32, rebate)
    prices = []
    for l in range(1, stop + 1):
        candidates = [(ratio(l, i, j, gain), i, j) for i in left for j in right]
        worst, i, j = max(candidates)
        log(
            "length",
            l,
            "maximizer",
            i,
            j,
            "required Q in 1e-10 units (ceil)",
            ceilrat(worst * 10**10),
        )
        prices.extend(x[0] for x in candidates)
    assert len(prices) == 42 * stop and all(r <= Q for r in prices)

    assert 0 < beta <= b
    B = prod(h) * prod(v)
    J = beta * B * prod(z)
    K = Q * B
    assert 0 < K < 1
    p, q = 63, 40
    s = F(6180339, 10**7)
    assert 2 * s >= 1 and s * s <= 1 - s
    assert upper ** (16 * q) * s ** (10 * q + 11 * p) > 2 ** (6 * q + 5 * p)
    assert upper ** (4 * D * q) * J ** (4 * q) > K**p
    assert L < upper < F("4.157899")
    log("certified", len(prices), "inequalities and common tail; Q =", Q)


def strip_polynomial(width, limit):
    # Unweighted geometry, with a monomial per transition.
    layers = []
    for j, (old, _, arcs) in enumerate(geometry(width)):
        rows = (
            [0, 1] if j == 0 else [width - 2, width - 1] if j == width - 3 else [j + 1]
        )
        table = []
        for k, word in enumerate(old.tolist()):
            opts = []
            for choice, arc in enumerate(arcs):
                dest = int(arc[k])
                if dest == -2:
                    continue
                below = bool(rows[0] and (word >> (4 * (rows[0] - 1))) & 15)
                area = perim = 0
                for row in rows:
                    bit = bool(choice & (2 if row in (1, width - 2) else 1))
                    if bit:
                        area += 1
                        perim += 4 - 2 * below - 2 * bool((word >> (4 * row)) & 15)
                    below = bit
                opts.append((dest, area, perim))
            table.append(opts)
        layers.append(table)
    live = Counter({(0, 0, 0): 1})
    finished = Counter()
    for _ in range(limit + 1):
        for table in layers:
            nxt = Counter()
            for (k, n, p), num in live.items():
                for dest, dn, dp in table[k]:
                    if n + dn > limit:
                        continue
                    if dest == -1:
                        finished[n + dn, p + dp] += num
                    else:
                        nxt[dest, n + dn, p + dp] += num
            live = nxt
    assert not live
    return finished


def self_test():
    # A stride of 32 separates rows for all animals of area <=10.
    directions = (1, -1, 32, -32)
    shapes = {frozenset([0])}
    ref = {w: Counter() for w in range(4, 9)}
    counts = []
    for n, expected in enumerate((1, 2, 6, 19, 63, 216, 760, 2725, 9910, 36446), 1):
        assert len(shapes) == expected
        counts.append(len(shapes))
        children = set()
        for cells in shapes:
            done = set()
            known = {0}
            queue = {0: 0}
            err = fair = 0
            while queue:
                u = min(queue, key=lambda v: (-queue[v], v))
                del queue[u]
                for d in directions:
                    x = u + d
                    if x not in known:
                        known.add(x)
                        for f in directions:
                            if abs(d) != abs(f) and u + f in done:
                                assert x + f in known
                                err += (x in cells) != (x + f in cells)
                                break
                        else:
                            fair += 1
                        if x in cells:
                            queue[x] = 0
                    if x in queue:
                        queue[x] += 1
                done.add(u)
            boundary = [x + d for x in cells for d in directions if x + d not in cells]
            p = len(boundary)
            assert done == cells and known == cells.union(boundary)
            assert err <= p - len(set(boundary))
            assert 16 * fair <= 48 + 6 * n + 5 * p
            height = 1 + (max(cells) + 16) // 32
            for w, poly in ref.items():
                if height <= w:
                    poly[n, p] += w - height + 1
            if n < 10:
                for x in set(boundary):
                    shifted = cells | {x}
                    children.add(
                        shifted if x >= 0 else frozenset(k - x for k in shifted)
                    )
        shapes = children
    log("fixed counts", counts, sum(counts))
    for w, poly in ref.items():
        assert strip_polynomial(w, 10) == poly
        log("strip", w, len(poly), sum(poly.values()))


if __name__ == "__main__":
    log("NumPy", np.__version__)
    small_lifts()
    self_test()
    lower_bound()
    upper_bound()
    result = ["4.00253176000338", "4.157807"]
    assert list(map(F, result)) == [L, upper]
    print(json.dumps({"interval": result}))
