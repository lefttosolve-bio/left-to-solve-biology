"""Packed connectivity states for a bottom-to-top lattice strip scan."""

# The packed geometry through geometry() is from TheBeems-2 (PR #400).
import json
import resource
import sys
import time
from collections import Counter
from fractions import Fraction as R
from math import prod

import numpy as np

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


if not __debug__:
    raise RuntimeError("Certification requires assertions")

start_time = time.monotonic()


def log(*args):
    print(
        round(time.monotonic() - start_time, 2), round(time.process_time(), 2),
        resource.getrusage(0).ru_maxrss,
        *args,
        file=sys.stderr,
        flush=True,
    )


W = 16
D = W - 1


# All parameters are integers in units of 10^-7, except the explicit
# rational seam charge, run normalization and final bound below.
def units(*values):
    return [R(k, 10**7) for k in values]


a, g, e, b = units(13000243, 3491063, 4111809, 2911540)
pr = units(
    10000000, 7720000, 7820000, 8860000, 9509493, 8554179, 7790000, 4740000, 7930000
)
discount = R(9296457, 10**7)
t = R(782, 1000)
zhalf = units(2672568, 2427533, 2374036, 2345332, 2329495, 2320700, 2319210)
hhalf = units(8930000, 9690000, 10040000, 10220000, 10310000, 10360000, 10380000)
vhalf = units(9490000, 10050000, 10360000, 10520000, 10610000, 10650000, 10670000)
z = [R(1), *zhalf, *reversed(zhalf)]
h = [R(1), *hhalf, *reversed(hhalf)]
v = [R(1), t, *vhalf, *reversed(vhalf[:-1]), t]
c1, c2 = pr[7] / pr[1], pr[7] / pr[2]
beta = b
Q = R("1.14636")
upper = R("4.15795")


def allows(i, u):
    if i >= 6:
        return u not in (1, 2)
    if i in (1, 2):
        return u == 0 or (u > 2 and not (i & (u - 2)))
    return i == 0 or u not in (1, 2) or not ((i - 2) & u)


# At the entrance to row pair 0, row j+1, or the last pair,
# sort geometries within each seam occupancy class by two local bits.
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
            else R(1),
        )


BITS = 24
ONE = 1 << BITS


def ceilrat(r):
    return -(-r.numerator // r.denominator)


def coef(r):
    assert isinstance(r, R) and 0 <= r <= 2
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
                    entries.append(((u, w), sl, key, links, coef(price), float(price)))
    if only is not None:
        n = {k: i for k, i in n.items() if k[0] == only}
        m = {k: i for k, i in m.items() if k[0] == only}
    return n, m, entries


def blank(n, dtype=np.int64):
    return {k: np.zeros(size + 2, dtype) for k, size in n.items()}


def safe(x, forward=False):
    assert all(len(a) < 2**27 for a in x.values())
    assert all(
        a.dtype == np.int64 and a.min() >= 0 and a.max() < 2**58 for a in x.values()
    )
    if forward:
        assert sum(len(a) + int((a >> 24).sum()) for a in x.values()) < 2**35


def apply(op, x, forward, unit):
    n, m, entries = op
    if unit:
        assert unit in (FUNIT, GUNIT)
        safe(x if forward else {k: x[k] for k in {e[2] for e in entries}}, forward)
    if not forward:
        for a0 in x.values():
            a0[-2:] = (unit or 1, 0)
    y = blank(m if forward else n, np.int64 if unit else np.float64)
    for key, sl, dest, links, k, f in entries:
        assert 0 <= k <= 2 * ONE
        if forward:
            val = x[key][sl]
            if k != ONE or (not unit and f != 1):
                val = times(val, k) if unit else val * f
            np.add.at(y[dest], links, val)
        else:
            val = np.take(x[dest], links, mode="clip")
            if k != ONE or (not unit and f != 1):
                val = times(val, k) if unit else val * f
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
    x = blank(sizes, np.float64)
    # Offline extrapolation coefficients are untrusted. Accumulate
    # online instead of retaining four full vectors at the same time.
    coefs = ([-11.46729380, 53.08589430, -80.69121339, 40.07261289]
             if forward else [-11.36621226, 52.56899037, -79.92978774, 39.72700963])
    acc = None
    for step in range(iterations):
        for op in route:
            x = apply(op, x, forward, 0)
        for arr in x.values():
            arr[:-2] *= 1.000035
            arr[:-2] += 3.0e-10 if forward else 4.0e-8
        if forward:
            x[0, 0][0] += 1
        if step >= iterations - 4:
            if acc is None:
                acc = blank(sizes, np.float64)
            for key in sizes:
                acc[key] += coefs[step - iterations + 4] * x[key]
        if step % 5 == 4:
            log("iterate", forward, step + 1)
    del x
    guess = {}
    for key in sizes:
        guess[key] = np.ceil(acc.pop(key) * unit).astype(np.int64)
        guess[key][-2:] = 0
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
                    entries.append(
                        ((u, w), sl, (d0, w), links, coef(f * common(o, r)), None)
                    )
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
                for key, sl, dst, links, k, _ in prepare((0, n, m, [piece]))[2]:
                    ops.append((key, sl, dst, links, ceilrat(k * factor), None))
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
        for length in range(1, 7):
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
    for length in range(7, 32):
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


def ratios(records):
    for l in range(1, max(map(len, records)) + 1):
        H = [row[l - 1] for row in records]
        denom = 2 * FUNIT * GUNIT * (a if l == 1 else a * g / e)
        yield max(
            (
                b
                * (H[j][i] + H[i][j])
                / (
                    denom
                    * pr[i]
                    * pr[j]
                    * discount
                    ** ((int(i in (1, 2, 7)) + int(j in (6, 8))) if l == 1 else 0)
                ),
                i,
                j,
            )
            for i in (0, 1, 2, 3, 4, 5, 7)
            for j in (0, 3, 4, 5, 6, 8)
        )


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


# External theorem, Shalah thesis 3.2.4 and the authors' project page.
cylinder = R("4.00253176")
lower = cylinder + R(2, 10**17)


def gap_bound():
    # Projected animals with fewer than n/6 vertical edges in the lift
    # have growth below 4.
    assert 2**7 * 12**12 < 4**6 * 11**11
    assert 4 < cylinder < lower
    weights = [R(9, 16) * lower**(d - 27) * (28 - d) for d in range(1, 28)]
    assert sum(weights) <= 1
    for d, weight in enumerate(weights, 1):
        assert weight > 0
        assert (1 + weight / lower**d) * cylinder**(6 * (28 - d)) > lower**(6 * (28 - d))
    log("gap inequalities passed", lower)


def certify():
    gap_bound()
    assert all(r > 0 for r in [a, g, e, b, discount, Q, *pr, *z, *v, *h])
    assert z[1:] == z[:0:-1] and h[1:] == h[:0:-1] and v[1:] == v[:0:-1]
    assert t <= 1 and 0 < c1 <= 1 and 0 < c2 <= 1 and g / e < discount**2 <= 1
    assert 0 < beta <= b
    B = prod(h) * prod(v)
    J = beta * B * prod(z)
    K = Q * B
    assert 0 < K < 1
    p, q = 11, 7
    s = R(6180339, 10**7)
    assert 2 * s >= 1 and s * s <= 1 - s
    assert upper ** (16 * q) * s ** (10 * q + 11 * p) > 2 ** (6 * q + 5 * p)
    assert upper ** (4 * D * q) * J ** (4 * q) > K**p
    assert R("4.00253") < lower < upper < R("4.15876")
    log("powers passed", upper, "K", K, "J", J)
    self_test()
    records = compute(graph())
    values = []
    for length, (r, i, j) in enumerate(ratios(records), 1):
        value = r * (beta / b) ** length / Q
        log(
            "length",
            length,
            "maximizer",
            i,
            j,
            "ratio ceiling in billionths",
            ceilrat(value * 10**9),
        )
        values.append(value)
    assert len(records) == 9 and all(len(row) == len(values) for row in records)
    assert max(values) <= 1
    log(
        "certified",
        42 * len(values),
        "extension inequalities and",
        1,
        "common tail test",
    )
    print(json.dumps({"interval": [str(lower), str(upper)]}))


if __name__ == "__main__":
    certify()
