"""Exact crossing certificate on 16,384 leaves and digital deficit constant."""
from fractions import Fraction as F
from functools import cache
from math import comb, isqrt
import json
import numpy as np

LEVELS = 14
LEAVES = 1 << LEVELS
GENERATORS = {
    16: (32896, 27808, 6368, 1632, 672),
    32: (3155397768, 3422216517, 4011663391),
    64: (7,),
}


def walsh(rows, j):
    return sum(((i & j).bit_count() & 1) << i for i in range(rows))


@cache
def columns(depth):
    a, b = 1 << depth, 1 << (LEVELS - 1 - depth)
    if a <= 8:
        return tuple((j % (1 << (a - 1))) << 1 for j in range(b))
    shifts = [0]
    for h in GENERATORS[a]:
        shifts += [x ^ h for x in shifts]
    out = tuple(walsh(a, j) ^ h for h in shifts for j in range(a))
    assert len(out) == b and max(out) < 1 << a
    return out


def switch(i, k, j, t):
    if k > t:
        i, k, j, t = j, t, i, k
    return (columns(k)[j] >> i) & 1


def matching():
    result = []
    for x in range(LEAVES):
        q = 0
        for t in range(LEVELS):
            k = LEVELS - 1 - t
            bit = ((x >> t) & 1) ^ switch(x >> (t+1), k, q, t)
            q = 2*q + bit
        result.append(q)
    for k in range(LEVELS + 1):
        assert len({(x >> (LEVELS-k), y >> k) for x, y in enumerate(result)}) == LEAVES
    for k in range(LEVELS):
        t = LEVELS - 1 - k
        boxes = {}
        for x, y in enumerate(result):
            p, q = x >> (t+1), y >> (k+1)
            corner = 2*((x >> t) & 1) + ((y >> k) & 1)
            boxes[p, q] = boxes.get((p, q), 0) | (1 << corner)
        assert len(boxes) == LEAVES // 2
        for (p, q), value in boxes.items():
            assert value == (6 if switch(p, k, q, t) else 9)
    return result


def free_coordinates(m, cols):
    full = (1 << m) - 1
    group = set(cols) | {x ^ full for x in cols}
    assert len(group) == 2*len(cols) and 0 in group
    assert all(x ^ y in group for x in group for y in group)
    free = []
    for i in range(m):
        if any((x >> i) & 1 for x in group):
            group = {x for x in group if not (x >> i) & 1}
        else:
            free.append(i)
    assert group == {0} and (1 << (m-len(free))) == 2*len(cols)
    return free


def exhaustive(m, cols):
    free = free_coordinates(m, cols)
    fixed = [i for i in range(m) if i not in free]
    a = np.array([[1 - 2*((x >> i) & 1) for x in cols] for i in range(m)],
                 dtype=np.int8)

    def partial(ix):
        flags = np.arange(1 << len(ix))[:, None] >> np.arange(len(ix))
        return (1 - 2*(flags & 1)).astype(np.int8) @ a[ix]

    mid = len(free) // 2
    lo = partial(free[:mid]) + a[fixed].sum(axis=0, dtype=np.int8)
    hi = partial(free[mid:])
    best, mask = -1, 0
    for i in range(0, len(lo), 16):
        values = np.abs(lo[i:i+16, None, :] + hi[None, :, :]).sum(axis=2, dtype=np.int16)
        if int(values.max()) > best:
            best = int(values.max())
            k, j = map(int, np.unravel_index(values.argmax(), values.shape))
            code = (i + k) + (j << mid)
            mask = sum(1 << r for bit, r in enumerate(free) if (code >> bit) & 1)
    return best, mask


def block(d):
    m = 1 << d
    cols = columns(d)
    if m <= 8:
        best = max(sum(abs(m-2*(x ^ y).bit_count()) for y in cols)
                   for x in range(1 << m))
        mask = 0
    elif m < 64:
        best, mask = exhaustive(m, cols)
    else:
        # The README proves the upper bound for all row choices.
        assert cols == tuple(walsh(m, j) ^ shift for shift in (0, 7) for j in range(m))
        best = 2*64*8 - 6*8
        mask = sum((((i & 7) & (i >> 3)).bit_count() & 1) << i for i in range(64))
    dots = [m - 2 * (mask ^ y).bit_count() for y in cols]
    assert sum(map(abs, dots)) == best
    return best, mask, sum((x < 0) << j for j, x in enumerate(dots))


def crossing_count(partners, flips):
    def position(x):
        p = 0
        for i, mask in enumerate(flips):
            k = LEVELS - i - 1
            p = 2*p + (((x >> k) ^ (mask >> (x >> (k+1)))) & 1)
        return p

    order = list(map(position, range(LEAVES)))
    assert sorted(order) == list(range(LEAVES))
    seq = [None]*LEAVES
    for i, j in enumerate(partners):
        seq[order[i]] = order[j]
    tree = [0]*(LEAVES+1)
    result = 0
    for j in reversed(seq):
        p = j
        while p:
            result += tree[p]
            p -= p & -p
        p = j + 1
        while p <= LEAVES:
            tree[p] += 1
            p += p & -p
    return result


def constant():
    k = 18
    terms = [F(1)] + [F(comb(1 << j, 1 << (j-1)), 1 << (1 << j)) for j in range(1, k+1)]
    scale = 10**16
    r = isqrt(2 * scale**2)
    lo = sum(terms) + terms[-1]*(1 + F(r, scale))
    hi = sum(terms) + terms[-1]*(1 + F(r+1, scale))*(1 + F(1, 2 << k))
    assert F(1412342428, 10**9) < lo/2 < hi/2 < F(1412342432, 10**9)


def newick(i, n):
    if n == 1:
        return str(i)
    h = n // 2
    return f"({newick(i,h)},{newick(i+h,h)})"


def main():
    constant()
    partners = matching()
    flips, scores = [0]*LEVELS, []
    for d in range(LEVELS // 2):
        best, flips[d], flips[-1-d] = block(d)
        scores.append(best)
    assert scores == [8192, 4096, 3072, 2240, 1624, 1232, 976]
    answer = crossing_count(partners, flips)
    assert 2*answer == comb(LEAVES, 2) - 2*sum(scores)
    assert answer == 67083336
    tree = newick(0, LEAVES) + ";"
    print(json.dumps({"L": tree, "R": tree, "matching": partners, "scores": scores}))
    print(json.dumps({"interval": [str(answer), str(answer)]}))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
