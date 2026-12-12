"""Exact minimum crossing count on 3 * 64**2 leaves."""
from functools import cache
from math import comb
import json
import numpy as np

A = 64
N = 3 * A * A
WORD = "2213030133033012303002001222202320022021032233231331212213022201"
PERMS = ((0, 1, 2), (0, 2, 1), (1, 0, 2), (2, 1, 0))
GENERATORS = {
    16: (55618, 2681, 41837, 23156, 16697),
    32: (660049918, 2265280681, 740026213),
}


def walsh(size, j):
    return sum(((i & j).bit_count() & 1) << i for i in range(size))


@cache
def columns(k):
    a, b = 1 << k, N >> (k+1)
    if a <= 8:
        return tuple((j % (1 << (a-1))) << 1 for j in range(b))
    *basis, u, v = GENERATORS[a]
    shifts = [0]
    for h in basis:
        shifts += [x ^ h for x in shifts]
    out = tuple(walsh(a, j) ^ h ^ z for h in shifts for z in (0, u, v) for j in range(a))
    assert len(out) == b and max(out) < 1 << a
    return out


def bottom(bundle, other):
    w = 0
    for k in reversed(range(6)):
        col = (bundle << (5-k)) + w
        bit = ((other >> (5-k)) ^ (columns(k)[col] >> (other >> (6-k)))) & 1
        w = 2*w + bit
    return w


def matches():
    # One leaf in each bundle for every opposite group.
    for bundle in range(3*A):
        for k in range(7):
            boxes = {(i >> (6-k), bottom(bundle, i) >> k) for i in range(A)}
            assert len(boxes) == A
    partners = [None]*N
    for i in range(A):
        for j in range(A):
            for c, e in enumerate(PERMS[int(WORD[i ^ j])]):
                u, v = 3*i + c, 3*j + e
                x, y = A*u + bottom(u, j), A*v + bottom(v, i)
                assert partners[x] is None
                partners[x] = y
    assert sorted(partners) == list(range(N))
    return partners


def middle():
    signs = []
    for x in WORD:
        p = PERMS[int(x)]
        # Direct comparison at the two branching vertices of ((0),(1,2)).
        h = [[0, 0], [0, 0]]
        for i in range(3):
            for j in range(i+1, 3):
                h[i][min(p[i], p[j])] += 1 if p[i] < p[j] else -1
        assert h[0][1] == h[1][0]
        signs.append((h[0][0], h[0][1], h[1][1]))
    for j in range(A):
        a, b, c = (sum((-1)**((j & i).bit_count()) * signs[i][k]
                       for i in range(A)) for k in range(3))
        for s in (-1, 1):
            u, v = 20 + s*a, 12 + s*c
            assert u >= 0 and v >= 0 and u*v >= b*b
        if j == 0:
            assert a + b == 20 and b + c == 12
    return 32*A


def free_coordinates(m, cols):
    full = (1 << m) - 1
    all_masks = set(cols) | {x ^ full for x in cols}
    assert len(all_masks) == 2*len(cols)
    group = {x for x in all_masks if all(x ^ y in all_masks for y in all_masks)}
    assert 0 in group
    free = []
    for i in range(m):
        if any((x >> i) & 1 for x in group):
            group = {x for x in group if not (x >> i) & 1}
        else:
            free.append(i)
    assert group == {0}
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


def block(k):
    m, cols = 1 << k, columns(k)
    if m <= 8:
        best = max(sum(abs(m-2*(x ^ y).bit_count()) for y in cols)
                   for x in range(1 << m))
        mask = 0
    else:
        best, mask = exhaustive(m, cols)
    dots = [m - 2*(mask ^ y).bit_count() for y in cols]
    assert sum(map(abs, dots)) == best
    return best, mask, sum((x < 0) << j for j, x in enumerate(dots))


def crossing_count(partners, top, lower):
    def position(x):
        bundle, w = divmod(x, A)
        i, c = divmod(bundle, 3)
        p, z = 0, 0
        for k in range(6):
            prefix = i >> (6-k)
            p = 2*p + (((i >> (5-k)) ^ (top[k] >> prefix)) & 1)
            col = (bundle << k) + (w >> (6-k))
            z = 2*z + (((w >> (5-k)) ^ (lower[5-k] >> col)) & 1)
        return A*(3*p+c) + z

    order = list(map(position, range(N)))
    assert sorted(order) == list(range(N))
    seq = [None]*N
    for i, j in enumerate(partners):
        seq[order[i]] = order[j]
    tree = [0]*(N+1)
    result = 0
    for j in reversed(seq):
        p = j
        while p:
            result += tree[p]
            p -= p & -p
        p = j + 1
        while p <= N:
            tree[p] += 1
            p += p & -p
    return result


def newick(i, n):
    if n == 1:
        return str(i)
    h = A if n == 3*A else n//2
    return f"({newick(i,h)},{newick(i+h,n-h)})"


def main():
    partners = matches()
    center = middle()
    scores, top, lower = zip(*(block(k) for k in range(6)))
    assert scores == (6144, 3072, 2304, 1680, 1236, 944)
    answer = crossing_count(partners, top, lower)
    assert 2*answer == comb(N, 2) - 2*sum(scores) - center
    tree = newick(0, N) + ";"
    print(json.dumps({"L": tree, "R": tree, "matching": partners,
                      "side": scores, "middle": center}))
    print(json.dumps({"interval": [str(answer), str(answer)]}))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
