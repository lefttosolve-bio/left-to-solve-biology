"""Exact distance of an RSPR and HSPR pair. See README.md for the proof.

The base spine DP follows TheBeems #384 via mrcoven94 #582.
We pack disjoint gaps in the bottom level and replay a permutation
of child slots instead of storing the growing list of moves.
"""

if not __debug__:
    raise SystemExit(1)

import argparse
import json
import sys
from array import array
from collections import deque
from fractions import Fraction
from functools import cache
from hashlib import sha256

LIMIT = 37


def pascal_prefixes(limit):
    a = [[1] * (limit + 1) for _ in range(limit + 1)]
    for h in range(1, limit + 1):
        for w in range(1, limit + 1):
            a[h][w] = a[h - 1][w] + a[h - 1][w - 1]
    return a


A = pascal_prefixes(LIMIT)


@cache
def spine(h, w):
    """Maximum leaves obtainable with forward or backward side branches."""
    if h == 0:
        return 1, ()
    if w == 1:
        return h + 1, ()
    forward, lower = spine(h - 1, w)
    backward, narrower = spine(h - 1, w - 1)
    return max(
        (forward + A[h - 1][w - 1], lower),
        (backward + A[h][w - 1], (h,) + narrower),
    )


def best(t):
    m = max(range(1, t), key=lambda h: (spine(h, t - h)[0], h))
    n, backward = spine(m, t - m)
    return n, m, t - m, backward


def formula(t):
    return 1 + sum(max(A[s - w][w] for w in range(s + 1)) for s in range(t - 1))


@cache
def levels(h, j):
    if not h or not j:
        return (0,) * h
    return tuple(a + b for a, b in zip(levels(h - 1, j - 1), levels(h - 1, j))) + (1,)


def plan(t):
    """Each marked bottom vertex is the left endpoint of a selected gap."""
    n, m, w, back = best(t)
    sizes = [0] + [1] * m
    forest = []
    width = w
    for h in range(m, 0, -1):
        if h in back:
            width -= 1
            forest.insert(0, (h, width))
        else:
            forest.append((h - 1, width - 1))
    for h, j in forest:
        for k, a in enumerate(levels(h, j), 1):
            sizes[k] += a
    assert sum(sizes) == n - 1 == formula(t) - 1
    marks = bytearray(sizes[1])

    def mark(h, j, b):
        if h < 2 or j < 4:
            return
        # Visit gaps in left-to-right order. Skip the neighbor of a chosen gap.
        mid = b + levels(h - 1, j - 1)[0]
        mark(h - 1, j - 1, b)
        if h <= j + 1 and not marks[mid - 2]:
            marks[mid - 1] = 1
        mark(h - 1, j, mid)

    b = 0
    for h, j in forest:
        mark(h, j, b)
        if h:
            b += levels(h, j)[0]
    assert b == len(marks) - 1
    mark = None
    return sizes, marks


def generate(t):
    """Return the two trees as a bijection F from S slots to T slots."""
    sizes, marks = plan(t)
    _, m, w, back = best(t)
    sizes[1] += marks.count(1)
    end = sizes[:]
    for i in range(m - 1, 0, -1):
        end[i] += end[i + 1]
    N = end[1]
    assert 2 * N < 1 << 31 and array("i").itemsize == 4
    first = end[2]
    order = array("i", [0]) * N
    z = array("i", [0]) * N
    special = bytearray(N + 1)
    F = array("i", [-1]) * (2 * N)
    pos = b = 0

    def put(h):
        nonlocal pos
        end[h] -= 1
        x = end[h]
        order[pos] = x
        z[x] = pos
        pos += 1
        return x

    def branch(h, j, p):
        nonlocal b, pos
        if h == 1:
            if marks[b]:
                # In T, subdivide the incoming edge. In S these are siblings.
                end[1] -= 2
                v = end[1]
                order[pos], order[pos + 1] = v, v + 1
                z[v], z[v + 1] = pos, pos + 1
                pos += 2
                special[v] = 1
                F[2 * v - 2] = p
                F[2 * v - 1] = 2 * v
            else:
                x = put(1)
                F[2 * x - 2] = p
            b += 1
            return
        x = put(h)
        F[2 * x - 2] = p
        if j > 1:
            branch(h - 1, j - 1, 2 * x)
            branch(h - 1, j, 2 * x + 1)
        else:
            branch(h - 1, j, 2 * x)

    detached = {}
    for h in reversed(back):
        # Record the root so its incoming slot can be filled on the spine.
        detached[h] = end[h] - 1
        branch(h, w - len(back) + len(detached) - 1, -1)
    p = -1
    width = w
    for h in range(m, 0, -1):
        x = put(h)
        if h > 1:
            if h in detached:
                F[2 * detached[h] - 2] = 2 * x
                width -= 1
            elif width > 1:
                branch(h - 1, width - 1, 2 * x)
        if x:
            F[2 * x - 2] = p
        p = 2 * x + int(h in detached or width > 1)
    assert pos == N and b == len(marks) - 1
    # Break the recursive closure before allocating more arrays.
    branch = None
    # Within each T pair internal children come first. Match the free
    # slots in auxiliary order, wrapping the first source slots.
    used = bytearray(N)
    for p in F:
        if p >= 0:
            used[p >> 1] += 1
    fifo = deque([-1] * (w + 1 - len(back)))
    wrap = []
    for x in order:
        i = 2 * x
        if F[i] < 0:
            F[i] = fifo.popleft()
            if F[i] < 0:
                wrap.append(i)
        if F[i + 1] < 0:
            F[i + 1] = fifo.popleft()
            if F[i + 1] < 0:
                wrap.append(i + 1)
        if not used[x]:
            fifo.append(i)
        if used[x] < 2:
            fifo.append(i + 1)
    assert len(wrap) == len(fifo)
    for i, p in zip(wrap, fifo):
        F[i] = p
    return N, first, F, z, special


def validate(N, first, F, z, special):
    """Check both trees, the auxiliary order, and every swap hypothesis."""
    assert 0 < first < N and len(F) == 2 * N and len(z) == N
    assert len(special) == N + 1 and special[N] == 0
    assert special.count(1, 0, first) == 0 and special.count(1) > 0
    assert special.count(0) + special.count(1) == N + 1
    seen = bytearray(N)
    for a in z:
        assert 0 <= a < N and not seen[a]
        seen[a] = 1
    del seen
    prev = -3
    for v in range(first, N):
        if special[v]:
            assert v - prev >= 3 and first < v < N - 2
            prev = v
        if v + 1 < N:
            assert (z[v] < z[v + 1]) == special[v]
        if v + 2 < N:
            assert z[v] > z[v + 2]
        if v + 3 < N:
            assert z[v] > z[v + 3]
    used = bytearray(2 * N)
    gap = 0
    for i, p in enumerate(F):
        assert 0 <= p < 2 * N and not used[p]
        used[p] = 1
        h = i >> 1
        if not special[h] and h < N - 1 and (i % 2 == 0 or special[h + 1]):
            x = h + 1 + i % 2
            assert (p >> 1) < x < N
            gap += (z[x] < z[h]) - (z[x] < z[p >> 1])
        else:
            # Place this leaf just after its T parent, breaking ties by slot.
            gap += z[p >> 1] < z[h]
            if special[h]:
                assert z[p >> 1] < z[h]
                if i % 2:
                    assert min(z[p >> 1], z[F[i - 1] >> 1]) < z[h + 2]
            if h and special[h - 1]:
                assert z[p >> 1] < z[h - 1]
    return gap


# Two bits per reverse index. Zero outside the short initial range.
# These tie choices are data, not assumptions about optimal play.
CODES = {
    13: 0x220,
    14: 0x2000,
    15: 0x2A00,
    16: 0x100020,
    17: 0x20000,
    18: 0x10000,
    19: 0x260000,
    20: 0x40210200,
    21: 0x804000,
    22: 0x200000,
    23: 0x828000000,
    24: 0x6000000032000,
    25: 0x2800000103202000,
    26: 0x4200000000C0002000,
    27: 0x1000000000000020000,
    28: 0x6010200,
    29: 0x122080000,
    30: 0x800020000332020200,
    31: 0x2020200000300020,
    32: 0x1000000900000200,
    33: 0x20008C0030000000,
    34: 0x4000210140100800,
    35: 0x100C1000000000F20000,
    36: 0x88000000200001054C300000,
}


def replay(N, F, special, code):
    """Slot p names the vertex that belongs at target slot p."""
    G = array("i", [0]) * (2 * N)
    for i, p in enumerate(F):
        G[p] = i
    moves = 0
    for v in range(N - 1, 0, -1):
        a = 2 * v
        # The vertex v has not moved yet. Its original S slot is known.
        r = a - 2 - special[v - 1]
        choice = (code >> (2 * v)) & 3 if v < 64 else 0
        mode = choice & 1
        for y in (a + (choice >> 1), a + 1 - (choice >> 1)):
            k = G[y]
            if k >> 1 == v:
                continue
            i = a + mode
            if F[i] >> 1 == v:
                i = a + 1 - mode
            x, p = F[i], F[r]
            # Promote x, insert p (= vertex v) above y, attach y to v.
            assert (r >> 1) < v and (k >> 1) < v and (x >> 1) < v and (p >> 1) < v
            assert G[x] == i and G[p] == r and F[k] == y
            F[r], F[k], F[i] = x, p, y
            G[x], G[p], G[y] = r, k, i
            r = k
            moves += 1
        assert F[a] >> 1 == F[a + 1] >> 1 == v
    assert F[0] >> 1 == F[1] >> 1 == 0
    return moves


@cache
def tile(h, j, blocked=False):
    """Greedy matching count and whether the last bottom vertex is used."""
    if h == 1 or j == 1:
        return 0, blocked
    left, last = tile(h - 1, j - 1, blocked)
    middle = j >= 4 and h <= j + 1 and not last
    right, last = tile(h - 1, j, middle)
    return left + middle + right, last


def asymptotic_check():
    # Lower rational approximation to 1/phi, certified without radicals.
    r = Fraction(618033988, 10**9)
    assert r * r + r < 1
    value = sum(tile(16, j)[0] * r ** (18 + j) for j in range(4, 41))
    assert value > Fraction(77, 1000)


def certify(t, witness):
    asymptotic_check()
    N, first, F, z, special = generate(t)
    count = special.count(1)
    assert N + 1 == formula(t) + count <= formula(t + 1)
    gap = validate(N, first, F, z, special)
    assert gap == 2 * N - t > 3 * (N - 1) // 2
    digest = sha256()
    for name, data in (("special", special), ("z", z), ("F", F)):
        if witness:
            print(name, end="")
            for i in range(0, len(data), 4096):
                print("", *data[i : i + 4096], end="")
            print()
        swap = sys.byteorder != "little" and name != "special"
        if swap:
            data.byteswap()
        digest.update(data)
        if swap:
            data.byteswap()
    del z
    code = CODES[t]
    assert 0 <= code < 1 << 128
    assert replay(N, F, special, code) == gap
    print(
        "leaves", N + 1, "extra", count, "distance", gap, "sha256", digest.hexdigest()
    )
    return gap


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--deficit", type=int, choices=sorted(CODES), default=36)
    parser.add_argument("--witness", action="store_true")
    args = parser.parse_args()
    answer = certify(args.deficit, args.witness)
    print(json.dumps({"interval": [str(answer), str(answer)]}))
