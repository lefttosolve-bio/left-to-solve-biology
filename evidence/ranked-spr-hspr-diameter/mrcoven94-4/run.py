"""Exact distance of an RSPR and HSPR pair. See README.md for the proof.

Adapted from mrcoven94 #606, #582 and TheBeems #384.
Pack two levels with overlapping gaps, reserve early leaves, then
verify the score, the swap hypotheses and every HSPR move.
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


def select(h, j, b, marks):
    # 1 and 2 subdivide a bottom edge. 3 expands its height-two parent.
    # 4 changes the source only and is ignored in asymptotic tiles.
    if h < 2 or j < 4:
        return
    # Visit gaps in left-to-right order. Only a narrow insertion blocks the next gap.
    mid = b + levels(h - 1, j - 1)[0]
    select(h - 1, j - 1, b, marks)
    if h <= j + 1 and marks[mid - 2] != 1:
        marks[mid - 1] = 1 if j == 4 else 2
    if j == 5 and 5 <= h <= 7:
        assert marks[mid - 3] == 1 and not marks[mid - 2]
        marks[mid - 3] = 0
        marks[mid - 2] = 3
    if j == 4 and h >= 6:
        assert not any(marks[mid - 3 : mid])
        marks[mid - 2] = 4
    select(h - 1, j, mid, marks)


def plan(t):
    """Return seed level sizes and edits indexed by original bottom position."""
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

    b = 0
    for h, j in forest:
        select(h, j, b, marks)
        if h:
            b += levels(h, j)[0]
    assert b == len(marks) - 1
    return sizes, marks


def generate(t):
    """Return the two trees as a bijection F from S slots to T slots."""
    sizes, marks = plan(t)
    _, m, w, back = best(t)
    sizes[1] += marks.count(1) + marks.count(2) + marks.count(3)
    sizes[2] += marks.count(3)
    end = sizes[:]
    for i in range(m - 1, 0, -1):
        end[i] += end[i + 1]
    N = end[1]
    assert 2 * N < 1 << 31 and array("i").itemsize == 4
    first = end[3], end[2]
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
            if marks[b] in (1, 2):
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
                if marks[b] == 4:
                    special[x] = 1
                    F[2 * x - 1], F[2 * x] = F[2 * x], -1
            b += 1
            return
        if h == 2 and marks[b] == 3:
            assert j == 4
            v = put(2) - 1
            order[pos - 1] = v
            z[v] = pos - 1
            special[v] = 1
            F[2 * v - 2] = p
            F[2 * put(1) - 2] = 2 * v
            end[2] -= 1
            x = v + 1
            z[x] = pos
            order[pos] = x
            pos += 1
            F[2 * v - 1] = 2 * v + 1
        else:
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
    # slots in order of deadlines. Reserve one early leaf per cherry
    # and any leaf of its spine sibling at an exceptional pair.
    # Initial placeholders wrap around to the final target slots.
    used = bytearray(N)
    for p in F:
        if p >= 0:
            used[p >> 1] += 1
    fifo = deque([-1] * (w + 1 - len(back)))
    wrap = []
    for x in order:
        i = 2 * x
        if x >= 2 and special[x - 2] and z[x - 2] < z[x - 1]:
            F[i - 4] = fifo.popleft()
            assert F[i - 4] >= 0
        if x and special[x - 1] and z[x - 1] > z[x]:
            F[i - 2] = fifo.popleft()
            assert F[i - 2] >= 0
        if special[x] and z[x] < z[x + 1] and F[i + 3] < 0:
            F[i + 3] = fifo.popleft()
            assert F[i + 3] >= 0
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
    first, cut = first
    assert 0 < first < cut < N and len(F) == 2 * N and len(z) == N
    assert len(special) == N + 1 and special[N] == 0
    assert special.count(1, 0, first) == 0 and special.count(1) > 0
    assert special.count(0) + special.count(1) == N + 1
    seen = bytearray(N)
    for a in z:
        assert 0 <= a < N and not seen[a]
        seen[a] = 1
    del seen
    assert cut > first + 10 and not any(special[cut - 10 : cut + 2])
    assert z[cut - 1] < z[cut]
    prev = -3
    for v in range(first, N):
        if special[v]:
            assert v - prev >= 2 and first < v < N - 2
            if v - prev == 2:
                assert z[v] < z[v + 1]
            prev = v
        stop = cut if v < cut else N
        if v + 1 < stop:
            assert z[v] > z[v + 1] or special[v]
        if v + 2 < stop:
            assert z[v] > z[v + 2]
        if v + 3 < stop:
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
                    assert (
                        min(z[p >> 1], z[F[i - 1] >> 1]) < z[h + 1 + (z[h] < z[h + 1])]
                    )
            if h and special[h - 1] and z[h - 1] < z[h]:
                assert z[p >> 1] < z[h - 1]
    return gap


# Two bits per reverse index. Zero outside the short initial range.
# These tie choices are data, not assumptions about optimal play.
CODES = {
    13: 0x20,
    14: 0x0,
    15: 0x0,
    16: 0x4400,
    17: 0xA00,
    18: 0x208000,
    19: 0x200012C000,
    20: 0x4080000,
    21: 0x2000000000104C2000,
    22: 0x200000800000000,
    23: 0x20000C00000000005080000,
    24: 0x2000080000000000002000000224000,
    25: 0x20000000000000000000000000200000000000000410000,
    26: 0x10000000000000000000000000000000000000000000000000000000D4021000000,
    27: 0xC00080100000020120,
    28: 0x20000080800080000010300000,
    29: 0x1000003120120000,
    30: 0x200001C01010080,
    31: 0x50401102813C0000,
    32: 0x10000000002401044200,
    33: 0x80082120000,
    34: 0x8000000100020117110C00000,
    35: 0x10000000000070024818400C00,
    36: 0x100000000000000000000000040000000042101000,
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
        choice = (code >> (2 * v)) & 3 if v <= 600 else 0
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


def tile(h, j):
    """Check a self-contained branch using only slot counts and deadlines."""
    marks = bytearray(levels(h, j)[0])
    select(h, j, 0, marks)
    marks[0] = 0
    supply = []
    rows = [[], [], []]
    b = 0

    def emit(k, free, paired=False):
        if k <= 2:
            rows[k].append((len(supply), paired))
        supply.append(free)

    def visit(k, width):
        nonlocal b
        if k == 1:
            if marks[b] in (1, 2):
                emit(1, 1, True)
            emit(1, 2)
            b += 1
            return
        if k == 2 and marks[b] == 3:
            assert width == 4
            emit(2, 0, True)
            emit(1, 2)
        emit(k, int(width == 1))
        if width > 1:
            visit(k - 1, width - 1)
        visit(k - 1, width)

    visit(h, j)
    assert b == len(marks)
    demand = [1] * len(supply)
    for row in rows[1:]:
        for i, (v, paired) in enumerate(row):
            if paired:
                assert 0 < i and i + 2 < len(row)
                (a, pa), (_, pn) = row[i + 1 : i + 3]
                assert not pa and i + 2 + pn < len(row)
                # Two cherry leaves, one due before the preceding block.
                u = row[i - 1][0]
                if i >= 2 and row[i - 2][1]:
                    u = row[i - 2][0]
                demand[u] += 1
                # a's leaf (if any) is due before v. The next spine
                # vertex in auxiliary order loses its source leaf.
                demand[v] += demand[a]
                demand[a] = 0
                demand[row[i + 2 + pn][0]] -= 1
    queue = j
    for need, give in zip(demand, supply):
        assert 0 <= need <= queue
        queue += give - need
    assert queue == j + 1
    assert len(supply) >= A[h][j] - 1
    return len(supply) - (A[h][j] - 1)


def asymptotic_check():
    r = Fraction(618033988, 10**9)
    assert r * r + r < 1
    value = sum(tile(12, j) * r ** (14 + j) for j in range(4, 29))
    assert value > Fraction(1176, 10000)
    return value


def certify(t, witness):
    asymptotic_check()
    N, first, F, z, special = generate(t)
    count = special.count(1)
    extra = N + 1 - formula(t)
    assert extra > 0 and N + 1 <= formula(t + 1)
    if t in (34, 36):
        assert (extra, count) == {34: (300042, 323302), 36: (760021, 819985)}[t]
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
    assert 0 <= code < 1 << 1202
    assert replay(N, F, special, code) == gap
    print(
        "leaves",
        N + 1,
        "extra",
        extra,
        "side",
        count,
        "distance",
        gap,
        "sha256",
        digest.hexdigest(),
    )
    return gap


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--deficit", type=int, choices=sorted(CODES), default=36)
    parser.add_argument("--witness", action="store_true")
    args = parser.parse_args()
    if args.witness and args.deficit > 20:
        parser.error("text witness available for deficits 13 to 20")
    answer = certify(args.deficit, args.witness)
    print(json.dumps({"interval": [str(answer), str(answer)]}))
