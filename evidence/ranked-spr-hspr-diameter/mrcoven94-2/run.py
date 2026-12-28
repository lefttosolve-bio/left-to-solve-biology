"""RSPR and HSPR certificates beyond the caterpillar ascent capacity.

The spine generator and path finder adapt TheBeems-3 (#384) and
lucasfreund2-cmd-2. The added cherries and rank permutation bound
are described in README.md.
"""

if not __debug__:
    raise SystemExit(1)

from array import array
from functools import lru_cache
from hashlib import sha256
import argparse
import json
import sys


LIMIT = 34
SEARCH_TOP = 900
BACKTRACK_TOP = 115
BACKTRACK_LIMIT = 12_000
TRIAL_LIMIT = 1_000


def pascal_prefixes(limit):
    a = [[1] * (limit + 1) for _ in range(limit + 1)]
    for h in range(1, limit + 1):
        for w in range(1, limit + 1):
            a[h][w] = a[h - 1][w] + a[h - 1][w - 1]
    return a


A = pascal_prefixes(LIMIT)


@lru_cache(maxsize=None)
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
    return 1 + sum(max(A[s - w][w] for w in range(s + 1))
                   for s in range(t - 1))


def trees(t):
    n, m, w, backward = best(t)
    internal = n - 1
    by_height = [array("i") for _ in range(m + 1)]
    parents_in_order = array("i")

    def vertex(h, p):
        at = len(parents_in_order)
        by_height[h].append(at)
        parents_in_order.append(p)
        return at

    def branch(h, width, p):
        if h and width:
            at = vertex(h, p)
            branch(h - 1, width - 1, at)
            branch(h - 1, width, at)
            return at

    detached = {}
    for h in reversed(backward):
        detached[h] = branch(h, w - len(backward) + len(detached), -1)
    p = -1
    width = w
    for h in range(m, 0, -1):
        p = vertex(h, p)
        if h in detached:
            parents_in_order[detached[h]] = p
            width -= 1
        else:
            branch(h - 1, width - 1, p)
    assert len(parents_in_order) == internal

    # Internal identifier 0 has highest rank. Within a height,
    # later vertices in the score order have higher rank.
    rank_ids = array("i", [0]) * internal
    target = array("i", [-1])
    target_slots_left = bytearray([2]) * internal
    identifier = 0
    for level in reversed(by_height):
        for at in reversed(level):
            rank_ids[at] = identifier
            identifier += 1
    for level in reversed(by_height):
        for at in reversed(level):
            p = parents_in_order[at]
            if p >= 0:
                parent = rank_ids[p]
                target.append(parent)
                target_slots_left[parent] -= 1
            else:
                assert rank_ids[at] == 0
    del by_height, parents_in_order

    # Match the leaf slots in reverse internal order, rotating the
    # target's slots by the leaf deficit so almost all assignments
    # place the source parent strictly later in the score order.
    source = array("i", range(-1, internal - 1))
    shift = w + 1 - len(backward)
    target_prefix = array("i")
    for identifier in reversed(rank_ids):
        source.append(identifier)
        if identifier == internal - 1:
            source.append(identifier)
        for _ in range(target_slots_left[identifier]):
            if len(target_prefix) < shift:
                target_prefix.append(identifier)
            else:
                target.append(identifier)
    target.extend(target_prefix)

    positions = array("i", [0]) * (2 * internal + 1)
    leaf = 2 * internal
    at = 0
    for identifier in rank_ids:
        while leaf >= internal and source[leaf] == identifier:
            positions[leaf] = at
            at += 1
            leaf -= 1
        positions[identifier] = at
        at += 1
    assert leaf == internal - 1 and at == len(positions)
    assert len(source) == len(target) == len(positions)
    return source, target, positions


def zeros(n):
    return array("i", [0]) * n


def expand(t):
    # Old reverse indices are 0..N-1. In the source each vertex
    # except N-1 has one leaf child. Find the local replacements.
    s, q, z = trees(t)
    N = len(s) // 2
    assert N + 1 == formula(t)
    first = max(i for i in range(1, N) if z[i-1] < z[i])
    at, other = zeros(N), zeros(N)
    for y in range(N, 2*N+1):
        at[s[y]] = y
        other[q[y]] ^= y  # xor with one child to obtain the other
    bump = bytearray(N)
    edits = []
    last = -10
    for w in range(first+1, N-2):
        if w - last < 3:
            continue
        h, j, k, u = w-1, w+1, w+2, q[w]
        a, c = at[h], at[u]
        if not (z[k] < z[j] < z[u] < z[w] < z[h]
                and q[a] == j and q[c] == k and q[at[w]] >= k):
            continue
        b = other[j] ^ a
        if not (N <= b <= 2*N and q[b] == j and z[s[b]] > z[w]):
            continue
        edits.append((w, a, c, b))
        bump[w] = 1
        last = w

    # Insert one index immediately before each selected w.
    f = zeros(N)
    m = 0
    for x in range(N):
        m += bump[x]
        f[x] = x + m
    n = N + m
    S, T, Z = (zeros(2*n+1) for _ in range(3))
    S[0] = T[0] = -1
    for x in range(1, N):
        S[f[x]], T[f[x]] = f[x-1], f[q[x]]
    for x in range(N):
        Z[f[x]] = 6*z[x]+3
    for y in range(N, 2*N+1):
        S[y+m], T[y+m] = f[s[y]], f[q[y]]

    used = bytearray(2*N+1)
    for idx, (w, a, c, b) in enumerate(edits):
        for y in (a, b, c):
            assert not used[y]
            used[y] = 1
        v = f[w]-1
        S[v], T[v], T[v+1] = v-1, f[q[w]], v
        Z[v] = Z[v+1]-3
        S[a+m], T[c+m], T[b+m] = v, v+2, v
        S[n+N+1+idx], T[n+N+1+idx] = v, v+3

    # Space for two leaves after every internal point.
    slots = bytearray(n)
    for y in range(n, 2*n+1):
        k = T[y]
        slots[k] += 1
        Z[y] = Z[k] + slots[k]
    return S, T, Z


def lower(S, T, z):
    # All hypotheses checked on the actual pair, independently of expand.
    n = len(S) // 2
    assert len(S) == len(T) == len(z) == 2*n+1
    bound = 12*n+6
    seen = bytearray(bound)
    for a in z:
        assert 0 <= a < bound and not seen[a]
        seen[a] = 1
    del seen

    def score(p):
        assert p[0] == -1
        degree = bytearray(n)
        value = 0
        for x in range(1, 2*n+1):
            h = p[x]
            assert 0 <= h < n and h < x
            degree[h] += 1
            value += z[x] < z[h]
        assert degree.count(2) == n
        return value

    gap = score(S) - score(T)
    # Branch v and the following spine node v+1 share parent v-1.
    branches = [i-1 for i in range(1, n) if S[i] != i-1]
    assert branches
    special = bytearray(n)
    last = -4
    for v in branches:
        assert 1 <= v and v+2 < n and v-last >= 4
        assert S[v] == S[v+1] == v-1
        special[v] = 1
        last = v

    # In this suffix only the adjacent pairs (v,v+1) can rise.
    # Differences 2 and 3 generate every integer >=2.
    for i in range(branches[0]-1, n-1):
        assert (z[i] < z[i+1]) == special[i]
        if i+2 < n:
            assert z[i] > z[i+2]
        if i+3 < n:
            assert z[i] > z[i+3]
    early = bytearray(n)
    for y in range(n, 2*n+1):
        i = S[y]
        if special[i]:
            assert z[y] < z[i]
            if z[y] < z[i+2]:
                early[i] = 1
        if i and special[i-1]:
            assert z[y] < z[i-1]
    assert all(early[v] for v in branches)
    return gap, len(branches)


def child_columns(parents):
    internal = len(parents) // 2
    first = array("i", [-1]) * internal
    second = first[:]
    for child in range(1, len(parents)):
        p = parents[child]
        if first[p] < 0:
            first[p] = child
        else:
            assert second[p] < 0
            second[p] = child
    return first, second


def route(source, target, positions):
    """Fix child pairs from lowest internal rank up."""
    internal = len(source) // 2
    parents = source[:]
    first, second = child_columns(parents)
    want_first, want_second = child_columns(target)
    path = array("i")

    def replace(p, old, new):
        if first[p] == old:
            first[p] = new
        else:
            assert second[p] == old
            second[p] = new

    def act(v, x, y):
        h, k = parents[v], parents[y]
        replace(h, v, x)
        replace(k, y, v)
        replace(v, x, y)
        parents[x], parents[v], parents[y] = h, k, v

    def can_move(v, x, y, z_v, z_h):
        k = parents[y]
        if k >= v:
            return False
        z_x, z_y, z_k = positions[x], positions[y], positions[k]
        return ((z_x < z_v) + (z_v < z_h) - (z_x < z_h) == 1
                and (z_y < z_v) + (z_v < z_k) - (z_y < z_k) == 0)

    def candidates(v):
        x1, x2 = first[v], second[v]
        y1, y2 = want_first[v], want_second[v]
        if x1 > x2:
            x1, x2 = x2, x1
        xs = tuple(x for x in (x1, x2) if target[x] != v)
        ys = tuple(y for y in (y1, y2) if parents[y] != v)
        return xs, ys

    def retreat(length):
        while len(path) > length:
            v, x, y = path[-3:]
            act(v, y, x)
            del path[-3:]

    # The bulk search takes the first score-decreasing possibility.
    # The restricted search near the root tests alternative move orders.
    search_top = min(SEARCH_TOP, internal - 1)
    backtrack_top = min(BACKTRACK_TOP, search_top)
    v = internal - 1
    while v > search_top:
        x1, x2 = first[v], second[v]
        if target[x1] == target[x2] == v:
            v -= 1
            continue
        zs, zh = positions[v], positions[parents[v]]
        xs, ys = candidates(v)
        move = next(((x, y) for x in xs for y in ys
                     if can_move(v, x, y, zs, zh)), None)
        if move is None:
            raise RuntimeError(f"No greedy move at identifier {v}")
        x, y = move
        act(v, x, y)
        path.extend((v, x, y))

    calls = 0

    def backtrack(v):
        nonlocal calls
        while v and target[first[v]] == target[second[v]] == v:
            v -= 1
        if v == 0:
            return True
        calls += 1
        if calls > BACKTRACK_LIMIT:
            return False
        zv, zh = positions[v], positions[parents[v]]
        xs, ys = candidates(v)
        for x in xs:
            for y in ys:
                if can_move(v, x, y, zv, zh):
                    act(v, x, y)
                    path.extend((v, x, y))
                    if backtrack(v):
                        return True
                    retreat(len(path) - 3)
        return False

    # Stable 32-bit LCG for tie choices. Its output only changes search
    # order; the resulting certificate is checked from a fresh source.
    bulk_length = len(path)
    for trial in range(TRIAL_LIMIT):
        state = trial
        calls = 0
        v = search_top
        while v > backtrack_top:
            if target[first[v]] == target[second[v]] == v:
                v -= 1
                continue
            zv, zh = positions[v], positions[parents[v]]
            xs, ys = candidates(v)
            moves = [(x, y) for x in xs for y in ys
                     if can_move(v, x, y, zv, zh)]
            if not moves:
                break
            state = (1_664_525 * state + 1_013_904_223) & 0xFFFFFFFF
            x, y = moves[(state >> 16) % len(moves)]
            act(v, x, y)
            path.extend((v, x, y))
        if v == backtrack_top and backtrack(v):
            assert parents == target
            return path
        retreat(bulk_length)
    raise RuntimeError("Restricted route search exhausted")


def replay(S, T, path):
    n = len(S)//2
    assert len(path) % 3 == 0
    p = S[:]
    it = iter(path)
    for v, x, y in zip(it, it, it):
        assert 0 < v < n and v < x <= 2*n and v < y <= 2*n
        h, k = p[v], p[y]
        assert p[x] == v and 0 <= h < v and 0 <= k < v
        p[x], p[v], p[y] = h, k, v
    assert p == T
    return len(path)//3


def certify(t, witness):
    S, T, z = expand(t)
    n = len(S)//2 + 1
    gap, count = lower(S, T, z)
    assert n == formula(t) + count <= formula(t+1)
    assert gap == 2*n-2-t > 3*(n-2)//2
    path = route(S, T, z)
    assert replay(S, T, path) == gap
    digest = sha256()
    for name, data in (("S", S), ("T", T), ("z", z), ("moves", path)):
        assert data.itemsize == 4
        if witness:
            print(name, end="")
            for j in range(0, len(data), 4096):
                print("", *data[j:j+4096], end="")
            print()
        if sys.byteorder != "little":
            data.byteswap()
        digest.update(data)
    print("deficit", t, "leaves", n, "added cherries", count,
          "distance", gap, "sha256", digest.hexdigest(), flush=True)
    return gap


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--deficit", type=int, default=34)
    parser.add_argument("--witness", action="store_true")
    args = parser.parse_args()
    assert 13 <= args.deficit <= 34
    answer = certify(args.deficit, args.witness)
    print(json.dumps({"interval": [str(answer), str(answer)]}))
