"""Exact integer HSPR certificate and capacity cross-check.

The spine and detached-branch construction and the rank-by-rank path
search are based on lucasfreund2-cmd's desk #4346, credited in README.
This implementation stores the trees and the path in packed arrays.
"""

from array import array
from functools import lru_cache
from hashlib import sha256
import argparse
import json
import sys


LIMIT = 128
DEFICIT = 34
SEARCH_TOP = 900
BACKTRACK_TOP = 450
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


def check_tree(parents, internal):
    assert len(parents) == 2 * internal + 1 and parents[0] == -1
    degree = bytearray(internal)
    for child in range(1, len(parents)):
        parent = parents[child]
        assert 0 <= parent < min(internal, child)
        degree[parent] += 1
    assert degree.count(2) == internal


def replay(source, target, positions, path, deficit):
    internal = len(source) // 2
    seen = bytearray(len(positions))
    for position in positions:
        assert 0 <= position < len(seen) and not seen[position]
        seen[position] = 1
    check_tree(source, internal)
    check_tree(target, internal)
    assert all(source[v] == v - 1 for v in range(internal))

    def score(parents):
        return sum(positions[v] < positions[parents[v]]
                   for v in range(1, len(parents)))

    source_score, target_score = score(source), score(target)
    gap = source_score - target_score
    assert gap == 2 * internal - deficit
    assert len(path) == 3 * gap and gap > 3 * (internal - 1) // 2
    current = source[:]
    triples = iter(path)
    for v, x, y in zip(triples, triples, triples, strict=True):
        assert 0 < v < internal and v < x <= 2 * internal and v < y <= 2 * internal
        assert current[x] == v and 0 <= current[y] < v
        current[x], current[v], current[y] = current[v], current[y], v
    assert current == target
    return source_score, target_score, gap


def update_digest(digest, values):
    if sys.byteorder == "little":
        digest.update(values)
    else:
        copy = values[:]
        copy.byteswap()
        digest.update(copy)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--capacities-only", action="store_true")
    parser.add_argument("--witness", metavar="FILE", help="write packed witness")
    args = parser.parse_args()
    if not __debug__ or array("i").itemsize != 4:
        raise RuntimeError("Requires assertions and 32-bit signed array elements")
    sys.setrecursionlimit(5000)
    assert tuple(best(t)[0] for t in range(2, 8)) == (2, 3, 5, 8, 12, 19)
    for t in range(2, LIMIT + 1):
        assert best(t)[0] == formula(t), t
    print("capacity formula agrees with spine table for t=2..128", flush=True)
    if args.capacities_only:
        return
    t = DEFICIT
    leaves, m, w, backward = best(t)
    print(f"t={t} leaves={leaves} m={m} w={w} backward={backward}", flush=True)
    source, target, positions = trees(t)
    path = route(source, target, positions)
    a, b, distance = replay(source, target, positions, path, t)
    print(f"scores {a} {b}; legal moves {distance}", flush=True)
    arrays = source, target, positions, path
    digest = sha256()
    for values in arrays:
        update_digest(digest, values)
    print(f"witness sha256 {digest.hexdigest()}", flush=True)
    if args.witness:
        with open(args.witness, "wb") as file:
            for values in arrays:
                if sys.byteorder == "little":
                    values.tofile(file)
                else:
                    copy = values[:]
                    copy.byteswap()
                    copy.tofile(file)
    print(json.dumps({"interval": [str(distance), str(distance)]}))


if __name__ == "__main__":
    main()
