"""Exact RSPR diameters for eight and nine labelled leaves."""
import json
import sys

import numpy as np


def labelled(n):
    # Every chronological unordered choice of two live lineages gives one tree.
    codes = np.zeros(1, dtype=np.uint64)
    active = np.arange(n, dtype=np.uint8)[None, :]
    for rank in range(n, 2 * n - 1):
        m = active.shape[1]
        new_shape, new_codes = [], []
        for i in range(m):
            for j in range(i + 1, m):
                # Both child IDs still have zero in their parent field.
                h = 4 * active[:, i].astype(np.uint64)
                k = 4 * active[:, j].astype(np.uint64)
                new_codes.append(codes | (np.uint64(rank) << h) | (np.uint64(rank) << k))
                keep = [a for a in range(m) if a not in (i, j)]
                z = np.concatenate((active[:, keep], np.full((len(codes), 1), rank, dtype=np.uint8)), axis=1)
                new_shape.append(z)
        codes = np.concatenate(new_codes)
        active = np.concatenate(new_shape, axis=0)
    codes.sort()
    expected = 1
    for i in range(2, n + 1):
        expected *= i * (i - 1) // 2
    if len(codes) != expected or np.any(codes[1:] == codes[:-1]):
        raise ValueError("incorrect labelled tree enumeration")
    return codes


def source_shapes(n):
    # One representative: assign unseen leaf labels in first-coalescence order.
    limit = 2 * n - 1
    saved = []

    def visit(rank, unseen, active, code):
        if rank == limit:
            if unseen != n or active != (rank - 1,):
                raise ValueError("malformed history")
            saved.append(code)
            return
        alternatives = []
        if unseen + 1 < n:
            alternatives.append((unseen, unseen + 1, unseen + 2))
        if unseen < n:
            alternatives.extend((unseen, a, unseen + 1) for a in active)
        alternatives.extend((a, b, unseen) for i, a in enumerate(active) for b in active[i + 1:])
        for a, b, u in alternatives:
            rest = tuple(x for x in active if x not in (a, b))
            c = code | (rank << (4 * a)) | (rank << (4 * b))
            visit(rank + 1, u, (*rest, rank), c)

    visit(n, 0, (), 0)
    if len(saved) != {7: 61, 8: 272}[n] or len(set(saved)) != len(saved):
        raise ValueError("incorrect source shape enumeration")
    return np.asarray(saved, dtype=np.uint64)


def adjacency(n, codes, chunk=8192):
    top = 2 * n - 2
    degree = (n - 1) * (n - 2)
    shifts = np.arange(top, dtype=np.uint64) * 4
    edges = np.empty((len(codes), degree + n - 3), dtype=np.uint32)
    for first in range(0, len(codes), chunk):
        last = min(first + chunk, len(codes))
        values = codes[first:last]
        parents = ((values[:, None] >> shifts) & 15).astype(np.uint8)
        start_col = 0
        for i in range(n, top):
            k = top - i
            children = np.nonzero(parents == i)[1].reshape(len(values), 2)
            cut_below = np.nonzero(parents[:, :i] > i)[1].reshape(len(values), k)
            q = np.take_along_axis(parents, cut_below, axis=1).astype(np.uint64)
            pi = parents[:, i].astype(np.uint64)
            first_two = (
                values[:, None]
                ^ ((pi[:, None] ^ q) << np.uint64(4 * i))
                ^ ((q ^ np.uint64(i)) << (4 * cut_below.astype(np.uint64)))
            )
            for j in (0, 1):
                s = 4 * children[:, j].astype(np.uint64)
                new = first_two ^ (((pi ^ np.uint64(i)) << s)[:, None])
                loc = np.searchsorted(codes, new)
                if np.any(loc == len(codes)) or np.any(codes[loc] != new):
                    raise ValueError("neighbour missing")
                edges[first:last, start_col:start_col + k] = loc
                start_col += k
        if start_col != degree:
            raise ValueError("incorrect HSPR degree")
        for i in range(n, top - 1):
            j = i + 1
            mapped = np.where(parents == i, j, np.where(parents == j, i, parents)).astype(np.uint64)
            mapped[:, [i, j]] = mapped[:, [j, i]]
            enc = np.bitwise_or.reduce(mapped << shifts, axis=1)
            enc = np.where(parents[:, i] == j, values, enc)
            loc = np.searchsorted(codes, enc)
            if np.any(loc == len(codes)) or np.any(codes[loc] != enc):
                raise ValueError("rank-swap destination missing")
            edges[first:last, start_col] = loc
            start_col += 1
        if start_col != degree + n - 3:
            raise ValueError("incorrect padded RSPR degree")
    return edges


def diameter(n, trace=False):
    codes = labelled(n)
    rep = source_shapes(n)
    anchors = np.searchsorted(codes, rep)
    if np.any(codes[anchors] != rep):
        raise ValueError("source missing")
    edges = adjacency(n, codes)
    if trace:
        print("graph", len(codes), edges.shape[1], len(rep), file=sys.stderr, flush=True)
    words = (len(rep) + 63) // 64
    bits = np.zeros((len(codes), words), dtype=np.uint64)
    after = np.empty_like(bits)
    desired = np.full(words, np.iinfo(np.uint64).max, dtype=np.uint64)
    if len(rep) % 64:
        desired[-1] = np.uint64((1 << (len(rep) % 64)) - 1)
    for i, v in enumerate(anchors):
        bits[v, i // 64] |= np.uint64(1 << (i % 64))
    for level in range(1, 2 * (n - 2) + 1):
        for lo in range(0, len(codes), 8192):
            hi = min(lo + 8192, len(codes))
            np.bitwise_or.reduce(bits[edges[lo:hi]], axis=1, out=after[lo:hi])
            np.bitwise_or(after[lo:hi], bits[lo:hi], out=after[lo:hi])
        bits, after = after, bits
        if trace:
            print("level", level, "incomplete targets", np.count_nonzero(np.any(bits != desired, axis=1)), file=sys.stderr, flush=True)
        if np.all(bits == desired):
            return level
    raise ValueError("contradicts the published diameter upper bound")


N = 9
TOP = 2 * N - 2
SOURCE = 275825963147840
TARGET = 280704721160731
SHIFTS = np.arange(TOP, dtype=np.uint64) * 3
DEGREE = (N - 1) * (N - 2) + N - 3


def nine_neighbours(codes):
    out = np.empty((len(codes), DEGREE), dtype=np.uint64)
    for begin in range(0, len(codes), 8192):
        end = min(begin + 8192, len(codes))
        chunk = codes[begin:end]
        p = ((chunk[:, None] >> SHIFTS) & 7).astype(np.uint8) + N
        slot = 0
        for i in range(N, TOP):
            width = TOP - i
            children = np.nonzero(p == i)[1].reshape(len(chunk), 2)
            splice = np.nonzero(p[:, :i] > i)[1].reshape(len(chunk), width)
            q = np.take_along_axis(p, splice, axis=1).astype(np.uint64)
            old = p[:, i].astype(np.uint64)
            s = chunk[:, None] ^ (((old[:, None] - N) ^ (q - N)) << np.uint64(3 * i))
            s ^= (((q - N) ^ np.uint64(i - N)) << (3 * splice.astype(np.uint64)))
            for c in (0, 1):
                z = ((old - N) ^ np.uint64(i - N)) << (3 * children[:, c].astype(np.uint64))
                out[begin:end, slot:slot + width] = s ^ z[:, None]
                slot += width
        for i in range(N, TOP - 1):
            j = i + 1
            mapped = np.where(p == i, j, np.where(p == j, i, p)).astype(np.uint64) - N
            mapped[:, [i, j]] = mapped[:, [j, i]]
            enc = np.bitwise_or.reduce(mapped << SHIFTS, axis=1)
            out[begin:end, slot] = np.where(p[:, i] == j, chunk, enc)
            slot += 1
        if slot != DEGREE:
            raise ValueError("incorrect move count")
    return out.reshape(-1)


def nine_ball(source, radius, do_trace=False):
    frontier = np.asarray([source], dtype=np.uint64)
    seen = frontier.copy()
    counts = [1]
    for _ in range(radius):
        reach = np.unique(nine_neighbours(frontier))
        frontier = np.setdiff1d(reach, seen, assume_unique=True)
        seen = np.union1d(seen, frontier)
        counts.append(len(frontier))
        if do_trace:
            print(source, len(counts) - 1, counts[-1], len(seen), file=sys.stderr, flush=True)
    return seen, counts



def verify_tree(code):
    parents = [((code >> (3 * i)) & 7) + N for i in range(TOP)]
    if any(p <= i or p > TOP for i, p in enumerate(parents)):
        raise ValueError("malformed endpoint ranks")
    if any(parents.count(rank) != 2 for rank in range(N, TOP + 1)):
        raise ValueError("malformed binary endpoint")


if __name__ == "__main__":
    tracing = bool(sys.argv[1:])
    if sys.argv[1:] == ["--self-test"] and diameter(7, trace=True) != 7:
        raise ValueError("seven-leaf regression control")
    if diameter(8, trace=tracing) != 9:
        raise ValueError("eight-leaf prerequisite")
    verify_tree(SOURCE)
    verify_tree(TARGET)
    a, ac = nine_ball(SOURCE, 5, tracing)
    b, bc = nine_ball(TARGET, 5, tracing)
    if ac != [1, 59, 1680, 29829, 351678, 2686745]:
        raise ValueError("source ball count mismatch")
    if bc != [1, 60, 1725, 30699, 361505, 2760850]:
        raise ValueError("target ball count mismatch")
    if len(np.intersect1d(a, b, assume_unique=True)):
        raise ValueError("a path of length at most ten exists")
    # Rank-one cherry alignment and contraction give the upper bound 9+2.
    print(json.dumps({"interval": ["11", "11"]}))
