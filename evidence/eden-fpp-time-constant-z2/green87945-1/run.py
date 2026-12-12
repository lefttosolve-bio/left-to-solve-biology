# SPDX-License-Identifier: Apache-2.0
"""Integer renewal certificate for exponential first passage percolation."""
import numpy as np

N = 12
G, O, T, M = range(4)
# Digit -> set of lags, as a binary mask. Row zero is the anchor.
masks = ([0, 16, 8, 4, 7], [0, 8, 4, 2, 6, 3],
         [0, 8, 4, 2, 1, 3], [0, 4, 2, 1, 3])
weight = ([0, 1, 2, 3, 4], [0, 1, 5, 6, 7, 8],
          list(range(6)), list(range(5)))
sizes = [4**(N-1), 5**(N-1), 2*(N-1)*4**(N-2), 5**(N-1)]
powers = {b: b**np.arange(N-1, dtype=np.int32) for b in [4, 5]}
S = 10**10


def words(p, addr):
    x = np.empty((N, len(addr)), np.int8)
    x[0] = len(masks[p])-1
    b = 4 if p in (G, T) else 5
    for j in range(1, N-(p == T)):
        x[j] = addr % b
        addr = addr // b
    if p == T:
        k = 1 + addr//2
        col = np.arange(len(addr))
        x[-1] = 0
        x[-1] = x[k, col]
        x[k, col] = 4 + addr%2
    return x


def address(p, x):
    if p != T:
        return powers[4 if p == G else 5] @ x[1:]
    # Move the final digit into the second leader's slot if it is earlier.
    k = x[1:].argmax(axis=0).astype(np.int32) + 1
    col = np.arange(len(k))
    lead = x[k, col]
    assert np.all(lead >= 4)
    a = powers[4][:-1] @ x[1:-1]
    a += powers[4][k-1]*(x[-1]-lead)
    return a + ((k-1)*2 + (lead-4))*4**(N-2)


def admissible(p, x):
    if p == G:
        return np.ones(x.shape[1], bool)
    if p == O:
        left, right = np.roll(x, 1, 0), np.roll(x, -1, 0)
        redundant = (x == 4) & (left >= 2) & (right >= 2)
        lone = (x == 3) & (left < 3) & (right < 3)
        return np.any(x[1:] >= 3, axis=0) & ~np.any(redundant | (lone & ((left < 2) | (right < 2))), axis=0)
    # Every run of leading rows contains a backed leader.
    u = len(masks[p])-2
    ok = (x >= u).sum(0) >= (2 if p == T else 3)
    pending = np.zeros_like(ok)
    backed = np.ones_like(ok)
    for d in x[1:]:
        ok &= ~(pending & (d < u))
        backed = (d > u) | ((d == u) & backed)
        pending = (d == u) & ~backed
    return ok


def variants(p, x):
    for j in range(N if p >= T else 1):
        if j == 0:
            cols = slice(None)
            y = x
        else:
            cols = np.flatnonzero(x[j] == len(masks[p])-1)
            if not len(cols):
                continue
            y = np.roll(x[:, cols], -j, axis=0)
        yield cols, address(p, y)
        yield cols, address(p, y[(-np.arange(N)) % N])


def enumerate_phase(p, start):
    table = np.full(sizes[p], -1, np.int32)
    pieces = {}
    for i in range(0, sizes[p], 250000):
        a = np.arange(i, min(i+250000, sizes[p]), dtype=np.int32)
        x = words(p, a)
        a = a[admissible(p, x)]
        x = words(p, a)
        low = a.copy()
        for cols, alt in variants(p, x):
            low[cols] = np.minimum(low[cols], alt)
        a = a[a == low]
        r = np.array(weight[p], np.int8)[words(p, a)].sum(0)
        for level in np.unique(r):
            pieces.setdefault(int(level), []).append(a[r == level])
    batches = []
    for level in sorted(pieces, reverse=True):
        group = np.concatenate(pieces.pop(level))
        for i in range(0, len(group), 80000):
            a = group[i:i+80000]
            ids = np.arange(start, start+len(a), dtype=np.int32)
            for cols, alt in variants(p, words(p, a)):
                table[alt] = ids[cols]
            batches.append((start, a))
            start += len(a)
    return table, batches, start


def encode(p, bits):
    # Each nonempty row keeps its frontmost site. Optional backing sites
    # depend on phase. G, O have a fixed leader at row zero.
    lut = []
    for b in range(64):
        first = b & -b
        if p == G:
            kept = first if first <= 16 else 0
        elif p == O:
            kept = (b & 6) if first == 2 else (first if first <= 8 else 0)
        else:
            kept = (b & 3) if first == 1 else (first if first <= (8 if p == T else 4) else 0)
        lut.append(masks[p].index(kept) if kept in masks[p] else -1)
    x = np.array(lut, np.int8)[bits]
    if p < T:
        x[0] = len(masks[p])-1
    if p == O:
        x[(x == 4) & (np.roll(x, 1, 0) >= 2) & (np.roll(x, -1, 0) >= 2)] = 3
    assert x.min() >= 0
    return x


def block(p, start, a, tables, copy_offset):
    x = words(p, a)
    b = np.array(masks[p], np.int8)[x]
    # Slot zero advances. Other slots are indexed by 1 + target lag.
    rate = np.zeros((6, N, len(a)), np.int8)
    rate[0] = b & 1
    for j in range((5, 4, 4, 3)[p]):
        bit = 1 << j
        allowed = ((b == 0) | (bit < (b & -b))) & ((b & bit) == 0)
        if p == O and j == 2:
            allowed |= (x == 3) & ~((np.roll(x, 1, 0) >= 2) & (np.roll(x, -1, 0) >= 2))
        if p >= T and j == 1:
            allowed |= b == 1
        for src in (b << 1, b >> 1, np.roll(b, 1, 0), np.roll(b, -1, 0)):
            rate[j+1] += allowed & ((src & bit) != 0)
    count = rate.sum((0, 1), dtype=np.int32)
    assert count.min() >= 1 and count.max() <= 96
    offset = count.cumsum(dtype=np.int32) - count
    out = np.empty(int(offset[-1]+count[-1]), np.int32)
    cursor = offset.copy()
    for slot in range(6):
        dest = p
        if slot == 0:
            dest = G if p < T else O
        elif slot == 1 and p != M:
            dest = T if p < T else M
        elif slot == 2 and p == G:
            dest = O
        for j in range(N):
            row = rate[slot, j]
            c = np.flatnonzero(row)
            if not len(c):
                continue
            y = b[:, c]
            if slot == 0:
                y = np.roll(y, -j, axis=0) << 1
                y[0] |= 1
            else:
                y[j] |= 1 << (slot-1)
            z = encode(dest, y)
            addr = address(dest, z)
            idx = tables[dest][addr]
            assert idx.min() >= 0
            if slot:
                assert idx.max() < start
            elif p == G:
                idx += copy_offset
            for k in range(int(row.max())):
                active = row[c] > k
                h = c[active]
                out[cursor[h]] = idx[active]
                cursor[h] += 1
    assert np.array_equal(cursor, offset+count)
    return start, count.astype(np.int8), offset, out


def graph():
    tables, groups = {}, {}
    total = 0
    for p in (M, T, O, G):
        tables[p], groups[p], total = enumerate_phase(p, total)
    data = []
    first_g = groups[G][0][0]
    for p in (M, T, O, G):
        for start, a in groups.pop(p):
            data.append(block(p, start, a, tables, total-first_g))
        if p == T:
            del tables[M]
    return data, first_g, total


def solve():
    data, first_g, total = graph()
    v = np.zeros(total+total-first_g, np.int64)
    for _ in range(30):
        # Only advances G -> G can point into an overwritten phase.
        v[total:] = v[first_g:total]
        upper = -100*S
        for start, d, offset, out in data:
            old = v[start:start+len(d)]
            new = (S + np.add.reduceat(v[out], offset) + (d-1)) // d
            upper = max(upper, int((new-old).max()))
            old[:] = new
        # Subtract a common constant before the next sweep.
        v[:total] -= v[0]
        assert v[:total].min() >= -10*S and v[:total].max() <= 10*S
    print('{"interval":["0.30","%d/%d"]}' % (upper, S))


solve()
