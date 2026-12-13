# SPDX-License-Identifier: Apache-2.0
"""Exponential first passage percolation with adjacent flank records in phase G.

Adapted from rajsqr-1 (desk #2575, #2561-63), based on green87945-1
(PR #279, Apache-2.0, d0807df4b592cf5891c055cb1d5353603750865a).
This version builds on vick33-1 #3243 (7a2bbfada31b3ea3cbcc9e49dba309c46f140aa6).
Adapted from ururk-3, PR #342 (fc125b9ae3160b3a6576169d7d7dd0aa0a3fc4ff).
Changes by matthew-walters: retain and refill lag 2 behind either backed
member of an adjacent leading pair with a trailing outside neighbor.
Revise the T codec, sweep order and edge storage accordingly.
Adapted from matthew-walters-1 (#361, 482345508af780139b2cad9d9133100ad41df7e5).
Changes by lucasfreund2-cmd: add G flank and deep leader records and clocks,
replace G indexing, add symmetry and initial-state checks.
"""
import numpy as np

N = 12
G, O, T, M = range(4)
# Digit -> set of lags, as a binary mask. Row zero is the anchor.
masks = ([0, 16, 8, 4, 12, 7, 15, 31], [0, 8, 4, 2, 6, 3, 7],
         [0, 8, 4, 2, 1, 5, 3, 7], [0, 4, 2, 1, 3])
weight = ([0, 2, 6, 9, 10, 11, 12, 12], [0, 1, 5, 6, 7, 8, 9],
          [0, 1, 3, 4, 5, 6, 7, 8], list(range(5)))
# G: (leader, left flank, right flank). 5 is the basic leader,
# 6 adds lag 3, 7 adds lags 3 and 4 (3 was already implied).
triples = np.array([(d, l, r)
                    for d in (5, 6, 7) for l in range(5) for r in range(5)
                    if d == 5 or (d == 6 and min(l, r) < 2 and max(l, r) >= 3)
                    or (d == 7 and min(l, r) == 0 and max(l, r) == 2)], np.int8)
codes = np.full((8, 5, 5), -1, np.int32)
assert len(triples) == 35
codes[tuple(triples.T)] = np.arange(len(triples))
sizes = [len(triples)*4**(N-3), 5**(N-1)+8*5**(N-3), (N-3+16)*4**(N-2), 5**(N-1)]
powers = {b: b**np.arange(N-1, dtype=np.int32) for b in [4, 5]}
S = 10**12


def words(p, addr):
    x = np.empty((N, len(addr)), np.int8)
    if p == G:
        x[0], x[1], x[-1] = triples[addr // 4**(N-3)].T
        for j in range(2, N-1):
            x[j] = addr % 4
            addr = addr // 4
        return x
    initial = addr
    x[0] = len(masks[p])-1
    b = 4 if p == T else 5
    for j in range(1, N-(p == T)):
        x[j] = addr % b
        addr = addr // b
    if p == O:
        x[0] = 5 + addr
        # The optional anchor occurs in just eight ordered neighbor pairs.
        ext = np.flatnonzero(addr)
        if len(ext):
            high = initial[ext] - 5**(N-1)
            for j in range(2, N-1):
                x[j,ext] = high % 5
                high = high // 5
            near, far = 3 + high//2 % 2, high % 2
            x[1,ext] = np.where(high < 4, near, far)
            x[-1,ext] = np.where(high < 4, far, near)
    if p == T:
        # Far pairs require two backed leaders. Adjacent pairs have
        # two anchor records and four possible records on the other side.
        pair = addr - (N-3)
        k = np.where(pair < 0, 2+addr, np.where(pair < 8, 1, N-1))
        col = np.arange(len(addr))
        x[-1] = 0
        x[-1] = x[k, col]
        x[0] = np.where(pair < 0, 6, 6 + (pair // 4) % 2)
        x[k, col] = np.where(pair < 0, 6, 4 + pair % 4)
    return x


def address(p, x):
    if p == G:
        key = codes[x[0], x[1], x[-1]]
        assert np.all(key >= 0)
        return powers[4][:-2] @ x[2:-1] + key*4**(N-3)
    if p == O:
        a = powers[5] @ x[1:]
        ext = np.flatnonzero(x[0] == 6)
        if len(ext):
            assert np.all(optional(x)[ext])
            l,r = x[1,ext],x[-1,ext]
            pair = np.where(l >= 3, (l-3)*2+r, 4+(r-3)*2+l).astype(np.int32)
            a[ext] = 5**(N-1)+pair*5**(N-3) + powers[5][:-2] @ x[2:-1,ext]
        return a
    if p == M:
        return powers[5] @ x[1:]
    # Move the final digit into the second leader's slot if it is earlier.
    k = x[1:].argmax(axis=0).astype(np.int32) + 1
    col = np.arange(len(k))
    lead = x[k, col]
    assert np.all(lead >= 4)
    a = powers[4][:-1] @ x[1:-1]
    a += powers[4][k-1]*(x[-1]-lead)
    adjacent = (k == 1) | (k == N-1)
    pair = (N-3) + 8*(k == N-1) + 4*(x[0]-6) + (lead-4)
    high = np.where(adjacent, pair, k-2).astype(np.int32)
    return a + high*4**(N-2)


def trailing_side(x):
    """Leader next to a leader on one side and lag 3 or empty on the other."""
    l, r = np.roll(x, 1, 0), np.roll(x, -1, 0)
    return ((l >= 4) & (r < 2)) | ((r >= 4) & (l < 2))


def optional(x):
    # In G one neighbor is at 2, the other empty or at 4.
    # In O one is at 1, the other empty or at 3.
    a, b = x[1], x[-1]
    return ((a >= 3) & (b < 2)) | ((b >= 3) & (a < 2))


def deep(x):
    # G: one flank starts at 3 and the other is empty.
    return ((x[1] == 2) & (x[-1] == 0)) | ((x[-1] == 2) & (x[1] == 0))


def admissible(p, x):
    if p == G:
        return (((x[1] != 4) | (x[2] < 2))
                & ((x[-1] != 4) | (x[-2] < 2)))
    if p == O:
        left, right = np.roll(x, 1, 0), np.roll(x, -1, 0)
        redundant = (x == 4) & (left >= 2) & (right >= 2)
        lone = (x == 3) & (left < 3) & (right < 3)
        return ((x[0] == 5) | optional(x)) & np.any(x[1:] >= 3, axis=0) & ~np.any(redundant | (lone & ((left < 2) | (right < 2))), axis=0)
    # Every run of leading rows contains a backed leader.
    if p == T:
        return np.all((x != 7) | trailing_side(x), axis=0)
    u = len(masks[p])-2
    ok = (x >= u).sum(0) >= 3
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
            cols = np.flatnonzero(x[j] >= (6 if p == T else 4))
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
        assert np.array_equal(address(p, x), a)
        low = a.copy()
        if p == G:
            rev = x[(-np.arange(N)) % N]
            assert np.all(admissible(G, rev))
            assert np.array_equal(words(G, address(G, rev)), rev)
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
                before = table[alt]
                assert np.all((before == -1) | (before == ids[cols]))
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
        elif p == T:
            kept = (3 if b & 2 else b & 5) if first == 1 else (first if first <= 8 else 0)
        else:
            kept = (b & 3) if first == 1 else (first if first <= 4 else 0)
        lut.append(masks[p].index(kept) if kept in masks[p] else -1)
    x = np.array(lut, np.int8)[bits]
    if p == G:
        x[0] = 5
        x[0, optional(x) & ((bits[0] & 8) != 0)] = 6
        x[0, deep(x) & ((bits[0] & 16) != 0)] = 7
        for f in (1, -1):
            keep = (x[f] == 3) & (x[2*f] < 2) & ((bits[f] & 8) != 0)
            x[f, keep] = 4
    if p == O:
        x[0] = 5 + (optional(x) & ((bits[0] & 4) != 0)).astype(np.int8)
        x[(x == 4) & (np.roll(x, 1, 0) >= 2) & (np.roll(x, -1, 0) >= 2)] = 3
    if p == T:
        x[(x == 6) & trailing_side(x) & ((bits & 4) != 0)] = 7
    assert x.min() >= 0
    return x


def restore(p, b):
    # If both neighbors trail this row, all the sites through the
    # nearer neighbor (or cutoff) have representatives. Bit j = lag j.
    limit = 1 << (4, 3, 3, 2)[p]
    first = np.where(b == 0, limit, b & -b)
    end = np.minimum(np.roll(first, 1, 0), np.roll(first, -1, 0))
    through = np.where((b != 0) & (first < end), 2 * end - first, 0)
    return b | through


def block(p, start, a, tables, copy_offset):
    x = words(p, a)
    b = restore(p, np.array(masks[p], np.int8)[x])
    # Slot zero advances. Other slots are indexed by 1 + target lag.
    rate = np.zeros((6, N, len(a)), np.int8)
    rate[0] = b & 1
    for j in range((5, 4, 4, 3)[p]):
        bit = 1 << j
        allowed = ((b == 0) | (bit < (b & -b))) & ((b & bit) == 0)
        if p == O and j == 2:
            allowed[0] |= (x[0] == 5) & optional(x)
            allowed |= (x == 3) & ~((np.roll(x, 1, 0) >= 2) & (np.roll(x, -1, 0) >= 2))
        if p >= T and j == 1:
            allowed |= (b & 3) == 1
        if p == T and j == 2:
            allowed |= (b == 1) | ((x == 6) & trailing_side(x))
        if p == G and j == 3:
            allowed[0] |= (x[0] == 5) & optional(x)
            for f in (1, -1):
                allowed[f] |= (x[f] == 3) & (x[2*f] < 2)
        if p == G and j == 4:
            allowed[0] |= (x[0] == 5) & deep(x)
        for src in (b << 1, b >> 1, np.roll(b, 1, 0), np.roll(b, -1, 0)):
            rate[j+1] += allowed & ((src & bit) != 0)
        assert not np.any(allowed & ((b & bit) != 0))
    count = rate.sum((0, 1), dtype=np.int32)
    assert rate.max() <= 4
    assert count.min() >= 1 and count.max() <= 96
    unique = np.count_nonzero(rate, axis=(0, 1)).astype(np.int32)
    offset = unique.cumsum(dtype=np.int32) - unique
    out = np.empty(int(offset[-1]+unique[-1]), np.int32)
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
            # Verify the lift on EVERY effective transition, including
            # any forced anchor bits. No inferred bit may appear for free.
            lifted = restore(dest, np.array(masks[dest], np.int8)[z])
            assert not np.any(lifted & ~y)
            addr = address(dest, z)
            assert addr.min() >= 0 and addr.max() < sizes[dest]
            assert np.array_equal(words(dest, addr), z)
            idx = tables[dest][addr]
            assert idx.min() >= 0
            if slot:
                assert idx.max() < start
            elif p == G:
                idx += copy_offset
                assert idx.min() >= copy_offset
            assert idx.max() < 2**28
            # Low two bits encode the number of source arrows minus one.
            out[cursor[c]] = 4*idx + (row[c]-1)
            cursor[c] += 1
    assert np.array_equal(cursor, offset+unique)
    return start, count.astype(np.int8), unique.astype(np.int8), out


def graph():
    tables, groups = {}, {}
    total = 0
    for p in (M, T, O, G):
        tables[p], groups[p], total = enumerate_phase(p, total)
        print("phase", p, "cumulative states", total, flush=True)
    print("G copy ends at", total*2-groups[G][0][0], flush=True)
    data = []
    first_g = groups[G][0][0]
    for p in (M, T, O, G):
        for start, a in groups.pop(p):
            data.append(block(p, start, a, tables, total-first_g))
        print("phase", p, "cumulative targets", sum(len(a[-1]) for a in data), flush=True)
        if p == T:
            del tables[M]

    assert tables[G][0] >= 0  # initial leader with all other rows empty
    x = words(G, np.zeros(1, np.int32))
    assert restore(G, np.array(masks[G], np.int8)[x])[:, 0].tolist() == [31]+[0]*(N-1)
    return data, first_g, total


def solve():
    if not __debug__:
        raise RuntimeError("Run without -O to retain certificate checks")
    data, first_g, total = graph()
    print("states", total, "arrows", sum(int(a[1].sum()) for a in data), "max rate", max(int(a[1].max()) for a in data), flush=True)
    v = np.zeros(total+total-first_g, np.int64)
    for step in range(1, 56):
        # Only advances G -> G can point into an overwritten phase.
        v[total:] = v[first_g:total]
        upper = -100*S
        for start, d, lengths, out in data:
            offset = lengths.cumsum(dtype=np.int32) - lengths
            old = v[start:start+len(d)]
            new = (S + np.add.reduceat(v[out >> 2]*((out & 3)+1), offset) + (d-1)) // d
            upper = max(upper, int((new-old).max()))
            assert new.min() >= -11*S and new.max() <= 411*S
            old[:] = new
        if step % 5 == 0:
            print("sweep", step, upper, flush=True)
        # Subtract a common constant before the next sweep.
        v[:total] -= v[0]
        assert v[:total].min() >= -10*S and v[:total].max() <= 10*S
    print('{"interval":["0.30","%d/%d"]}' % (upper, S))


if __name__ == "__main__":
    solve()
