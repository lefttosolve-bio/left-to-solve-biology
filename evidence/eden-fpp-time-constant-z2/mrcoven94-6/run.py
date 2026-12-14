# SPDX-License-Identifier: Apache-2.0
"""mrcoven94-6 by @mrcoven94 with OpenAI Codex. Adapted from mrcoven94-5.
Add lag five, extend the distance filter, and change the layer budgets.
Cache the auxiliary table and use narrower products with wide reductions.
Earlier modification notices and credits follow.
"""
"""mrcoven94-5 by @mrcoven94 with Codex. Adapted from PR #610.
Use cumulative row sets, nested subset tables, conditional backing,
reflection at tied prefixes, and a short-memory walk lower bound.
Earlier modification notices and credits follow.
"""

"""13-row replay for mrcoven94-3, modified by @mrcoven94 with Codex.
Adapts @s-d-h desk #7882 (83c092b45a5357e05ff725262d91159ae5f43acb)
and @astandrik PR #559 (c2543bc19aeba5104256a92929b5cdf5a74b3951).
Use phase- and fragmentation-dependent retention, a split scan, bit-plane
transitions, canonical subset checks, local codebooks and a revised order.
Memory revision: verify lossless compressed address and control streams,
share expiring M prices with T, and use 64-address sparse rank pages.
Earlier change notices and credits follow.
"""
"""Selective retention and conditional recovery by @astandrik.
Relative to the 12-row program in #5462, use more residues, a coarser
last lag, a two-pass sparse index and independent lag filters in each
phase. Check all lifts before consulting auxiliary sites.
Earlier credits follow.
Short upper replay by @astandrik, three optional positions. The larger range and fragmentation
criterion follow @mrcoven94 (PR 419). I use a three-site lift, eight
prices, 2322 transition types and two packed arrays.
Code and earlier contributions from the two-site comparison follow.
Exponential first passage percolation with additional flanks in phases T and M.

Adapted by @astandrik (Codex, gpt-6) from @lucasfreund2-cmd's candidate
#4081 (PR #375 at a99dd535bfbe4c82734be6b5ae631cdb0161b88c).
Changes: infer guaranteed lag 2 next to an unbacked leader, keep and
refill the optional site next to a backed leader, and rank and pack the T
configurations by triples. Phase M also keeps the site on exposed
lag-one rows, with a special orientation only for tagged words.
The earlier G records are preserved.
Conditional costs, sparse ranks and the tagged lookup are adapted from
@aaroncaoyiran258, Left to Solve desk #4748, 2c8ad4522b14b58f39098dc1049a41a8d52e6a18.
New in this program: retain two optional sites jointly, also allowing a
fill from one into the other, compress 4-input transfer functions and
rates into 210 shapes, and use periodic extrapolation before certification.
Discard impossible pairs of ordinary rows in G, O and T. Check that the
remaining states are closed for every arrow in every condition.
This program integrates tagged M orientations and conditional sites.
It maps tags back to the original coordinates and audits the lifts in them.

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
if not __debug__:
    raise SystemExit(1)
from fractions import Fraction
import json
from time import monotonic_ns

t0 = monotonic_ns()
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np


N = 13

S = 10**8
B = (0, 0, 21, 14, 6, -1)
C = 2
F = 1
Q = 5


def log(*args):
    import resource

    print(
        (monotonic_ns() - t0) // 10**9,
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        *args,
        flush=True,
    )


def adjacent(a):
    """Sum over the four neighbors, dropping sites outside the recorded lags."""
    result = np.roll(a, 1, axis=1) + np.roll(a, -1, axis=1)
    result[1:] += a[:-1]
    result[:-1] += a[1:]
    return result


# Three positions. Each can be absent, present for free or copied
# from one of the three old bits. A bit cannot be copied twice.
# Maps are ranked in increasing base-five code, first digit fastest.
def shapes():
    code = np.full((125, 64), -1, np.int32)
    rates, flags = [], []
    for i in range(125):
        src = [i % 5, (i // 5) % 5, i // 25]
        copies = [v for v in src if v >= 2]
        if len(set(copies)) != len(copies):
            continue
        moved = []
        for m in range(8):
            active = (0, 1, m & 1, (m >> 1) & 1, (m >> 2) & 1)
            moved.append(sum(active[k] << j for j, k in enumerate(src)))
        for mask in range(8):
            for r in range(5 - mask.bit_count()):
                if r == mask == 0:
                    continue
                code[i, 8 * mask + r] = len(rates)
                rates.append([r + (mask & m).bit_count() for m in range(8)])
                flags.append(moved)
    assert len(flags) == 86 * 27
    return code, np.array(rates, np.int32).T.copy(), np.array(flags, np.uint32).T.copy()


CODE, RATES, FLAGS = shapes()
assert RATES.shape == FLAGS.shape == (8, 2322)
assert int(FLAGS.max()) < 8 and int(RATES.max()) <= 4


# Row sets encoded in N bits. All rotations, reflections and positional sums
# used below are tables indexed by such sets.
ALL = (1 << N) - 1
A = np.arange(ALL + 1, dtype=np.uint16)


def L(x):
    return ((x << 1) & ALL) | (x >> (N - 1))


def R(x):
    return (x >> 1) | ((x & 1) << (N - 1))


def nbr(x):
    return L(x) | R(x)


def get(t, i):
    return t.ravel()[i]


ROW = 1 << np.arange(N, dtype=np.int32)
sel = ((A[:, None] & ROW) != 0).astype(np.int32)
CH = np.maximum(np.bitwise_count(A & ~L(A)).astype(np.int8) - 1, 0)
# A frame 2a+e sends row i of the canonical state to (-1)^e (i-a).
ROWMAP = np.array(
    [((1 - 2 * (j % 2)) * (np.arange(N) - j // 2)) % N for j in range(2 * N)], np.int32
)
PULL = np.array([sel[:, row] @ ROW for row in ROWMAP], np.uint16)


def pull(f, y):
    return get(PULL, f * (ALL + 1) + y)


COMPOSE = np.zeros((2 * N, 2 * N), np.int32)
for i in range(2 * N):
    for j in range(2 * N):
        target = ROWMAP[i, ROWMAP[j]]
        (f,) = np.flatnonzero((ROWMAP == target).all(1))
        COMPOSE[i, j] = f
LOCATION = np.full((2 * N, 6 * N + 1), -1, np.int32)
for j in range(6):
    LOCATION[:, j * N : (j + 1) * N] = j * N + ROWMAP

pop = np.bitwise_count


def exposure(j, u, h1, h, w):
    """Admissible new rows at lag j, given the shallower layers."""
    rem = ALL ^ h
    p = B[j] - w - np.maximum(pop(rem).astype(np.int16) - 7, 0)
    near = rem & nbr(rem)
    x = np.where(p >= 0, rem, near)
    x = np.where(p >= -3, x, x & ~nbr(u if j == 2 else h1))
    x = np.where(p >= -6, x, x & ~nbr(h))
    x = np.where(p >= -9, x, x & ~nbr(nbr(h)))
    x = np.where(p >= -12, x, x & ~nbr(nbr(nbr(h))))
    return x * (p >= -16)


def parameters(u, v):
    h = u | v
    q = get(CH, u) + get(CH, h)
    return C * (pop(u).astype(np.int16) - 1) + F * pop(v & ~u) + 4 * q + np.maximum(pop(u).astype(np.int16) - 3, 0)


def subtable(k):
    mask = np.arange(1 << k, dtype=np.int32)
    r = np.zeros((len(mask), len(mask)), np.int32)
    for j in range(k):
        r += (((mask[:, None] & mask) >> j) & 1) << pop(mask[:, None] & ((1 << j) - 1))
    return r


K = 7
LOW = subtable(K)
HIGH = subtable(N - K)


def subindex(m, x):
    """Compress the selected bits of x, taking the lower seven first."""
    lm = m & 127
    return get(LOW, (lm << K) | (x & 127)) + (
        get(HIGH, ((m >> K) << (N - K)) | (x >> K)) << pop(lm)
    )


# Number the subsets of each mask in increasing order.
def expand(parent, j):
    m = np.empty(parent.shape[1], np.uint16)
    for i in range(0, len(m), 60000):
        u, v, *rest = parent[:, i : i + 60000]
        h1 = h = u | v
        w = parameters(u, v)
        for x in rest:
            h = h | x
            w += 4 * get(CH, h) + F * pop(x)
        m[i : i + len(u)] = exposure(j, u, h1, h, w)
    lengths = 1 << pop(m).astype(np.int32)
    end = lengths.cumsum(dtype=np.int32)
    base = end - lengths
    total = int(end[-1])
    children = np.empty((j + 1, total), np.uint16)
    chunk = 90000
    for i in range(0, len(m), chunk):
        z = slice(i, i + chunk)
        at = np.repeat(np.arange(i, i + len(m[z]), dtype=np.int32), lengths[z])
        a = slice(int(base[i]), int(end[z][-1]))
        children[:j, a] = parent.take(at, axis=1, mode="clip")
        num = np.arange(a.start, a.stop, dtype=np.int32) - get(base, at)
        bits = get(m, at)
        x = np.zeros(len(bits), np.uint16)
        while bits.any():
            x |= (bits & -bits) * (num & 1).astype(np.uint16)
            bits &= bits - 1
            num >>= 1
        assert np.array_equal(
            subindex(get(m, at), x) + get(base, at), np.arange(a.start, a.stop)
        )
        children[j, a] = x
    log("level", j, total)
    return children, (base, m)


def fronts():
    # First minimize the leader mask, then the retained lag-one mask.
    low = PULL.min(0)
    us = np.flatnonzero((low == A) & (A > 0))
    table = np.full((len(us), len(A)), -1, np.int32)
    offsets = np.full(len(A), -1, np.int32)
    offsets[us] = np.arange(len(us), dtype=np.int32) * len(A)
    anchor = PULL.argmin(0).astype(np.int32)
    initial = []
    count = 0
    for i, a in enumerate(us):
        u = np.uint16(a)
        sym = np.flatnonzero(PULL[:, a] == u)
        allowed = (ALL ^ u) | nbr(ALL ^ u)
        bare = u & ~A
        ok = ((A & ~allowed) == 0) & ((bare & ~nbr(u)) == 0)
        ok &= (bare & ~L(u) & R(bare) & ~R(R(u))) == 0
        ok &= CH[a] + get(CH, A | u) <= Q
        v = A[ok]
        if not len(v):
            continue
        variants = PULL[sym[:, None], v]
        best = variants.min(0)
        loc = np.flatnonzero(v == best)
        initial.append(np.stack((np.full_like(v[loc], u), v[loc])))
        dest = np.searchsorted(v[loc], best)
        assert np.array_equal(v[loc][dest], best)
        table[i, v] = (count + dest) * 32 + sym[variants.argmin(0)]
        count += len(loc)
    log("prefix", count)
    return np.concatenate(initial, axis=1), (anchor, offsets, table)


def enumerate_all():
    x, first = fronts()
    trie = []
    for j in range(2, 6):
        x, part = expand(x, j)
        trie.append(part)
    total = x.shape[1]
    tie = np.zeros(len(A), np.int32)
    for j in range(1, 2 * N, 2):
        tie[PULL[j] == A] = j
    alias = np.zeros(total, np.int32)
    for at in range(0, total, 64000):
        part = x[:, at : at + 64000]
        g = get(tie, part[0])
        ix = np.flatnonzero((g > 0) & (pull(g, part[1]) == part[1]))
        if len(ix):
            dest, _ = identify(pull(g[ix], part[:, ix]), (first, trie, None))
            use = dest < at + ix
            alias[at + ix[use]] = 32 * dest[use] + g[ix[use]]
    key = np.empty(total, np.int32)
    delta = np.empty(total, np.int16)
    for i in range(0, total, 90000):
        u, v, w, t, z, rear = x[:, i : i + 90000]
        code = pop(u).astype(np.int32) * 16 + pop(v & ~u)
        delta[i : i + len(u)] = pop(u).astype(np.int16) * 16 + pop(v & u)
        key[i : i + len(u)] = (((code * 16 + pop(w)) * 16 + pop(t)) * 16 + pop(z)) * 16 + pop(rear)
        w |= (u | v) & ~nbr(u | v)
    key = (np.bincount(key) > 0).cumsum(dtype=np.int32)[key] + delta
    del delta
    key[alias > 0] = 0
    total = int(np.count_nonzero(key))

    order = np.argsort(-key, kind="stable")[:total].astype(np.int32)
    address = alias
    address[order] = 32 * np.arange(total, dtype=np.int32)
    ix = np.flatnonzero(address & 31)
    peer = address[ix] >> 5
    assert not (address[peer] & 31).any()
    address[ix] = address[peer] + (address[ix] & 31)
    del ix, peer
    states = np.empty((total, 6), np.uint16)
    for i in range(0, total, 50000):
        states[i : i + 50000] = x.take(order[i : i + 50000], axis=1, mode="clip").T
    del x, key, order
    starts = int(np.count_nonzero(states[:, 0] != 1))
    assert np.all(states[starts:, 0] == 1) and np.all(states[:starts, 0] != 1)
    assert np.all((states[:, 0] & 1) == 1)
    log("states", total, "starts", total - starts)
    return states, starts, (first, trie, address)


def identify(y, lookup):
    """Project arrivals into the subset trie and compose all row maps."""
    (anchor, offsets, table), trie, address = lookup
    f = get(anchor, y[0])
    u = pull(f, y[0])
    v = pull(f, y[1]) & ((u ^ ALL) | nbr(u ^ ALL))
    idx = get(table, get(offsets, u) + v)
    assert idx.min() >= 0, (u[idx.argmin()], v[idx.argmin()], y[:, idx.argmin()])
    frame = get(COMPOSE, 2 * N * f + (idx & 31))
    idx >>= 5
    for j, (base, allowed) in enumerate(trie, 2):
        m = get(allowed, idx)
        idx = get(base, idx)
        if j < 4:
            idx += subindex(m, pull(frame, y[j]))
        else:
            # Most deep prefixes have only the empty subset.
            active = np.flatnonzero(m)
            idx[active] += subindex(m[active], pull(frame[active], y[j, active]))
    if address is None:
        return idx, frame
    code = get(address, idx)
    return code >> 5, get(COMPOSE, 2 * N * frame + (code & 31))


def memory(bp, cached=None):
    bp = np.ascontiguousarray(bp)
    u, v = bp[:2]
    h1 = h = u | v
    w = parameters(u, v)
    q = get(CH, u) + get(CH, h)
    t = np.empty_like(bp)
    t[0] = (ALL ^ u) & np.where(q >= Q, nbr(u), np.uint16(ALL))
    t[1] = (
        ((ALL ^ u) | nbr(ALL ^ u)) & ~v & np.where(q >= Q, h | nbr(h), np.uint16(ALL))
    )
    for j in range(2, 6):
        t[j] = exposure(j, u, h1, h, w) & ~bp[j]
        x = bp[j] & ~h
        h = h | x
        w += 4 * get(CH, h) + F * pop(x)
    assert not np.any(t & bp)

    def grid(b):
        return (
            (b[:, None, :] >> np.arange(N, dtype=np.uint16)[None, :, None]) & 1
        ).astype(np.int8)

    site = grid(bp)
    targets = grid(t)
    access = adjacent(site)
    if cached is not None:
        return cached.T.astype(np.int32), targets, access
    exits = adjacent(targets)
    scores = (
        (6 - np.arange(6, dtype=np.int8)[:, None, None]) * 16 + 3 * access + 2 * exits
    )
    scores += 6 * grid((ALL ^ h1)[None, :])
    scores -= 5 * grid(u[None, :])
    score = scores * (1 - site) * (1 - targets) * (exits > 0)
    score[:2] = 0
    score = score.reshape(6 * N, -1).T.copy().T
    col = np.arange(len(u))
    hidden = np.empty((3, len(u)), np.int32)
    for k in range(3):
        i = score.argmax(axis=0)
        hidden[k] = np.where(score[i, col] > 0, i, -1)
        score[i, col] = 0
        for j in range(k):
            assert np.all((hidden[k] != hidden[j]) | (hidden[k] < 0))
    return hidden, targets, access


def block(start, bp, lookup, states, tags):
    total = len(states)
    a = bp[0]
    # Slot zero advances. Other slots are indexed by 1 + target lag.
    rate = np.zeros((7, N, len(a)), np.int8)
    assert np.all(bp[0] & 1)
    rate[0] = sel[a].T
    hidden, targets, access = memory(bp, tags[start : start + len(a)])

    assert np.all((hidden == -1) | ((hidden >= 2 * N) & (hidden < 6 * N)))
    for k in range(3):
        c = np.flatnonzero(hidden[k] >= 0)
        j, row = divmod(hidden[k,c], N)
        assert not np.any(targets[j,row,c] | ((bp[j,c] >> row) & 1))

    rate[1:] = targets * access
    count = rate.sum((0, 1), dtype=np.int32)
    assert rate.max() <= 4
    assert count.min() >= 1 and count.max() <= 96
    rec = np.zeros(len(a), np.uint32)
    extras = []
    for k in range(3):
        h = hidden[k]
        col = np.flatnonzero(h >= 0)
        extra = np.zeros_like(targets)
        extra[h[col] // N, h[col] % N, col] = 1
        enter = (extra * access).sum((0, 1), dtype=np.uint32)
        bonus = adjacent(extra) * targets
        leave = bonus.sum((0, 1), dtype=np.uint32)
        assert enter.max() <= 4 and leave.max() <= 4
        rate[1:] += (8 << k) * bonus
        rec |= (enter + (leave << 3)) << (6 * k)
        extras.append(extra)
    for idx, (u, v) in enumerate(((0, 1), (0, 2), (1, 2))):
        cross = (adjacent(extras[u]) * extras[v]).sum((0, 1), dtype=np.uint32)
        assert cross.max() <= 1
        rec |= cross << (18 + idx)
    unique = np.count_nonzero(rate, axis=(0, 1)).astype(np.int32)
    offset = unique.cumsum(dtype=np.int32) - unique
    needed = int(offset[-1] + unique[-1])
    out = np.empty(needed, np.uint32)
    extra = np.empty(needed, np.uint8)
    # Keep slots together by source. Process advances separately.
    cs, ss, js = np.nonzero(rate.transpose(2, 0, 1))
    assert len(cs) == needed and np.array_equal(cs[offset], np.arange(len(a)))

    last = np.full(needed, -1, np.int32)
    for advancing in (True, False):
        ids = np.flatnonzero((ss == 0) == advancing)
        for k in range(0, len(ids), 32000):
            pos0 = ids[k : k + 32000]
            c, j, slot = cs[pos0], js[pos0], ss[pos0]
            tr = np.arange(len(c))
            y = bp.take(c, axis=1, mode="clip")

            if advancing:
                y[1:] = y[:-1].copy()
                y[0] = ROW[j]
            else:
                y[slot - 1, tr] |= ROW[j].astype(np.uint16)
            idx, frame = identify(y, lookup)
            assert (
                idx.min() >= 0
                and idx.max() < total
                and frame.min() >= 0
                and frame.max() < 2 * N
            )
            z = states.take(idx, axis=0, mode="clip").T
            for r in range(6):
                deficit = z[r] & ~pull(frame, y[r])
                if r == 2 and deficit.any() and not advancing:
                    # A new isolated minimum at lag one may come from an
                    # auxiliary site. Every contributing arrow then requires it.
                    bad = np.flatnonzero(deficit)
                    assert np.all(slot[bad] == 2)
                    assert np.array_equal(
                        deficit[bad], pull(frame[bad], ROW[j[bad]].astype(np.uint16))
                    )
                    sources = hidden[:, c[bad]] == 2 * N + j[bad]
                    assert np.all(sources.sum(0) == 1)
                    assert np.all(
                        rate[2, j[bad], c[bad]] == 8 * (np.array([1, 2, 4]) @ sources)
                    )
                else:
                    assert not deficit.any(), (r, advancing, start)
            pos = tags.take(idx, axis=0, mode="clip").T.astype(np.int32)
            # LOCATION includes the inert final column for position -1.
            at = LOCATION[frame, pos]
            h = hidden.take(c, axis=1, mode="clip")
            if advancing:
                h = np.where(h >= 0, (1 + h // N) * N + h % N, -1)
            given = (at >= 0) & ((y[at // N, tr] >> (at % N)) & 1 != 0)
            origin = given.astype(np.int32)
            copy = (at >= 0) & ~given
            for old in range(3):
                origin += ((at == h[old]) & copy).astype(np.int32) * (old + 2)
            if not advancing:
                assert (idx < start + c).all(), (
                    start,
                    idx.max(),
                    slot[(idx - start - c).argmax()],
                    "ordering",
                )
                last[pos0] = idx
            else:
                # Advances read only input prices.
                assert (idx >= start + c).all() and np.all(z[0] == 1)
            assert idx.max() < 2**25
            kind = CODE[origin[0] + 5 * origin[1] + 25 * origin[2], rate[slot, j, c]]
            assert kind.min() >= 0 and idx.max() < 2**24
            out[pos0] = (idx.astype(np.uint32) << 8) | (kind & 255).astype(np.uint32)
            extra[pos0] = (kind >> 8).astype(np.uint8)

    return (
        np.maximum.reduceat(last, offset),
        unique.astype(np.int8),
        rec | (count.astype(np.uint32) << 21),
        out,
        extra,
    )


import zlib


def unpack(item):
    lo, stream, book, tail = item
    n = len(lo)
    fields = np.frombuffer(zlib.decompress(stream), np.uint8)
    assert len(fields) == 2 * n
    page, byte = fields[:n], fields[n:]
    target = page.astype(np.intp)
    target <<= 16
    target |= lo
    key = book.take(byte, mode="clip")
    if len(tail):
        key[byte == 255] = tail
    return target, key.astype(np.intp)


def pack(out, high):
    # Per-batch dictionary, with flags and address high bytes
    # compressed together. Check the full inverse before discarding out.
    raw = ((out & 255) + (high.astype(np.uint32) << 8)).astype(np.intp)
    assert raw.max() < 2322
    counts = np.bincount(raw, minlength=2322)
    book = np.zeros(256, np.uint16)
    book[:255] = np.argsort(-counts, kind="stable")[:255]
    byte = np.full(2322, 255, np.uint8)
    byte[book[:255]] = np.arange(255, dtype=np.uint8)
    code = byte.take(raw, mode="clip")
    tail = raw[code == 255].astype(np.uint16)
    lo = (out >> 8).astype(np.uint16)
    page = (out >> 24).astype(np.uint8)
    stream = zlib.compress(page.tobytes() + code.tobytes(), 1)
    item = (lo, stream, book, tail)
    target, key = unpack(item)
    assert np.array_equal(key, raw) and np.array_equal(target, out >> 8)
    return item


def graph():
    states, starts, lookup = enumerate_all()
    total = len(states)
    tags = np.empty((total, 3), np.int8)
    assert np.any(np.all(states[starts:] == [1, 1, 1, 0, 0, 0], axis=1))
    for i in range(0, total, 12000):
        tag, _, _ = memory(states[i : i + 12000].T)
        assert tag.min() >= -1 and tag.max() < 6 * N
        tags[i : i + len(tag.T)] = tag.T
    tags.flags.writeable = False
    log("auxiliary sites")
    data = []
    slots = 0
    # Four or more leaders expire before any row with two leaders.
    # Rotate this prefix into space reused later by the two-leader rows.
    leaders = pop(states[:, 0])
    r = int((leaders >= 4).sum())
    e = int((leaders >= 3).sum())
    assert 0 < r < e and e + r <= starts
    assert (leaders[:r] >= 4).all() and (leaders[r:e] == 3).all()
    assert (leaders[e:starts] == 2).all()
    log("reuse", r, e)
    del leaders
    ends = []
    for left, right in ((0, r), (r, e), (e, starts), (starts, total)):
        ends.extend(range(left, right, 10000))
    ends.append(total)
    for k, (start, stop) in enumerate(zip(ends, ends[1:])):
        a = states[start:stop].T
        last, lengths, rec, out, extra = block(start, a, lookup, states, tags)
        # The order checks and batch cuts use logical addresses.
        # The stored graph and the sweep use physical addresses.
        ids = (out >> 8).astype(np.int32)
        if start >= e:
            assert ids.min() >= r
        if start >= starts:
            assert ids.min() >= e
        mapped = ids - r + (ids < r).astype(np.int32) * e
        assert mapped.min() >= 0 and mapped.max() < total - r
        out[:] = (mapped.astype(np.uint32) << 8) | (out & 255)
        physical = start - r + (e if start < r else 0)
        slots += len(out)
        cuts = lengths.cumsum(dtype=np.int32) - lengths
        at = 0
        while at < len(a[0]):
            ix = np.flatnonzero(last[at:] >= start + at)
            end = at + int(ix[0]) if len(ix) else len(last)
            assert at < end
            section = slice(cuts[at], cuts[end] if end < len(last) else None)
            data.append(
                (
                    physical,
                    lengths[at:end],
                    rec[at:end],
                    pack(out[section], extra[section]),
                )
            )
            physical += end - at
            at = end
        if k % 100 == 0:
            log("built", start, slots, len(data))
    log("packed", slots, len(data))
    assert total == 8948673 and slots == 156874572 and total - starts == 2827586
    return data, total - r, starts - r


def upper_bound():
    import gc

    data, total, min_advance = graph()
    gc.collect()
    print(
        "price rows",
        total,
        "total entries",
        sum(len(a[-1][0]) for a in data),
        "max rate",
        max(int(a[2].max()) >> 21 for a in data),
        flush=True,
    )
    v = np.zeros((total, 8), np.int32)
    flat = v.ravel()
    # Only single-leader states receive advances. After a complete sweep
    # we can reuse the multi-leader part of v for scalar predictions.
    scratch = v[:min_advance].reshape(-1)
    assert len(scratch) >= 2 * total - min_advance
    u = scratch[:total]
    backup = scratch[total : 2 * total - min_advance]
    resid = np.empty(total - min_advance, np.int32)
    qrate = (RATES[0] + RATES[7]).astype(np.int32)

    def predict():
        # Scalar policy with half weights for auxiliary sources.
        # This is used to propose V only.
        for i, (start, lengths, rec, packed) in enumerate(data):
            target, key = unpack(packed)
            factors = qrate[key]
            values = u[target]
            costs = values * factors
            at = lengths.cumsum(dtype=np.int32) - lengths
            num = np.add.reduceat(costs, at, dtype=np.int64)
            # Sum of rates at empty and full masks, excluding fills.
            den = ((rec >> 21) * 2 + ((rec >> 3) & 7)
                   + ((rec >> 9) & 7) + ((rec >> 15) & 7)).astype(np.int64)
            assert den.min() > 0 and den.max() <= 216
            prediction = (num + den // 2) // den
            assert prediction.min() >= -2 * S and prediction.max() <= 2 * S
            u[start : start + len(lengths)] = prediction
            if i == 0:
                z = int(prediction[0])
        assert int(u.min()) - z >= -2 * S and int(u.max()) - z <= 2 * S
        u[:] -= z

    schedule = [1] * 4 + [0]
    for step, relax in enumerate(schedule, 1):
        upper = -100 * S
        for i, (start, lengths, rec, packed) in enumerate(data):
            d = (rec >> 21).astype(np.int32)
            offset = lengths.cumsum(dtype=np.int32) - lengths
            enter = [((rec >> (6 * k)) & 7).astype(np.int32) for k in range(3)]
            leave = [((rec >> (6 * k + 3)) & 7).astype(np.int32) for k in range(3)]
            cross = [((rec >> (18 + k)) & 1).astype(np.int32) for k in range(3)]
            target, key = unpack(packed)
            target <<= 3
            assert int(key.max()) < 2322

            def price(m, target=target, key=key, offset=offset):
                ix = target + FLAGS[m][key]
                z = flat[ix]
                z *= RATES[m][key]
                return S + np.add.reduceat(z, offset, dtype=np.int64)

            # Every fill adds a bit. Evaluate masks in decreasing order.
            new = np.empty((len(d), 8), np.int64)
            for m in range(7, -1, -1):
                cost = price(m)
                degrees = d.astype(np.int32)
                for k in range(3):
                    if m & (1 << k):
                        degrees += leave[k]
                    else:
                        mult = enter[k].copy()
                        for j in range(3):
                            if m & (1 << j):
                                mult += cross[j + k - 1]
                        degrees += mult
                        cost += mult * new[:, m | (1 << k)]
                # d>=1 counts ordinary arrows including every advance.
                new[:, m] = (cost + degrees - 1) // degrees
            z0 = new[:, 0]
            old = v[start : start + len(d)]
            if start >= min_advance:
                upper = max(upper, int((new - old).max()))
            else:
                assert start + len(d) <= min_advance
            assert new.min() >= -2 * S and new.max() <= 2 * S
            if i == 0:
                shift = int(z0[0])
            if relax and start >= min_advance:
                residual = z0 - old[:, 0] - shift
                assert int(residual.min()) >= -2 * S and int(residual.max()) <= 2 * S
                resid[start - min_advance : start - min_advance + len(d)] = residual
            old[:] = new
        if relax:
            print(
                (monotonic_ns() - t0) // 10**9,
                "sweep",
                step,
                upper,
                "proposal",
                flush=True,
            )
        else:
            print(
                (monotonic_ns() - t0) // 10**9,
                "sweep",
                step,
                upper,
                "range",
                int(v.min()),
                int(v.max()),
                "advance minimum",
                int(v[min_advance:].min()),
                flush=True,
            )
        if relax:
            u[min_advance:] = resid
            size = int(np.abs(u[min_advance:]).max())
            scale = 1024 if size < 50000 else 1
            if scale > 1:
                u[min_advance:] *= scale
            predict()
            backup[:] = u[min_advance:]
            predict()
            for start in range(min_advance, total, 48000):
                i = start - min_advance
                zone = v[start : start + 48000]
                corr = 14 * backup[i : i + len(zone)].astype(np.int64)
                corr += 59 * u[start : start + len(zone)].astype(np.int64)
                proposed = (
                    zone.astype(np.int64)
                    - shift
                    + ((corr + 10 * scale) // (20 * scale))[:, None]
                )
                assert int(proposed.min()) >= -2 * S and int(proposed.max()) <= 2 * S
                zone[:] = proposed
            v[:min_advance] = 0
        else:
            assert int(v.min()) - shift >= -2 * S and int(v.max()) - shift <= 2 * S
            v -= shift
        assert v.min() >= -2 * S and v.max() <= 2 * S
    return upper


def lower_bound():
    from itertools import product

    # East, north, west, south. Denominator 80 for (16/5)^dx.
    w = (256, 80, 25, 80)
    triples = [
        (a, b, c)
        for a, b, c in product(range(4), repeat=3)
        if (a - b) % 4 != 2 and (b - c) % 4 != 2
    ]
    steps = {
        s: [
            (w[d], (s[1], s[2], d))
            for d in range(4)
            if (s[2] - d) % 4 != 2 and len(set((*s, d))) < 4
        ]
        for s in triples
    }

    def apply(v):
        return {s: sum(r * v[t] for r, t in steps[s]) for s in triples}

    v = dict.fromkeys(triples, 1)
    for _ in range(16):
        v = apply(v)
    a = apply(v)
    assert all(0 < 10 * a[s] < 3901 * v[s] for s in triples)
    t = Fraction(11, 21)
    assert 2 * sum(t**k / k for k in range(1, 16, 2)) > Fraction(3, 10) * (
        Fraction(3901, 800) - 1
    )
    return Fraction(3, 10)


if __name__ == "__main__":
    lo = lower_bound()
    log("lower endpoint", str(lo))
    bound = upper_bound()
    hi = Fraction(bound, S)
    log("final numerator", bound)
    assert lo == Fraction(3, 10)
    assert hi == Fraction(43298670, S) <= Fraction(4334, 10000)
    print(json.dumps({"interval": [str(lo), str(hi)]}))
