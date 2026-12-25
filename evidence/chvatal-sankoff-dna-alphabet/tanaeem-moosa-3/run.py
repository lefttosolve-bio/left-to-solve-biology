"""Certified lower bound for the four-letter Chvatal-Sankoff constant (gamma_4 >= 626531/1000000).

Builds on #1291 (semyonfox-1) and #1045 (mrcoven94-19), retaining the exact
adaptive-reading LCS arm invariant, canonicalisation, and signed int64 final
drift verification while removing the separate upper-bound COVER certificate
(which remains verified separately in tanaeem-moosa-2 / #1286).

Key improvements over #1291 (semyonfox-1):
  - 27-bit state indexing (14 B/row triple + uint16 last, 5+5+5+12 split;
    5-bit gap + 27-bit dest in extra; Compact div=10 + uint8 widths), growing
    the dictionary from 65,704,891 to 74,163,566 states (14,925,049 balanced).
  - Balanced-first alternative storage with same-arm 2nd-best legal omission
    candidates filtered by the 5-step continuation score gap (gap12).
  - High-precision int32 freeze at sweep 28 (unit=10^7, 2000x finer than
    int16) for ignore-outcome skipping, balanced read-order selection, and
    unbalanced shorter-state projection; centering adjustments and final int64
    verification at sweep 64.

See README.md for the invariant, proof notes, credits, and comparison table.
"""

if not __debug__:
    raise SystemExit(1)

import os

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
from functools import cache
import gc
import itertools
import json
import resource
import sys
import time
from fractions import Fraction

import numpy as np

H, K = 8, 2  # arm cap and number of protected upper positions
F = 1 << H
U = np.uint32
L = np.uint64
T = time.monotonic_ns()

PREVIOUS = Fraction(313187, 500000)


def log(*parts):
    print(
        "ms wall and CPU",
        (time.monotonic_ns() - T) // 10**6,
        time.process_time_ns() // 10**6,
        "peak RSS (KiB on Linux)",
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        *parts,
        file=sys.stderr,
        flush=True,
    )


def check(condition):
    if not condition:
        raise ValueError("certificate error")


def encode(chars):
    x = 1
    for c in reversed(chars):
        x = x * 4 + c
    return x


def shape(chars):
    tags = {}
    return tuple(tags.setdefault(c, len(tags)) for c in chars)


def build():
    """Shared crossing, letter, permutation and truncation tables."""
    global cross, prefix, length, pm, transform, order, fuse, common, tail, upper_tail, popcnt
    global first, canonical, combined
    d, e = np.indices((F, F), dtype=U)
    cross = np.zeros_like(d)
    gain = 0
    for j in range(H - 1, -1, -1):
        drop = (d >> j) & 1
        value = drop | gain | ((e >> j) & 1)
        cross |= (value - gain) << j
        gain = value - drop
    cross |= gain << H

    perms = list(itertools.permutations(range(4)))
    seq = [p for j in range(5) for p in itertools.permutations(range(4), j)]

    def compact(p):
        return seq.index(tuple(dict.fromkeys(p)))

    fuse = np.array(
        [[perms.index(tuple(dict.fromkeys(a + b + perms[0]))) for b in seq] for a in seq],
        np.uint8,
    )
    push = np.array([[compact((c,) + a) for a in seq] for c in range(4)], np.uint8)
    names = np.array([[p.index(c) for c in range(4)] for p in perms], U)
    bound = 2 << (2 * H)
    transform = np.zeros((24, bound), np.uint16)
    transform[:, 1] = 1
    order = np.zeros(bound, np.uint8)
    length = np.zeros(bound, U)
    pm = np.zeros((4, bound), np.uint8)
    for j in range(1, H + 1):
        v = np.arange(4**j, 2 * 4**j, dtype=U)
        length[v] = j
        order[v] = push[v & 3, order[v >> 2]]
        for c in range(4):
            pm[c, v] = ((pm[c, v >> 2].astype(U) << 1) | ((v & 3) == c)).astype(np.uint8)
        for p in range(24):
            transform[p, v] = ((transform[p, v >> 2].astype(U) << 2) | names[p, v & 3]).astype(np.uint16)
    first = np.zeros((65, 128), U)
    first[:, :65] = fuse.astype(U) << 17
    v_all = np.arange(bound, dtype=U)
    canonical = (transform[first[order, 0] >> 17, v_all].astype(U) | (v_all & U(0x10000))) << 8
    combined = canonical | order.astype(U)
    prefix = np.zeros(bound * 4, np.uint8)
    prefix[:bound] = np.array([sum(2**j for j in s) for s in seq], np.uint8)[order]
    v = np.arange(4 ** (H + 1), 2 * 4 ** (H + 1), dtype=U)
    prefix[v] = prefix[v >> 2] | (1 << (v & 3))

    common = np.zeros((H + 2, 2 * F), U)
    tail = np.zeros((H + 2, 2 * F), U)
    for n in range(H + 2):
        for i in range(2 * F):
            m = (i & -i).bit_length() - 1 if i else n
            common[n, i] = 4**m
            j = min(n, H)
            while j > 0 and i & (1 << (j - 1)):
                j -= 1
            tail[n, i] = j

    upper_tail = np.maximum(tail, K)
    popcnt = np.array([i.bit_count() for i in range(F)], dtype=np.uint8)


def key(x, d, y, e):
    """Canonical 64-bit pair key via single joint alphabet permutation + orientation swap."""
    ax = combined.take(x, mode="clip")
    by = combined.take(y, mode="clip")
    a = (ax & U(0xFFFFFF00)) | d
    b = (by & U(0xFFFFFF00)) | e
    p = first.ravel().take(((ax & 255) << 7) | (by & 255), mode="clip")
    q = first.ravel().take(((by & 255) << 7) | (ax & 255), mode="clip")
    v = ((transform.ravel().take(p | y, mode="clip").astype(U) | (y & U(0x10000))) << 8) | e
    w = ((transform.ravel().take(q | x, mode="clip").astype(U) | (x & U(0x10000))) << 8) | d
    return np.minimum((a.astype(L) << 32) | v, (b.astype(L) << 32) | w)


def split(k):
    x, y = (k >> 32).astype(U), k.astype(U)
    return x >> H, x & (F - 1), y >> H, y & (F - 1)


def occupied(x, d, a):
    m = common[a, d]
    return prefix[(x & (m - 1)) | m]


def restrict(x, d, a):
    m = 1 << (2 * a)
    return (x & (m - 1)) | m, d & ((1 << a) - 1)


class Table:
    def __init__(self, keys):
        n = self.n = len(keys)
        self.array = np.r_[keys, L(0)] if keys.base is None else keys.base
        check(
            self.array.shape == (n + 1,)
            and self.array[-1] == 0
            and np.array_equal(self.array[:n], keys)
        )
        size = 2 ** max(1, (3 * n) // 2).bit_length()
        self.power = 65 - size.bit_length()
        self.mask = size - 1
        self.slots = s = np.full(size, n, np.int32)
        ids = np.arange(n, dtype=np.int32)
        idx = self.hash(keys)
        stride = 0
        while len(ids):
            stride += 1
            elig = s[idx] == n
            s[idx[elig]] = ids[elig]
            pending = s[idx] != ids
            idx, ids = (idx[pending] + stride) & self.mask, ids[pending]

    def hash(self, k):
        return ((k * L(0x9E3779B97F4A7C15)) >> L(self.power)).astype(np.int32)

    def find(self, k):
        idx = self.hash(k)
        r = self.slots[idx]
        m = np.flatnonzero((r != self.n) & (self.array[r] != k))
        idx = idx[m]
        stride = 0
        while len(m):
            stride += 1
            idx = (idx + stride) & self.mask
            v = self.slots[idx]
            r[m] = v
            keep = (v != self.n) & (self.array[v] != k[m])
            idx, m = idx[keep], m[keep]
        return r


class Compact:
    """Group by balance and first word; invertible multiplicative tag within each group."""

    MUL = U(2654435761)
    INV = U(pow(2654435761, -1, 1 << 32))

    @classmethod
    def code(self, k, parity=None):
        if parity is not None:
            lane = (k >> 32).astype(U)
            group = (lane >> 8) | (parity << 17)
            return group, ((lane << 25) | k.astype(U)) * self.MUL
        x, d, y, e = split(k)
        a = length.take(x, mode="clip") ^ length.take(y, mode="clip")
        b = popcnt.take(d, mode="clip") ^ popcnt.take(e, mode="clip")
        check(d.max(initial=0) < 128)
        group = x | (((a ^ b).astype(U) & 1) << 17)
        tag = ((d << 25) | k.astype(U)) * self.MUL
        return group, tag

    def home(self, group, tag):
        info = self.info.take(group, mode="clip")
        return info.astype(U) + ((tag.astype(L) * (info >> 32)) >> 32).astype(U)

    def __init__(self, keys, div=10):
        self.n = n = len(keys)
        check(n < 2**27)
        size = 1 << 18
        counts = np.zeros(size, np.int64)
        for i in range(0, n, 65536):
            part = keys[i : i + 65536]
            counts += np.bincount((part >> 32).astype(U), minlength=size)
        head = np.zeros(size + 1, U)
        np.cumsum(1 + counts // div, out=head[1:])
        nptr = int(head[-1]) + 1
        head_mid = int(head[1 << 17])
        gstarts_tmp = np.zeros(size + 1, np.int32)
        np.cumsum(counts, out=gstarts_tmp[1:])
        self.m = int(gstarts_tmp[1 << 17])
        self.tags = np.zeros(n + 8, U)
        self.tags[-1] = U(0xFFFFFFFF)
        self.ptr = np.zeros(max(9000000, nptr), U)[:nptr]
        self.info = np.empty(size, L)
        self.gstarts = gstarts_tmp
        self.info[:] = head[:-1].astype(L) | (np.diff(head).astype(L) << 32)
        del gstarts_tmp, head, counts
        for i in range(0, n, 32768):
            part = keys[i : i + 32768]
            group = (part >> 32).astype(U)
            tag = part.astype(U)
            self.tags[i : i + len(tag)] = tag
            h = self.home(group, tag)
            j = np.flatnonzero(h[:-1] != h[1:])
            self.ptr[h[j] + 1] = i + j + 1
            self.ptr[int(h[-1]) + 1] = i + len(h)
        np.maximum.accumulate(self.ptr, out=self.ptr)
        check(int(self.ptr[-1]) == n)
        check(int(self.ptr[head_mid]) == self.m)
        self.widths = np.empty(len(self.ptr) - 1, np.uint8)
        for i in range(0, len(self.ptr) - 1, 32768):
            j = min(len(self.ptr) - 1, i + 32768)
            widths = self.ptr[i + 1 : j + 1] - self.ptr[i:j]
            check(widths.max() < 256)
            self.widths[i:j] = widths
        self.root = int(self.find(np.array([(F << 32) | F], L), U(0))[0])
        check(self.root < self.m)

    def decode_range(self, i, j):
        """Reconstruct exact (x, d, y, e) for states [i, j) from tags + gstarts."""
        g0 = int(np.searchsorted(self.gstarts, i, side="right")) - 1
        g1 = int(np.searchsorted(self.gstarts, j - 1, side="right"))
        cnts = np.minimum(self.gstarts[g0 + 1 : g1 + 1], j) - np.maximum(
            self.gstarts[g0:g1], i
        )
        x = np.repeat(np.arange(g0, g1, dtype=U), cnts) & U(131071)
        z = self.tags[i:j] * self.INV
        return x, z >> 25, (z >> 8) & U(131071), z & U(255)

    def find(self, k, parity=None):
        group, target = self.code(k, parity)
        home = self.home(group, target)
        left = self.ptr.take(home, mode="clip").astype(np.int32)
        size = self.widths.take(home, mode="clip")
        end = left + size.astype(np.int32)
        pos = np.flatnonzero(size >= 16)
        while len(pos):
            test = left[pos] + 15
            pos = pos[self.tags[test] < target[pos]]
            left[pos] += 16
            pos = pos[left[pos] + 15 < end[pos]]
        for step in (8, 4, 2, 1):
            test = left + (step - 1)
            left += (
                (test < end) & (self.tags.take(test, mode="clip") < target)
            ).astype(np.int32) * step
        return np.where(
            (left < end) & (self.tags.take(left, mode="clip") == target), left, self.n
        )


def lower_primary(x, d, a, y, e, b):
    return key(
        *restrict(x, d, tail.ravel().take((a << 9) | d, mode="clip")),
        *restrict(y, e, tail.ravel().take((b << 9) | e, mode="clip")),
    )


def dist(x, d, y, e):
    return (
        length.take(x, mode="clip").astype(np.int32) - popcnt.take(d, mode="clip"),
        length.take(y, mode="clip").astype(np.int32) - popcnt.take(e, mode="clip"),
    )


def move_xy(x, d, y, e, a, b, choose=False):
    if choose:
        px = 2 * length[x].astype(np.int32) - popcnt[prefix[x]].astype(np.int32)
        py = 2 * length[y].astype(np.int32) - popcnt[prefix[y]].astype(np.int32)
        go = (a > b) | ((a == b) & (px > py))
    else:
        go = a > b
    xx, yy = np.where(go, y, x), np.where(go, x, y)
    dd, ee = np.where(go, e, d), np.where(go, d, e)
    c = np.arange(4, dtype=U)[None, :]
    f = cross.ravel().take((ee[:, None] << 8) | pcm[yy], mode="clip")
    r = f >> H
    return lower_primary(
        4 * xx[:, None] + c,
        2 * dd[:, None] + r,
        length[xx[:, None]] + 1,
        np.broadcast_to(yy[:, None], f.shape),
        f & (F - 1),
        np.broadcast_to(length[yy[:, None]], f.shape),
    )


def exact_kth_largest_u32(arr, k_from_top):
    n = len(arr)
    target = n - k_from_top
    hist = np.zeros(65536, np.int64)
    for i in range(0, n, 65536):
        hist += np.bincount(arr[i : i + 65536] >> 16, minlength=65536)
    cs = np.cumsum(hist)
    hi = int(np.searchsorted(cs, target, side="right"))
    rem = target - (int(cs[hi - 1]) if hi > 0 else 0)
    hist2 = np.zeros(65536, np.int64)
    hi_u = U(hi)
    for i in range(0, n, 65536):
        blk = arr[i : i + 65536]
        m = (blk >> 16) == hi_u
        if np.any(m):
            hist2 += np.bincount(blk[m] & 65535, minlength=65536)
    cs2 = np.cumsum(hist2)
    lo = int(np.searchsorted(cs2, rem, side="right"))
    return U((hi << 16) | lo)


def lower_keys(front, depth, r18_take, r16_take):
    """Prune by propagated integer mass and by arm complexity."""
    keys_raw = None
    mass_raw = None
    keys = np.array([(F << 32) | F], L)
    mass = np.array([2**27], U)
    decode = np.array(
        [
            i if i < 2048 else ((i & 1023) + 1024) << ((i >> 10) - 1)
            for i in range(16384)
        ],
        U,
    )
    encode_mass = np.zeros(65536, L)
    encode_mass[:] = (
        np.searchsorted(decode, np.arange(65536, dtype=U), side="right") - 1
    )

    def enc_w(w):
        p = encode_mass[w & 65535]
        hi = np.flatnonzero(w >= 65536)
        if len(hi):
            p[hi] = np.searchsorted(decode, w[hi], side="right") - 1
        return p

    def pack_kw(k, pw):
        return ((k >> 32) << 39) | ((k & 0xFFFFFFFF) << 14) | pw

    MMAP_L = 4500000  # 36.0 MB > 32 MiB glibc mmap threshold
    MMAP_U = 9000000  # 36.0 MB > 32 MiB glibc mmap threshold

    for it in range(1, depth + 1):
        m = len(keys)
        if it == depth:
            del mass
            mass_raw = None
            nbal = 0
            for i in range(0, m, 32768):
                a, b = dist(*split(keys[i : i + 32768]))
                nbal += int(np.count_nonzero(a == b))
            need_f = m + 4 * nbal
            buf_raw = np.empty(max(need_f, MMAP_L), L)
            buf = buf_raw[:need_f]
            buf[:m] = keys
            used = m
            for i in range(0, m, 16384):
                part = keys[i : i + 16384]
                x, d, y, e = split(part)
                a, b = dist(x, d, y, e)
                ti = np.flatnonzero(a == b)
                if len(ti):
                    gen = move_xy(x[ti], d[ti], y[ti], e[ti], a[ti], b[ti], True).ravel()
                    buf[used : used + len(gen)] = gen
                    used += len(gen)
            del keys, part, x, d, y, e, a, b, ti
            keys_raw = None
            # Sort once in the actual lookup order. Equal group and tag
            # are equivalent to equal canonical keys.
            for i in range(0, used, 32768):
                part = buf[i:min(i+32768, used)]
                x0, d0, y0, e0 = split(part)
                a, b = dist(x0, d0, y0, e0)
                check(np.all(abs(a-b) <= 1) and d0.max() < 128)
                group, tag = Compact.code(part, (a != b).astype(U))
                part[:] = (group.astype(L) << 32) | tag
            del part
            buf[:used].sort()
            wpos = 1
            prev = buf[0]
            for i in range(1, used, 65536):
                j = min(used, i + 65536)
                blk = buf[i:j]
                mk = np.empty(len(blk), bool)
                mk[0] = blk[0] != prev
                if len(blk) > 1:
                    np.not_equal(blk[1:], blk[:-1], out=mk[1:])
                prev = blk[-1]
                u = blk[mk]
                buf[wpos : wpos + len(u)] = u
                wpos += len(u)
            del buf, blk, mk, u
            if wpos >= MMAP_L:
                buf_raw.resize(wpos, refcheck=False)
                keys = buf_raw
            else:
                keys = buf_raw[:wpos]
            del buf_raw
            break
        ntie = 0
        for i in range(0, m, 32768):
            a, b = dist(*split(keys[i : i + 32768]))
            ntie += int(np.count_nonzero(a == b))
        need_b = 5 * m + 4 * ntie
        if need_b >= 16384:
            buf_raw = np.empty(max(need_b, MMAP_L), L)
            buf = buf_raw[:need_b]
        else:
            buf_raw = np.empty(need_b, L)
            buf = buf_raw
        cnt = 5 * m
        for i in range(0, m, 16384):
            sl = slice(i, min(i + 16384, m))
            z = keys[sl]
            w = mass[sl]
            buf[4 * m + i : 4 * m + sl.stop] = pack_kw(z, enc_w(w >> 2))
            x, d, y, e = split(z)
            a, b = dist(x, d, y, e)
            tie = np.flatnonzero(a == b)
            if len(tie):
                add = w[tie] >> 1
                c = np.arange(4, dtype=U)[None, :]
                xt, dt, yt, et = x[tie], d[tie], y[tie], e[tie]
                f2 = cross.ravel().take((dt[:, None] << 8) | pcm[xt], mode="clip")
                r2 = f2 >> H
                k2 = lower_primary(
                    4 * yt[:, None] + c,
                    2 * et[:, None] + r2,
                    length[yt[:, None]] + 1,
                    np.broadcast_to(xt[:, None], f2.shape),
                    f2 & (F - 1),
                    np.broadcast_to(length[xt[:, None]], f2.shape),
                ).ravel()
                buf[cnt : cnt + len(k2)] = pack_kw(k2, np.repeat(enc_w(add), 4))
                cnt += len(k2)
                w = w.copy()
                w[tie] -= add
            k = move_xy(x, d, y, e, a, b, False).ravel()
            buf[i * 4 : sl.stop * 4] = pack_kw(k, np.repeat(enc_w(w), 4))
        del keys, mass, z, w, x, d, y, e, a, b, tie, k
        keys_raw = None
        mass_raw = None
        buf[:cnt].sort()
        nuniq = 1
        prev_k = buf[0] >> 14
        for i in range(1, cnt, 65536):
            j = min(cnt, i + 65536)
            blk = buf[i:j] >> 14
            nuniq += int(blk[0] != prev_k) + int(np.count_nonzero(blk[1:] != blk[:-1]))
            prev_k = blk[-1]
        if nuniq >= 32768:
            mass_raw = np.empty(max(nuniq, MMAP_U), U)
            mass = mass_raw[:nuniq]
        else:
            mass_raw = np.empty(nuniq, U)
            mass = mass_raw
        shift_m = 2 if it <= 8 else 1
        wpos = 0
        i = 0
        while i < cnt:
            j = min(cnt, i + 32768)
            if j < cnt:
                last_k = buf[j - 1] >> 14
                while j < cnt and (buf[j] >> 14) == last_k:
                    j += 1
            blk = buf[i:j]
            bk = blk >> 14
            st = np.empty(len(blk), bool)
            st[0] = True
            if len(blk) > 1:
                np.not_equal(bk[1:], bk[:-1], out=st[1:])
            cuts = np.flatnonzero(st)
            v = np.add.reduceat(decode[blk.astype(U) & 16383], cuts, dtype=L)
            nc = len(cuts)
            mass[wpos : wpos + nc] = np.minimum(v >> shift_m, decode[-1])
            p = bk[cuts]
            buf[wpos : wpos + nc] = ((p >> 25) << 32) | (p & 33554431)
            wpos += nc
            i = j
        del buf, blk, bk, st, cuts, v, p
        if len(buf_raw) >= MMAP_L:
            if len(buf_raw) > max(wpos, MMAP_L):
                buf_raw.resize(max(wpos, MMAP_L), refcheck=False)
            keys_raw = buf_raw
            keys = keys_raw[:wpos]
        else:
            buf_raw.resize(wpos, refcheck=False)
            keys_raw = buf_raw
            keys = keys_raw
        del buf_raw
        take = (
            r18_take
            if it == depth - 1
            else (front if it == depth - 2 else r16_take)
        )
        if len(keys) > take:
            if len(keys) >= 32768:
                rank_raw = np.empty(max(len(keys), MMAP_U), U)
                rank = rank_raw[:len(keys)]
            else:
                rank_raw = np.empty(len(keys), U)
                rank = rank_raw
            factors = np.array([8192, 6889, 5793, 4871], U)
            bbon = 7 if it == depth - 1 else 3
            for i in range(0, len(keys), 32768):
                sl = slice(i, min(i + 32768, len(keys)))
                x, d, y, e = split(keys[sl])
                ax = popcnt.take(d, mode="clip").astype(np.int32)
                by = popcnt.take(e, mode="clip").astype(np.int32)
                lx = length.take(x, mode="clip").astype(np.int32)
                ly = length.take(y, mode="clip").astype(np.int32)
                free = popcnt[occupied(x, d, lx)] + popcnt[occupied(y, e, ly)]
                rx = lx - popcnt[prefix.take(x, mode="clip")]
                ry = ly - popcnt[prefix.take(y, mode="clip")]
                penalty = np.maximum(
                    0,
                    5 * (ax + by)
                    + 5 * abs(ax - by)
                    + 2 * (rx + ry)
                    + 2 * free
                    + 3 * (lx + ly)
                    - bbon * ((lx - ax) == (ly - by))
                    + abs(rx - ry)
                    - 28,
                )
                rank[sl] = (
                    np.minimum(mass[sl], 500000) * factors[penalty & 3]
                ) >> (penalty.astype(U) >> 2)
            cut = exact_kth_largest_u32(rank, take)
            gt_cnt = 0
            for i in range(0, len(rank), 65536):
                gt_cnt += int(np.count_nonzero(rank[i : i + 65536] > cut))
            ties_rem = take - gt_cnt
            wpos = 0
            for i in range(0, len(rank), 65536):
                rblk = rank[i : i + 65536]
                mk = rblk > cut
                if ties_rem > 0:
                    ti = np.flatnonzero(rblk == cut)
                    if len(ti):
                        use = min(len(ti), ties_rem)
                        mk[ti[:use]] = True
                        ties_rem -= use
                k_sel = keys[i : i + 65536][mk]
                m_sel = mass[i : i + 65536][mk]
                nc = len(k_sel)
                keys[wpos : wpos + nc] = k_sel
                mass[wpos : wpos + nc] = m_sel
                wpos += nc
            del rank, rank_raw, rblk, mk, k_sel, m_sel
            del keys
            if len(keys_raw) >= MMAP_L:
                if len(keys_raw) > max(wpos, MMAP_L):
                    keys_raw.resize(max(wpos, MMAP_L), refcheck=False)
                keys = keys_raw[:wpos]
            else:
                keys_raw.resize(wpos, refcheck=False)
                keys = keys_raw
            del mass
            if len(mass_raw) >= MMAP_U:
                if len(mass_raw) > max(wpos, MMAP_U):
                    mass_raw.resize(max(wpos, MMAP_U), refcheck=False)
                mass = mass_raw[:wpos]
            else:
                mass_raw.resize(wpos, refcheck=False)
                mass = mass_raw
        if it >= depth - 5:
            log("dictionary", it, len(keys), int(mass.max()))
    m_cnt = int(np.searchsorted(keys, L(1 << 49)))
    return keys, m_cnt


def small(x, d, y, e):
    return key(
        *restrict(
            x, d, tail.ravel().take(((length.take(x, mode="clip") - 1) << 9) | d, mode="clip")
        ),
        y,
        e,
    )


def make_plans():
    """Rank legal omissions by score against all length-five continuations."""
    words, inverse = np.unique(canonical >> 8, return_inverse=True)
    index = inverse.ravel().astype(U) << H
    values = np.zeros(len(words) * F, U)
    for start in range(0, len(values), 32768):
        ids = np.arange(start, min(len(values), start + 32768), dtype=U)
        w = words[ids >> H]
        d = ids & (F - 1)
        nxt = cross[d[:, None], pcm[w]]
        gain = (nxt >> H).astype(np.int32)
        dest = (nxt & (F - 1)) + (ids[:, None] & U(0xFFFFFF00)) - start
        val = np.zeros(len(ids), np.int32)
        for it in range(5):
            val = (gain * (4**it) + val[dest]).sum(axis=1, dtype=np.int32)
        values[ids] = val
    global priority, gap12
    priority = np.zeros(len(values), np.int16)
    gap12 = np.full(len(values), 65535, np.uint16)
    plans = np.zeros_like(values)
    for start in range(0, len(values), 32768):
        ids = np.arange(start, min(len(values), start + 32768), dtype=U)
        w = words[ids >> H]
        d = ids & (F - 1)
        l = length[w]
        scores = np.zeros((len(w), H), U)
        for depth in range(1, H + 1):
            j = np.maximum(l, depth) - depth
            valid = (l >= depth) & ((d >> j) == 0)
            if depth > 1:
                valid &= ((w >> (2*j)) & 3) != ((w >> (2*j+2)) & 3)
            q = np.flatnonzero(valid)
            m = 1 << (2*j[q])
            xx = (w[q] & (m - 1)) | ((w[q] >> 2) & (-m))
            z = values[index[xx] + d[q]]
            scores[q, depth-1] = 8*z + 9-depth
        # Estimate the opportunity cost of removing one zero.
        loss = values[ids].astype(np.int32) - ((np.maximum(scores.max(axis=1),1)-1)>>3).astype(np.int32)
        rear = ((d << 5) >> l).astype(np.int32)
        free = popcnt[occupied(w,d,l)].astype(np.int32)
        distinct = popcnt[prefix[w]].astype(np.int32)
        base = (5*l.astype(np.int32) - 2*(distinct+free) + 3*((rear>>3)&1)
                + 3*((rear>>2)&1) + 2*((rear>>1)&1))
        priority[ids] = 64*base - loss
        s1 = np.zeros(len(w), np.int32)
        for shift in range(0, 32, 4):
            best = scores.argmax(axis=1)
            live = np.flatnonzero(scores[np.arange(len(w)), best])
            if not len(live):
                break
            if shift == 0:
                s1[live] = (scores[live, best[live]] >> 3).astype(np.int32)
            elif shift == 4:
                gap12[ids[live]] = np.minimum(s1[live] - (scores[live, best[live]] >> 3).astype(np.int32), 65535)
            plans[ids[live]] |= (l[live] - best[live].astype(U)) << shift
            scores[live, best[live]] = 0
    return index, plans


def trim(x, d, code):
    """Omit a position within the run of oldest zero drops."""
    j = (code & 15) - 1
    m = 1 << (2*j)
    word = (x & (m - 1)) | ((x >> 2) & (-m))
    return restrict(word, d, tail[length[x]-1, d])


def options(x, d, y, e, db, a, b):
    """First and second distinct legal omissions per eligible arm and observed letter."""
    i = np.flatnonzero((a >= b) & (a > 0))
    if not len(i):
        return
    x, d, y, e = x[i], d[i], y[i], e[i]
    parity = (a[i] == b[i]).astype(U)
    plan = plans[index[x] + d]
    check(np.all((plan & 15) > 0))
    t1 = np.full(len(i), db.n, np.int32)
    t2 = np.full(len(i), db.n, np.int32)
    q = np.arange(len(i), dtype=np.int32)
    while len(q):
        z = db.find(key(*trim(x[q], d[q], plan[q]), y[q], e[q]), parity[q])
        need1 = t1[q] == db.n
        hit1 = need1 & (z != db.n)
        if len(hit1) and np.any(hit1):
            t1[q[hit1]] = z[hit1]
        hit2 = (~need1) & (z != db.n) & (z != t1[q])
        if len(hit2) and np.any(hit2):
            t2[q[hit2]] = z[hit2]
        plan[q] >>= 4
        q = q[(t2[q] == db.n) & (plan[q] >= 1)]
    yield i, t1, False
    h2 = np.flatnonzero(t2 != db.n)
    if len(h2):
        yield i[h2], t2[h2], True


def edges(x, d, y, e, db, extras, off, bal=0):
    c = np.arange(4, dtype=U)[None, :]
    f = cross.ravel().take((e[:, None] << 8) | pcm[y], mode="clip")
    r = f >> H
    k = lower_primary(
        4 * x[:, None] + c,
        2 * d[:, None] + r,
        length[x[:, None]] + 1,
        y[:, None],
        f & (F - 1),
        length[y[:, None]],
    ).ravel()
    # Growing toggles balance unless the cap removes an old zero.
    odd = (length.take(x, mode="clip") == H) ^ bool(bal)
    t = db.find(k, np.repeat(odd.astype(U), 4))
    miss = np.flatnonzero(t == db.n)
    for level in range(2):
        if not len(miss):
            break
        if level:
            # A single omission did not work. Remove an oldest zero on
            # the heavier side, then search again from this shorter pair.
            X, D, Y, E = split(k[miss])
            a, b = dist(X, D, Y, E)
            ax, by = length[X], length[Y]
            take = (a > b) | ((a == b) & (ax >= by))
            check(np.all(np.where(take, ax, by) > 0))
            k[miss] = key(
                *restrict(X, D, tail[ax - take, D]),
                *restrict(Y, E, tail[by - ~take, E]),
            )
            # The first pass already tested this truncation.
        X, D, Y, E = split(k[miss])
        a, b = dist(X, D, Y, E)
        for inp, ca, cb in (((X, D, Y, E), a, b), ((Y, E, X, D), b, a)):
            for ix, z, is_same in options(*inp, db, ca, cb):
                p = miss[ix]
                old = t[p]
                alt = np.flatnonzero((old != db.n) & (z != db.n) & (z != old))
                if not is_same:
                    t[p] = np.where(old == db.n, z, old)
                if len(alt):
                    if not is_same:
                        # Resolve clear cross-arm cases immediately, store the rest.
                        ii = ix[alt]
                        left = priority[index[X[ii]] + D[ii]]
                        right = priority[index[Y[ii]] + E[ii]]
                        score = left - right
                        sizes = (length[X[ii]] + length[Y[ii]]).astype(np.int32)
                        take = alt[score < 0]
                        t[p[take]] = z[take]
                        z[take] = old[take]
                        alt = alt[abs(score) < (2560 if bal else 480 + 45*(sizes-13))]
                    else:
                        if level and not bal:
                            continue
                        ii = ix[alt]
                        ax_i, ad_i = inp[0], inp[1]
                        thresh = 40 if bal else 2
                        alt = alt[gap12[index[ax_i[ii]] + ad_i[ii]] < thresh]
                        if not len(alt):
                            continue
                        if extras.next + len(alt) > extras.cap:
                            rem = extras.cap - extras.next
                            if rem <= 0:
                                continue
                            alt = alt[:rem]
                    if not len(alt) or extras.next + len(alt) > extras.cap:
                        continue
                    slots = p[alt]
                    if bal:
                        # Two interleaved actions per balanced source, four columns each.
                        slots = 2 * slots - (slots & 3) + 4 * (bal - 1)
                    check(slots[0] >= 0 and slots[-1] < (8 if bal else 4) * len(x))
                    check(np.all(slots[1:] > slots[:-1]))
                    gaps = np.diff(slots, prepend=0).astype(U)
                    large = np.flatnonzero(gaps >= 32)
                    check(len(gaps) <= 65536)
                    large = large.astype(np.uint16)
                    high = gaps[large]
                    if not len(high) or high.max() <= 65535:
                        high = high.astype(np.uint16)
                    packed = ((gaps & 31) << 27) | z[alt].view(U)
                    extras.append((off, large, high, packed))
        miss = miss[t[miss] == db.n]
    while len(miss):
        X, D, Y, E = split(k[miss])
        a, b = length.take(X, mode="clip"), length.take(Y, mode="clip")
        check(np.all(a + b > 0))
        take = a + 2 * popcnt.take(D, mode="clip") >= b + 2 * popcnt.take(
            E, mode="clip"
        )
        k[miss] = w = key(
            *restrict(X, D, tail[a - take, D]), *restrict(Y, E, tail[b - ~take, E])
        )
        t[miss] = z = db.find(w)
        miss = miss[z == db.n]
    rows = t.reshape(-1, 4)
    return rows


def estimate(x, d, y, e):
    """Propose a five-bit initial potential. Only the final drift is trusted."""

    def arm(x, d):
        l = length.take(x, mode="clip").astype(np.int32)
        a = popcnt.take(d, mode="clip").astype(np.int32)
        f = popcnt[occupied(x, d, length.take(x, mode="clip"))].astype(np.int32)
        back = (d << 5) >> l
        return (
            23 * l
            - 52 * a
            + 17 * f
            + 21 * ((back >> 3) & 1)
            + 12 * ((back >> 2) & 1)
            + 9 * ((back >> 1) & 1)
            + 6 * (back & 1),
            a,
            f,
        )

    h, a, b = arm(x, d)
    k, p, q = arm(y, e)
    return (
        np.clip((h + k + 11 * abs(a - p) + 9 * abs(b - q) + 30) // 16, 0, 31).astype(
            np.uint8
        )
        << 3
    )


class Pool(list):
    def __init__(self, n, cap=None):
        super().__init__()
        self.data = np.empty(n, U)
        self.next = 0
        self.cap = n if cap is None else min(n, cap)

    def append(self, item):
        off, large, high, arr = item
        end = self.next + len(arr)
        block = self.data[self.next : end]
        check(len(block) == len(arr))
        block[:] = arr
        self.next = end
        super().append((off, large, high, block))

    def clear(self):
        super().clear()
        del self.data


def compute(pair):
    """Each read consumes one letter. The score gain is a bit.
    A read can change the witnessing subsequence, as in ordinary LCS DP.
    The drift estimates twice the score per read. Swapping physical
    roles in a second block makes the mean lengths equal (README).
    """
    global transform, pcm, index, plans, priority, gap12
    keys, m = pair
    n = len(keys)
    log("states", n, m)
    # After sorting by code, the first m rows admit both readings. The rest have
    # an option to shorten to a balanced state before the draw.
    check(0 < m < n < 2**27 and sys.byteorder == "little")
    db = Compact(keys)
    check(db.m == m)
    db_root = db.root
    log("empty row", db_root)
    # The upper quarter is reserved for expansion after the alternatives are freed.
    windows = np.empty((n + m, 4), np.int32)
    triple = windows.ravel()[:3 * (n + m)].reshape(-1, 3).view(U)
    last = np.empty(n + m, np.uint16)
    del keys, pair

    def pack(sl, rows):
        a = rows.view(U)
        dst = triple[sl]
        for c in range(3):
            dst[:, c] = a[:, c] | (((a[:, 3] >> (5 * c)) & U(31)) << 27)
        last[sl] = a[:, 3] >> 15

    def unpack(sl):
        src = triple[sl]
        out = np.empty((len(src), 4), U)
        out[:, :3] = src & U(0x7FFFFFF)
        out[:, 3] = ((src[:, 0] >> 27) | ((src[:, 1] >> 27) << 5)
                     | ((src[:, 2] >> 27) << 10) | (last[sl].astype(U) << 15))
        return out.view(np.int32)

    def write(start, rows):
        stop = start + len(rows)
        check(rows.min() >= 0 and rows.max() < n)
        pack(slice(start, stop), rows)

    mid = (n - m + 1) // 2
    g = np.empty(n + m, np.uint8)
    halves = g[:mid + m]
    # Keep alternatives in one contiguous allocation. Size is only a
    # capacity hint. A larger number of hits would abort verification.
    extra = Pool(n * 4, cap=60000000)
    batches = []
    for start, end in ((0, m), (m, n)):
        step = 16384 if start else 12288
        for i in range(start, end, step):
            if (i - start) % (step * 256) == 0:
                log("edges", i, sum(len(z) for _, _, _, z in extra))
            sl = slice(i, min(i + step, end))
            x, a, y, b = db.decode_range(i, sl.stop)
            begin = len(extra)
            if start == 0:
                row1 = edges(x, a, y, b, db, extra, 4 * (n - m + 2 * i), 1)
                row2 = edges(y, b, x, a, db, extra, 4 * (n - m + 2 * i), 2)
                write(n - m + 2 * i, np.stack((row1, row2), 1).reshape(-1, 4))
            else:
                p, q = dist(x, a, y, b)
                go = p > q
                x, a, y, b = (
                    np.where(go, y, x),
                    np.where(go, b, a),
                    np.where(go, x, y),
                    np.where(go, a, b),
                )
                write(i - m, edges(x, a, y, b, db, extra, 4 * (i - m)))
            lo = i - m if start else n - m + 2 * i
            hi = sl.stop - m if start else n - m + 2 * sl.stop
            batches.append((lo, hi, begin, len(extra)))
    log("built", n + m, sum(len(z) for _, _, _, z in extra))
    del row1, row2
    check(m < (1 << 24))
    # Queries during this pass read balanced tags only.
    for i in range(m, n, 16384):
        j = min(n, i + 16384)
        x, a, y, b = db.decode_range(i, j)
        p, q = dist(x, a, y, b)
        go = p > q
        X, D = np.where(go, x, y), np.where(go, a, b)
        Y, E = np.where(go, y, x), np.where(go, b, a)
        plan = plans[index[X] + D]
        z = db.find(key(*trim(X, D, plan), Y, E), U(0))
        bad = np.flatnonzero((z == n) & (plan >= 16))
        while len(bad):
            plan[bad] >>= 4
            z[bad] = db.find(key(*trim(X[bad], D[bad], plan[bad]), Y[bad], E[bad]), U(0))
            bad = bad[(z[bad] == n) & (plan[bad] >= 16)]
        bad = np.flatnonzero(z == n)
        if len(bad):
            z[bad] = db.find(small(X[bad], D[bad], Y[bad], E[bad]), U(0))
        check(np.all((z < m) | (z == n)))
        z[z == n] = db.root
        # The larger zero count identifies the arm crossed by the draw.
        gain = occupied(X, D, length[X]).astype(U)
        est = estimate(x, a, y, b).astype(U) >> 4
        check(gain.max() < 16 and est.max() < 16)
        db.tags[i:j] = z.view(U) | (gain << 24) | (est << 28)
    del transform, pcm, index, plans, priority, gap12
    # No further lookup is needed. The balanced tags are still intact.
    del db.info, db.ptr, db.widths
    init = np.empty(max(36000000, m), np.uint8)[:m]
    for i in range(0, m, 16384):
        j = min(m, i + 16384)
        x, d, y, e = db.decode_range(i,j)
        init[i:j] = estimate(x, d, y, e)
        first = occupied(y, e, length[y])
        second = occupied(x, d, length[x])
        check(first.max() < 16 and second.max() < 16)
        halves[mid+i:mid+j] = first | (second << 4)
    proj = db.tags
    del db
    # Discard the balanced tags before touching the potential buffer.
    for i in range(0, n - m, 65536):
        j = min(n - m, i + 65536)
        proj[i:j] = proj[m+i:m+j].copy()
    proj.resize(n-m, refcheck=False)
    # Keep the initial estimates in bytes until the projections shrink.
    wide = np.empty(n, np.int32)
    v = wide.view(np.int16)[:n]
    initial = v.view(np.uint8)[:n]
    np.right_shift(init, 3, out=initial[:m])
    del init
    # Encode blocks with frequent resets by a bitmap and a list of
    # non-reset destinations. Dense blocks use three bytes per row.
    byte = proj.view(np.uint8)
    offsets = [0]
    modes = []
    blocksize = 32768
    for i in range(0, n - m, blocksize):
        j = min(n - m, i + blocksize)
        part = proj[i:j].copy()
        initial[m+i:m+j] = 2 * (part >> 28) + 1
        gain = (part >> 24) & 15
        if len(gain) % 2:
            check(j == n-m)
            gain = np.pad(gain, (0,1))
        halves[i//2:(j+1)//2] = gain[::2] | (gain[1::2] << 4)
        part &= U(0xFFFFFF)
        check(part.max() < m)
        keep = part != db_root
        pos = offsets[-1]
        high = (part >> 16).astype(np.uint8)
        counts = np.bincount(high)
        mode = int(counts.argmax())
        if counts[mode] - (len(part)+7)//8 > 3*(len(part) - int(np.count_nonzero(keep))) and counts[mode] > len(part)//4:
            modes.append(mode)
            diff = high != mode
            flags = np.packbits(diff)
            p = pos + len(flags)
            byte[pos:p] = flags
            q = p + 2*len(part)
            byte[p:q].view(np.uint16)[:] = part
            rem = high[diff]
            end = q+len(rem)
            byte[q:end] = rem
        else:
            modes.append(-1)
            if np.count_nonzero(keep) * 16 < 15 * len(part):
                mask = np.packbits(keep)
                byte[pos:pos+len(mask)] = mask
                pos += len(mask)
                part = part[keep]
            end = pos + 3*len(part)
            byte[pos:end].reshape(-1,3)[:] = part.view(np.uint8).reshape(-1,4)[:,:3]
        check(end <= offsets[-1] + 3*(j-i))
        offsets.append(end)
    del byte
    proj.resize((offsets[-1]+3)//4, refcheck=False)
    packed_proj = proj.view(np.uint8)

    def shorter(sl):
        b = sl.start // blocksize
        count = sl.stop - sl.start
        check(b*blocksize == sl.start and count == min(blocksize, n-m-sl.start))
        p,q = offsets[b:b+2]
        if modes[b] >= 0:
            h = p+(count+7)//8
            flags = np.unpackbits(packed_proj[p:h], count=count).view(bool)
            high = np.full(count, modes[b], np.int32)
            high[flags] = packed_proj[h+2*count:q]
            return (high << 16) | packed_proj[h:h+2*count].view(np.uint16)
        sparse = q-p < 3*count
        if sparse:
            h = p + (count+7)//8
            keep = np.unpackbits(packed_proj[p:h], count=count).view(bool)
            p = h
        lo,mid,hi = packed_proj[p:q].reshape(-1,3).T
        vals = lo.astype(np.int32) | (mid.astype(np.int32)<<8) | (hi.astype(np.int32)<<16)
        if not sparse:
            return vals
        out = np.full(count, db_root, np.int32)
        out[keep] = vals
        return out

    log("projections ready", offsets[-1], "bytes")
    unit = 5000
    charge = 3130
    for stop in range(n, 0, -65536):
        sl = slice(max(0, stop - 65536), stop)
        v[sl] = initial[sl].astype(np.int16) * 800
    del initial
    # Each table entry expands a pair of nibbles into two bytes.
    ix = np.arange(256, dtype=np.uint16)
    gains16 = popcnt[ix & 15].astype(np.uint16) | (popcnt[ix >> 4].astype(np.uint16) << 8)
    bits = np.array([1, 2, 4, 8], np.uint8)
    skips = 0
    def read_gains(sl, tied):
        base = n - m if tied else 0
        a, b = sl.start - base, sl.stop - base
        check(a % 2 == 0)
        first = mid if tied else 0
        data = halves[first+a//2:first+(b+1)//2]
        return gains16.take(data, mode="clip").view(np.uint8)[:b-a]

    # Fix both choices at sweep 12. Keep the smaller row representation
    # through both freezes, then release proj and expand in place.
    for it in range(64 + 1):
        if it in (6, 12, 16):
            for lo, hi, begin, end in batches:
                if begin == end:
                    continue
                block = unpack(slice(lo, hi))
                slots = block.ravel()
                for off, large, high, packed in extra[begin:end]:
                    check(off == 4 * lo)
                    delta = packed >> 27
                    delta[large] = high
                    r = np.cumsum(delta, dtype=np.int32)
                    z = (packed & 0x7FFFFFF).view(np.int32)
                    old = slots[r]
                    ok = v.take(z, mode="clip") > v.take(old, mode="clip")
                    slots[r] = np.where(ok, z, old)
                    if it < 16:
                        packed[:] = (packed & U(0xF8000000)) | np.where(ok, old, z).view(U)
                pack(slice(lo, hi), block)
            if it == 16:
                extra.clear()
                del packed
                # Expand the balanced gains first, then the unbalanced gains.
                # Start at the end so no unread half-byte is lost.
                for end in range(mid + m, mid, -65536):
                    start = max(mid, end - 65536)
                    v0 = halves[start:end].copy()
                    p = n - m + 2 * (start - mid)
                    check(p >= start)
                    g[p:p+2*len(v0):2] = (v0 & 15)
                    g[p+1:p+2*len(v0):2] = v0 >> 4
                for end in range(mid, 0, -65536):
                    start = max(0, end - 65536)
                    v0 = halves[start:end].copy()
                    stop = min(n - m, 2 * end)
                    g[2*start:stop:2] = v0 & 15
                    g[2*start+1:stop:2] = v0[:stop//2-start] >> 4
                del halves
                check(g.max() < 16)
        if it == 19:
            for stop in range(n, 0, -65536):
                sl = slice(max(0, stop - 65536), stop)
                wide[sl] = v[sl].astype(np.int32) * 2000
            v = wide
            unit = 10000000
            charge = 6265200
        if it == 29:
            log("int32 ignored outcomes", skips)
            del proj, packed_proj
            for stop in range(n, 0, -65536):
                sl = slice(max(0, stop - 65536), stop)
                windows[sl] = unpack(sl)
            del triple, last, rows, src
            windows.resize((n, 4), refcheck=False)
            g.resize(n, refcheck=False)
            check(windows.min() >= 0 and windows.max() < n and g.max() <= 4)
        # Centering adjustments to reduce asynchronous update bias.
        if it in (40, 46, 51, 56, 60, 62, 63):
            charge += (int(v[db_root]) - previous_root) // 2
            check(6000000 < charge < 6500000)
            log("adjusted charge", charge)
        previous_root = int(v[db_root])
        # The final pass reads a fixed V and a single action per state.
        final = it == 64
        dtype = np.int64 if final else np.int32
        low, high = 2**60, -(2**60)
        if it == 0 or it == 19 or it == 29 or final:
            check(v.min() >= -300000000 and v.max() <= 300000000)
        for first, end in ((0, m), (m, n)):
            tied = first == 0
            batch = 16384 if tied else 32768
            for i in range(first, end, batch):
                j = min(i + batch, end)
                sl = slice(n-m+i,n-m+j) if tied else slice(i-m,j-m)
                if tied and it < 29:
                    sl = slice(n-m+2*i,n-m+2*j)
                if it < 28:
                    # Sum directly from three contiguous words and one uint16.
                    src = triple[sl]
                    u = np.einsum("ij->i", v.take(src & U(0x7FFFFFF), mode="clip"), dtype=dtype)
                    fourth = ((src[:, 0] >> 27) | ((src[:, 1] >> 27) << 5)
                              | ((src[:, 2] >> 27) << 10) | (last[sl].astype(U) << 15))
                    u += v.take(fourth, mode="clip")
                else:
                    rows = unpack(sl) if it == 28 else windows[sl]
                    vals = v.take(rows, mode="clip")
                    if it == 28:
                        # High-precision int32 ignore-outcome selection before bal/shorter freeze.
                        here = np.arange(i, j, dtype=np.int32)
                        if tied:
                            here = here.repeat(2)
                        skip = ((g[sl, None] & bits) == 0) & (vals < v[here, None])
                        skips += int(np.count_nonzero(skip))
                        np.copyto(rows, here[:, None], where=skip)
                        np.copyto(vals, v[here, None], where=skip)
                        if not tied:
                            pack(sl, rows)
                        g[sl] = popcnt[g[sl]]
                    u = np.einsum("ij->i", vals, dtype=dtype)
                reward = read_gains(sl, tied) if it < 16 else (popcnt[g[sl]] if it < 28 else g[sl])
                u += reward.astype(dtype) * (2 * unit)
                if tied and it < 29:
                    if it == 28:
                        keep = np.arange(0,len(u),2,dtype=np.int32) + (u[1::2] > u[::2])
                        pack(slice(n-m+i,n-m+j), rows[keep])
                        g[n-m+i:n-m+j] = g[sl][keep]
                    u = np.maximum(u[::2], u[1::2])
                if final:
                    diff = u - 4 * v[i:j].astype(np.int64)
                    low = min(low, int(diff.min()))
                    high = max(high, int(diff.max()))
                else:
                    u >>= 2
                    u -= charge
                    if not tied and it < 29:
                        choice = shorter(sl)
                        alt = v.take(choice, mode="clip")
                        if it == 28:
                            r = np.flatnonzero(alt > u)
                            if len(r):
                                source = n-m+choice[r]
                                rows[r] = unpack(source)
                                pack(sl, rows)
                                g[sl][r] = g[source]
                        np.maximum(u, alt, out=u)
                    if it < 19:
                        check(u.min() >= -32768 and u.max() <= 32767)
                    else:
                        check(u.min() >= -300000000 and u.max() <= 300000000)
                    v[i:j] = u
        if final:
            log("drift", low, high, "over", 4 * unit)
            return Fraction(low, 4 * unit)
        if it % 4 == 3:
            log("iteration", it, v[0])


if __name__ == "__main__":
    build()
    pcm = pm.T.copy()
    del pm
    index, plans = make_plans()
    measured = compute(lower_keys(13500000, 21, 30600000, 8500000))
    LO = measured
    check(LO > PREVIOUS)
    print(json.dumps({"interval": [str(LO), "1"]}))
