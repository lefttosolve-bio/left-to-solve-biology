"""Certified lower bound for the four-letter Chvatal-Sankoff constant (gamma_4).

Builds on the adaptive-reading two-arm corner invariant, canonicalisation,
multiplicative-tag dictionary, alternative-destination pool, ignore-outcome
policy, and exact signed int64 final drift verification of #1045 (mrcoven94-19),
#1291 (semyonfox-1), and #1294 (tanaeem-moosa-3).

Key algorithmic and engineering improvements over #1294 (tanaeem-moosa-3):
  1. Lossless 4-bit gain packing inside the top 4 free bits of `last` (uint16):
     each row packs 4 x 27-bit destinations (108 bits) plus its 4-bit gain mask
     (4 bits) into 112 bits = 14 B/row (`triple` uint32x3 + `last` uint16),
     eliminating the separate `g` array (~86 MB), `halves`, `read_gains`, and
     sweep-16 gain expansion at peak RSS.
  2. Full int32 precision for alternative-destination resolution: freeing `g`
     allows widening potentials `V` from int16 (unit=5000) to int32 (unit=10^7,
     2000x finer) at sweep 11 BEFORE resolving stored alternatives at sweeps 13
     and 17 in exact int32 precision, then freeing `extra` before policy freeze
     at sweep 22 (with Gauss-Seidel half-step bias compensation on unbalanced
     ignore/projection comparisons).
  3. Rebalanced dictionary scoring (`bbon_last=0`, `w_ones=6`, `w_dones=6`,
     `w_rep=1`): retains higher-value unbalanced states before final-round
     balanced-child expansion, lowers the balanced-state ratio (~19.0% vs
     ~20.1%), and improves the certified lower bound per byte of RAM.
  4. Faster exact graph build and sweeps within the 1-CPU / 2-GiB / 600-s
     Docker sandbox: `Compact(div=4)` with packed 27+5-bit `ptr` (eliminating
     the separate `widths` array and second DRAM miss) and 16K cache-chunked
     binary search, preferred-arm-first lazy second-arm lookup in `edges()`,
     gated same-arm 2nd-omission search on balanced states (`gap12 < 52`),
     flat 3-byte `proj` lookup table, and L1/L2-friendly 8K column-sum gathers
     both pre-freeze and post-freeze.

Every heuristic (pruning weights, deletion rankings, alternative filters, value
iteration schedule, pre-freeze skip, charge centering) affects only policy
search, never soundness: the final pass (`final = (it == total_it)`) evaluates
`Q(s) - 4 V(s)` in exact signed int64 with fixed `V` and one frozen legal
action per state over all states, using zero floating-point arithmetic anywhere.
"""

if not __debug__:
    raise SystemExit(1)

import os

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

import itertools
import json
import resource
import sys
import time
from fractions import Fraction

import numpy as np

H, K = 8, 2  # arm cap and protected upper positions
F = 1 << H
U = np.uint32
L = np.uint64
T = time.monotonic_ns()

PREVIOUS = Fraction(626531, 1000000)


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


def build():
    """Shared crossing, letter-match, permutation, and truncation tables."""
    global cross, prefix, length, pm, transform, order, fuse, common, tail, popcnt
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

    popcnt = np.array([i.bit_count() for i in range(F)], dtype=np.uint8)


def key(x, d, y, e):
    """Canonical 64-bit pair key via single joint alphabet permutation + arm swap."""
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
    m = U(1) << (2 * a)
    return (x & (m - U(1))) | m, d & ((U(1) << a) - U(1))


class Compact:
    """Group by balance and first word; invertible multiplicative tag within each group."""

    MUL = U(2654435761)
    INV = U(pow(2654435761, -1, 1 << 32))

    @classmethod
    def code(cls, k, parity=None):
        if parity is not None:
            lane = (k >> 32).astype(U)
            group = (lane >> 8) | (parity << 17)
            return group, ((lane << 25) | k.astype(U)) * cls.MUL
        x, d, y, e = split(k)
        a = length.take(x, mode="clip") ^ length.take(y, mode="clip")
        b = popcnt.take(d, mode="clip") ^ popcnt.take(e, mode="clip")
        check(d.max(initial=0) < 128)
        group = x | (((a ^ b).astype(U) & 1) << 17)
        tag = ((d << 25) | k.astype(U)) * cls.MUL
        return group, tag

    def home(self, group, tag):
        info = self.info.take(group, mode="clip")
        return info.astype(U) + ((tag.astype(L) * (info >> 32)) >> 32).astype(U)

    def __init__(self, keys, div=4):
        self.n = n = len(keys)
        check(n < 2**27)
        size = 1 << 18
        counts = np.zeros(size, np.int64)
        for i in range(0, n, 131072):
            part = keys[i : i + 131072]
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
        for i in range(0, n, 65536):
            part = keys[i : i + 65536]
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
        self.has_ovf = False
        for i in range(0, len(self.ptr) - 1, 65536):
            j = min(len(self.ptr) - 1, i + 65536)
            widths = self.ptr[i + 1 : j + 1] - self.ptr[i:j]
            if int(widths.max()) >= 31:
                self.has_ovf = True
            self.ptr[i:j] |= np.minimum(widths, U(31)) << U(27)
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

    def _find_chunk(self, home, target):
        pw = self.ptr.take(home, mode="clip")
        left = (pw & U(0x7FFFFFF)).astype(np.int32)
        size = pw >> U(27)
        end = left + size.astype(np.int32)
        if self.has_ovf:
            ov = np.flatnonzero(size == 31)
            if len(ov):
                end[ov] = (self.ptr[home[ov] + 1] & U(0x7FFFFFF)).astype(np.int32)
        pos = np.flatnonzero(size >= 16)
        while len(pos):
            test = left[pos] + 15
            pos = pos[self.tags[test] < target[pos]]
            left[pos] += 16
            pos = pos[left[pos] + 15 < end[pos]]
        p8 = np.flatnonzero(left + 7 < end)
        if len(p8):
            left[p8] += (self.tags[left[p8] + 7] < target[p8]).astype(np.int32) * 8
        for step in (4, 2, 1):
            test = left + (step - 1)
            left += (
                (test < end) & (self.tags.take(test, mode="clip") < target)
            ).astype(np.int32) * step
        return np.where(
            (left < end) & (self.tags.take(left, mode="clip") == target), left, self.n
        )

    def find(self, k, parity=None):
        group, target = self.code(k, parity)
        home = self.home(group, target)
        nq = len(home)
        if nq <= 16384:
            return self._find_chunk(home, target)
        out = np.empty(nq, np.int32)
        for s in range(0, nq, 16384):
            e = min(nq, s + 16384)
            out[s:e] = self._find_chunk(home[s:e], target[s:e])
        return out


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
    for i in range(0, n, 131072):
        hist += np.bincount(arr[i : i + 131072] >> 16, minlength=65536)
    cs = np.cumsum(hist)
    hi = int(np.searchsorted(cs, target, side="right"))
    rem = target - (int(cs[hi - 1]) if hi > 0 else 0)
    hist2 = np.zeros(65536, np.int64)
    hi_u = U(hi)
    for i in range(0, n, 131072):
        blk = arr[i : i + 131072]
        m = (blk >> 16) == hi_u
        if np.any(m):
            hist2 += np.bincount(blk[m] & 65535, minlength=65536)
    cs2 = np.cumsum(hist2)
    lo = int(np.searchsorted(cs2, rem, side="right"))
    return U((hi << 16) | lo)


def lower_keys(front, depth, r18_take, r16_take):
    """Prune by propagated integer mass and optimized arm-complexity penalty."""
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

    MMAP_L = 4500000
    MMAP_U = 9000000

    for it in range(1, depth + 1):
        m = len(keys)
        if it == depth:
            del mass
            mass_raw = None
            nbal = 0
            for i in range(0, m, 65536):
                a, b = dist(*split(keys[i : i + 65536]))
                nbal += int(np.count_nonzero(a == b))
            need_f = m + 4 * nbal
            buf_raw = np.empty(max(need_f, MMAP_L), L)
            buf = buf_raw[:need_f]
            buf[:m] = keys
            used = m
            for i in range(0, m, 32768):
                part = keys[i : i + 32768]
                x, d, y, e = split(part)
                a, b = dist(x, d, y, e)
                ti = np.flatnonzero(a == b)
                if len(ti):
                    gen = move_xy(x[ti], d[ti], y[ti], e[ti], a[ti], b[ti], True).ravel()
                    buf[used : used + len(gen)] = gen
                    used += len(gen)
            del keys, part, x, d, y, e, a, b, ti
            keys_raw = None
            for i in range(0, used, 65536):
                part = buf[i : min(i + 65536, used)]
                x0, d0, y0, e0 = split(part)
                a, b = dist(x0, d0, y0, e0)
                check(np.all(abs(a - b) <= 1) and d0.max() < 128)
                group, tag = Compact.code(part, (a != b).astype(U))
                part[:] = (group.astype(L) << 32) | tag
            del part
            buf[:used].sort()
            wpos = 1
            prev = buf[0]
            for i in range(1, used, 131072):
                j = min(used, i + 131072)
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
        for i in range(0, m, 65536):
            a, b = dist(*split(keys[i : i + 65536]))
            ntie += int(np.count_nonzero(a == b))
        need_b = 5 * m + 4 * ntie
        if need_b >= 16384:
            buf_raw = np.empty(max(need_b, MMAP_L), L)
            buf = buf_raw[:need_b]
        else:
            buf_raw = np.empty(need_b, L)
            buf = buf_raw
        cnt = 5 * m
        for i in range(0, m, 32768):
            sl = slice(i, min(i + 32768, m))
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
        for i in range(1, cnt, 131072):
            j = min(cnt, i + 131072)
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
            j = min(cnt, i + 131072)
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
                rank = rank_raw[: len(keys)]
            else:
                rank_raw = np.empty(len(keys), U)
                rank = rank_raw
            factors = np.array([8192, 6889, 5793, 4871], U)
            bbon = 0 if it == depth - 1 else 3
            for i in range(0, len(keys), 65536):
                sl = slice(i, min(i + 65536, len(keys)))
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
                    6 * (ax + by)
                    + 6 * abs(ax - by)
                    + (rx + ry)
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
            for i in range(0, len(rank), 131072):
                gt_cnt += int(np.count_nonzero(rank[i : i + 131072] > cut))
            ties_rem = take - gt_cnt
            wpos = 0
            for i in range(0, len(rank), 131072):
                rblk = rank[i : i + 131072]
                mk = rblk > cut
                if ties_rem > 0:
                    ti = np.flatnonzero(rblk == cut)
                    if len(ti):
                        use = min(len(ti), ties_rem)
                        mk[ti[:use]] = True
                        ties_rem -= use
                k_sel = keys[i : i + 131072][mk]
                m_sel = mass[i : i + 131072][mk]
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
    """Rank legal oldest-zero-run omissions by score against all length-five continuations."""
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
                valid &= ((w >> (2 * j)) & 3) != ((w >> (2 * j + 2)) & 3)
            q = np.flatnonzero(valid)
            m = U(1) << (2 * j[q])
            xx = (w[q] & (m - U(1))) | ((w[q] >> 2) & (U(0xFFFFFFFF) ^ (m - U(1))))
            z = values[index[xx] + d[q]]
            scores[q, depth - 1] = 8 * z + 9 - depth
        loss = values[ids].astype(np.int32) - ((np.maximum(scores.max(axis=1), 1) - 1) >> 3).astype(np.int32)
        rear = ((d << 5) >> l).astype(np.int32)
        free = popcnt[occupied(w, d, l)].astype(np.int32)
        distinct = popcnt[prefix[w]].astype(np.int32)
        base = (
            5 * l.astype(np.int32)
            - 2 * (distinct + free)
            + 3 * ((rear >> 3) & 1)
            + 3 * ((rear >> 2) & 1)
            + 2 * ((rear >> 1) & 1)
        )
        priority[ids] = 64 * base - loss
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
    j = (code & U(15)) - U(1)
    m = U(1) << (2 * j)
    word = (x & (m - U(1))) | ((x >> 2) & (U(0xFFFFFFFF) ^ (m - U(1))))
    return restrict(word, d, tail[length[x] - U(1), d])


def options_one(x, d, y, e, db, parity, want_t2_thresh):
    """First and (only when eligible) second distinct legal omissions on arm (x, d)."""
    idx = index[x] + d
    plan = plans[idx].copy()
    check(np.all((plan & 15) > 0))
    t1 = np.full(len(x), db.n, np.int32)
    if want_t2_thresh > 0:
        want2 = gap12[idx] < want_t2_thresh
        t2 = np.full(len(x), db.n, np.int32) if np.any(want2) else None
    else:
        want2 = None
        t2 = None
    q = np.arange(len(x), dtype=np.int32)
    while len(q):
        z = db.find(key(*trim(x[q], d[q], plan[q]), y[q], e[q]), parity[q])
        need1 = t1[q] == db.n
        hit1 = need1 & (z != db.n)
        if np.any(hit1):
            t1[q[hit1]] = z[hit1]
        if t2 is not None:
            hit2 = (~need1) & want2[q] & (z != db.n) & (z != t1[q])
            if np.any(hit2):
                t2[q[hit2]] = z[hit2]
            plan[q] >>= 4
            keep = ((t1[q] == db.n) | (want2[q] & (t2[q] == db.n))) & (plan[q] >= 1)
            q = q[keep]
        else:
            plan[q] >>= 4
            q = q[(t1[q] == db.n) & (plan[q] >= 1)]
    return t1, t2


def push_extra(extras, off, bal, n_in, p_slots, z_vals):
    if not len(p_slots) or extras.next >= extras.cap:
        return
    if extras.next + len(p_slots) > extras.cap:
        rem = extras.cap - extras.next
        if rem <= 0:
            return
        p_slots = p_slots[:rem]
        z_vals = z_vals[:rem]
    slots = (2 * p_slots - (p_slots & 3) + 4 * (bal - 1)) if bal else p_slots
    check(slots[0] >= 0 and slots[-1] < (8 if bal else 4) * n_in)
    check(np.all(slots[1:] > slots[:-1]))
    gaps = np.diff(slots, prepend=0).astype(U)
    large = np.flatnonzero(gaps >= 32)
    check(len(gaps) <= 65536)
    large = large.astype(np.uint16)
    high = gaps[large]
    if not len(high) or high.max() <= 65535:
        high = high.astype(np.uint16)
    packed = ((gaps & 31) << 27) | z_vals.view(U)
    extras.append((off, large, high, packed))


def edges(x, d, y, e, db, extras, off, bal=0):
    c = np.arange(4, dtype=U)[None, :]
    f = cross.ravel().take((e[:, None] << 8) | pcm[y], mode="clip")
    r = f >> H
    gmask = (r[:, 0] | (r[:, 1] << 1) | (r[:, 2] << 2) | (r[:, 3] << 3)).astype(np.uint16)
    k = lower_primary(
        4 * x[:, None] + c,
        2 * d[:, None] + r,
        length[x[:, None]] + 1,
        y[:, None],
        f & (F - 1),
        length[y[:, None]],
    ).ravel()
    odd = (length.take(x, mode="clip") == H) ^ bool(bal)
    t = db.find(k, np.repeat(odd.astype(U), 4))
    miss = np.flatnonzero(t == db.n)
    for level in range(2):
        if not len(miss):
            break
        if level:
            X, D, Y, E = split(k[miss])
            a, b = dist(X, D, Y, E)
            ax, by = length[X], length[Y]
            take = (a > b) | ((a == b) & (ax >= by))
            check(np.all(np.where(take, ax, by) > 0))
            k[miss] = key(
                *restrict(X, D, tail[ax - take, D]),
                *restrict(Y, E, tail[by - ~take, E]),
            )
        X, D, Y, E = split(k[miss])
        a, b = dist(X, D, Y, E)
        eq = (a == b) & (a > 0)
        score = np.zeros(len(miss), np.int32)
        if np.any(eq):
            eqi = np.flatnonzero(eq)
            score[eqi] = (
                priority[index[X[eqi]] + D[eqi]].astype(np.int32)
                - priority[index[Y[eqi]] + E[eqi]].astype(np.int32)
            )
        use_y = (b > a) | (eq & (score < 0))
        v1 = np.flatnonzero((a > 0) | (b > 0))
        if len(v1):
            sw = use_y[v1]
            X1 = np.where(sw, Y[v1], X[v1])
            D1 = np.where(sw, E[v1], D[v1])
            Y1 = np.where(sw, X[v1], Y[v1])
            E1 = np.where(sw, D[v1], E[v1])
            t2_th = 52 if (bal and extras.next < extras.cap) else 0
            t1, t2 = options_one(X1, D1, Y1, E1, db, eq[v1].astype(U), t2_th)
            p1 = miss[v1]
            hit1 = t1 != db.n
            t[p1[hit1]] = t1[hit1]
            if t2 is not None:
                h2 = np.flatnonzero(t2 != db.n)
                if len(h2):
                    push_extra(extras, off, bal, len(x), p1[h2], t2[h2])
            if np.any(eq):
                want_alt = np.zeros(len(miss), bool)
                if extras.next < extras.cap:
                    if bal:
                        want_alt = eq & (np.abs(score) < 2800)
                    elif level == 0:
                        sizes = (length[X] + length[Y]).astype(np.int32)
                        want_alt = eq & (np.abs(score) < (360 + 34 * (sizes - 13)))
                v2 = np.flatnonzero(eq & ((t[miss] == db.n) | want_alt))
                if len(v2):
                    sw2 = ~use_y[v2]
                    X2 = np.where(sw2, Y[v2], X[v2])
                    D2 = np.where(sw2, E[v2], D[v2])
                    Y2 = np.where(sw2, X[v2], Y[v2])
                    E2 = np.where(sw2, D[v2], E[v2])
                    t2_th2 = 52 if (bal and extras.next < extras.cap) else 0
                    z1, z2 = options_one(X2, D2, Y2, E2, db, np.ones(len(v2), U), t2_th2)
                    p2 = miss[v2]
                    old = t[p2]
                    fill = (old == db.n) & (z1 != db.n)
                    if np.any(fill):
                        t[p2[fill]] = z1[fill]
                    alt = np.flatnonzero((old != db.n) & (z1 != db.n) & (z1 != old))
                    if len(alt):
                        push_extra(extras, off, bal, len(x), p2[alt], z1[alt])
                    if z2 is not None:
                        h2b = np.flatnonzero((z2 != db.n) & (z2 != t[p2]))
                        if len(h2b):
                            push_extra(extras, off, bal, len(x), p2[h2b], z2[h2b])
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
    return t.reshape(-1, 4), gmask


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
    """Build exact transition table, run policy search, and certify exact int64 drift."""
    global transform, pcm, index, plans, priority, gap12
    keys, m = pair
    n = len(keys)
    log("states", n, m)
    check(0 < m < n < 2**27 and sys.byteorder == "little")
    db = Compact(keys, div=4)
    check(db.m == m)
    db_root = db.root
    log("empty row", db_root)

    windows = np.empty((n + m, 4), np.int32)
    triple = windows.ravel()[: 3 * (n + m)].reshape(-1, 3).view(U)
    # Top 4 bits of `last` store the exact 4-bit gain mask (14 B/row total).
    last = np.empty(n + m, np.uint16)
    del keys, pair

    def pack(sl, rows, gmask=None):
        a = rows.view(U)
        dst = triple[sl]
        for c in range(3):
            dst[:, c] = a[:, c] | (((a[:, 3] >> (5 * c)) & U(31)) << 27)
        lo12 = (a[:, 3] >> 15).astype(np.uint16)
        if gmask is not None:
            last[sl] = lo12 | (gmask << np.uint16(12))
        else:
            last[sl] = (last[sl] & np.uint16(0xF000)) | lo12

    def unpack(sl):
        src = triple[sl]
        out = np.empty((len(src), 4), U)
        out[:, :3] = src & U(0x7FFFFFF)
        out[:, 3] = (
            (src[:, 0] >> 27)
            | ((src[:, 1] >> 27) << 5)
            | ((src[:, 2] >> 27) << 10)
            | ((last[sl] & np.uint16(0xFFF)).astype(U) << 15)
        )
        return out.view(np.int32)

    def write(start, rows, gmask):
        stop = start + len(rows)
        check(rows.min() >= 0 and rows.max() < n and gmask.max() < 16)
        pack(slice(start, stop), rows, gmask)

    extra_cap = 53000000
    extra = Pool(min(n * 4, extra_cap), cap=extra_cap)
    batches = []
    for start, end in ((0, m), (m, n)):
        step = 32768 if start else 16384
        for i in range(start, end, step):
            if (i - start) % (step * 128) == 0:
                log("edges", i, extra.next)
            sl = slice(i, min(i + step, end))
            x, a, y, b = db.decode_range(i, sl.stop)
            begin = len(extra)
            if start == 0:
                row1, g1 = edges(x, a, y, b, db, extra, 4 * (n - m + 2 * i), 1)
                row2, g2 = edges(y, b, x, a, db, extra, 4 * (n - m + 2 * i), 2)
                write(
                    n - m + 2 * i,
                    np.stack((row1, row2), 1).reshape(-1, 4),
                    np.stack((g1, g2), 1).reshape(-1),
                )
            else:
                p, q = dist(x, a, y, b)
                go = p > q
                x, a, y, b = (
                    np.where(go, y, x),
                    np.where(go, b, a),
                    np.where(go, x, y),
                    np.where(go, a, b),
                )
                rowu, gu = edges(x, a, y, b, db, extra, 4 * (i - m))
                write(i - m, rowu, gu)
            lo = i - m if start else n - m + 2 * i
            hi = sl.stop - m if start else n - m + 2 * sl.stop
            batches.append((lo, hi, begin, len(extra)))
    log("built", n + m, extra.next)
    del row1, row2, g1, g2, rowu, gu
    check(m < (1 << 24))

    for i in range(m, n, 32768):
        j = min(n, i + 32768)
        x, a, y, b = db.decode_range(i, j)
        p, q = dist(x, a, y, b)
        go = p > q
        X, D = np.where(go, x, y), np.where(go, a, b)
        Y, E = np.where(go, y, x), np.where(go, b, a)
        plan = plans[index[X] + D].copy()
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
        est = estimate(x, a, y, b).astype(U) >> 4
        check(est.max() < 16)
        db.tags[i:j] = z.view(U) | (est << 28)
    del transform, pcm, index, plans, priority, gap12
    del db.info, db.ptr
    init = np.empty(max(36000000, m), np.uint8)[:m]
    for i in range(0, m, 32768):
        j = min(m, i + 32768)
        x, d, y, e = db.decode_range(i, j)
        init[i:j] = estimate(x, d, y, e)
    proj = db.tags
    del db
    for i in range(0, n - m, 65536):
        j = min(n - m, i + 65536)
        proj[i:j] = proj[m + i : m + j].copy()
    proj.resize(n - m, refcheck=False)

    wide = np.empty(n, np.int32)
    v = wide.view(np.int16)[:n]
    initial = v.view(np.uint8)[:n]
    np.right_shift(init, 3, out=initial[:m])
    del init

    # Flat 3-byte projection store (zero bit-unpacking overhead during sweeps).
    proj_u8 = proj.view(np.uint8)
    for i in range(0, n - m, 65536):
        j = min(n - m, i + 65536)
        part = proj[i:j].copy()
        initial[m + i : m + j] = 2 * (part >> 28) + 1
        part &= U(0xFFFFFF)
        check(part.max() < m)
        proj_u8[3 * i : 3 * j].reshape(-1, 3)[:] = part.view(np.uint8).reshape(-1, 4)[:, :3]
    del proj_u8
    proj.resize((3 * (n - m) + 3) // 4, refcheck=False)
    proj_u8 = proj.view(np.uint8)

    def shorter(sl):
        lo, mid_b, hi = proj_u8[3 * sl.start : 3 * sl.stop].reshape(-1, 3).T
        return lo.astype(np.int32) | (mid_b.astype(np.int32) << 8) | (hi.astype(np.int32) << 16)

    log("projections ready", 3 * (n - m), "bytes")
    unit = 5000
    charge = 3132
    for stop in range(n, 0, -65536):
        sl = slice(max(0, stop - 65536), stop)
        v[sl] = initial[sl].astype(np.int16) * 800
    del initial

    bits = np.array([1, 2, 4, 8], np.uint8)
    last_hi = (np.arange(65536, dtype=U) & U(0xFFF)) << U(15)
    last_rew = popcnt[np.arange(65536, dtype=U) >> U(12)]
    skips = 0

    widen_it = 11
    extra_its = (5, 13, 17)
    extra_last = extra_its[-1]
    freeze_it = 22
    total_it = 56
    adj_its = (31, 38, 44, 48, 51, 53, 54, 55)

    g_cnt = None
    rows = None
    src = None
    packed = None
    mask27 = U(0x7FFFFFF)

    for it in range(total_it + 1):
        if it == widen_it:
            for stop in range(n, 0, -65536):
                sl = slice(max(0, stop - 65536), stop)
                wide[sl] = v[sl].astype(np.int32) * 2000
            v = wide
            unit = 10000000
            charge = 6265500
        if it in extra_its:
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
                    if it < extra_last:
                        packed[:] = (packed & U(0xF8000000)) | np.where(ok, old, z).view(U)
                pack(slice(lo, hi), block)
            if it == extra_last:
                extra.clear()
                packed = None
        if it == freeze_it + 1:
            log("int32 ignored outcomes", skips)
            del proj, proj_u8
            g_cnt = popcnt[last[:n] >> np.uint16(12)].copy()
            for stop in range(n, 0, -65536):
                sl = slice(max(0, stop - 65536), stop)
                windows[sl] = unpack(sl)
            del triple, last, rows, src
            windows.resize((n, 4), refcheck=False)
            check(windows.min() >= 0 and windows.max() < n and g_cnt.max() <= 4)
        if it in adj_its:
            charge += (int(v[db_root]) - previous_root) // 2
            check(6000000 < charge < 6500000)
            log("adjusted charge", charge)
        previous_root = int(v[db_root])
        final = it == total_it
        dtype = np.int64 if final else np.int32
        low, high = 2**60, -(2**60)
        if it == 0 or it == widen_it or it == freeze_it + 1 or final:
            check(v.min() >= -300000000 and v.max() <= 300000000)
        d_bal = 0
        for first, end in ((0, m), (m, n)):
            tied = first == 0
            batch = 8192
            if not tied and it == freeze_it:
                d_bal = min(0, int(v[db_root]) - previous_root)
            for i in range(first, end, batch):
                j = min(i + batch, end)
                sl = slice(n - m + i, n - m + j) if tied else slice(i - m, j - m)
                if tied and it <= freeze_it:
                    sl = slice(n - m + 2 * i, n - m + 2 * j)
                if it < freeze_it:
                    src = triple[sl]
                    ls = last[sl]
                    fourth = (
                        (src[:, 0] >> 27)
                        | ((src[:, 1] >> 27) << 5)
                        | ((src[:, 2] >> 27) << 10)
                        | last_hi[ls]
                    )
                    u = v.take(src[:, 0] & mask27, mode="clip").astype(np.int32)
                    u += v.take(src[:, 1] & mask27, mode="clip")
                    u += v.take(src[:, 2] & mask27, mode="clip")
                    u += v.take(fourth, mode="clip")
                    reward = last_rew[ls]
                elif it == freeze_it:
                    rows = unpack(sl)
                    vals = v.take(rows, mode="clip")
                    here = np.arange(i, j, dtype=np.int32)
                    if tied:
                        here = here.repeat(2)
                    gmask = (last[sl] >> np.uint16(12)).astype(np.uint8)
                    ref = v[here, None] + d_bal if (not tied and d_bal) else v[here, None]
                    skip = ((gmask[:, None] & bits) == 0) & (vals < ref)
                    skips += int(np.count_nonzero(skip))
                    np.copyto(rows, here[:, None], where=skip)
                    np.copyto(vals, ref, where=skip)
                    if not tied:
                        pack(sl, rows)
                    reward = popcnt[gmask]
                    u = np.einsum("ij->i", vals, dtype=dtype)
                else:
                    rows = windows[sl]
                    u = v.take(rows[:, 0], mode="clip").astype(dtype)
                    u += v.take(rows[:, 1], mode="clip")
                    u += v.take(rows[:, 2], mode="clip")
                    u += v.take(rows[:, 3], mode="clip")
                    reward = g_cnt[sl]
                u += reward.astype(dtype) * (2 * unit)
                if tied and it <= freeze_it:
                    if it == freeze_it:
                        keep = np.arange(0, len(u), 2, dtype=np.int32) + (u[1::2] > u[::2])
                        gkeep = last[sl][keep] >> np.uint16(12)
                        pack(slice(n - m + i, n - m + j), rows[keep], gkeep)
                    u = np.maximum(u[::2], u[1::2])
                if final:
                    diff = u - 4 * v[i:j].astype(np.int64)
                    low = min(low, int(diff.min()))
                    high = max(high, int(diff.max()))
                else:
                    u >>= 2
                    u -= charge
                    if not tied and it <= freeze_it:
                        choice = shorter(sl)
                        alt = v.take(choice, mode="clip")
                        if it == freeze_it:
                            r = np.flatnonzero((alt + d_bal if d_bal else alt) > u)
                            if len(r):
                                source = n - m + choice[r]
                                rows[r] = unpack(source)
                                gsrc = last[sl].copy() >> np.uint16(12)
                                gsrc[r] = last[source] >> np.uint16(12)
                                pack(sl, rows, gsrc)
                        np.maximum(u, alt, out=u)
                    if it < widen_it:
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
    # Targets ~75.5M states (~14.5M balanced, ~90.0M actions) within 2 GiB / 600 s Docker sandbox.
    measured = compute(lower_keys(14500000, 21, 38600000, 8700000))
    LO = measured
    check(LO > PREVIOUS)
    print(json.dumps({"interval": [str(LO), "1"]}))
