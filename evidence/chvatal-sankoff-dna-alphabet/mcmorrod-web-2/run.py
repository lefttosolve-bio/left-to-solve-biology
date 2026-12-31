# SPDX-License-Identifier: Apache-2.0
"""Certified two-sided enclosure for the four-letter Chvatal-Sankoff constant (gamma_4).

Self-contained single-file submission (mcmorrod-web-2) executing two isolated,
sequentially memory-released verification stages within 1 CPU / 2 GiB / 600 s:

  Stage 1 (run_lower_stage, H=8, zero floating-point, zero '/'):
    Adaptive-reading two-arm corner automaton adapted from #1316 (justinehler-2),
    building on #1294 (tanaeem-moosa-3), #1291 (semyonfox-1), and #1045 (mrcoven94-19).
    Uses Compact(div=2), original fast key() with y-arm precomputed canonical terms
    inside options_one() (full 8 nibbles at level 0, top 4 nibbles at level 1),
    lossless 4-bit gain packing inside `last` (14 B/row), 2x finer int32 potential
    grid (unit=20,000,000) before alternative resolution, upper-nibble gmask
    retention inside `g_cnt` for late post-freeze zero-gain re_ignore, and 32K/64K
    plain Gauss-Seidel batches. Certifies exact signed int64 drift.

  Stage 2 (run_upper_stage, H=10, exact integer/rational certificate):
    Q2 two-arm upper cover, sparse alternative projections, compact live-edge slabs,
    and exact integer row-cap contraction with rational log enclosure, adapted from
    #1503 (PythonProgrammer77-1), building on #1469 (mkahugu-6), #1439 (mkahugu-5),
    #1349 (brownjasonlee-1), #1338 (justinehler-3), and #1332 (mcmorrod-web-1).
    Omits the auxiliary buffer_bound() check because Stage 1 already certifies a far
    stronger lower bound (>> 121/200).

All heuristics (pruning, deletion rankings, floating-point proposals, schedules)
affect only candidate construction, never soundness: Stage 1 verifies drift in exact
signed int64 with zero floats; Stage 2 verifies validate_cover(), check_q2_backward_walk(),
and certify_q0() in exact integer/rational arithmetic.
"""

if not __debug__:
    raise SystemExit(1)

import os

for _name in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[_name] = "1"

import gc
import itertools
import json
import resource
import sys
import time
from fractions import Fraction
from operator import index as op_index

import numpy as np

U = np.uint32
L = np.uint64
T0 = time.monotonic_ns()

PREV_TWO_SIDED_LO = Fraction(25036757, 40000000)
PREV_TWO_SIDED_HI = Fraction(67712737547, 100000000000)
CLAIM_LO = Fraction(50076773, 80000000)
CLAIM_HI = Fraction(67499505780697, 100000000000000)


def log(*parts):
    print(
        "ms wall and CPU",
        (time.monotonic_ns() - T0) // 10**6,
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


def run_lower_stage():
    H, K = 8, 2  # arm cap and protected upper positions
    F = 1 << H
    cross = prefix = length = pm = pcm = transform = order = fuse = None
    common = tail = popcnt = first = canonical = combined = None
    index = plans = priority = gap12 = None

    def build():
        """Shared crossing, letter-match, permutation, and truncation tables."""
        nonlocal cross, prefix, length, pm, transform, order, fuse, common, tail, popcnt
        nonlocal first, canonical, combined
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
        nonlocal priority, gap12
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


    def options_one(x, d, y, e, db, parity, want_t2_thresh, max_nibbles=8):
        """First and (only when eligible) second distinct legal omissions on arm (x, d)."""
        idx = index[x] + d
        plan = plans[idx].copy()
        if max_nibbles < 8:
            plan &= U((1 << (4 * max_nibbles)) - 1)
        check(np.all((plan & 15) > 0))
        by_all = combined.take(y, mode="clip")
        b_all = (by_all & U(0xFFFFFF00)) | e
        by0_all = by_all & U(255)
        y_hi_all = y & U(0x10000)
        t1 = np.full(len(x), db.n, np.int32)
        if want_t2_thresh > 0:
            want2 = gap12[idx] < want_t2_thresh
            t2 = np.full(len(x), db.n, np.int32) if np.any(want2) else None
        else:
            want2 = None
            t2 = None
        q = np.arange(len(x), dtype=np.int32)
        while len(q):
            xt, dt = trim(x[q], d[q], plan[q])
            ax = combined.take(xt, mode="clip")
            a = (ax & U(0xFFFFFF00)) | dt
            ax0 = ax & U(255)
            by0 = by0_all[q]
            p = first.ravel().take((ax0 << U(7)) | by0, mode="clip")
            q_perm = first.ravel().take((by0 << U(7)) | ax0, mode="clip")
            v_lo = ((transform.ravel().take(p | y[q], mode="clip").astype(U) | y_hi_all[q]) << U(8)) | e[q]
            w_lo = ((transform.ravel().take(q_perm | xt, mode="clip").astype(U) | (xt & U(0x10000))) << U(8)) | dt
            k_cand = np.minimum((a.astype(L) << L(32)) | v_lo, (b_all[q].astype(L) << L(32)) | w_lo)
            z = db.find(k_cand, parity[q])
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
                t1, t2 = options_one(X1, D1, Y1, E1, db, eq[v1].astype(U), t2_th, 4 if level else 8)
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
                        z1, z2 = options_one(X2, D2, Y2, E2, db, np.ones(len(v2), U), t2_th2, 4 if level else 8)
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
        nonlocal transform, pcm, index, plans, priority, gap12
        keys, m = pair
        n = len(keys)
        log("states", n, m)
        check(0 < m < n < 2**27 and sys.byteorder == "little")
        db = Compact(keys, div=2)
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

        extra_cap = 13500000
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
        transform = pcm = index = plans = priority = gap12 = None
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

        widen_it = 5
        extra_its = (3, 8, 11)
        extra_last = extra_its[-1]
        freeze_it = 13
        re_ignore_it = 18
        total_it = 38
        adj_its = (17, 21, 25, 29, 33, 35, 36, 37)

        g_cnt = None
        rows = None
        src = None
        packed = None
        mask27 = U(0x7FFFFFF)

        for it in range(total_it + 1):
            if it == widen_it:
                for stop in range(n, 0, -65536):
                    sl = slice(max(0, stop - 65536), stop)
                    wide[sl] = v[sl].astype(np.int32) * 4000
                v = wide
                unit = 20000000
                charge = 12519500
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
                gm_all = (last[:n] >> np.uint16(12)).astype(np.uint8)
                g_cnt = (popcnt[gm_all] | (gm_all << np.uint8(4))).copy()
                del gm_all
                for stop in range(n, 0, -65536):
                    sl = slice(max(0, stop - 65536), stop)
                    windows[sl] = unpack(sl)
                del triple, last, rows, src
                windows.resize((n, 4), refcheck=False)
                check(windows.min() >= 0 and windows.max() < n and (g_cnt & np.uint8(15)).max() <= 4)
            if it in adj_its:
                charge += (int(v[db_root]) - previous_root) // 2
                check(12000000 < charge < 13000000)
                log("adjusted charge", charge)
            previous_root = int(v[db_root])
            final = it == total_it
            dtype = np.int64 if final else np.int32
            low, high = 2**60, -(2**60)
            if it >= widen_it or it == 0:
                check(v.min() >= -450000000 and v.max() <= 450000000)
            d_bal = 0
            for first, end in ((0, m), (m, n)):
                tied = first == 0
                batch = 65536 if it > freeze_it else 32768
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
                        if it == re_ignore_it:
                            here = np.arange(i, j, dtype=np.int32)
                            gmask_b = g_cnt[sl] >> np.uint8(4)
                            vals_b = v.take(rows, mode="clip")
                            ref_b = v[here, None]
                            skip2 = ((gmask_b[:, None] & bits) == 0) & (vals_b < ref_b)
                            if np.any(skip2):
                                skips += int(np.count_nonzero(skip2))
                                np.copyto(rows, here[:, None], where=skip2)
                                windows[sl] = rows
                        u = v.take(rows[:, 0], mode="clip").astype(dtype)
                        u += v.take(rows[:, 1], mode="clip")
                        u += v.take(rows[:, 2], mode="clip")
                        u += v.take(rows[:, 3], mode="clip")
                        reward = g_cnt[sl] & np.uint8(7)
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
                        v[i:j] = u
            if it == re_ignore_it:
                log("stage1 re_ignore cumulative skips", skips)
            if final:
                log("stage1 drift", low, high, "over", 4 * unit)
                return Fraction(low, 4 * unit)
            if it % 4 == 3:
                log("iteration", it, v[0])



    build()
    pcm = pm.T.copy()
    pm = None
    index, plans = make_plans()
    return compute(lower_keys(10400000, 21, 27400000, 4650000))


def run_upper_stage():
    H, K = 10, 2
    F = 1 << H
    # Fixed search parameters (none trusted by validate_cover or certify_q0!)
    N_BASE = 638469
    P = [24, 2, 0, 0, 16, 4, 7]
    P_LEN = 6
    GW = 0.0
    TAB_RATIO = Fraction(20, 21)
    GP_STEPS = 4
    LATE_GP_STEPS = 2
    HINT_ITERS = 5
    MID_V_ITERS = 2
    FINAL_V_ITERS = 0
    MISS_K = 2
    MISS_TOL = 1.08
    SP_ROUNDS = 2
    SP_THRS = [0.975, 1.00]
    SP_J = 8
    DFS_J = 8
    POLISH_F32_STEPS = 14
    POLISH_I64_STEPS = 8
    SOR_OMEGA = 0.3
    # 187-bit arm-only deterministic tie rule (Q_S == Q_M): 672/4096 dead words
    Q2_BITS = 0x8878000000058000800110580800000580000001807ddc

    NEW = [19575084, 18755588, 17176774, 16678442, 16644921, 17251897, 16839434, 16672712, 17200365, 16569017, 16691211, 16446132, 15791460, 15838722, 15871243]
    T_NUM = 3324036
    GROW_T_MUL = 1.15
    GROW_M_MUL = 1.08
    T_DEN = 1000000
    D = 10**9
    # Inverted 3-letter weights for growth state selection (steers budget toward hard abb/abc states)
    GROW_BASE = [10168604, 15373359, 15107701, 18593397, 18116484]
    GROW_T = 322848
    GROW_BIASES = [-912, -153, 0, -435]
    # Continuation weights for DFS projection (opposite preference to growth)
    BASE_SEARCH = [18937073, 16731275, 16809111, 16731275, 15922344]
    BIASES = [608, 102, 104, 290]
    DFS_T = 305857
    shapeid = freq = features = cross = prefix = length = pm = None
    t_hi = t_lo = t_sm = HI_BITS = order = fuse = fuse_flat = None
    common = tail = co = popcnt = ROOT_KEY = None
    COMPOSE = ACT = SETS = FIRST = SECOND = NUM = RANK = LEVEL = None

    def encode(chars):
        x = 1
        for c in reversed(chars):
            x = x * 4 + c
        return x


    def shape(chars):
        tags = {}
        return tuple(tags.setdefault(c, len(tags)) for c in chars)


    def study():
        nonlocal shapeid, freq, features
        forms = {}
        freq = []
        shapeid = np.empty(4 ** (K + 1), np.uint8)
        for word in itertools.product(range(4), repeat=K + 1):
            kind = shape(word)
            if kind not in forms:
                forms[kind] = len(forms)
                freq.append(0)
            code = encode(word) % len(shapeid)
            shapeid[code] = forms[kind]
            freq[forms[kind]] += 1
        freq = np.array(freq, dtype=np.int64)
        features = list(forms)
        check(freq.tolist() == [4, 12, 12, 12, 24])


    def build():
        nonlocal cross, prefix, length, pm, t_hi, t_lo, t_sm, HI_BITS, order, fuse, fuse_flat, common, tail, co, popcnt, ROOT_KEY
        d, e = np.indices((F, F), dtype=np.uint16)
        cross = np.zeros_like(d)
        gain = np.zeros_like(d)
        for j in range(H - 1, -1, -1):
            drop = (d >> np.uint16(j)) & np.uint16(1)
            value = drop | gain | ((e >> np.uint16(j)) & np.uint16(1))
            cross |= (value - gain) << np.uint16(j)
            gain = value - drop
        cross |= gain << np.uint16(H)

        perms = list(itertools.permutations(range(4)))
        seq = [p for j in range(5) for p in itertools.permutations(range(4), j)]

        def compact(p):
            return seq.index(tuple(dict.fromkeys(p)))

        fuse = np.array(
            [[perms.index(tuple(dict.fromkeys(a + b + perms[0]))) for b in seq] for a in seq],
            np.uint8,
        )
        fuse256 = np.zeros((256, 256), np.uint8)
        fuse256[: len(fuse), : len(fuse)] = fuse
        fuse_flat = fuse256.ravel()

        push = np.array([[compact((c,) + a) for a in seq] for c in range(4)], np.uint8)
        names = np.array([[p.index(c) for c in range(4)] for p in perms], U)

        HI_BITS = 2 * H + 1 - 10
        hi_bound = 1 << HI_BITS
        t_hi_2d = np.zeros((24, hi_bound), U)
        t_hi_2d[:, 1] = 1
        for j in range(1, H - 5 + 1):
            v = np.arange(4**j, 2 * 4**j, dtype=U)
            for p in range(24):
                t_hi_2d[p, v] = (t_hi_2d[p, v >> 2] << 2) | names[p, v & 3]
        t_sm_2d = t_hi_2d[:, :1024].copy()
        t_hi_2d <<= U(10)
        t_hi = t_hi_2d.ravel()
        t_sm = t_sm_2d.ravel()

        lo_v = np.arange(1024, dtype=U)
        t_lo_2d = np.zeros((24, 1024), U)
        for p in range(24):
            acc = np.zeros(1024, U)
            for j in range(5):
                acc |= names[p, (lo_v >> (2 * j)) & 3] << U(2 * j)
            t_lo_2d[p] = acc
        t_lo = t_lo_2d.ravel()
        del t_hi_2d, t_sm_2d, t_lo_2d

        bound = 2 << (2 * H)
        order = np.zeros(bound, np.uint8)
        length = np.zeros(bound, np.uint8)
        pm = np.zeros((4, bound), np.uint16)
        for j in range(1, H + 1):
            v = np.arange(4**j, 2 * 4**j, dtype=U)
            length[v] = j
            order[v] = push[v & 3, order[v >> 2]]
            for c in range(4):
                pm[c, v] = (pm[c, v >> 2] << np.uint16(1)) | ((v & 3) == c).astype(np.uint16)
        prefix = np.array([sum(2**j for j in s) for s in seq], np.uint8)[order]

        common = np.zeros((H + 2, 2 * F), U)
        tail = np.zeros((H + 2, 2 * F), U)
        for n in range(K, H + 2):
            for i in range(2 * F):
                m = (i & -i).bit_length() - 1 if i else n
                common[n, i] = 4**m
                j = min(n, H)
                while j > K and i & (1 << (j - 1)):
                    j -= 1
                tail[n, i] = j

        popcnt = np.array([i.bit_count() for i in range(F)], dtype=np.uint8)

        co = np.zeros(bound, U)
        for i0 in range(1, bound, 65536):
            i1 = min(i0 + 65536, bound)
            v = np.arange(i0, i1, dtype=U)
            p = fuse[order[v], 0]
            cw = apply_perm(p, v)
            co[i0:i1] = (cw << U(8)) | order[v].astype(U)

        ROOT_KEY = direct(np.array([16], U), np.array([3], U), np.array([16], U), np.array([3], U))[0]


    def apply_perm(p, x):
        p32 = p.astype(U)
        hi = x >> U(10)
        res = t_hi[(p32 << U(HI_BITS)) | hi] | t_lo[(p32 << U(10)) | (x & U(1023))]
        sm = np.flatnonzero(hi == 0)
        if sm.size:
            res[sm] = t_sm[(p32[sm] << U(10)) | x[sm]]
        return res


    def direct(x, d, y, e):
        t = fuse[order[x], order[y]]
        a = (apply_perm(t, x) << U(H)) | d.astype(U)
        b = (apply_perm(t, y) << U(H)) | e.astype(U)
        return (a.astype(L) << L(32)) | b.astype(L)


    def key(x, d, y, e):
        return np.minimum(direct(x, d, y, e), direct(y, e, x, d))


    def fast_key(x, d, y, e, route=False):
        a, b = co[x], co[y]
        xx = ((a >> U(8)) << U(H)) | d
        yy = ((b >> U(8)) << U(H)) | e
        a0 = a & U(255)
        b0 = b & U(255)
        swap = yy < xx
        f1 = fuse_flat[np.where(swap, (b0 << U(8)) | a0, (a0 << U(8)) | b0)]
        y_pick = np.where(swap, x, y)
        e_pick = np.where(swap, d, e)
        tp1 = apply_perm(f1, y_pick)
        lo1 = (tp1 << U(H)) | e_pick
        res = (np.minimum(xx, yy).astype(L) << L(32)) | lo1.astype(L)
        if route:
            act = np.where(swap, f1 + np.uint8(24), f1)
        eq = np.flatnonzero(xx == yy)
        if len(eq):
            ae, be = a0[eq], b0[eq]
            fba = fuse_flat[(be << U(8)) | ae]
            tp2 = apply_perm(fba, x[eq])
            lo2 = (tp2 << U(H)) | d[eq]
            win2 = lo2 < lo1[eq]
            if np.any(win2):
                ew = eq[win2]
                res[ew] = (xx[ew].astype(L) << L(32)) | lo2[win2].astype(L)
                if route:
                    act[ew] = fba[win2] + np.uint8(24)
        return (res, act) if route else res


    def split(k):
        x, y = (k >> L(32)).astype(U), k.astype(U)
        return x >> U(H), x & U(F - 1), y >> U(H), y & U(F - 1)


    def occupied(x, d, a):
        m = common[a, d]
        w = (x & (m - U(1))) | m
        return np.where(m == U(1), np.uint8(0), prefix[w >> U(2)] | (np.uint8(1) << (w & U(3)).astype(np.uint8)))


    def restrict(x, d, a):
        m = U(1) << (U(2) * a)
        return (x & (m - U(1))) | m, d & ((U(1) << a) - U(1))


    def seed():
        chars = np.arange(4**K, 2 * 4**K, dtype=U)
        bits = np.arange(2**K, dtype=U)
        X, D_, Y, E_ = np.broadcast_arrays(*np.ix_(chars, bits, chars, bits))
        k = np.unique(key(X.ravel(), D_.ravel(), Y.ravel(), E_.ravel()))
        x, d, y, e = split(k)
        ok = ((d & e & U(1)) == 0) | ((x & U(3)) == (y & U(3)))
        ok &= (occupied(x, d, K) | occupied(y, e, K)) != 15
        return k[ok].copy()


    def outgoing(states):
        x, d, y, e = split(states)
        a, b = length[x].astype(U), length[y].astype(U)
        for c in range(4):
            i, j = (x << U(2)) | U(c), (y << U(2)) | U(c)
            p = cross[d, pm[c, x]].astype(U)
            q = cross[e, pm[c, y]].astype(U)
            u, v = shapeid[i % (4 ** (K + 1))], shapeid[j % (4 ** (K + 1))]
            for op in range(3):
                if op == 0:
                    live = q < F
                    X, D_, Y, E_ = i, d << U(1), y, q
                    cat = u + np.uint8(15) * ((q & U(1)) == 0)
                elif op == 1:
                    live = p < F
                    X, D_, Y, E_ = x, p, j, e << U(1)
                    cat = v + np.uint8(15) * ((p & U(1)) == 0)
                else:
                    live = (p | q) < F
                    X, D_, Y, E_ = i, U(2) * p + U(1), j, U(2) * q + U(1)
                    cat = (np.uint16(30) + np.uint16(5) * u + v).astype(np.uint8)
                A, B = a + U(op != 1), b + U(op != 0)
                if op != 2:
                    live &= (occupied(X, D_, A) | occupied(Y, E_, B)) != 15
                r = np.flatnonzero(live)
                yield c * 3 + op, r, cat[r], (X[r], D_[r], A[r], Y[r], E_[r], B[r])


    def primary(raw, route):
        x, d, a, y, e, b = raw
        return fast_key(*restrict(x, d, tail[a, d]), *restrict(y, e, tail[b, e]), route=route)


    class Table:
        def __init__(self, keys):
            n = self.n = len(keys)
            self.array = np.r_[keys, L(0)] if keys.base is None else keys.base
            check(
                self.array.shape == (n + 1,)
                and self.array[-1] == 0
                and np.array_equal(self.array[:n], keys)
            )
            size = 2 ** max(1, 2 * n).bit_length()
            self.power = 65 - size.bit_length()
            self.mask = size - 1
            # Each occupied bucket is a list. Bit 24 says there is another
            # entry, so singleton misses never start a secondary probe.
            check(n < 2**24)
            self.slots = np.full(size, n, np.int32)
            self.link = np.full(n, n, np.int32)
            ids = np.arange(n, dtype=np.int32)
            where = self.hash(keys)
            dst = self.slots
            while len(ids):
                dst[where] = ids
                first = dst[where]
                more = first != ids
                nxt = first[more]
                dst[where[more]] = nxt | np.int32(1 << 24)
                ids = ids[more]
                where = nxt
                dst = self.link

        def hash(self, k):
            return ((k * L(0x9E3779B97F4A7C15)) >> L(self.power)).astype(np.int32)

        def find(self, k):
            head = self.slots[self.hash(k)]
            r = head & np.int32(0xffffff)
            miss = self.array[r] != k
            m = np.flatnonzero(miss & (head >= (1 << 24)))
            prev = r[m]
            np.copyto(r, np.int32(self.n), where=miss)
            while len(m):
                h = self.link[prev]
                idx = h & np.int32(0xffffff)
                hit = self.array[idx] == k[m]
                r[m[hit]] = idx[hit]
                more = (~hit) & (h >= (1 << 24))
                m, prev = m[more], idx[more]
            return r

        def initfilter(self):
            n = self.n
            bsize = max(1024, (self.mask + 1) // 4)
            self.bp = 64 - (bsize - 1).bit_length()
            v = np.arange(4096, dtype=U)
            self.bmask = ((U(1) << (v & U(15))) | (U(1) << ((v >> U(4)) & U(15))) | (U(1) << ((v >> U(8)) & U(15)))).astype(np.uint16)
            self.bloom = np.zeros(bsize, dtype=np.uint16)
            for i in range(0, n, 65536):
                chunk = self.array[i : min(i + 65536, n)]
                h = chunk * L(0x8E39912263E2E6C1)
                np.bitwise_or.at(self.bloom, (h >> L(self.bp)).astype(U), self.bmask[(h >> L(20)).astype(U) & U(4095)])

        def filtered_hits(self, k):
            h = k * L(0x8E39912263E2E6C1)
            bm = self.bmask[(h >> L(20)).astype(U) & U(4095)]
            m1 = np.flatnonzero((self.bloom[(h >> L(self.bp)).astype(U)] & bm) == bm)
            if not len(m1):
                return m1, m1
            fm = self.find(k[m1])
            ok = fm != self.n
            return m1[ok], fm[ok]


    def reduce_keys(keys, table, t, action=None):
        z = np.flatnonzero(t == table.n)
        while len(z):
            x, d, y, e = split(keys[z])
            a, b = length[x].astype(U), length[y].astype(U)
            check(np.all((a > K) | (b > K)))
            take = (b <= K) | ((a > K) & (a + U(2) * popcnt[d] >= b + U(2) * popcnt[e]))
            k = fast_key(
                *restrict(x, d, tail[a - take, d]),
                *restrict(y, e, tail[b - (~take), e]),
                route=action is not None,
            )
            if action is not None:
                k, act = k
                action[z] = COMPOSE[action[z], act]
            t[z] = res = table.find(k)
            keep = res == table.n
            z = z[keep]
            if len(z):
                keys[z] = k[keep]
        return t


    FORMS = sorted({shape(t) for t in itertools.product(range(4), repeat=4)})
    FLIP = [FORMS.index(shape(t[2:] + t[:2])) for t in FORMS]
    QUAD = np.array(
        [FORMS.index(shape([(k >> j) & 3 for j in (0, 2, 4, 6)])) for k in range(256)],
        dtype=np.uint8,
    )
    MCODE0 = np.array(
        [[max(i, j) * (max(i, j) + 1) // 2 + min(i, j) for j in range(15)] for i in range(15)],
        np.uint8,
    )


    def rates():
        p = np.zeros(256, np.int64)
        p[:5] = [x * 10 for x in BASE_SEARCH]
        p[15:20] = p[:5] // 2
        p[30:55] = [-(-x * y * 339841 // 10**12) for x in BASE_SEARCH for y in BASE_SEARCH]
        return p


    def split_prob():
        prob = [Fraction(1, 2)] * len(FORMS)
        for z, delta in zip([1, 2, 4, 10], BIASES):
            prob[z] += Fraction(delta, 1000)
            prob[FLIP[z]] -= Fraction(delta, 1000)
        return prob


    def biased_rates(base_vec=None, t_match=None, biases_vec=None, t_mul=1.0, m_mul=1.0):
        if base_vec is None:
            base_vec = BASE_SEARCH
        if t_match is None:
            t_match = DFS_T
        if biases_vec is None:
            biases_vec = BIASES
        price = np.zeros(256, np.int64)
        price[:5] = [x * 10 for x in base_vec]
        price[15:20] = [int(x * 0.5 * t_mul) for x in price[:5]]
        price[30:55] = [int(-(-x * y * t_match // 10**12) * m_mul) for x in base_vec for y in base_vec]
        prob = [Fraction(1, 2)] * len(FORMS)
        for z, delta in zip([1, 2, 4, 10], biases_vec):
            prob[z] += Fraction(delta, 1000)
            prob[FLIP[z]] -= Fraction(delta, 1000)
        for z, pr in enumerate(prob):
            pv = max(Fraction(1, 1000), min(Fraction(999, 1000), pr))
            for j, b in enumerate(base_vec):
                p = pv * Fraction(b, 10**8) * D
                price[60 + 5 * z + j] = int(-(-p.numerator // p.denominator) * t_mul)
        return price


    def grow_rates():
        return biased_rates(GROW_BASE, GROW_T, GROW_BIASES, GROW_T_MUL, GROW_M_MUL)


    def adjust(keys, mark, verify=True):
        check(H == 10 and K == 2 and len(FORMS) == 15)
        for i in range(0, len(mark), 32768):
            sl = slice(i, i + 32768)
            x, d, y, e = split(keys[sl])
            for col in range(12):
                letter, op = divmod(col, 3)
                if op == 2:
                    continue
                a, b, drop = (x, y, e) if op == 0 else (y, x, d)
                z = QUAD[letter + 4 * (a & 3) + 16 * (b & 15)]
                v = mark[sl, col]
                idx = (v >= 15) & (v < 20)
                if verify:
                    hit = cross[drop, pm[letter, b]]
                    kind = shapeid[letter + 4 * (a & 15)]
                    check(np.all((v == 255) | ((hit < F) & (v == kind + 15 * ((hit & 1) == 0)))))
                v[idx] += 45 + 5 * z[idx]
        return mark


    def make_graph(keys, table=None):
        collecting = table is None
        n = len(keys)
        if collecting:
            table = Table(keys)
            esc_k = []
            esc_s = []
            buf_k = np.empty(131072, L)
            buf_s = np.empty(131072, np.int32)
            bpos = 0
        dest = np.full((n, 12), n, np.int32)
        mark = np.full((n, 12), 255, np.uint8)
        if not collecting:
            misses = np.zeros(n, np.uint16)
            dest_u = dest.view(U)
        for i in range(0, n, 65536):
            for col, r, cat, raw in outgoing(keys[i : i + 65536]):
                if collecting:
                    k = primary(raw, False)
                    act = None
                else:
                    k, act = primary(raw, True)
                t = table.find(k)
                miss = np.flatnonzero(t == n)
                if collecting:
                    mk = k[miss]
                    ms = ((i + r[miss]) * 12 + col).astype(np.int32)
                    off = 0
                    nm = len(mk)
                    while off < nm:
                        take = min(131072 - bpos, nm - off)
                        buf_k[bpos : bpos + take] = mk[off : off + take]
                        buf_s[bpos : bpos + take] = ms[off : off + take]
                        bpos += take
                        off += take
                        if bpos == 131072:
                            esc_k.append(buf_k)
                            esc_s.append(buf_s)
                            buf_k = np.empty(131072, L)
                            buf_s = np.empty(131072, np.int32)
                            bpos = 0
                else:
                    misses[i + r[miss]] |= 1 << col
                if act is not None:
                    dest_u[i + r, col] = reduce_keys(k, table, t, act).astype(U) | (act.astype(U) << U(24))
                else:
                    dest[i + r, col] = reduce_keys(k, table, t, None)
                mark[i + r, col] = cat
        if collecting:
            if bpos:
                esc_k.append(buf_k[:bpos].copy())
                esc_s.append(buf_s[:bpos].copy())
            del buf_k, buf_s
            return dest, adjust(keys, mark, verify=False), list(zip(esc_k, esc_s))
        return dest, adjust(keys, mark, verify=True), misses


    def growpower(d, c, root, steps, old, old_v=None):
        n = len(d)
        wt = (grow_rates() / float(D)).astype(np.float32)
        v = np.ones(n + 1, np.float32)
        if old_v is not None:
            v[: len(old_v) - 1] = old_v[:-1]
            v[len(old_v) - 1 : n] = np.float32(np.median(old_v[:-1]))
        v[-1] = np.float32(0.0)
        u = np.zeros(n + 1, np.float32)
        if old is None:
            u[root] = np.float32(1.0)
        else:
            u[: len(old) - 1] = old[:-1]
            steps = (LATE_GP_STEPS if n >= 3500000 else GP_STEPS) if n >= 500000 else 4
        bchunk = 262144
        for _ in range(steps):
            w = np.zeros(n + 1, np.float32)
            z = np.zeros(n + 1, np.float64)
            for i in range(0, n, bchunk):
                i1 = min(i + bchunk, n)
                sl = slice(i, i1)
                ds_g = d[sl]
                cs_g = c[sl]
                both = np.empty(ds_g.shape, dtype=np.float32)
                for j0 in range(0, i1 - i, 65536):
                    j1 = min(j0 + 65536, i1 - i)
                    tmp_w = wt[cs_g[j0:j1]]
                    w[i + j0 : i + j1] = np.einsum("ij,ij->i", tmp_w, v[ds_g[j0:j1]])
                    np.multiply(u[i + j0:i + j1, None], tmp_w, out=both[j0:j1])
                    del tmp_w
                wts = both.ravel()
                z += np.bincount(ds_g.ravel(), weights=wts, minlength=n + 1)
                del wts, both
            z[-1] = 0.0
            umx = max(float(z.sum()), 1e-30)
            vmx = max(float(w.max()), 1e-30)
            u = (z * (1e6 / umx)).astype(np.float32)
            v = (w * np.float32(1e3 / vmx))
            v[-1] = np.float32(0.0)
        return u, v


    def price(x, d, y, e):
        a, b = length[x].astype(U), length[y].astype(U)
        occ = occupied(y, e, b)
        r = np.zeros(len(x), U)
        for j in range(2, H):
            q = np.flatnonzero((a > j) & ((d & U(1 << j)) == 0))
            if not len(q):
                break
            c = (x[q] >> U(2 * j)) & U(3)
            cm = pm[c, x[q]].astype(U) & U((1 << j) - 1)
            cost = (
                P[0] * popcnt[d[q] & U((1 << j) - 1)].astype(U)
                + P[1] * (j + 1)
                + P[2] * popcnt[cm]
                + P[3] * ((occ[q] >> c) & U(1))
                + P[4] * popcnt[cm & ~d[q]]
            )
            cost = cost.astype(np.int32) - P[6] * (a[q].astype(np.int32) - 1 - j)
            r[q] = np.maximum(r[q], cost)
        return r


    tab_f = np.array([float(TAB_RATIO**i) for i in range(1024)], np.float32)


    def penalty_f(k):
        x, d, y, e = split(k)
        p = price(x, d, y, e)
        q = price(y, e, x, d)
        r = np.maximum(p, q) + np.minimum(p, q) // 3
        if P_LEN:
            r = r + np.uint32(P_LEN) * (length[x].astype(U) + length[y].astype(U) - U(4))
        return tab_f[np.minimum(r, U(1023))]


    def enlarge(keys, graph_arrays, uv_box, esc, want):
        d, c = graph_arrays
        graph_arrays.clear()
        u, v = uv_box
        uv_box.clear()
        n_k = len(keys)
        al_k = 0.85 if n_k < 1000000 else (0.70 if n_k < 4000000 else 0.55)
        be_k = 1.35 if n_k < 1000000 else (1.55 if n_k < 4000000 else 1.70)
        u_sc = np.power(np.maximum(u, np.float32(0.0)), np.float32(al_k))
        v_sc = np.power(np.maximum(v, np.float32(0.0)), np.float32(be_k))
        del u, v
        d_flat = d.ravel()
        c_flat = c.ravel()
        total_esc = 0
        if GW == 0.0:
            for rowid, (k, j) in enumerate(esc):
                g = u_sc[j // 12] * v_sc[d_flat[j]]
                esc[rowid] = (k, g)
                total_esc += len(k)
        else:
            wt = np.power((biased_rates() / float(D)).astype(np.float32), np.float32(GW))
            for rowid, (k, j) in enumerate(esc):
                g = (u_sc[j // 12] * wt[c_flat[j]]) * v_sc[d_flat[j]]
                esc[rowid] = (k, g)
                total_esc += len(k)
        del d, c, d_flat, c_flat, u_sc, v_sc

        B = 1 << max(0, (len(keys) // 450000).bit_length())
        bmask = L(B - 1)
        n_passes = 2 if (B >= 4 and total_esc > 95_000_000) else 1
        out = []
        for p_idx in range(n_passes):
            b_lo = (B * p_idx) // n_passes
            b_hi = (B * (p_idx + 1)) // n_passes
            nb = b_hi - b_lo
            capacity = total_esc * 11 // (10 * B) + 16384
            lists = [(np.empty(capacity, L), np.empty(capacity, np.float32)) for _ in range(nb)]
            used = [0] * nb
            last_pass = p_idx == n_passes - 1
            for rowid in range(len(esc)):
                k, g = esc[rowid]
                if last_pass:
                    esc[rowid] = None
                if B == 1:
                    a = used[0]
                    used[0] = a + len(k)
                    lists[0][0][a : used[0]] = k
                    lists[0][1][a : used[0]] = g
                    continue
                part = ((k * L(0x9E3779B97F4A7C15) >> L(40)) & bmask).astype(np.int32)
                if n_passes > 1:
                    sel_p = np.flatnonzero((part >= b_lo) & (part < b_hi))
                    if not len(sel_p):
                        continue
                    k = k[sel_p]
                    g = g[sel_p]
                    part = part[sel_p] - b_lo
                o = np.argsort(part)
                ks = k[o]
                gs = g[o]
                counts = np.bincount(part, minlength=nb)
                off = 0
                for i in range(nb):
                    cnt = int(counts[i])
                    if cnt:
                        a = used[i]
                        used[i] = a + cnt
                        lists[i][0][a : used[i]] = ks[off : off + cnt]
                        lists[i][1][a : used[i]] = gs[off : off + cnt]
                        off += cnt
                del o, ks, gs
            if last_pass:
                esc.clear()
            for i, row in enumerate(lists):
                k, g = (ar[: used[i]] for ar in row)
                lists[i] = None
                if not len(k):
                    continue
                o = k.argsort()
                k = k[o]
                cuts = np.r_[0, np.flatnonzero(k[1:] != k[:-1]) + 1]
                g = np.add.reduceat(g[o].astype(np.float64), cuts).astype(np.float32)
                k = k[cuts]
                del o, cuts
                for j in range(0, len(k), 262144):
                    sl = slice(j, j + 262144)
                    g[sl] *= penalty_f(k[sl])
                t = min(len(k), want * 11 // (10 * B) + 64)
                q = np.argpartition(-g, t - 1)[:t]
                out.append((k[q], g[q]))
            del lists
        k, g = map(np.concatenate, zip(*out))
        del out
        n = min(want, np.count_nonzero(g > 0))
        sel = np.argpartition(-g, n - 1)[:n]
        result = np.empty(len(keys) + n + 1, L)
        result[: len(keys)] = keys
        result[len(keys) : -1] = k[sel]
        result[-1] = 0
        return result[:-1]


    def growth(n):
        keys = seed()
        root = int(np.flatnonzero(keys == ROOT_KEY)[0])
        if n == 9600000:
            targets = [263, 696, 1844, 4886, 12947, 34309, 90918, 240932, 638469, 2000000, 5200000, 9600000]
        elif n == 10000000:
            targets = [263, 696, 1844, 4886, 12947, 34309, 90918, 240932, 638469, 1691942, 4800000, 10000000]
        elif n == 10720000:
            targets = [263, 696, 1844, 4886, 12947, 34309, 90918, 240932, 638469, 1691942, 5000000, 10720000]
        elif n == 12000000:
            targets = [263, 696, 1844, 4886, 12947, 34309, 90918, 240932, 638469, 1691942, 4800000, 12000000]
        elif n == 14900000:
            targets = [263, 696, 1844, 4886, 12947, 34309, 90918, 240932, 638469, 2900000, 7920000, 14900000]
        else:
            targets = [263, 696, 1844, 4886, 12947, 34309, 90918, 240932, 638469, 1691942, 3900000, 6800000]
            targets = [t for t in targets if t < n] + [n]
        prior = None
        prior_v = None
        for tgt in targets:
            if len(keys) >= n:
                break
            d, c, es = make_graph(keys)
            u, v = growpower(d, c, root, 15, prior, prior_v)
            umx, vmx = float(u.max()), float(v.max())
            prior = u if len(keys) > 50000 else None
            prior_v = v if len(keys) > 50000 else None
            want = max(1, tgt - len(keys))
            old_size = len(keys)
            graph_arrays = [d, c]
            uv_box = [u, v]
            del d, c, u, v
            keys = enlarge(keys, graph_arrays, uv_box, es, want)
            check(len(keys) > old_size)
            del es
            log("grown", len(keys), umx, vmx)
        return keys, prior_v


    def probe_pairs_cached(xx_x, dd_d, y, e, yy_k, b0, db, sub=None, out_idx=None, use_bloom=True):
        if sub is not None:
            if not len(sub):
                return None
            y = y[sub]
            e = e[sub]
            yy_k = yy_k[sub]
            b0 = b0[sub]
        ca = co[xx_x]
        xx_k = ((ca >> U(8)) << U(H)) | dd_d
        a0 = ca & U(255)
        swap = yy_k < xx_k
        if np.any(swap):
            f1 = fuse_flat[np.where(swap, (b0 << U(8)) | a0, (a0 << U(8)) | b0)]
            tp1 = apply_perm(f1, np.where(swap, xx_x, y))
            lo1 = (tp1 << U(H)) | np.where(swap, dd_d, e)
            mn = np.minimum(xx_k, yy_k)
        else:
            f1 = fuse_flat[(a0 << U(8)) | b0]
            tp1 = apply_perm(f1, y)
            lo1 = (tp1 << U(H)) | e
            mn = xx_k
        k = (mn.astype(L) << L(32)) | lo1.astype(L)
        eq = np.flatnonzero(xx_k == yy_k)
        if len(eq):
            fba = fuse_flat[(b0[eq] << U(8)) | a0[eq]]
            tp2 = apply_perm(fba, xx_x[eq])
            lo2 = (tp2 << U(H)) | dd_d[eq]
            win2 = lo2 < lo1[eq]
            if np.any(win2):
                ew = eq[win2]
                k[ew] = (xx_k[ew].astype(L) << L(32)) | lo2[win2].astype(L)
        if use_bloom:
            s, z = db.filtered_hits(k)
        else:
            z_all = db.find(k)
            s = np.flatnonzero(z_all != db.n)
            z = z_all[s]
        if not len(s):
            return None
        f1_s = f1[s]
        act_s = np.where(swap[s], f1_s + np.uint8(24), f1_s) if np.any(swap) else f1_s.copy()
        if len(eq):
            eq_s = np.flatnonzero(xx_k[s] == yy_k[s])
            if len(eq_s):
                se = s[eq_s]
                fba_s = fuse_flat[(b0[se] << U(8)) | a0[se]]
                tp2_s = apply_perm(fba_s, xx_x[se])
                lo2_s = (tp2_s << U(H)) | dd_d[se]
                win2_s = lo2_s < lo1[se]
                if np.any(win2_s):
                    act_s[eq_s[win2_s]] = fba_s[win2_s] + np.uint8(24)
        return (out_idx[s] if out_idx is not None else (s if sub is None else sub[s])), z, act_s


    def inline_alternatives(x, d, a, y, e, b, db, offer_fn, do_omits=None):
        r = np.flatnonzero(a > 2)
        if not len(r):
            return
        l1 = tail[a[r] - U(1), d[r]]
        xx1, dd1 = restrict(x[r], d[r], l1)
        hit = probe_pairs(xx1, dd1, y, e, db, r)
        if hit is not None:
            offer_fn(*hit)
        g = np.flatnonzero(l1 > 2)
        if len(g):
            r2 = r[g]
            l2 = tail[l1[g] - U(1), d[r2]]
            xx2, dd2 = restrict(x[r2], d[r2], l2)
            hit = probe_pairs(xx2, dd2, y, e, db, r2)
            if hit is not None:
                offer_fn(*hit)
        if do_omits is not None:
            r = r[do_omits[r]]
            if not len(r):
                return
        for j in range(2, H - 1):
            r = r[a[r] > j + 1]
            if not len(r):
                break
            f = U(1 << j)
            q = r[((d[r] & (U(3) * f)) != U(3) * f) & ((a[r] != j + 2) | ((d[r] & f) == 0))]
            if not len(q):
                continue
            ff = U(1 << (2 * j))
            xx = (x[q] & (ff - U(1))) | ((x[q] >> U(2)) & U(0xFFFFFFFF - int(ff) + 1))
            dd = (d[q] & (U(2) * f - U(1))) | ((d[q] >> U(1)) & U(0xFFFFFFFF - int(f) + 1))
            hit = probe_pairs(xx, dd, y, e, db, q)
            if hit is not None:
                offer_fn(*hit)


    class SlabBuf:
        """Append-only slab buffer (>= 1 MiB slabs) so del frees memory cleanly."""
        def __init__(self, cap=1048576):
            self.cap = cap
            self.slabs = []
            self.b0 = np.empty(cap, np.int32)
            self.b1 = np.empty(cap, U)
            self.pos = 0
            self.total = 0

        def add(self, a0, a1):
            n = len(a0)
            if not n:
                return
            self.total += n
            off = 0
            while off < n:
                take = min(self.cap - self.pos, n - off)
                self.b0[self.pos : self.pos + take] = a0[off : off + take]
                self.b1[self.pos : self.pos + take] = a1[off : off + take]
                self.pos += take
                off += take
                if self.pos == self.cap:
                    self.slabs.append((self.b0, self.b1))
                    self.b0 = np.empty(self.cap, np.int32)
                    self.b1 = np.empty(self.cap, U)
                    self.pos = 0

        def finish(self):
            if self.pos:
                self.slabs.append((self.b0[: self.pos].copy(), self.b1[: self.pos].copy()))
            self.b0 = self.b1 = None
            return self.slabs


    def build_cover():
        """Generate the base graph and refine legal projections using sparse alternatives."""
        keys, v_prior = growth(N_BASE)
        n = len(keys)
        check(n < 2**24)
        check(np.any(keys == ROOT_KEY))
        db = Table(keys)
        db.initfilter()
        dest_i, mark, misses = make_graph(keys, db)
        dest_u = dest_i.view(U)
        for j in range(0, n, 65536):
            sl = slice(j, min(j + 65536, n))
            mk = mark[sl]
            dest_u[sl] |= (((mk >= 60) & (mk < 255)).astype(U) << U(30))
        gc.collect()
        log("initial graph")
        p = biased_rates()
        check(0 <= int(p.min()) and int(p.max()) < 2**31)
        pf = (p / float(D)).astype(np.float32)

        def run_v(v_init, iters):
            v = v_init
            v[-1] = np.float32(0.0)
            for _ in range(iters):
                w = np.zeros_like(v)
                for i0 in range(0, n, 65536):
                    sl = slice(i0, min(i0 + 65536, n))
                    w[sl] = np.einsum("ij,ij->i", np.take(pf, mark[sl]), np.take(v, dest_u[sl] & U(16777215)))
                mx = max(float(w.max()), 1e-30)
                w *= np.float32(1.0 / mx)
                v = w
                v[-1] = np.float32(0.0)
            v[-1] = np.float32(1e30)
            return v

        v0 = np.ones(n + 1, np.float32)
        if v_prior is not None:
            nl = min(len(v_prior) - 1, n)
            v0[:nl] = np.maximum(v_prior[:nl], np.float32(1e-6))
            v0[nl:n] = np.float32(np.median(v_prior[:nl]))
        del v_prior
        hint = run_v(v0, HINT_ITERS)
        del v0
        log("hints")

        K_OPT = MISS_K
        check(K_OPT == 2)
        # Each block keeps a bitmap in miss order, followed by just the live
        # runner-up destinations. A swap leaves the same bitmap valid.
        alternatives = {}
        tot_opts = 0
        rep = 0
        for i in range(0, n, 65536):
            if i % 2097152 == 0:
                log("miss_k", i)
            i1 = min(i + 65536, n)
            k_blk = keys[i:i1]
            ms_blk = misses[i:i1]
            for col in range(12):
                r = np.flatnonzero(ms_blk & (1 << col))
                if not len(r):
                    continue
                nr = len(r)
                c, op = divmod(col, 3)
                xm, dm, ym, em = split(k_blk[r])
                la, lb = length[xm].astype(U), length[ym].astype(U)
                if op != 0:
                    dm = cross[dm, pm[c, xm]].astype(U)
                if op != 1:
                    em = cross[em, pm[c, ym]].astype(U)
                if op != 1:
                    xm, dm, la = U(4) * xm + U(c), dm * U(2) + U(op == 2), la + U(1)
                if op != 0:
                    ym, em, lb = U(4) * ym + U(c), em * U(2) + U(op == 2), lb + U(1)
                la, lb = tail[la, dm], tail[lb, em]
                xm, dm = restrict(xm, dm, la)
                ym, em = restrict(ym, em, lb)
                raw_e = dest_u[i + r, col]
                tie_e = raw_e & U(1 << 30)
                b1 = (raw_e & U(16777215)).copy()
                a1 = ((raw_e >> U(24)) & U(63)).astype(np.uint8)
                c1 = hint[b1].copy()
                b2 = np.full(nr, U(n), U)
                a2 = np.zeros(nr, np.uint8)
                c2 = np.full(nr, np.float32(1e30), np.float32)
                if K_OPT >= 3:
                    b3 = np.full(nr, U(n), U)
                    a3 = np.zeros(nr, np.uint8)
                    c3 = np.full(nr, np.float32(1e30), np.float32)

                def _offer(rr, zz, aa):
                    # Two distinct destinations. Compute both masks before any writes.
                    cz = hint[zz]
                    first = cz < c1[rr]
                    second = (~first) & (zz != b1[rr]) & (cz < c2[rr])
                    ix = np.flatnonzero(first)
                    if len(ix):
                        r1 = rr[ix]
                        b2[r1] = b1[r1]
                        a2[r1] = a1[r1]
                        c2[r1] = c1[r1]
                        b1[r1] = zz[ix]
                        a1[r1] = aa[ix]
                        c1[r1] = cz[ix]
                    ix = np.flatnonzero(second)
                    if len(ix):
                        r2 = rr[ix]
                        b2[r2] = zz[ix]
                        a2[r2] = aa[ix]
                        c2[r2] = cz[ix]

                # reduce_keys already tried deleting the first tail on the
                # higher-scoring side. A hit there is the incumbent. A miss
                # there cannot offer a candidate. Keep both sides on ties.
                sx = la + U(2) * popcnt[dm]
                sy = lb + U(2) * popcnt[em]
                def _arm(x, dd_a, a, y, e, yy_k, b0, fn, keep):
                    rr = np.flatnonzero(a > 2)
                    if not len(rr):
                        return
                    l1 = tail[a[rr] - U(1), dd_a[rr]]
                    pick = np.flatnonzero(keep[rr])
                    if len(pick):
                        t = rr[pick]
                        hp = probe_pairs_cached(*restrict(x[t], dd_a[t], l1[pick]), y, e, yy_k, b0, db, t, use_bloom=True)
                        if hp is not None:
                            fn(*hp)
                    g = np.flatnonzero(l1 > 2)
                    if len(g):
                        r2 = rr[g]
                        l2 = tail[l1[g] - U(1), dd_a[r2]]
                        hp = probe_pairs_cached(*restrict(x[r2], dd_a[r2], l2), y, e, yy_k, b0, db, r2, use_bloom=False)
                        if hp is not None:
                            fn(*hp)
                    for j in range(2, min(DFS_J + 1, H - 1)):
                        rr = rr[a[rr] > j + 1]
                        if not len(rr):
                            break
                        f = U(1 << j)
                        q = rr[((dd_a[rr] & (U(3) * f)) != U(3) * f) & ((a[rr] != j + 2) | ((dd_a[rr] & f) == 0))]
                        if not len(q):
                            continue
                        ff = U(1 << (2 * j))
                        xx = (x[q] & (ff - U(1))) | ((x[q] >> U(2)) & U(0xFFFFFFFF - int(ff) + 1))
                        dd2 = (dd_a[q] & (U(2) * f - U(1))) | ((dd_a[q] >> U(1)) & U(0xFFFFFFFF - int(f) + 1))
                        hp = probe_pairs_cached(xx, dd2, y, e, yy_k, b0, db, q, use_bloom=True)
                        if hp is not None:
                            fn(*hp)

                cx = co[xm]; cy = co[ym]
                xk_c = ((cx >> U(8)) << U(H)) | dm; yk_c = ((cy >> U(8)) << U(H)) | em
                ax0 = cx & U(255); ay0 = cy & U(255)
                _arm(xm, dm, la, ym, em, yk_c, ay0, _offer, (sx <= sy) & (lb > K))
                _arm(ym, em, lb, xm, dm, xk_c, ax0, lambda rr, zz, aa: _offer(rr, zz, COMPOSE[24, aa]), (sy <= sx) & (la > K))
                both = np.flatnonzero((la > 2) & (lb > 2))
                if len(both):
                    yy2, ee2 = restrict(ym[both], em[both], tail[lb[both] - U(1), em[both]])
                    cb2 = co[yy2]
                    hp2 = probe_pairs_cached(
                        *restrict(xm[both], dm[both], tail[la[both] - U(1), dm[both]]),
                        yy2, ee2, ((cb2 >> U(8)) << U(H)) | ee2, cb2 & U(255),
                        db, out_idx=both, use_bloom=True,
                    )
                    if hp2 is not None:
                        _offer(*hp2)
                ch = b1 != (raw_e & U(16777215))
                if np.any(ch):
                    rep += int(ch.sum())
                dest_u[i + r, col] = b1 | (a1.astype(U) << U(24)) | tie_e
                lim = c1 * np.float32(MISS_TOL)
                ok2 = (b2 != U(n)) & (c2 <= lim)
                alt = (b2 | (a2.astype(U) << U(24)) | tie_e)[ok2]
                if len(alt):
                    alternatives[i, col] = (np.packbits(ok2), alt)
                    tot_opts += len(alt)
        log("miss_k done", "replaced", rep, "opts_slots", tot_opts)

        def run_sp1_and_apply(thr):
            nonlocal hint
            thr_f = np.float32(thr)
            proj = np.arange(n, dtype=np.int32)
            pnext = np.zeros(n, dtype=np.uint8)
            for i in range(0, n, 65536):
                i1 = min(i + 65536, n)
                xm, dm, ym, em = split(keys[i:i1])
                la, lb = length[xm].astype(U), length[ym].astype(U)
                cx, cy = co[xm], co[ym]
                xk_c = ((cx >> U(8)) << U(H)) | dm; yk_c = ((cy >> U(8)) << U(H)) | em
                ax0 = cx & U(255); ay0 = cy & U(255)
                bt = proj[i:i1]
                ba = pnext[i:i1]
                bv = hint[i:i1].copy()

                def _off_s(rr, zz, aa):
                    cz = hint[zz]
                    m1 = cz < bv[rr]
                    m1 = np.flatnonzero(m1)
                    if len(m1):
                        r1 = rr[m1]
                        bt[r1] = zz[m1]
                        ba[r1] = aa[m1]
                        bv[r1] = cz[m1]

                def _arm_s(x, dd_a, a, y, e, yy_k, b0, fn):
                    rr = np.flatnonzero(a > 2)
                    if not len(rr):
                        return
                    l1 = tail[a[rr] - U(1), dd_a[rr]]
                    hp = probe_pairs_cached(*restrict(x[rr], dd_a[rr], l1), y, e, yy_k, b0, db, sub=rr, out_idx=rr, use_bloom=True)
                    if hp is not None:
                        fn(*hp)
                    g = np.flatnonzero(l1 > 2)
                    if len(g):
                        r2 = rr[g]
                        l2 = tail[l1[g] - U(1), dd_a[r2]]
                        hp = probe_pairs_cached(*restrict(x[r2], dd_a[r2], l2), y, e, yy_k, b0, db, sub=r2, out_idx=r2, use_bloom=False)
                        if hp is not None:
                            fn(*hp)
                    for j in range(2, min(SP_J + 1, H - 1)):
                        rr = rr[a[rr] > j + 1]
                        if not len(rr):
                            break
                        f = U(1 << j)
                        q = rr[((dd_a[rr] & (U(3) * f)) != U(3) * f) & ((a[rr] != j + 2) | ((dd_a[rr] & f) == 0))]
                        if not len(q):
                            continue
                        ff = U(1 << (2 * j))
                        xx = (x[q] & (ff - U(1))) | ((x[q] >> U(2)) & U(0xFFFFFFFF - int(ff) + 1))
                        dd2 = (dd_a[q] & (U(2) * f - U(1))) | ((dd_a[q] >> U(1)) & U(0xFFFFFFFF - int(f) + 1))
                        hp = probe_pairs_cached(xx, dd2, y, e, yy_k, b0, db, sub=q, out_idx=q, use_bloom=True)
                        if hp is not None:
                            fn(*hp)

                _arm_s(xm, dm, la, ym, em, yk_c, ay0, _off_s)
                _arm_s(ym, em, lb, xm, dm, xk_c, ax0, lambda rr, zz, aa: _off_s(rr, zz, COMPOSE[24, aa]))
                both = np.flatnonzero((la > 2) & (lb > 2))
                if len(both):
                    yy2, ee2 = restrict(ym[both], em[both], tail[lb[both] - U(1), em[both]])
                    cb2 = co[yy2]
                    hp2 = probe_pairs_cached(
                        *restrict(xm[both], dm[both], tail[la[both] - U(1), dm[both]]),
                        yy2, ee2, ((cb2 >> U(8)) << U(H)) | ee2, cb2 & U(255),
                        db, out_idx=both, use_bloom=True,
                    )
                    if hp2 is not None:
                        _off_s(*hp2)
            sp_ch = 0
            for i in range(0, n, 65536):
                i1 = min(i + 65536, n)
                ids = np.arange(i, i1, dtype=np.int32)
                pblock = proj[i:i1]
                sp_ch += int(np.count_nonzero(pblock != ids))
                # A proposed projection depends only on the destination.
                valid = hint[pblock] < hint[i:i1] * thr_f
                np.copyto(pblock, ids, where=~valid)
            prim_rep = 0
            for i in range(0, n, 65536):
                sl = slice(i, min(i + 65536, n))
                ms_blk = misses[sl]
                du_blk = dest_u[sl]
                for col in range(12):
                    pr = np.flatnonzero(((du_blk[:, col] & U(16777215)) < U(n)) & (((ms_blk >> col) & 1) == 0))
                    if not len(pr):
                        continue
                    raw = dest_u[i + pr, col]
                    t = raw & U(16777215)
                    nt = proj[t].astype(U)
                    im = np.flatnonzero(nt != t)
                    if len(im):
                        raw_k = raw[im]
                        act_k = COMPOSE[(raw_k >> U(24)) & U(63), pnext[t[im]]]
                        dest_u[i + pr[im], col] = nt[im] | (act_k.astype(U) << U(24)) | (raw_k & U(1 << 30))
                        prim_rep += len(im)
            del proj, pnext
            miss_sw = 0
            for (i, col), (bits, cand) in alternatives.items():
                ms_blk = misses[i : min(i + 65536, n)]
                rows = np.flatnonzero((ms_blk >> col) & 1)
                rr = i + rows[np.unpackbits(bits, count=len(rows)).view(np.bool_)]
                check(len(rr) == len(cand))
                cur = dest_u[rr, col]
                win = hint[cand & U(16777215)] < hint[cur & U(16777215)]
                if np.any(win):
                    dest_u[rr[win], col] = cand[win]
                    cand[win] = cur[win]
                    miss_sw += int(np.count_nonzero(win))
            return sp_ch, prim_rep, miss_sw

        for rnd in range(1, SP_ROUNDS + 1):
            hint = run_v(hint, MID_V_ITERS)
            thr = SP_THRS[min(rnd - 1, len(SP_THRS) - 1)]
            sp_ch, prim_rep, miss_sw = run_sp1_and_apply(thr)
            log("sp_round", rnd, "thr", thr, "sp_ch", sp_ch, "prim_rep", prim_rep, "miss_sw", miss_sw)

        del db, misses, alternatives, mark
        if FINAL_V_ITERS:
            hint = run_v(hint, FINAL_V_ITERS)
        gc.collect()
        validate_cover(keys, dest_u)
        release_tables()
        return keys, dest_u, hint


    def release_tables():
        nonlocal t_hi, t_lo, t_sm, co, prefix, pm, cross, length, popcnt, tail, common, order
        t_hi = t_lo = t_sm = co = prefix = pm = cross = length = popcnt = tail = common = order = None


    def transport():
        nonlocal COMPOSE, ACT, SETS, FIRST, SECOND, NUM, RANK, LEVEL
        perms = list(itertools.permutations(range(4)))
        maps = [tuple(p.index(i) for i in range(4)) for p in perms]
        COMPOSE = np.empty((48, 48), np.uint8)
        for i, j in itertools.product(range(48), repeat=2):
            p = tuple(maps[j % 24][x] for x in maps[i % 24])
            COMPOSE[i, j] = maps.index(p) + 24 * ((i // 24) ^ (j // 24))
        ACT = np.empty((3, 16, 48, 16), np.uint8)
        SETS = np.zeros_like(ACT, dtype=np.uint16)
        for op, o, g in itertools.product(range(3), range(16), range(48)):
            a, b = o % 4, o // 4
            for h in range(16):
                x = h % 4 if op == 1 else a
                y = h // 4 if op == 0 else b
                p, q = maps[g % 24][x], maps[g % 24][y]
                ACT[op, o, g, h] = p + 4 * q if g < 24 else q + 4 * p
            for mask in range(1, 16):
                SETS[op, o, g, mask] = (
                    sum(1 << int(ACT[op, o, g, (4 if op == 0 else 1) * k]) for k in range(4) if mask & (1 << k))
                    if op != 2
                    else 1 << int(ACT[op, o, g, 0])
                )
        FIRST = np.zeros(65536, np.uint8)
        SECOND = FIRST.copy()
        NUM = FIRST.copy()
        RANK = np.full((65536, 16), 255, np.uint8)
        LEVEL = np.zeros((65536, 16), np.uint8)
        masks = np.arange(65536, dtype=U)
        for h in range(16):
            ok = np.flatnonzero(masks & (1 << h))
            FIRST[ok] |= 1 << (h % 4)
            SECOND[ok] |= 1 << (h // 4)
            LEVEL[ok, NUM[ok]] = h
            RANK[ok, h] = NUM[ok]
            NUM[ok] += 1


    def local_checks():
        for north, west, same in itertools.product((0, 1), repeat=3):
            top = max(north, west, same)
            options = (top == north) + (top == west)
            if not options:
                check(north == west == 0 and same == 1)
        for mx, my, c in itertools.product(range(16), range(16), range(4)):
            if (mx | my) == 15:
                check((mx | my) & (1 << c))
        d, matches = np.indices((F, F), dtype=np.int32)
        scores = [np.zeros_like(d)]
        for j in range(H):
            scores.append(scores[-1] - ((d >> j) & 1))
        child = scores[-1]
        rebuilt = np.zeros_like(d)
        for j in reversed(range(H)):
            cur = np.maximum(np.maximum(scores[j], child), scores[j + 1] + ((matches >> j) & 1))
            bit = cur - child
            check(np.all((bit == 0) | (bit == 1)))
            rebuilt += bit * (1 << j)
            child = cur
        check(np.all((child == 0) | (child == 1)))
        check(np.array_equal(cross, rebuilt + F * child))
        for n in range(K, H + 2):
            for mask in range(1 << n):
                free = 0
                while free < n and ((mask >> free) & 1) == 0:
                    free += 1
                check(common[n, mask] == 4**free)
        for a, b, c, dd in itertools.product(range(4), repeat=4):
            z = int(QUAD[a + 4 * b + 16 * c + 64 * dd])
            check(FORMS[z] == shape((a, b, c, dd)))
            for perm in itertools.permutations(range(4)):
                check(QUAD[perm[a] + 4 * perm[b] + 16 * perm[c] + 64 * perm[dd]] == z)
        check(np.all(fuse < 24))
        log("checked local rules")


    def build_q2_tables():
        shapes = sorted({shape(w) for w in itertools.product(range(4), repeat=6)})
        check(len(shapes) == 187)
        s_idx = {s: i for i, s in enumerate(shapes)}
        flip6 = np.array([s_idx[shape(s[3:] + s[:3])] for s in shapes], np.int32)
        q2 = np.array([(Q2_BITS >> i) & 1 for i in range(187)], np.uint8)
        q2o = (1 - q2[flip6]).astype(np.uint8)
        dead_s6 = (q2 == 0) & (q2o == 0)
        shape6_4096 = np.empty(4096, np.uint8)
        for code in range(4096):
            shape6_4096[code] = s_idx[shape(tuple((code >> (2 * j)) & 3 for j in range(6)))]
        # Equivariant 2-arm tie code per (s6, same_arm) in {0=non-tie, 15=read uA1, 30=read uA0, 255=dead}:
        tie_off_0 = np.where(dead_s6, 255, np.where(q2 & q2o, 0, np.where(q2o, 15, 30))).astype(np.uint8)
        tie_off_1 = np.where(dead_s6, 255, np.where(q2 & q2o, 0, np.where(q2o, 30, 15))).astype(np.uint8)
        allow = np.zeros(1024, np.uint8)
        for bit in range(4):
            allow |= (~dead_s6[shape6_4096[1024 * bit : 1024 * (bit + 1)]]).astype(np.uint8) << bit
        return s_idx, flip6, shape6_4096, q2, q2o, dead_s6, tie_off_0, tie_off_1, allow


    def check_q2_backward_walk(s_idx, flip6, shape6_4096, q2, q2o, dead_s6, tie_off_0, tie_off_1, allow):
        """Exhaustively verify 2-context deterministic tie rule Q2 (Q_S == Q_M) on all 4,096 words + 60 DP tables."""
        for i in range(187):
            j = int(flip6[i])
            check(int(q2[i]) in (0, 1) and int(q2o[i]) in (0, 1))
            check(int(q2[i]) + int(q2o[j]) == 1 and int(q2o[i]) + int(q2[j]) == 1)
            check(not (bool(dead_s6[i]) and bool(dead_s6[j])))
            check((int(tie_off_0[i]) == 255) == (int(tie_off_1[i]) == 255) == bool(dead_s6[i]))
        for word in range(4096):
            s0 = int(shape6_4096[word])
            s1 = int(flip6[s0])
            check(bool((int(allow[word & 1023]) >> (word >> 10)) & 1) == (not bool(dead_s6[s0])))
            check(bool((int(allow[word & 1023]) >> (word >> 10)) & 1) == (q2[s0] == 1 or q2[s1] == 0))
            # Verify tie_off_0/1 match (p0, p1) = (q2[s0], q2o[s0]) / (q2o[s0], q2[s0])
            p0, p1 = int(q2[s0]), int(q2o[s0])
            check(int(tie_off_0[s0]) == (255 if (p0 == 0 and p1 == 0) else (0 if (p0 == 1 and p1 == 1) else (15 if p1 == 1 else 30))))
            check(int(tie_off_1[s0]) == (255 if (p0 == 0 and p1 == 0) else (0 if (p0 == 1 and p1 == 1) else (30 if p1 == 1 else 15))))
        for g in range(48):
            sw = g // 24
            for op in (0, 1):
                check((op ^ sw) == (1 if ((g >= 24) if op == 0 else (g < 24)) else 0))
        state = 0x5EED1234
        for trial in range(60):
            xs, ys = [0, 0], [0, 0]
            for _ in range(6 if trial < 45 else 7):
                state = (1103515245 * state + 12345) & 0x7FFFFFFF
                xs.append((state >> 16) & 3)
                state = (1103515245 * state + 12345) & 0x7FFFFFFF
                ys.append((state >> 16) & 3)
            nx, ny = len(xs), len(ys)
            dp = [[0] * (ny + 1) for _ in range(nx + 1)]
            for i in range(nx):
                for j in range(ny):
                    dp[i + 1][j + 1] = dp[i][j] + 1 if xs[i] == ys[j] else max(dp[i][j + 1], dp[i + 1][j])
            memo = {}

            def reach(i, j, tau):
                if i == 2 and j == 2:
                    return 1
                k = (i, j, tau)
                if k in memo:
                    return memo[k]
                can0 = i > 2 and dp[i - 1][j] == dp[i][j]
                can1 = j > 2 and dp[i][j - 1] == dp[i][j]
                if can0 and can1:
                    a0 = (xs[i - 1], xs[i - 2], xs[i - 3] if i >= 3 else 0)
                    b0 = (ys[j - 1], ys[j - 2], ys[j - 3] if j >= 3 else 0)
                    s0 = s_idx[shape(a0 + b0)]
                    take0 = int(q2[s0]) == 1 if tau == 0 else int(q2o[s0]) == 1
                    res = reach(i - 1, j, 0) if take0 else reach(i, j - 1, 1)
                elif can0:
                    res = reach(i - 1, j, 0)
                elif can1:
                    res = reach(i, j - 1, 1)
                else:
                    check(xs[i - 1] == ys[j - 1] and dp[i - 1][j - 1] == dp[i][j] - 1)
                    res = reach(i - 1, j - 1, tau)
                memo[k] = res
                return res

            for tau in (0, 1):
                check(reach(nx, ny, tau) == 1)
        log("checked Q2 (Q_S==Q_M) backward walk, dead words", int(dead_s6[shape6_4096].sum()))


    def validate_cover(pair, d):
        n = len(pair)
        perms = list(itertools.permutations(range(4)))
        inv = np.array([perms.index(tuple(p.index(i) for i in range(4))) for p in perms], np.uint8)
        check(np.count_nonzero(pair == ROOT_KEY) == 1)
        check(all(COMPOSE[g, inv[g]] == 0 for g in range(24)))

        def arm(x, drops, size, y, debt):
            b = length[y].astype(U)
            check(np.all((b >= 2) & (b <= size)))
            check(np.all((y >> (2 * b)) == 1) and not np.any(debt >> b))
            xx, dd = restrict(x, drops, b)
            q = np.flatnonzero((xx != y) | (dd != debt))
            if not len(q):
                return 0
            x, drops, y, debt = x[q], drops[q], y[q], debt[q]
            check(not np.any((x ^ y) & 15))
            need = np.zeros_like(x)
            have = np.zeros_like(x)
            for _ in range(H + 1):
                need += drops & 1
                take = (x > 1) & (y > 1) & (((x ^ y) & 3) == 0)
                have += take & (debt & 1)
                check(not np.any(take & (need > have)))
                x >>= 2
                drops >>= 1
                y >>= 2 * take.astype(U)
                debt >>= take.astype(U)
            check(np.all(y == 1))
            return len(q)

        seen = changed = 0
        for start in range(0, n, 65536):
            src = pair[start : start + 65536]
            edges = d[start : start + 65536]
            check(not np.any((edges & U(16777215)) > n))
            for col, r, mark, raw in outgoing(src):
                z = edges[r, col]
                ix = z & U(16777215)
                check(np.all(ix < n))
                check(ix.size == np.count_nonzero((edges[:, col] & U(16777215)) < n))
                check(np.array_equal(z >> U(30), ((mark >= 15) & (mark < 20)).astype(U)))
                g = (z >> U(24)) & U(63)
                check(np.all(g < 48))
                u, f, v, h = split(pair[ix])
                swap = g >= 24
                p = inv[g % 24]
                a = apply_perm(p, np.where(swap, v, u))
                b = apply_perm(p, np.where(swap, u, v))
                changed += arm(*raw[:3], a, np.where(swap, h, f))
                changed += arm(*raw[3:], b, np.where(swap, f, h))
                seen += len(r)
        log("projection check edges, non-prefix arms", seen, changed)


    def expand_q0_compact(pair, d, base_v, shape6_4096, tie_off_0, tie_off_1, allow):
        """Transport (x2, y2) with Q2 dead-word pruning and build column-compressed live-edge slabs."""
        n = len(d)
        root = int(np.flatnonzero(pair == ROOT_KEY)[0])
        mask = np.zeros(n + 1, np.uint16)
        mask[root] = 1
        idx = np.array([root], np.int32)
        rec = np.zeros(n + 1, np.uint8)
        x = ((pair >> L(32 + H)) & L(15)).astype(np.uint8)
        y = ((pair >> L(H)) & L(15)).astype(np.uint8)
        old = (x >> 2) + (y & 12)
        log("starting transport", n)
        while len(idx):
            for i in range(0, len(idx), 65536):
                src = idx[i : i + 65536]
                row = mask[src]
                first, second = FIRST[row], SECOND[row]
                rec[src] = first + 16 * second
                o = old[src]
                for op, k in enumerate((second, first, first)):
                    z = d[src, op::3]
                    keep = k[:, None]
                    if op != 2:
                        ll, rr = (x, y) if op == 0 else (y, x)
                        basecode = 4 * ll[src].astype(np.uint16) + 64 * rr[src].astype(np.uint16)
                        legal = allow[basecode[:, None] + np.arange(4, dtype=np.uint16)]
                        keep = keep & np.where(z >> U(30), legal, np.uint8(15))
                    a = SETS[op, o[:, None], (z >> U(24)) & U(63), keep]
                    np.bitwise_or.at(mask, z & U(16777215), a)
            mask[n] = 0
            idx = np.flatnonzero((FIRST[mask] + 16 * SECOND[mask]) != rec).astype(np.int32)
        del rec
        cnt = NUM[mask]
        begin = np.empty(n + 1, np.int32)
        begin[0] = 0
        np.cumsum(cnt[:-1], dtype=np.int32, out=begin[1:])
        m = int(begin[-1])
        check(0 < m < 2**25 and n == d.shape[0])
        log("reachable", m)
        live = np.flatnonzero(cnt).astype(np.int32)

        init_v = np.zeros(m + 1, np.float32)
        if base_v is not None:
            off = 0
            for i0 in range(0, len(live), 65536):
                lv = live[i0 : i0 + 65536]
                rp = lv.repeat(cnt[lv])
                nr = len(rp)
                init_v[off : off + nr] = base_v[rp]
                off += nr
            check(off == m)
        del base_v

        bsz = 65536
        slabs = []
        n_live = len(live)
        cur_mask = np.empty(bsz, np.uint16)
        cur_cols = [[] for _ in range(12)]
        cur_pos = 0
        total_live_edges = 0
        for l0 in range(0, n_live, 16384):
            l1 = min(l0 + 16384, n_live)
            lv = live[l0:l1]
            pos = np.repeat(lv, cnt[lv])
            s0 = int(begin[lv[0]])
            s1 = int(begin[lv[-1] + 1])
            nr = len(pos)
            check(s1 - s0 == nr)
            h = LEVEL[mask[pos], np.arange(s0, s1, dtype=np.int32) - begin[pos]]
            a = 4 * x[pos] + 64 * (h & 3)
            b = 4 * y[pos] + 16 * (h & 12)
            o = old[pos]
            lm = np.zeros(nr, np.uint16)
            col_vals = [None] * 12
            for col in range(12):
                letter, op = divmod(col, 3)
                raw = d[pos, col]
                k = raw & U(16777215)
                nz = np.flatnonzero(k < n)
                if not len(nz):
                    col_vals[col] = np.empty(0, U)
                    continue
                kn = k[nz]
                rn = raw[nz]
                g = (rn >> U(24)) & U(63)
                if op == 2:
                    sw = (g >= 24).astype(np.uint8)
                    code = MCODE0[QUAD[a[nz] + letter], QUAD[b[nz] + letter]]
                    nz_keep = nz
                    lm[nz_keep] |= np.uint16(1 << col) | (sw.astype(np.uint16) << np.uint16(12 + letter))
                else:
                    first, other = (b[nz], a[nz]) if op else (a[nz], b[nz])
                    t = letter + (first & 60) + 16 * other.astype(np.uint16)
                    s6 = shape6_4096[t]
                    same_arm = (g >= 24) if op == 0 else (g < 24)
                    toff = np.where(same_arm, tie_off_1[s6], tie_off_0[s6])
                    is_tie = (rn >> U(30)) != 0
                    toff = np.where(is_tie, toff, np.uint8(0))
                    live_q = toff != 255
                    if not np.any(live_q):
                        col_vals[col] = np.empty(0, U)
                        continue
                    if not np.all(live_q):
                        nz_keep = nz[live_q]
                        kn = kn[live_q]
                        g = g[live_q]
                        first = first[live_q]
                        toff = toff[live_q]
                    else:
                        nz_keep = nz
                    code = QUAD[first + letter] + toff
                    lm[nz_keep] |= np.uint16(1 << col)
                z = ACT[op, o[nz_keep], g, h[nz_keep]]
                rk = RANK[mask[kn], z]
                check(np.all(rk != 255))
                dst = (begin[kn] + rk.astype(np.int32)).astype(U)
                shift = U(25) if op == 2 else U(26)
                col_vals[col] = dst | (code.astype(U) << shift)
                total_live_edges += len(nz_keep)
            # Append to fixed bsz=65536 slabs
            off = 0
            while off < nr:
                take = min(bsz - cur_pos, nr - off)
                sub_lm = lm[off : off + take]
                cur_mask[cur_pos : cur_pos + take] = sub_lm
                if off == 0 and take == nr:
                    for col in range(12):
                        if len(col_vals[col]):
                            cur_cols[col].append(col_vals[col])
                else:
                    # Split each col_vals at cumulative popcount boundary
                    for col in range(12):
                        bit_cnt = int(np.count_nonzero((sub_lm >> np.uint16(col)) & np.uint16(1)))
                        if bit_cnt:
                            cur_cols[col].append(col_vals[col][:bit_cnt].copy())
                            col_vals[col] = col_vals[col][bit_cnt:]
                cur_pos += take
                off += take
                if cur_pos == bsz:
                    slabs.append((cur_mask.copy(), [np.concatenate(c) if c else np.empty(0, U) for c in cur_cols]))
                    cur_cols = [[] for _ in range(12)]
                    cur_pos = 0
            del pos, h, a, b, o, lm, col_vals
        if cur_pos:
            slabs.append((cur_mask[:cur_pos].copy(), [np.concatenate(c) if c else np.empty(0, U) for c in cur_cols]))
        del cur_mask, cur_cols, mask, begin, x, y, old, live, cnt, d, pair
        gc.collect()
        log("expanded_compact", m, "live_edges", total_live_edges, "slabs", len(slabs))
        return slabs, m, init_v


    def final_rates_q0():
        pSingle = np.zeros(256, np.int64)
        pMatch = np.zeros(256, np.int64)
        b15 = [10 * x for x in NEW]
        pSingle[:15] = b15
        pSingle[15:30] = b15
        pSingle[30:45] = b15
        for i in range(15):
            for j in range(i + 1):
                c = MCODE0[i, j]
                val = -(-NEW[i] * NEW[j] * T_NUM // (10**7 * T_DEN))
                pMatch[c] = val
                pMatch[120 + c] = val
        return pSingle, pMatch


    def polish_q0(slabs, m, pSingle, pMatch, init_v):
        """Fast 2-array (uA0, uA1) Gauss-Seidel/SOR proposal on compact live-edge slabs. Zero ties buffer!"""
        cap = 2**31 - 1
        uA = np.empty((m + 1, 2), np.int32)
        fA = uA.view(np.float32)
        mx = max(float(init_v[:-1].max()), 1e-30)
        sc = np.float32(0.5 / mx)
        for i0 in range(0, m, 262144):
            i1 = min(i0 + 262144, m)
            v = np.clip(init_v[i0:i1] * sc, np.float32(1e-6), np.float32(0.5))
            fA[i0:i1, 0] = v
            fA[i0:i1, 1] = v
        del init_v
        fA[m, :] = np.float32(0.0)
        fA64 = fA.view(np.uint64).ravel()

        fpS = (pSingle / float(D)).astype(np.float32)
        fpM = (pMatch / float(D)).astype(np.float32)
        lam = 1.0
        bsz = 65536
        t0_b = np.empty(bsz, np.float32)
        t1_b = np.empty(bsz, np.float32)

        check(all(len(lm) <= 65536 for lm, _ in slabs))
        row_ids = [[np.flatnonzero(lm & np.uint16(1 << col)).astype(np.uint16)
                    for col in range(12)] for lm, _ in slabs]
        sor_w = np.float32(SOR_OMEGA)
        for step in range(1, POLISH_F32_STEPS + 1):
            sum_tot = 0.0
            sum_uv = 0.0
            mx_new = 0.0
            inv_lam = np.float32(1.0 / lam)
            do_sor = (SOR_OMEGA > 0.0) and (step >= 3) and (step <= POLISH_F32_STEPS - 2)
            off = 0
            for (lm, cols), live in zip(slabs, row_ids):
                B = len(lm)
                sl = slice(off, off + B)
                t0 = t0_b[:B]
                t1 = t1_b[:B]
                t0.fill(0.0)
                t1.fill(0.0)
                for col in range(12):
                    vals = cols[col]
                    if not len(vals):
                        continue
                    rows = live[col].astype(np.intp)
                    letter, op = divmod(col, 3)
                    if op == 2:
                        ck = vals >> U(25)
                        pair = np.take(fA64, vals & U(33554431)).view(np.float32).reshape(-1, 2)
                        a0 = pair[:, 0]
                        a1 = pair[:, 1]
                        pw = np.take(fpM, ck)
                        sw = ((lm[rows] >> np.uint16(12 + letter)) & np.uint16(1)) != 0
                        df = (a1 - a0) * sw
                        t0[rows] += pw * (a0 + df)
                        t1[rows] += pw * (a1 - df)
                    else:
                        ck = vals >> U(26)
                        pair = np.take(fA64, vals & U(67108863)).view(np.float32).reshape(-1, 2)
                        a0 = pair[:, 0]
                        a1 = pair[:, 1]
                        pw = np.take(fpS, ck)
                        wt_u = a0 * ((ck < 15) | (ck >= 30)) + a1 * (ck < 30)
                        if op == 0:
                            t0[rows] += pw * wt_u
                        else:
                            t1[rows] += pw * wt_u
                sum_tot += float(t0.sum(dtype=np.float64)) + float(t1.sum(dtype=np.float64))
                sum_uv += float(fA[sl].sum(dtype=np.float64))
                n0 = np.maximum(t0 * inv_lam, np.float32(1e-12))
                n1 = np.maximum(t1 * inv_lam, np.float32(1e-12))
                if do_sor:
                    p0 = n0 + sor_w * (n0 - fA[sl, 0])
                    p1 = n1 + sor_w * (n1 - fA[sl, 1])
                    n0 = np.where(p0 >= np.float32(1e-12), p0, n0)
                    n1 = np.where(p1 >= np.float32(1e-12), p1, n1)
                mx_b = float((n0 + n1).max())
                if mx_b > mx_new:
                    mx_new = mx_b
                fA[sl, 0] = n0
                fA[sl, 1] = n1
                off += B
            if sum_uv > 0.0:
                ray = sum_tot / sum_uv
                lam = ray if step <= 2 else 0.5 * (lam + ray)
            if mx_new > 10.0 or (0.0 < mx_new < 0.1):
                fA[:m, :] *= np.float32(1.0 / mx_new)
            if step % 2 == 0 or step == POLISH_F32_STEPS:
                log("f32_polish", step, "lam", f"{lam:.9f}", "mx", f"{mx_new:.4f}")

        # Convert fA -> int32 uA in-place (zero extra RAM!)
        mx_f = 0.0
        for i0 in range(0, m, 262144):
            i1 = min(i0 + 262144, m)
            s = float(fA[i0:i1].sum(axis=1).max())
            if s > mx_f:
                mx_f = s
        scale_i = 1_900_000_000.0 / max(mx_f, 1e-30)
        for i0 in range(0, m, 262144):
            i1 = min(i0 + 262144, m)
            a0 = np.clip(np.rint(fA[i0:i1, 0].astype(np.float64) * scale_i), 1, cap).astype(np.int64)
            a1 = np.clip(np.rint(fA[i0:i1, 1].astype(np.float64) * scale_i), 1, cap).astype(np.int64)
            ns = a0 + a1
            over = ns > cap
            if over.any():
                sc2 = cap - 2
                a0 = np.where(over, np.maximum(1, (a0 * sc2) // ns), a0)
                a1 = np.where(over, np.maximum(1, (a1 * sc2) // ns), a1)
            uA[i0:i1, 0] = a0.astype(np.int32)
            uA[i0:i1, 1] = a1.astype(np.int32)
        uA[m, :] = 0
        del fA, fA64, t0_b, t1_b

        uA64 = uA.view(np.uint64).ravel()
        t0_i = np.empty(bsz, np.int64)
        t1_i = np.empty(bsz, np.int64)
        den = max(D // 2, int(lam * D))
        for step in range(1, POLISH_I64_STEPS + 1):
            mx_new = 0
            mx_ratio = 0.0
            sum_tot = 0.0
            sum_uv = 0.0
            off = 0
            for (lm, cols), live in zip(slabs, row_ids):
                B = len(lm)
                sl = slice(off, off + B)
                t0 = t0_i[:B]
                t1 = t1_i[:B]
                t0.fill(0)
                t1.fill(0)
                for col in range(12):
                    vals = cols[col]
                    if not len(vals):
                        continue
                    rows = live[col].astype(np.intp)
                    letter, op = divmod(col, 3)
                    if op == 2:
                        ck = vals >> U(25)
                        raw = np.take(uA64, vals & U(33554431))
                        a0 = (raw & np.uint64(0xFFFFFFFF)).astype(np.int64)
                        a1 = (raw >> np.uint64(32)).astype(np.int64)
                        pw = np.take(pMatch, ck)
                        sw = ((lm[rows] >> np.uint16(12 + letter)) & np.uint16(1)) != 0
                        df = (a1 - a0) * sw
                        t0[rows] += pw * (a0 + df)
                        t1[rows] += pw * (a1 - df)
                    else:
                        ck = vals >> U(26)
                        raw = np.take(uA64, vals & U(67108863))
                        a0 = (raw & np.uint64(0xFFFFFFFF)).astype(np.int64)
                        a1 = (raw >> np.uint64(32)).astype(np.int64)
                        pw = np.take(pSingle, ck)
                        wt_u = a0 * ((ck < 15) | (ck >= 30)) + a1 * (ck < 30)
                        if op == 0:
                            t0[rows] += pw * wt_u
                        else:
                            t1[rows] += pw * wt_u
                cur_a0 = uA[sl, 0].astype(np.float64)
                cur_a1 = uA[sl, 1].astype(np.float64)
                rb = max(float((t0 / cur_a0).max()), float((t1 / cur_a1).max())) / float(D)
                if rb > mx_ratio:
                    mx_ratio = rb
                sum_tot += float(t0.sum(dtype=np.float64)) + float(t1.sum(dtype=np.float64))
                sum_uv += float(cur_a0.sum()) + float(cur_a1.sum())
                n0 = np.clip((t0 + den - 1) // den, 1, cap)
                n1 = np.clip((t1 + den - 1) // den, 1, cap)
                ns = n0 + n1
                over = ns > cap
                if over.any():
                    sc2 = cap - 2
                    n0 = np.where(over, np.maximum(1, (n0 * sc2) // ns), n0)
                    n1 = np.where(over, np.maximum(1, (n1 * sc2) // ns), n1)
                    ns = n0 + n1
                mb = int(ns.max())
                if mb > mx_new:
                    mx_new = mb
                uA64[sl] = n0.astype(np.uint64) | (n1.astype(np.uint64) << np.uint64(32))
                off += B
            if sum_uv > 0.0:
                den = max(D // 2, (den + int(sum_tot / sum_uv)) // 2)
            log("i64_polish", step, "den", den, "mx_ratio", f"{mx_ratio:.9f}", "mx", mx_new)
        del uA64, t0_i, t1_i
        return np.ascontiguousarray(uA[:, 0]), np.ascontiguousarray(uA[:, 1])


    def _log_piece(x):
        z = (x - 1) / (x + 1)
        z2 = z * z
        term = 2 * z
        lower = Fraction(0)
        for j in range(24):
            lower += term / (2 * j + 1)
            term *= z2
        return lower, lower + term / (49 * (1 - z2))


    def _log_bounds(x):
        if x < 1:
            raise ValueError("log argument below one")
        k = 0
        while x > 2:
            x /= 2
            k += 1
        lo, hi = _log_piece(x)
        l2, u2 = _log_piece(Fraction(2))
        return lo + k * l2, hi + k * u2


    def upper_scalar(R, base_vec, tilt):
        R = Fraction(R)
        if R <= 0:
            raise ValueError("positive row bound required")
        h = Fraction(D, R)
        A = tilt / h
        c = [h * Fraction(op_index(x), 10**8) for x in base_vec]
        if len(c) != 15 or min(c) <= 0 or 4 * max(c) > 1 or A <= 1:
            raise ValueError("invalid price vector or tilt")
        la, _ = _log_bounds(A)
        up = sum(f * _log_bounds(1 / (4 * x))[1] for f, x in zip(map(int, np.bincount(QUAD)), c))
        grid = 10**14
        answer = Fraction((grid * up) // (128 * la) + 1, grid)
        if 128 * answer * la <= up:
            raise ArithmeticError("strict comparison failed")
        return answer


    def certify_q0(slabs, m, uA0, uA1, hi):
        """Exact zero-float integer/rational certificate for Q_S = Q_M = Q2 (two-array arm-sum induction)."""
        check(sum(len(lm) for lm, _ in slabs) == m)
        check(uA0.dtype == np.int32 and uA1.dtype == np.int32)
        check(uA0.shape == (m + 1,) and uA1.shape == (m + 1,))
        check(uA0[m] == 0 and uA1[m] == 0)
        check(int(uA0[:m].min()) >= 1 and int(uA1[:m].min()) >= 1)
        cap = 2**31 - 1
        for i0 in range(0, m, 262144):
            i1 = min(i0 + 262144, m)
            check(int((uA0[i0:i1].astype(np.int64) + uA1[i0:i1].astype(np.int64)).max()) <= cap)

        pSingle, pMatch = final_rates_q0()
        b = [Fraction(i, 10**8) for i in NEW]
        tilt = Fraction(T_NUM, T_DEN)
        check(list(map(int, pSingle[:45])) == [-(-x.numerator * D // x.denominator) for x in b * 3])
        exactMatch = [Fraction(0)] * 256
        for i in range(15):
            for j in range(15):
                mc = int(MCODE0[i, j])
                exactMatch[mc] = tilt * b[i] * b[j]
                exactMatch[120 + mc] = tilt * b[i] * b[j]
        check(list(map(int, pMatch)) == [-(-x.numerator * D // x.denominator) for x in exactMatch])

        pmax = int(max(pSingle.max(), pMatch.max()))
        check(8 * pmax * cap < 2**63 and cap * 10**9 < 2**63)

        def row_cap(tot, potential):
            q = int((tot // potential).max())
            keep = (tot // potential) == q
            v = potential[keep]
            rem = tot[keep] - q * v
            scale = 10**9
            return q + Fraction(1 + int((rem * scale // v).max()), scale)

        r0 = r1 = Fraction(0)
        bsz = 65536
        tot0_b = np.empty(bsz, np.int64)
        tot1_b = np.empty(bsz, np.int64)
        off = 0
        for lm, cols in slabs:
            B = len(lm)
            sl = slice(off, off + B)
            tot0 = tot0_b[:B]
            tot1 = tot1_b[:B]
            tot0.fill(0)
            tot1.fill(0)
            for col in range(12):
                vals = cols[col]
                rows = np.flatnonzero((lm >> np.uint16(col)) & np.uint16(1))
                check(len(rows) == len(vals))
                if not len(vals):
                    continue
                letter, op = divmod(col, 3)
                if op == 2:
                    check(np.all(((lm >> np.uint16(12 + letter)) & np.uint16(1)) <= ((lm >> np.uint16(col)) & np.uint16(1))))
                    ck = vals >> U(25)
                    dk = vals & U(33554431)
                    check(0 <= int(dk.min()) and int(dk.max()) < m)
                    check(np.all(ck < 120))
                    a0 = np.take(uA0, dk).astype(np.int64)
                    a1 = np.take(uA1, dk).astype(np.int64)
                    pw = np.take(pMatch, ck)
                    sw = ((lm[rows] >> np.uint16(12 + letter)) & np.uint16(1)) != 0
                    tot0[rows] += pw * np.where(sw, a1, a0)
                    tot1[rows] += pw * np.where(sw, a0, a1)
                else:
                    ck = vals >> U(26)
                    dk = vals & U(67108863)
                    check(0 <= int(dk.min()) and int(dk.max()) < m)
                    check(np.all(ck < 45))
                    a0 = np.take(uA0, dk).astype(np.int64)
                    a1 = np.take(uA1, dk).astype(np.int64)
                    pw = np.take(pSingle, ck)
                    wt_u = np.where(ck < 15, a0 + a1, np.where(ck < 30, a1, a0))
                    if op == 0:
                        tot0[rows] += pw * wt_u
                    else:
                        tot1[rows] += pw * wt_u
            r0 = max(r0, row_cap(tot0, uA0[sl].astype(np.int64)))
            r1 = max(r1, row_cap(tot1, uA1[sl].astype(np.int64)))
            off += B

        R = max(r0, r1)
        check(R > 0)
        log("strict row caps", r0, r1)
        value = upper_scalar(R, NEW, tilt)
        log("certified upper", str(value))
        check(CLAIM_LO < value <= hi)
        return value



    study()
    build()
    local_checks()
    transport()
    q2_tabs = build_q2_tables()
    check_q2_backward_walk(*q2_tabs)
    _, _, shape6_4096, _, _, _, tie_off_0, tie_off_1, allow = q2_tabs
    keys, d, hint = build_cover()
    slabs, m, init_v = expand_q0_compact(keys, d, hint, shape6_4096, tie_off_0, tie_off_1, allow)
    del keys, d, hint, q2_tabs, shape6_4096, tie_off_0, tie_off_1, allow
    gc.collect()
    pSingle, pMatch = final_rates_q0()
    uA0, uA1 = polish_q0(slabs, m, pSingle, pMatch, init_v)
    del init_v
    answer = certify_q0(slabs, m, uA0, uA1, CLAIM_HI)
    return answer


if __name__ == "__main__":
    check(sys.byteorder == "little")
    lo = run_lower_stage()
    gc.collect()
    log("stage1 certified lower", str(lo))
    check(lo > PREV_TWO_SIDED_LO)
    check(lo >= CLAIM_LO)
    hi = run_upper_stage()
    gc.collect()
    log("stage2 certified upper", str(hi))
    check(hi < PREV_TWO_SIDED_HI)
    check(hi <= CLAIM_HI)
    check(lo < hi)
    check(hi - lo < Fraction(1, 20))
    print(json.dumps({"interval": [str(lo), str(hi)]}))
