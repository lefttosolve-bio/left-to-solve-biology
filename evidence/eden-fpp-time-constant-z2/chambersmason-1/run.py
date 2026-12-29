#!/usr/bin/env python3
"""Certified upper bound on the axial Eden / Exp(1) FPP time constant on Z^2.

Establishes 0.30 <= mu(e_1) <= UPPER in exact int64 / Fraction arithmetic via a
back-column dominance-pruned 3-column restricted Harris-coupled growth process
of widths (10, 10, 10) with vertical recentering shifts in {-4, ..., 4}.

This is the program of PR #241 (dr-jun-1) with two changes: the uniform footprint
(10, 10, 10) instead of (8, 10, 12), and a proposal loop that re-centres the gain
estimate at the midpoint of the float drift range after every sweep (the proof,
i.e. the exact int64 drift check, is unchanged).

Lower endpoint 0.30 is the published rigorous bound of Alm & Parviainen (2002),
Combin. Probab. Comput. 11(5):433-442. Upper endpoint is computed from scratch
and certified by an exact integer drift inequality over all reachable states.
Floating-point sweeps are used solely as an untrusted proposal generator.
"""
from collections import deque
from fractions import Fraction
import gc
import hashlib
import json
import os
import sys
import time

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np

LOWER = "0.30"
UPPER = "0.45308"

WIDTHS = (10, 10, 10)
SHIFTS = (0, -1, 1, -2, 2, -3, 3, -4, 4)
PRUNE_COLS = (0,)  # deterministic deletion: col 0 site (k-2, y) deleted whenever col 1 site (k-1, y) is occupied
SCALE = 10**9
SWEEPS = 40
CHUNK = 1 << 16


def prefix(counts):
    if int(np.sum(counts, dtype=np.int64)) >= (1 << 31):
        raise ArithmeticError("32-bit offsets cannot cover enumerated events")
    out = np.empty(len(counts) + 1, dtype=np.int32)
    out[0] = 0
    np.cumsum(counts, dtype=np.int32, out=out[1:])
    return out


def _make_pack4():
    """Lookup table mapping (c0_4bit << 4) | c1_4bit -> base-3 code in 0..80 (or -1 if c0 & c1 != 0)."""
    tbl = np.full(256, -1, dtype=np.int32)
    for c0 in range(16):
        for c1 in range(16):
            if c0 & c1:
                continue
            code = 0
            p = 1
            for b in range(4):
                d = 1 if (c0 >> b) & 1 else (2 if (c1 >> b) & 1 else 0)
                code += d * p
                p *= 3
            tbl[(c0 << 4) | c1] = code
    return tbl


PACK4 = _make_pack4()


class PrunedStrip:
    """Multi-column sliding footprint with back-column dominance pruning."""

    def __init__(self, widths, shifts, prune_cols=(0,)):
        self.widths = tuple(widths)
        self.shifts = tuple(shifts)
        self.prune_cols = tuple(prune_cols)
        self.ncols = len(self.widths)
        self.height = max(self.widths)
        self.left = tuple((self.height - w) // 2 for w in self.widths)
        self.offset = tuple(sum(self.widths[:c]) for c in range(self.ncols))
        self.mask = tuple((1 << w) - 1 for w in self.widths)
        self.footprint = tuple(m << ell for m, ell in zip(self.mask, self.left))
        self.total_bits = sum(self.widths)
        self.reverse = tuple(
            np.array([int(format(m, f"0{w}b")[::-1], 2) for m in range(1 << w)], dtype=np.int32)
            for w in self.widths
        )
        # Compact 3-state packing for (8, 10, 12) with prune_cols=(0,) cuts bitmap+rank from 268 MB to 27 MB.
        self.use_compact = (self.widths == (8, 10, 12) and self.prune_cols == (0,))
        self.packed_space = (81 * 81) << 14 if self.use_compact else (1 << self.total_bits)

    def pack(self, keys):
        if not self.use_compact:
            return keys
        n = len(keys)
        if n <= CHUNK:
            c0 = keys & 255
            c1 = (keys >> 8) & 1023
            c2 = (keys >> 18) & 4095
            c1_in = (c1 >> 1) & 255
            c1_out = (c1 & 1) | ((c1 >> 8) & 2)
            lo = PACK4[((c0 & 15) << 4) | (c1_in & 15)]
            hi = PACK4[((c0 >> 4) << 4) | (c1_in >> 4)]
            return ((lo + 81 * hi) << 14) | (c1_out << 12) | c2
        out = np.empty(n, dtype=np.int32)
        for start in range(0, n, CHUNK):
            end = min(start + CHUNK, n)
            k = keys[start:end]
            c0 = k & 255
            c1 = (k >> 8) & 1023
            c2 = (k >> 18) & 4095
            c1_in = (c1 >> 1) & 255
            c1_out = (c1 & 1) | ((c1 >> 8) & 2)
            lo = PACK4[((c0 & 15) << 4) | (c1_in & 15)]
            hi = PACK4[((c0 >> 4) << 4) | (c1_in >> 4)]
            out[start:end] = ((lo + 81 * hi) << 14) | (c1_out << 12) | c2
        return out

    def canonical(self, keys):
        ref = np.zeros_like(keys)
        for table, b, m in zip(self.reverse, self.offset, self.mask):
            ref |= table[(keys >> b) & m] << b
        return np.minimum(keys, ref)

    def decode(self, keys):
        return [((keys >> b) & m) << ell for b, m, ell in zip(self.offset, self.mask, self.left)]

    def internal_adj(self, columns):
        for c, col in enumerate(columns):
            nbrs = [col << 1, col >> 1]
            if c > 0:
                nbrs.append(columns[c - 1])
            if c + 1 < self.ncols:
                nbrs.append(columns[c + 1])
            adj = np.bitwise_or.reduce(nbrs, axis=0) & ~col & self.footprint[c]
            if c in self.prune_cols:
                adj &= ~columns[c + 1]
            yield c, adj, nbrs

    def internal_targets(self, keys, columns):
        for c, adj, nbrs in self.internal_adj(columns):
            for y in range(self.left[c], self.left[c] + self.widths[c]):
                bit = 1 << y
                rows = np.flatnonzero(adj & bit).astype(np.int32)
                if len(rows):
                    rates = sum(((n[rows] & bit) != 0).astype(np.uint8) for n in nbrs)
                    added = (bit >> self.left[c]) << self.offset[c]
                    nk = keys[rows] | added
                    if (c - 1) in self.prune_cols:
                        if self.left[c - 1] <= y < self.left[c - 1] + self.widths[c - 1]:
                            del_bit = (1 << (y - self.left[c - 1])) << self.offset[c - 1]
                            nk = nk & ~np.int32(del_bit)
                    yield rows, self.canonical(nk), rates

    def advances(self, columns):
        front = self.ncols - 1
        bases = []
        for mv in self.shifts:
            shifted_cols = []
            for c in range(front):
                col = columns[c + 1]
                sh = col >> mv if mv >= 0 else col << -mv
                shifted_cols.append(sh & self.footprint[c])
            for c in reversed(self.prune_cols):
                if c < front - 1:
                    shifted_cols[c] = shifted_cols[c] & ~shifted_cols[c + 1]
            base = np.zeros_like(columns[front])
            for c in range(front):
                base |= ((shifted_cols[c] >> self.left[c]) & self.mask[c]) << self.offset[c]
            bases.append(base)
        for y in range(self.left[front], self.left[front] + self.widths[front]):
            rows = np.flatnonzero(columns[front] & (1 << y)).astype(np.int32)
            if not len(rows):
                continue
            dests = []
            for mv, base in zip(self.shifts, bases):
                ny = y - mv
                if self.left[front] <= ny < self.left[front] + self.widths[front]:
                    entry = 1 << ((ny - self.left[front]) + self.offset[front])
                    nk = base[rows] | entry
                    if (front - 1) in self.prune_cols:
                        if self.left[front - 1] <= ny < self.left[front - 1] + self.widths[front - 1]:
                            del_bit = (1 << (ny - self.left[front - 1])) << self.offset[front - 1]
                            nk = nk & ~np.int32(del_bit)
                    dests.append(self.canonical(nk))
                else:
                    dests.append(None)
            yield rows, dests

    def reachable(self):
        occ = np.zeros((self.packed_space >> 5) + 2, dtype=np.uint32)
        seed = 1 << (self.offset[-1] + self.widths[-1] // 2)
        wave = self.canonical(np.array([seed], dtype=np.int32))
        pw = self.pack(wave)
        occ[pw >> 5] |= np.left_shift(np.uint32(1), (pw & 31).astype(np.uint32))
        blocks = [wave]
        count = 1
        while len(wave):
            following = []

            def add(candidates):
                pc = self.pack(candidates)
                words = pc >> 5
                bits = (pc & 31).astype(np.uint32)
                keep = ((occ[words] >> bits) & 1) == 0
                if np.any(keep):
                    ck = candidates[keep]
                    pk = pc[keep]
                    upk, uidx = np.unique(pk, return_index=True)
                    uck = ck[uidx]
                    np.bitwise_or.at(
                        occ, upk >> 5, np.left_shift(np.uint32(1), (upk & 31).astype(np.uint32))
                    )
                    following.append(uck)

            for start in range(0, len(wave), CHUNK):
                keys = wave[start : start + CHUNK]
                cols = self.decode(keys)
                for _, to, _ in self.internal_targets(keys, cols):
                    add(to)
                groups = np.unique(keys >> self.widths[0]) << self.widths[0]
                for _, choices in self.advances(self.decode(groups)):
                    for to in choices:
                        if to is not None:
                            add(to)
            count += sum(map(len, following))
            blocks.extend(following)
            wave = np.concatenate(following) if following else np.empty(0, dtype=np.int32)
            del following
        keys = np.concatenate(blocks)
        del blocks, wave
        gc.collect()
        # Place keys directly in packed-code order using occ/rank (O(n), zero argsort temp!).
        rank = prefix(np.bitwise_count(occ))
        if count != len(keys) or int(rank[-1]) != count or count >= (1 << 28):
            raise ArithmeticError("state indexing failed to cover reachable set")
        if self.use_compact:
            ordered = np.empty(count, dtype=np.int32)
            for start in range(0, count, CHUNK):
                end = min(start + CHUNK, count)
                sk = keys[start:end]
                pk = self.pack(sk)
                blk = pk >> 5
                bit = np.left_shift(np.uint32(1), (pk & 31).astype(np.uint32))
                pos = rank[blk] + np.bitwise_count(occ[blk] & (bit - 1))
                ordered[pos] = sk
            keys = ordered
            del ordered
        else:
            keys.sort()
        for c in self.prune_cols:
            cols_c = ((keys >> self.offset[c]) & self.mask[c]) << self.left[c]
            cols_n = ((keys >> self.offset[c + 1]) & self.mask[c + 1]) << self.left[c + 1]
            if np.any(cols_c & cols_n):
                raise ArithmeticError("pruning invariant violated on reachable state")
        return keys, occ, rank


class Generator:
    def __init__(self, strip, verbose=True):
        keys, occ, rank = strip.reachable()
        n = len(keys)
        layers = np.zeros(n, dtype=np.uint8)
        for c in range(strip.ncols):
            layers += np.bitwise_count((keys >> strip.offset[c]) & strip.mask[c]).astype(np.uint8) * (1 << c)
        max_layer = int(layers.max())
        layer = prefix(np.bincount(layers, minlength=max_layer + 1))
        # Counting sort by layer in O(n) without int64 argsort overhead.
        label = np.empty(n, dtype=np.int32)
        ordered_keys = np.empty(n, dtype=np.int32)
        for lv in range(max_layer + 1):
            lo_l, hi_l = int(layer[lv]), int(layer[lv + 1])
            if lo_l == hi_l:
                continue
            idx = np.flatnonzero(layers == lv).astype(np.int32)
            label[idx] = np.arange(lo_l, hi_l, dtype=np.int32)
            ordered_keys[lo_l:hi_l] = keys[idx]
        del layers, keys
        keys = ordered_keys
        del ordered_keys
        gc.collect()

        def lookup(encoded):
            pk = strip.pack(encoded)
            blk = pk >> 5
            bit = np.left_shift(np.uint32(1), (pk & 31).astype(np.uint32))
            bm = occ[blk]
            if np.any((bm & bit) == 0):
                raise ArithmeticError("transition left the reachable set")
            return label[rank[blk] + np.bitwise_count(bm & (bit - 1))]

        # Build advance-group index without int64 np.unique allocations (keys >> w0 has <= 22 bits).
        group_bits = strip.total_bits - strip.widths[0]
        if group_bits <= 22:
            seen_g = np.zeros(1 << group_bits, dtype=np.uint8)
            for start in range(0, n, CHUNK):
                seen_g[keys[start : min(start + CHUNK, n)] >> strip.widths[0]] = 1
            groupkeys = np.flatnonzero(seen_g).astype(np.int32)
            del seen_g
            gid_tbl = np.full(1 << group_bits, -1, dtype=np.int32)
            gid_tbl[groupkeys] = np.arange(len(groupkeys), dtype=np.int32)
            self.groups = np.empty(n, dtype=np.int32)
            for start in range(0, n, CHUNK):
                end = min(start + CHUNK, n)
                self.groups[start:end] = gid_tbl[keys[start:end] >> strip.widths[0]]
            del gid_tbl
        else:
            groupkeys, inv = np.unique(keys >> strip.widths[0], return_inverse=True)
            self.groups = inv.astype(np.int32)
            del inv
        self.front_rate = np.bitwise_count(groupkeys >> (strip.offset[-1] - strip.widths[0])).astype(np.int32)
        self.advance_head = prefix(self.front_rate)
        gc.collect()

        self.rates = np.empty(n, dtype=np.uint8)
        counts = np.empty(n, dtype=np.uint8)
        for start in range(0, n, CHUNK):
            end = min(start + CHUNK, n)
            sk = keys[start:end]
            cnt = np.zeros(len(sk), dtype=np.uint8)
            for _, adj, _ in strip.internal_adj(strip.decode(sk)):
                cnt += np.bitwise_count(adj)
            counts[start:end] = cnt
        offsets = prefix(counts)
        del counts
        self.internal_dest = np.empty(int(offsets[-1]), dtype=np.int32)
        for start in range(0, n, CHUNK):
            end = min(start + CHUNK, n)
            sk = keys[start:end]
            cur = offsets[start:end].copy()
            rt = self.front_rate[self.groups[start:end]].astype(np.uint8).copy()
            for src, dest, wt in strip.internal_targets(sk, strip.decode(sk)):
                tgt = lookup(dest)
                if np.any(tgt <= src + start):
                    raise ArithmeticError("internal transition did not strictly increase layer")
                self.internal_dest[cur[src]] = (tgt << 3) | wt
                cur[src] += 1
                rt[src] += wt
            if not np.array_equal(cur, offsets[start + 1 : end + 1]) or np.any(rt == 0):
                raise ArithmeticError("internal event counts disagree")
            self.rates[start:end] = rt

        self.state_hash = hashlib.sha256(keys.astype("<i4", copy=False).tobytes()).hexdigest()
        self.n_states = n
        self.keys_debug = keys if not verbose else None
        del keys
        gc.collect()

        self.advance_dest = np.empty((len(strip.shifts), int(self.advance_head[-1])), dtype=np.int32)
        cursor = self.advance_head[:-1].copy()
        for src, destinations in strip.advances(strip.decode(groupkeys << strip.widths[0])):
            pos = cursor[src]
            default = lookup(destinations[0])
            self.advance_dest[0, pos] = default
            for j, dest in enumerate(destinations[1:], 1):
                self.advance_dest[j, pos] = lookup(dest) if dest is not None else default
            cursor[src] += 1
        if not np.array_equal(cursor, self.advance_head[1:]):
            raise ArithmeticError("advance event counts disagree")
        del cursor, groupkeys, occ, rank, label

        self.offsets = offsets
        self.layer = layer
        gc.collect()
        if verbose:
            print(
                f"widths={strip.widths} prune={strip.prune_cols}: {n} states ({self.state_hash[:16]}...), "
                f"{len(self.internal_dest)} internal jumps, {len(self.front_rate)} advance groups, "
                f"{self.advance_dest.shape[1]} advance events",
                file=sys.stderr,
                flush=True,
            )

    def _iter_regions(self):
        for lo, hi in reversed(list(zip(self.layer[:-1], self.layer[1:]))):
            lo_i, hi_i = int(lo), int(hi)
            for start in range(lo_i, hi_i, CHUNK):
                end = min(start + CHUNK, hi_i)
                base = int(self.offsets[start])
                beg = self.offsets[start:end]
                nonempty = np.flatnonzero(self.offsets[start + 1 : end + 1] > beg)
                yield slice(start, end), slice(base, int(self.offsets[end])), nonempty, beg[nonempty] - base

    def forward(self, values, reward):
        ng = len(self.front_rate)
        out = np.empty(ng, dtype=values.dtype)
        for gs in range(0, ng, CHUNK):
            ge = min(gs + CHUNK, ng)
            e0, e1 = int(self.advance_head[gs]), int(self.advance_head[ge])
            best = values[self.advance_dest[0, e0:e1]]
            for choices in self.advance_dest[1:]:
                np.maximum(best, values[choices[e0:e1]], out=best)
            out[gs:ge] = np.add.reduceat(best, self.advance_head[gs:ge] - e0, dtype=values.dtype)
        out += reward * self.front_rate.astype(values.dtype)
        return out

    def inside(self, values, edges, head):
        encoded = self.internal_dest[edges]
        weighted = values[encoded >> 3] * (encoded & 7).astype(values.dtype)
        return np.add.reduceat(weighted, head, dtype=values.dtype)

    def propose(self, values, gain):
        """In-place reverse-layer Bellman sweep (strictly increasing DAG layers guarantee identical semantics)."""
        advance = self.forward(values, 1.0)
        for rows, edges, nonempty, head in self._iter_regions():
            num = advance[self.groups[rows]] - gain
            if len(head):
                num[nonempty] += self.inside(values, edges, head)
            values[rows] = num / self.rates[rows]
        values -= values[0]

    def float_drift_range(self, values):
        advance = self.forward(values, 1.0)
        lo, hi = 1e9, -1e9
        for rows, edges, nonempty, head in self._iter_regions():
            drift = advance[self.groups[rows]] - self.rates[rows] * values[rows]
            if len(head):
                drift[nonempty] += self.inside(values, edges, head)
            lo = min(lo, float(drift.min()))
            hi = max(hi, float(drift.max()))
        return lo, hi

    def exact_drift_int64(self, exact):
        mag = int(np.max(np.abs(exact)))
        max_q = int(self.rates.max())
        if max_q * (2 * mag + SCALE) >= (1 << 62):
            raise ArithmeticError("exact int64 arithmetic could overflow")
        advance = self.forward(exact, SCALE)
        lo, hi = 1 << 62, -(1 << 62)
        for rows, edges, nonempty, head in self._iter_regions():
            drift = advance[self.groups[rows]] - self.rates[rows].astype(np.int64) * exact[rows]
            if len(head):
                drift[nonempty] += self.inside(exact, edges, head)
            lo = min(lo, int(drift.min()))
            hi = max(hi, int(drift.max()))
        return lo, hi


def cross_check_tiny_strip():
    """Independently cross-check vectorized PrunedStrip/Generator against naive state-by-state enumeration."""
    w_mini = (2, 4, 4)
    sh_mini = (0, -1, 1)
    strip = PrunedStrip(w_mini, sh_mini, prune_cols=(0,))
    gen = Generator(strip, verbose=False)
    keys = gen.keys_debug
    key_to_idx = {int(k): i for i, k in enumerate(keys)}
    H = max(w_mini)
    left = tuple((H - w) // 2 for w in w_mini)
    offset = tuple(sum(w_mini[:c]) for c in range(3))

    def unpack(k):
        s = set()
        for c in range(3):
            for r in range(w_mini[c]):
                if (k >> (offset[c] + r)) & 1:
                    s.add((c, left[c] + r))
        return frozenset(s)

    def pack_canon(occ_set):
        pruned = {(c, y) for (c, y) in occ_set if not (c == 0 and (1, y) in occ_set)}
        def enc(st):
            val = 0
            for (c, y) in st:
                if 0 <= c < 3 and left[c] <= y < left[c] + w_mini[c]:
                    val |= 1 << (offset[c] + (y - left[c]))
            return val
        refl = {(c, H - 1 - y) for (c, y) in pruned}
        return min(enc(pruned), enc(refl))

    seed_set = frozenset({(2, H // 2)})
    seen = {pack_canon(seed_set)}
    q = deque([seed_set])
    while q:
        st = q.popleft()
        for c in range(3):
            for y in range(left[c], left[c] + w_mini[c]):
                if (c, y) in st or (c == 0 and (1, y) in st):
                    continue
                deg = sum(1 for dc, dy in ((-1, 0), (1, 0), (0, -1), (0, 1)) if (c + dc, y + dy) in st)
                if deg > 0:
                    nst = (st | {(c, y)}) - ({(0, y)} if c == 1 else set())
                    ck = pack_canon(nst)
                    if ck not in seen:
                        seen.add(ck)
                        q.append(unpack(ck))
        for y in range(left[2], left[2] + w_mini[2]):
            if (2, y) not in st:
                continue
            for mv in sh_mini:
                ny = y - mv
                if not (left[2] <= ny < left[2] + w_mini[2]):
                    continue
                nst = {(2, ny)}
                for (c, oy) in st:
                    if c >= 1:
                        ry = oy - mv
                        if left[c - 1] <= ry < left[c - 1] + w_mini[c - 1]:
                            nst.add((c - 1, ry))
                nst = {(c, yy) for (c, yy) in nst if not (c == 0 and (1, yy) in nst)}
                ck = pack_canon(nst)
                if ck not in seen:
                    seen.add(ck)
                    q.append(unpack(ck))

    if seen != set(key_to_idx.keys()):
        raise AssertionError(f"tiny-strip state set mismatch: {len(seen)} vs {len(key_to_idx)}")

    rng_a = np.array([(i * 1000003 + 17) % 997 - 498 for i in range(gen.n_states)], dtype=np.int64)
    adv_vec = gen.forward(rng_a, SCALE)
    vec_drifts = np.empty(gen.n_states, dtype=np.int64)
    for rows, edges, ne, head in gen._iter_regions():
        dr = adv_vec[gen.groups[rows]] - gen.rates[rows].astype(np.int64) * rng_a[rows]
        if len(head):
            dr[ne] += gen.inside(rng_a, edges, head)
        vec_drifts[rows] = dr

    for idx, k in enumerate(keys):
        st = unpack(int(k))
        tot_q = 0
        drift = 0
        for c in range(3):
            for y in range(left[c], left[c] + w_mini[c]):
                if (c, y) in st or (c == 0 and (1, y) in st):
                    continue
                deg = sum(1 for dc, dy in ((-1, 0), (1, 0), (0, -1), (0, 1)) if (c + dc, y + dy) in st)
                if deg > 0:
                    nst = (st | {(c, y)}) - ({(0, y)} if c == 1 else set())
                    t_idx = key_to_idx[pack_canon(nst)]
                    drift += deg * int(rng_a[t_idx])
                    tot_q += deg
        for y in range(left[2], left[2] + w_mini[2]):
            if (2, y) not in st:
                continue
            best_a = None
            for mv in sh_mini:
                ny = y - mv
                if not (left[2] <= ny < left[2] + w_mini[2]):
                    continue
                nst = {(2, ny)}
                for (c, oy) in st:
                    if c >= 1:
                        ry = oy - mv
                        if left[c - 1] <= ry < left[c - 1] + w_mini[c - 1]:
                            nst.add((c - 1, ry))
                nst = {(c, yy) for (c, yy) in nst if not (c == 0 and (1, yy) in nst)}
                t_idx = key_to_idx[pack_canon(nst)]
                val = int(rng_a[t_idx])
                if best_a is None or val > best_a:
                    best_a = val
            drift += SCALE + best_a
            tot_q += 1
        drift -= tot_q * int(rng_a[idx])
        if tot_q != int(gen.rates[idx]) or drift != int(vec_drifts[idx]):
            raise AssertionError(f"tiny-strip drift mismatch at idx={idx}")
    print(f"tiny-strip cross-check passed ({gen.n_states} states, exact row-for-row agreement)", file=sys.stderr, flush=True)


def verify_upper_bound():
    t0 = time.monotonic()
    cross_check_tiny_strip()
    graph = Generator(PrunedStrip(WIDTHS, SHIFTS, PRUNE_COLS), verbose=True)
    values = np.zeros(graph.n_states, dtype=np.float64)
    gain = 2.206
    for step in range(1, SWEEPS + 1):
        graph.propose(values, gain)
        if True:
            flo, fhi = graph.float_drift_range(values)
            gain = 0.5 * (flo + fhi)
            print(
                f"sweep {step:2d}: float drift [{flo:.6f}, {fhi:.6f}] (est mu <= {1/flo:.6f}); {time.monotonic()-t0:.1f}s",
                file=sys.stderr,
                flush=True,
            )
    if not np.all(np.isfinite(values)) or float(np.max(np.abs(values))) >= 1024.0:
        raise ArithmeticError("proposed potential outside safe bounds")
    # Convert float64 potential to int64 in-place via byte view so peak memory stays well below 1.2 GiB.
    exact = values.view(np.int64)
    for start in range(0, len(values), CHUNK):
        end = min(start + CHUNK, len(values))
        exact[start:end] = np.rint(values[start:end] * SCALE).astype(np.int64)
    del values
    gc.collect()
    low, high = graph.exact_drift_int64(exact)
    print(
        f"EXACT int64 drift: [{low}, {high}]/{SCALE}; {time.monotonic()-t0:.1f}s",
        file=sys.stderr,
        flush=True,
    )
    if low <= 0:
        raise ArithmeticError(f"non-positive certified drift {low}")
    exact_ub = Fraction(SCALE, low)
    print(f"certified exact rational upper bound: {exact_ub} ({float(exact_ub):.10f})", file=sys.stderr, flush=True)
    if exact_ub > Fraction(UPPER):
        raise ArithmeticError(f"certified {exact_ub} exceeds claimed UPPER={UPPER}")
    return UPPER


if __name__ == "__main__":
    upper = verify_upper_bound()
    print(json.dumps({"interval": [LOWER, upper]}))
