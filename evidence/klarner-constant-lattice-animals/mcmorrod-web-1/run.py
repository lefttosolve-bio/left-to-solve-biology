#!/usr/bin/env python3
"""Certified lower bound for Klarner's constant (fixed square-lattice animals).

Certifies lambda >= 4.0025318241 (exact decimal rational printed at runtime)
in pure exact integer and rational arithmetic (no floating-point arithmetic anywhere),
paired with the published upper bound U = 4.5238 (Vuong Bui, arXiv:2511.00461, 2026).

External published inputs:
  - Width-27 twisted-cylinder lower bound limsup c_n^(1/n) >= C = 4.00253176
    (Barequet, Rote, and Shalah, ESA 2015 / CACM 2016; Mira Shalah PhD thesis,
    Sec. 3.2.4, pp. 29-30).
  - Upper endpoint U = 4.5238 (Vuong Bui, arXiv:2511.00461, 2026).

Builds on the lifted-cylinder gap-filling and short-change segment-transfer framework
of PR #478 (mrcoven94-2), PR #503 (Nyovelt-1), PR #971 (mrcoven94-17), and the packed
strip geometry of PR #400 (TheBeems-2), introducing:
  1. Two-sided sparse row-transfer segment bound with exact early-end / long-tail split
     (reducing the segment bound B_0 by ~380x with exact E(g) * B_out(d) factorization
     and exact integer supersolution certification).
  2. Canonical half-plane H+ conflict normalization merging (0, +-y) and enabling
     negative-x / overshoot-x splits via (s, -u) == (s + f(u), u), paired with a
     general-column connected-filling DP (bridges_general).
  3. Per-gap offset propagation offsets_by_d[v][d] and exact window-length / last-27-bit
     filtering across all witness spans (removing the n >= 84 threshold and n // 2 cap).
  4. Height H=11 connected-filling DP (bridges_general) with y=5 lenses, canonical
     (-cap, x+y, y, x) topological lens ordering including (8,4,6), (10,3,3), (6,5,7),
     refined R=3.92, fee=10^7, and finer cost base a0=1001/1000 (mcmorrod-web-1).
"""

from bisect import bisect_left
from collections import deque
from fractions import Fraction as F
import json
import os
import resource
import sys
import time

if not __debug__:
    raise SystemExit(1)

for _var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_var] = "1"

import numpy as np

START_NS = time.monotonic_ns()


def log(*args):
    ru = resource.getrusage(0)
    print(
        (time.monotonic_ns() - START_NS) // 10**6,
        "ms",
        ru.ru_maxrss,
        "KiB",
        *args,
        file=sys.stderr,
        flush=True,
    )


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"Verification failed: {msg}")


def ceilrat(r):
    return -((-r.numerator) // r.denominator)


# Published external bounds and certificate parameters
C = F("4.00253176")
U = F("4.5238")
L_TEXT = "4.002531824191"
L = F(L_TEXT)
R = F("3.92")  # 98 / 25
L_CAP_NUM = 500000
L_CAP_DEN = 2001266  # 2001266 / 500000 = 4.002532 >= L


# ---------------------------------------------------------------------------
# 1. Packed frontier geometry (adapted from PR #400 / PR #971)
# ---------------------------------------------------------------------------

_U = np.uint64
_LOW = _U(0x1111111111111111)
_REJECT = _U(2**64 - 1)
_END = _U(2**64 - 2)
_CHUNK = 131072
_FIRST = np.zeros(67, dtype=np.uint64)
_residues = [pow(16, row, 67) for row in range(16)]
check(len(set(_residues)) == 16 and 0 not in _residues, "ambiguous first-row lookup")
_FIRST[_residues] = np.arange(16, dtype=np.uint64)


def _same(words, label):
    difference = words ^ (_LOW * label)
    pairs = difference | (difference >> _U(1))
    return _LOW & ~(pairs | (pairs >> _U(2)))


def _forget(rest, label, continued=False):
    matches = _same(rest, label)
    first = np.maximum(_U(1), _FIRST[(matches & (_U(0) - matches)) % _U(67)])
    relabeled = rest ^ (matches * (label ^ first))
    closed = np.where((rest != 0) | continued, _REJECT, _END)
    return np.where(label == 0, rest, np.where(matches == 0, closed, relabeled))


def _cell(words, row, occupied):
    shift = _U(4 * row)
    field = _U(15) << shift
    left = (words >> shift) & _U(15)
    if not occupied:
        return _forget(words & ~field, left)
    below = (words >> _U(4 * (row - 1))) & _U(15)
    small = np.minimum(left, below)
    large = np.maximum(left, below)
    merged = words ^ (_same(words, large) * (large ^ small))
    joined = np.where(small != 0, merged, words)
    label = np.where(small != 0, small, np.where(large != 0, large, _U(row)))
    return (joined & ~field) | (label << shift)


def _update(words, width, layer, choice):
    if layer == 0:
        pair = _U((choice & 1) | ((choice & 2) << 3))
        old_pair = words & _U(255)
        removed = (old_pair != 0) & ((old_pair & pair) == 0)
        result = _forget(words & ~_U(255), removed.astype(np.uint64), pair != 0)
        return np.where(result < _END, result | pair, result)
    if layer < width - 3:
        return _cell(words, layer + 1, choice != 0)
    middle = _cell(words, width - 2, (choice & 2) != 0)
    result = _cell(middle, width - 1, (choice & 1) != 0)
    result[middle == _REJECT] = _REJECT
    result[middle == _END] = _REJECT if choice & 1 else _END
    if choice == 0:
        result[words == 0] = _REJECT
    return result


def _partitions(run_count):
    def visit(prefix, exposed):
        if len(prefix) == run_count:
            yield prefix
            return
        fresh = len(prefix)
        yield from visit(prefix + (fresh,), exposed + (fresh,))
        for i, first_run in enumerate(exposed):
            yield from visit(prefix + (first_run,), exposed[: i + 1])

    return np.array(list(visit((), ())), dtype=np.intp)


def _initial(width):
    groups = [[] for _ in range((width + 1) // 2 + 1)]
    for occupancy in range(1, 1 << width):
        starts = []
        fields = []
        while occupancy:
            row = (occupancy & -occupancy).bit_length() - 1
            tail = occupancy >> row
            length = ((tail + 1) & ~tail).bit_length() - 1
            starts.append(max(1, row))
            fields.append(((1 << (4 * length)) - 1) // 15 << (4 * row))
            occupancy ^= ((1 << length) - 1) << row
        groups[len(starts)].append((starts, fields))
    sections = [np.zeros(1, dtype=np.uint64)]
    for run_count, group in enumerate(groups[1:], 1):
        packed = np.asarray(group, dtype=np.uint64)
        starts, fields = packed[:, 0], packed[:, 1]
        blocks = _partitions(run_count)
        words = np.zeros((len(group), len(blocks)), dtype=np.uint64)
        for run in range(run_count):
            words |= starts[:, blocks[:, run]] * fields[:, run, None]
        sections.append(words.ravel())
    out = np.concatenate(sections)
    out.sort()
    return out


def _image_set(images):
    words = images.flatten()
    words.sort()
    words = words[: np.searchsorted(words, _END)]
    distinct = np.ones(len(words), dtype=np.bool_)
    distinct[1:] = words[1:] != words[:-1]
    return words[distinct]


def _indices(images, new):
    indices = np.full(len(images), -2, dtype=np.int32)
    for start in range(0, len(images), _CHUNK):
        words = images[start : start + _CHUNK]
        active = words < _END
        keys = words[active]
        targets = np.searchsorted(new, keys)
        check(
            not (np.any(targets >= len(new)) or np.any(new[targets] != keys)),
            f"unlisted frontier in source chunk starting at {start}",
        )
        chunk = indices[start : start + _CHUNK]
        chunk[active] = targets
        chunk[words == _END] = -1
    return indices


def geometry(W):
    check(4 <= W <= 16, "packed strip width must be in 4..16")
    initial_w = old = _initial(W)
    for layer in range(W - 2):
        if layer == W - 3:
            buf = np.empty(len(old), dtype=np.uint64)
            arcs = []
            for choice in range(4):
                for start in range(0, len(old), _CHUNK):
                    stop = start + _CHUNK
                    buf[start:stop] = _update(old[start:stop], W, layer, choice)
                arcs.append(_indices(buf, initial_w))
            del buf
            yield old, initial_w, arcs
            old = initial_w
            continue
        n_ch = 4 if layer == 0 else 2
        buf = np.empty(len(old), dtype=np.uint64)
        uniq_parts = []
        images = []
        for choice in range(n_ch):
            for start in range(0, len(old), _CHUNK):
                stop = start + _CHUNK
                buf[start:stop] = _update(old[start:stop], W, layer, choice)
            images.append(buf.copy())
            buf.sort()
            u_c = buf[: np.searchsorted(buf, _END)]
            if len(u_c):
                d = np.ones(len(u_c), dtype=np.bool_)
                d[1:] = u_c[1:] != u_c[:-1]
                uniq_parts.append(u_c[d].copy())
            del u_c
        new = _image_set(np.concatenate(uniq_parts))
        del uniq_parts
        check(len(new) <= np.iinfo(np.int32).max, "frontier count overflow")
        arcs = [_indices(words, new) for words in images]
        del images
        del buf
        yield old, new, arcs
        old = new


def partitions(n, prefix=(), exposed=()):
    if len(prefix) == n:
        yield prefix
        return
    fresh = len(prefix)
    yield from partitions(n, prefix + (fresh,), exposed + (fresh,))
    for i, r in enumerate(exposed):
        yield from partitions(n, prefix + (r,), exposed[: i + 1])


def initial(width):
    yield 0
    for mask in range(1, 1 << width):
        runs = []
        while mask:
            r = (mask & -mask).bit_length() - 1
            m = mask >> r
            size = ((m + 1) & ~m).bit_length() - 1
            runs.append((max(1, r), ((16**size - 1) // 15) << (4 * r)))
            mask ^= (2**size - 1) << r
        for part in partitions(len(runs)):
            yield sum(runs[k][0] * field for k, (_, field) in zip(part, runs))


# ---------------------------------------------------------------------------
# 2. Two-sided sparse row transfer (exact int64 supersolution certificate)
# ---------------------------------------------------------------------------

def row_graph(w):
    """Build width-w row transfer graph with `left_pos` (all states with left != 0)
    for exact early-end handling on the last block, plus sparse wired start indices."""
    check(2 <= w <= 14, "row_graph width must be in 2..14")
    unit = (16**w - 1) // 15
    mask = 16**w - 1
    boundary = np.unique(np.fromiter(initial(w), np.uint64))
    base = boundary.copy()
    for j in range(2, w):
        base += _same(boundary, _U(j))
    base += _same(boundary, _U(1)) * ((boundary & 15) == 0)
    base.sort()
    start = base[base & 1 != 0]

    def rank(a, keys):
        r = np.searchsorted(a, keys)
        check(bool(np.all(a[r] == keys)) and len(a) < 2**30, "unlisted row state")
        return r.astype(np.int32)

    starts = [start]
    skips = []

    def slide(x):
        return ((x + (_LOW & ~_same(x, _U(0)))) << 4) & mask

    for _ in range(1, w):
        x = starts[-1]
        good = x >> (4 * w - 4) != w
        nxt, ind = np.unique(slide(x[good]), return_inverse=True)
        ix = np.full(len(x), -1, np.int32)
        ix[good] = ind
        skips.append(ix)
        starts.append(nxt)

    layers = []
    state = start
    for k in range(w, -1, -1):
        m = 16 ** (w - k) - 1
        active = (state & m) != 0
        below = state >> (4 * w - 4)
        left = state & (m & 15)
        keep = below != w
        no = slide(state)
        bind = _same(state, left) & ((left != 0).astype(_U) * unit)
        if k:
            bind |= _same(state, below) & ((below != 0).astype(_U) * unit)
        change = (bind << 4) & mask
        yes = (no & ~(change * 15)) | change | 1
        if k > 1:
            nxt = np.unique(np.concatenate([no[active & keep], yes, starts[w - k + 1]]))
        else:
            nxt = base

        def dest(x, valid):
            y = np.full(len(x), -1, np.int32)
            y[valid] = rank(nxt, x[valid])
            return y

        a0 = dest(no, active & keep)
        a1 = dest(yes, keep | (k > 0))
        left_pos = np.flatnonzero(left != 0)
        valid = left != 0
        for j in range(w - k, w):
            valid &= ((state >> (4 * j)) & 15) != j + 1
        pos = np.flatnonzero(valid)
        ends = rank(start, state[pos] & m)
        init = rank(state, starts[w - k]) if k else None
        layers.append((a0, a1, pos, ends, init, left_pos))
        state = nxt

    # For each skip i in 0..w-1, compute exact wired start indices for all 2^(w-1-i)
    # occupancy patterns S_low on the last w-i positions (bit 0 always occupied).
    low_wired = []
    low_pop = []
    for i in range(w):
        n_rem = w - i
        masks = np.arange(1, 1 << n_rem, 2, dtype=np.uint64)
        ww = np.zeros(len(masks), dtype=np.uint64)
        pc = np.zeros(len(masks), dtype=np.int32)
        for b in range(n_rem):
            bit = (masks >> b) & 1
            ww |= bit << (4 * b)
            pc += bit.astype(np.int32)
        idx = rank(start, ww)
        for s_step in range(i):
            idx = skips[s_step][idx]
            check(bool(np.all(idx >= 0)), "wired start skip rejected")
        low_wired.append(idx)
        low_pop.append(pc)

    log("row_graph", w, [len(i[0]) for i in layers])
    return layers, skips, low_wired, low_pop


def certify_row_system(w, layers, skips, low_wired, low_pop, R_rat, fee, k0_val, early_val):
    """Certify an exact rational upper bound M on sum_{i, S_low} z0^|S_low| * u[i, S_low]
    using pure exact int64 arithmetic (rounding up) and verifying T(x) <= x entrywise."""
    p, q = R_rat.numerator, R_rat.denominator
    z0 = F(q, p)
    max_int64 = 2**63 - 1

    # 1. Exact stopping-payment vector stop_pay[i] (rounding UP at every step)
    vec = np.full(len(layers[-1][0]) + 1, k0_val, np.int64)
    vec[-1] = 0
    stop_pay = [None] * w
    for n, (a0, a1, pos, ends, init, left_pos) in enumerate(reversed(layers)):
        if n == 0:
            continue
        high = int(vec.max())
        check(high >= 0 and high * q + p <= max_int64, "stop_pay mul overflow")
        y = np.zeros(len(a0) + 1, np.int64)
        y[:-1] = vec[a0] + (vec[a1] * q + p - 1) // p
        if early_val:
            check(int(y.max()) + early_val <= max_int64, "stop_pay early overflow")
            y[left_pos] += early_val
        vec = y
        stop_pay[w - n] = y[init].copy()

    def update(last_v, totals_v):
        vec_u = last_v
        nxt = None
        first_all = [None] * w
        for n, (a0, a1, pos, ends, init, _) in enumerate(reversed(layers)):
            high = int(vec_u.max())
            t_max = int(totals_v.max())
            check(
                high >= 0 and t_max >= 0 and high * q + p <= max_int64
                and 2 * high + t_max <= max_int64,
                "row update overflow",
            )
            y = np.zeros(len(a0) + 1, np.int64)
            y[:-1] = vec_u[a0] + (vec_u[a1] * q + p - 1) // p
            y[pos] += totals_v[ends]
            vec_u = y
            if not n:
                out = y
            else:
                sp_cur = stop_pay[w - n]
                nxt_max = int(nxt.max()) if n > 1 else 0
                check(
                    int(y.max()) + int(sp_cur.max()) + nxt_max <= max_int64,
                    "row skip overflow",
                )
                nxt0 = np.zeros(len(init) + 1, np.int64)
                nxt0[:-1] = y[init] + sp_cur
                first_all[w - n] = nxt0[low_wired[w - n]].copy()
                if n > 1:
                    nxt0[:-1] += nxt[skips[w - n]]
                nxt = nxt0
        return out, nxt, first_all

    # 2. Construct supersolution proposal in pure integer arithmetic
    last = np.zeros(len(layers[-1][0]) + 1, np.int64)
    totals = np.zeros(len(layers[0][0]) + 1, np.int64)
    warmup = 60
    mult = 1
    for it in range(warmup):
        out, nxt, _ = update(last, totals)
        if it > 0 and bool((out <= last).all() and (nxt <= totals).all()):
            last, totals = out, nxt
            break
        d1 = out - last
        if it == warmup - 1:
            out2, nxt2, _ = update(out, nxt)
            dd1 = out2 - out
            dd2 = nxt2 - nxt
            num = int(dd1.sum())
            den = int(d1.sum())
            if num == 0:
                last, totals = out2, nxt2
                break
            check(0 < num < den, f"spectral ratio >= 1: {num}/{den}")
            gap = den - num
            # Ceiling of 1.02 * num / gap as a small positive integer multiplier
            mult = (num * 1020 + 1000 * gap - 1) // (1000 * gap)
            check(
                int(out2.max()) + int(dd1.max()) * mult < max_int64
                and int(nxt2.max()) + int(dd2.max()) * mult < max_int64,
                "extrapolation overflow",
            )
            last = out2 + dd1 * mult
            totals = nxt2 + dd2 * mult
            last[-1] = 0
            totals[-1] = 0
            # Plain iterations relax all non-dominant modes smoothly into the supersolution cone
            for _ in range(40):
                out_p, nxt_p, _ = update(last, totals)
                if bool((out_p <= last).all() and (nxt_p <= totals).all()):
                    last, totals = out_p, nxt_p
                    break
                last, totals = out_p, nxt_p
            break
        last, totals = out, nxt

    # 3. CERTIFIED EXACT CHECK: T_up(last, totals) <= (last, totals) entrywise!
    a0, a1, first_all = update(last, totals)
    check(
        bool((a0 <= last).all() and (a1 <= totals).all() and (last >= 0).all() and (totals >= 0).all()),
        "row supersolution check failed",
    )

    # Exact rational sum M = sum_{i=0..w-1} sum_{S_low} z0^|S_low| * first_all[i][S_low] / fee
    z_pows = [z0**c for c in range(w + 1)]
    total_M = F(0)
    for i in range(w):
        vals = first_all[i]
        pops = low_pop[i]
        for c in range(1, w - i + 1):
            sub = int(vals[pops == c].sum())
            if sub:
                total_M += F(sub, fee) * z_pows[c]
    return total_M


def core_bound():
    """Certify exact rational bounds M_early and M_long for w = 14 (K = 13)."""
    w = 14
    z0 = 1 / R
    layers, skips, low_wired, low_pop = row_graph(w)
    # Use fee = 10^7 so rounding-up drift is negligible while max_entry * q stays << 2^63.
    fee = 10**7
    M_e = certify_row_system(w, layers, skips, low_wired, low_pop, R, fee, k0_val=0, early_val=fee)
    k0_long = ceilrat(fee / (1 - z0))
    M_l = certify_row_system(w, layers, skips, low_wired, low_pop, R, fee, k0_val=k0_long, early_val=0)
    log("certified M_e", ceilrat(M_e), "M_l", ceilrat(M_l))
    return M_e, M_l


# ---------------------------------------------------------------------------
# 3. General-column connected-filling DP (bridges_general) & canonical lenses
# ---------------------------------------------------------------------------

def bridges_general(H=11):
    """Exact lower bound on connected fillings in interior U {(0,0), (x,y)} containing
    both (0,0) and (x,y), supporting arbitrary min_x <= 0 <= x <= max_x with x-span <= 26."""
    S = 1 << 47
    check(H == 11 and L <= F(L_CAP_DEN, L_CAP_NUM), "L exceeds bridges weight cap")
    layers = []
    first = None
    for j, (old, new, arcs) in enumerate(geometry(H)):
        if j == 0:
            first = old
        rows = [0, 1] if j == 0 else [H - 2, H - 1] if j == H - 3 else [j + 1]
        opts = []
        for o, arc in enumerate(arcs):
            bits = sum(1 << r for r in rows if o & (2 if r in (1, H - 2) else 1))
            opts.append((bits, arc))
        layers.append((len(new), opts))

    # Precompute mask of single-component nonempty states in `first`
    low_nib = np.zeros(len(first), dtype=np.uint64)
    for r in range(H):
        nib = (first >> _U(4 * r)) & _U(15)
        low_nib = np.where((low_nib == 0) & (nib != 0), nib, low_nib)
    all_ones = _U((16**H - 1) // 15)
    one_comp = (first != 0) & (((_same(first, low_nib) | _same(first, _U(0))) & all_ones) == all_ones)

    def val(x, y, interior):
        pts = interior | {(0, 0), (x, y)}
        min_x = min(p[0] for p in pts)
        max_x = max(p[0] for p in pts)
        min_y = min(p[1] for p in pts)
        max_y = max(p[1] for p in pts)
        check(max_x - min_x <= 26, f"x-span > 26: {min_x}..{max_x}")
        check(max_y - min_y + 1 <= H, f"y-span > H={H}: {min_y}..{max_y}")
        shift = -min_y
        a = np.zeros(len(first) + 2, np.int64)
        a[0] = S
        total_ended = 0
        for i in range(min_x, max_x + 1):
            yes = (1 << shift if i == 0 else 0) | (1 << (y + shift) if i == x else 0)
            free = sum(1 << (j + shift) for (ii, j) in interior if ii == i)
            pay_exclude = (1 << shift) if i == 0 else 0
            if i <= 0:
                a[0] = S
            for n, opts in layers:
                out = np.zeros(n + 2, np.int64)
                mask = 0
                for bits, _ in opts:
                    mask |= bits
                check(int(a.max()) < 2**53 and int(a.min()) >= 0, "bridges range overflow")
                check(len(a) + int((a >> 16).sum()) < 2**44, "bridges mass overflow")
                for bits, arc in opts:
                    if bits & ~(yes | free) or (yes & mask) & ~bits:
                        continue
                    b0 = a[:-2]
                    for _ in range((bits & ~pay_exclude).bit_count()):
                        b0 = (b0 // L_CAP_DEN) * L_CAP_NUM + (b0 % L_CAP_DEN) * L_CAP_NUM // L_CAP_DEN
                    np.add.at(out, arc, b0)
                if i > x:
                    total_ended += int(out[-1])
                out[-2:] = 0
                a = out
        total_ended += sum(map(int, a[:-2][one_comp]))
        return F(total_ended, S)

    return val


def canon(dx, dy):
    """Canonical representative in half-plane H+ = {(x, y): x > 0 or (x == 0 and y > 0)}."""
    if dx > 0 or (dx == 0 and dy > 0):
        return (dx, dy), False
    return (-dx, -dy), True


def lenses():
    # H=11 lens table (y<=5), sorted by (-cap, x+y, y, x), adding y=5, (8,4,6), (10,3,3), (6,5,7)
    table = [
        (0, 1, 54), (1, 0, 34), (1, 1, 31), (0, 2, 29), (1, 2, 25),
        (2, 0, 24), (2, 1, 23), (0, 3, 23), (3, 0, 22), (2, 2, 22),
        (3, 1, 21), (1, 3, 21), (2, 3, 20), (4, 0, 19), (0, 4, 19),
        (3, 2, 19), (4, 1, 18), (3, 3, 18), (5, 0, 17), (1, 4, 17),
        (4, 2, 17), (2, 4, 17), (3, 4, 16), (5, 1, 15), (4, 3, 15),
        (0, 5, 14), (6, 0, 14), (1, 5, 14), (5, 2, 14), (4, 4, 14),
        (6, 1, 13), (2, 5, 13), (5, 3, 13), (3, 5, 13), (7, 0, 12),
        (6, 2, 12), (5, 4, 12), (7, 1, 11), (6, 3, 11), (4, 5, 11),
        (8, 0, 10), (7, 2, 10), (6, 4, 10), (8, 1, 9), (7, 3, 9),
        (5, 5, 9), (9, 0, 8), (8, 2, 8), (7, 4, 8), (9, 1, 7),
        (8, 3, 7), (6, 5, 7), (10, 0, 6), (9, 2, 6), (8, 4, 6),
        (10, 1, 5), (9, 3, 5), (11, 0, 4), (10, 2, 4), (11, 1, 3),
        (10, 3, 3), (12, 0, 2), (11, 2, 2), (12, 1, 1), (13, 0, 0),
    ]
    order_pairs = [(x, y) for x, y, _ in table]
    cap = {(x, y): c for x, y, c in table}
    check(all((d, 0) in cap for d in range(1, 14)), "missing horizontal short gap")
    check(len(set(order_pairs)) == len(order_pairs), "duplicate type in table")

    rank = {}
    types = []
    for idx, (x, y) in enumerate(order_pairs):
        check(0 <= x <= 13 and 0 <= y <= 5 and (x > 0 or y > 0), "invalid lens type")
        if x == 0 or y == 0:
            types.append((x, y))
            rank[(x, y)] = idx
        else:
            types.append((x, y))
            types.append((x, -y))
            rank[(x, y)] = idx
            rank[(x, -y)] = idx

    fill = bridges_general(H=11)
    regions, values = {}, {}
    for idx, (x, y) in enumerate(order_pairs):
        min_j = -((10 - y) // 2)
        max_j = min_j + 10
        pad = min(6, (26 - x) // 2)
        min_i, max_i = -pad, x + pad
        cap_v = cap[(x, y)]
        interior = set()
        for i in range(min_i, max_i + 1):
            for j in range(min_j, max_j + 1):
                if (i, j) == (0, 0) or (i, j) == (x, y):
                    continue
                u1, _ = canon(i, j)
                u2, _ = canon(x - i, y - j)
                if u1 in rank and u2 in rank and rank[u1] < idx and rank[u2] < idx:
                    c1 = cap[(u1[0], abs(u1[1]))]
                    c2 = cap[(u2[0], abs(u2[1]))]
                    if cap_v + abs(y - j) <= c1 and cap_v + abs(j) <= c2:
                        interior.add((i, j))
        # Verify projection injectivity on interior U {(0,0), (x,y)} explicitly
        pts = interior | {(0, 0), (x, y)}
        projs = [px + 27 * py for px, py in pts]
        check(len(projs) == len(set(projs)), f"projection collision in D({x},{y})")

        bv = fill(x, y, interior)
        check(bv > 0, f"zero bridge sum for ({x},{y})")
        regions[(x, y)] = interior
        values[(x, y)] = bv
        if x > 0 and y > 0:
            regions[(x, -y)] = {(i, -j) for (i, j) in interior}
            values[(x, -y)] = bv

    # Propagate exact per-gap offset sets offsets_by_d[v][d] in reverse topological order
    offsets_by_d = {(d, 0): {d: {0}} for d in range(1, 14)}
    for v in reversed(types):
        if v not in offsets_by_d:
            continue
        cur_by_d = offsets_by_d[v]
        x, y = v
        fv = x + 27 * y
        for (i, j) in regions[v]:
            fu = i + 27 * j
            u1, fl1 = canon(i, j)
            sh1 = fu if fl1 else 0
            u2, fl2 = canon(x - i, y - j)
            sh2 = fv if fl2 else fu
            for child, sh in ((u1, sh1), (u2, sh2)):
                cd = offsets_by_d.setdefault(child, {})
                for d, rset in cur_by_d.items():
                    s_dst = cd.setdefault(d, set())
                    for a in rset:
                        s_dst.add(a - sh)

    reached = [v for v in types if v in offsets_by_d]
    all_offsets = {v: set().union(*offsets_by_d[v].values()) for v in reached}
    spans = {v: max(all_offsets[v]) - min(all_offsets[v]) + 1 for v in reached}
    radius = max(max(-min(all_offsets[v]), max(all_offsets[v])) for v in reached)
    proj_min = min(p[0] + 27 * p[1] for v in reached for p in (regions[v] | {(0, 0), v}))
    proj_max = max(p[0] + 27 * p[1] for v in reached for p in (regions[v] | {(0, 0), v}))
    conflict_dist = proj_max - proj_min
    log("lenses", len(reached), "rad", radius, "max_span", max(spans.values()), "conf", conflict_dist)
    return reached, spans, values, radius, conflict_dist, regions, offsets_by_d, all_offsets


# ---------------------------------------------------------------------------
# 4. Exact rational window/offset filtering & lower-bound certification
# ---------------------------------------------------------------------------

def exact_filtered_tail_scaled(ml, r_plus_d, empty_list, e0, e1, term_int, E_shift):
    """Compute exact integer numerator of
        sum_{g=1..27} E(g) * weight(words of len ml-1 matching E, O with last occ >= ml - g)
    over common denominator D_all = p^(M_max + 2) * (p + q)^E_shift.

    Here term_int[o][a + E_shift] = q^o * p^(M_max + 2 - o - a) * (p + q)^(E_shift + a)
    equals D_all * z0^o * (1 + z0)^a exactly.
    """
    lo_tail = max(1, ml - 27)
    e_cnt = 0
    o_cnt = 0
    o_max = 0
    nf_mask = 0
    for j in empty_list:
        pos = j - r_plus_d
        if 0 < pos < ml:
            e_cnt += 1
            if pos >= lo_tail:
                nf_mask |= 1 << (ml - 1 - pos)
    for j in (e0, e1):
        pos = j - r_plus_d
        if 0 < pos < ml:
            o_cnt += 1
            if pos > o_max:
                o_max = pos
            if pos >= lo_tail:
                nf_mask |= 1 << (ml - 1 - pos)

    f_tot = (ml - 1) - o_cnt - e_cnt
    row = term_int[o_cnt]
    base_idx = E_shift + f_tot
    tot = 0
    f_tail = 0
    for g in range(1, 28):
        idx = base_idx - (25 if g > 26 else g - 1)
        thresh = ml - g
        if o_max >= thresh:
            tot += row[idx]
        else:
            if thresh >= 1 and not ((nf_mask >> (g - 1)) & 1):
                f_tail += 1
            if f_tail > 0:
                tot += row[idx] - row[idx - f_tail]
    return tot, row[base_idx]


def build_term_table(p_R, q_R, M_max, E_shift):
    """Precompute exact integer table term_int[o][a + E_shift] = D_all * z0^o * (1+z0)^a."""
    n_p = M_max + E_shift + 5
    p_pow = [1] * n_p
    pq_pow = [1] * n_p
    for i in range(1, n_p):
        p_pow[i] = p_pow[i - 1] * p_R
        pq_pow[i] = pq_pow[i - 1] * (p_R + q_R)
    q_pow = [1, q_R, q_R * q_R, q_R**3]
    # Include o = 0, 1, 2, 3 (so z0 * exact_filtered_tail just reads o + 1 directly!)
    # Common denominator D_all = p^(M_max + 3) * (p + q)^E_shift
    D_all = (p_R ** (M_max + 3)) * ((p_R + q_R) ** E_shift)
    term_int = []
    for o in range(4):
        qo = q_pow[o]
        row = [0] * (M_max + E_shift + 2)
        for idx in range(M_max + E_shift + 2):
            a = idx - E_shift
            ep = M_max + 3 - o - a
            if ep >= 0:
                row[idx] = qo * p_pow[ep] * pq_pow[idx]
        term_int.append(row)
    return D_all, term_int


def certify_lower_bound():
    M_e, M_l = core_bound()
    z0 = 1 / R
    opz = 1 + z0
    p_R, q_R = R.numerator, R.denominator
    check(z0 == F(q_R, p_R) and opz == F(p_R + q_R, p_R), "R fraction identity")

    # Verify exact single-block & first-block geometric-series identities
    for k in range(51):
        row_sum = (
            z0
            + z0 * z0 * sum(opz**j for j in range(k + 1))
            + z0 * z0 * (opz**k) * z0 / (1 - z0)
        )
        check(row_sum == z0 * (opz**k) / (1 - z0), f"single-block identity failed at k={k}")
    for rg in range(26):
        first_sum = 1 + sum(z0 * (opz**j) for j in range(rg + 1)) + (opz**rg) * (z0 * z0) / (1 - z0)
        check(first_sum == (opz**rg) / (1 - z0), f"first-block identity failed at rg={rg}")

    # Exact factorized segment bound: B_0(g, d) = E(g) * B_out[d]
    F25 = opz**25
    B_out = [F(0)] + [
        (F25 / (1 - z0)) * (M_e + (opz ** max(0, 26 - d)) * (M_l + z0))
        for d in range(1, 28)
    ]
    E_gap = [F(0)] + [opz ** (-min(25, g - 1)) for g in range(1, 28)]

    reached, spans, values, radius, conflict_dist, regions, offsets_by_d, all_offsets = lenses()
    M_max = max(spans.values()) + 5
    E_shift = 55  # covers min exponent -25 - 27 = -52
    D_all, term_int = build_term_table(p_R, q_R, M_max, E_shift)
    term_int_z0 = term_int[1:]  # shifting o -> o + 1 multiplies every entry by z0 exactly

    # Exact scaled unfiltered tail_num[ml] over D_all (with z0 prefactor included when used)
    tail_frac = [F(0)] * (M_max + 1)
    for ml in range(1, M_max + 1):
        if ml > 28:
            tail_frac[ml] = tail_frac[ml - 1] * opz
        else:
            s_val = sum(E_gap[g] * (opz ** (ml - 1)) for g in range(ml, 28))
            if ml > 1:
                s_val += sum(
                    E_gap[g] * (opz ** (ml - 1) - opz ** (ml - g - 1))
                    for g in range(1, min(ml, 28))
                )
            tail_frac[ml] = s_val

    # Precompute scaled z0 * tail_frac[ml] and E_gap[d] as exact integers over D_all
    ztail_num = [0] * (M_max + 1)
    zend_num = [0] * (M_max + 1)
    for ml in range(1, M_max + 1):
        t_unfilt, e_unfilt = exact_filtered_tail_scaled(ml, 0, [], -999, -999, term_int_z0, E_shift)
        ztail_num[ml] = t_unfilt
        zend_num[ml] = e_unfilt
    # Spot-check ztail_num and zend_num against exact Fraction formulas
    for ml in (1, 2, 5, 15, 28, 40, M_max):
        check(F(ztail_num[ml], D_all) == z0 * tail_frac[ml], f"ztail mismatch at ml={ml}")
        check(F(zend_num[ml], D_all) == z0 * (opz ** (ml - 1)), f"zend mismatch at ml={ml}")

    ef_num = [0] * 28
    for d in range(1, 28):
        ef_num[d] = term_int[0][E_shift - min(25, d - 1)]
        check(F(ef_num[d], D_all) == E_gap[d], f"E_gap mismatch at d={d}")

    # Lower-bound table of powers of a0 = 1001/1000 for exact integer cost assignment
    a0 = F(1001, 1000)
    scale0 = 10**25
    powers = [scale0]
    for _ in range(195000):
        powers.append(powers[-1] * 1001 // 1000)

    def assign_cost(need_rat):
        idx = bisect_left(powers, ceilrat(scale0 * need_rat))
        check(idx < len(powers) and F(powers[idx], scale0) >= need_rat, "power table too short")
        return idx

    Z_B = sum(F(1, 1) / values[v] for v in reached)
    costs = {}
    separation = {}
    max_end_ratio = F(0)

    for v in reached:
        n = spans[v]
        high = max(all_offsets[v])
        empty_set = {ij[0] + 27 * ij[1] for ij in regions[v]}
        empty_list = list(empty_set)
        e0, e1 = 0, v[0] + 27 * v[1]
        min_b_allowed = max(1, (3 * n) // 10)  # min_sep_frac = 0.3

        weight_v = F(0)
        end_weight_v = F(0)
        sep_v = 10**9

        for d, rset in offsets_by_d[v].items():
            low_d = min(rset)
            b_start = max(min_b_allowed, high - low_d + 1)
            best_num = ef_num[d] if d >= b_start else ztail_num[b_start - d]
            best_end = D_all if d >= b_start else zend_num[b_start - d]
            bound_num = 0
            bound_end = 0
            cut_b = b_start

            for r in sorted(rset):
                b = max(min_b_allowed, high - r + 1)
                sh_num = ef_num[d] if d >= b else ztail_num[b - d]
                sh_end = D_all if d >= b else zend_num[b - d]
                if bound_num + sh_num < best_num:
                    best_num = bound_num + sh_num
                    best_end = bound_end + sh_end
                    cut_b = b
                if b == min_b_allowed:
                    break
                if (
                    r not in empty_set
                    and (r + d) not in empty_set
                    and not (r < e0 < r + d)
                    and not (r < e1 < r + d)
                ):
                    if d >= b:
                        ind_num = ef_num[d]
                        ind_end = D_all
                    else:
                        ind_num, ind_end = exact_filtered_tail_scaled(
                            b - d, r + d, empty_list, e0, e1, term_int_z0, E_shift
                        )
                    bound_num += ind_num
                    bound_end += ind_end
                if bound_num >= best_num:
                    break
            else:
                if bound_num < best_num:
                    best_num = bound_num
                    best_end = bound_end
                    cut_b = max(min_b_allowed, d)

            sep_v = min(sep_v, max(d, cut_b))
            weight_v += B_out[d] * F(best_num, D_all)
            end_weight_v += B_out[d] * F(best_end, D_all)

        check(weight_v > 0, f"zero normal window weight for {v}")
        max_end_ratio = max(max_end_ratio, end_weight_v / weight_v)
        separation[v] = sep_v
        need = weight_v * Z_B * values[v]
        costs[v] = assign_cost(need)

    T_star = sum(F(costs[v], 1) / values[v] for v in reached)
    max_cost = max(costs.values())
    rate = max(ceilrat(F(costs[v], separation[v])) for v in reached)
    budget = (conflict_dist + 2 * radius) * rate + max_cost

    log(
        "costs", min(costs.values()), max_cost,
        "T_ceil", ceilrat(T_star),
        "rate", rate, "budget", budget,
        "T/budget", T_star // budget,
        "C_last_ceil", ceilrat(max_end_ratio),
    )

    # Choose K_indep = floor(T_star / budget) - 1 so budget * K_indep < T_star strictly
    K_indep = int(T_star // budget) - 1
    check(K_indep >= 100 and budget * K_indep < T_star, "conflict budget too large")
    N = ceilrat(T_star * F(K_indep, K_indep - 1)) + max_cost + 1
    check(F(1, N - max_cost) < F(K_indep - 1, K_indep) / T_star, "independent-set margin failed")

    # Find largest exact rational gamma = G_num / 1000 with R^1000 * a0^G_num < C^1000
    # R = 3.92, C = 4.00253176, a0 = 1001/1000 -> G_num = 20845
    G_num = 20845
    check(1 < R < C < L < U, "ordering 1 < R < C < L < U failed")
    check(R**1000 * (a0**G_num) < C**1000, "low-cost tail exponential check failed")
    check((L / C) ** 1000 < (1 + F(1, N)) ** G_num, "final lower-bound inequality failed")
    check(L > F("4.002531820075"), "L must strictly beat PR #1311 (4.002531820075)")

    log("N", N, "K_indep", K_indep, "certified_L", L_TEXT)
    return L, U


# ---------------------------------------------------------------------------
# 5. Independent exact finite self-checks (bridges, exact_tail, W=5 sparse row)
# ---------------------------------------------------------------------------

def self_checks():
    # (a) Exhaustive brute-force check of bridges_general with i < 0, i > x, and x = 0
    fill = bridges_general(H=11)
    w_cell = F(L_CAP_NUM, L_CAP_DEN)

    def brute_bridge(x, y, interior):
        pts = list(interior | {(0, 0), (x, y)})
        idx = {p: k for k, p in enumerate(pts)}
        n = len(pts)
        i0, i1 = idx[(0, 0)], idx[(x, y)]
        adj = [[] for _ in range(n)]
        for k, (px, py) in enumerate(pts):
            for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                if (px + dx, py + dy) in idx:
                    adj[k].append(idx[(px + dx, py + dy)])
        tot = F(0)
        for mask in range(1 << n):
            if not ((mask >> i0) & 1) or not ((mask >> i1) & 1):
                continue
            vis = 1 << i0
            q = [i0]
            while q:
                u = q.pop()
                for v in adj[u]:
                    if ((mask >> v) & 1) and not ((vis >> v) & 1):
                        vis |= 1 << v
                        q.append(v)
            if vis == mask:
                tot += w_cell ** (mask.bit_count() - 1)
        return tot

    for (x, y, interior) in (
        (1, 1, {(-1, 0), (-1, 1), (0, 1), (1, 0), (2, 0), (2, 1), (1, -1), (0, -1)}),
        (0, 3, {(-1, 1), (-1, 2), (0, 1), (0, 2), (1, 1), (1, 2)}),
        (2, 0, {(-1, 0), (0, 1), (1, 0), (1, 1), (2, 1), (3, 0)}),
        (1, 5, {(0, 1), (0, 2), (0, 3), (0, 4), (1, 1), (1, 2), (1, 3), (1, 4)}),
    ):
        exact_v = brute_bridge(x, y, interior)
        dp_v = fill(x, y, interior)
        check(F(0) < dp_v <= exact_v, f"bridges_general upper violation on ({x},{y})")
        check(exact_v - dp_v < F(1, 10**11), f"bridges_general precision mismatch on ({x},{y})")

    # (b) Exhaustive brute-force check of exact_filtered_tail_scaled over all 2^(ml-1) words
    p_R, q_R = R.numerator, R.denominator
    z0 = F(q_R, p_R)
    opz = 1 + z0
    E_gap = [F(0)] + [opz ** (-min(25, g - 1)) for g in range(1, 28)]
    M_t, E_s = 20, 55
    D_t, term_t = build_term_table(p_R, q_R, M_t, E_s)

    for ml, empty_l, e0, e1 in (
        (10, [2, 5, 8], 3, 7),
        (12, [1, 4, 9, 10, 11], -5, 6),
        (9, [7, 8], -1, -2),
    ):
        got_num, got_end = exact_filtered_tail_scaled(ml, 0, empty_l, e0, e1, term_t, E_s)
        brute_tot = F(0)
        brute_end = F(0)
        e_set = set(empty_l)
        o_set = {p for p in (e0, e1) if 0 < p < ml}
        for mask in range(1 << (ml - 1)):
            ok = True
            last_occ = 0
            cnt = 0
            for pos in range(1, ml):
                bit = (mask >> (pos - 1)) & 1
                if pos in e_set and bit:
                    ok = False
                    break
                if pos in o_set and not bit:
                    ok = False
                    break
                if bit:
                    cnt += 1
                    last_occ = pos
            if not ok:
                continue
            w_word = z0**cnt
            brute_end += w_word
            for g in range(1, 28):
                if last_occ + g >= ml:
                    brute_tot += E_gap[g] * w_word
        check(F(got_num, D_t) == brute_tot, f"exact_tail brute mismatch at ml={ml}")
        check(F(got_end, D_t) == brute_end, f"exact_tail end brute mismatch at ml={ml}")

    # (c) Exhaustive check of two-sided sparse row transfer on width W=5 (w=3, K=2) up to n=7
    W_s, w_s, K_s = 5, 3, 2
    R_s = F(9, 2)
    z_s = 1 / R_s
    opz_s = 1 + z_s
    ly_s, sk_s, lw_s, lp_s = row_graph(w_s)
    fee_s = 10**6
    Me_s = certify_row_system(w_s, ly_s, sk_s, lw_s, lp_s, R_s, fee_s, k0_val=0, early_val=fee_s)
    Ml_s = certify_row_system(w_s, ly_s, sk_s, lw_s, lp_s, R_s, fee_s, k0_val=ceilrat(fee_s / (1 - z_s)), early_val=0)

    steps = (-W_s, -1, 1, W_s)
    step_vecs = ((-W_s, (0, -1)), (-1, (-1, 0)), (1, (1, 0)), (W_s, (0, 1)))
    levels = {1: {frozenset([0])}}
    for n in range(2, 8):
        nxt_s = set()
        for s in levels[n - 1]:
            for u in s:
                for st in steps:
                    v = u + st
                    if v not in s:
                        s2 = s | {v}
                        mn = min(s2)
                        nxt_s.add(frozenset(x - mn for x in s2))
        levels[n] = nxt_s
    segs_by_gd = {}
    for n in range(1, 8):
        for s in levels[n]:
            coords = {0: (0, 0)}
            q = deque([0])
            while q:
                u = q.popleft()
                ux, uy = coords[u]
                for st, (dx, dy) in step_vecs:
                    v = u + st
                    if v in s and v not in coords:
                        coords[v] = (ux + dx, uy + dy)
                        q.append(v)
            arr = sorted(s)
            cuts = [-1]
            for i in range(len(arr) - 1):
                if coords[arr[i]][1] != coords[arr[i + 1]][1] and arr[i + 1] - arr[i] <= K_s:
                    cuts.append(i)
            cuts.append(len(arr) - 1)
            for ci in range(len(cuts) - 1):
                lo_i, hi_i = cuts[ci] + 1, cuts[ci + 1]
                g = 1 if lo_i == 0 else min(W_s, arr[lo_i] - arr[lo_i - 1])
                d = 1 if hi_i == len(arr) - 1 else min(W_s, arr[hi_i + 1] - arr[hi_i])
                seg = tuple(x - arr[lo_i] for x in arr[lo_i : hi_i + 1])
                segs_by_gd.setdefault((g, d), set()).add(seg)
    for (g, d), segs in segs_by_gd.items():
        emp = sum(z_s ** len(seg) for seg in segs)
        r_g, r_d = max(0, W_s - 1 - g), max(0, W_s - 1 - d)
        bnd = (opz_s**r_g / (1 - z_s)) * (Me_s + (opz_s**r_d) * (Ml_s + z_s))
        check(emp <= bnd, f"W=5 segment bound violation at (g={g}, d={d})")

    # (d) Check canonical H+ conflict equivalence & doubled-projection reconstruction
    # on explicit W=27 cylinder animals (including negative-x fillings and multiple witnesses).
    W27 = 27
    svecs27 = ((-W27, (0, -1)), (-1, (-1, 0)), (1, (1, 0)), (W27, (0, 1)))

    def lift27(s_set):
        mn = min(s_set)
        coords = {mn: (0, 0)}
        q = deque([mn])
        while q:
            u = q.popleft()
            ux, uy = coords[u]
            for st, (dx, dy) in svecs27:
                v = u + st
                if v in s_set and v not in coords:
                    coords[v] = (ux + dx, uy + dy)
                    q.append(v)
        check(len(coords) == len(s_set), "W=27 test set not connected")
        return coords

    test_D = {(-1, 1), (0, 1), (1, 1)}
    test_v = (0, 2)
    test_fills = [
        {(0, 1), (0, 2)},
        {(0, 1), (-1, 1), (0, 2)},
        {(0, 1), (1, 1), (0, 2)},
        {(-1, 1), (0, 1), (1, 1), (0, 2)},
    ]
    # Real W=27 cylinder animal wrapping once so (0, (0,2)) is a conflict with f(test_D)={26,27,28} empty
    s_wrap = set(range(0, 26)) | {52, 53, 54}
    # Second animal with TWO simultaneous witnesses at s=0 and s=300 (separated by > 224):
    # bridge 54 -> 81 -> ... -> 270 -> 271 -> 272 -> 273 -> 300 cleanly into the second copy
    s_two = set(s_wrap) | set(range(54, 271, 27)) | {271, 272, 273} | {u + 300 for u in s_wrap}
    reconstructed_count = 0
    for s_case, witness_starts in ((s_wrap, [0]), (s_two, [0, 300])):
        coords = lift27(s_case)
        plane = set(coords.values())
        # Verify canonical conflict equivalence on pairs
        for a in witness_starts:
            b = a + 54
            for cand_v in ((0, 2), (0, -2)):
                if a + cand_v[0] + W27 * cand_v[1] in s_case:
                    b2 = a + cand_v[0] + W27 * cand_v[1]
                    c1 = (coords[b2][0] - coords[a][0], coords[b2][1] - coords[a][1]) != cand_v
                    cv, fl = canon(*cand_v)
                    sa, sb = (b2, a) if fl else (a, b2)
                    c2 = (coords[sb][0] - coords[sa][0], coords[sb][1] - coords[sa][1]) != cv
                    check(c1 == c2, "canonical conflict equivalence failed")
        for tf in test_fills:
            out_cells = set(plane)
            for ws in witness_starts:
                check(all((ws + dx + W27 * dy) not in s_case for dx, dy in test_D), "test_D not empty")
                ax, ay = coords[ws]
                check(coords[ws + 54] != (ax, ay + 2), "expected conflict absent")
                for dx, dy in tf:
                    cell = (ax + dx, ay + dy)
                    check(cell not in out_cells, "test filling collided")
                    out_cells.add(cell)
            pmap = {}
            for cx, cy in out_cells:
                pmap.setdefault(cx + W27 * cy, []).append((cx, cy))
            doubled = sorted(u for u, lst in pmap.items() if len(lst) == 2)
            check(
                doubled == sorted(ws + 54 for ws in witness_starts)
                and all(len(lst) <= 2 for lst in pmap.values()),
                "doubled projections mismatch",
            )
            # Reconstruct original lift in increasing order of doubled projection
            rem = set(out_cells)
            for t_dbl in doubled:
                s_rec = t_dbl - (test_v[0] + W27 * test_v[1])
                base_cells = [(cx, cy) for (cx, cy) in rem if cx + W27 * cy == s_rec]
                check(len(base_cells) == 1, "base cell not unique during reconstruction")
                bx, by = base_cells[0]
                excl_proj = {s_rec + dx + W27 * dy for dx, dy in test_D}
                rem = {
                    (cx, cy)
                    for (cx, cy) in rem
                    if (cx, cy) != (bx + test_v[0], by + test_v[1])
                    and (cx + W27 * cy) not in excl_proj
                }
            check(rem == plane, "reconstruction failed to recover original lift")
            reconstructed_count += 1
    check(reconstructed_count == 8, "unexpected reconstruction check count")
    log(
        "self_checks passed (bridges brute, exact_tail brute, W=5 sparse row brute,"
        f" W=27 canon+reconstruct x{reconstructed_count})"
    )


def main():
    self_checks()
    lo, hi = certify_lower_bound()
    out = {"interval": [L_TEXT, "4.5238"]}
    check(F(out["interval"][0]) == lo and F(out["interval"][1]) == hi, "output endpoint mismatch")
    print(json.dumps(out))


if __name__ == "__main__":
    main()
