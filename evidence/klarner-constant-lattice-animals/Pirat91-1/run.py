#!/usr/bin/env python3
"""Certified lower bound for Klarner's constant (fixed square-lattice animals).

Certifies lambda >= L (strictly above 4.002531937, nearly tripling the certified gap
L - C above Barequet-Rote-Shalah's C = 4.00253176 compared to PR #1311's 4.002531820075)
in pure exact integer and rational arithmetic (zero floating-point operations anywhere),
paired with the published upper bound U = 4.5238 (Vuong Bui, arXiv:2511.00461, 2026).

External published inputs:
  - Width-27 twisted-cylinder lower bound limsup c_n^(1/n) >= C = 4.00253176
    (Barequet, Rote, and Shalah, ESA 2015 / CACM 2016; Mira Shalah PhD thesis,
    Sec. 3.2.4, pp. 29-30).
  - Upper endpoint U = 4.5238 (Vuong Bui, arXiv:2511.00461, 2026).

Builds directly on PR #1311 (justinehler-1), PR #971 (mrcoven94-17), PR #503 (Nyovelt-1),
PR #478 (mrcoven94-2), and PR #400 (TheBeems-2), keeping the identical two-sided sparse
row-transfer segment bound (w = 14, R = 3.91975) and 56-pair / 95-type canonical H+ lens
descent, and introducing the Generalized Collision-Bridge Filling Theorem:

  For any witness conflict (s, v) with P_{s+f(v)} != P_s + v and f injective on
  D(v) U {(0,0), v}, choose a deterministic collision point u* in D(v) U {(0,0), v},
  attach a connected piece F_1 (containing (0,0) and u*) to P_s and a SECOND connected
  piece G_2 (containing v and u*) to P_{s+f(v)} shifted by -v, subject to
  F_1 cap G_2 cap D_gt = empty where D_gt = {u in D(v) : f(u) > f(u*)}.
  Injectivity of f and the conflict condition P_{s+f(v)} != P_s + v guarantee that the
  added cell sets C_1 and C_2 are pairwise disjoint from each other and from S_tilde
  (even when F_1 and G_2 overlap freely on D_le = {u in D(v) : f(u) <= f(u*)}!), and
  that s + f(u*) is the unique maximum doubled projection in the witness footprint.
  Decoding in strictly DECREASING order of doubled projection recovers S_tilde and every
  (F_1, G_2) uniquely up to arbitrary Z^2 translation without adding any decoding tags.
  An exact disjoint partition D_gt = P U A_rest U B_rest summed over all 2^|P| subsets
  of P via column-tree batched transfer DP (with automatic x-reflection) triples the
  effective filling weight B_v across the witness table.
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

for _var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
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
L_TEXT = "4.002531937922"
L = F(L_TEXT)
R = F("3.91975")  # 15679 / 4000
L_CAP_NUM = 500000
L_CAP_DEN = 2001266  # 2001266 / 500000 = 4.002532 >= L


# ---------------------------------------------------------------------------
# 1. Packed frontier geometry (adapted from PR #400 / PR #971 / PR #1311)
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
# 2. Two-sided sparse row transfer (from PR #1311, exact int64 supersolution)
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

    last = np.zeros(len(layers[-1][0]) + 1, np.int64)
    totals = np.zeros(len(layers[0][0]) + 1, np.int64)
    warmup = 60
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
            for _ in range(40):
                out_p, nxt_p, _ = update(last, totals)
                if bool((out_p <= last).all() and (nxt_p <= totals).all()):
                    last, totals = out_p, nxt_p
                    break
                last, totals = out_p, nxt_p
            break
        last, totals = out, nxt

    a0, a1, first_all = update(last, totals)
    check(
        bool((a0 <= last).all() and (a1 <= totals).all() and (last >= 0).all() and (totals >= 0).all()),
        "row supersolution check failed",
    )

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
    fee = 10**5
    M_e = certify_row_system(w, layers, skips, low_wired, low_pop, R, fee, k0_val=0, early_val=fee)
    k0_long = ceilrat(fee / (1 - z0))
    M_l = certify_row_system(w, layers, skips, low_wired, low_pop, R, fee, k0_val=k0_long, early_val=0)
    log("certified M_e", ceilrat(M_e), "M_l", ceilrat(M_l))
    return M_e, M_l


# ---------------------------------------------------------------------------
# 3. Generalized Collision-Bridge DP (column-tree batched, exact int64)
# ---------------------------------------------------------------------------

_GEOM_CACHE = {}


def get_geom(H):
    """Build and cache packed frontier strip geometry for height H in 4..10."""
    check(4 <= H <= 10 and L <= F(L_CAP_DEN, L_CAP_NUM), "invalid H or L exceeds cap")
    if H not in _GEOM_CACHE:
        S = 1 << 45
        layers_b = []
        first = None
        for j, (old, new, arcs) in enumerate(geometry(H)):
            if j == 0:
                first = old
            rows = [0, 1] if j == 0 else [H - 2, H - 1] if j == H - 3 else [j + 1]
            opts = []
            for o, arc in enumerate(arcs):
                bits = sum(1 << r for r in rows if o & (2 if r in (1, H - 2) else 1))
                opts.append((bits, arc))
            layers_b.append((len(new), opts))
        low_nib = np.zeros(len(first), dtype=np.uint64)
        for r in range(H):
            nib = (first >> _U(4 * r)) & _U(15)
            low_nib = np.where((low_nib == 0) & (nib != 0), nib, low_nib)
        all_ones = _U((16**H - 1) // 15)
        one_comp = (first != 0) & (((_same(first, low_nib) | _same(first, _U(0))) & all_ones) == all_ones)
        _GEOM_CACHE[H] = (S, layers_b, first, one_comp)
    return _GEOM_CACHE[H]


def conn_dp_batch(base_req, anchor, base_free, P_list, req_mode=True):
    """Exact rational lower bound on sum_{F} L^{-|F \\ {anchor}|} over connected Z^2
    subsets F for every mask in 0..(1 << len(P_list)) - 1 simultaneously via column-tree
    branching (with automatic x-reflection to place P_list near max_x):
      - req_mode=True:  bit i = 1 requires P_list[i] in F; bit i = 0 forbids P_list[i].
      - req_mode=False: bit i = 1 forbids P_list[i]; bit i = 0 allows P_list[i] in F.
    Every cell payment rounds DOWN via integer floor division by L_CAP_DEN / L_CAP_NUM >= L.
    """
    check(anchor in base_req and len(base_req) >= 1, "invalid anchor/base_req")
    P_set = set(P_list)
    check(len(P_set) == len(P_list) and not (P_set & base_req) and not (P_set & base_free), "overlapping P_list")
    pts = base_free | base_req | P_set
    min_x = min(q[0] for q in pts)
    max_x = max(q[0] for q in pts)
    min_y = min(q[1] for q in pts)
    max_y = max(q[1] for q in pts)
    check(max_x - min_x <= 26, f"x-span > 26: {min_x}..{max_x}")
    H = max(4, max_y - min_y + 1)
    check(H <= 10, f"y-span > 10: {min_y}..{max_y}")

    # Reflect x -> -x whenever P_list sits closer to min_x than max_x (preserves connectivity & weights)
    if P_list:
        p_min = min(q[0] for q in P_list)
        p_max = max(q[0] for q in P_list)
        if (max_x - p_min) > (p_max - min_x):
            base_req = {(-x, y) for (x, y) in base_req}
            anchor = (-anchor[0], anchor[1])
            base_free = {(-x, y) for (x, y) in base_free}
            P_list = [(-x, y) for (x, y) in P_list]
            min_x, max_x = -max_x, -min_x

    S, layers_b, first, one_comp = get_geom(H)
    shift = -min_y

    p_by_col = {}
    for idx_p, (px, py) in enumerate(P_list):
        p_by_col.setdefault(px, []).append((idx_p, py))
    base_yes = {i: sum(1 << (jj + shift) for (ii, jj) in base_req if ii == i) for i in range(min_x, max_x + 1)}
    base_fr = {i: sum(1 << (jj + shift) for (ii, jj) in base_free if ii == i) for i in range(min_x, max_x + 1)}
    req_min_x_base = min(q[0] for q in base_req)
    req_max_x_base = max(q[0] for q in base_req)

    def step_col(a, i, yes_i, free_i, allow_reseed):
        pay_exclude = (1 << (anchor[1] + shift)) if anchor[0] == i else 0
        if allow_reseed:
            a = a.copy()
            a[0] = S
        ended_i = 0
        for n_l, opts in layers_b:
            out = np.zeros(n_l + 2, np.int64)
            mask_l = 0
            for bits, _ in opts:
                mask_l |= bits
            check(int(a.max()) < 2**53 and int(a.min()) >= 0, "conn_dp range overflow")
            check(len(a) + int((a >> 16).sum()) < 2**44, "conn_dp mass overflow")
            for bits, arc in opts:
                if bits & ~(yes_i | free_i) or (yes_i & mask_l) & ~bits:
                    continue
                b0 = a[:-2]
                for _ in range((bits & ~pay_exclude).bit_count()):
                    b0 = (b0 // L_CAP_DEN) * L_CAP_NUM + (b0 % L_CAP_DEN) * L_CAP_NUM // L_CAP_DEN
                np.add.at(out, arc, b0)
            ended_i += int(out[-1])
            out[-2:] = 0
            a = out
        return a, ended_i

    results = {}

    def dfs(i, a, mask_so_far, rmin, rmax, ended_hist):
        if i > max_x:
            tot = sum(val for (ci, val) in ended_hist if ci > rmax)
            tot += sum(map(int, a[:-2][one_comp]))
            results[mask_so_far] = F(tot, S)
            return
        pts_i = p_by_col.get(i)
        if not pts_i:
            a2, e_i = step_col(a, i, base_yes[i], base_fr[i], i <= rmin)
            eh2 = ended_hist + ((i, e_i),) if (e_i and i > req_max_x_base) else ended_hist
            dfs(i + 1, a2, mask_so_far, rmin, rmax, eh2)
        else:
            c_i = len(pts_i)
            for sub in range(1 << c_i):
                m2 = mask_so_far
                yes_i = base_yes[i]
                free_i = base_fr[i]
                rmin2, rmax2 = rmin, rmax
                for b_idx, (idx_p, py) in enumerate(pts_i):
                    bit = (sub >> b_idx) & 1
                    if bit:
                        m2 |= 1 << idx_p
                    if req_mode:
                        if bit:
                            yes_i |= 1 << (py + shift)
                            if i < rmin2:
                                rmin2 = i
                            if i > rmax2:
                                rmax2 = i
                    else:
                        if not bit:
                            free_i |= 1 << (py + shift)
                a2, e_i = step_col(a, i, yes_i, free_i, i <= rmin2)
                eh2 = ended_hist + ((i, e_i),) if (e_i and i > req_max_x_base) else ended_hist
                dfs(i + 1, a2, m2, rmin2, rmax2, eh2)

    a0 = np.zeros(len(first) + 2, np.int64)
    a0[0] = S
    dfs(min_x, a0, 0, req_min_x_base, req_max_x_base, ())
    return results


def eval_collision_bridge(v, D, ustar, mode, split_kind, k):
    """Certify an exact rational lower bound B_v on the sum of L^{-(|F1|-1) - (|G2|-1)}
    over valid dual filling pairs (F1, G2) with primary (maximum) doubled projection at
    s + f(u*), using an exact disjoint partition D_gt = P U A_rest U B_rest."""
    x, y = v
    ux, uy = ustar
    fu = ux + 27 * uy
    fv = x + 27 * y

    check(mode in ("v", "0", "2A", "2B"), f"unknown mode {mode}")
    if mode == "v":
        check(ustar == v, "mode v requires u* == v")
    elif mode == "0":
        check(ustar == (0, 0), "mode 0 requires u* == (0,0)")
    else:
        check(ustar in D, f"mode {mode} requires u* in D")

    D_le = {u for u in D if u[0] + 27 * u[1] <= fu}
    D_gt = D - D_le

    # Pin forced unique neighbors in D_gt directly to A_pin / B_pin (preserving disjointness)
    A_pin = set()
    B_pin = set()
    if mode in ("2A", "2B"):
        g2_pool = D | ({(0, 0)} if (mode == "2A" and 0 < fu) else set())
        nbs_v = [(x + dx, y + dy) for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)) if (x + dx, y + dy) in g2_pool]
        if len(nbs_v) == 1 and nbs_v[0] in D_gt:
            B_pin.add(nbs_v[0])
        f1_pool = D | ({v} if (mode == "2B" and fv < fu) else set())
        nbs_0 = [(dx, dy) for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)) if (dx, dy) in f1_pool]
        if len(nbs_0) == 1 and nbs_0[0] in D_gt and nbs_0[0] not in B_pin:
            A_pin.add(nbs_0[0])

    D_gt_free = D_gt - A_pin - B_pin
    if split_kind == "seam":
        P_list = sorted(
            D_gt_free,
            key=lambda u: (abs(u[0] - ux) + abs(u[1] - uy), abs(u[0] - ux), u[0] + 27 * u[1]),
        )[: min(k, len(D_gt_free))]
        rest = D_gt_free - set(P_list)
        A_rest = A_pin | {u for u in rest if u[0] < ux or (u[0] == ux and ux * 2 < x)}
        B_rest = B_pin | (rest - (A_rest - A_pin))
    elif split_kind == "A":
        P_list = sorted(
            D_gt_free,
            key=lambda u: (abs(u[0] - ux) + abs(u[1] - uy), u[0] + 27 * u[1]),
        )[: min(k, len(D_gt_free))]
        A_rest = A_pin | (D_gt_free - set(P_list))
        B_rest = B_pin
    elif split_kind == "B":
        P_list = sorted(
            D_gt_free,
            key=lambda u: (abs(u[0] - ux) + abs(u[1] - uy), u[0] + 27 * u[1]),
        )[: min(k, len(D_gt_free))]
        A_rest = A_pin
        B_rest = B_pin | (D_gt_free - set(P_list))
    else:
        raise RuntimeError(f"unknown split_kind {split_kind}")

    # Explicitly verify exact pairwise disjoint partition of D_gt
    P_set = set(P_list)
    check(
        not (P_set & A_rest)
        and not (P_set & B_rest)
        and not (A_rest & B_rest)
        and (P_set | A_rest | B_rest) == D_gt,
        f"invalid D_gt partition for {v}",
    )

    if mode in ("2A", "2B", "v"):
        req1 = {(0, 0), ustar}
        req2 = {v, ustar}
        extra1 = {v} if (mode == "v" or (mode == "2B" and fv < fu)) else set()
        extra2 = {(0, 0)} if (mode == "2A" and 0 < fu) else set()
        # Ensure at least one endpoint projection (s or s+fv) stays strictly undoubled
        check(not (v in extra1 and (0, 0) in extra2), "both endpoints allowed simultaneously")
        check(all(q[0] + 27 * q[1] <= fu for q in extra1 | extra2), "extra endpoint exceeds f(u*)")
        free1 = (D_le | A_rest | extra1) - req1
        free2 = (D_le | B_rest | extra2) - req2
        d1 = conn_dp_batch(req1, (0, 0), free1, P_list, req_mode=True)
        d2 = conn_dp_batch(req2, v, free2, P_list, req_mode=False)
        return sum(d1[m] * d2[m] for m in d1)
    else:
        # mode == '0': u* == (0,0), v not in F1, (0,0) in G2; branch on S = G2 cap P
        req1 = {(0, 0)}
        req2 = {v, (0, 0)}
        free1 = (D_le | A_rest) - req1
        free2 = (D_le | B_rest) - req2
        d2 = conn_dp_batch(req2, v, free2, P_list, req_mode=True)
        d1 = conn_dp_batch(req1, (0, 0), free1, P_list, req_mode=False)
        return sum(d1[m] * d2[m] for m in d1)


def canon(dx, dy):
    """Canonical representative in half-plane H+ = {(x, y): x > 0 or (x == 0 and y > 0)}."""
    if dx > 0 or (dx == 0 and dy > 0):
        return (dx, dy), False
    return (-dx, -dy), True


# Deterministic per-type Collision-Bridge specifications: v -> (u*, mode, split_kind, k)
CB_SPEC = {
    (1, 0)   : ((1, 0)  , 'v' , 'A'   ,  9),
    (0, 1)   : ((0, 1)  , 'v' , 'A'   ,  9),
    (0, 2)   : ((0, 1)  , '2A', 'seam',  9),
    (1, 1)   : ((1, 1)  , 'v' , 'A'   ,  9),
    (1, -1)  : ((1, -1) , 'v' , 'A'   ,  9),
    (1, 2)   : ((1, 2)  , 'v' , 'A'   ,  9),
    (1, -2)  : ((0, 0)  , '0' , 'B'   ,  9),
    (0, 3)   : ((0, 2)  , '2A', 'seam',  9),
    (2, 0)   : ((1, 0)  , '2A', 'seam',  9),
    (2, 1)   : ((2, 1)  , 'v' , 'A'   ,  9),
    (2, -1)  : ((1, 0)  , '2A', 'seam',  9),
    (3, 0)   : ((2, 0)  , '2A', 'seam',  9),
    (2, 2)   : ((2, 2)  , 'v' , 'A'   ,  9),
    (2, -2)  : ((0, 0)  , '0' , 'B'   ,  9),
    (3, 1)   : ((2, 1)  , '2A', 'seam',  9),
    (3, -1)  : ((1, 0)  , '2A', 'seam',  9),
    (1, 3)   : ((1, 2)  , '2A', 'seam',  9),
    (1, -3)  : ((0, -1) , '2B', 'seam',  9),
    (2, 3)   : ((2, 3)  , 'v' , 'A'   ,  9),
    (2, -3)  : ((1, -1) , '2B', 'seam',  9),
    (0, 4)   : ((0, 3)  , '2A', 'seam',  9),
    (4, 0)   : ((3, 0)  , '2A', 'A'   ,  9),
    (3, 2)   : ((3, 2)  , 'v' , 'A'   ,  9),
    (3, -2)  : ((1, 0)  , '2A', 'seam',  9),
    (1, 4)   : ((1, 3)  , '2A', 'seam',  9),
    (1, -4)  : ((0, -1) , '2B', 'seam',  9),
    (2, 4)   : ((2, 4)  , 'v' , 'A'   ,  9),
    (2, -4)  : ((1, -1) , '2B', 'seam',  9),
    (3, 3)   : ((3, 3)  , 'v' , 'A'   ,  9),
    (3, -3)  : ((1, -1) , '2B', 'seam',  9),
    (3, 4)   : ((3, 4)  , 'v' , 'A'   ,  9),
    (3, -4)  : ((1, -1) , '2B', 'seam',  9),
    (4, 1)   : ((3, 1)  , '2A', 'A'   ,  9),
    (4, -1)  : ((1, 0)  , '2A', 'seam',  9),
    (4, 2)   : ((3, 2)  , '2A', 'seam',  9),
    (4, -2)  : ((1, 0)  , '2A', 'seam',  9),
    (5, 0)   : ((3, 0)  , '2A', 'seam', 11),
    (4, 3)   : ((4, 3)  , 'v' , 'A'   ,  9),
    (4, -3)  : ((1, 0)  , '2A', 'seam',  9),
    (4, 4)   : ((4, 4)  , 'v' , 'A'   ,  9),
    (4, -4)  : ((2, -1) , '2B', 'seam', 11),
    (5, 1)   : ((4, 1)  , '2A', 'A'   ,  9),
    (5, -1)  : ((2, 0)  , '2A', 'seam',  9),
    (5, 2)   : ((4, 2)  , '2A', 'A'   ,  9),
    (5, -2)  : ((1, 0)  , '2A', 'seam',  9),
    (6, 0)   : ((4, 0)  , '2A', 'A'   , 11),
    (6, 1)   : ((5, 1)  , '2A', 'A'   ,  9),
    (6, -1)  : ((2, 0)  , '2A', 'seam',  9),
    (7, 0)   : ((5, 0)  , '2A', 'A'   , 11),
    (5, 3)   : ((4, 3)  , '2A', 'seam',  9),
    (5, -3)  : ((1, 0)  , '2A', 'seam',  9),
    (5, 4)   : ((5, 4)  , 'v' , 'A'   , 11),
    (5, -4)  : ((2, -1) , '2B', 'seam', 11),
    (6, 2)   : ((5, 2)  , '2A', 'A'   ,  9),
    (6, -2)  : ((2, 0)  , '2A', 'seam',  9),
    (6, 3)   : ((5, 3)  , '2A', 'seam',  9),
    (6, -3)  : ((1, 0)  , '2A', 'seam',  9),
    (7, 1)   : ((6, 1)  , '2A', 'A'   , 11),
    (7, -1)  : ((2, 0)  , '2A', 'seam', 11),
    (8, 0)   : ((6, 0)  , '2A', 'A'   , 13),
    (6, 4)   : ((6, 4)  , 'v' , 'A'   , 11),
    (6, -4)  : ((2, -1) , '2B', 'seam', 11),
    (7, 2)   : ((6, 2)  , '2A', 'A'   , 11),
    (7, -2)  : ((2, 0)  , '2A', 'seam', 11),
    (7, 3)   : ((6, 3)  , '2A', 'seam', 11),
    (7, -3)  : ((1, 0)  , '2A', 'seam', 11),
    (8, 1)   : ((7, 1)  , '2A', 'A'   , 11),
    (8, -1)  : ((2, 0)  , '2A', 'seam', 11),
    (9, 0)   : ((7, 0)  , '2A', 'A'   , 13),
    (7, 4)   : ((5, 3)  , '2A', 'seam', 11),
    (7, -4)  : ((2, -1) , '2B', 'seam', 11),
    (8, 2)   : ((7, 2)  , '2A', 'A'   , 11),
    (8, -2)  : ((2, 0)  , '2A', 'seam', 11),
    (9, 1)   : ((8, 1)  , '2A', 'A'   , 11),
    (9, -1)  : ((2, 0)  , '2A', 'seam', 11),
    (8, 3)   : ((7, 3)  , '2A', 'seam', 11),
    (8, -3)  : ((1, 0)  , '2A', 'seam', 11),
    (10, 0)  : ((8, 0)  , '2A', 'A'   , 13),
    (9, 2)   : ((8, 2)  , '2A', 'A'   , 11),
    (9, -2)  : ((2, 0)  , '2A', 'seam', 11),
    (10, 1)  : ((9, 1)  , '2A', 'A'   , 11),
    (10, -1) : ((2, 0)  , '2A', 'seam', 11),
    (11, 0)  : ((9, 0)  , '2A', 'A'   , 13),
    (9, 3)   : ((7, 3)  , '2A', 'seam', 11),
    (9, -3)  : ((2, 0)  , '2A', 'seam', 11),
    (10, 2)  : ((9, 2)  , '2A', 'seam', 11),
    (10, -2) : ((2, 0)  , '2A', 'seam', 11),
    (11, 1)  : ((10, 1) , '2A', 'A'   , 11),
    (11, -1) : ((2, 0)  , '2A', 'seam', 11),
    (11, 2)  : ((9, 2)  , '2A', 'A'   , 11),
    (11, -2) : ((2, 0)  , '2A', 'seam', 11),
    (12, 0)  : ((10, 0) , '2A', 'A'   , 13),
    (12, 1)  : ((11, 1) , '2A', 'seam', 11),
    (12, -1) : ((2, 0)  , '2A', 'seam', 11),
    (13, 0)  : ((11, 0) , '2A', 'A'   , 13),
}


def lenses():
    # Identical 56-pair / 95-type canonical H+ lens table as PR #1311
    table = [
        (1, 0, 34), (0, 1, 54), (0, 2, 29), (1, 1, 31), (1, 2, 25),
        (0, 3, 23), (2, 0, 24), (2, 1, 23), (3, 0, 22), (2, 2, 22),
        (3, 1, 21), (1, 3, 21), (2, 3, 20), (0, 4, 19), (4, 0, 19),
        (3, 2, 19), (1, 4, 17), (2, 4, 17), (3, 3, 18), (3, 4, 16),
        (4, 1, 18), (4, 2, 17), (5, 0, 17), (4, 3, 15), (4, 4, 14),
        (5, 1, 15), (5, 2, 14), (6, 0, 14), (6, 1, 13), (7, 0, 12),
        (5, 3, 13), (5, 4, 12), (6, 2, 12), (6, 3, 11), (7, 1, 11),
        (8, 0, 10), (6, 4, 10), (7, 2, 10), (7, 3, 9), (8, 1, 9),
        (9, 0, 8), (7, 4, 8), (8, 2, 8), (9, 1, 7), (8, 3, 7),
        (10, 0, 6), (9, 2, 6), (10, 1, 5), (11, 0, 4), (9, 3, 5),
        (10, 2, 4), (11, 1, 3), (11, 2, 2), (12, 0, 2), (12, 1, 1),
        (13, 0, 0),
    ]
    order_pairs = [(x, y) for x, y, _ in table]
    cap = {(x, y): c for x, y, c in table}
    check(all((d, 0) in cap for d in range(1, 14)), "missing horizontal short gap")
    check(len(set(order_pairs)) == len(order_pairs), "duplicate type in table")

    rank = {}
    types = []
    for idx, (x, y) in enumerate(order_pairs):
        check(0 <= x <= 13 and 0 <= y <= 4 and (x > 0 or y > 0), "invalid lens type")
        if x == 0 or y == 0:
            types.append((x, y))
            rank[(x, y)] = idx
        else:
            types.append((x, y))
            types.append((x, -y))
            rank[(x, y)] = idx
            rank[(x, -y)] = idx

    regions = {}
    for idx, (x, y) in enumerate(order_pairs):
        min_j = -((8 - y) // 2)
        max_j = min_j + 8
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
        pts = interior | {(0, 0), (x, y)}
        projs = [px + 27 * py for px, py in pts]
        check(len(projs) == len(set(projs)), f"projection collision in D({x},{y})")
        regions[(x, y)] = interior
        if x > 0 and y > 0:
            neg_int = {(i, -j) for (i, j) in interior}
            neg_pts = neg_int | {(0, 0), (x, -y)}
            neg_projs = [px + 27 * py for px, py in neg_pts]
            check(len(neg_projs) == len(set(neg_projs)), f"projection collision in D({x},{-y})")
            regions[(x, -y)] = neg_int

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
    check(set(reached) == set(CB_SPEC.keys()), "CB_SPEC key mismatch")

    # Compute exact Collision-Bridge lower bounds B_v for all 95 reached witness types
    values = {}
    for v in reached:
        ustar, mode, split_kind, k = CB_SPEC[v]
        bv = eval_collision_bridge(v, regions[v], ustar, mode, split_kind, k)
        check(bv > 0, f"zero collision-bridge sum for {v}")
        values[v] = bv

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
    n_p = M_max + E_shift + 5
    p_pow = [1] * n_p
    pq_pow = [1] * n_p
    for i in range(1, n_p):
        p_pow[i] = p_pow[i - 1] * p_R
        pq_pow[i] = pq_pow[i - 1] * (p_R + q_R)
    q_pow = [1, q_R, q_R * q_R, q_R**3]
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

    F25 = opz**25
    B_out = [F(0)] + [
        (F25 / (1 - z0)) * (M_e + (opz ** max(0, 26 - d)) * (M_l + z0))
        for d in range(1, 28)
    ]
    E_gap = [F(0)] + [opz ** (-min(25, g - 1)) for g in range(1, 28)]

    reached, spans, values, radius, conflict_dist, regions, offsets_by_d, all_offsets = lenses()
    M_max = max(spans.values()) + 5
    E_shift = 55
    D_all, term_int = build_term_table(p_R, q_R, M_max, E_shift)
    term_int_z0 = term_int[1:]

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

    ztail_num = [0] * (M_max + 1)
    zend_num = [0] * (M_max + 1)
    for ml in range(1, M_max + 1):
        t_unfilt, e_unfilt = exact_filtered_tail_scaled(ml, 0, [], -999, -999, term_int_z0, E_shift)
        ztail_num[ml] = t_unfilt
        zend_num[ml] = e_unfilt
    for ml in (1, 2, 5, 15, 28, 40, M_max):
        check(F(ztail_num[ml], D_all) == z0 * tail_frac[ml], f"ztail mismatch at ml={ml}")
        check(F(zend_num[ml], D_all) == z0 * (opz ** (ml - 1)), f"zend mismatch at ml={ml}")

    ef_num = [0] * 28
    for d in range(1, 28):
        ef_num[d] = term_int[0][E_shift - min(25, d - 1)]
        check(F(ef_num[d], D_all) == E_gap[d], f"E_gap mismatch at d={d}")

    a0 = F(501, 500)
    scale0 = 10**20
    powers = [scale0]
    for _ in range(95000):
        powers.append(powers[-1] * 501 // 500)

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
        min_b_allowed = max(1, (3 * n) // 10)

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

    K_indep = int(T_star // budget) - 1
    check(K_indep >= 100 and budget * K_indep < T_star, "conflict budget too large")
    N = ceilrat(T_star * F(K_indep, K_indep - 1)) + max_cost + 1
    check(F(1, N - max_cost) < F(K_indep - 1, K_indep) / T_star, "independent-set margin failed")

    G_num = 10460
    check(1 < R < C < L < U, "ordering 1 < R < C < L < U failed")
    check(R**1000 * (a0**G_num) < C**1000, "low-cost tail exponential check failed")
    check((L / C) ** 1000 < (1 + F(1, N)) ** G_num, "final lower-bound inequality failed")
    check(L > F("4.002531820075"), "L must strictly beat PR #1311 (4.002531820075)")

    log("N", N, "K_indep", K_indep, "certified_L", L_TEXT)
    return L, U


# ---------------------------------------------------------------------------
# 5. Independent exact finite self-checks
# ---------------------------------------------------------------------------

def self_checks():
    w_cell = F(L_CAP_NUM, L_CAP_DEN)

    def all_conn(required, free_set):
        pts = list(free_set | required)
        idx = {q: k for k, q in enumerate(pts)}
        n = len(pts)
        req_idx = [idx[q] for q in required]
        adj = [[] for _ in range(n)]
        for k, (px, py) in enumerate(pts):
            for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                if (px + dx, py + dy) in idx:
                    adj[k].append(idx[(px + dx, py + dy)])
        res = []
        for mask in range(1 << n):
            if any(not ((mask >> r) & 1) for r in req_idx):
                continue
            vis = 1 << req_idx[0]
            q = [req_idx[0]]
            while q:
                u = q.pop()
                for nb in adj[u]:
                    if ((mask >> nb) & 1) and not ((vis >> nb) & 1):
                        vis |= 1 << nb
                        q.append(nb)
            if vis == mask:
                res.append(frozenset(pts[k] for k in range(n) if (mask >> k) & 1))
        return res

    # (a) Exhaustive brute-force check of conn_dp_batch (both req_mode and x-reflection!)
    for (req, anc, fr, plist) in (
        ({(0, 0), (2, 0)}, (0, 0), {(1, 0), (1, -1), (2, -1)}, [(1, 1), (2, 1)]),
        ({(0, 0), (3, 0)}, (3, 0), {(2, 0), (2, -1), (3, -1)}, [(1, 0), (1, 1)]),
        ({(1, 1)}, (1, 1), {(0, 1), (1, 0), (2, 1), (2, 0)}, [(0, 0), (1, 2)]),
    ):
        d_req = conn_dp_batch(req, anc, fr, plist, req_mode=True)
        d_all = conn_dp_batch(req, anc, fr, plist, req_mode=False)
        k_p = len(plist)
        for mask in range(1 << k_p):
            s_in = {plist[i] for i in range(k_p) if (mask >> i) & 1}
            s_out = set(plist) - s_in
            ex_req = sum(w_cell ** (len(s) - 1) for s in all_conn(req | s_in, fr))
            ex_all = sum(w_cell ** (len(s) - 1) for s in all_conn(req, fr | s_out))
            check(F(0) <= d_req[mask] <= ex_req and ex_req - d_req[mask] < F(1, 10**10), "conn_dp_batch req mismatch")
            check(F(0) <= d_all[mask] <= ex_all and ex_all - d_all[mask] < F(1, 10**10), "conn_dp_batch allow mismatch")

    # (b) Exhaustive brute-force check of eval_collision_bridge across ALL 4 modes ('v', '0', '2A', '2B')!
    for (v_t, u_t, mode_t, D_t) in (
        ((3, 0), (3, 0), "v",  {(1, 0), (2, 0), (1, 1), (2, 1), (1, -1), (2, -1)}),
        ((2, -1), (0, 0), "0", {(1, 0), (1, -1), (0, -1), (2, 0), (0, 1)}),
        ((3, 0), (2, 0), "2A", {(1, 0), (2, 0), (1, 1), (2, 1), (1, -1), (2, -1)}),
        ((2, -1), (1, 0), "2A", {(1, 0), (2, 0), (0, -1), (1, -1)}),
        ((2, -1), (1, -1), "2B", {(1, -1), (0, -1), (1, 0), (2, 0)}),
    ):
        fu = u_t[0] + 27 * u_t[1]
        fv = v_t[0] + 27 * v_t[1]
        D_gt = {u for u in D_t if u[0] + 27 * u[1] > fu}
        extra1 = {v_t} if (mode_t == "v" or (mode_t == "2B" and fv < fu)) else set()
        extra2 = {(0, 0)} if (mode_t == "0" or (mode_t == "2A" and 0 < fu)) else set()
        f1s = all_conn({(0, 0), u_t}, (D_t | extra1) - {(0, 0), u_t})
        g2s = all_conn({v_t, u_t}, (D_t | extra2) - {v_t, u_t})
        exact_pairs = sum(
            w_cell ** ((len(f1) - 1) + (len(g2) - 1))
            for f1 in f1s
            for g2 in g2s
            if not (f1 & g2 & D_gt)
        )
        for sk in ("seam", "A", "B"):
            dp_full = eval_collision_bridge(v_t, D_t, u_t, mode_t, sk, len(D_gt))
            check(
                F(0) < dp_full <= exact_pairs and exact_pairs - dp_full < F(1, 10**10),
                f"eval_cb full mismatch on {v_t}/{mode_t}/{sk}",
            )
            dp_part = eval_collision_bridge(v_t, D_t, u_t, mode_t, sk, 1)
            check(F(0) < dp_part <= exact_pairs, f"eval_cb partial upper violation on {v_t}/{mode_t}/{sk}")

    # (c) Exhaustive brute-force check of exact_filtered_tail_scaled over all 2^(ml-1) words
    p_R, q_R = R.numerator, R.denominator
    z0 = F(q_R, p_R)
    opz = 1 + z0
    E_gap = [F(0)] + [opz ** (-min(25, g - 1)) for g in range(1, 28)]
    M_t, E_s = 20, 55
    D_t_tab, term_t = build_term_table(p_R, q_R, M_t, E_s)
    for ml, empty_l, e0, e1 in (
        (10, [2, 5, 8], 3, 7),
        (12, [1, 4, 9, 10, 11], -5, 6),
        (9, [7, 8], -1, -2),
    ):
        got_num, got_end = exact_filtered_tail_scaled(ml, 0, empty_l, e0, e1, term_t, E_s)
        brute_tot = F(0)
        brute_end = F(0)
        e_set = set(empty_l)
        o_set = {pos for pos in (e0, e1) if 0 < pos < ml}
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
        check(F(got_num, D_t_tab) == brute_tot, f"exact_tail brute mismatch at ml={ml}")
        check(F(got_end, D_t_tab) == brute_end, f"exact_tail end brute mismatch at ml={ml}")

    # (d) Exhaustive check of two-sided sparse row transfer on width W=5 (w=3, K=2) up to n=7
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
                    v_nb = u + st
                    if v_nb not in s:
                        s2 = s | {v_nb}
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
                    v_nb = u + st
                    if v_nb in s and v_nb not in coords:
                        coords[v_nb] = (ux + dx, uy + dy)
                        q.append(v_nb)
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

    # (e) Explicit W=27 wrapped cylinder animal construction + decreasing-order decoding
    # with 3 simultaneous mixed-mode witnesses, overlapping F1/G2 on D_le, disjoint on D_gt,
    # and arbitrary Z^2 translation!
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
                v_nb = u + st
                if v_nb in s_set and v_nb not in coords:
                    coords[v_nb] = (ux + dx, uy + dy)
                    q.append(v_nb)
        check(len(coords) == len(s_set), "W=27 test set not connected")
        return coords

    def is_conn(cells):
        cells = set(cells)
        st = next(iter(cells))
        vis = {st}
        q = deque([st])
        while q:
            cx, cy = q.popleft()
            for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                nb = (cx + dx, cy + dy)
                if nb in cells and nb not in vis:
                    vis.add(nb)
                    q.append(nb)
        return len(vis) == len(cells)

    s_case1 = set(range(0, 25)) | set(range(27, 52))
    bridge1 = set(range(51, 268, 27)) | set(range(267, 274)) | {300}
    s_case2 = {u + 300 for u in (set(range(0, 26)) | {52, 53, 54})}
    bridge2 = set(range(354, 571, 27)) | set(range(570, 574)) | {600}
    s_case3 = {u + 600 for u in set(range(0, 26))}
    S_all = s_case1 | bridge1 | s_case2 | bridge2 | s_case3
    coords = lift27(S_all)
    plane = set(coords.values())

    witnesses = [
        {
            "s": 24, "v": (3, 0), "u": (2, 0), "mode": "2A",
            "D": {(1, 0), (2, 0), (1, 1), (2, 1), (1, -1), (2, -1)},
            "F1": {(0, 0), (1, 0), (2, 0), (1, 1), (1, -1)},
            "G2": {(3, 0), (2, 0), (2, 1), (1, 0), (1, -1), (0, 0)},
        },
        {
            "s": 300, "v": (0, 2), "u": (0, 2), "mode": "v",
            "D": {(-1, 1), (0, 1), (1, 1)},
            "F1": {(0, 0), (0, 1), (-1, 1), (0, 2)},
            "G2": {(0, 2), (0, 1), (-1, 1), (1, 1)},
        },
        {
            "s": 625, "v": (2, -1), "u": (1, 0), "mode": "2A",
            "D": {(1, 0), (2, 0), (0, -1), (1, -1)},
            "F1": {(0, 0), (1, 0), (2, 0), (0, -1), (1, -1)},
            "G2": {(2, -1), (1, -1), (1, 0), (0, 0)},
        },
    ]

    parts = [plane]
    for w_it in witnesses:
        s_w, v_w, u_w, D_w = w_it["s"], w_it["v"], w_it["u"], w_it["D"]
        fv = v_w[0] + W27 * v_w[1]
        check(coords[s_w + fv] != (coords[s_w][0] + v_w[0], coords[s_w][1] + v_w[1]), "test conflict absent")
        check(all((s_w + dx + W27 * dy) not in S_all for (dx, dy) in D_w), "test D not empty")
        Ps = coords[s_w]
        Psv = coords[s_w + fv]
        C1 = {(Ps[0] + dx, Ps[1] + dy) for (dx, dy) in w_it["F1"] if (dx, dy) != (0, 0)}
        C2 = {(Psv[0] + dx - v_w[0], Psv[1] + dy - v_w[1]) for (dx, dy) in w_it["G2"] if (dx, dy) != v_w}
        parts.append(C1)
        parts.append(C2)

    A_set = set()
    tot_sz = 0
    for part in parts:
        check(not (A_set & part), "collision between filling parts")
        A_set |= part
        tot_sz += len(part)
    check(len(A_set) == tot_sz and is_conn(A_set), "filled animal size/connectivity failed")

    shift_xy = (137, -42)
    A_tr = {(cx + shift_xy[0], cy + shift_xy[1]) for (cx, cy) in A_set}
    w_order = sorted(witnesses, key=lambda w_it: -(w_it["s"] + w_it["u"][0] + W27 * w_it["u"][1]))
    rem = set(A_tr)
    removed_bags = []
    for w_it in w_order:
        pmap = {}
        for cx, cy in rem:
            pmap.setdefault(cx + W27 * cy, []).append((cx, cy))
        doubled = [t for t, lst in pmap.items() if len(lst) == 2]
        check(all(len(lst) <= 2 for lst in pmap.values()), "multiplicity > 2")
        t_max = max(doubled)
        v_w, u_w, mode_w, D_w = w_it["v"], w_it["u"], w_it["mode"], w_it["D"]
        fu = u_w[0] + W27 * u_w[1]
        fv = v_w[0] + W27 * v_w[1]
        s_tr = t_max - fu
        excl_proj = {s_tr + dx + W27 * dy for (dx, dy) in D_w}
        to_del = set()
        if mode_w in ("v", "2B"):
            check(len(pmap[s_tr]) == 1, "base P_s not unique")
            bx, by = pmap[s_tr][0]
            cand = (bx + v_w[0], by + v_w[1])
            if cand in rem:
                to_del.add(cand)
        else:
            check(len(pmap[s_tr + fv]) == 1, "base P_{s+fv} not unique")
            bx, by = pmap[s_tr + fv][0]
            cand = (bx - v_w[0], by - v_w[1])
            if cand in rem:
                to_del.add(cand)
        for cx, cy in rem:
            if (cx + W27 * cy) in excl_proj:
                to_del.add((cx, cy))
        rem -= to_del
        removed_bags.append((w_it, s_tr, to_del))

    pmap_fin = {}
    for cx, cy in rem:
        pmap_fin.setdefault(cx + W27 * cy, []).append((cx, cy))
    check(all(len(lst) == 1 for lst in pmap_fin.values()), "leftover doubled projection")
    min_p = min(pmap_fin.keys())
    check({t - min_p for t in pmap_fin.keys()} == S_all, "S_all recovery mismatch")
    min_cell = pmap_fin[min_p][0]
    rec_shift = (min_cell[0] - coords[min(S_all)][0], min_cell[1] - coords[min(S_all)][1])
    check(rec_shift == shift_xy, "shift recovery mismatch")
    for w_it, s_tr, bag in removed_bags:
        s_w = s_tr - min_p
        check(s_w == w_it["s"], "witness s recovery mismatch")
        v_w = w_it["v"]
        fv = v_w[0] + W27 * v_w[1]
        Ps = (coords[s_w][0] + rec_shift[0], coords[s_w][1] + rec_shift[1])
        Psv = (coords[s_w + fv][0] + rec_shift[0], coords[s_w + fv][1] + rec_shift[1])
        rec_F1 = {(0, 0)}
        rec_G2 = {v_w}
        for cx, cy in bag:
            d1 = (cx - Ps[0], cy - Ps[1])
            d2 = (cx - Psv[0] + v_w[0], cy - Psv[1] + v_w[1])
            in1 = d1 in (w_it["D"] | {v_w})
            in2 = d2 in (w_it["D"] | {(0, 0)})
            check(in1 ^ in2, "ambiguous filling cell during decoding")
            if in1:
                rec_F1.add(d1)
            else:
                rec_G2.add(d2)
        check(rec_F1 == w_it["F1"] and rec_G2 == w_it["G2"], "F1/G2 recovery mismatch")

    log(
        "self_checks passed (conn_dp_batch brute, 4-mode collision-bridge brute,"
        " exact_tail brute, W=5 sparse row brute, W=27 3-witness mixed-mode decode)"
    )


def main():
    self_checks()
    lo, hi = certify_lower_bound()
    out = {"interval": [L_TEXT, "4.5238"]}
    check(F(out["interval"][0]) == lo and F(out["interval"][1]) == hi, "output endpoint mismatch")
    print(json.dumps(out))


if __name__ == "__main__":
    main()
