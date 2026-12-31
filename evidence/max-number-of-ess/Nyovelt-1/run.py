"""Three layers of constraints for many strict quadratic maxima (ESSs).

Extends TheBeems-2 (#380) by adding a third global linear charge layer
z'' = sum over rows {0,1} and columns {1,3,5} across C = 4 super-groups
of B = 28 groups of K = 63 grids of size 4 x 7 (N = 197,568 strategies).

Every polynomial convolution is computed in exact integer arithmetic via
two-prime Number Theoretic Transforms (NTT) with Chinese Remainder Theorem
(CRT), with rigorous overflow assertions. Intermediate box cropping and
floor-division scaling drop only nonnegative terms, certifying a strict
mathematical lower bound on the exact number of distinct ESS supports.
"""
import json
import math
from collections import Counter
from hashlib import sha256
from itertools import combinations, permutations

import numpy as np

K, B, C = 63, 28, 4
N = 28 * K * B * C
L = 112 * K * B * C
TARGET, SECOND, THIRD = 377, 21173, 84690
R = 10 * K * B * C + B * C + C + 1
H = 400 * R
Q_BOUND = 12
PENALTY = 1 + H**2 * Q_BOUND + 2 * (3 * H + 1) * H**2 * Q_BOUND**2 * L

MARK = tuple(int(e // 4 < 3 and e % 4 < 2) for e in range(28))
GLOBAL1 = tuple(int(e // 4 in (0, 3, 4) and e % 4 < 2) for e in range(28))
GLOBAL2 = tuple(int(e // 4 in (1, 3, 5) and e % 4 < 2) for e in range(28))
GOOD = (4, 12, 20, 28)

# Two 30-bit NTT-friendly primes: P1*P2 = 1,002,772,198,720,536,577 < 2^60.
P1, R1 = 998244353, 3
P2, R2 = 1004535809, 3
INV_P1_MOD_P2 = pow(P1, P2 - 2, P2)

_TWIDDLE_CACHE = {}


def game(i, j):
    """Exact integer payoff at any pair of strategy indices in [0, N)."""
    def rows(index):
        block, e = divmod(index, 28)
        col, row = divmod(e, 4)
        group = block // K
        sgroup = group // B
        result = {10 * block + col: 16}
        if row < 3:
            result[10 * block + 7 + row] = 28
        if MARK[e]:
            result[10 * K * B * C + group] = 4 * TARGET + 2
        if GLOBAL1[e]:
            result[10 * K * B * C + B * C + sgroup] = 2 * SECOND
        if GLOBAL2[e]:
            result[R - 1] = 2 * THIRD
        return result

    a, b = rows(i), rows(j)
    norm = (K * B * C * (7 * 16**2 + 3 * 28**2)
            + B * C * (4 * TARGET + 2)**2
            + C * (2 * SECOND)**2
            + (2 * THIRD)**2)
    gram = (L**2 * len(a.keys() & b.keys())
            - L * (sum(a.values()) + sum(b.values())) + norm)
    reward = q_entry(i % 28, j % 28) if i // 28 == j // 28 else 0
    return L * L * reward - PENALTY * gram


def q_entry(e, f):
    if e // 4 != f // 4:
        return 0
    d = 4 if e // 4 < 3 else 5
    return (7 + d) * (e == f) - d * (e % 4 < 2 and f % 4 < 2)


def margins(x):
    cols = tuple(sum(x[j:j + 4]) for j in range(0, 28, 4))
    rows = tuple(sum(x[i::4]) for i in range(4))
    return cols + rows


def charge(x):
    return sum(a * b for a, b in zip(x, MARK))


def trees():
    """Choose an undirected tree on the four rows, then three marked columns."""
    def component(root, edges):
        seen = {root}
        for _ in range(3):
            for i, j in edges:
                if i in seen or j in seen:
                    seen.update((i, j))
        return seen

    for edges in combinations(combinations(range(4), 2), 3):
        if len(component(0, edges)) != 4:
            continue
        columns = [[16 * (i == j) for i in range(4)] for j in range(4)]
        for edge in edges:
            i, j = edge
            size = len(component(i, set(edges) - {edge}))
            col = [0] * 4
            col[i], col[j] = 4 * (4 - size), 4 * size
            columns.append(col)
        for first in combinations(range(7), 3):
            order = first + tuple(j for j in range(7) if j not in first)
            yield tuple(x for j in order for x in columns[j])


def directions(v):
    """One signed fundamental cycle per absent cell, +1 at that cell."""
    adj = [[] for _ in range(11)]
    for e, x in enumerate(v):
        if x:
            i, j = e % 4, 4 + e // 4
            adj[i].append((j, e))
            adj[j].append((i, e))
    for e, x in enumerate(v):
        if x:
            continue
        source, goal = e % 4, 4 + e // 4
        paths = {source: ()}
        todo = [source]
        while todo:
            i = todo.pop()
            for j, edge in adj[i]:
                if j not in paths:
                    paths[j] = paths[i] + (edge,)
                    todo.append(j)
        assert len(paths) == 11
        d = [(e, 1)]
        d.extend((f, -1 if i % 2 == 0 else 1)
                 for i, f in enumerate(paths[goal]))
        vector = [0] * 28
        for f, sign in d:
            vector[f] = sign
        assert margins(vector) == (0,) * 11
        yield d, charge(vector)


def gaps(x, cycles):
    """Inactive gaps are a + s*mu/2 for group multiplier mu/2."""
    pay = []
    for e in range(28):
        j = 4 * (e // 4)
        pay.append(sum(q_entry(e, f) * x[f] for f in range(j, j + 4)))
    return [(-sum(sign * pay[f] for f, sign in d), s) for d, s in cycles]


def build_catalog():
    """Verify and enumerate all local faces V, E, F1, F2, G1 with 3D degrees."""
    orders = [a + b for a in permutations(range(3))
              for b in permutations(range(3, 7))]
    ix1_list = [[4 * o[j] + i for j in (0, 3, 4) for i in (0, 1)] for o in orders]
    ix2_list = [[4 * o[j] + i for j in (1, 3, 5) for i in (0, 1)] for o in orders]

    V = Counter()
    E = {m: Counter() for m in GOOD}
    F1 = {m: Counter() for m in GOOD}
    F2 = {m: Counter() for m in GOOD}
    G1_rows = set()

    used_v = set()
    used_e = set()
    used_f1 = set()
    used_f2 = set()

    for v in trees():
        assert margins(v) == (16,) * 7 + (28,) * 4
        assert min(v) >= 0 and sum(x > 0 for x in v) == 10
        cycles = list(directions(v))
        assert len(cycles) == 18
        for a, s in gaps(v, cycles):
            assert all(2 * a + s * mu >= 1 for mu in GOOD)

        assert charge(v) % 4 == 0
        f0 = charge(v) // 4
        bits_v = [sum(1 << i for i in range(4) if v[4 * j + i]) for j in range(7)]
        for order, ix1, ix2 in zip(orders, ix1_list, ix2_list):
            s1 = sum(v[i] for i in ix1)
            s2 = sum(v[i] for i in ix2)
            assert s1 % 4 == 0 and s2 % 4 == 0
            mask = sum(bits_v[c] << (4 * j) for j, c in enumerate(order))
            key = (mask, f0)
            assert key not in used_v
            used_v.add(key)
            V[(f0, s1 // 4, s2 // 4)] += 1

        for j, (d, s) in enumerate(cycles):
            if s not in (0, 1):
                continue
            step_bound = min(v[i] for i, sign in d if sign < 0)
            dd = dict(d)
            for step in range(2, step_bound, 2):
                if s and step % 4 != 2:
                    continue
                x = list(v)
                for i, sign in d:
                    x[i] += step * sign
                assert margins(x) == (16,) * 7 + (28,) * 4
                assert min(x) >= 0 and sum(a > 0 for a in x) == 11
                g = gaps(x, cycles)
                for mu in GOOD:
                    if 2 * g[j][0] + s * mu != 0:
                        continue
                    if min(2 * a + t * mu for l, (a, t) in enumerate(g) if l != j) < 1:
                        continue
                    assert charge(x) % 4 == (2 if s == 1 else 0)
                    fx0 = charge(x) // 4
                    bits = [sum(1 << i for i in range(4) if x[4 * c + i])
                            for c in range(7)]
                    for order, ix1, ix2 in zip(orders, ix1_list, ix2_list):
                        s1 = sum(x[i] for i in ix1)
                        s2 = sum(x[i] for i in ix2)
                        assert s1 % 2 == 0 and s2 % 2 == 0
                        j1, j2 = s1 // 2, s2 // 2
                        mask = sum(bits[c] << (4 * col)
                                   for col, c in enumerate(order))
                        if s == 1:
                            key = (mask, fx0)
                            assert key not in used_e
                            used_e.add(key)
                            E[mu][(fx0, j1, j2)] += 1
                        else:
                            d1 = sum(dd.get(i, 0) for i in ix1)
                            if d1 > 0:
                                key = (mask, fx0, mu, j1)
                                assert key not in used_f1
                                used_f1.add(key)
                                F1[mu][(fx0, j1, j2)] += 1
                            elif d1 == 0 and sum(dd.get(i, 0) for i in ix2) > 0:
                                key = (mask, fx0, mu, j1, j2)
                                assert key not in used_f2
                                used_f2.add(key)
                                F2[mu][(fx0, j1, j2)] += 1

        neutral = [(f, d, sum(a * b * q_entry(i, j) for i, a in d for j, b in d))
                   for f, (d, s) in enumerate(cycles) if s == 0]
        for e_idx, (d1, s) in enumerate(cycles):
            if s != 1:
                continue
            for step1 in range(2, 16, 4):
                x1 = list(v)
                for i, sign in d1:
                    x1[i] += step1 * sign
                fg = gaps(x1, cycles)
                for f_idx, d2, curv in neutral:
                    assert curv > 0
                    step2, rem = divmod(fg[f_idx][0], curv)
                    if rem or not 0 < step2 < 16 or step2 % 2:
                        continue
                    x = x1.copy()
                    for i, sign in d2:
                        x[i] += step2 * sign
                    if min(x) < 0 or sum(a > 0 for a in x) != 12:
                        continue
                    g = gaps(x, cycles)
                    mu = -2 * g[e_idx][0]
                    if mu not in GOOD or g[f_idx][0] != 0:
                        continue
                    if any(2 * a + t * mu < 1 for k, (a, t) in enumerate(g)
                           if k not in (e_idx, f_idx)):
                        continue
                    assert margins(x) == (16,) * 7 + (28,) * 4
                    assert charge(x) % 4 == 2
                    fx0 = charge(x) // 4
                    bits = [sum(1 << i for i in range(4) if x[4 * c + i])
                            for c in range(7)]
                    dd2 = dict(d2)
                    for order, ix1, ix2 in zip(orders, ix1_list, ix2_list):
                        s1 = sum(x[i] for i in ix1)
                        if s1 % 2 or not sum(dd2.get(i, 0) for i in ix1):
                            continue
                        s2 = sum(x[i] for i in ix2)
                        assert s2 % 2 == 0
                        mask = sum(bits[c] << (4 * col)
                                   for col, c in enumerate(order))
                        assert mask.bit_count() == 12
                        G1_rows.add((mask, fx0, s1 // 2, s2 // 2))

    g1_by_key = {}
    for mask, fx0, j1, j2 in sorted(G1_rows):
        g1_by_key.setdefault((mask, fx0, j1), j2)
    G1 = Counter((fx0, j1, j2) for (_, fx0, j1), j2 in g1_by_key.items())

    assert sum(V.values()) == 80640
    assert [sum(E[m].values()) for m in GOOD] == [28800, 23040, 23040, 28800]
    assert [sum(F1[m].values()) for m in GOOD] == [39168, 38976, 38976, 39168]
    assert [sum(F2[m].values()) for m in GOOD] == [19200, 19104, 19104, 19200]
    assert sum(G1.values()) == 20736
    return V, E, F1, F2, G1


def _get_ntt_plan(n, mod, root, inverse):
    key = (n, mod, inverse)
    plan = _TWIDDLE_CACHE.get(key)
    if plan is not None:
        return plan
    bits = n.bit_length() - 1
    idx = np.arange(n, dtype=np.int64)
    rev = np.zeros(n, dtype=np.int64)
    for _ in range(bits):
        rev = (rev << 1) | (idx & 1)
        idx >>= 1
    stages = []
    length = 2
    while length <= n:
        half = length >> 1
        step_root = pow(root, (mod - 1) // length, mod)
        if inverse:
            step_root = pow(step_root, mod - 2, mod)
        w = np.empty(half, dtype=np.int64)
        cur = 1
        for j in range(half):
            w[j] = cur
            cur = (cur * step_root) % mod
        stages.append((length, half, w))
        length <<= 1
    inv_n = pow(n, mod - 2, mod) if inverse else 1
    plan = (rev, stages, inv_n)
    _TWIDDLE_CACHE[key] = plan
    return plan


def ntt_1d_axis(a, mod, root, inverse=False):
    """Exact radix-2 Cooley-Tukey NTT along the last axis (int64)."""
    n = a.shape[-1]
    if n == 1:
        return a % mod
    rev, stages, inv_n = _get_ntt_plan(n, mod, root, inverse)
    a = np.ascontiguousarray(a[..., rev])
    orig_prefix = a.shape[:-1]
    for length, half, w in stages:
        a_view = a.reshape(orig_prefix + (n // length, length))
        u = a_view[..., :half].copy()
        v = (a_view[..., half:] * w) % mod
        s = u + v
        s -= (s >= mod) * mod
        d = u - v
        d += (d < 0) * mod
        a_view[..., :half] = s
        a_view[..., half:] = d
    if inverse:
        a = (a * inv_n) % mod
    return a


def ntt_nd(a, mod, root, inverse=False):
    out = a
    for ax in range(a.ndim):
        if out.shape[ax] > 1:
            out = np.swapaxes(out, ax, -1)
            out = ntt_1d_axis(out, mod, root, inverse=inverse)
            out = np.swapaxes(out, ax, -1)
    return out


def scale_and_crop(arr, offset, scale_log10, target_max=2 * 10**6, crop_half=None):
    """Rigorous lower-bound compression: box crop + exact floor division by 10^shift."""
    if crop_half is not None:
        slices = []
        new_off = list(offset)
        for ax, half in enumerate(crop_half):
            if half is None or arr.shape[ax] <= 2 * half + 1:
                slices.append(slice(None))
                continue
            s_ax = arr.shape[ax]
            other = tuple(i for i in range(arr.ndim) if i != ax)
            marg = arr.sum(axis=other, dtype=np.float64)
            tot = marg.sum()
            if tot == 0:
                slices.append(slice(None))
                continue
            center = int(round(np.sum(np.arange(s_ax) * marg) / tot))
            lo = max(0, center - half)
            hi = min(s_ax, center + half + 1)
            slices.append(slice(lo, hi))
            new_off[ax] += lo
        arr = arr[tuple(slices)]
        offset = tuple(new_off)

    mx = int(arr.max())
    if mx == 0:
        return np.zeros(arr.shape, dtype=np.int64), offset, scale_log10
    shift = 0
    while mx > target_max:
        shift += 1
        mx //= 10
    if shift > 0:
        arr = (arr // (10**shift)).astype(np.int64)
        scale_log10 += shift
    else:
        arr = arr.astype(np.int64)
    return arr, offset, scale_log10


def conv_ntt(A, B_poly, square=False, target_max=2 * 10**6, crop_half=None):
    """Exact nonnegative integer ND convolution via 2-prime NTT + CRT."""
    arr_a, off_a, sc_a = A
    arr_b, off_b, sc_b = B_poly
    while int(arr_a.max()) * int(arr_b.sum()) >= P1 * P2:
        arr_a = arr_a // 10
        sc_a += 1
        if square:
            arr_b, sc_b = arr_a, sc_a
    assert int(arr_a.max()) * int(arr_b.sum()) < P1 * P2
    out_shape = tuple(sa + sb - 1 for sa, sb in zip(arr_a.shape, arr_b.shape))
    fft_shape = tuple(1 << (s - 1).bit_length() for s in out_shape)

    def pad_to(arr):
        pw = [(0, f - s) for s, f in zip(arr.shape, fft_shape)]
        return np.pad(arr, pw, mode='constant', constant_values=0)

    pa = pad_to(arr_a)
    if square:
        fa1 = ntt_nd(pa % P1, P1, R1)
        c1 = ntt_nd((fa1 * fa1) % P1, P1, R1, inverse=True)
        del fa1
        fa2 = ntt_nd(pa % P2, P2, R2)
        c2 = ntt_nd((fa2 * fa2) % P2, P2, R2, inverse=True)
        del fa2
    else:
        pb = pad_to(arr_b)
        c1 = ntt_nd((ntt_nd(pa % P1, P1, R1) * ntt_nd(pb % P1, P1, R1)) % P1,
                    P1, R1, inverse=True)
        c2 = ntt_nd((ntt_nd(pa % P2, P2, R2) * ntt_nd(pb % P2, P2, R2)) % P2,
                    P2, R2, inverse=True)
        del pb
    del pa
    sl = tuple(slice(0, s) for s in out_shape)
    c1, c2 = c1[sl], c2[sl]
    k = ((c2 - c1) % P2 * INV_P1_MOD_P2) % P2
    res = c1 + P1 * k
    out_off = tuple(oa + ob for oa, ob in zip(off_a, off_b))
    return scale_and_crop(res, out_off, sc_a + sc_b,
                          target_max=target_max, crop_half=crop_half)


def conv_ntt_batch_shared_a(A, B_list, target_max=5 * 10**6, crop_half=None):
    """Compute [A*B for B in B_list] sharing the forward NTT of A."""
    arr_a, off_a, sc_a = A
    max_out = tuple(max(sa + b[0].shape[d] - 1 for b in B_list)
                    for d, sa in enumerate(arr_a.shape))
    fft_shape = tuple(1 << (s - 1).bit_length() for s in max_out)

    # Check overflow against all B in B_list
    while any(int(arr_a.max()) * int(b[0].sum()) >= P1 * P2 for b in B_list):
        arr_a = arr_a // 10
        sc_a += 1

    def pad_to(arr):
        pw = [(0, f - s) for s, f in zip(arr.shape, fft_shape)]
        return np.pad(arr, pw, mode='constant', constant_values=0)

    pa = pad_to(arr_a)
    fa1 = ntt_nd(pa % P1, P1, R1)
    fa2 = ntt_nd(pa % P2, P2, R2)
    del pa

    results = []
    for B_poly in B_list:
        arr_b, off_b, sc_b = B_poly
        if arr_b is A[0]:
            arr_b, sc_b = arr_a, sc_a
            fb1, fb2 = fa1, fa2
        else:
            assert int(arr_a.max()) * int(arr_b.sum()) < P1 * P2
            pb = pad_to(arr_b)
            fb1 = ntt_nd(pb % P1, P1, R1)
            fb2 = ntt_nd(pb % P2, P2, R2)
            del pb
        out_shape = tuple(sa + sb - 1 for sa, sb in zip(arr_a.shape, arr_b.shape))
        sl = tuple(slice(0, s) for s in out_shape)
        c1 = ntt_nd((fa1 * fb1) % P1, P1, R1, inverse=True)[sl]
        c2 = ntt_nd((fa2 * fb2) % P2, P2, R2, inverse=True)[sl]
        k = ((c2 - c1) % P2 * INV_P1_MOD_P2) % P2
        res = c1 + P1 * k
        out_off = tuple(oa + ob for oa, ob in zip(off_a, off_b))
        results.append(scale_and_crop(res, out_off, sc_a + sc_b,
                                      target_max=target_max, crop_half=crop_half))
    del fa1, fa2
    return results


def self_test_ntt():
    """Verify exactness of 2-prime NTT+CRT against brute-force 3D convolution."""
    a = np.arange(1, 5 * 6 * 7 + 1, dtype=np.int64).reshape(5, 6, 7)
    b = np.arange(1, 4 * 5 * 6 + 1, dtype=np.int64).reshape(4, 5, 6)
    got, off, sc = conv_ntt((a, (0, 0, 0), 0), (b, (0, 0, 0), 0),
                            target_max=10**15)
    assert off == (0, 0, 0) and sc == 0
    ref = np.zeros((8, 10, 12), dtype=np.int64)
    for i in range(5):
        for j in range(6):
            for k in range(7):
                ref[i:i + 4, j:j + 5, k:k + 6] += a[i, j, k] * b
    assert np.array_equal(got, ref)


def conv_counter(a, b):
    out = Counter()
    for (i1, j1, k1), c1 in a.items():
        for (i2, j2, k2), c2 in b.items():
            out[(i1 + i2, j1 + j2, k1 + k2)] += c1 * c2
    return out


def extract_group_2d(V61, kern):
    """Extract 2D (Y, Z) polynomial [X^TARGET] (V^61 * kern) exactly via 2D NTT."""
    a61, (ox, oy, oz), sc = V61
    max_dy = max(j1 for _, j1, _ in kern)
    max_dz = max(j2 for _, _, j2 in kern)
    out_sy = a61.shape[1] + max_dy // 2 + 1
    out_sz = a61.shape[2] + max_dz // 2 + 1
    fft_y = 1 << (out_sy - 1).bit_length()
    fft_z = 1 << (out_sz - 1).bit_length()

    k_max = max(kern.values())
    k_shift = 0
    while k_max > 10**6:
        k_shift += 1
        k_max //= 10
    k_unit = 10**k_shift
    buckets = {(p1, p2): np.zeros((25, max_dy // 2 + 1, max_dz // 2 + 1), dtype=np.int64)
               for p1 in (0, 1) for p2 in (0, 1)}
    for (i, j1, j2), c in kern.items():
        buckets[(j1 % 2, j2 % 2)][i, j1 // 2, j2 // 2] = c // k_unit

    sl_a1, sl_a2 = {}, {}
    for i in range(25):
        ix = TARGET - i - ox
        if 0 <= ix < a61.shape[0]:
            pad_a = np.pad(a61[ix], ((0, fft_y - a61.shape[1]),
                                     (0, fft_z - a61.shape[2])), mode='constant')
            sl_a1[i] = ntt_nd(pad_a % P1, P1, R1)
            sl_a2[i] = ntt_nd(pad_a % P2, P2, R2)

    full = np.zeros((2 * out_sy, 2 * out_sz), dtype=np.int64)
    for (p1, p2), bk in buckets.items():
        bound = sum(int(a61[TARGET - i - ox].max()) * int(bk[i].sum()) for i in sl_a1)
        assert bound < P1 * P2
        acc1 = np.zeros((fft_y, fft_z), dtype=np.int64)
        acc2 = np.zeros((fft_y, fft_z), dtype=np.int64)
        for i in sl_a1:
            if bk[i].any():
                pad_b = np.pad(bk[i], ((0, fft_y - bk.shape[1]),
                                       (0, fft_z - bk.shape[2])), mode='constant')
                acc1 = (acc1 + sl_a1[i] * ntt_nd(pad_b % P1, P1, R1)) % P1
                acc2 = (acc2 + sl_a2[i] * ntt_nd(pad_b % P2, P2, R2)) % P2
        c1 = ntt_nd(acc1, P1, R1, inverse=True)[:out_sy, :out_sz]
        c2 = ntt_nd(acc2, P2, R2, inverse=True)[:out_sy, :out_sz]
        k = ((c2 - c1) % P2 * INV_P1_MOD_P2) % P2
        full[p1::2, p2::2] = c1 + P1 * k

    return scale_and_crop(full, (2 * oy, 2 * oz), sc + k_shift,
                          target_max=5 * 10**6, crop_half=(160, 160))


def extract_1d_at_y(A, B_poly, y_target, mult):
    """Extract 1D Z-polynomial mult * [Y^y_target] (A * B_poly) exactly via 1D NTT."""
    arr_a, (oya, oza), sca = A
    arr_b, (oyb, ozb), scb = B_poly
    out_sz = arr_a.shape[1] + arr_b.shape[1] - 1
    fft_z = 1 << (out_sz - 1).bit_length()
    pairs = []
    bound = 0
    for iya in range(arr_a.shape[0]):
        iyb = y_target - (oya + iya) - oyb
        if 0 <= iyb < arr_b.shape[0]:
            pairs.append((iya, iyb))
            bound += int(arr_a[iya].max()) * int(arr_b[iyb].sum())
    scale_extra = 0
    a_work = arr_a
    while bound * mult >= P1 * P2:
        a_work = a_work // 10
        scale_extra += 1
        bound = sum(int(a_work[iya].max()) * int(arr_b[iyb].sum())
                    for iya, iyb in pairs)
    assert bound * mult < P1 * P2

    acc1 = np.zeros(fft_z, dtype=np.int64)
    acc2 = np.zeros(fft_z, dtype=np.int64)
    for iya, iyb in pairs:
        pa = np.pad(a_work[iya], (0, fft_z - arr_a.shape[1]), mode='constant')
        pb = np.pad(arr_b[iyb], (0, fft_z - arr_b.shape[1]), mode='constant')
        acc1 = (acc1 + ntt_1d_axis(pa % P1, P1, R1)
                * ntt_1d_axis(pb % P1, P1, R1)) % P1
        acc2 = (acc2 + ntt_1d_axis(pa % P2, P2, R2)
                * ntt_1d_axis(pb % P2, P2, R2)) % P2
    c1 = (ntt_1d_axis(acc1, P1, R1, inverse=True)[:out_sz] * mult) % P1
    c2 = (ntt_1d_axis(acc2, P2, R2, inverse=True)[:out_sz] * mult) % P2
    k = ((c2 - c1) % P2 * INV_P1_MOD_P2) % P2
    res = c1 + P1 * k
    return scale_and_crop(res, (oza + ozb,), sca + scb + scale_extra,
                          target_max=10**8, crop_half=(900,))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    assert R == 70677 and N == 197568
    assert max(sum(abs(q_entry(i, j)) for j in range(28))
               for i in range(28)) == Q_BOUND
    assert all(q_entry(i, j) == q_entry(j, i) for i in range(28) for j in range(28))
    assert game(0, N - 1) == game(N - 1, 0)
    assert PENALTY - H**2 * Q_BOUND > 2 * (3 * H + 1) * H**2 * Q_BOUND**2 * L
    self_test_ntt()

    V, E, F1, F2, G1 = build_catalog()

    V_full = Counter({(i, 2 * j1, 2 * j2): c for (i, j1, j2), c in V.items()})
    all_E = Counter()
    EF1 = Counter()
    EF2 = Counter()
    for m in GOOD:
        all_E.update(E[m])
        EF1.update(conv_counter(E[m], F1[m]))
        EF2.update(conv_counter(E[m], F2[m]))

    U_kern = Counter({k: K * c for k, c in conv_counter(V_full, all_E).items()})
    W1_kern = Counter({k: K * (K - 1) * c for k, c in EF1.items()})
    for k, c in conv_counter(V_full, G1).items():
        W1_kern[k] += K * c
    W2_kern = Counter({k: K * (K - 1) * c for k, c in EF2.items()})

    # Layer 1: V^61 in half-units (i, j1//2, j2//2)
    V_arr = np.zeros((13, 13, 13), dtype=np.int64)
    for (i, j1, j2), c in V.items():
        V_arr[i, j1, j2] = c
    V1 = (V_arr, (0, 0, 0), 0)
    V2 = conv_ntt(V1, V1, square=True, target_max=10**7)
    V4 = conv_ntt(V2, V2, square=True, target_max=10**7, crop_half=(22, 22, 22))
    V8 = conv_ntt(V4, V4, square=True, target_max=5 * 10**6, crop_half=(31, 31, 31))
    V12 = conv_ntt(V8, V4, target_max=5 * 10**6, crop_half=(38, 38, 38))
    V14 = conv_ntt(V12, V2, target_max=5 * 10**6, crop_half=(41, 41, 41))
    V15 = conv_ntt(V14, V1, target_max=5 * 10**6, crop_half=(43, 43, 43))
    del V2, V4, V8, V12, V14
    V30 = conv_ntt(V15, V15, square=True, target_max=2 * 10**6, crop_half=(55, 55, 55))
    del V15
    V31 = conv_ntt(V30, V1, target_max=2 * 10**6, crop_half=(56, 56, 56))
    V61 = conv_ntt(V30, V31, target_max=10**7, crop_half=(None, 85, 85))
    del V30, V31

    U = extract_group_2d(V61, U_kern)
    W1 = extract_group_2d(V61, W1_kern)
    W2 = extract_group_2d(V61, W2_kern)
    del V61

    # Layer 2: super-group of B = 28 groups at fixed Y = SECOND
    U2 = conv_ntt(U, U, square=True, target_max=5 * 10**6, crop_half=(230, 230))
    U4 = conv_ntt(U2, U2, square=True, target_max=5 * 10**6, crop_half=(320, 320))
    U6 = conv_ntt(U4, U2, target_max=5 * 10**6, crop_half=(390, 390))
    U7, U6W1, U6W2 = conv_ntt_batch_shared_a(
        U6, [U, W1, W2], target_max=5 * 10**6, crop_half=(420, 420))
    del U2, U4, U6
    U14, U13W1, U13W2 = conv_ntt_batch_shared_a(
        U7, [U7, U6W1, U6W2], target_max=5 * 10**6, crop_half=(590, 590))
    del U7, U6W1, U6W2

    S1 = extract_1d_at_y(U14, U13W1, SECOND, B)
    T1 = extract_1d_at_y(U13W1, U13W2, SECOND, B * (B - 1))
    del U14, U13W1, U13W2

    # Layer 3: global across C = 4 super-groups at fixed Z = THIRD
    S2 = conv_ntt(S1, S1, square=True, target_max=10**8)
    S3 = conv_ntt(S2, S1, target_max=10**8)
    TOT = conv_ntt(S3, T1, target_max=10**9)

    arr_tot, (oz_tot,), sc_tot = TOT
    idx = THIRD - oz_tot
    assert 0 <= idx < arr_tot.shape[0]
    mantissa = int(arr_tot[idx]) * C
    assert mantissa > 0

    # Exact integer root enclosure: lo^N < mantissa * 10^(sc_tot + 12*N) < (lo+1)^N
    log10_count = math.log10(mantissa) + sc_tot
    lo = int(10 ** (log10_count / N + 12))
    rhs = mantissa * 10**(sc_tot + 12 * N)
    while (lo + 1)**N <= rhs:
        lo += 1
    while lo**N >= rhs:
        lo -= 1
    assert lo**N < rhs < (lo + 1)**N

    lo_str = f"{lo // 10**12}.{lo % 10**12:012d}"
    hi_str = f"{(lo + 1) // 10**12}.{(lo + 1) % 10**12:012d}"
    print("strategies", N, "support size", R, "penalty_bits", PENALTY.bit_length())
    print("certified_support_lower_bound", f"{mantissa} * 10^{sc_tot}")
    print("count_sha256", sha256(f"{mantissa}e{sc_tot}".encode()).hexdigest())
    print(json.dumps({"interval": [lo_str, hi_str]}))


if __name__ == "__main__":
    main()
