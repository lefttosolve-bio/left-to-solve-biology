#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Exact ell-graph certificates and the large-order suppression gap.

Adapted by green87945 from dr-jun #265 (ea571bf6e61a), following
Deldor14 #207 and mt211211 #162 (Apache-2.0). Changes include
two-sided Krylov sampling, midpoint certification, independent
labeled solves, and the all-fitness asymptotic coefficient check.
"""
import json
import os
import sys
import time
from fractions import Fraction
from itertools import product
from math import gcd
from random import Random

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np

MAX_ORDER = 54



def canonical(state):
    i, j, a, b = state
    return min(state, (j, i, b, a))


def equations(n):
    """Symmetry-reduced Birth-death transition rates on ell_{2n+2}.

    Groups are (half A, half B, tip a, tip b) of sizes (n, n, 1, 1).
    Core vertices have degree 2n and tip vertices have degree n + 1, so
    weights (n + 1, n + 1, 2n, 2n) clear the common factor 2n(n + 1) from 1/deg.
    Absorption (all-resident or all-mutant) is recorded at key -1.
    """
    sizes = (n, n, 1, 1)
    adjacent = ((0, 1, 2), (0, 1, 3), (0, 3), (1, 2))
    weight = (n + 1, n + 1, 2 * n, 2 * n)
    states = sorted(
        {canonical(s) for s in product(*(range(k + 1) for k in sizes))},
        key=lambda s: (sum(s), s),
    )[1:-1]
    index = {s: k for k, s in enumerate(states)}
    rows = []
    layers = {}
    for k, state in enumerate(states):
        layers.setdefault(sum(state), []).append(k)
        directions = []
        for step in (-1, 1):
            rates = {}
            for group in range(4):
                targets = state[group] if step < 0 else sizes[group] - state[group]
                parents = sum(
                    weight[other] * (sizes[other] - state[other] if step < 0 else state[other])
                    for other in adjacent[group]
                )
                if targets and parents:
                    dest = list(state)
                    dest[group] += step
                    key = index.get(canonical(tuple(dest)), -1)
                    rates[key] = rates.get(key, 0) + targets * parents
            directions.append(rates)
        common = gcd(*(v for rates in directions for v in rates.values()))
        down, up = ({dst: v // common for dst, v in rates.items()} for rates in directions)
        rows.append((sum(down.values()), down, sum(up.values()), up))
    singletons = (index[canonical((1, 0, 0, 0))], index[canonical((0, 0, 1, 0))])
    complement = [index[canonical(tuple(h-z for h,z in zip(sizes,s)))] for s in states]
    return rows, singletons, layers, complement


def solve_labeled(n, numerator, cleared):
    """Independent solves from actual bitmask transitions for N <= 14.

    Use one row per orbit to construct a solution by fraction-free elimination.
    Substitute the lifted vector into *every* uncompressed labeled equation.
    """
    N = 2*n + 2
    last = (1 << N) - 1
    adj = [0]*N
    for u in range(N):
        for v in range(u):
            if u < 2*n or v >= 2*n or v//n == u - 2*n:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
    rates = [2*n*(n+1)//neigh.bit_count() for neigh in adj]
    mask = (1 << n) - 1
    blocks = {}
    orbit = [-1]*(last+1)
    transitions = []
    reps = []
    for s in range(1, last):
        pair = tuple(sorted((((s >> (h*n)) & mask).bit_count(),
                              (s >> (2*n+h)) & 1) for h in (0, 1)))
        if pair not in blocks:
            blocks[pair] = len(reps)
            reps.append(s)
        orbit[s] = blocks[pair]
    d = len(reps)
    orbit[0], orbit[last] = d, d+1
    for s in range(1, last):
        row = {}
        for u in range(N):
            mutant = (s >> u) & 1
            targets = adj[u] & (~s if mutant else s)
            while targets:
                b = targets & -targets
                targets ^= b
                key = (orbit[s ^ b], mutant)
                row[key] = row.get(key, 0) + rates[u]
        transitions.append([(dest, m, w) for (dest, m), w in row.items()])

    rng = Random(424243 + N)
    for offset in (1, 11, 21):
        q = rng.randrange(5, 11)
        p = q + offset + rng.randrange(5)
        A = [[0]*(d+1) for _ in range(d)]
        for i, s in enumerate(reps):
            for j, m, w in transitions[s-1]:
                val = w * (p if m else q)
                A[i][i] += val
                if j < d:
                    A[i][j] -= val
                elif j == d+1:
                    A[i][-1] += val
        prev = 1
        for k in range(d-1):
            pivot = A[k][k]
            if not pivot:
                raise ArithmeticError("zero pivot")
            for i in range(k+1, d):
                v = A[i][k]
                for j in range(k+1, d+1):
                    A[i][j], rem = divmod(pivot*A[i][j] - v*A[k][j], prev)
                    if rem:
                        raise ArithmeticError("non-exact Bareiss step")
            prev = pivot
        scale = A[-1][-2]
        if not scale:
            raise ArithmeticError("singular solve")
        z = [0]*(d+1) + [scale]
        for i in reversed(range(d)):
            rhs = scale*A[i][-1] - sum(A[i][j]*z[j] for j in range(i+1, d))
            z[i], rem = divmod(rhs, A[i][i])
            if rem:
                raise ArithmeticError("non-exact back substitution")
        for s, row in enumerate(transitions, 1):
            if sum(w*(p if m else q)*(z[j]-z[orbit[s]]) for j,m,w in row):
                raise ArithmeticError("labeled chain residual")
        def value(poly):
            return sum(c*p**i*q**(len(poly)-1-i) for i,c in enumerate(poly))
        if sum(z[orbit[1 << u]] for u in range(N))*value(cleared) != N*scale*value(numerator):
            raise ArithmeticError("independent fixation solve disagrees")


def generate_primes(count, top=(1 << 29) - 1):
    """Generate `count` distinct deterministic primes below 2^29 (exact MR test)."""
    primes = []
    cand = top | 1
    while len(primes) < count:
        ok = True
        for s in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
            if cand % s == 0:
                ok = False
                break
        if ok:
            d = cand - 1
            r = (d & -d).bit_length() - 1
            d >>= r
            for a in (2, 7, 61):
                x = pow(a, d, cand)
                if x == 1 or x == cand - 1:
                    continue
                for _ in range(r - 1):
                    x = (x * x) % cand
                    if x == cand - 1:
                        break
                else:
                    ok = False
                    break
        if ok:
            primes.append(cand)
        cand -= 2
    return primes


def crt_tree_prepare(primes):
    def build(lo, hi):
        if hi - lo == 1:
            return (primes[lo], None, None, None)
        mid = (lo + hi) // 2
        L = build(lo, mid)
        R = build(mid, hi)
        return (L[0] * R[0], L, R, pow(L[0], -1, R[0]))

    return build(0, len(primes))


def crt_reconstruct_batch(residues_2d, tree):
    def solve(node, lo, hi):
        _, L, R, inv = node
        if hi - lo == 1:
            return [int(v) for v in residues_2d[:, lo]]
        mid = (lo + hi) // 2
        left_vals = solve(L, lo, mid)
        right_vals = solve(R, mid, hi)
        pL, pR = L[0], R[0]
        return [lv + pL * (((rv - lv) * inv) % pR) for lv, rv in zip(left_vals, right_vals)]

    return solve(tree, 0, residues_2d.shape[1])


def propose_denominator(n, rows, layers, comp, extra_bits=128):
    """Propose a common denominator via multi-prime
    vectorized Krylov + Berlekamp-Massey + divide-and-conquer CRT.
    This is solely an untrusted oracle; correctness is certified independently
    over Z[r] by `fixation_polynomials`.
    """
    size = len(rows)
    det_l = 1
    for diagonal, _, _, _ in rows:
        det_l *= diagonal
    target_bits = det_l.bit_length() + size + extra_bits
    nprimes = (target_bits // 28) + 4
    primes = generate_primes(nprimes)
    K = len(primes)
    P = np.array(primes, dtype=np.int64)

    # Pre-pack global U transitions (one pass over all rows per Krylov step)
    neg_up_sums = np.array([-rows[i][2] for i in range(size)], dtype=np.int64)[:, None]
    max_u = max(len([j for j in rows[i][3] if j >= 0]) for i in range(size))
    u_idx_list = [np.zeros(size, dtype=np.int32) for _ in range(max_u)]
    u_w_list = [np.zeros((size, 1), dtype=np.int64) for _ in range(max_u)]
    for i in range(size):
        for m, (j, w) in enumerate((j, w) for j, w in rows[i][3].items() if j >= 0):
            u_idx_list[m][i] = j
            u_w_list[m][i, 0] = w

    # Pre-pack layer-by-layer lower-triangular L^{-1} solve
    sorted_layers = sorted(layers.keys())
    layer_inv = []
    for k in sorted_layers:
        idxs = layers[k]
        lo, hi = idxs[0], idxs[-1] + 1
        L_k = hi - lo
        diags = [rows[i][0] for i in idxs]
        max_d = max((len([j for j in rows[i][1] if j >= 0]) for i in idxs), default=0)
        d_idx_list = [np.zeros(L_k, dtype=np.int32) for _ in range(max_d)]
        d_w_list = [np.zeros((L_k, 1), dtype=np.int64) for _ in range(max_d)]
        for r_idx, i in enumerate(idxs):
            for m, (j, w) in enumerate((j, w) for j, w in rows[i][1].items() if j >= 0):
                d_idx_list[m][r_idx] = j
                d_w_list[m][r_idx, 0] = w
        inv_d = np.empty((L_k, K), dtype=np.int64)
        for r_idx, dv in enumerate(diags):
            inv_d[r_idx, :] = [pow(dv % p, -1, p) for p in primes]
        layer_inv.append((lo, hi, inv_d, d_idx_list, d_w_list))

    rng = Random(1349)
    left = np.array([rng.randrange(1, 10000) for _ in range(size)], dtype=np.int64)
    v0 = np.array([rng.randrange(1, 10000) for _ in range(size)], dtype=np.int64)
    # Complement conjugates T to its inverse. A C-invariant seed lets
    # each forward iterate provide both a positive and a negative moment.
    v0 += v0[comp]
    dual = left[comp]
    half = size - n + 2
    n_samples = 2 * half + 1

    vec = np.empty((size, K), dtype=np.int64)
    vec[:, :] = v0[:, None]
    nxt = np.empty((size, K), dtype=np.int64)
    rhs = np.empty((size, K), dtype=np.int64)
    tmp = np.empty((size, K), dtype=np.int64)
    samples = np.empty((n_samples, K), dtype=np.int64)

    for step in range(half + 1):
        samples[half + step] = (left @ vec) % P
        samples[half - step] = (dual @ vec) % P
        if step == half:
            break
        np.multiply(neg_up_sums, vec, out=rhs)
        for m in range(max_u):
            np.take(vec, u_idx_list[m], axis=0, out=tmp)
            tmp *= u_w_list[m]
            rhs += tmp
        for lo, hi, inv_d, d_idx_list, d_w_list in layer_inv:
            tot = rhs[lo:hi]
            t_buf = tmp[: hi - lo]
            for m in range(len(d_idx_list)):
                np.take(nxt, d_idx_list[m], axis=0, out=t_buf)
                t_buf *= d_w_list[m]
                tot += t_buf
            tot %= P
            np.multiply(tot, inv_d, out=nxt[lo:hi])
            nxt[lo:hi] %= P
        vec, nxt = nxt, vec

    # Vectorized Berlekamp-Massey across all K primes simultaneously
    cur = np.zeros((size + 2, K), dtype=np.int64)
    prev = np.zeros((size + 2, K), dtype=np.int64)
    cur[0, :] = 1
    prev[0, :] = 1
    length = 0
    shift = 1
    inv_disc = np.ones(K, dtype=np.int64)
    cur_len = 1
    prev_len = 1
    bad = set()

    for t in range(n_samples):
        disc = samples[t].copy()
        if length > 0:
            j = 1
            while j <= length:
                j2 = min(length + 1, j + 30)
                win = samples[t - j2 + 1 : t - j + 1][::-1]
                disc = (disc + np.sum(cur[j:j2] * win, axis=0)) % P
                j = j2
        nz = disc != 0
        nzc = int(nz.sum())
        if nzc == 0:
            shift += 1
            continue
        if nzc < K:
            for idx_b in np.where(~nz)[0]:
                bad.add(int(idx_b))
            disc_safe = np.where(nz, disc, 1)
        else:
            disc_safe = disc
        scale = ((-disc_safe) % P) * inv_disc % P
        if nzc < K:
            scale = np.where(nz, scale, 0)
        need_update = 2 * length <= t
        if need_update:
            old = cur[:cur_len].copy()
            old_len = cur_len
        new_len = max(cur_len, prev_len + shift)
        cur[shift : shift + prev_len] = (
            cur[shift : shift + prev_len] + scale[None, :] * prev[:prev_len]
        ) % P
        cur_len = new_len
        if need_update:
            prev[:old_len] = old
            prev_len = old_len
            length = t + 1 - length
            shift = 1
            inv_disc = np.array(
                [pow(int(d), -1, p) for d, p in zip(disc_safe.tolist(), primes)],
                dtype=np.int64,
            )
        else:
            shift += 1

    # Scalar fallback for any rare prime that hit an early zero discrepancy
    for bidx in bad:
        p = primes[bidx]
        vals = samples[:, bidx].tolist()
        c_p, pr_p = [1], [1]
        L_p, sh_p, inv_p = 0, 1, 1
        for t, val in enumerate(vals):
            d_p = (val + sum(c_p[j] * vals[t - j] for j in range(1, L_p + 1))) % p
            if d_p == 0:
                sh_p += 1
                continue
            sc_p = (-d_p * inv_p) % p
            old_p = c_p[:] if 2 * L_p <= t else None
            if len(pr_p) + sh_p > len(c_p):
                c_p.extend([0] * (len(pr_p) + sh_p - len(c_p)))
            for j, v in enumerate(pr_p):
                c_p[j + sh_p] = (c_p[j + sh_p] + sc_p * v) % p
            if old_p is not None:
                pr_p, L_p, sh_p, inv_p = old_p, t + 1 - L_p, 1, pow(d_p, -1, p)
            else:
                sh_p += 1
        cur[: L_p + 1, bidx] = c_p[: L_p + 1]

    det_mod = np.array([det_l % p for p in primes], dtype=np.int64)
    res_mat = (cur[: length + 1] * det_mod[None, :]) % P
    tree = crt_tree_prepare(primes)
    M = tree[0]
    half_M = M >> 1
    raw_coeffs = crt_reconstruct_batch(res_mat, tree)
    coeffs = [c - M if c > half_M else c for c in raw_coeffs]
    g = gcd(*coeffs)
    q = [c // g for c in coeffs]
    if len(q) == size-n:
        q = [a + b for a,b in zip([0]+q,q+[0])]
    return q


def fixation_polynomials(n, rows, singletons, comp, denominator):
    """Exact certification over Z[r]: solve (L + r U) F(r) = r b Q(r) degree by
    degree in arbitrary-precision Python integers, scaling Q(r) dynamically by any
    exact minimal integer factor required for exact division by each diagonal of L.
    Checks the join of two complementary half-polynomials exactly.
    Returns (numerator, (n + 1) * Q) so that Phi_{ell_{2n+2}}(r) = numerator(r) / cleared(r).
    """
    flat = []
    for diag, down, up_sum, up in rows:
        d_items = tuple((j, w) for j, w in down.items() if j >= 0)
        u_items = tuple((j, w) for j, w in up.items() if j >= 0)
        abs_w = up.get(-1, 0)
        flat.append((diag, d_items, up_sum, u_items, abs_w))

    den = list(denominator)
    size = len(flat)
    previous = [0] * size
    numerator = []
    s0, s1 = singletons
    deg = len(den)

    if deg < 2 or den != den[::-1] or deg % 2:
        raise ArithmeticError("need a palindromic polynomial of odd degree")
    numerator = [0]*deg
    for degree in range(deg//2+1):
        current = [0] * size
        q_prev = den[degree - 1] if degree else 0
        for i, (diag, d_items, up_sum, u_items, abs_w) in enumerate(flat):
            rhs = -up_sum * previous[i]
            for j, w in d_items:
                rhs += w * current[j]
            for j, w in u_items:
                rhs += w * previous[j]
            if abs_w and q_prev:
                rhs += abs_w * q_prev
            val, rem = divmod(rhs, diag)
            if rem:
                fac = diag // gcd(rem, diag)
                den = [c * fac for c in den]
                q_prev = den[degree - 1] if degree else 0
                previous = [c * fac for c in previous]
                numerator = [c * fac for c in numerator]
                for k in range(i):
                    current[k] *= fac
                val, rem2 = divmod(rhs * fac, diag)
                if rem2:
                    raise ArithmeticError("inexact rescaled division")
            current[i] = val
        if degree < deg//2:
            numerator[degree] = n * current[s0] + current[s1]
            numerator[-1-degree] = (n+1)*den[degree] - n*current[comp[s0]] - current[comp[s1]]
        elif any(current[j]+previous[comp[j]] != den[degree] for j in range(size)):
            raise ArithmeticError("middle coefficient mismatch")
        previous = current
    return numerator, [(n + 1) * c for c in den]


def shift_to_excess(poly):
    """Exact polynomial shift r = 1 + t via addition-only Horner accumulation."""
    acc = []
    for coeff in reversed(poly):
        acc = [a + b for a, b in zip([0] + acc, acc + [0])]
        acc[0] += coeff
    return acc


def certify(n, rows, singletons, comp, denominator):
    numerator, cleared = fixation_polynomials(n, rows, singletons, comp, denominator)
    if min(shift_to_excess(cleared)) <= 0:
        raise ArithmeticError("denominator is not strictly positive for every r >= 1")
    order = 2 * n + 2
    # Phi_0(r) - Phi_ell(r) = [ r^{N-1} D(r) - (1 + r + ... + r^{N-1}) N(r) ] / [ (1 + ... + r^{N-1}) D(r) ]
    gap = [0] * (len(numerator) + order - 1)
    for degree, (num, den) in enumerate(zip(numerator, cleared)):
        gap[degree + order - 1] += den
        for j in range(order):
            gap[degree + j] -= num
    shifted = shift_to_excess(gap)
    if shifted[0] != 0 or min(shifted) < 0 or max(shifted) <= 0:
        raise ArithmeticError("fixation gap is not strictly positive for every r > 1")
    return numerator, cleared, shifted


def verify_order(order):
    t0 = time.perf_counter()
    n = (order - 2) // 2
    rows, singletons, layers, comp = equations(n)
    denominator = propose_denominator(n, rows, layers, comp)
    numerator, cleared, gap = certify(n, rows, singletons, comp, denominator)
    if order <= 14:
        solve_labeled(n, numerator, cleared)
    if gap[-2:] != [0, 0]:
        raise ArithmeticError("unexpected leading powers of the fixation gap")
    weak = Fraction(gap[1], order * sum(cleared))
    strong = Fraction(gap[-3], cleared[-1])
    if weak != Fraction(3 * (n - 1) ** 2, 2 * (n + 1) * (3 * n**3 + 22 * n**2 + 51 * n + 20)):
        raise ArithmeticError("derivative at neutrality r=1 disagrees with closed form")
    if strong != Fraction(3 * (n - 1) ** 3, 4 * n * (n + 1) ** 2 * (4 * n * n + n - 1)):
        raise ArithmeticError("large-fitness coefficient disagrees with closed form")
    dt = time.perf_counter() - t0
    print(
        f"verified order {order:2d}: {len(rows):4d} states, deg {len(denominator) - 1:4d}, {dt:6.2f}s",
        file=sys.stderr,
        flush=True,
    )
    return numerator, cleared


# (tips a,b) -> (power of x=1/n, powers of i,j, coefficients
# of the numerator in r, highest first). See verify_limit and README.
COEFF = {
    (0, 0): [
        (0, 0, 0, (1327104, -7520256, 19040256, -28397568, 27683904, -18494016, 8623920, -2801472, 619932, -88788, 7389, -270)),
        (1, 1, 0, (663552, -4091904, 11234304, -18101760, 18989856, -13594032, 6761952, -2331720, 544842, -81939, 7119, -270)),
        (2, 1, 0, (-1658880, 10105344, -27380736, 43492704, -44921232, 31611168, -15428376, 5208606, -1188513, 174063, -14688, 540)),
        (2, 1, 1, (663552, -4257792, 12112128, -20118912, 21625872, -15746784, 7897128, -2716368, 625101, -91224, 7569, -270)),
        (2, 2, 0, (331776, -2170368, 6322176, -10812576, 12048336, -9170928, 4857480, -1786554, 446013, -71754, 6669, -270)),
    ],
    (1, 0): [
        (0, 0, 0, (663552, -3428352, 7805952, -10295808, 8694048, -4899984, 1861968, -469752, 75090, -6849, 270)),
        (1, 0, 0, (1327104, -7686144, 19648512, -29156736, 27766080, -17692416, 7617888, -2180664, 395316, -40740, 1800)),
        (1, 0, 1, (331776, -1921536, 4912128, -7289184, 6941520, -4423104, 1904472, -545166, 98829, -10185, 450)),
        (1, 1, 0, (165888, -857088, 1899648, -2347584, 1751376, -787440, 190992, -11316, -5739, 1353, -90)),
        (2, 0, 0, (-1327104, 6317568, -11962368, 10276608, -1170240, -5960064, 6139768, -3048224, 855942, -130258, 8372)),
        (2, 0, 1, (-165888, 484992, 192384, -2806352, 5544128, -5744992, 3642076, -1461097, 362437, -50756, 3068)),
        (2, 0, 2, (165888, -1034496, 2853504, -4581424, 4737536, -3293744, 1557440, -493901, 100376, -11785, 606)),
        (2, 1, 0, (262656, -1746432, 4904256, -7628752, 7180064, -4133560, 1347184, -159817, -39623, 15516, -1492)),
        (2, 1, 1, (221184, -1278720, 3214848, -4598928, 4104816, -2349312, 845700, -175047, 14700, 957, -198)),
        (2, 2, 0, (27648, -112896, 147264, 17296, -256544, 315536, -193220, 65879, -11804, 835, 6)),
    ],
    (1, 1): [
        (0, 0, 0, (331776, -1548288, 3128832, -3583488, 2555280, -1172352, 344808, -62472, 6309, -270)),
        (1, 0, 0, (995328, -5142528, 11522304, -14666112, 11658240, -5982912, 1974096, -401688, 45432, -2160)),
        (1, 1, 0, (82944, -407808, 863424, -1030512, 761808, -360552, 108876, -20163, 2073, -90)),
        (2, 0, 0, (-1092096, 5340096, -11201664, 13144448, -9421752, 4218624, -1151468, 175212, -11400)),
        (2, 1, 0, (76032, -467712, 1223904, -1795096, 1626140, -939470, 342899, -74933, 8600, -364)),
        (2, 1, 1, (76032, -407808, 946128, -1241568, 1008888, -519720, 165093, -29040, 1929, 66)),
        (2, 2, 0, (13824, -60480, 105600, -90600, 35244, -1314, -2187, -594, 609, -102)),
    ],
}


def verify_limit():
    """Polynomial identities for the fixed-r, large-n extinction expansion."""
    for (a, b), terms in COEFF.items():
        for k, u, v, c in terms:
            if not (0 <= u+v <= k <= 2 and u >= 0 and v >= 0 and len(c) <= 12):
                raise ArithmeticError("degree guard")
    for r in range(2, 17):
        D = 3*(2*r-1)**4*(3*r-2)*(4*r-3)**2*(4*r-1)**2*(6*r-5)*(6*r-1)
        table = {}
        for tips, terms in COEFF.items():
            table[tips] = []
            for k, u, v, c in terms:
                h = 0
                for z in c:
                    h = r*h+z
                table[tips].append((k, u, v, h))
                if tips[0] == tips[1] and u != v:
                    table[tips].append((k, v, u, h))

        def poly(i, j, a, b):
            if a < b:
                i, j, a, b = j, i, b, a
            val = [0, 0, 0]
            for k, u, v, h in table[a,b]:
                val[k] += h*i**u*j**v
            return val

        if poly(0,0,0,0) != [D,0,0]:
            raise ArithmeticError("empty boundary")
        core, tip = poly(1,0,0,0), poly(0,0,1,0)
        if core[0] != D or core[1]+r*tip[0] != D:
            raise ArithmeticError("first-order cancellation")
        if (core[2]+r*tip[1])*(4*r-3)*(4*r-1) != 3*(r-1)*D:
            raise ArithmeticError("limit coefficient")

        for i, j, a, b in product(range(5), range(5), range(2), range(2)):
            cur = poly(i,j,a,b)
            m = i+j
            res = [0,0,0]
            def add(rates, dest, left, right):
                for k in range(3):
                    term = left*dest[k] - right*cur[k]
                    for l in range(3-k):
                        res[k+l] += term*rates[l]
            for h,g,s,t in ((i,j,a,b), (j,i,b,a)):
                add((m+2*s, m-h*(m+2*s), -h*m), poly(h+1,g,s,t), 1, r)
                add((2*h, h*(4-2*s-m), -h*m), poly(h-1,g,s,t), r, 1)
                if s:
                    add((1, 3-2*t-h, -h), poly(h,g,0,t), 1, 1)
                else:
                    add((0, h+2*t, h), poly(h,g,1,t), r, r)
            if any(res):
                raise ArithmeticError("nonzero drift through second order")


def main():
    t_start = time.perf_counter()
    verify_limit()
    if len(sys.argv) == 3 and sys.argv[1] == "--polynomials":
        order = int(sys.argv[2])
        if not (6 <= order <= MAX_ORDER and order % 2 == 0):
            raise ValueError("choose a certified even order")
        sys.set_int_max_str_digits(0)
        p, d = verify_order(order)
        print(json.dumps({"numerator": p, "denominator": d}))
        return
    for order in range(6, MAX_ORDER + 1, 2):
        verify_order(order)
    print(
        f"all even orders 6..{MAX_ORDER} certified in {time.perf_counter() - t_start:.2f}s",
        file=sys.stderr,
        flush=True,
    )
    print(json.dumps({"interval": [str(MAX_ORDER), str(MAX_ORDER)]}))


if __name__ == "__main__":
    main()
