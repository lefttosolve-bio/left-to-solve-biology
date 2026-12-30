#!/usr/bin/env python3
"""Exact rational-function suppressor certificates for ell-graphs under Birth-death
Moran updating for every even order 6 <= N <= 46.

For each even order N = 2n + 2 (n = 2..22), this script:
  1. Builds the exact symmetry-reduced Birth-death linear system (L + r U) F(r) = r b
     on the folded state space (i, j, a, b) ~ (j, i, b, a), and for N <= 14 verifies
     every single state and edge against the full 2^N-state labeled Markov chain.
  2. Proposes a candidate denominator polynomial Q(r) via multi-prime vectorized
     Krylov iteration, vectorized Berlekamp-Massey, and divide-and-conquer CRT
     (purely an untrusted oracle).
  3. Certifies the exact rational fixation probability Phi_{ell_N}(r) = N(r) / D(r)
     directly over Z[r] by solving (L + r U) F(r) = r b Q(r) degree by degree in
     exact Python arbitrary-precision integers and checking that the residual past
     deg(Q) is identically zero.
  4. Certifies D(1 + t) > 0 for all t >= 0 and that the exact numerator of
     Phi_0(1 + t) - Phi_{ell_N}(1 + t) has zero constant term, all nonnegative
     coefficients, and strictly positive terms, proving Phi_{ell_N}(r) < Phi_0(r)
     for every fitness r > 1.
  5. Cross-checks the exact weak-selection derivative at r = 1 and the exact
     strong-selection leading coefficient as r -> infinity against closed forms.

Prints {"interval": ["46", "46"]} on the final line of stdout (all diagnostics go
to stderr). Compatible with Python 3.9-3.13 and numpy.
"""
import json
import os
import sys
import time
from fractions import Fraction
from itertools import product
from math import gcd
from random import Random

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np

MAX_ORDER = 46
POP16 = [bin(i).count("1") for i in range(1 << 16)]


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
    return rows, singletons, layers


def check_labeled_transitions(n, rows):
    """Verify the lumped rates against every single state and edge of the full
    2^(2n+2)-state labeled Birth-death Markov chain (for N <= 14).
    """
    order = 2 * n + 2
    edges = [(i, j) for i in range(2 * n) for j in range(i)]
    edges += [(i, 2 * n + i // n) for i in range(2 * n)]
    edges.append((2 * n, 2 * n + 1))
    degree = [0] * order
    for i, j in edges:
        degree[i] += 1
        degree[j] += 1
    half = (1 << n) - 1
    counts = [
        canonical(
            (
                POP16[s & half],
                POP16[(s >> n) & half],
                (s >> (2 * n)) & 1,
                (s >> (2 * n + 1)) & 1,
            )
        )
        for s in range(1 << order)
    ]
    classes = sorted(set(counts), key=lambda s: (sum(s), s))[1:-1]
    index = {s: i for i, s in enumerate(classes)}
    folded = [index.get(s, -1) for s in counts]
    weights = [2 * n * (n + 1) // d for d in degree]
    for state in range(1, (1 << order) - 1):
        up, down = {}, {}
        for i, j in edges:
            bit_i = (state >> i) & 1
            bit_j = (state >> j) & 1
            if bit_i == bit_j:
                continue
            mutant, resident = (i, j) if bit_i else (j, i)
            gain = folded[state ^ (1 << resident)]
            loss = folded[state ^ (1 << mutant)]
            up[gain] = up.get(gain, 0) + weights[mutant]
            down[loss] = down.get(loss, 0) + weights[resident]
        common = gcd(*up.values(), *down.values())
        _, reduced_down, _, reduced_up = rows[folded[state]]
        if reduced_down != {k: v // common for k, v in down.items()} or reduced_up != {
            k: v // common for k, v in up.items()
        }:
            raise ArithmeticError("lumped rates disagree with the labeled chain")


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


def propose_denominator(n, rows, layers, extra_bits=128):
    """Propose primitive integer minimal polynomial of L^{-1} U via multi-prime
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
    n_samples = min(2 * size + 1, 2 * (size - n) + 5)

    vec = np.empty((size, K), dtype=np.int64)
    vec[:, :] = v0[:, None]
    nxt = np.empty((size, K), dtype=np.int64)
    rhs = np.empty((size, K), dtype=np.int64)
    tmp = np.empty((size, K), dtype=np.int64)
    samples = np.empty((n_samples, K), dtype=np.int64)

    for step in range(n_samples):
        samples[step] = (left @ vec) % P
        if step + 1 == n_samples:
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
                j2 = min(length + 1, j + 16)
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
    return [c // g for c in coeffs]


def fixation_polynomials(n, rows, singletons, denominator):
    """Exact certification over Z[r]: solve (L + r U) F(r) = r b Q(r) degree by
    degree in arbitrary-precision Python integers, scaling Q(r) dynamically by any
    exact minimal integer factor required for exact division by each diagonal of L.
    Raises ArithmeticError if the degree-(deg(Q) + 1) residual is nonzero.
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

    for degree in range(deg + 1):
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
        numerator.append(n * current[s0] + current[s1])
        previous = current
    if any(previous):
        raise ArithmeticError("nonzero residual past proposed denominator degree")
    return numerator[:-1], [(n + 1) * c for c in den]


def shift_to_excess(poly):
    """Exact polynomial shift r = 1 + t via addition-only Horner accumulation."""
    acc = []
    for coeff in reversed(poly):
        acc = [a + b for a, b in zip([0] + acc, acc + [0])]
        acc[0] += coeff
    return acc


def certify(n, rows, singletons, denominator):
    numerator, cleared = fixation_polynomials(n, rows, singletons, denominator)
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
    rows, singletons, layers = equations(n)
    if order <= 14:
        check_labeled_transitions(n, rows)
    try:
        denominator = propose_denominator(n, rows, layers, extra_bits=128)
        numerator, cleared, gap = certify(n, rows, singletons, denominator)
    except ArithmeticError:
        denominator = propose_denominator(n, rows, layers, extra_bits=len(rows) + 256)
        numerator, cleared, gap = certify(n, rows, singletons, denominator)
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


def main():
    t_start = time.perf_counter()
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
