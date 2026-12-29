"""How initial placement changes fixation on ℓ-graphs.

Adapted from woud420-2 (PR 344, CC BY-SA 4.0). The chain, proposal,
integer recurrence and small-order reference solve follow that work.
This version keeps both singleton types, checks them separately and
certifies the entire placement threshold. See README for credits.
"""

import json
import os
import sys
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import gcd, lcm, prod
from random import Random

for key in (
    "OPENBLAS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "MKL_NUM_THREADS",
    "OMP_NUM_THREADS",
):
    os.environ[key] = "1"

import numpy as np

LIMIT = 50


def canonical(i, j, a, b):
    return min((i, j, a, b), (j, i, b, a))


def rates(n, i, j, a, b):
    core, tip = n + 1, 2 * n
    yield (
        (n - i) * (core * (i + j) + tip * a),
        i * (core * (2 * n - i - j) + tip * (1 - a)),
    )
    yield (
        (n - j) * (core * (i + j) + tip * b),
        j * (core * (2 * n - i - j) + tip * (1 - b)),
    )
    yield (1 - a) * (core * i + tip * b), a * (core * (n - i) + tip * (1 - b))
    yield (1 - b) * (core * j + tip * a), b * (core * (n - j) + tip * (1 - a))


def chain(n):
    raw = product(range(n + 1), range(n + 1), range(2), range(2))
    states = sorted({canonical(*x) for x in raw}, key=lambda x: (sum(x), x))[1:-1]
    lookup = {x: i for i, x in enumerate(states)}
    rows = []
    rev = []
    for x in states:
        rev.append(lookup[canonical(*(a - b for a, b in zip((n, n, 1, 1), x)))])
        weights = list(rates(n, *x))
        div = gcd(*(a for pair in weights for a in pair))
        jump = [defaultdict(int), defaultdict(int)]
        for j, pair in enumerate(weights):
            for up, w in enumerate(pair[::-1]):
                if w:
                    z = list(x)
                    z[j] += 2 * up - 1
                    assert all(0 <= a <= b for a, b in zip(z, (n, n, 1, 1)))
                    jump[up][lookup.get(canonical(*z), -1)] += w // div
        totals = [sum(d.values()) for d in jump]
        sinks = [d.pop(-1, 0) for d in jump]
        rows.append((*totals, *sinks, tuple(jump[0].items()), tuple(jump[1].items())))
    for j, (d, u, c, h, low, high) in enumerate(rows):
        assert d * u > 0 and rev[rev[j]] == j
        assert c + sum(w for k, w in low) == d and h + sum(w for k, w in high) == u
        assert all(sum(states[k]) + 1 == sum(states[j]) for k, w in low)
        assert all(sum(states[k]) - 1 == sum(states[j]) for k, w in high)
        assert rows[rev[j]][:4] == (u, d, h, c)
        assert dict(rows[rev[j]][4]) == {rev[k]: w for k, w in high}
    return rows, rev, lookup


def primes(number):
    # Untrusted modular proposal. Only the verification of the resulting
    # integer polynomial is part of the certificate.
    from math import isqrt

    sieve = bytearray([1]) * (1 << 14)
    for i in range(2, isqrt(len(sieve)) + 1):
        for j in range(i * i, len(sieve), i):
            sieve[j] = 0
    small = [i for i in range(3, 8193, 2) if sieve[i]]
    p = (1 << 26) - 1
    out = []
    while len(out) < number:
        if all(p % q for q in small):
            out.append(p)
        p -= 2
    return out


def plan(rows, lookup, pr):
    s = [sum(x) for x in lookup]
    divisions = {}
    eye = np.ones(len(pr))
    array = np.asarray(pr, dtype=np.int64)
    for d in {row[0] for row in rows}:
        # Solve for the inverse by reducing the modulus first.
        residues = {p % d: (-pow(p, -1, d)) % d for p in pr} if d > 1 else {}
        if d == 1:
            divisions[d] = eye
        else:
            nums = np.array([residues[p % d] for p in pr], dtype=np.int64)
            v = (array * nums + 1) // d
            divisions[d] = np.where(v > array // 2, v - array, v).astype(float)
    ranges = []
    for level in sorted(set(s)):
        a = s.index(level)
        b = a + s.count(level)
        ranges.append((a, b))
    for j, (a, b) in enumerate(ranges):
        l = ranges[max(0, j - 1)][0]
        h = ranges[min(len(ranges) - 1, j + 1)][1]
        mat = np.zeros((b - a, h - l))
        for i in range(a, b):
            d, u, _c, _e, low, high = rows[i]
            mat[i - a, i - l] = -u
            for dest, w in low + high:
                mat[i - a, dest - l] = w
        yield (
            slice(a, b),
            slice(l, h),
            mat,
            np.stack([divisions[row[0]] for row in rows[a:b]]),
        )


@np.errstate(over="ignore", invalid="ignore", divide="ignore")
def moments(rows, rev, lookup, pr, degree, seed):
    blocks = list(plan(rows, lookup, pr))
    rng = np.random.default_rng(seed)
    a = rng.integers(0, 1024, len(rows)).astype(float)
    v = rng.integers(0, 256, len(rows))
    z = np.broadcast_to((v + v[rev])[:, None], (len(v), len(pr))).astype(
        float, order="C"
    )
    assert z.flags.c_contiguous
    p = np.array(pr, dtype=float)
    inv = 1 / p
    scratch = np.empty((max(len(b[2]) for b in blocks), len(p)))
    tmp = scratch.copy()
    out = np.empty((degree + 1, len(p)), dtype=np.int64)
    observer = a + a[rev]
    # Paired moments of T^j + T^(-j), using a single symmetric projection.
    for j in range(degree + 1):
        out[j] = observer @ z
        if j == degree:
            break
        for dest, source, A, scale in blocks:
            y = scratch[: len(A)]
            t = tmp[: len(A)]
            np.matmul(A, z[source], out=y)
            np.multiply(y, inv, out=t)
            np.rint(t, out=t)
            t *= p
            y -= t
            y *= scale
            np.multiply(y, inv, out=t)
            np.rint(t, out=t)
            t *= p
            np.subtract(y, t, out=z[dest])
    return out


def transform(arr, p):
    # Symmetric random walk on the exponent, reflecting at zero.
    data = arr % p
    work = data.copy()
    for i in range(1, len(arr)):
        last = len(arr) - i
        work[0] = 2 * data[1]
        np.add(data[2 : last + 1], data[: last - 1], out=work[1:last])
        data, work = work, data
        if i % 33 == 0:
            data[:last] %= p
        arr[i] = data[0] % p
    arr[0] %= p
    return arr


def recurrence(arr, pr):
    # Generic two-step Berlekamp–Massey across moduli.
    K = len(pr)
    n = len(arr) // 2
    seq = np.ascontiguousarray(arr[::-1].T)
    old = np.zeros((K, n + 2))
    val = old.copy()
    old[:, 0] = val[:, 0] = 1
    div = np.ones(K)
    p = np.array(pr, dtype=np.int64)
    mod = p[:, None].astype(float)
    rec = 1 / mod
    good = np.ones(K, bool)
    buf = np.empty_like(old)
    tmp = buf.copy()
    for i in range(2 * n):
        a = i // 2
        k = a + 1 + (i % 2)
        pos = 2 * n - 1 - i
        diff = (
            np.einsum(
                "ij,ij->i",
                seq[:, pos : pos + k],
                val[:, :k].astype(np.int64),
                optimize=False,
            )
            % p
        )
        good &= diff != 0
        factor = diff * div
        factor -= np.rint(factor / p) * p
        length = a + int(i == 0 or i % 2 == 1)
        scaled = buf[:, :length]
        t = tmp[:, :length]
        np.multiply(old[:, :length], factor[:, None], out=scaled)
        if i % 2 == 0:
            old[:, : a + 1] = val[:, : a + 1]
            div = np.array(
                [pow(d, -1, q) if d else 0 for d, q in zip(diff.tolist(), pr)], float
            )
            div -= np.rint(div / p) * p
        target = val[:, 1 : a + 2] if length == a + 1 else val[:, 2 : a + 2]
        # On odd steps B is the old polynomial of degree a.
        target -= scaled
        np.multiply(target, rec, out=t)
        np.rint(t, out=t)
        t *= mod
        target -= t
    return val[:, : n + 1].astype(np.int64), good


def reconstruct(rows, rev, lookup, n, seed=7, extra=0):
    determinant = prod(row[0] for row in rows)
    degree = len(rows) - n
    ps = primes((determinant.bit_length() * 105 // 100 + 180) // 25 + extra)
    P = np.array(ps, dtype=np.int64)
    seq = transform(moments(rows, rev, lookup, ps, degree, seed), P)
    residues, ok = recurrence(seq, ps)
    residues = (residues * np.asarray([determinant % p for p in ps])[:, None]) % P[
        :, None
    ]
    primes_ok = P[ok].tolist()
    modulus = prod(primes_ok)
    factors = [(modulus // p) * pow(modulus // p, -1, p) for p in primes_ok]
    center = modulus // 2
    coefficients = []
    for column in residues[ok].T.tolist():
        x = sum(k * v for k, v in zip(column, factors))
        coefficients.append((x + center) % modulus - center)
    assert abs(coefficients[0]) == determinant
    z = [coefficients[0]]
    for i, c in enumerate(coefficients[1:], 1):
        z = [a + b for a, b in zip(z + [0, 0], [0, 0] + z)]
        z[i] += c
    for i in range(1, len(z)):
        z[i] -= z[i - 1]
    assert z.pop() == 0
    g = gcd(*z)
    return [c // g for c in z]


def solve(n, data, q):
    rows, rev, lookup = data
    D = len(q) - 1
    assert D % 2 == 1 and q == q[::-1] and q[0] > 0
    m = len(rows)
    c = lookup[0, 1, 0, 0]
    t = lookup[0, 0, 0, 1]
    # The coefficients are in ascending degree. The middle residual tests
    # the untrusted input against the entire exact polynomial system.
    prev = [0] * m
    a = [0] * (D + 1)
    a[-1] = q[0]
    b = a.copy()
    for j in range(1, 1 + D // 2):
        f = []
        for i, (down, up, _, sink, low, high) in enumerate(rows):
            rhs = sink * q[j - 1] - up * prev[i]
            for l, w in low:
                rhs += f[l] * w
            for l, w in high:
                rhs += prev[l] * w
            y, h = divmod(rhs, down)
            if h:
                factor = down // gcd(h, down)
                f = [u * factor for u in f]
                a = [u * factor for u in a]
                b = [u * factor for u in b]
                q = [u * factor for u in q]
                prev = [u * factor for u in prev]
                y, h = divmod(rhs * factor, down)
                assert h == 0
            f.append(y)
        a[j] = f[c]
        b[j] = f[t]
        a[D - j] = q[j] - f[rev[c]]
        b[D - j] = q[j] - f[rev[t]]
        prev = f
    mid = q[D // 2]
    g = [mid - prev[l] for l in rev]
    for i, (down, up, _, sink, low, high) in enumerate(rows):
        assert down * g[i] + up * prev[i] == sink * mid + sum(
            g[l] * w for l, w in low
        ) + sum(prev[l] * w for l, w in high)
    return a, b, q


def verify_full(n, core, tip, q):
    N = 2 * n + 2
    endpoints = (2 * n, 2 * n + 1)
    nbr = [set() for i in range(N)]
    for i, j in product(range(2 * n), repeat=2):
        if i != j:
            nbr[i].add(j)
    for v in range(2 * n):
        leaf = endpoints[v // n]
        nbr[leaf].add(v)
        nbr[v].add(leaf)
    i, j = endpoints
    nbr[i].add(j)
    nbr[j].add(i)
    degree = [len(s) for s in nbr]
    scale = lcm(*degree)
    mask = (1 << n) - 1

    def key(S):
        x = (S & mask).bit_count(), (S >> (2 * n)) & 1
        y = ((S >> n) & mask).bit_count(), S >> (2 * n + 1)
        return min(x, y) + max(x, y)

    group = [key(S) for S in range(1 << N)]
    full = (1 << N) - 1
    ids = {t: i for i, t in enumerate(sorted(set(group[1:full])))}
    m = len(ids)
    edges = {}
    for S in range(1, full):
        row = defaultdict(int)
        for u, A in enumerate(nbr):
            mutant = S >> u & 1
            for v in A:
                if S >> v & 1 != mutant:
                    row[group[S ^ (1 << v)], mutant] += scale // degree[u]
        assert edges.setdefault(group[S], row) == row

    rng = Random(87921 + n)
    for den in (5, 11, 17):
        num = den + rng.randrange(1, den)
        M = [[0] * (m + 1) for _ in range(m)]
        for state, h in ids.items():
            for (target, up), rate in edges[state].items():
                w = rate * (num if up else den)
                M[h][h] += w
                if target in ids:
                    M[h][ids[target]] -= w
                elif target == group[-1]:
                    M[h][-1] += w
                else:
                    assert target == group[0]
        div = 1
        for i, row in enumerate(M):
            assert row[i] > 0
            for nxt in M[i + 1 :]:
                for j in range(i + 1, m + 1):
                    y = nxt[j] * row[i] - nxt[i] * row[j]
                    nxt[j], rem = divmod(y, div)
                    assert rem == 0
            div = row[i]
        sol = {group[0]: Q(0), group[full]: Q(1)}
        values = [Q(0)] * m
        for i in reversed(range(m)):
            values[i] = (
                Q(M[i][-1]) - sum(M[i][j] * values[j] for j in range(i + 1, m))
            ) / M[i][i]
        sol.update((t, values[i]) for t, i in ids.items())
        for state, row in edges.items():
            assert (
                sum(
                    rate * (num if up else den) * (sol[target] - sol[state])
                    for (target, up), rate in row.items()
                )
                == 0
            )

        def ev(poly, num=num, den=den):
            acc = 0
            for v in reversed(poly):
                acc = acc * Q(num, den) + v
            return acc

        for i in range(N):
            assert sol[group[1 << i]] == ev(core if i < 2 * n else tip) / ev(q)
    print("all labeled states", 1 << N, "three exact comparisons", flush=True)


def gap(a, q, N):
    # r^(N-1) q - (1 + ... + r^(N-1)) a. Strip common zeros.
    v = 0
    co = []
    for i in range(len(q) + N - 1):
        if i < len(a):
            v += a[i]
        if i >= N:
            v -= a[i - N]
        co.append((q[i - N + 1] if i >= N - 1 else 0) - v)
    assert not any(co[: N - 1]) and not co[-1]
    return co[N - 1 : -1]


def horner(a, x):
    # Reversed polynomial and x times its derivative at x / S.
    # Each output is a lower bound after scaling by 2^100.
    u = v = 0
    for i, t in enumerate(a):
        t <<= 100
        u = ((u * x) >> BITS) + t
        v = ((v * x) >> BITS) + (len(a) - 1 - i) * t
    return u, v


BITS = 45
S = 1 << BITS


def peak(c, d):
    err = len(c)
    lo, hi = 0, S
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        y, z = horner(c, mid)
        u, v = horner(d, mid)
        if z * u > (y + err) * (v + err):
            lo = mid
        else:
            assert (z + err) * (u + err) < y * v
            hi = mid
    bot = Q(horner(c, lo)[0], horner(d, hi)[0] + err)
    top = Q(horner(c, hi)[0] + err, horner(d, lo)[0])
    assert 0 < lo < hi < S and top - bot < Q(1, 10**10)
    return Q(S, hi), Q(S, lo), bot, top


def classify(n, a, b, q):
    N = 2 * n + 2
    assert min(q) > 0
    c = gap(a, q, N)
    t = gap(b, q, N)
    assert min(c) > 0 and max(t) < 0
    d = [u - v for u, v in zip(c, t)]
    assert (
        (n + 1) * c[0] < d[0] and (n + 1) * c[-1] == d[-1] and (n + 1) * c[-2] > d[-2]
    )
    assert (n + 1) * sum(c) == sum(d)
    falling = False
    for i in range(1, len(c)):
        change = c[i] * d[i - 1] - c[i - 1] * d[i]
        if change < 0:
            falling = True
        if falling:
            assert change <= 0
    # Coefficients after division of the uniform gap by r-1.
    total = 0
    for u, v in zip(c, d):
        total += v - (n + 1) * u
        assert total >= 0
    assert total == 0
    if N == 12:
        # 17% tip placement. Check graph minus benchmark at three fitnesses.
        for r, sign in [(Q(101, 100), 1), (Q(4, 3), -1), (Q(10), 1)]:
            value = 0
            for u, v in zip(reversed(c), reversed(d)):
                value = value * r + 17 * v - 100 * u
            assert sign * value > 0
    return Q(c[0], d[0]), *peak(c, d)


def certify(n):
    data = chain(n)
    a, b, q = solve(n, data, reconstruct(*data, n))
    bounds = classify(n, a, b, q)
    if n <= 6:
        verify_full(n, a, b, q)
    return a, b, q, bounds


def enclose(x, y):
    # Print outward-rounded bounds at a fixed scale.
    scale = 10**10
    return [x * scale // 1, -((-y * scale) // 1)]


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if len(sys.argv) == 3 and sys.argv[1] == "--polynomials":
        order = int(sys.argv[2])
        assert 6 <= order <= LIMIT and order % 2 == 0
        n = order // 2 - 1
        a, b, q, _ = certify(n)
        sys.set_int_max_str_digits(0)
        print(
            json.dumps(
                {
                    "order": order,
                    "core": a,
                    "tip": b,
                    "denominator": q,
                    "uniform_numerator": [n * x + y for x, y in zip(a, b)],
                    "uniform_denominator": [(n + 1) * x for x in q],
                }
            )
        )
        return
    previous = None
    for n in range(2, LIMIT // 2):
        _, _, _, bounds = certify(n)
        left, r0, r1, p0, p1 = bounds
        m0, m1 = (n + 1) * p0 - 1, (n + 1) * p1 - 1
        assert 1 < r0 < r1 and 0 < m0 < m1
        if previous:
            last_left, last_r0, last_p0, last_m0, last_m1 = previous
            assert left < last_left and r1 < last_r0 and p1 < last_p0
            if n <= 5:
                assert last_m1 < m0
            else:
                assert m1 < last_m0
        previous = left, r0, p0, m0, m1
        print(
            2 * n + 2,
            enclose(left, left),
            enclose(r0, r1),
            enclose(p0, p1),
            enclose(m0, m1),
            flush=True,
        )
    print(json.dumps({"interval": [str(LIMIT)] * 2}))


if __name__ == "__main__":
    main()
