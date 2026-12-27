"""Longer stopped folds for uniform RNA, mrcoven94-7.
Extends the block, gap and two-ended code from #604, #565 and #333.
"""

import gc
import json
import os
import resource
import sys
import time
from fractions import Fraction

if not __debug__:
    raise SystemExit(1)
for key in (
    "VECLIB_MAXIMUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
):
    os.environ[key] = "1"
import numpy as np

start = time.monotonic_ns()


def log(*args):
    print(
        (time.monotonic_ns() - start) // 1000000,
        "ms",
        *args,
        file=sys.stderr,
        flush=True,
    )


D = np.int32(5000)
mu = np.int32(1776)
K = 12
P = [4**i for i in range(17)]
pair = np.zeros((4, 4), bool)
for i, j in [(0, 3), (1, 2), (2, 3)]:
    pair[i, j] = pair[j, i] = True


def flip(a):
    return np.arange(P[a]) ^ ((P[a] - 1) // 3)


def scores(K):
    """All words in lexicographic order, decomposition at the first letter."""
    N = [np.zeros(P[k], np.int8) for k in range(5)]
    for k in range(5, K + 1):
        n = np.tile(N[k - 1], 4)
        for i in range(4, k):
            z = n.reshape(4, P[i - 1], 4, P[k - i - 1])
            for l, r in zip(*pair.nonzero()):
                part = z[l, :, r]
                np.maximum(part, N[i - 1][:, None] + N[k - i - 1] + 1, out=part)
        N.append(n)
    return N


def av4(z):
    assert z.shape[-1] == 4
    return (z[..., 0] + z[..., 1] + z[..., 2] + z[..., 3]) >> 2


def avg(t, axis):
    assert axis in (1, 2) and t.shape[axis] == 4
    if axis == 1:
        return (t[:, 0] + t[:, 1] + t[:, 2] + t[:, 3]) >> 2
    return (t[:, :, 0] + t[:, :, 1] + t[:, :, 2] + t[:, :, 3]) >> 2


def closed_gap(N, K, mu, D, r, old):
    """F[c][t] consumes all saved and trailing letters, allowing fresh draws."""
    F = [[n.astype(np.int32) * D - t * mu for t, n in enumerate(N[: r + 1])]]

    # The preceding pass also supplies an exit when only the tail remains.
    for t in range(3, r + 1):
        if t in old:
            np.maximum(F[0][t], old[t], out=F[0][t])
    for c in range(1, K - 1):
        m = min(K - c, r)
        Z = []
        for t in range(m + 1):
            z = np.repeat(F[c - 1][t].reshape(-1, P[t]), 4, axis=0) - mu
            z = z.reshape(-1, 4, P[t])
            np.maximum(
                z, N[c + t].reshape(z.shape).astype(np.int32) * D - (c + t) * mu, out=z
            )
            # Ignore the old gap. The earlier policy consumes XY and all its reads.
            if c + t in old:
                np.maximum(z, old[c + t].reshape(z.shape), out=z)
            for j in range(1, t + 1):
                u = z.reshape(-1, 4, P[j - 1], 4, P[t - j])
                val = F[c - 1][t - j].reshape(-1, 1, P[t - j]) + D - (j + 1) * mu

                for x, y in zip(*pair.nonzero()):
                    q = u[:, x, :, y]
                    np.maximum(q, val, out=q)
            Z.append(z.ravel())
        for t in reversed(range(m)):
            np.maximum(Z[t], av4(Z[t + 1].reshape(-1, 4)), out=Z[t])
        # The next opener layer only uses Z. The base folds need t <= 2.
        del F[c - 1][3:]
        F.append(Z)
    del F[-1][3:]
    return F


def extend(N, J, K, mu, D):
    """One pass, streamed by prefix. Put the last two digits first in each tile."""
    F = closed_gap(N, 11, np.int32(mu), np.int32(D), 5, J)
    F = [[pack(y) for y in T] for T in F]
    Z = {12: J[12].copy()}
    b = K - 10
    flip12 = flip(12 - b)
    tmp = np.empty(P[K - b], np.int16)
    data = {}
    cache = {}
    for k in range(13, K + 1):
        terms = []
        splits = [(c, 0) for c in range(k - 12, 10)]
        for c in range(1, 10):
            for t in (1, 2):
                w = k - c - t
                if 5 <= w <= 11 and (k == 13 or w % 2):
                    splits.append((c, t))
        for c, t in splits:
            d = max(0, b - c)
            w = k - c - t
            if (w, t) not in cache:
                a = J[w] if not t else N[w] * D - w * mu
                cache[w, t] = a.reshape(-1, P[2 - t]).T.copy()
            a = cache[w, t].reshape(P[2 - t], P[d], -1).transpose(1, 0, 2)
            f = F[c][t]
            assert (
                -32768
                <= int(a.min()) + int(f.min())
                <= int(a.max()) + int(f.max())
                <= 32767
            )
            terms.append((c, t, a, F[c][t].reshape(P[c], P[t])))
        data[k] = terms
    for q in list(range(0, P[b - 1])) + list(range(2 * P[b - 1], 3 * P[b - 1])):
        prev = None
        for k in reversed(range(13, K + 1)):
            z = np.empty(P[k - b], np.int16)
            for i, (c, t, a, f) in enumerate(data[k]):
                m = P[max(0, c - b)]
                l = q // P[max(0, b - c)] * m
                v = (tmp[: z.size] if i else z).reshape(P[2 - t], P[t], m, -1)
                np.add(
                    a[q % len(a), :, None, None, :],
                    f[l : l + m].T[None, :, :, None],
                    out=v,
                )
                if i:
                    np.maximum(z, tmp[: z.size], out=z)
            # The next length has already averaged away its final digit.
            # Its first axis now indexes our last digit. Rotate the other one.
            w = z.reshape(4, 4, -1)
            if k < K:
                np.maximum(w, prev.reshape(4, -1, 4).transpose(2, 0, 1), out=w)
            vals = (w[:, 0].astype(np.int32) + w[:, 1] + w[:, 2] + w[:, 3]) >> 2
            prev = vals
        # The preceding digit returns to its original place after averaging.
        u = Z[12].reshape(P[b], -1)[q]
        np.maximum(u, prev.T.ravel(), out=u)
        Z[12].reshape(P[b], -1)[q ^ (P[b] - 1) // 3] = u[flip12]

    audit_extension(N, J, F, Z, K)
    gc.collect()  # Release the recursive test closure and the tables it references.
    del cache, data, terms, a, f, F
    for k in reversed(range(3, 12)):
        Z[k] = np.maximum(J[k], drop(Z[k + 1].reshape(-1, 4), 1).ravel())
    log(
        K,
        [int(Z[k].sum()) // P[k] for k in (4, 7, 9)],
        int(Z[6].max()),
        resource.getrusage(0).ru_maxrss,
    )
    return Z


def build(N, mu, D):
    mu, D = np.int16(mu), np.int16(D)
    J = {}
    for k in range(12, 2, -1):
        z = N[k] * D - k * mu
        if k < 12:
            v = drop(J[k + 1].reshape(-1, 4), 1).ravel()
            z = v if k < 5 else np.maximum(z, v)
        J[k] = z
    for K in [13] * 5 + [14] * 4 + [15] * 15 + [16] * 9:
        J = extend(N, J, K, mu, D)

    return J


def expand(t, a, b):
    """Insert the odd first letters using the simultaneous XOR symmetry."""
    w = t.reshape(2, -1, P[b])
    z = np.empty((4, P[a - 1], P[b]), t.dtype)
    z[::2] = w
    for i in range(2):
        z[2 * i + 1] = w[i][flip(a - 1)][:, flip(b)]
    return z.reshape(P[a], P[b])


def drop(t, side):
    if t.dtype == np.int16:
        if side == 0:
            v = t.reshape(-1, 4, t.shape[1])
            return (
                (v[:, 0].astype(np.int32) + v[:, 1] + v[:, 2] + v[:, 3]) >> 2
            ).astype(np.int16)
        v = t.reshape(t.shape[0], -1, 4)
        return (
            (v[:, :, 0].astype(np.int32) + v[:, :, 1] + v[:, :, 2] + v[:, :, 3]) >> 2
        ).astype(np.int16)
    if side == 0:
        return avg(t.reshape(-1, 4, t.shape[1]), 1)
    return avg(t.reshape(t.shape[0], -1, 4), 2)


def refill(H, w, A):
    """Backward induction on reveals. Use both orientations at equal sizes."""
    U = {}
    for (a, b), t in H.items():
        for u, v, side in [(a - 1, b, 0), (a, b - 1, 1)]:
            if a == b and side == 0:
                continue
            cand = expand(drop(t, side), u, v)
            if (u, v) in U:
                np.maximum(U[u, v], cand, out=U[u, v])
            else:
                U[u, v] = cand
                if u != v:
                    U[v, u] = cand.T
            if u == v:
                U[u, v] = np.maximum(U[u, v], U[u, v].T)
    del cand
    for m in reversed(range(w - 1)):
        for a in range((m + 1) // 2, min(m, A) + 1):
            b = m - a
            v = drop(U[a + 1, b], 0) if (a + 1, b) in U else None
            if (a, b + 1) in U:
                u = drop(U[a, b + 1], 1)
                v = u if v is None else np.maximum(v, u)
            if v is not None:
                U[a, b] = v
                if a != b:
                    U[b, a] = U[a, b].T
    return U


def gaps(U, w, A, mu, one, C):
    """layers[t] indexes the saved prefix, t known letters past the gap, and R."""
    G = {}
    for b in range(w - A, A + 1):
        a = w + 1 - b
        G[0, b] = U[0, b].astype(np.int32)
        for c in range(1, min(a - 3, C) + 1):
            G[c, b] = np.empty((P[c], P[b]), np.int32)
        chunk = 2**19 // P[a - 2]
        for i in range(0, P[b], chunk):
            idx = slice(i, i + chunk)
            layers = {
                t: U[t, b][:, idx].reshape(1, P[t], -1).astype(np.int32)
                for t in range(min(5, a - 2))
            }
            for c in range(1, min(a - 3, C) + 1):
                r = min(a - 2 - c, 4)
                z = U[c + r, b][:, idx].reshape(P[c - 1], 4, P[r], -1).astype(one.dtype)
                # Either keep all, discard the last saved base, or pair it.
                np.maximum(z, layers[r][:, None] - mu, out=z)
                for j in range(1, r + 1):
                    # Axes: shorter prefix, opener, skipped bases, closer, tail, R.
                    view = z.reshape(P[c - 1], 4, P[j - 1], 4, P[r - j], -1)
                    cand = layers[r - j] + one - (j + 1) * mu
                    for x, y in zip(*pair.nonzero()):
                        q = view[:, x, :, y]
                        np.maximum(q, cand[:, None], out=q)
                z = z.reshape(P[c], P[r], -1)
                layers = {r: z}
                for t in reversed(range(r)):
                    z = avg(z.reshape(P[c], P[t], 4, -1), 2)
                    layers[t] = z
                G[c, b][:, idx] = z[:, 0]
    return G


def skip_left(H, a, b, y):
    """H after dropping L[0], with R[0]=y. At equal sizes first swap sides."""
    n, m = P[a - 1], P[b - 1]
    if a == b:
        h = H[b, a - 1][y // 2 * m : (y // 2 + 1) * m]
        if y % 2:
            z = np.empty((n, m), h.dtype)
            for i in range(0, m, 128):
                z[:, i : i + 128] = h[flip(b - 1)[i : i + 128]][:, flip(a - 1)].T
            return z
        return np.ascontiguousarray(h.T)
    h = H[a - 1, b].reshape(2, n // 4, 4, m)
    z = np.empty((4, n // 4, m), h.dtype)
    z[::2] = h[:, :, y]
    for i in range(0, n // 4, 128):
        z[1::2, i : i + 128] = h[:, :, y ^ 1][:, flip(a - 2)[i : i + 128]][
            :, :, flip(b - 1)
        ]
    return z.reshape(n, m)


def pack(v):
    assert -32768 <= v.min() <= v.max() <= 32767
    return v.astype(np.int16)


def sweep(H, w, A, mu, D, N, J, grow=False):
    """In grow mode save decision values. Otherwise reduce them into TH."""
    C = 4
    U = refill(H, w, A)
    G = gaps(U, w, A, mu, D, C)
    U = {
        k: v
        for k, v in U.items()
        if sum(k) == w - 1 or sum(k) <= w - 4 or k == (A, w - 1 - A - 1)
    }
    G = {k: pack(v) for k, v in G.items()}
    assert all(
        v.dtype == np.int16 and v.shape == (P[a] // 2, P[b]) for (a, b), v in H.items()
    )
    assert all(-20000 <= int(v.min()) <= int(v.max()) <= 18000 for v in H.values())
    for (c, b), g in G.items():
        j = J[w + 1 - b - c]
        assert (
            -32768
            <= int(g.min()) + int(j.min())
            <= int(g.max()) + int(j.max())
            <= 32767
        )
    out = {}
    assert grow or w % 2
    for a in range((w + 2) // 2, A + 2 - int(grow and w % 2 == 0)):
        b = w + 1 - a
        n, m = P[a - 1], P[b - 1]
        if grow:
            out[a, b] = np.empty((2 * n, 4 * m), np.int16)
        elif a <= A:
            out[a, b - 1] = np.empty((2 * n, m), np.int16)
        for y in range(4):
            u = skip_left(H, a, b, y)
            R = slice(y * m, (y + 1) * m)
            for x in (0, 2):
                if a == b and not grow and x == 2 and y < 2:
                    continue
                X = slice(n * (x // 2), n * (x // 2 + 1))
                cols = slice(y * (m // 4), (y + 1) * (m // 4))
                g1 = [
                    G[c, b][x * P[c - 1] : (x + 1) * P[c - 1], R]
                    for c in range(1, min(a - 3, C) + 1)
                ]
                if a <= A:
                    g2 = [
                        G[c, a][y * P[c - 1] : (y + 1) * P[c - 1]]
                        for c in range(1, min(b - 3, C) + 1)
                    ]
                chunk = min(n, 2**16 // m)
                assert n % chunk == 0 and chunk % 4 == 0
                tmp = np.empty((chunk, m), np.int16)
                t = np.empty_like(tmp)
                for i in range(0, n, chunk):
                    j = i + chunk
                    L = slice(x * n + i, x * n + j)

                    def offer(dest, r, s):
                        buf = tmp.reshape(dest.shape)
                        np.add(r, s, out=buf)
                        np.maximum(dest, buf, out=dest)

                    if a <= A:
                        np.maximum(u[i:j], H[a, b - 1][X][i:j], out=t)
                    else:
                        t[:] = u[i:j]
                    t -= np.int16(mu)
                    if pair[x, y]:
                        offer(t, U[a - 1, b - 1][i:j], D - 2 * mu)
                    # Skip the rightmost position, then pair the new extremes.
                    if a > A:
                        for r in range(4):
                            if pair[x, r]:
                                v = t[:, r * (m // 4) : (r + 1) * (m // 4)]
                                np.maximum(v, U[a - 1, b - 2][i:j] + D - 3 * mu, out=v)
                    offer(t, J[a][L, None], G[0, b][:, R])
                    for c, g in enumerate(g1, 1):
                        size = P[a - c]
                        if size <= chunk:
                            offer(
                                t.reshape(-1, size, m),
                                g[i // size : j // size, None],
                                J[a - c][None, :, None],
                            )
                        else:
                            offer(
                                t,
                                g[i // size],
                                J[a - c][i % size : i % size + chunk, None],
                            )
                    for k in range(5, a, 2):
                        size = P[a - k]
                        if size <= chunk:
                            v = N[k][L.start // size : L.stop // size] * D - k * mu
                            offer(
                                t.reshape(-1, size, m),
                                v[:, None, None],
                                U[a - k, b][None, :, R],
                            )
                        else:
                            offer(
                                t,
                                U[a - k, b][i % size : i % size + chunk, R],
                                N[k][L.start // size] * D - k * mu,
                            )
                    if a <= A:
                        offer(t, G[0, a][:, L].T, J[b][R])
                        for c, g in enumerate(g2, 1):
                            offer(
                                t.reshape(chunk, P[c - 1], -1),
                                g[:, L].T[:, :, None],
                                J[b - c],
                            )
                        for k in range(5, b, 2):
                            v = N[k][y * P[k - 1] : (y + 1) * P[k - 1]] * D - k * mu
                            offer(
                                t.reshape(chunk, P[k - 1], -1),
                                U[a, b - k][L, None, :],
                                v[None, :, None],
                            )
                    if grow:
                        out[a, b][X, R][i:j] = t
                        continue
                    if a <= A:
                        out[a, b - 1][X, cols][i:j] = drop(t, 1)
                    if a == b and x == 0 and y >= 2:
                        # Reverse, and if y=3 flip both words. Reduce over the
                        # last digit of L to cover the omitted (2,0),(2,1).
                        block = drop(t, 0).T
                        startcol = (y - 2) * (n // 4)
                        if y == 3:
                            ri = flip(a - 1) + n
                            ci = (
                                np.arange(i // 4, j // 4) ^ ((P[a - 2] - 1) // 3)
                            ) + startcol
                            out[a, b - 1][np.ix_(ri, ci)] = block
                        else:
                            out[a, b - 1][n:, i // 4 : j // 4] = block
                    if a > b:
                        dest = out[a - 1, b][
                            x // 2 * (n // 4) + i // 4 : x // 2 * (n // 4) + j // 4, R
                        ]
                        np.maximum(dest, drop(t, 0), out=dest)

            del u
    return out


def audit_extension(N, J, F, Z, K):
    """Literal word recurrence, including the innermost four-way choices."""
    from random import Random

    rng = Random(8900 + K)

    def at(array, word):
        n = 0
        for x in word:
            n = 4 * n + x
        return int(array[n])

    def extension(s):
        k = len(s)
        best = -(10**9)
        if k == 12:
            best = at(J[12], s)
        else:
            for c in range(1, 10):
                if k - c <= 12:
                    best = max(best, at(J[k - c], s[c:]) + at(F[c][0], s[:c]))
                for t in (1, 2):
                    w = k - c - t
                    if 5 <= w <= 11 and (k == 13 or w % 2):
                        best = max(
                            best,
                            at(N[w], s[c:-t]) * int(D)
                            - w * int(mu)
                            + at(F[c][t], s[:c] + s[-t:]),
                        )
        if k < K:
            best = max(best, sum(extension(s + (i,)) for i in range(4)) // 4)
        return best

    for i in range(16):
        s = (i % 4,) + tuple(rng.getrandbits(2) for _ in range(11))
        assert extension(s) == at(Z[12], s)


def controls(N):
    """Independent traceback, gap transition audit and concrete policy paths."""
    from functools import lru_cache
    from random import Random

    alphabet = "ACGU"
    legal = {"AU", "UA", "CG", "GC", "GU", "UG"}
    for x in range(4):
        for y in range(4):
            assert (
                (alphabet[x] + alphabet[y] in legal)
                == pair[x, y]
                == pair[y, x]
                == pair[x ^ 1, y ^ 1]
            )

    def check(s, arcs, reward):
        assert len(arcs) == reward
        assert len({p for e in arcs for p in e}) == 2 * reward
        for i, j in arcs:
            assert 0 <= i < j < len(s) and j - i >= 4 and s[i] + s[j] in legal
            assert all(not (i < u < j < v or u < i < v < j) for u, v in arcs)

    def fold(s):
        @lru_cache(None)
        def f(i, j):
            if j - i < 5:
                return ()
            best = f(i, j - 1)
            for u in range(i, j - 4):
                if s[u] + s[j - 1] in legal:
                    val = f(i, u) + ((u, j - 1),) + f(u + 1, j - 1)
                    if len(val) > len(best):
                        best = val
            return best

        code = sum(alphabet.index(x) * P[len(s) - 1 - i] for i, x in enumerate(s))
        a = f(0, len(s))
        check(s, a, int(N[len(s)][code]))
        return a

    rng = Random(333471)
    for k in range(K + 1):
        for _ in range(80):
            fold("".join(alphabet[rng.getrandbits(2)] for _ in range(k)))

    # Exhaust all stack depths, lookahead counts and pop lengths, with the
    # smallest permitted gap. The pair inside the gap stands for its contents.
    for c in range(1, 10):
        for t in range(6):
            for j in range(1, t + 1):
                for p in sorted(legal):
                    s = (
                        "A" * (c - 1)
                        + p[0]
                        + "CAAAG"
                        + "A" * (j - 1)
                        + p[1]
                        + "A" * (t - j)
                    )
                    check(s, [(c, c + 4), (c - 1, c + 4 + j)], 2)
                    assert c + 4 + j - (c - 1) >= 6
                    # Every survivor lies outside the pop interval.
                    assert len(s[c + 5 + j :]) == t - j
            # Discarding an opener leaves the previous gap intact.
            assert (c + 5) - (c - 2) > 5

    # For local folds the suffix and prefix of surviving indices may be
    # joined by a later arc. Test that lift for every block size/offset.
    for k in range(5, K + 1):
        for c in range(11):
            middle = "G" + "A" * (k - 2) + "U"
            s = "A" + "C" * c + middle + "G" * 3 + "U"
            inner = fold(middle)
            assert inner
            lifted = [(c + 1 + i, c + 1 + j) for i, j in inner]
            check(s, lifted + [(0, len(s) - 1)], len(inner) + 1)
    # Forced available actions, including both ways to fold the middle
    # of a stopped block. This is a test of rewards, not of optimality.
    word = (
        "AA"
        + "CUUUG"
        + "GAC"
        + "GU"
        + "GAAAC"
        + "AC"
        + "GAU"
        + "G"
        + "ACGU" * 200
        + "UUU"
    )
    for reverse in (False, True):
        for t in (0, 1, 2):
            s = word[::-1] if reverse else word
            live = list(range(len(s)))
            if reverse:
                live.reverse()
            arcs = []
            reward = 0

            def link(i, j):
                nonlocal reward
                arcs.append(tuple(sorted((i, j))))
                reward += 1

            def remove(start, k):
                nonlocal reward
                block = live[start : start + k]
                text = "".join(s[i] for i in block)
                code = int("".join(str(alphabet.index(x)) for x in text), 4)
                reward += int(N[k][code])
                for i, j in fold(text):
                    arcs.append(tuple(sorted((block[i], block[j]))))
                del live[start : start + k]

            def pop(c, j):
                link(live[c - 1], live[c + j - 1])
                del live[c - 1 : c + j]

            # Restore a (7,7) decision before each ordinary action.
            # Inward words, read from the outer positions of the live list.
            def read(n):
                assert n + 7 <= len(live)
                return "".join(s[i] for i in live[:n])

            assert read(7) == "AACUUUG"
            live.pop(0)
            live.pop()
            link(live.pop(0), live.pop())
            remove(0, 5)
            # Save GAC. Grow the four known block letters to 7+t.
            # t=0 uses a recursive call on five letters, t>0 an
            # interior excision with t known letters on its far side.
            assert read(3 + 7 + t) == "GACGUGAAAC" + "AC"[:t]
            remove(3 + 2, 5)
            look = t
            for c, z in ((5, "A"), (4, "C")):
                look = max(look, 1)
                assert read(c + look)[c] == z
                pop(c, 1)
                look -= 1
            assert look == 0
            # The outer stack sees 2,3,4 letters at successive depths.
            assert read(3 + 2) == "GACGA"
            pop(3, 1)
            assert read(2 + 3) == "GAAUG"
            live.pop(1)
            assert read(1 + 4) == "GAUGA"
            pop(1, 2)
            link(live.pop(0), live.pop())
            check(s, arcs, reward)
            assert reward == 8
    # Shorten a block before a fold across a previously removed hairpin.
    for k in (11, 12):
        for omit in range(k):
            for cut in range(1, k):
                s = ("GACU" * 6)[:cut] + "CAAAG" + ("UGCA" * 6)[: k - cut]
                indices = [i for i in range(k + 5) if not cut <= i < cut + 5]
                del indices[omit]
                inner = fold("".join(s[i] for i in indices))
                check(
                    s,
                    [(cut, cut + 4)] + [(indices[i], indices[j]) for i, j in inner],
                    1 + len(inner),
                )
    # Random paths with branching, skipped closers and reversed orientations.
    for _ in range(100):
        s = "".join(alphabet[rng.getrandbits(2)] for _ in range(600))
        live = list(range(len(s)))
        arcs = []
        reward = 0
        while len(live) > 45:
            if rng.getrandbits(1):
                live.reverse()
            if s[live[0]] + s[live[-1]] in legal and rng.getrandbits(1):
                link(live.pop(0), live.pop())
            elif rng.getrandbits(1):
                live.pop(rng.randrange(2))
            else:
                c = rng.randrange(10)
                remove(c, rng.randrange(5, 13))
                while c and rng.randrange(5):
                    j = rng.randrange(1, min(5, 11 - c) + 1)
                    if s[live[c - 1]] + s[live[c + j - 1]] in legal:
                        pop(c, j)
                    else:
                        live.pop(c - 1)
                    c -= 1
        check(s, arcs, reward)
    for p in sorted(legal):
        assert not fold(p[0] + "AA" + p[1])
        assert fold(p[0] + "AAA" + p[1])
    log("controls passed")


def scalar_sweep(N, J):
    """Compare against the literal recurrence on all reduced-width inputs."""

    from functools import lru_cache
    from itertools import product

    letters = "ACGU"

    def code(s):
        return sum(letters.index(x) * P[len(s) - 1 - i] for i, x in enumerate(s))

    def flipword(s):
        return s.translate(str.maketrans("ACGU", "CAUG"))

    def lookup(H, l, r):
        if len(l) < len(r):
            return lookup(H, r, l)
        if l[0] in "CU":
            return lookup(H, flipword(l), flipword(r))
        return int(
            H[len(l), len(r)][
                code(l) // P[len(l) - 1] // 2 * P[len(l) - 1] + code(l) % P[len(l) - 1],
                code(r),
            ]
        )

    def link(x, y):
        return x + y in ("AU", "UA", "CG", "GC", "UG", "GU")

    def avg1(f):
        return sum(f(z) for z in letters) // 4

    w, A = 7, 4
    H = {
        (4, 3): ((np.arange(8192) * 7043 % 12001) - 6000)
        .astype(np.int16)
        .reshape(128, 64)
    }
    T = sweep(H, w, A, mu, D, N, J)
    d, m = int(D), int(mu)

    @lru_cache(None)
    def U(l, r):
        if len(l) + len(r) == w:
            return lookup(H, l, r)
        ans = []
        if len(l) < A:
            ans.append(avg1(lambda z: U(l + z, r)))
        if len(r) < A:
            ans.append(avg1(lambda z: U(l, r + z)))
        return max(ans)

    @lru_cache(None)
    def G(x, y, r):
        if not x:
            return U(y, r)
        m = min(4, w - 1 - len(r) - len(x))
        if len(y) < m:
            return avg1(lambda z: G(x, y + z, r))
        a = max(U(x + y, r), G(x[:-1], y, r) - mu)
        for j, z in enumerate(y, 1):
            if link(x[-1], z):
                a = max(a, D - (j + 1) * mu + G(x[:-1], y[j:], r))
        return a

    def side(l, r):
        a = lookup(H, l[1:], r) - mu
        for c in [0] + list(range(1, min(4, len(l) - 3) + 1)):
            a = max(a, int(J[len(l) - c][code(l[c:])]) + G(l[:c], "", r))
        for i in range(5, len(l), 2):
            a = max(a, int(N[i][code(l[:i])]) * D - i * mu + U(l[i:], r))
        return a

    @lru_cache(None)
    def V(l, r):
        ans = []
        if len(r) <= A:
            ans.append(side(l, r))
        if len(l) <= A:
            ans.append(side(r, l))
        if link(l[0], r[0]):
            ans.append(D - 2 * mu + U(l[1:], r[1:]))
        if len(l) > A and link(l[0], r[1]):
            ans.append(d - 3 * m + U(l[1:], r[2:]))
        if len(r) > A and link(r[0], l[1]):
            ans.append(d - 3 * m + U(l[2:], r[1:]))
        return max(ans)

    for a in (3, 4):
        for s in product(letters, repeat=7):
            l, r = "".join(s[:a]), "".join(s[a:])
            correct = max(avg1(lambda z: V(l + z, r)), avg1(lambda z: V(l, r + z)))
            assert lookup(T, l, r) == correct, (l, r, lookup(T, l, r), correct)
        log("scalar sweep", a, "ok")


def main():
    N = scores(K)
    assert int(N[11].sum()) == 10143452 and int(N[12].sum()) == 46654976
    assert (np.int32(-5) >> 2) == -2
    controls(N)
    J = build(N, mu, D)
    del N[10:]
    J = {i: v for i, v in J.items() if i <= 8}
    scalar_sweep(N, J)
    gc.collect()
    H = {(6, 5): np.zeros((2048, 1024), np.int16)}
    for i in range(23):
        T = sweep(H, 11, 6, mu, D, N, J)

        H = T
    H = sweep(H, 11, 6, mu, D, N, J, True)
    H = sweep(H, 12, 7, mu, D, N, J, True)
    log("grow", resource.getrusage(0).ru_maxrss)
    for i in range(38):
        T = sweep(H, 13, 7, mu, D, N, J)
        m = 100000
        assert set(T) == set(H) == {(7, 6)} and T[7, 6].shape == H[7, 6].shape
        tot = 0
        for x, y in zip(T[7, 6].reshape(-1, 2**18), H[7, 6].reshape(-1, 2**18)):
            m = min(m, int((x.astype(np.int32) - y).min()))
            tot += int((x.astype(np.int32) - y).sum())
        log(
            i,
            m,
            tot // (2**25),
            H[7, 6].min(),
            H[7, 6].max(),
            resource.getrusage(0).ru_maxrss,
        )
        del x, y
        if m >= 0:
            break
        H = T
    else:
        raise ArithmeticError()
    log(
        "accepted sweep",
        i + 1,
        "minimum",
        m,
        "peak KiB on Linux",
        resource.getrusage(0).ru_maxrss,
    )
    print(json.dumps({"interval": [str(Fraction(int(mu), int(D))), "1/2"]}))


if __name__ == "__main__":
    main()
