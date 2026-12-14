"""Uniform RNA. Recursive stopped blocks and a two-ended integer drift test.
Extends mrcoven94-3 (#565) and mrcoven94-1 (#333) with restarted local folds.
"""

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


D = np.int32(1000000)
mu = np.int32(353600)
K = 13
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
    for c in range(1, K - 2):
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


def blocks(N, K, mu, D, old):
    """Bounded recursion on stopped blocks. Each recursive call gets one fewer level."""
    F = closed_gap(N, K, mu, D, 5, old)
    log("gap ready")
    B = {}
    for k in range(3, K + 1):
        z = (
            N[k].astype(np.int32) * D - k * mu
            if k >= 5
            else np.full(P[k], -10 * D, np.int32)
        )
        for c in range(1, k - 4):
            for t in range(min(k - c - 5, 2) + 1):
                v = z.reshape(P[c], -1, P[t])
                val = N[k - c - t][None, :, None] * D - (k - c - t) * mu
                # use tiled arrays
                step = P[max(0, 10 + c - k)]
                for i in range(0, P[c], step):
                    e = v[i : i + step]
                    np.maximum(
                        e, F[c][t].reshape(-1, 1, P[t])[i : i + step] + val, out=e
                    )
        B[k] = z
    F = [v[0] for v in F]
    log("base ready")
    steps = 6
    for step in range(steps):
        Z = {}
        for k in reversed(range(3, K + 1)):
            z = B[k].copy()
            # At capacity, optionally drop one letter at any offset.
            if k == K and step in (3, 5):
                for c in range(K):
                    dest = z.reshape(P[c], 4, -1)
                    np.maximum(dest, (J[k - 1].reshape(P[c], 1, -1) - mu), out=dest)
            if step:
                for c in range(1, k - 2):
                    if k == K or c <= 3:
                        view = z.reshape(P[c], -1)
                        h = P[max(0, 10 + c - k)]
                        for i in range(0, P[c], h):
                            q = view[i : i + h]
                            np.maximum(q, F[c][i : i + h, None] + J[k - c], out=q)
            if k < K:
                np.maximum(
                    z,
                    Z.pop(k + 1) if k == K - 1 else av4(Z[k + 1].reshape(-1, 4)),
                    out=z,
                )
            Z[k] = av4(z.reshape(-1, 4)) if k == K else z
        # At K the last letter has already been averaged out. Every other
        # table (including those used as subcalls) has its indicated length.
        J = Z
        for k, v in J.items():
            assert v.shape == (P[k],) and v.dtype == np.int32
            assert -5 * D <= v.min() <= v.max() <= 5 * D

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
    if side == 0:
        return avg(t.reshape(-1, 4, t.shape[1]), 1)
    return avg(t.reshape(t.shape[0], -1, 4), 2)


def refill(H, w, A):
    """Backward induction on reveals. Use both orientations at equal sizes."""
    U = {}
    for (a, b), t in H.items():
        for u, v, side in [(a - 1, b, 0), (a, b - 1, 1)]:
            cand = expand(drop(t, side), u, v)
            if (u, v) in U:
                np.maximum(U[u, v], cand, out=U[u, v])
            else:
                U[u, v] = cand
                if u != v:
                    U[v, u] = cand.T
            if u == v:
                U[u, v] = np.maximum(U[u, v], U[u, v].T)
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
        G[0, b] = U[0, b]
        layers = {t: U[t, b].reshape(1, P[t], -1) for t in range(a - 1)}
        for c in range(1, min(a - 3, C) + 1):
            r = min(a - 2 - c, 4)
            z = U[c + r, b].reshape(P[c - 1], 4, P[r], P[b]).astype(one.dtype)
            # Either keep all, discard the last saved base, or pair it.
            np.maximum(z, layers[r][:, None] - mu, out=z)
            for j in range(1, r + 1):
                # Axes: shorter prefix, opener, skipped bases, closer, tail, R.
                view = z.reshape(P[c - 1], 4, P[j - 1], 4, P[r - j], P[b])
                cand = layers[r - j] + one - (j + 1) * mu
                for x, y in zip(*pair.nonzero()):
                    q = view[:, x, :, y]
                    np.maximum(q, cand[:, None], out=q)
            z = z.reshape(P[c], P[r], -1)
            layers = {r: z}
            for t in reversed(range(r)):
                z = avg(z.reshape(P[c], P[t], 4, -1), 2)
                layers[t] = z
            G[c, b] = z[:, 0]
    return G


def skip_left(H, a, b, y):
    """H after dropping L[0], with R[0]=y. At equal sizes first swap sides."""
    n, m = P[a - 1], P[b - 1]
    if a == b:
        h = H[b, a - 1][y // 2 * m : (y // 2 + 1) * m]
        if y % 2:
            h = h[flip(b - 1)][:, flip(a - 1)]
        return np.ascontiguousarray(h.T)
    h = H[a - 1, b].reshape(2, n // 4, 4, m)
    z = np.empty((4, n // 4, m), h.dtype)
    z[::2] = h[:, :, y]
    z[1::2] = h[:, :, y ^ 1][:, flip(a - 2)][:, :, flip(b - 1)]
    return z.reshape(n, m)


def sweep(H, w, A, mu, D, N, J, grow=False):
    """In grow mode save decision values. Otherwise reduce them into TH."""
    C = 3
    U = refill(H, w, A)
    G = gaps(U, w, A, mu, D, C)
    out = {}
    assert grow or w % 2 == 1
    for a in range((w + 2) // 2, A + 2 - int(grow and w % 2 == 0)):
        b = w + 1 - a
        n, m = P[a - 1], P[b - 1]
        if grow:
            out[a, b] = np.empty((2 * n, 4 * m), D.dtype)
        elif a <= A:
            out[a, b - 1] = np.empty((2 * n, m), D.dtype)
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
                chunk = min(n, 2**17 // m)
                assert n % chunk == 0 and chunk % 4 == 0
                tmp = np.empty((chunk, m), D.dtype)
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
                    t -= mu
                    if pair[x, y]:
                        offer(t, U[a - 1, b - 1][i:j], D - 2 * mu)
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
                    for k in range(5, a):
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
                        for k in range(5, b):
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
                        out[a, b - 1][X, cols][i:j] = av4(t.reshape(chunk, m // 4, 4))
                    if a == b and x == 0 and y >= 2:
                        # Reverse, and if y=3 flip both words. Reduce over the
                        # last digit of L to cover the omitted (2,0),(2,1).
                        block = avg(t.reshape(-1, 4, m), 1).T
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
                        np.maximum(dest, avg(t.reshape(-1, 4, m), 1), out=dest)

    return out


def solve(N, J):
    H = {(a, 11 - a): np.zeros((P[a] // 2, P[11 - a]), np.int32) for a in (6, 7)}
    for _ in range(22):
        H = sweep(H, 11, 7, mu, D, N, J)
    H = sweep(H, 11, 7, mu, D, N, J, grow=True)
    H = sweep(H, 12, 8, mu, D, N, J, grow=True)
    log("expanded")
    for i in range(23):
        assert set(H) == {(7, 6), (8, 5)}
        for (a, b), v in H.items():
            assert v.shape == (P[a] // 2, P[b]) and v.dtype == np.int32
            assert -8 * D <= v.min() <= v.max() <= 8 * D
        T = sweep(H, 13, 8, mu, D, N, J)
        assert T.keys() == H.keys()
        slack = []
        for k, v in T.items():
            assert v.shape == H[k].shape and v.dtype == np.int32
            slack.append(
                min(
                    int((x - y).min())
                    for x, y in zip(v.reshape(-1, 2**18), H[k].reshape(-1, 2**18))
                )
            )
        log("sweep", i + 1, "minimum slacks", slack)
        if min(slack) >= 0:
            return H
        H = T
        del T
    raise ArithmeticError("negative drift")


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
    for c in range(1, K - 2):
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
    for k in (11, 12, 13):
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
    log("controls passed")


def main():
    assert K == 13 and D == 1000000 and 0 < mu < D
    assert (np.int32(-5) >> 2) == -2 and 4 * 480 * int(D) < 2**31
    N = scores(K)
    assert int(N[11].sum()) == 10143452 and int(N[12].sum()) == 46654976
    controls(N)
    J = {}
    for k in (11, 12, 12, 12, 12, 13, 13):
        J = blocks(N, k, mu, D, J)
        log("local pass", k)
    del N[10:]
    J = {k: v for k, v in J.items() if k <= 9}
    log("blocks")

    H = solve(N, J)
    log("peak RSS (KiB on Linux)", resource.getrusage(0).ru_maxrss)
    print(json.dumps({"interval": [str(Fraction(int(mu), int(D))), "1/2"]}))


if __name__ == "__main__":
    main()
