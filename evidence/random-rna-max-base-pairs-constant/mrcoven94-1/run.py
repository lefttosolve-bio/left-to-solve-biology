"""Bellman certificate for the uniform RNA matching constant."""

import json
import os
import resource
import sys
import time
from fractions import Fraction

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np

t0 = time.monotonic()


def log(*args):
    print(
        round(time.monotonic() - t0, 3),
        resource.getrusage(0).ru_maxrss,
        *args,
        flush=True,
        file=sys.stderr,
    )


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


def avg(t, axis):
    """Remove one fresh digit. The integer branch always rounds down."""
    assert t.shape[axis] == 4
    if t.dtype.kind == "f":
        return (
            (t[:, 0] + t[:, 1] + t[:, 2] + t[:, 3]) * 0.25
            if axis == 1
            else (t[:, :, 0] + t[:, :, 1] + t[:, :, 2] + t[:, :, 3]) * 0.25
        )
    return t.sum(axis=axis, dtype=np.int64) // 4


def compact(v):
    """Checked narrowing only for storage."""
    if v.dtype == np.int64:
        assert -2000000000 <= v.min() and v.max() <= 2000000000
        return v.astype(np.int32)
    return v


def stopping(N, mu, one, A):
    # N up to k, generate N(k+1) from last-base recurrence in strips
    k = len(N) - 1
    z = np.empty(P[k - 1], np.int32)
    B = min(k - 1, 10)
    peak = 0
    for base in range(0, len(z), P[B]):
        lo = 4 * base
        hi = lo + 4 * P[B]
        n = np.broadcast_to(N[k][lo:hi, None], (hi - lo, 4)).copy()
        for j in range(k - 3):
            m = P[k - j - 1]
            for l, r in zip(*pair.nonzero()):
                if m * 4 <= hi - lo:
                    p = n.reshape(-1, 4, m, 4)[:, l, :, r]
                    np.maximum(
                        p,
                        1 + N[j][lo // (4 * m) : hi // (4 * m), None] + N[k - j - 1],
                        out=p,
                    )
                elif (lo // m) % 4 == l:
                    p = n[:, r]
                    np.maximum(
                        p,
                        1
                        + N[j][lo // (4 * m)]
                        + N[k - j - 1][lo % m : lo % m + hi - lo],
                        out=p,
                    )
        # Every terminal score is a count of pairs. The four-way
        # sum below averages the terminal payoffs in one operation.
        assert n.min() >= 0 and n.max() <= (k + 1) // 2
        peak = max(
            peak,
            abs(int(n.min()) * int(one) - (k + 1) * int(mu)),
            abs(int(n.max()) * int(one) - (k + 1) * int(mu)),
        )
        net = n.sum(1, dtype=np.int64) * one // 4 - (k + 1) * mu
        np.maximum(net, N[k][lo:hi] * one - k * mu, out=net)
        peak = max(peak, abs(int(net.min())), abs(int(net.max())))
        z[base : base + P[B]] = compact(avg(net.reshape(-1, 4), 1))
    del N[k:]
    J = {}
    for h in range(k - 1, 2, -1):
        if h >= 5:
            for i in range(0, len(z), P[10]):
                sl = slice(i, i + P[10])
                z[sl] = compact(np.maximum(z[sl], N[h][sl] * one - h * mu))
        peak = max(peak, abs(int(z.min())), abs(int(z.max())))
        if h <= A:
            J[h] = z.astype(np.int64)
        z = compact(avg(z.reshape(-1, 4), 1))
    assert peak <= 15 * int(one)
    log("Exact stopping tables 3..15, max |J|", peak)
    return J


def expand(t, a, b):
    """Insert the odd first letters using the simultaneous XOR symmetry."""
    w = t.reshape(2, -1, P[b])
    z = np.empty((4, P[a - 1], P[b]), t.dtype)
    z[::2] = w
    z[1::2] = w[:, flip(a - 1)][:, :, flip(b)]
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
            cand = expand(compact(drop(t, side)), u, v)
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
                U[a, b] = compact(v)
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


def iterate(H, w, A, mu, one, N, J, C):
    """Stream the w+1 decisions, reducing each into one or two w tables."""
    U = refill(H, w, A)
    G = gaps(U, w, A, mu, one, C)
    # Only cross pairs and complete prefixes need U now.
    U = {
        k: t
        for k, t in U.items()
        if sum(k) <= w - 4 or (sum(k) == w - 1 and k[0] >= k[1])
    }
    out = {}
    for a in range((w + 2) // 2, A + 2):
        b = w + 1 - a
        lsize, rsize = P[a - 1], P[b - 1]
        # Revealing on the long side competes with the previous split.
        lnew = out[a - 1, b] if a > b else None
        rnew = np.empty((lsize * 2, rsize), H[a, b - 1].dtype) if a <= A else None
        for y in range(4):
            u = skip_left(H, a, b, y)
            for x in (0, 2):
                v = (
                    H[a, b - 1][x // 2 * lsize : (x // 2 + 1) * lsize, :]
                    if a <= A
                    else u
                )
                chunk = max(4, 2**17 // rsize)
                for i in range(0, lsize, chunk):
                    j = min(i + chunk, lsize)
                    # At a=A+1 only the left skip is available.
                    t = np.maximum(u[i:j], v[i:j], dtype=one.dtype)
                    t -= mu
                    buf = np.empty_like(t)

                    def offer(dest, first, second):
                        tmp = buf.reshape(dest.shape)
                        np.add(first, second, out=tmp)
                        np.maximum(dest, tmp, out=dest)

                    if pair[x, y]:
                        offer(t, U[a - 1, b - 1][i:j], one - 2 * mu)

                    # Left actions split each stripe on aligned base-four boundaries.
                    def local(t, a, b, x, y, i, j):
                        S = P[a - 1]
                        rows = np.arange(S * x + i, S * x + j)
                        L = slice(S * x + i, S * x + j)
                        R = slice(P[b - 1] * y, P[b - 1] * (y + 1))
                        offer(t, J[a][L, None], G[0, b][:, R])
                        for c in range(1, min(a - 3, C) + 1):
                            size = P[a - c]
                            if j - i >= size:
                                tg = t.reshape(-1, size, t.shape[1])
                                gg = G[c, b][rows[::size] // size, R]
                                offer(tg, J[a - c][None, :, None], gg[:, None, :])
                            else:
                                offer(
                                    t,
                                    J[a - c][rows % size, None],
                                    G[c, b][rows[0] // size, R],
                                )
                        # Fold a shorter prefix, preserving the known suffix.
                        for k in range(5, a):
                            m = P[a - k]
                            if j - i >= m:
                                tg = t.reshape(-1, m, t.shape[1])
                                d = N[k][rows[::m] // m] * one - k * mu
                                offer(tg, d[:, None, None], U[a - k, b][None, :, R])
                            else:
                                np.maximum(
                                    t,
                                    N[k][rows[0] // m] * one
                                    - k * mu
                                    + U[a - k, b][rows % m, R],
                                    out=t,
                                )

                    local(t, a, b, x, y, i, j)
                    # Right actions see whole rows. At the outermost split
                    # these are omitted since a exceeds the refill limit.
                    L = slice(x * lsize + i, x * lsize + j)
                    R = slice(y * rsize, (y + 1) * rsize)
                    if a <= A:
                        offer(t, G[0, a][:, L].T, J[b][R])
                        for c in range(1, min(b - 3, C) + 1):
                            tg = t.reshape(j - i, P[c - 1], P[b - c])
                            gg = G[c, a][y * P[c - 1] : (y + 1) * P[c - 1], L].T
                            offer(tg, gg[:, :, None], J[b - c])
                        for k in range(5, b):
                            tg = t.reshape(j - i, P[k - 1], P[b - k])
                            d = N[k][y * P[k - 1] : (y + 1) * P[k - 1]] * one - k * mu
                            offer(tg, U[a, b - k][L, None, :], d[:, None])
                        # Average over the last right digit only after maximizing.
                        rnew[
                            x // 2 * lsize + i : x // 2 * lsize + j,
                            y * (rsize // 4) : (y + 1) * (rsize // 4),
                        ] = compact(drop(t, 1))
                    if a > b:
                        dest = lnew[
                            x // 2 * (lsize // 4) + i // 4 : x // 2 * (lsize // 4)
                            + j // 4,
                            R,
                        ]
                        np.maximum(dest, compact(drop(t, 0)), out=dest)
            del v, u
        del U[a - 1, b - 1]
        if a <= A:
            out[a, b - 1] = rnew
    return out


def solve(w, A, mu, n, C, N, Ji, H=None):
    one = np.float32(1)
    mu = np.float32(mu / D)
    J = {k: (v / D).astype(np.float32) for k, v in Ji.items()}
    if H is None:
        H = {
            (a, w - a): np.zeros((P[a] // 2, P[w - a]), np.float32)
            for a in range((w + 1) // 2, A + 1)
        }
    else:
        H = {(l + 1, r + 1): x.repeat(4, 0).repeat(4, 1) for (l, r), x in H.items()}
    for it in range(n):
        T = iterate(H, w, A, mu, one, N, J, C)
        if (it + 1) % 5 == 0:
            log("proposal width", w, "sweeps", it + 1)
        if w == 13 and it + 1 in (19, 23, 25):
            # Overrelax only the proposal, never the verifier.
            for k, v in T.items():
                for new, old in zip(v.reshape(-1, 2**18), H[k].reshape(-1, 2**18)):
                    new += np.float32(1.55) * (new - old)
            del v, new, old
        H = T
        del T
    return H


def self_test(N):
    """Trace score witnesses and exercise contractions in original coordinates."""
    from functools import lru_cache
    from random import Random

    rng = Random(19264)
    legal = {"AU", "UA", "CG", "GC", "GU", "UG"}
    alphabet = "ACGU"
    for x in range(4):
        for y in range(4):
            assert (
                pair[x, y] == (alphabet[x] + alphabet[y] in legal) == pair[x ^ 1, y ^ 1]
            )

    def check(word, arcs):
        seen = set()
        for i, j in arcs:
            assert 0 <= i < j < len(word) and j - i >= 4 and word[i] + word[j] in legal
            assert not ({i, j} & seen)
            seen.update([i, j])
            assert all(not (i < p < j < q or p < i < q < j) for p, q in arcs)

    def trace(s):
        @lru_cache(None)
        def get(i, j):
            if j - i < 5:
                return ()
            v = get(i, j - 1)
            for p in range(i, j - 4):
                if s[p] + s[j - 1] in legal:
                    z = get(i, p) + get(p + 1, j - 1) + ((p, j - 1),)
                    if len(z) > len(v):
                        v = z
            return v

        arcs = get(0, len(s))
        check(s, arcs)
        return arcs

    for k, tab in enumerate(N):
        for i in range(64):
            s = "".join(rng.choices(alphabet, k=k))
            code = sum(alphabet.index(x) * P[k - j - 1] for j, x in enumerate(s))
            assert len(trace(s)) == tab[code]
            if k < 10:
                for h in range(4):
                    lo = (code * 4 + h) * P[1]
                    assert all(
                        len(trace(s + alphabet[h] + x)) == N[k + 2][lo + j]
                        for j, x in enumerate(alphabet)
                    )

    # All splits, both orientations. Forced matching letters make each
    # requested closure legal. A final cross pair tests the retained list.
    cases = 0
    for left in (7, 8, 9, 10):
        for a in [left, 14 - left] if left < 10 else [left]:
            for mirror in (False, True):
                for c in range(min(C, a - 3) + 1):
                    for m in range(5, 16):
                        if c and m < a - c:
                            continue
                        for mode in ("keep", "stack", "bulge", "loop", "discard"):
                            word = list("A" * 96)
                            live = list(range(96))
                            if mirror:
                                live.reverse()
                            arcs = []

                            def emit(i, j):
                                word[i], word[j] = rng.choice(sorted(legal))
                                arcs.append(tuple(sorted((i, j))))

                            live.pop(0)
                            live.pop()
                            emit(live.pop(0), live.pop())
                            block = live[c : c + m]
                            s = "G" + "".join(rng.choices(alphabet, k=m - 2)) + "C"
                            for idx, x in zip(block, s):
                                word[idx] = x
                            witness = trace(s)
                            assert witness
                            for i, j in witness:
                                arcs.append(tuple(sorted((block[i], block[j]))))
                            del live[c : c + m]
                            t = c
                            while t and mode != "keep":
                                if mode == "discard" or (mode == "loop" and t == 2):
                                    live.pop(t - 1)
                                else:
                                    r = min(4, a - 2 - t)
                                    j = r if mode in ("bulge", "loop") else 1
                                    emit(live[t - 1], live[t + j - 1])
                                    del live[t - 1 : t + j]
                                t -= 1
                            for _ in range(12):
                                emit(live.pop(0), live.pop())
                            check(word, arcs)
                            cases += 1
    log("Geometry and score tests passed,", cases, "concrete contractions")


D = np.int64(100000000)
LOW = Fraction(35147, 100000)
mu = np.int64(LOW * int(D))
C = 4
A = 9


def quantize(H):
    for k, v in H.items():
        q = np.empty_like(v, dtype=np.int32)
        for r, t in zip(q.reshape(-1, 2**19), v.reshape(-1, 2**19)):
            proposed = np.rint(t.astype(np.float64) * D)
            assert np.isfinite(proposed).all() and np.abs(proposed).max() <= 5 * D
            r[:] = proposed.astype(np.int32)
        H[k] = q


def main():
    if not __debug__:
        raise RuntimeError("verification requires assertions")
    assert 0 < int(mu) < int(D) and Fraction(int(mu), int(D)) == LOW
    N = scores(14)
    self_test(N)
    Ji = stopping(N, mu, D, A + 1)
    del N[A + 2 :]
    H = solve(11, A - 1, mu, 26, C, N, Ji)
    H = solve(13, A, mu, 26, C, N, Ji, H)
    quantize(H)
    shapes = {(7, 6), (8, 5), (9, 4)}
    assert set(H) == shapes
    peak = 0
    for (a, b), v in H.items():
        assert v.shape == (P[a] // 2, P[b]) and v.dtype == np.int32
        peak = max(peak, abs(int(v.min())), abs(int(v.max())))
    log("Exact sweep, max |H|", peak)
    assert peak <= 5 * int(D) and 256 * 100 * int(D) < 2**63
    T = iterate(H, 13, A, mu, D, N, Ji, C)
    assert set(T) == shapes
    slacks = []
    for k, v in H.items():
        assert T[k].shape == v.shape and T[k].dtype == np.int32
        slack = min(
            int((t.astype(np.int64) - h).min())
            for t, h in zip(T[k].reshape(-1, 2**19), v.reshape(-1, 2**19))
        )
        log("shape", k, "states", v.size, "min slack", slack)
        slacks.append(slack)
    log(
        "Verified states",
        sum(v.size for v in H.values()),
        "min slack",
        min(slacks),
        "scale",
        D,
        "(seconds and peak RSS in KiB on Linux at left)",
    )
    assert min(slacks) >= 0
    print(json.dumps({"interval": [str(LOW), "1/2"]}))


if __name__ == "__main__":
    main()
