"""Upper certificate for the uniform Nussinov model. See README.md."""
import gc
import json
import random
import time
from array import array
from functools import lru_cache
from itertools import product
from math import prod

import numpy as np

P = (8, 4, 10, 5, 0)
PA = [(a, b) for a in range(4) for b in range(4) if P[a] >> b & 1]
FLIP = [sum(((m >> i) & 1) << (i ^ 1) for i in range(4)) for m in range(16)]
EX = [sum(1 << j for j, (c, d) in enumerate(PA) if P[a] >> d & P[b] >> c & 1)
      for a, b in PA]
ALLOWED = [sum(1 << j for j, (a, b) in enumerate(PA) if not m >> b & 1)
           for m in range(16)]
MASKS = sorted({a | b for a in P for b in P})
CLASSES = [(m, m, m) for m in MASKS] + [
    (0, a, a) for a in P[:4]] + [(0, 0, a) for a in P[:4]] + sorted({
    (c, c | a, c | a) for c in P[:4] for a in P[:4] if (c | a) != c})
CLASSES += sorted({(c, c, c | a) for c in P[:4] for a in P[:4] if c | a != c})
FREE = len(CLASSES)
REPORT = {k: i for i, k in enumerate(CLASSES)}


def require(ok):
    if not ok:
        raise ArithmeticError("Certificate check failed")


def report(far, mid, near):
    if mid != far and far in P:
        for a in (10, 5, 4, 8):
            if a & mid == a and far | a != far:
                return REPORT[far, far | a, far | a]
    if far in P[:4] and far != near:
        for a in (10, 5, 4, 8):
            if a & near == a and far | a != far:
                return REPORT[far, far, far | a]
    if not far and near:
        for a in (10, 5, 4, 8):
            if a & near == a:
                return REPORT[0, 0, a]
    return REPORT[far, far, far]


def build():
    states, ids, rows = [], {}, []

    def add(p, q, h, i, A, B, C, D, R, E, H, I, e, f, t, j, M, T, N, chain=()):
        # Discard redundant history. A already forbids those child closers.
        if j >= 0 and A & P[PA[j][0]] == P[PA[j][0]]:
            j, M, T, N = -1, 0, 0, 0
        e &= ALLOWED[A]
        f &= ALLOWED[A] & ~e
        t = max(t, 0) if f or j >= 0 else 0
        st = (p, q, h, i, A, B, C, D, R, E, H, I, e, f, t, j, M, T, N, chain)
        s = ids.setdefault(st, len(ids))
        if s == len(states):
            states.append(st)
        return s

    tails = []
    @lru_cache(None)
    def resume(p, q, R, E, A, old, v, can_free, bonus, extra):
        a, b = PA[v]
        out = []
        for m, g, n in CLASSES:
            if a & 1:
                m, g, n = FLIP[m], FLIP[g], FLIP[n]
            if old:
                n = g
            out.append(add(p, q, b, 4, A, A, A, A, R, E, E, E,
                           old, EX[v], 3, v, m, g, n))
        if can_free:
            w = A | P[a] | bonus
            E |= extra
            out.append(add(p, q, b, 4, w, w, w, w, R, E, E, E,
                           old, EX[v], 3, -1, 0, 0, 0))
        tails.append(tuple(out))
        return len(tails) - 1

    add(4, 4, 4, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0)
    for p, q, h, i, A, B, C, D, R, E, H, I, e, f, t, j, M, T, N, chain in states:
        L, G = (P[PA[j][0]], P[PA[j][1]]) if j >= 0 else (0, 0)
        # At distance 4 the previous closer itself may open a new pair.
        promote = M | (G if t == 0 else 0)
        k = -1
        if p == 4:
            k = 0
        elif i == 4:
            w = L if promote >> q & 1 else 0
            k = FREE if D >> q & 1 else report(C | w, B | w, A | w)
        letters, pairs = [], []
        forbid = D | I | (P[p] if i == 4 else 0)
        for y in range(4):
            if forbid >> y & 1:
                continue
            w = L if promote >> y & 1 else 0
            advance = ()
            extra = 0
            if chain:
                later, next1, next2, next3 = chain
                if next1 >> y & 1:
                    extra = later
                else:
                    advance = (later, next2, next3, next3)
            dest = add(p, q, y, min(4, i + 1), A | P[y] | w, A | w, B | w, C | w,
                       R, E | extra, E | extra, H | extra, e | f if t <= 1 else e, f, t - 1,
                       j, T, N, N, advance)
            letters.append((y, dest))
        for v, (a, b) in enumerate(PA):
            if e >> v & 1 or A >> b & 1 or D >> a & 1:
                continue
            m = P[p] if R >> b & 1 else 0
            if i == 4 and m >> a & 1:
                continue
            if L >> b & 1 and promote >> a & 1:
                continue
            # Masks at the child opener for distances >= 1,2,3 respectively.
            r = A | m
            s = B | (m if i >= 2 else 0)
            u = C | (m if i >= 3 else 0)
            if L >> b & 1:
                r |= G | N
                s |= N | (G if t <= 2 else 0)
                u |= T | (G if t <= 1 else 0)
            rec = r
            if promote >> a & 1:
                # Here a has already been spent. This source cannot recurse.
                r |= L
                s |= L
                u |= L
            look = ()
            if i == 4 and P[p] >> a & 1:
                r |= R
                s |= R
                u |= R
            if L and not (L >> b & 1 or promote >> a & 1):
                look = (L, T | (G if t <= 1 else 0), N | (G if t <= 2 else 0), N | G)
            elif R and not (R >> b & 1):
                look = (R, P[p] if i >= 3 else 0, P[p] if i >= 2 else 0, P[p])
            if a & 1:
                look = tuple(FLIP[g] for g in look)
                rec, r, s, u = FLIP[rec], FLIP[r], FLIP[s], FLIP[u]
            child = add(a & ~1, b ^ (a & 1), a & ~1, 1, 0, 0, 0, 0,
                        rec, r, s, u, 0, 0, 0, -1, 0, 0, 0, look)
            extra = chain[0] if chain and chain[1] >> a & 1 else 0
            tail = resume(p, q, R, E, A, e | f, v, not (I >> a & 1),
                          L if promote >> a & 1 else 0, extra)
            pairs.append((v, child, tail))
        rows.append(((k, h, q if k >= 0 else -1), tuple(letters), tuple(pairs)))
    resume.cache_clear()
    return rows, tails


def minimize(rows, tails):
    # Refine the two kinds of nodes together, retaining every edge label.
    block = [0] * len(rows)
    while True:
        names = {}
        tb = [names.setdefault(tuple(block[x] for x in tail), len(names))
              for tail in tails]
        parts = {}
        new = []
        for key, letters, pairs in rows:
            sig = (key, tuple((a, block[s]) for a, s in letters),
                   tuple((v, block[c], tb[t]) for v, c, t in pairs))
            new.append(parts.setdefault(sig, len(parts)))
        if new == block:
            return list(parts), list(names)
        block = new


def productive(rows, tails):
    possible = [int(k >= 0) << max(k, 0) for (k, _, _), _, _ in rows]
    while True:
        change = False
        for i in reversed(range(len(rows))):
            _, letters, pairs = rows[i]
            m = possible[i]
            for _, s in letters:
                m |= possible[s]
            for _, c, t in pairs:
                for bit, s in enumerate(tails[t]):
                    if possible[c] >> bit & 1:
                        m |= possible[s]
            if m != possible[i]:
                change = True
                possible[i] = m
        if not change:
            return possible


def system(rows, tails):
    possible = productive(rows, tails)
    ids, todo = {}, []
    def var(s, bits):
        key = s, bits & possible[s]
        require(key[1] != 0)
        idx = ids.setdefault(key, len(ids))
        if idx == len(todo):
            todo.append(key)
        return idx
    var(0, 1)

    @lru_cache(None)
    def groups(c, t):
        group = {}
        for d, dest in enumerate(tails[t]):
            if possible[c] >> d & 1:
                group[dest] = group.get(dest, 0) | (1 << d)
        return tuple(group.items())

    # An edge holds a source, two factors (-1 for unity), a tilt index and degree.
    edge = array('i')
    for i, (s, bits) in enumerate(todo):
        (k, h, q), letters, pairs = rows[s]
        def wt(y):
            return 8 if h == 4 or y == 4 else 4*(h//2) + (y ^ (h & 1))
        if k >= 0 and bits >> k & 1:
            edge.extend((i, -1, -1, wt(q), 0))
        for y, dest in letters:
            if possible[dest] & bits:
                edge.extend((i, var(dest, bits), -1, wt(y), 1))
        for v, c, t in pairs:
            for dest, mask in groups(c, t):
                if possible[dest] & bits:
                    edge.extend((i, var(dest, bits), var(c, mask), wt(PA[v][0]), 2))
    groups.cache_clear()
    return len(todo), edge


def propose(n, edges, z):
    # Untrusted. Anderson acceleration with a short residual history.
    raw = np.asarray(edges).reshape(-1, 5)
    # Chunk the floating work to avoid full-length gather temporaries.
    blocks = []
    for begin in range(0, len(raw), 500000):
        i, j, k, h, t = raw[begin:begin+500000].T
        weights = np.array(RN, dtype=float)[h] / RD
        weights *= np.array([1., z/4., U*z*z/16.])[t]
        weights *= 1.00000001
        blocks.append((i, j, k, weights))

    def step(y):
        out = np.zeros(n+1)
        out[-1] = 1.
        for i, j, k, w in blocks:
            base = int(i[0])
            chunk = np.bincount(i-base, w*y[j]*y[k])
            out[base:base+len(chunk)] += chunk
        return out

    y = np.zeros(n+1)
    y[-1] = 1.
    history = []
    for it in range(95):
        new = step(y)
        new[-1] = 1.
        diff = new - y
        if it >= 30 and np.max(np.abs(diff)) < 3e-14:
            y = new
            break
        y = new
        if it >= 12:
            history.append((new, diff))
            history = history[-8:]
            r = np.array([entry[1] for entry in history])
            gram = r @ r.T
            alpha = np.linalg.solve(gram + 1e-31*np.eye(len(r)), np.ones(len(r)))
            y = (alpha / alpha.sum()) @ np.array([entry[0] for entry in history])
            y[-1] = 1.
    for _ in range(8):
        y = step(y)
        y[-1] = 1.
    print("Iterations", it + 9, "root", y[0], flush=True)
    return [int(v*S) for v in y]


def verify_exact_integer(n, edges, y):
    require(len(y) == n+1 and y[-1] == S and y[0] > 0)
    require(all(type(v) is int and v >= 0 for v in y))
    coeff = [[w * m for m in (16*ZD**2, 4*ZD*ZN, U*ZN**2)] for w in RN]
    rhs = 16 * RD * ZD**2 * S
    accum = [0]*n
    it = iter(edges)
    for i, j, k, h, t in zip(it, it, it, it, it):
        accum[i] += coeff[h][t] * y[j] * y[k]
    require(len(edges) % 5 == 0)
    for i, v in enumerate(accum):
        if v > rhs*y[i]:
            raise ArithmeticError("Supersolution failure in row %d" % i)

U = 64
RD = 10**8
RN = [181111982, 152731402, 57744092, 56460977, 175400313, 171236016, 60174145, 61352625, 100000000]
ZN, ZD = 18561970, 10**8
QN, QD = 10169, 25113
S = 1 << 100


def canonical_nussinov(x):
    # Half-open intervals. 2 = open, 1 = close, 0 = unpaired.
    n = len(x)
    dp = [[(0, '') for _ in range(n+1)] for _ in range(n+1)]
    for i in reversed(range(n)):
        for j in range(i+1, n+1):
            t, a = dp[i+1][j]
            best = t, '0'+a
            for k in range(i+4, j):
                if P[x[i]] >> x[k] & 1:
                    u, b = dp[i+1][k]
                    v, c = dp[k+1][j]
                    best = max(best, (u+v+1, '2'+b+'1'+c))
            dp[i][j] = best
    return dp[0][n][1]


def endpoints(w):
    stack, ends = [], {}
    for j, mark in enumerate(w):
        if mark == '2':
            stack.append(j)
        if mark == '1':
            ends[stack.pop()] = j
    require(not stack)
    return ends


def direct_rules_ok(x, w):
    # Independent test on actual positions, retaining even contacts dropped
    # by the compressed summaries. Input words are balanced and span-valid.
    ends = endpoints(w)

    def link(a, b):
        return b-a >= 4 and (x[a], x[b]) in PA

    def hits(left, b):
        return any(link(a, b) for a in left)

    def loop(p, q, recursive, terminal, tests):
        gifts, siblings, dots = set(), [], []
        a = p+1
        while a < q:
            if a not in ends:
                if hits(gifts | recursive | terminal, a) or (p >= 0 and link(p, a)):
                    return None
                if any(link(u, a) and any(hits(K, m) for m in dots)
                       for u, K in tests):
                    return None
                gifts.add(a)
                dots.append(a)
                for l, g, K in siblings:
                    if hits(K, a):
                        gifts.add(l)
                a += 1
                continue
            b = ends[a]
            if not link(a, b) or hits(gifts, a) or hits(gifts, b):
                return None
            inner, once, checks = set(gifts), set(), []
            if hits(recursive, b):
                if link(p, a):
                    return None
                inner.add(p)
            if p >= 0 and link(p, a):
                once.update(recursive)
            checks.extend((u, {p}) for u in recursive)
            for l, g, K in siblings:
                if link(l, b):
                    if hits(K, a):
                        return None
                    inner.update(K)
                if hits(K, a):
                    once.add(l)
                checks.append((l, K))
            sub = loop(a, b, inner, once, checks)
            if sub is None:
                return None
            free, contacts = sub
            if free:
                if hits(recursive | terminal, a):
                    return None
                if any(link(u, a) and any(hits(K, m) for m in dots)
                       for u, K in tests):
                    return None
                gifts.add(a)
                dots.append(a)
                for l, g, K in siblings:
                    if hits(K, a):
                        gifts.add(l)
            siblings.append((a, b, contacts))
            a = b+1
        if p < 0:
            return True
        contacts = gifts | {q} | {l for l, g, K in siblings if hits(K, q)}
        return hits(gifts, q), contacts

    return loop(-1, len(x), set(), set(), []) is True


def trace_aut(rows, tails, x, w):
    ends = endpoints(w)

    def loop(s, flip, a, stop):
        while a < stop:
            key, letters, pairs = rows[s]
            y = x[a] ^ flip
            if a in ends:
                b = ends[a]
                v = PA.index((y, x[b] ^ flip))
                trans = {j: (c, t) for j, c, t in pairs}
                if v not in trans:
                    return -1
                c, t = trans[v]
                d = loop(c, flip ^ (y & 1), a+1, b)
                if d < 0 or d >= len(tails[t]):
                    return -1
                s = tails[t][d]
                a = b+1
            else:
                s = dict(letters).get(y, -1)
                if s < 0:
                    return -1
                a += 1
        return rows[s][0][0]

    return loop(0, 0, 0, len(x)) == 0


def words(n):
    if n == 0:
        yield ''
        return
    for w in words(n-1):
        yield '0'+w
    for j in range(4, n):
        for a in words(j-1):
            for b in words(n-j-1):
                yield '2'+a+'1'+b


def self_tests(rows, tails, n, edges):
    rng = random.Random(457333)
    for _ in range(4096):
        x = [rng.randrange(4) for _ in range(rng.randrange(6, 39))]
        w = canonical_nussinov(x)
        require(direct_rules_ok(x, w))
        require(trace_aut(rows, tails, x, w))

    # Exact coefficients of the actual flattened system, at pair weight 3.
    # Include one factor RD even for the first letter, and ignore 4^-n.
    starts = array('i')
    for off in range(0, len(edges), 5):
        if edges[off] == len(starts):
            starts.append(off)
    require(len(starts) == n)
    starts.append(len(edges))

    @lru_cache(None)
    def coef(i, degree):
        if i < 0:
            return int(degree == 0)
        ans = 0
        for off in range(starts[i], starts[i+1], 5):
            _, j, k, h, t = edges[off:off+5]
            if t == 0 and degree == 0:
                ans += RN[h]
            if t == 1 and degree > 0:
                ans += RN[h] * coef(j, degree-1)
            if t == 2:
                for d in range(3, degree-1):
                    ans += 3 * RN[h] * coef(k, d) * coef(j, degree-2-d)
        return ans

    for length in range(1, 8):
        shapes = list(words(length))
        total = 0
        for x in product(range(4), repeat=length):
            wt = RD * prod(RN[4*(a//2)+(b ^ (a & 1))] for a, b in zip(x, x[1:]))
            for w in shapes:
                if direct_rules_ok(x, w):
                    total += wt * 3**w.count('2')
        # Exterior termination supplies one extra neutral tilt numerator.
        require(coef(0, length) == RD*total)
    coef.cache_clear()


def main():
    import resource
    start = time.monotonic()
    require(U > 1 and 0 < ZN < ZD and 0 < QN < QD)
    require(RN[8] == RD and min(RN) > 0 and prod(RN[:8]) >= RD**8)
    require(U**QN * ZN**QD > ZD**QD)
    require(all(FLIP[P[a]] == P[a ^ 1] for a in range(4)))
    gc.disable()
    rows, tails = build()
    raw = len(rows)
    rows, tails = minimize(rows, tails)
    n, edges = system(rows, tails)
    print("Raw, minimized, variables, terms", raw, len(rows), n, len(edges)//5,
          "seconds", round(time.monotonic()-start, 2), flush=True)
    self_tests(rows, tails, n, edges)
    print("DP and series checks passed", flush=True)
    del rows, tails
    gc.collect()
    y = propose(n, edges, (ZN+2)/ZD)
    verify_exact_integer(n, edges, y)
    print("Integer certificate passed. Elapsed seconds", round(time.monotonic()-start, 2),
          "peak RSS (Linux KiB)", resource.getrusage(0).ru_maxrss)
    print(json.dumps({"interval": ["0", f"{QN}/{QD}"]}))


if __name__ == "__main__":
    main()
