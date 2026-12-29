"""gamma(19) = 67: the largest crossing number of a tanglegram with 19 leaves.

Lower bound. The 19-leaf tanglegram from t-choudhury's note in PR #130 (LEFT and RIGHT below, equal labels matched),
which extends chambersmason's 18-leaf example from PR #95 by one leaf, has crt = 67. This is computed in two
independent exhaustive ways with integer numpy arithmetic, and one optimal drawing is rebuilt and its crossings are
counted pair by pair.

Upper bound. A 19-leaf tanglegram with crt >= 68 would have maximum signed agreement G = C(19,2) - 2 crt <= 35.
The search below excludes G <= 35 for every pair of rooted binary trees with 19 leaves and every matching. It is a
direct Python port of cap31.cpp by sturdy4days (desk note sturdy4days-11: the C++ block of
notes/tanglegram-maximum-crossing-number/sturdy4days-11.md at commit 4fb20fee of sturdy4days/left-to-solve-biology,
whose SHA-256 is ee18d40fbcae89e4c58219f39f042e35fd9be687ea908dd6d93fdf7d606ea9c1). That program and this port are shared
under CC BY-SA 4.0. The search uses only integers (expectations are kept in units of 2^-36). It succeeds only
if no table is left unresolved, otherwise this program stops with an error.

Controls in the same run: with the small-block threshold 2, as in the controls of the sturdy4days-11 note, the search
excludes cutoff 8 and keeps tables at cutoff 10 at 8 leaves, which agrees with gamma(8) = 9. At 17 leaves it excludes
cutoff 30, which agrees with gamma(17) = 52 from woud420's PR #310.

The last line is {"interval": ["67", "67"]}: the exact value of gamma(19).
"""
import json
import time
from itertools import combinations
from math import gcd

import numpy as np

LEFT = "(((6,(12,11)),((16,9),10)),(((14,(17,3)),(0,(1,2))),((15,(13,(4,18))),((5,7),8))))"
RIGHT = "(((((6,13),2),(3,(10,8))),((7,((11,18),14)),((0,9),15))),((4,(16,17)),((5,12),1)))"

# ===== Part 1. crt of the example =====


def parse(text):
    s = "".join(text.split()).rstrip(";")
    pos = 0

    def node():
        nonlocal pos
        if s[pos] == "(":
            pos += 1
            a = node()
            require(s[pos] == ",", "binary trees only")
            pos += 1
            b = node()
            require(s[pos] == ")", "binary trees only")
            pos += 1
            return (a, b)
        start = pos
        while pos < len(s) and s[pos].isdigit():
            pos += 1
        require(start < pos, "a leaf needs an integer label")
        return int(s[start:pos])

    tree = node()
    require(pos == len(s), "trailing text")
    return tree


def leaves(t):
    return [t] if isinstance(t, int) else leaves(t[0]) + leaves(t[1])


def internal(t):
    """(child 0 labels, child 1 labels) of every internal vertex, in postorder (root last)."""
    out = []

    def rec(u):
        if isinstance(u, int):
            return [u]
        a, b = rec(u[0]), rec(u[1])
        out.append((a, b))
        return a + b

    rec(t)
    return out


def method1(n, Lv, Rv, chunk=1 << 14):
    """The verification note's formula: every left layout, the best right layout for each."""
    P = np.zeros((n - 1, n), dtype=np.int64)
    base = np.zeros(n, dtype=np.int64)
    for i, (a, b) in enumerate(Lv):
        for leaf in a:
            P[i, leaf] = len(b)
        for leaf in b:
            P[i, leaf] = -len(a)
            base[leaf] += len(a)
    first, second, start, size = [], [], [], []
    for c, d in Rv:
        start.append(len(first))
        size.append(len(c) * len(d))
        for p in c:
            for q in d:
                first.append(p)
                second.append(q)
    require(len(first) == n * (n - 1) // 2, "every pair once")
    first, second = np.array(first), np.array(second)
    start, size = np.array(start), np.array(size, dtype=np.int64)
    bits_ = np.arange(n - 1, dtype=np.int64)
    best, argbest, ties = None, None, 0
    total = 1 << (n - 1)
    for lo in range(0, total, chunk):
        k = np.arange(lo, min(total, lo + chunk), dtype=np.int64)
        F = (k[:, None] >> bits_[None, :]) & 1
        pos = base[None, :] + F @ P
        require(bool((np.sort(pos, axis=1) == np.arange(n)[None, :]).all()), "positions must be a permutation")
        before = (pos[:, first] < pos[:, second]).astype(np.int64)
        x = np.add.reduceat(before, start, axis=1)
        cross = np.minimum(x, size[None, :] - x).sum(axis=1)
        m = int(cross.min())
        if best is None or m < best:
            best, argbest, ties = m, int(k[int(cross.argmin())]), int((cross == m).sum())
        elif m == best:
            ties += int((cross == m).sum())
    return best, argbest, ties


def method2(n, Lv, Rv, chunk=1 << 14):
    """The signed matrix of Czabarka, Liu and Szekely: crt = (C(n,2) - G) / 2."""
    H = np.zeros((n - 1, n - 1), dtype=np.int64)
    pairs = 0
    for i, (a, b) in enumerate(Lv):
        for j, (c, d) in enumerate(Rv):
            ac, bd = len(set(a) & set(c)), len(set(b) & set(d))
            ad, bc = len(set(a) & set(d)), len(set(b) & set(c))
            H[i, j] = ac * bd - ad * bc
            pairs += ac * bd + ad * bc
    require(pairs == n * (n - 1) // 2, "each pair has one pair of lowest common ancestors")
    bits_ = np.arange(n - 2, dtype=np.int64)
    G = None
    total = 1 << (n - 2)
    for lo in range(0, total, chunk):
        k = np.arange(lo, min(total, lo + chunk), dtype=np.int64)
        X = 1 - 2 * ((k[:, None] >> bits_[None, :]) & 1)
        X = np.hstack([X, np.ones((len(k), 1), dtype=np.int64)])  # root sign fixed to +1
        g = int(np.abs(X @ H).sum(axis=1).max())
        G = g if G is None else max(G, g)
    N = n * (n - 1) // 2
    require((N - G) % 2 == 0, "parity")
    return (N - G) // 2, G


def order(t, flips):
    """Leaf order of a tree drawn with flips[i] (postorder index i) showing child 1 first."""
    counter = [0]

    def rec(u):
        if isinstance(u, int):
            return [u]
        a, b = rec(u[0]), rec(u[1])
        i = counter[0]
        counter[0] += 1
        return b + a if flips[i] else a + b

    return rec(t)


def example():
    L, R = parse(LEFT), parse(RIGHT)
    n = len(leaves(L))
    require(sorted(leaves(L)) == list(range(n)) == sorted(leaves(R)), "labels 0..n-1 on both sides")
    Lv, Rv = internal(L), internal(R)
    require(len(Lv) == len(Rv) == n - 1, "binary trees")
    print(f"example: {n} leaves, {n * (n - 1) // 2} pairs")
    print("left ", LEFT)
    print("right", RIGHT)
    c1, arg, ties = method1(n, Lv, Rv)
    print(f"method 1 (all {1 << (n - 1)} left layouts, best right layout each): minimum {c1}, "
          f"attained by {ties} left layouts")
    c2, G = method2(n, Lv, Rv)
    print(f"method 2 (signed matrix, {1 << (n - 2)} sign vectors): max agreement {G}, crossings {c2}")
    require(c1 == c2, "the two methods disagree")
    lflips = [(arg >> i) & 1 for i in range(n - 1)]
    posL = {v: i for i, v in enumerate(order(L, lflips))}
    rflips = []
    for c, d in Rv:
        x = sum(1 for p in c for q in d if posL[p] < posL[q])
        rflips.append(1 if x < len(c) * len(d) - x else 0)
    posR = {v: i for i, v in enumerate(order(R, rflips))}
    direct = sum(1 for p, q in combinations(range(n), 2) if (posL[p] - posL[q]) * (posR[p] - posR[q]) < 0)
    print(f"explicit drawing: left order {order(L, lflips)}")
    print(f"                  right order {order(R, rflips)}")
    print(f"                  {direct} crossings counted pair by pair")
    require(direct == c1, "the optimal drawing does not attain the computed minimum")
    return n, c1, G


# ===== Part 2. The exclusion search (port of cap31.cpp) =====
B = 10                      # at most ten frontier blocks per side
W = 6                       # bits per count digit
UNIT = 1 << 36              # expectations are kept as integers in units of 2^-36
PRICE_LIMIT = 18
LOWBITS = sum(1 << (W * i) for i in range(B))
SIGN_CAP = 256


class Full(Exception):
    """A list limit was reached. The test is declined, which only keeps the case alive."""


def require(ok, what="check failed"):
    if not ok:
        raise ArithmeticError(what)


def one(i):
    return 1 << (W * i)


def cell(m, i):
    return (m >> (W * i)) & 63


def sz(m):
    a = 0
    while m:
        a += m & 63
        m >>= W
    return a


def extra(m):
    a = 0
    while m:
        z = m & 63
        a += z * (z - 1) // 2
        m >>= W
    return a


def bits(s):
    while s:
        low = s & -s
        yield low.bit_length() - 1
        s ^= low


def setsum(v, s):
    return sum(cell(v, i) for i in bits(s))


def choose(a):
    return a * (a - 1) // 2


def tdiv(a, b):
    # C++ integer division, truncating towards zero (b > 0)
    q = abs(a) // b
    return q if a >= 0 else -q


def label(x):
    return str(x) if x <= 9 else ("A" if x == 36 else chr(ord("a") + x - 10))


def subsets(m):
    """Unordered splits m = u + (m - u) into two nonzero count vectors, in the C++ order."""
    require(m > 0)
    out = []
    u = m
    while u:
        rem, v = u, 1
        while not (rem & 63):
            v <<= W
            rem >>= W
        u = u - v + (m & (v - 1))
        if u <= m - u:
            break
        out.append((u, m - u))
    if (m & LOWBITS) == 0:
        out.append((m >> 1, m >> 1))
    count = 1
    x = m
    while x:
        count *= 1 + (x & 63)
        x >>= W
    require(len(out) == (count - 1) // 2, "split count")
    return out


def value(h, mask, length):
    return sum(h[i] if (mask >> i) & 1 else -h[i] for i in range(length))


def hungarian_max(c, rows, cols):
    """Maximum of sum c[i][p(i)] over bijections p, rows == cols, by the O(n^3) potential method."""
    nn = rows
    INF = 1 << 60
    u = [0] * (nn + 1)
    v = [0] * (nn + 1)
    p = [0] * (nn + 1)
    way = [0] * (nn + 1)
    for i in range(1, nn + 1):
        p[0] = i
        j0 = 0
        minv = [INF] * (nn + 1)
        used = [False] * (nn + 1)
        while True:
            used[j0] = True
            i0 = p[j0]
            delta = INF
            j1 = -1
            for j in range(1, nn + 1):
                if not used[j]:
                    cur = -c[i0 - 1][j - 1] - u[i0] - v[j]
                    if cur < minv[j]:
                        minv[j] = cur
                        way[j] = j0
                    if minv[j] < delta:
                        delta = minv[j]
                        j1 = j
            for j in range(nn + 1):
                if used[j]:
                    u[p[j]] += delta
                    v[j] -= delta
                else:
                    minv[j] -= delta
            j0 = j1
            if p[j0] == 0:
                break
        while True:
            j1 = way[j0]
            p[j0] = p[j1]
            j0 = j1
            if j0 == 0:
                break
    match = [0] * nn
    for j in range(1, nn + 1):
        match[p[j] - 1] = j - 1
    # dual check: u_i + v_j <= -c_ij everywhere, with equality on the matching
    for i in range(nn):
        for j in range(nn):
            require(u[i + 1] + v[j + 1] <= -c[i][j], "dual feasibility")
        require(u[i + 1] + v[match[i] + 1] == -c[i][match[i]], "complementary slackness")
    return sum(c[i][match[i]] for i in range(nn))


def quota(c, nn, mm):
    """Best assignment of nn items to mm buckets, each bucket taking nn / mm items (value only)."""
    require(mm > 0 and nn >= mm and nn <= SIGN_CAP and nn % mm == 0)
    if mm == 1:
        return sum(c[i][0] for i in range(nn))
    d = nn // mm
    wide = [[c[i][j // d] for j in range(nn)] for i in range(nn)]
    return hungarian_max(wide, nn, nn)


class Search:
    def __init__(self, n, cut, threshold=7):
        require(3 <= n <= 36 and 2 <= threshold <= 7 and 0 <= cut <= 80)
        require((choose(n) - cut) % 2 == 0)
        self.n, self.cut, self.threshold = n, cut, threshold
        self.lines_out = []
        self.prices = {}          # topology -> {count vector: (x, d, r)}
        self.moves_cache = {}     # topology -> {count vector: moves}
        self.blocks = {}          # topology -> {count vector: list of points}
        self.forms = {}
        self.stage = {}
        self.computed = self.splits_seen = 0
        self.hits = self.primary = self.survived = 0
        self.queries = self.passes = self.skips = self.pruned = 0
        self.elements = self.combinations = self.npairs = 0
        self.filtered = [0] * 5
        self.baseline = 0
        self.endshapes = set()
        self.setup()

    # ----- tables -----
    def setup(self):
        n = self.n
        sh = [[0] * 400 for _ in range(n + 1)]
        for i in range(400):
            sh[0][i] = UNIT * i
        for j in range(1, n + 1):
            for i in range(400 - j):
                s = sh[j - 1][i + 1] + sh[j - 1][abs(i - 1)]
                require(s % 2 == 0)
                sh[j][i] = s // 2
        self.shifted = sh
        simple = [[0] * (n + 1) for _ in range(n + 1)]
        for i in range(n + 1):
            for j in range(n + 1 - i):
                simple[i][j] = i + j - gcd(i, j)
        self.simple = simple
        fp = [0] * (n + 1)
        for j in range(2, n + 1):
            fp[j] = 1000 * UNIT
            for i in range(1, j // 2 + 1):
                fp[j] = min(fp[j], fp[i] + fp[j - i] + sh[simple[i][j - i]][0])
        self.freeprice = fp

    def form(self, text):
        f = self.forms.get(text)
        if f is None:
            f = Form(self, text)
            self.forms[text] = f
        return f

    # ----- scalar bounds -----
    def amounts(self, A, Bx, M, y, count, off):
        cut = self.cut
        q = Bx.m - 1
        for i in range(A.m - 2, -1, -1):
            l, r = A.split[i]
            a = sum(M[j] for j in bits(l))
            b = sum(M[j] for j in bits(r))
            row = Bx.terms(a, b)
            y.H[i] = row
            if sum(abs(row[j]) for j in range(q)) + max(A.parity, Bx.parity) > cut:
                return False
            e = Bx.evaluate(row, a, b)
            y.r += e[2]
            y.h += e[0]
        count[off] += 1
        for i in range(A.m):
            e = Bx.best(M[i])
            y.x += e[0]
            y.d += e[1]
            y.r += e[2]
        if y.r > cut * UNIT or y.h + y.x > (cut - Bx.parity) * UNIT:
            return False
        count[off + 1] += 1
        return True

    @staticmethod
    def sign_sums(A, Bx, x):
        hi = 0
        q = Bx.m - 1
        for i in range(Bx.z):
            k = 0
            for j in range(A.m - 1):
                row = x.H[j]
                k += abs(sum(row[s] if (i >> s) & 1 else -row[s] for s in range(q)))
            hi = max(hi, k)
        return hi

    @staticmethod
    def aligned(A, Bx, x):
        q = Bx.m - 1
        g = [0] * (1 << q)
        for k in range(A.m - 1):
            row = x.H[k]
            for mm in range((1 << q) - 1, 0, -1):
                for v in bits(mm):
                    g[mm] = max(g[mm], abs(row[v]) + g[mm ^ (1 << v)])
        return g[(1 << q) - 1]

    def coupling(self, A, U, x):
        require(A.z >= U.z and A.z <= SIGN_CAP)
        P = [[0] * U.z for _ in range(A.z)]
        for j in range(U.z):
            h = [value(x.H[i], j, U.m - 1) for i in range(A.m - 1)]
            for i in range(A.z):
                P[i][j] = abs(value(h, i, A.m - 1))
        return quota(P, A.z, U.z) * (UNIT // A.z)

    def roundup(self, v, p):
        r = (v + UNIT - 1) // UNIT
        return r + ((r ^ p) & 1)

    def valid(self, A, U, rows, cols, x, y):
        cut = self.cut
        out = self.stage.setdefault((A.m, U.m), [0] * 8)
        out[0] += 1
        if not self.amounts(A, U, rows, x, out, 1):
            return False
        if not self.amounts(U, A, cols, y, out, 3):
            return False
        r = sum(extra(rows[i]) for i in range(A.m))
        if self.roundup(x.x, A.mass - r) + self.roundup(y.x, U.mass - r) > cut:
            return False
        out[5] += 1
        lost = 0
        for i in range(A.m):
            w = rows[i]
            while w:
                lost += (w & 63) // 2
                w >>= W
        require(lost <= r and lost <= min(A.parity, U.parity))
        cap = cut - A.parity - U.parity + lost
        for i in range(A.m - 1):
            if sum(abs(x.H[i][j]) for j in range(U.m - 1)) > cap:
                return False
        if (self.sign_sums(A, U, x) if U.z <= A.z else self.sign_sums(U, A, y)) > cap:
            return False
        out[6] += 1
        lim = cut * UNIT - max(x.x + y.d, y.x + x.d)
        if min(x.h, y.h) > lim:
            if A.m + U.m < 8:
                if (self.aligned(A, U, x) if U.m <= A.m else self.aligned(U, A, y)) * UNIT > lim:
                    return False
            elif (self.coupling(A, U, x) if U.z <= A.z else self.coupling(U, A, y)) > lim:
                return False
        out[7] += 1
        return True

    # ----- list tests -----
    def create(self, t, s, count, a, d, xs, ys):
        Z = t.z
        if any(xs[i] < 0 or ys[i] < 0 for i in range(Z)):
            return []
        limits = tuple(xs[:Z]) + tuple(ys[:Z])
        bag = Bag(self, t)
        bag.collect(s, count)
        return bag.combine(tdiv(a, UNIT // Z), tdiv(d, UNIT // Z), limits)

    def feasible(self, A, U, rows, cols, early=False):
        cut = self.cut
        self.baseline = self.combinations
        require(A.z <= SIGN_CAP and U.z <= SIGN_CAP)
        for a in A.sizes:
            if a > (9 if early else 7):
                return True
        for b in U.sizes:
            if b > 7 and not early:
                return True
        x, y = Totals(), Totals()
        tmp = [0, 0]
        require(self.amounts(A, U, rows, x, tmp, 0) and self.amounts(U, A, cols, y, tmp, 0))
        r = sum(extra(rows[i]) for i in range(A.m))
        g = self.coupling(A, U, x) if U.z <= A.z else self.coupling(U, A, y)
        if g + max(x.d + y.x, x.x + y.d) > UNIT * cut:
            self.filtered[0] += 1
            return False
        Za, Zu = A.z, U.z
        lx = [cut] * SIGN_CAP
        ly = [cut] * SIGN_CAP
        P = [[0] * Zu for _ in range(Za)]
        for j in range(Zu):
            h = [value(x.H[t], j, U.m - 1) for t in range(A.m - 1)]
            for i in range(Za):
                v = abs(value(h, i, A.m - 1))
                require(v <= cut)
                P[i][j] = v
                lx[j] = min(lx[j], cut - U.parity - v)
                ly[i] = min(ly[i], cut - A.parity - v)
        tx = cut - self.roundup(y.x, U.mass - r)
        ty = cut - self.roundup(x.x, A.mass - r)
        dx = [cut] * SIGN_CAP
        dy = [cut] * SIGN_CAP
        for i in range(SIGN_CAP):
            lx[i] = min(lx[i], tx)
            ly[i] = min(ly[i], ty)
        for j in range(Zu):
            v = sum(P[i][j] * (UNIT // Za) for i in range(Za))
            lo = UNIT * cut - v - y.d
            ld = UNIT * cut - v - y.x
            if min(lo, ld) < 0:
                return False
            lx[j] = min(lx[j], lo // UNIT)
            dx[j] = min(dx[j], ld // UNIT)
        pool = self.create(U, rows, A.m, UNIT * cut - g - y.d, UNIT * cut - g - y.x, lx, dx)
        if not pool:
            self.filtered[1] += 1
            return False
        top = [0] * Za
        disc_top = [0] * Za
        upper = reduced = 0
        caps = []
        for u in pool:
            hmax = max(u[:Zu])
            avg = discount = 0
            cx = [0] * Za
            cd = [0] * Za
            bad = False
            for i in range(Za):
                a, b = cut - hmax, cut
                Pi = P[i]
                for j in range(Zu):
                    a = min(a, cut - Pi[j] - u[Zu + j])
                    b = min(b, cut - Pi[j] - u[j])
                if a < 0 or b < U.parity:
                    bad = True
                    break
                avg += a * (UNIT // Za)
                discount += b * (UNIT // Za)
                cx[i] = a
                cd[i] = b
            if bad or avg < y.x or discount < y.d:
                continue
            if early:
                self.passes += 1
                return True
            if len(caps) * 2 * Za > 30000000:
                raise Full()
            for i in range(Za):
                top[i] = max(top[i], cx[i])
                disc_top[i] = max(disc_top[i], cd[i])
            upper = max(upper, avg)
            reduced = max(reduced, discount)
            caps.append(tuple(cx) + tuple(cd))
        if not caps:
            return False
        for i in range(Za):
            ly[i] = min(ly[i], top[i])
            dy[i] = min(dy[i], disc_top[i])
        R = self.create(A, cols, U.m, min(upper, UNIT * cut - g - x.d), min(reduced, UNIT * cut - g - x.x),
                        ly, dy)
        if not R:
            self.filtered[2] += 1
            return False
        index = Filter(self, R, Za)
        for lim in caps:
            if index.any(lim):
                self.filtered[4] += 1
                return True
        self.filtered[3] += 1
        return False

    def check(self, p, q, rows, cols):
        k = p.sizes[p.largest()]
        if k > 9 or (k == 9 and q.m > 6) or (k == 8 and q.m > 7):
            return True
        self.queries += 1
        try:
            return self.feasible(p, q, rows, cols, True)
        except Full:
            self.skips += 1
            return True

    def moves(self, v, t):
        table = self.moves_cache.setdefault(t.key, {})
        r = table.get(v)
        if r is None:
            r = []
            for a, b in subsets(v):
                ea, eb, ep = t.best(a), t.best(b), t.price(a, b)
                r.append((ea[2] + eb[2] + ep[2], a, ea[0] + eb[0] + ep[0]))
            r.sort(key=lambda m: m[0])
            table[v] = r
        return r

    # ----- the search -----
    def expand(self, s, t, rows, cols, refined=False):
        a, b = self.form(s), self.form(t)
        for j in range(b.m):
            require(sz(cols[j]) == b.sizes[j])
        for i in range(a.m):
            require(sz(rows[i]) == a.sizes[i])
            for j in range(b.m):
                require(cell(rows[i], j) == cell(cols[j], i))
        if a.m == 2 and b.m == 2 and a.sizes[0] > b.sizes[0]:
            return
        A0, U0 = Totals(), Totals()
        if not self.valid(a, b, rows, cols, A0, U0):
            return
        self.survived += 1
        j0, j1 = a.largest(), b.largest()
        left = a.sizes[j0] >= b.sizes[j1]
        i = j0 if left else j1
        total_size = a.sizes[i] if left else b.sizes[i]
        if total_size > self.threshold:
            if not self.check(a, b, rows, cols) or not self.check(b, a, cols, rows):
                return
        if total_size <= self.threshold:
            try:
                if not self.feasible(a, b, rows, cols):
                    return
            except Full:
                self.skips += 1
            if not refined:
                self.primary += 1
            weight = -1000
            i = -1
            for j in range(a.m):
                v = extra(rows[j])
                if not v or a.m >= B:
                    continue
                w = v * 10 - 7 * a.sizes[j] - 2 * a.m
                if w > weight:
                    weight, i, left = w, j, True
            for j in range(b.m):
                v = extra(cols[j])
                if not v or b.m >= B:
                    continue
                w = v * 10 - 7 * b.sizes[j] - 2 * b.m
                if w > weight:
                    weight, i, left = w, j, False
            refined = True
            if i >= 0:
                total_size = a.sizes[i] if left else b.sizes[i]
        if i >= 0 and (a.m if left else b.m) == B and (b.m if left else a.m) < B:
            left = not left
            i = j0 if left else j1
            total_size = a.sizes[i] if left else b.sizes[i]
            if total_size < 2:
                i = -1
        p = a.m if left else b.m
        q = b.m if left else a.m
        if i < 0 or p == B:
            self.hits += 1
            R = sum(extra(rows[k]) for k in range(a.m))
            text = "M " + s + " " + t
            for k in range(a.m):
                text += " " + "".join(label(cell(rows[k], j)) for j in range(b.m))
            self.lines_out.append(text + " R " + str(R))
            self.endshapes.add((s, t))
            return
        f = s if left else t
        at = [k for k, ch in enumerate(f) if ch.isalnum()][i]
        own = rows if left else cols
        opp = cols if left else rows
        total = own[i]
        require(sz(total) == total_size)
        base = [0] * B
        for r_ in range(p + 1):
            if r_ != i and r_ != i + 1:
                base[r_] = own[r_ - (r_ > i)]
        mask = one(i) - 1
        high = ~(one(i + 1) - 1)
        tmp = [((opp[j] & mask) + ((opp[j] & high) << W)) for j in range(q)]
        o = b if left else a
        zt = A0 if left else U0
        e = o.best(total)
        limit = UNIT * self.cut - zt.r + e[2]
        mean = (self.cut - o.parity) * UNIT - zt.x - zt.h + e[0]
        for cost_r, child, cost_x in self.moves(total, o):
            if cost_r > limit:
                break
            if cost_x <= mean:
                z = child
                first = sz(z)
                if 2 * first > total_size:
                    first = total_size - first
                    z = total - z
                x_ = list(base)
                x_[i] = z
                x_[i + 1] = total - z
                y_ = [0] * B
                for j in range(q):
                    y_[j] = tmp[j] + one(i) * cell(z, j) + one(i + 1) * cell(total - z, j)
                h = f[:at] + "(" + label(first) + label(total_size - first) + ")" + f[at + 1:]
                if left:
                    self.expand(h, t, x_, y_, refined)
                else:
                    self.expand(s, h, y_, x_, refined)

    def run(self):
        n = self.n
        rows = [0] * B
        cols = [0] * B
        rows[0] = cols[0] = n
        self.expand(label(n), label(n), rows, cols, False)
        out = []
        for i in range(1, B + 1):
            for j in range(1, B + 1):
                st = self.stage.get((i, j))
                if st and st[0]:
                    out.append("layer %dx%d " % (i, j) + " ".join(map(str, st)))
        total = sum(st[0] for st in self.stage.values())
        out.append("states %d memo %d splits %d hits %d" % (total, self.computed, self.splits_seen, self.hits))
        out.append("early %d possible %d skips %d pruned %d" % (self.queries, self.passes, self.skips, self.pruned))
        out.append("profiles %d combinations %d pairs %d discarded %s kept %d" % (
            self.elements, self.combinations, self.npairs, " ".join(map(str, self.filtered[:4])), self.filtered[4]))
        out.append("signatures %d primary %d finals %d" % (len(self.forms), self.primary, len(self.endshapes)))
        for x, y in sorted(self.endshapes):
            out.append("group %s %s" % (x, y))
        if not self.hits:
            out.append("n=%d cutoff=%d exceptions=0 upper=%d" % (n, self.cut, (choose(n) - self.cut - 2) // 2))
        return self.lines_out + out, self.hits


class Totals:
    __slots__ = ("H", "x", "d", "r", "h")

    def __init__(self):
        self.H = [None] * B
        self.x = self.d = self.r = self.h = 0


class Form:
    """An upper tree with a block size at each leaf, for example (3(79)) for blocks of 3, 7 and 9 leaves."""

    def __init__(self, S, text):
        self.S = S
        self.split = []
        self.sizes = [0] * B
        self.m = self.parity = self.mass = 0
        total = 0
        pos = 0

        def read():
            nonlocal pos, total
            ch = text[pos]
            if ch != "(":
                require(ch.isalnum())
                x = int(ch) if ch.isdigit() else (36 if ch == "A" else ord(ch) - ord("a") + 10)
                pos += 1
                require(x > 0 and self.m < B)
                self.sizes[self.m] = x
                self.mass += choose(x)
                self.parity += x // 2
                total += x
                self.m += 1
                return 1 << (self.m - 1)
            pos += 1
            a = read()
            b = read()
            require(text[pos] == ")")
            pos += 1
            self.split.append((a, b))
            return a | b

        ident = read()
        require(pos == len(text) and total == S.n and ident == (1 << self.m) - 1)
        self.z = 1 << max(0, self.m - 2)
        self.key = "".join("." if ch.isalnum() else ch for ch in text)
        self.memo = S.prices.setdefault(self.key, {})
        require(len(self.split) == self.m - 1)

    def largest(self):
        best = 0
        for i in range(1, self.m):
            if self.sizes[i] > self.sizes[best]:
                best = i
        return best

    def terms(self, a, b):
        out = []
        for sa, sb in self.split:
            out.append(setsum(a, sa) * setsum(b, sb) - setsum(a, sb) * setsum(b, sa))
        return out

    def signed_sums(self, coeff):
        f = [0]
        for i in range(self.m - 1):
            v = abs(coeff[i])
            if not v:
                continue
            if len(f) == 1 and not f[0]:
                f[0] = v
                continue
            f = [x + v for x in f] + [x - v for x in f]
        require(len(f) <= self.z)
        return f

    def evaluate(self, coeff, a, b):
        S = self.S
        dd = h = sa = sb = 0
        while a or b:
            i, j = a & 63, b & 63
            dd += i * j
            h += S.simple[i][j]
            sa += i
            sb += j
            a >>= W
            b >>= W
        parity = (sa * sb) & 1
        f = self.signed_sums(coeff)
        n_ = len(f)
        x = d = r = 0
        row = S.shifted[h]
        for fv in f:
            v = abs(fv)
            require(h <= S.n - 1 and v + h < 400)
            x += v
            d += max(v - dd, parity)
            r += row[v]
        require(r % n_ == 0)
        return (x * (UNIT // n_), d * (UNIT // n_), r // n_)

    def price(self, a, b):
        return self.evaluate(self.terms(a, b), a, b)

    def best(self, v):
        k = sz(v)
        if k < 2:
            return (0, 0, 0)
        if k > PRICE_LIMIT:
            return (0, 0, self.S.freeprice[k])
        r = self.memo.get(v)
        if r is None:
            S = self.S
            S.computed += 1
            bx = bd = br = 1000 * UNIT
            for a, b in subsets(v):
                S.splits_seen += 1
                ea, eb, ep = self.best(a), self.best(b), self.price(a, b)
                bx = min(bx, ea[0] + eb[0] + ep[0])
                bd = min(bd, ea[1] + eb[1] + ep[1])
                br = min(br, ea[2] + eb[2] + ep[2])
            c = UNIT * choose(k)
            require(bx <= c and br <= c and bd <= c)
            r = (bx, bd, br)
            self.memo[v] = r
        return r


class Bag:
    """Score lists (X, X_d at every sign representative of the opposite upper tree) for hidden subtrees."""

    def __init__(self, S, t):
        self.S, self.t, self.Z = S, t, t.z
        self.saved = S.blocks.setdefault(t.key, {})
        self.parts = []
        self.lowA = self.lowD = 0
        self.floor = [0] * (2 * self.Z)

    def block(self, s):
        out = self.saved.get(s)
        if out is not None:
            return out
        k = sz(s)
        require(1 <= k <= 9)
        Z = self.Z
        if k == 1:
            out = [(0,) * (2 * Z)]
            self.saved[s] = out
            return out
        t = self.t
        res = set()
        for a, b in subsets(s):
            h = t.terms(a, b)
            d = extra(s) - extra(a) - extra(b)
            par = sz(a) * sz(b) % 2
            plain = [abs(value(h, j, t.m - 1)) for j in range(Z)]
            term = plain + [max(w - d, par) for w in plain]
            X, Y = self.block(a), self.block(b)
            for q in X:
                q2 = [qa + ta for qa, ta in zip(q, term)]
                for v in Y:
                    res.add(tuple(qa + va for qa, va in zip(q2, v)))
        res = sorted(res)
        if Z <= 64 and len(res) >= 2:
            order = sorted((sum(p), i) for i, p in enumerate(res))
            kept = []
            for _, i in order:
                cand = res[i]
                if any(all(x <= y for x, y in zip(kp, cand)) for kp in kept[:64]):
                    self.S.pruned += 1
                else:
                    kept.append(cand)
            res = kept
        for p in res:
            require(max(p) <= 255, "byte range")
        self.S.elements += len(res)
        self.saved[s] = res
        return res

    def collect(self, s, count):
        Z = self.Z
        for i in range(count):
            pool = self.block(s[i])
            low = [min(q[c] for q in pool) for c in range(2 * Z)]
            choices = [(q, sum(q[:Z]), sum(q[Z:])) for q in pool]
            pa = min(c[1] for c in choices)
            pd = min(c[2] for c in choices)
            self.lowA += pa
            self.lowD += pd
            self.floor = [f + l for f, l in zip(self.floor, low)]
            self.parts.append([low, pa, pd, choices])

    def combine(self, plain, disc, limits):
        S, Z = self.S, self.Z
        if self.lowA > plain or self.lowD > disc or any(f > l for f, l in zip(self.floor, limits)):
            return []
        for part in self.parts:
            low, pa, pd, choices = part
            guard = [l - f + lo for l, f, lo in zip(limits, self.floor, low)]
            kept = [u for u in choices
                    if not (u[1] - pa > plain - self.lowA or u[2] - pd > disc - self.lowD
                            or any(x > g for x, g in zip(u[0], guard)))]
            if not kept:
                return []
            kept.sort(key=lambda u: u[1])
            part[3] = kept
        self.parts.sort(key=lambda p: len(p[3]))
        cur = [(0,) * (2 * Z)]
        cap_next = min(1900000, 15000000 // Z)
        for low, pa, pd, choices in self.parts:
            self.lowA -= pa
            self.lowD -= pd
            self.floor = [f - l for f, l in zip(self.floor, low)]
            guard = [l - f for l, f in zip(limits, self.floor)]
            nxt = []
            for x in cur:
                a = plain - self.lowA - sum(x[:Z])
                d = disc - self.lowD - sum(x[Z:])
                for pt, ya, yd in choices:
                    if ya > a:
                        break
                    if yd > d:
                        continue
                    S.combinations += 1
                    if S.combinations - S.baseline > 30000000 or len(nxt) > cap_next:
                        raise Full()
                    v = tuple(p + q for p, q in zip(x, pt))
                    if all(p <= g for p, g in zip(v, guard)):
                        nxt.append(v)
            cur = sorted(set(nxt))
            if not cur:
                break
        return cur


class Filter:
    """For each coordinate and limit, the set of second-side pairs meeting it, as Python integers."""

    def __init__(self, S, points, Z):
        self.S = S
        cut = S.cut
        require(points and len(points) <= 2000000)
        self.count = len(points)
        self.sets = []
        self.sizes = []
        for j in range(2 * Z):
            col = [0] * (cut + 1)
            cnt = [0] * (cut + 1)
            for k, p in enumerate(points):
                x = p[j]
                require(x <= cut)
                col[x] |= 1 << k
                cnt[x] += 1
            for i in range(1, cut + 1):
                col[i] |= col[i - 1]
                cnt[i] += cnt[i - 1]
            self.sets.append(col)
            self.sizes.append(cnt)

    def any(self, q):
        chosen = []
        for i, lim in enumerate(q):
            c = self.sizes[i][lim]
            if not c:
                return False
            if c == self.count:
                continue
            chosen.append(self.sets[i][lim])
        self.S.npairs += 1
        w = -1
        for s in chosen:
            w &= s
            if not w:
                return False
        return w != 0


def run(n, cut, threshold=7):
    return Search(n, cut, threshold).run()

# ===== Part 3. Run everything =====


def search(n, cut, threshold=7):
    t = time.process_time()
    lines, unresolved = run(n, cut, threshold)
    for line in lines:
        if not line.startswith("M "):
            print("  " + line)
    print(f"  search n={n} cutoff={cut} threshold={threshold}: {unresolved} unresolved tables, "
          f"CPU {time.process_time() - t:.1f} s")
    return unresolved


def main():
    t0 = time.process_time()
    n, lo, G = example()
    require(n == 19 and lo == 67 and G == 37, "unexpected example")
    N = n * (n - 1) // 2
    cut = N - 2 * (lo + 1)                      # 35: a tanglegram with crt >= 68 has G <= 35
    print(f"upper bound: excluding G <= {cut}, that is crt >= {lo + 1}, for all {n}-leaf tanglegrams")
    require(search(n, cut) == 0, "the search left tables unresolved, no upper bound")
    hi = (N - cut - 2) // 2
    require(hi == lo, "bounds do not meet")
    print("controls:")
    require(search(8, 8, 2) == 0 and search(8, 10, 2) > 0, "the control at 8 leaves failed")
    require(search(17, 30) == 0, "the control at 17 leaves failed")
    print(f"gamma({n}) = {lo}, CPU {time.process_time() - t0:.1f} s")
    print(json.dumps({"interval": [str(lo), str(hi)]}))


main()
