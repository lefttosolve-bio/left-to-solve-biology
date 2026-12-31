"""2D mixed rational/integer auxiliary balance (Y_A@42/43, Y_6@1), exact S_3xS_3 tilted covariance, Cauchy-Schwarz S(2,4,109) bonus, disjoint full-slope 3-E and a=3 3E+F options. See README for the full proof."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb, factorial, gcd, isqrt, prod

if not __debug__:
    raise SystemExit(1)

K = 64
MUS = (-12, -4, 4, 12)
Z = (0, 1, 4, 5, 8, 9)
Q = Fraction
EDGES = tuple(combinations(range(4), 2))
WIDE = tuple(combinations(range(4), 3)) + (tuple(range(4)),)
TYPES = EDGES + WIDE
E_BY_NZ = (
    (),
    (0,),
    (1,),
    (0, 1),
    (2,),
    (0, 2),
    (1, 2),
    (0, 1, 2),
    (3,),
    (0, 3),
    (1, 3),
    (0, 1, 3),
    (2, 3),
    (0, 2, 3),
    (1, 2, 3),
    (0, 1, 2, 3),
)

N = 109
PARTS = 2
SWAP_A = (0, 2, 4, 6, 8, 10)
SWAP_B = (24, 26)
K_MAX = 22
J_MAX = 84
S_MAX = 43


def charge(x, cells):
    return sum(x[i] for i in cells)


def reward(x):
    out = []
    for j in range(7):
        a, b, c, d = x[4 * j : 4 * j + 4]
        w = 21 if j < 3 else 22
        s = 6 * (a + b - c - d)
        out.extend((w * (a - b) + s, w * (b - a) + s, w * (c - d) - s, w * (d - c) - s))
    return out


def ordinary():
    for edges in combinations(combinations(range(4), 2), 3):
        adj = [set() for _ in range(4)]
        for i, j in edges:
            adj[i].add(j)
            adj[j].add(i)
        if not all(adj):
            continue

        def size(i, parent, adj=adj):
            return 1 + sum(size(j, i) for j in adj[i] if j != parent)

        cols = [tuple(16 * int(i == j) for i in range(4)) for j in range(4)]
        for i, j in edges:
            c = [0] * 4
            c[i] = 4 * size(j, i)
            c[j] = 16 - c[i]
            cols.append(tuple(c))
        for sel in combinations(range(7), 3):
            order = sel + tuple(j for j in range(7) if j not in sel)
            yield sum((cols[j] for j in order), ())


def directions(x):
    adj = [[] for _ in range(11)]
    for i, v in enumerate(x):
        if v:
            r, c = i % 4, 4 + i // 4
            adj[r].append((c, i))
            adj[c].append((r, i))

    def path(r, c, p=-1):
        if r == c:
            return []
        for j, i in adj[r]:
            if j != p:
                a = path(j, c, r)
                if a is not None:
                    return [i] + a

    for i, v in enumerate(x):
        if not v:
            d = [0] * 28
            d[i] = 1
            for t, j in enumerate(path(i % 4, 4 + i // 4)):
                d[j] = -1 if t % 2 == 0 else 1
            assert all(sum(d[r::4]) == 0 for r in range(4))
            assert all(sum(d[j : j + 4]) == 0 for j in range(0, 28, 4))
            yield tuple(d)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def labels():
    for a in permutations(range(3)):
        for b in permutations(range(3, 7)):
            yield tuple(4 * j + i for j in a + b for i in range(4))


def blocks():
    units = {pow(i, 6, N) for i in range(1, N)}
    lines = {
        tuple(sorted((t + u * j) % N for j in (0, 1, 3, 60)))
        for u in units
        if u < N - u
        for t in range(N)
    }
    assert len(lines) == 981
    out = {}
    for b, line in enumerate(sorted(lines)):
        for i, j in EDGES:
            pair = line[i], line[j]
            assert line[i] < line[j] and pair not in out
            out[pair] = (b, (i, j))
    assert len(out) == 5886
    return tuple(sorted(lines)), out


LINES, OWNER = blocks()
B = len(LINES)
R = N - 1


def turn(a, k):
    return tuple(a[(i - k) % 4] for i in range(4))


def mark_at(e, p):
    return tuple(sorted((i - p) % 4 for i in e))


def raw(x):
    return tuple(x[i] + x[i + 1] for i in range(0, 28, 4))


def colors(v):
    return (v[0] + v[3], v[1] + v[4], v[2] + v[5], v[6])


def canon_normal(n4):
    g = 0
    for v in n4:
        g = gcd(g, abs(v))
    if not g:
        return None
    n4 = tuple(v // g for v in n4)
    for v in n4:
        if v:
            return n4 if v > 0 else tuple(-t for t in n4)
    return None


def cross_normal(s1, s2):
    out = []
    for col in range(4):
        idx = [i for i in range(4) if i != col]
        a, b, c_ = s1[idx[0]], s1[idx[1]], s1[idx[2]]
        d, e, f = s2[idx[0]], s2[idx[1]], s2[idx[2]]
        out.append((-1) ** col * (a * (e - f) - b * (d - f) + c_ * (d - e)))
    return canon_normal(tuple(out))


def mark2_normal(e1, e2):
    pts = set(e1 + e2)
    if len(pts) == 4:
        n4 = tuple(1 if i in e1 else -1 for i in range(4))
    else:
        om = (set(range(4)) - pts).pop()
        n4 = tuple(-3 if i == om else 1 for i in range(4))
    return canon_normal(n4)


VALID_N4 = {mark2_normal(e1, e2) for e1, e2 in combinations(EDGES, 2)}

OFF_A = {}
OFF_B = {}
F_SLOPE = {}
AUX_43 = {m: [] for m in MUS}
AUX_ODD = {m: [] for m in MUS}
SPECIAL = defaultdict(list)
DOUBLE = defaultdict(list)
F2 = defaultdict(list)
PJ_43 = {m: [] for m in MUS}
PJ_ODD = {m: [] for m in MUS}
JOINT = Counter()
SPLIT_JOINT = Counter()
PAIR = {}
SPLIT_PAIR = {}
EH_STATS = {}
EH_RAT3 = Counter()
EH_RAT4 = Counter()
GEN3E_CNT = {}
GEN3E_STATS = {}
E3EW_CNT = {}
E3EW_SPLIT_CNT = {}
E3EW_STATS = {}
TRI_CNT = {}


def cat():
    V = []
    E = {m: [] for m in MUS}
    F = {(m, e): [] for m in MUS for e in TYPES}
    P = {e: [] for e in EDGES}
    H = {m: [] for m in MUS}
    slopes = {}
    pairs = set()
    f2_seen = defaultdict(set)
    aux43_seen = {m: set() for m in MUS}
    auxodd_seen = {m: set() for m in MUS}
    pj43_seen = {m: set() for m in MUS}
    pjodd_seen = {m: set() for m in MUS}
    perms = list(labels())
    perms_info = []
    all_bits = {1 << k0 for k0 in range(28)}
    for p in perms:
        inv_bit = [0] * 28
        for k0, jj in enumerate(p):
            inv_bit[jj] = 1 << k0
        o = tuple(i // 4 for i in p[::4])
        assert sorted(o) == [0, 1, 2, 3, 4, 5, 6] and set(inv_bit) == all_bits
        swA = tuple(p[i] for i in SWAP_A)
        swB = tuple(p[i] for i in SWAP_B)
        perms_info.append(
            (
                o[0],
                o[1],
                o[2],
                o[3],
                o[4],
                o[5],
                o[6],
                tuple(inv_bit),
                swA[0],
                swA[1],
                swA[2],
                swA[3],
                swA[4],
                swA[5],
                swB[0],
                swB[1],
            )
        )

    offA_sd = OFF_A.setdefault
    offB_sd = OFF_B.setdefault
    fsl_sd = F_SLOPE.setdefault
    cn_cache = {}

    def cross_normal_cached(s1, s2):
        key = (s1, s2)
        res = cn_cache.get(key)
        if res is None:
            res = cross_normal(s1, s2)
            cn_cache[key] = res
        return res

    def add(x, d=None, m=None, double=False, pivot=None):
        z = charge(x, Z) // 2 - 12
        assert all(t % 2 == 0 for t in x)
        u = tuple(t // 2 - 4 for t in raw(x))
        assert sum(u) == 0
        sl = raw(d or pivot) if (d or pivot) else ()
        nz = tuple(k0 for k0, val in enumerate(x) if val)
        is_pivot_h = bool(pivot and charge(pivot, Z) == 2)
        exp_n = 10 if (m is None and not d and not pivot) else (12 if double else 11)
        is_odd_z = bool(double or (pivot and not is_pivot_h))
        assert len(nz) == exp_n and z % 2 == int(is_odd_z)
        if exp_n == 10:
            i0, i1, i2, i3, i4, i5, i6, i7, i8, i9 = nz
            dest_v = V
            for o0, o1, o2, o3, o4, o5, o6, b, a0, a1, a2, a3, a4, a5, b0, b1 in perms_info:
                mask = b[i0] | b[i1] | b[i2] | b[i3] | b[i4] | b[i5] | b[i6] | b[i7] | b[i8] | b[i9]
                item = mask, z, (u[o0] + u[o3], u[o1] + u[o4], u[o2] + u[o5], u[o6])
                oA = x[a0] + x[a1] + x[a2] + x[a3] + x[a4] + x[a5] - 24
                oB = x[b0] + x[b1] - 8
                assert oA % 2 == 0 and oB % 2 == 0
                assert offA_sd(item, oA) == oA and offB_sd(item, oB) == oB
                dest_v.append(item)
            return
        if exp_n == 11:
            i0, i1, i2, i3, i4, i5, i6, i7, i8, i9, i10 = nz
            if d:
                for o0, o1, o2, o3, o4, o5, o6, b, a0, a1, a2, a3, a4, a5, b0, b1 in perms_info:
                    s0 = sl[o0] + sl[o3]
                    s1 = sl[o1] + sl[o4]
                    s2 = sl[o2] + sl[o5]
                    s3 = sl[o6]
                    e = E_BY_NZ[(1 if s0 else 0) | (2 if s1 else 0) | (4 if s2 else 0) | (8 if s3 else 0)]
                    if not e:
                        continue
                    slope = (s0, s1, s2, s3)
                    if slope[e[0]] < 0:
                        continue
                    assert s0 + s1 + s2 + s3 == 0
                    mask = b[i0] | b[i1] | b[i2] | b[i3] | b[i4] | b[i5] | b[i6] | b[i7] | b[i8] | b[i9] | b[i10]
                    item = mask, z, (u[o0] + u[o3], u[o1] + u[o4], u[o2] + u[o5], u[o6])
                    oA = x[a0] + x[a1] + x[a2] + x[a3] + x[a4] + x[a5] - 24
                    oB = x[b0] + x[b1] - 8
                    assert oA % 2 == 0 and oB % 2 == 0
                    assert offA_sd(item, oA) == oA and offB_sd(item, oB) == oB
                    F[m, e].append(item)
                    le = len(e)
                    if le >= 3:
                        assert fsl_sd(mask, slope) == slope
                        if le == 4:
                            assert sorted(slope) == [-1, -1, 1, 1]
                            if s1 == s0:
                                SPECIAL[m, 1].append(item)
                            if s2 == s0:
                                SPECIAL[m, 2].append(item)
                            if s3 == s0:
                                SPECIAL[m, 3].append(item)
            else:
                dest = H[m] if is_pivot_h else E[m]
                for o0, o1, o2, o3, o4, o5, o6, b, a0, a1, a2, a3, a4, a5, b0, b1 in perms_info:
                    mask = b[i0] | b[i1] | b[i2] | b[i3] | b[i4] | b[i5] | b[i6] | b[i7] | b[i8] | b[i9] | b[i10]
                    item = mask, z, (u[o0] + u[o3], u[o1] + u[o4], u[o2] + u[o5], u[o6])
                    slopes[item] = (sl[o0] + sl[o3], sl[o1] + sl[o4], sl[o2] + sl[o5], sl[o6])
                    oA = x[a0] + x[a1] + x[a2] + x[a3] + x[a4] + x[a5] - 24
                    oB = x[b0] + x[b1] - 8
                    assert oA % 2 == 0 and oB % 2 == 0
                    assert offA_sd(item, oA) == oA and offB_sd(item, oB) == oB
                    dest.append(item)
            return
        i0, i1, i2, i3, i4, i5, i6, i7, i8, i9, i10, i11 = nz
        for o0, o1, o2, o3, o4, o5, o6, b, a0, a1, a2, a3, a4, a5, b0, b1 in perms_info:
            s0 = sl[o0] + sl[o3]
            s1 = sl[o1] + sl[o4]
            s2 = sl[o2] + sl[o5]
            s3 = sl[o6]
            e = E_BY_NZ[(1 if s0 else 0) | (2 if s1 else 0) | (4 if s2 else 0) | (8 if s3 else 0)]
            if len(e) != 2:
                continue
            assert s0 + s1 + s2 + s3 == 0 and max(s0, s1, s2, s3) == 1
            mask = b[i0] | b[i1] | b[i2] | b[i3] | b[i4] | b[i5] | b[i6] | b[i7] | b[i8] | b[i9] | b[i10] | b[i11]
            if mask in pairs:
                continue
            pairs.add(mask)
            item = mask, z, (u[o0] + u[o3], u[o1] + u[o4], u[o2] + u[o5], u[o6])
            oA = x[a0] + x[a1] + x[a2] + x[a3] + x[a4] + x[a5] - 24
            oB = x[b0] + x[b1] - 8
            assert oA % 2 == 0 and oB % 2 == 0
            assert offA_sd(item, oA) == oA and offB_sd(item, oB) == oB
            P[e].append(item)
            DOUBLE[m, e].append(item)

    def add_aux_odd(x, d, m):
        nz = tuple(k0 for k0, val in enumerate(x) if val)
        assert len(nz) == 11
        i0, i1, i2, i3, i4, i5, i6, i7, i8, i9, i10 = nz
        u = tuple(t // 2 - 4 for t in raw(x))
        assert sum(u) == 0
        if sum(d[4 * j] + d[4 * j + 2] for j in range(3)) != 0:
            return
        aux_m = AUX_ODD[m]
        seen_m = auxodd_seen[m]
        for o0, o1, o2, o3, o4, o5, o6, b, a0, a1, a2, a3, a4, a5, b0, b1 in perms_info:
            if abs(d[b0] + d[b1]) != 1:
                continue
            oA = x[a0] + x[a1] + x[a2] + x[a3] + x[a4] + x[a5] - 24
            oB = x[b0] + x[b1] - 8
            if oA % 2 != 0 or oB % 2 != 1:
                continue
            mask = b[i0] | b[i1] | b[i2] | b[i3] | b[i4] | b[i5] | b[i6] | b[i7] | b[i8] | b[i9] | b[i10]
            if mask in seen_m:
                continue
            seen_m.add(mask)
            key = mask, u[o0] + u[o1] + u[o2], (u[o0] + u[o3], u[o1] + u[o4], u[o2] + u[o5], u[o6])
            assert key[1] % 2 == 0
            assert offA_sd(key, oA) == oA and offB_sd(key, oB) == oB
            aux_m.append(key)

    def add_aux_43(x_q, d, m):
        nz = tuple(k0 for k0, val in enumerate(x_q) if val)
        assert len(nz) == 11
        i0, i1, i2, i3, i4, i5, i6, i7, i8, i9, i10 = nz
        if abs(sum(d[4 * j] + d[4 * j + 2] for j in range(3))) != 1:
            return
        yA_q = sum(x_q[4 * j] + x_q[4 * j + 2] for j in range(3)) - 24
        rem43 = yA_q - Q(42, 43)
        if rem43.denominator != 1 or rem43.numerator % 2 != 0:
            return
        cA = rem43.numerator
        rx = raw(x_q)
        assert all(val.denominator == 1 and val.numerator % 2 == 0 for val in rx)
        u = tuple(val.numerator // 2 - 4 for val in rx)
        assert sum(u) == 0
        aux_m = AUX_43[m]
        seen_m = aux43_seen[m]
        for o0, o1, o2, o3, o4, o5, o6, b, a0, a1, a2, a3, a4, a5, b0, b1 in perms_info:
            if d[b0] + d[b1] != 0:
                continue
            yB_q = x_q[b0] + x_q[b1] - 8
            if yB_q.denominator != 1 or yB_q.numerator % 2 != 0:
                continue
            oB = yB_q.numerator
            mask = b[i0] | b[i1] | b[i2] | b[i3] | b[i4] | b[i5] | b[i6] | b[i7] | b[i8] | b[i9] | b[i10]
            if mask in seen_m:
                continue
            seen_m.add(mask)
            key = mask, u[o0] + u[o1] + u[o2], (u[o0] + u[o3], u[o1] + u[o4], u[o2] + u[o5], u[o6])
            assert key[1] % 2 == 0
            assert offA_sd(key, cA) == cA and offB_sd(key, oB) == oB
            aux_m.append(key)

    max_f2_minor = 0
    for v in ordinary():
        assert all(sum(v[i::4]) == 28 for i in range(4))
        assert all(sum(v[i : i + 4]) == 16 for i in range(0, 28, 4))
        assert sum(t > 0 for t in v) == 10
        D = list(directions(v))
        S = [charge(d, Z) for d in D]
        a = [-dot(d, reward(v)) for d in D]
        assert all(g > 12 * abs(s) for g, s in zip(a, S))
        add(v)
        G_mat = [[dot(f, q) for f in D] for q in map(reward, D)]
        for i, d in enumerate(D):
            assert sum(abs(t) for t in raw(d)) <= 4
            s = S[i]
            if s not in (0, 1, 2):
                continue
            assert G_mat[i][i] > 0
            d_raw = raw(d)
            for m in MUS:
                t_q = Q(a[i] + m * s, G_mat[i][i])
                if t_q <= 0:
                    continue
                if t_q.denominator == 1:
                    t = t_q.numerator
                    if (s == 1 and t % 4 != 2) or (t % 2 and any(d_raw)):
                        continue
                    x = tuple(l + t * r for l, r in zip(v, d))
                    if min(x) < 0 or x.count(0) != 17:
                        continue
                    gaps = [g + m * y - t * u for g, y, u in zip(a, S, G_mat[i])]
                    assert gaps[i] == 0
                    if min(gaps[:i] + gaps[i + 1 :]) > 0:
                        if t % 2:
                            assert not s
                            add_aux_odd(x, d, m)
                        else:
                            add(x, None if s else d, m, pivot=d if s else None)
                elif t_q.denominator == 43 and s == 0 and not any(d_raw):
                    x_q = tuple(Q(l) + t_q * r for l, r in zip(v, d))
                    if min(x_q) < 0 or sum(val == 0 for val in x_q) != 17:
                        continue
                    gaps = [g + m * y - t_q * u for g, y, u in zip(a, S, G_mat[i])]
                    assert gaps[i] == 0
                    if min(gaps[:i] + gaps[i + 1 :]) > 0:
                        assert min(val for val in x_q if val > 0) >= Q(1, 43)
                        assert min(gaps[:i] + gaps[i + 1 :]) >= Q(1, 43)
                        add_aux_43(x_q, d, m)
        for i, j in combinations(range(18), 2):
            si, sj = S[i], S[j]
            mxs = max(abs(si), abs(sj))
            if mxs > 1:
                continue
            h = G_mat[i][i] * G_mat[j][j] - G_mat[i][j] ** 2
            assert h > 0
            if mxs == 0:
                ai, aj = a[i], a[j]
                t, r = divmod(ai * G_mat[j][j] - aj * G_mat[i][j], h)
                l, ww = divmod(aj * G_mat[i][i] - ai * G_mat[i][j], h)
                if r or ww or t <= 0 or l <= 0 or t % 2 or l % 2:
                    continue
                x = tuple(k + t * u + l * y for k, u, y in zip(v, D[i], D[j]))
                if min(x) < 0 or x.count(0) != 16:
                    continue
                ri, rj = raw(D[i]), raw(D[j])
                z = charge(x, Z) // 2 - 12
                assert all(val % 2 == 0 for val in x) and z % 2 == 0
                u_v = tuple(val // 2 - 4 for val in raw(x))
                assert sum(u_v) == 0
                valid_ms = [
                    m
                    for m in MUS
                    if all(
                        g + m * y - t * u - l * b > 0
                        for k_idx, (g, y, u, b) in enumerate(zip(a, S, G_mat[i], G_mat[j]))
                        if k_idx not in (i, j)
                    )
                ]
                if not valid_ms:
                    continue
                i0, i1, i2, i3, i4, i5, i6, i7, i8, i9, i10, i11 = (k0 for k0, val in enumerate(x) if val)
                for o0, o1, o2, o3, o4, o5, o6, b, a0, a1, a2, a3, a4, a5, b0, b1 in perms_info:
                    s1 = (ri[o0] + ri[o3], ri[o1] + ri[o4], ri[o2] + ri[o5], ri[o6])
                    s2 = (rj[o0] + rj[o3], rj[o1] + rj[o4], rj[o2] + rj[o5], rj[o6])
                    n4 = cross_normal_cached(s1, s2)
                    if n4 not in VALID_N4:
                        continue
                    for c0, c1 in EDGES:
                        det2 = abs(s1[c0] * s2[c1] - s1[c1] * s2[c0])
                        if det2 > max_f2_minor:
                            max_f2_minor = det2
                    mask = b[i0] | b[i1] | b[i2] | b[i3] | b[i4] | b[i5] | b[i6] | b[i7] | b[i8] | b[i9] | b[i10] | b[i11]
                    item = mask, z, (u_v[o0] + u_v[o3], u_v[o1] + u_v[o4], u_v[o2] + u_v[o5], u_v[o6])
                    oA = x[a0] + x[a1] + x[a2] + x[a3] + x[a4] + x[a5] - 24
                    oB = x[b0] + x[b1] - 8
                    assert oA % 2 == 0 and oB % 2 == 0
                    assert offA_sd(item, oA) == oA and offB_sd(item, oB) == oB
                    for m in valid_ms:
                        if mask not in f2_seen[m, n4]:
                            f2_seen[m, n4].add(mask)
                            F2[m, n4].append(item)
                continue
            # mxs == 1: P (even t, l), PJ_odd (one S=±1 t%4=2, one S=0 odd invisible), or PJ_43 (t2 den=43 invisible)!
            for m in MUS:
                ai, aj = a[i] + m * si, a[j] + m * sj
                t_q = Q(ai * G_mat[j][j] - aj * G_mat[i][j], h)
                l_q = Q(aj * G_mat[i][i] - ai * G_mat[i][j], h)
                if t_q <= 0 or l_q <= 0:
                    continue
                if t_q.denominator == 1 and l_q.denominator == 1 and t_q.numerator % 2 == 0 and l_q.numerator % 2 == 0:
                    t, l = t_q.numerator, l_q.numerator
                    if (t * si + l * sj) % 4 != 2:
                        continue
                    x = tuple(k + t * u + l * y for k, u, y in zip(v, D[i], D[j]))
                    if min(x) < 0 or x.count(0) != 16:
                        continue
                    gaps = [
                        g + m * y - t * u - l * b
                        for g, y, u, b in zip(a, S, G_mat[i], G_mat[j])
                    ]
                    if any(g <= 0 for k_idx, g in enumerate(gaps) if k_idx not in (i, j)):
                        continue
                    assert gaps[i] == gaps[j] == 0
                    add(x, tuple(si * y - sj * u for u, y in zip(D[i], D[j])), m, True)
                elif si == 0 or sj == 0:
                    if si == 0:
                        ie, ia, te, la = j, i, l_q, t_q
                    else:
                        ie, ia, te, la = i, j, t_q, l_q
                    dj = D[ia]
                    if te.denominator != 1 or te.numerator % 4 != 2 or any(raw(dj)):
                        continue
                    if la.denominator not in (1, 43):
                        continue
                    if la.denominator == 1 and la.numerator % 2 == 0:
                        continue
                    x_q = tuple(Q(k) + te * u + la * y for k, u, y in zip(v, D[ie], dj))
                    if min(x_q) < 0 or sum(val == 0 for val in x_q) != 16:
                        continue
                    gaps = [
                        g + m * y - te * u - la * b
                        for g, y, u, b in zip(a, S, G_mat[ie], G_mat[ia])
                    ]
                    if any(g <= 0 for k_idx, g in enumerate(gaps) if k_idx not in (ie, ia)):
                        continue
                    assert gaps[ie] == gaps[ia] == 0
                    rx = raw(x_q)
                    assert all(val.denominator == 1 and val.numerator % 2 == 0 for val in rx)
                    u_v = tuple(val.numerator // 2 - 4 for val in rx)
                    z_v = (sum(x_q[k0] for k0 in Z)).numerator // 2 - 12
                    assert z_v % 2 == 1 and sum(u_v) == 0
                    i0, i1, i2, i3, i4, i5, i6, i7, i8, i9, i10, i11 = (k0 for k0, val in enumerate(x_q) if val)
                    dY_A2 = sum(dj[4 * k0] + dj[4 * k0 + 2] for k0 in range(3))
                    if la.denominator == 43 and abs(dY_A2) == 1:
                        assert min(val for val in x_q if val > 0) >= Q(1, 43)
                        assert min(g for k_idx, g in enumerate(gaps) if k_idx not in (ie, ia)) >= Q(1, 43)
                        yA_q = sum(x_q[4 * k0] + x_q[4 * k0 + 2] for k0 in range(3)) - 24
                        rem43 = yA_q - Q(42, 43)
                        if rem43.denominator != 1 or rem43.numerator % 2 != 0:
                            continue
                        cA = rem43.numerator
                        seen_m = pj43_seen[m]
                        ls_m = PJ_43[m]
                        for o0, o1, o2, o3, o4, o5, o6, b, a0, a1, a2, a3, a4, a5, b0, b1 in perms_info:
                            if dj[b0] + dj[b1] != 0:
                                continue
                            yB_q = x_q[b0] + x_q[b1] - 8
                            if yB_q.denominator != 1 or yB_q.numerator % 2 != 0:
                                continue
                            oB = yB_q.numerator
                            mask = b[i0] | b[i1] | b[i2] | b[i3] | b[i4] | b[i5] | b[i6] | b[i7] | b[i8] | b[i9] | b[i10] | b[i11]
                            if mask in seen_m:
                                continue
                            seen_m.add(mask)
                            item = mask, z_v, (u_v[o0] + u_v[o3], u_v[o1] + u_v[o4], u_v[o2] + u_v[o5], u_v[o6])
                            assert offA_sd(item, cA) == cA and offB_sd(item, oB) == oB
                            ls_m.append(item)
                    elif la.denominator == 1 and dY_A2 == 0:
                        seen_m = pjodd_seen[m]
                        ls_m = PJ_ODD[m]
                        for o0, o1, o2, o3, o4, o5, o6, b, a0, a1, a2, a3, a4, a5, b0, b1 in perms_info:
                            if abs(dj[b0] + dj[b1]) != 1:
                                continue
                            yA_q = x_q[a0] + x_q[a1] + x_q[a2] + x_q[a3] + x_q[a4] + x_q[a5] - 24
                            yB_q = x_q[b0] + x_q[b1] - 8
                            if yA_q.denominator != 1 or yB_q.denominator != 1:
                                continue
                            oA, oB = yA_q.numerator, yB_q.numerator
                            if oA % 2 != 0 or oB % 2 != 1:
                                continue
                            mask = b[i0] | b[i1] | b[i2] | b[i3] | b[i4] | b[i5] | b[i6] | b[i7] | b[i8] | b[i9] | b[i10] | b[i11]
                            if mask in seen_m:
                                continue
                            seen_m.add(mask)
                            item = mask, z_v, (u_v[o0] + u_v[o3], u_v[o1] + u_v[o4], u_v[o2] + u_v[o5], u_v[o6])
                            assert offA_sd(item, oA) == oA and offB_sd(item, oB) == oB
                            ls_m.append(item)

    assert max_f2_minor == 1
    assert len(V) == len(set(V)) == 80640
    es = [x for ls in E.values() for x in ls]
    assert len(es) == len(set(es)) == len({x[0] for x in es}) == 103680
    for m in MUS:
        fs = [x for e in TYPES for x in F[m, e]]
        assert len(set(fs)) == len(fs)
        assert not ({x[0] for x in fs} & {x[0] for x in H[m]})
        assert all(
            len(F[m, e]) == (1152 if len(e) == 4 else (192 if 3 in e else 576))
            for e in WIDE
        )
        assert len(E[m]) == (28800 if abs(m) == 12 else 23040)
        for e in EDGES:
            assert len(F[m, e]) == (
                5952 if 3 in e else (13728 if abs(m) == 12 else 13344)
            )
        assert len(PJ_43[m]) == (1296 if abs(m) == 12 else 0)
        assert len(PJ_ODD[m]) == (864 if abs(m) == 12 else 0)
        f2_m_set = set()
        for n4 in VALID_N4:
            exp_n = (
                (4752 if abs(m) == 12 else 4656)
                if n4 == (1, 1, 1, -3)
                else (1840 if abs(m) == 12 else 1808)
                if sorted(abs(t) for t in n4) == [1, 1, 1, 3]
                else (1136 if abs(m) == 12 else 1120)
            )
            assert len(F2[m, n4]) == exp_n
            f2_m_set.update(x[0] for x in F2[m, n4])
        assert len(f2_m_set) == sum(len(F2[m, n4]) for n4 in VALID_N4)
    assert sum(len(ls) for ls in P.values()) == len(pairs) == 31104
    # Pairwise mask disjointness of ALL 11-cell and 12-cell families!
    p_m = {x[0] for ls in P.values() for x in ls}
    pj43_m = {x[0] for ls in PJ_43.values() for x in ls}
    pjodd_m = {x[0] for ls in PJ_ODD.values() for x in ls}
    f2_m = {x[0] for ls in F2.values() for x in ls}
    assert len(p_m) == 31104 and len(pj43_m) == 2592 and len(pjodd_m) == 1728
    assert not (p_m & pj43_m) and not (p_m & pjodd_m) and not (p_m & f2_m)
    assert not (pj43_m & pjodd_m) and not (pj43_m & f2_m) and not (pjodd_m & f2_m)
    a43_m = {x[0] for ls in AUX_43.values() for x in ls}
    aodd_m = {x[0] for ls in AUX_ODD.values() for x in ls}
    assert not (a43_m & aodd_m)
    nonaux11 = {x[0] for ls in E.values() for x in ls} | {x[0] for ls in F.values() for x in ls} | {x[0] for ls in H.values() for x in ls}
    assert not (a43_m & nonaux11) and not (aodd_m & nonaux11)
    for m, j in product(MUS, range(1, 4)):
        ls = SPECIAL[m, j]
        assert len(ls) == 384
        moments(ls, "W")
    for m, ls in AUX_43.items():
        assert len(ls) == len({mask for mask, z, u in ls}) == 8640
        moments(ls, "J43")
    for m, ls in AUX_ODD.items():
        assert len(ls) == len({mask for mask, z, u in ls}) == 5760
        moments(ls, "Jodd")
    for (m, n4), ls in F2.items():
        moments(ls, "F2")
    for m, ls in PJ_43.items():
        if ls:
            moments(ls, "PJ43")
    for m, ls in PJ_ODD.items():
        if ls:
            moments(ls, "PJodd")
    return V, E, F, P, H, slopes


def oriented(u, p):
    return tuple((-1 if p >= 32 else 1) * x for x in turn(u, p % 4))


def paired_mark(d, p, f, q):
    r = tuple(b - 2 * a for a, b in zip(oriented(d, p), oriented(f, q)))
    return tuple(i for i, x in enumerate(r) if x)


V0 = Q(172, 7)
C = K * V0 / 2
T2 = 1 / (2 * C)
X2 = 4 * T2 / N
WT = (T2,) + (X2,) * 4
DEN_W = 1199872
IW = (763, 28, 28, 28, 28)
assert WT == tuple(Q(x, DEN_W) for x in IW)


def positive(mat, n, bound):
    """Exact pure-integer Bareiss (Sylvester) positive-definiteness check for 5x5 matrices."""
    M = [[n * bound * int(i == j) - mat[i][j] for i in range(5)] for j in range(5)]
    prev = 1
    for k in range(5):
        piv = M[k][k]
        assert piv > 0
        mk = M[k]
        for i in range(k + 1, 5):
            mi = M[i]
            mik = mi[k]
            for j in range(k + 1, 5):
                q, rem = divmod(piv * mi[j] - mik * mk[j], prev)
                assert rem == 0
                mi[j] = q
        prev = piv


def mat_traces_I(R2):
    """Exact integer traces (t1, t2, t3) of M = R2 * diag(IW) for symmetric 5x5 R2."""
    M = [[R2[i][j] * IW[j] for j in range(5)] for i in range(5)]
    t1 = M[0][0] + M[1][1] + M[2][2] + M[3][3] + M[4][4]
    t2 = sum(M[i][i] * M[i][i] for i in range(5)) + 2 * sum(
        M[i][j] * M[j][i] for i in range(5) for j in range(i + 1, 5)
    )
    t3 = 0
    for i in range(5):
        mii = M[i][i]
        t3 += mii * mii * mii
        for j in range(5):
            if j != i:
                t3 += 3 * mii * M[i][j] * M[j][i]
    for i in range(5):
        mi = M[i]
        for j in range(i + 1, 5):
            mij = mi[j]
            mj = M[j]
            for k in range(j + 1, 5):
                t3 += 6 * mij * mj[k] * M[k][i]
    return t1, t2, t3


def moments(ls, kind):
    data = Counter((z + int(kind in ("E", "P", "PJ43", "PJodd")),) + u for mask, z, u in ls)
    n = len(ls)
    mat = [[0] * 5 for _ in range(5)]
    mu = [0] * 5
    for x, c in data.items():
        x0, x1, x2, x3, x4 = x
        cx0, cx1, cx2, cx3, cx4 = c * x0, c * x1, c * x2, c * x3, c * x4
        mu[0] += cx0
        mu[1] += cx1
        mu[2] += cx2
        mu[3] += cx3
        mu[4] += cx4
        mat[0][0] += cx0 * x0
        mat[0][1] += cx0 * x1
        mat[0][2] += cx0 * x2
        mat[0][3] += cx0 * x3
        mat[0][4] += cx0 * x4
        mat[1][1] += cx1 * x1
        mat[1][2] += cx1 * x2
        mat[1][3] += cx1 * x3
        mat[1][4] += cx1 * x4
        mat[2][2] += cx2 * x2
        mat[2][3] += cx2 * x3
        mat[2][4] += cx2 * x4
        mat[3][3] += cx3 * x3
        mat[3][4] += cx3 * x4
        mat[4][4] += cx4 * x4
    for i in range(5):
        for j in range(i + 1, 5):
            mat[j][i] = mat[i][j]
    bound = {"E": 27, "F": 30, "P": 43, "W": 37, "J43": 34, "Jodd": 31, "F2": 41, "PJ43": 29, "PJodd": 32}[kind]
    positive(mat, n, bound)
    assert (
        mat[1][1] + mat[2][2] + mat[3][3] + mat[4][4]
        <= n * {"E": 70, "F": 62, "P": 80, "W": 79, "J43": 74, "Jodd": 75, "F2": 61, "PJ43": 74, "PJodd": 77}[kind]
    )
    if kind == "E":
        assert mat[0][0] * 10 <= 213 * n
    assert mat[0][0] <= n * {
        "E": 22,
        "F": 25,
        "P": 33,
        "W": 31,
        "J43": 30,
        "Jodd": 22,
        "F2": 38,
        "PJ43": 26,
        "PJodd": 16,
    }[kind]
    mu_sq = mu[0] * mu[0] + mu[1] * mu[1] + mu[2] * mu[2] + mu[3] * mu[3] + mu[4] * mu[4]
    if kind == "P":
        assert 100 * mu_sq <= 1024 * n * n
    elif kind in ("PJ43", "PJodd"):
        assert 100 * mu_sq <= 320 * n * n
    elif kind in ("J43", "Jodd"):
        assert mu_sq == 0
    else:
        assert 100 * mu_sq <= n * n * (225 if kind == "E" else 2)
    if kind == "E":
        for bits in product((0, 1), repeat=4):
            if sum(bits) in (0, 4):
                continue
            a = [(x, -c if dot(x[1:], bits) % 2 else c) for x, c in data.items()]
            b = abs(sum(c for x, c in a))
            if sum(bits) == 2:
                assert b == 0
            elif bits[3] == int(sum(bits) == 1):
                assert 100 * b <= 44 * n
            else:
                assert 15 * b <= 2 * n
            assert (
                100 * sum(sum(c * x[i] for x, c in a) ** 2 for i in range(5))
                <= (
                    28
                    if sum(bits) == 2
                    else 289
                    if bits[3] == int(sum(bits) == 1)
                    else 121
                )
                * n
                * n
            )
    return mat[0][0]


def tr_mat(M, d):
    if d == 1:
        return sum(M[i][i] for i in range(5))
    if d == 2:
        return sum(M[i][j] * M[j][i] for i in range(5) for j in range(5))
    if d == 3:
        return sum(
            M[i][j] * M[j][k] * M[k][i]
            for i in range(5)
            for j in range(5)
            for k in range(5)
        )
    return sum(
        M[i][j] * M[j][k] * M[k][l] * M[l][i]
        for i in range(5)
        for j in range(5)
        for k in range(5)
        for l in range(5)
    )


def pair_check(cats):
    _V, E, _F, _P, H, slopes = cats
    kinds = tuple(range(4)) + tuple(range(32, 36))

    def bins_base(cat_ls, shift):
        b = defaultdict(Counter)
        for item in cat_ls:
            _mask, z, u = item
            b[slopes[item]][(z + shift,) + u] += 1
        out = []
        for d, ls in b.items():
            n = 0
            mean = [0] * 5
            sec = [[0] * 5 for _ in range(5)]
            e1 = e2 = e3 = e4 = 0
            eu = [0] * 5
            for x, c in ls.items():
                n += c
                x0, x1, x2, x3, x4 = x
                a = 763 * x0 * x0 + 28 * (x1 * x1 + x2 * x2 + x3 * x3 + x4 * x4)
                ca = c * a
                ca2 = ca * a
                e1 += ca
                e2 += ca2
                e3 += ca2 * a
                e4 += ca2 * a * a
                mean[0] += c * x0
                mean[1] += c * x1
                mean[2] += c * x2
                mean[3] += c * x3
                mean[4] += c * x4
                eu[0] += ca * x0
                eu[1] += ca * x1
                eu[2] += ca * x2
                eu[3] += ca * x3
                eu[4] += ca * x4
                for i in range(5):
                    cxi = c * x[i]
                    si = sec[i]
                    for j in range(i, 5):
                        si[j] += cxi * x[j]
            for i in range(5):
                for j in range(i + 1, 5):
                    sec[j][i] = sec[i][j]
            out.append((d, n, mean, sec, e1, e2, e3, e4, eu))
        return out

    def rot_bin(recs, p):
        sgn = (1, 1, 1, 1, 1) if p < 32 else (1, -1, -1, -1, -1)
        ix = (0, 1 + (-p) % 4, 1 + (1 - p) % 4, 1 + (2 - p) % 4, 1 + (3 - p) % 4)
        out = []
        for d, n, mean, sec, e1, e2, e3, e4, eu in recs:
            m2 = [sgn[i] * mean[ix[i]] for i in range(5)]
            eu2 = [sgn[i] * eu[ix[i]] for i in range(5)]
            s2 = [[sgn[i] * sgn[j] * sec[ix[i]][ix[j]] for j in range(5)] for i in range(5)]
            out.append((d, n, m2, s2, e1, e2, e3, e4, eu2))
        return out

    totals = Counter()
    sp_totals = Counter()
    by_slot = defaultdict(lambda: [0, [[0] * 5 for _ in range(5)], [0] * 5, 0, 0, 0])
    sp_slot = defaultdict(lambda: [0, [[0] * 5 for _ in range(5)], [0] * 5])

    for m in MUS:
        assert len(H[m]) == (1728 if abs(m) == 4 else 0)
        assert len(set(H[m])) == len(H[m])
        if not H[m]:
            continue
        base_E = bins_base(E[m], 1)
        base_H = bins_base(H[m], 0)
        left = {p: rot_bin(base_E, p) for p in range(4)}
        right = {q: rot_bin(base_H, q) for q in kinds}
        # By global sign symmetry (p, q) -> (p ^ 32, q ^ 32), p in 0..3 with doubled mult is exact!
        for p in range(4):
            lp = [(oriented(d, p), d, n, a, A, ea1, ea2, ea3, ea4, eau) for d, n, a, A, ea1, ea2, ea3, ea4, eau in left[p]]
            for q in kinds:
                mult = 16 * (8 - int(p == q))
                rq = [(oriented(f, q), f, k, b, D_m, ha1, ha2, ha3, ha4, hau) for f, k, b, D_m, ha1, ha2, ha3, ha4, hau in right[q]]
                for od, d, n, a, A, ea1, ea2, ea3, ea4, eau in lp:
                    od0, od1, od2, od3 = od
                    for of, f, k, b, D_m, ha1, ha2, ha3, ha4, hau in rq:
                        r0 = of[0] - 2 * od0
                        r1 = of[1] - 2 * od1
                        r2 = of[2] - 2 * od2
                        r3 = of[3] - 2 * od3
                        e = E_BY_NZ[(1 if r0 else 0) | (2 if r1 else 0) | (4 if r2 else 0) | (8 if r3 else 0)]
                        if not e:
                            continue
                        nk = n * k
                        if e == (0, 1, 2):
                            EH_RAT3[Q(r1, r0)] += mult * nk
                        elif e == (0, 1, 2, 3):
                            EH_RAT4[Q(r1, r0)] += mult * nk
                        rec = by_slot[e, p, q, m]
                        rec[0] += nk
                        rmu = rec[2]
                        rM = rec[1]
                        for i in range(5):
                            rmu[i] += k * a[i] + n * b[i]
                            ri = rM[i]
                            Ai = A[i]
                            Di = D_m[i]
                            ai = a[i]
                            bi = b[i]
                            for j in range(i, 5):
                                ri[j] += k * Ai[j] + n * Di[j] + ai * b[j] + a[j] * bi
                        if e in ((0, 1), (0, 2), (0, 1, 2), (0, 1, 2, 3)):
                            cross2 = sum(
                                IW[i] * IW[j] * A[i][j] * D_m[i][j]
                                for i in range(5)
                                for j in range(5)
                            )
                            crossE = sum(IW[i] * eau[i] * b[i] for i in range(5))
                            crossH = sum(IW[i] * a[i] * hau[i] for i in range(5))
                            rec[3] += 3 * (
                                k * ea2 + n * ha2 + 2 * ea1 * ha1 + 4 * cross2 + 4 * crossE + 4 * crossH
                            )
                            rec[4] += 15 * 8 * (k * ea3 + 3 * ea2 * ha1 + 3 * ea1 * ha2 + n * ha3)
                            rec[5] += 105 * 16 * (
                                k * ea4 + 4 * ea3 * ha1 + 6 * ea2 * ha2 + 4 * ea1 * ha3 + n * ha4
                            )
                        if len(e) == 4:
                            r = (r0, r1, r2, r3)
                            for pair in ((0, 1), (0, 2), (0, 3)):
                                if r[pair[0]] + r[pair[1]] != 0:
                                    sr = sp_slot[pair, p, q, m]
                                    sr[0] += nk
                                    smu = sr[2]
                                    sM = sr[1]
                                    for i in range(5):
                                        smu[i] += k * a[i] + n * b[i]
                                        si = sM[i]
                                        Ai = A[i]
                                        Di = D_m[i]
                                        ai = a[i]
                                        bi = b[i]
                                        for j in range(i, 5):
                                            si[j] += k * Ai[j] + n * Di[j] + ai * b[j] + a[j] * bi

    eh_acc = defaultdict(lambda: [0, 0, Q(0), Q(0), 0, 0, 0])
    for (e, p, q, m), (n, M, mu, m4s, m6s, m8s) in by_slot.items():
        for i in range(5):
            for j in range(i + 1, 5):
                M[j][i] = M[i][j]
        mult = 16 * (8 - int(p == q))
        JOINT[e, m, p % 4, q % 4] += n * mult
        assert dot(mu, mu) <= 9 * n * n
        totals[e] += n * mult
        assert M[0][0] <= 38 * n
        positive(M, n, 58)
        assert M[1][1] + M[2][2] + M[3][3] + M[4][4] <= 133 * n
        if e in ((0, 1), (0, 2), (0, 1, 2), (0, 1, 2, 3)):
            t1, t2, t3 = mat_traces_I(M)
            ac = eh_acc[e]
            ac[0] += mult * n
            ac[1] += mult * t1
            ac[2] += Q(mult * (t1 * t1 + 2 * t2), n)
            ac[3] += Q(mult * (t1**3 + 6 * t1 * t2 + 8 * t3), n * n)
            ac[4] += mult * m4s
            ac[5] += mult * m6s
            ac[6] += mult * m8s
    for e, ac in eh_acc.items():
        tot_w = ac[0]
        EH_STATS[e] = (
            Q(ac[1], tot_w * DEN_W),
            ac[2] / (tot_w * DEN_W**2),
            ac[3] / (tot_w * DEN_W**3),
            Q(ac[4], tot_w * DEN_W**2),
            Q(ac[5], tot_w * DEN_W**3),
            Q(ac[6], tot_w * DEN_W**4),
        )

    sp_acc = defaultdict(lambda: [0, 0, Q(0), Q(0)])
    for (pair, p, q, m), (n, M, mu) in sp_slot.items():
        for i in range(5):
            for j in range(i + 1, 5):
                M[j][i] = M[i][j]
        mult = 16 * (8 - int(p == q))
        SPLIT_JOINT[pair, m, p % 4, q % 4] += n * mult
        sp_totals[pair] += n * mult
        assert dot(mu, mu) <= 9 * n * n
        assert M[0][0] <= 39 * n
        positive(M, n, 58)
        assert M[1][1] + M[2][2] + M[3][3] + M[4][4] <= 133 * n
        if pair in ((0, 1), (0, 2)):
            t1, t2, t3 = mat_traces_I(M)
            ac = sp_acc[pair]
            ac[0] += mult * n
            ac[1] += mult * t1
            ac[2] += Q(mult * (t1 * t1 + 2 * t2), n)
            ac[3] += Q(mult * (t1**3 + 6 * t1 * t2 + 8 * t3), n * n)
    for pair, ac in sp_acc.items():
        tot_w = ac[0]
        EH_STATS["SP", pair] = (
            Q(ac[1], tot_w * DEN_W),
            ac[2] / (tot_w * DEN_W**2),
            ac[3] / (tot_w * DEN_W**3),
        )

    PAIR.update({e: Q(totals[e], K * 103680 * 80640) for e in TYPES})
    assert all(PAIR[e] == Q(253, 7200) for e in EDGES)
    SPLIT_PAIR.update({pair: Q(sp_totals[pair], K * 103680 * 80640) for pair in ((0, 1), (0, 2), (0, 3))})
    assert all(SPLIT_PAIR[pair] == Q(1327, 12600) for pair in ((0, 1), (0, 2), (0, 3)))


def gen3e_check(cats):
    """Verify full-slope general 3-E on 2-edge (excluding E3EW {0,2,>=3} triples) and 3E_ew (E(0)+E(e)+E(w)) on edge+wide."""
    _V, E, _F, _P, _H, slopes = cats
    kinds = tuple(range(4)) + tuple(range(32, 36))
    # Check max 2x2 minor across ALL oriented E slopes (for HBOUND), modulo cyclic+sign symmetry!
    all_sl = set()
    for m in MUS:
        for sl in {slopes[item] for item in E[m]}:
            for p in kinds:
                all_sl.add(oriented(sl, p))
    canon_s1 = {min(oriented(s, p) for p in kinds) for s in all_sl}
    max_det = 0
    for s1 in canon_s1:
        for s2 in all_sl:
            d10, d11, d12, d13 = s2[0] - s1[0], s2[1] - s1[1], s2[2] - s1[2], s2[3] - s1[3]
            for s3 in all_sl:
                d20, d21, d22, d23 = s3[0] - s1[0], s3[1] - s1[1], s3[2] - s1[2], s3[3] - s1[3]
                v = max(
                    abs(d10 * d21 - d11 * d20),
                    abs(d10 * d22 - d12 * d20),
                    abs(d10 * d23 - d13 * d20),
                    abs(d11 * d22 - d12 * d21),
                    abs(d11 * d23 - d13 * d21),
                    abs(d12 * d23 - d13 * d22),
                )
                if v > max_det:
                    max_det = v
    assert max_det <= 10

    def rot_mu_r2(mu0, r20, p):
        sgn = (1, 1, 1, 1, 1) if p < 32 else (1, -1, -1, -1, -1)
        ix = (0, 1 + (-p) % 4, 1 + (1 - p) % 4, 1 + (2 - p) % 4, 1 + (3 - p) % 4)
        mu2 = [sgn[i] * mu0[ix[i]] for i in range(5)]
        r22 = [[sgn[i] * sgn[j] * r20[ix[i]][ix[j]] for j in range(5)] for i in range(5)]
        return mu2, r22

    def add_bin(acc, n, mu, r2):
        acc[0] += n
        am, ar = acc[1], acc[2]
        for i in range(5):
            am[i] += mu[i]
            for j in range(5):
                ar[i][j] += r2[i][j]

    # Build per-m base slope stats ONCE (via Counter), then rotate for cls_bins, supp_bins, sp_e_bins!
    for m in MUS:
        e_cnt_sl = defaultdict(Counter)
        for item in E[m]:
            _, z, u = item
            e_cnt_sl[slopes[item]][(z,) + u] += 1
        base_sl = {}
        for sl, cnts in e_cnt_sl.items():
            n = sum(cnts.values())
            mu0 = [0] * 5
            r20 = [[0] * 5 for _ in range(5)]
            for x, c in cnts.items():
                for i in range(5):
                    mu0[i] += c * x[i]
                    for j in range(5):
                        r20[i][j] += c * x[i] * x[j]
            base_sl[sl] = (n, mu0, r20)

        # 1) All oriented E slopes for general 3-E on 2-edge (excluding E3EW {0, 2, >=3} pattern)!
        cls_bins = {}
        for k in range(8):
            p = k if k < 4 else 32 + (k - 4)
            st = {}
            for sl, (n, mu0, r20) in base_sl.items():
                os = oriented(sl, p)
                mu_r, r2_r = rot_mu_r2(mu0, r20, p)
                acc = st.get(os)
                if acc is None:
                    st[os] = [n, mu_r, r2_r]
                else:
                    add_bin(acc, n, mu_r, r2_r)
            cls_bins[k] = {os: tuple(v) for os, v in st.items()}

        def shift_z1(n, mu0, r20):
            mu1 = [mu0[0] + n] + mu0[1:]
            r21 = [row[:] for row in r20]
            r21[0][0] += 2 * mu0[0] + n
            for j in range(1, 5):
                r21[0][j] += mu0[j]
                r21[j][0] += mu0[j]
            return mu1, r21

        # Check only the 3 cyclic normal orbits; remaining 4 normals are cyclic rotations!
        # By global sign symmetry (sg1,sg2,sg3)->(sg1^4,sg2^4,sg3^4), z*u cancels and (z^2, u*u^T) doubles!
        n4_orbits = (
            ((1, 1, 1, -3), (0, 1, 2, 3), 1, ((1, 1, 1, -3), (1, 1, -3, 1), (1, -3, 1, 1), (3, -1, -1, -1))),
            ((1, 1, -1, -1), (0, 1), 2, ((1, 1, -1, -1), (1, -1, -1, 1))),
            ((1, -1, 1, -1), (0,), 4, ((1, -1, 1, -1),)),
        )
        assert {n for _, _, _, grp in n4_orbits for n in grp} == VALID_N4
        for n4, r1_vals, r1_mult, grp in n4_orbits:
            tot_cnt = 0
            acc_w = 0
            acc_H = 0
            acc_H2 = Q(0)
            acc_H3 = Q(0)
            by_p_k = []
            by_p_k_sh = []
            all_os_by_p = defaultdict(set)
            for kk in range(8):
                bp = defaultdict(list)
                bp_sh = defaultdict(list)
                for os, (n0_, mu0_, A0_) in cls_bins[kk].items():
                    pr = dot(n4, os)
                    all_os_by_p[pr].add(os)
                    bp[pr].append((os, n0_, mu0_, A0_))
                    mu1_, A1_ = shift_z1(n0_, mu0_, A0_)
                    bp_sh[pr].append((os, n0_, mu1_, A1_))
                by_p_k.append(bp)
                by_p_k_sh.append(bp_sh)
            # Precompute non-collinear os3 aggregates per (proj, k3, os1, os2) ONCE outside (r1, r2, r3, sg2, sg3)!
            pre3 = {}
            for proj, os_set in all_os_by_p.items():
                os_list = list(os_set)
                for k3 in range(8):
                    l3 = by_p_k[k3].get(proj)
                    if not l3:
                        continue
                    tbl = {}
                    for os1 in os_list:
                        a0, a1, a2, a3 = os1
                        sz1 = (a0 != 0) + (a1 != 0) + (a2 != 0) + (a3 != 0)
                        for os2 in os_list:
                            d10 = os2[0] - a0
                            d11 = os2[1] - a1
                            d12 = os2[2] - a2
                            d13 = os2[3] - a3
                            if not (d10 or d11 or d12 or d13):
                                continue
                            sz2 = (os2[0] != 0) + (os2[1] != 0) + (os2[2] != 0) + (os2[3] != 0)
                            sn3 = 0
                            sm3_0 = sm3_1 = sm3_2 = sm3_3 = sm3_4 = 0
                            v_i3 = []
                            for i3, (os3, n3, mu3, _) in enumerate(l3):
                                sz3 = (os3[0] != 0) + (os3[1] != 0) + (os3[2] != 0) + (os3[3] != 0)
                                if (
                                    (sz1 == 0 or sz2 == 0 or sz3 == 0)
                                    and (sz1 == 2 or sz2 == 2 or sz3 == 2)
                                    and (sz1 >= 3 or sz2 >= 3 or sz3 >= 3)
                                ):
                                    continue
                                d20 = os3[0] - a0
                                d21 = os3[1] - a1
                                d22 = os3[2] - a2
                                d23 = os3[3] - a3
                                m01 = d10 * d21 - d11 * d20
                                m02 = d10 * d22 - d12 * d20
                                m03 = d10 * d23 - d13 * d20
                                m12 = d11 * d22 - d12 * d21
                                m13 = d11 * d23 - d13 * d21
                                m23 = d12 * d23 - d13 * d22
                                if m01 or m02 or m03 or m12 or m13 or m23:
                                    assert (
                                        abs(m01) <= 10
                                        and abs(m02) <= 10
                                        and abs(m03) <= 10
                                        and abs(m12) <= 10
                                        and abs(m13) <= 10
                                        and abs(m23) <= 10
                                    )
                                    sn3 += n3
                                    sm3_0 += mu3[0]
                                    sm3_1 += mu3[1]
                                    sm3_2 += mu3[2]
                                    sm3_3 += mu3[3]
                                    sm3_4 += mu3[4]
                                    v_i3.append(i3)
                            if sn3:
                                tbl[os1, os2] = (sn3, sm3_0, sm3_1, sm3_2, sm3_3, sm3_4, tuple(v_i3))
                    if tbl:
                        pre3[proj, k3] = tbl
            for r1 in r1_vals:
                for r2 in range(4):
                    for r3 in range(r2, 4):
                        sym23 = 1 if r2 == r3 else 2
                        n_rot = 0
                        R2 = [[0] * 5 for _ in range(5)]
                        k1 = r1
                        for sg2, sg3 in product((0, 4), repeat=2):
                            k2, k3 = r2 + sg2, r3 + sg3
                            mult = 8 * (8 - int(k2 == k1)) * (8 - int(k3 == k1) - int(k3 == k2))
                            if not mult:
                                continue
                            bp1, bp2, bp3 = by_p_k_sh[k1], by_p_k[k2], by_p_k[k3]
                            for proj, l1 in bp1.items():
                                l2 = bp2.get(proj)
                                if not l2:
                                    continue
                                p3_tbl = pre3.get((proj, k3))
                                if not p3_tbl:
                                    continue
                                l3 = bp3[proj]
                                w2_arr = [0] * len(l2)
                                w3_arr = [0] * len(l3)
                                s23_arr = [[0] * 5 for _ in range(len(l2))]
                                for os1, n1, mu1, A1 in l1:
                                    w1_val = 0
                                    sm2_0 = sm2_1 = sm2_2 = sm2_3 = sm2_4 = 0
                                    sm3_f0 = sm3_f1 = sm3_f2 = sm3_f3 = sm3_f4 = 0
                                    for i2, (os2, n2, mu2, _) in enumerate(l2):
                                        rec3 = p3_tbl.get((os1, os2))
                                        if rec3 is None:
                                            continue
                                        sn3, m30, m31, m32, m33, m34, v_i3 = rec3
                                        n12 = n1 * n2
                                        for i3 in v_i3:
                                            w3_arr[i3] += n12
                                        w1_val += n2 * sn3
                                        w2_arr[i2] += n1 * sn3
                                        sm2_0 += sn3 * mu2[0]
                                        sm2_1 += sn3 * mu2[1]
                                        sm2_2 += sn3 * mu2[2]
                                        sm2_3 += sn3 * mu2[3]
                                        sm2_4 += sn3 * mu2[4]
                                        sm3_f0 += n2 * m30
                                        sm3_f1 += n2 * m31
                                        sm3_f2 += n2 * m32
                                        sm3_f3 += n2 * m33
                                        sm3_f4 += n2 * m34
                                        s23 = s23_arr[i2]
                                        s23[0] += n1 * m30
                                        s23[1] += n1 * m31
                                        s23[2] += n1 * m32
                                        s23[3] += n1 * m33
                                        s23[4] += n1 * m34
                                    if w1_val:
                                        n_rot += mult * n1 * w1_val
                                        mw1 = mult * w1_val
                                        comb_m = (
                                            mult * (sm2_0 + sm3_f0),
                                            mult * (sm2_1 + sm3_f1),
                                            mult * (sm2_2 + sm3_f2),
                                            mult * (sm2_3 + sm3_f3),
                                            mult * (sm2_4 + sm3_f4),
                                        )
                                        R2[0][0] += mw1 * A1[0][0] + 2 * mu1[0] * comb_m[0]
                                        for i in range(1, 5):
                                            r_i = R2[i]
                                            a1_i = A1[i]
                                            m1_i = mu1[i]
                                            cm_i = comb_m[i]
                                            for j in range(1, 5):
                                                r_i[j] += mw1 * a1_i[j] + m1_i * comb_m[j] + cm_i * mu1[j]
                                for i2, (_, _, mu2, A2) in enumerate(l2):
                                    w2v = w2_arr[i2]
                                    if w2v:
                                        mw2 = mult * w2v
                                        s23 = s23_arr[i2]
                                        R2[0][0] += mw2 * A2[0][0] + 2 * mu2[0] * mult * s23[0]
                                        for i in range(1, 5):
                                            r_i = R2[i]
                                            a2_i = A2[i]
                                            m2_i = mu2[i]
                                            ms23_i = mult * s23[i]
                                            for j in range(1, 5):
                                                r_i[j] += mw2 * a2_i[j] + m2_i * mult * s23[j] + ms23_i * mu2[j]
                                for i3, (_, _, _, A3) in enumerate(l3):
                                    w3v = w3_arr[i3]
                                    if w3v:
                                        mw3 = mult * w3v
                                        R2[0][0] += mw3 * A3[0][0]
                                        for i in range(1, 5):
                                            r_i = R2[i]
                                            a3_i = A3[i]
                                            for j in range(1, 5):
                                                r_i[j] += mw3 * a3_i[j]
                        n_rot *= 2
                        for i in range(5):
                            for j in range(5):
                                R2[i][j] *= 2
                        w_tot = r1_mult * sym23 * n_rot
                        tot_cnt += w_tot
                        if n_rot:
                            assert R2[0][0] <= 80 * n_rot
                            assert R2[1][1] + R2[2][2] + R2[3][3] + R2[4][4] <= 220 * n_rot
                            positive(R2, n_rot, 90)
                            t1, t2, t3 = mat_traces_I(R2)
                            fac_w = r1_mult * sym23
                            acc_w += w_tot
                            acc_H += fac_w * t1
                            acc_H2 += Q(fac_w * (t1 * t1 + 2 * t2), n_rot)
                            acc_H3 += Q(fac_w * (t1**3 + 6 * t1 * t2 + 8 * t3), n_rot * n_rot)
            assert tot_cnt % 6 == 0
            for n_g in grp:
                GEN3E_CNT[m, n_g] = tot_cnt // 6
            prev = GEN3E_STATS.get(n4, [0, 0, Q(0), Q(0)])
            GEN3E_STATS[n4] = [
                prev[0] + acc_w,
                prev[1] + acc_H,
                prev[2] + acc_H2,
                prev[3] + acc_H3,
            ]

        # 2) 3E_ew: E(0) + E(e) + E(w) for 1-edge + wide AND 1-edge + split-4-wide (rotated from base_sl!)
        supp_bins = {}
        for k in range(8):
            p = k if k < 4 else 32 + (k - 4)
            by_s = {}
            for sl, (n, mu0, r20) in base_sl.items():
                os = oriented(sl, p)
                sp = tuple(i for i, val in enumerate(os) if val)
                mu_r, r2_r = rot_mu_r2(mu0, r20, p)
                acc = by_s.get(sp)
                if acc is None:
                    by_s[sp] = [n, mu_r, r2_r]
                else:
                    add_bin(acc, n, mu_r, r2_r)
            for sp, v in by_s.items():
                supp_bins[sp, k] = tuple(v)

        # Counts for E(0) + E(e) + E(w) and TRI E(0) + E(e1) + E(e2):
        n0 = supp_bins[(), 0][0]
        assert all(supp_bins[(), k][0] == n0 for k in range(8))
        for e1, e2 in combinations(EDGES, 2):
            c1 = [supp_bins[e1, r][0] for r in range(4)]
            c2 = [supp_bins[e2, r][0] for r in range(4)]
            val = sum(
                16 * (16 - int(p == q)) * 62 * n0 * c1[p] * c2[q]
                for p, q in product(range(4), repeat=2)
            )
            TRI_CNT[m, e1, e2] = val
            TRI_CNT[m, e2, e1] = val
        for e in EDGES:
            c1 = [supp_bins[e, r][0] for r in range(4)]
            for wm in WIDE:
                c2 = [supp_bins[wm, r][0] for r in range(4)]
                E3EW_CNT[m, e, wm] = sum(
                    16 * (16 - int(p == q)) * 62 * n0 * c1[p] * c2[q]
                    for p, q in product(range(4), repeat=2)
                )
            for pair in ((0, 1), (0, 2), (0, 3)):
                c2sp = []
                for r in range(4):
                    cnt = 0
                    for sl, (n_sl, _, _) in base_sl.items():
                        ts = turn(sl, r)
                        if all(ts) and ts[pair[0]] + ts[pair[1]] != 0:
                            cnt += n_sl
                    c2sp.append(cnt)
                E3EW_SPLIT_CNT[m, e, pair] = sum(
                    16 * (16 - int(p == q)) * 62 * n0 * c1[p] * c2sp[q]
                    for p, q in product(range(4), repeat=2)
                )

        # Spectral & moment check for 3E_ew across ALL cyclic orbit reps of (e, wm)!
        supp_0_sh = [(supp_bins[(), k1][0],) + shift_z1(*supp_bins[(), k1]) for k1 in range(4)]
        e3ew_reps = (
            ((0, 1), (0, 1, 2)),
            ((1, 2), (0, 1, 2)),
            ((0, 2), (0, 1, 2)),
            ((0, 3), (0, 1, 2)),
            ((2, 3), (0, 1, 2)),
            ((1, 3), (0, 1, 2)),
            ((0, 1), (0, 1, 2, 3)),
            ((0, 2), (0, 1, 2, 3)),
        )
        for e_r, wm in e3ew_reps:
            acc = E3EW_STATS.get((e_r, wm), [0, 0, Q(0), Q(0)])
            sb_e = [supp_bins[e_r, k2] for k2 in range(8)]
            sb_w = [supp_bins[wm, k3] for k3 in range(8)]
            for r1 in range(4):
                n1, mu1, A1 = supp_0_sh[r1]
                for r2 in range(4):
                    for r3 in range(4):
                        n_rot = 0
                        R2 = [[0] * 5 for _ in range(5)]
                        for sg2 in (0, 4):
                            k2 = r2 + sg2
                            m2_f = 8 * (8 - int(k2 == r1))
                            n2, mu2, A2 = sb_e[k2]
                            for sg3 in (0, 4):
                                k3 = r3 + sg3
                                mult = m2_f * (8 - int(k3 == r1) - int(k3 == k2))
                                if not mult:
                                    continue
                                n3, mu3, A3 = sb_w[k3]
                                n_rot += mult * n1 * n2 * n3
                                m12 = mult * n2 * n3
                                m23 = mult * n1 * n3
                                m31 = mult * n1 * n2
                                mn3 = mult * n3
                                mn2 = mult * n2
                                mn1 = mult * n1
                                R2[0][0] += (
                                    m12 * A1[0][0]
                                    + m23 * A2[0][0]
                                    + m31 * A3[0][0]
                                    + 2 * (mn3 * mu1[0] * mu2[0] + mn2 * mu1[0] * mu3[0] + mn1 * mu2[0] * mu3[0])
                                )
                                for i in range(1, 5):
                                    ri = R2[i]
                                    a1i, a2i, a3i = A1[i], A2[i], A3[i]
                                    u1i, u2i, u3i = mu1[i], mu2[i], mu3[i]
                                    for j in range(i, 5):
                                        ri[j] += (
                                            m12 * a1i[j]
                                            + m23 * a2i[j]
                                            + m31 * a3i[j]
                                            + mn3 * (u1i * mu2[j] + u2i * mu1[j])
                                            + mn2 * (u1i * mu3[j] + u3i * mu1[j])
                                            + mn1 * (u2i * mu3[j] + u3i * mu2[j])
                                        )
                        n_rot *= 2
                        R2[0][0] *= 2
                        for i in range(1, 5):
                            R2[i][i] *= 2
                            for j in range(i + 1, 5):
                                v = R2[i][j] * 2
                                R2[i][j] = v
                                R2[j][i] = v
                        assert R2[0][0] <= 80 * n_rot
                        assert R2[1][1] + R2[2][2] + R2[3][3] + R2[4][4] <= 220 * n_rot
                        positive(R2, n_rot, 93)
                        t1, t2, t3 = mat_traces_I(R2)
                        acc[0] += n_rot
                        acc[1] += t1
                        acc[2] += Q(t1 * t1 + 2 * t2, n_rot)
                        acc[3] += Q(t1**3 + 6 * t1 * t2 + 8 * t3, n_rot * n_rot)
            E3EW_STATS[e_r, wm] = acc

        # Also verify 3E_ew spectral & moment bounds on split-4-wide (rotated from base_sl)!
        sp_e_bins = {}
        for pair in ((0, 1), (0, 2)):
            for k in range(8):
                p = k if k < 4 else 32 + (k - 4)
                acc_sp = [0, [0] * 5, [[0] * 5 for _ in range(5)]]
                for sl, (n, mu0, r20) in base_sl.items():
                    os = oriented(sl, p)
                    if all(os) and os[pair[0]] + os[pair[1]] != 0:
                        mu_r, r2_r = rot_mu_r2(mu0, r20, p)
                        add_bin(acc_sp, n, mu_r, r2_r)
                sp_e_bins[pair, k] = tuple(acc_sp)
        for e_r in ((0, 1), (0, 2)):
            sb_e = [supp_bins[e_r, k2] for k2 in range(8)]
            for pair in ((0, 1), (0, 2)):
                acc = E3EW_STATS.get(("SP", e_r, pair), [0, 0, Q(0), Q(0)])
                sb_sp = [sp_e_bins[pair, k3] for k3 in range(8)]
                for r1 in range(4):
                    n1, mu1, A1 = supp_0_sh[r1]
                    for r2 in range(4):
                        for r3 in range(4):
                            n_rot = 0
                            R2 = [[0] * 5 for _ in range(5)]
                            for sg2 in (0, 4):
                                k2 = r2 + sg2
                                m2_f = 8 * (8 - int(k2 == r1))
                                n2, mu2, A2 = sb_e[k2]
                                for sg3 in (0, 4):
                                    k3 = r3 + sg3
                                    mult = m2_f * (8 - int(k3 == r1) - int(k3 == k2))
                                    if not mult:
                                        continue
                                    n3, mu3, A3 = sb_sp[k3]
                                    n_rot += mult * n1 * n2 * n3
                                    m12 = mult * n2 * n3
                                    m23 = mult * n1 * n3
                                    m31 = mult * n1 * n2
                                    mn3 = mult * n3
                                    mn2 = mult * n2
                                    mn1 = mult * n1
                                    R2[0][0] += (
                                        m12 * A1[0][0]
                                        + m23 * A2[0][0]
                                        + m31 * A3[0][0]
                                        + 2 * (mn3 * mu1[0] * mu2[0] + mn2 * mu1[0] * mu3[0] + mn1 * mu2[0] * mu3[0])
                                    )
                                    for i in range(1, 5):
                                        ri = R2[i]
                                        a1i, a2i, a3i = A1[i], A2[i], A3[i]
                                        u1i, u2i, u3i = mu1[i], mu2[i], mu3[i]
                                        for j in range(i, 5):
                                            ri[j] += (
                                                m12 * a1i[j]
                                                + m23 * a2i[j]
                                                + m31 * a3i[j]
                                                + mn3 * (u1i * mu2[j] + u2i * mu1[j])
                                                + mn2 * (u1i * mu3[j] + u3i * mu1[j])
                                                + mn1 * (u2i * mu3[j] + u3i * mu2[j])
                                            )
                            n_rot *= 2
                            R2[0][0] *= 2
                            for i in range(1, 5):
                                R2[i][i] *= 2
                                for j in range(i + 1, 5):
                                    v = R2[i][j] * 2
                                    R2[i][j] = v
                                    R2[j][i] = v
                            assert R2[0][0] <= 80 * n_rot
                            assert R2[1][1] + R2[2][2] + R2[3][3] + R2[4][4] <= 220 * n_rot
                            positive(R2, n_rot, 93)
                            t1, t2, t3 = mat_traces_I(R2)
                            acc[0] += n_rot
                            acc[1] += t1
                            acc[2] += Q(t1 * t1 + 2 * t2, n_rot)
                            acc[3] += Q(t1**3 + 6 * t1 * t2 + 8 * t3, n_rot * n_rot)
                E3EW_STATS["SP", e_r, pair] = acc

    for k in ((1, 1, 1, -3), (1, 1, -1, -1), (1, -1, 1, -1)):
        ac = GEN3E_STATS[k]
        GEN3E_STATS[k] = (
            Q(ac[1], ac[0] * DEN_W),
            ac[2] / (ac[0] * DEN_W**2),
            ac[3] / (ac[0] * DEN_W**3),
        )
    for k in list(E3EW_STATS):
        ac = E3EW_STATS[k]
        E3EW_STATS[k] = (
            Q(ac[1], ac[0] * DEN_W),
            ac[2] / (ac[0] * DEN_W**2),
            ac[3] / (ac[0] * DEN_W**3),
        )


def stats_ls_I(ls, shift):
    cnts = Counter((z + shift,) + u for _, z, u in ls)
    n = sum(cnts.values())
    mu = [0] * 5
    r2 = [[0] * 5 for _ in range(5)]
    e1 = e2 = e3 = e4 = 0
    eu = [0] * 5
    for x, c in cnts.items():
        a = 763 * x[0] * x[0] + 28 * (
            x[1] * x[1] + x[2] * x[2] + x[3] * x[3] + x[4] * x[4]
        )
        ca = c * a
        ca2 = ca * a
        e1 += ca
        e2 += ca2
        e3 += ca2 * a
        e4 += ca2 * a * a
        for i in range(5):
            mu[i] += c * x[i]
            eu[i] += ca * x[i]
            for j in range(5):
                r2[i][j] += c * x[i] * x[j]
    return (n, mu, r2, e1, e2, e3, e4, eu)


def rot_st_I(st, p):
    n, mu, r2, e1, e2, e3, e4, eu = st
    sgn = (1, 1, 1, 1, 1) if p < 32 else (1, -1, -1, -1, -1)
    ix = (0, 1 + (-p) % 4, 1 + (1 - p) % 4, 1 + (2 - p) % 4, 1 + (3 - p) % 4)
    mu2 = [sgn[i] * mu[ix[i]] for i in range(5)]
    eu2 = [sgn[i] * eu[ix[i]] for i in range(5)]
    r2_2 = [[sgn[i] * sgn[j] * r2[ix[i]][ix[j]] for j in range(5)] for i in range(5)]
    return n, mu2, r2_2, e1, e2, e3, e4, eu2


def add_indep_I(sA, sB, need_eu=True, need_e34=True):
    nA, muA, r2A, e1A, e2A, e3A, e4A, euA = sA
    nB, muB, r2B, e1B, e2B, e3B, e4B, euB = sB
    n = nA * nB
    mu = [nB * muA[i] + nA * muB[i] for i in range(5)]
    r2 = [
        [nB * r2A[i][j] + nA * r2B[i][j] + muA[i] * muB[j] + muB[i] * muA[j] for j in range(5)]
        for i in range(5)
    ]
    e1 = nB * e1A + nA * e1B + 2 * sum(IW[i] * muA[i] * muB[i] for i in range(5))
    cross2 = sum(IW[i] * IW[j] * r2A[i][j] * r2B[i][j] for i in range(5) for j in range(5))
    crossA = sum(IW[i] * euA[i] * muB[i] for i in range(5))
    crossB = sum(IW[i] * muA[i] * euB[i] for i in range(5))
    e2 = nB * e2A + nA * e2B + 2 * e1A * e1B + 4 * cross2 + 4 * crossA + 4 * crossB
    if need_e34:
        e3 = 8 * (nB * e3A + 3 * e2A * e1B + 3 * e1A * e2B + nA * e3B)
        e4 = 16 * (nB * e4A + 4 * e3A * e1B + 6 * e2A * e2B + 4 * e1A * e3B + nA * e4B)
    else:
        e3 = e4 = 0
    if need_eu:
        eu = [
            nB * euA[k]
            + nA * euB[k]
            + e1A * muB[k]
            + e1B * muA[k]
            + 2 * sum(IW[j] * (r2A[j][k] * muB[j] + r2B[j][k] * muA[j]) for j in range(5))
            for k in range(5)
        ]
    else:
        eu = None
    return n, mu, r2, e1, e2, e3, e4, eu


def exact_ek_m_I(sts, deg):
    m = len(sts)
    p = [0] * (deg + 1)
    p[0] = 1
    for st in sts:
        es = (st[0], st[3], st[4], st[5], st[6])
        nxt = [0] * (deg + 1)
        for d in range(deg + 1):
            nxt[d] = sum(comb(d, j) * p[d - j] * es[j] for j in range(d + 1))
        p = nxt
    return (m**deg) * p[deg]


def agg_st_I(st_list):
    tot_w = 0
    sH1 = 0
    by_n_h2 = defaultdict(int)
    by_n_h3 = defaultdict(int)
    sm4 = sm6 = sm8 = 0
    for mult, st in st_list:
        n, _, r2, _, e2, e3, e4, _ = st
        tot_w += mult * n
        t1, t2, t3 = mat_traces_I(r2)
        sH1 += mult * t1
        by_n_h2[n] += mult * (t1 * t1 + 2 * t2)
        by_n_h3[n] += mult * (t1**3 + 6 * t1 * t2 + 8 * t3)
        sm4 += mult * e2
        sm6 += mult * e3
        sm8 += mult * e4
    sH2 = sum((Q(v, n) for n, v in by_n_h2.items()), Q(0))
    sH3 = sum((Q(v, n * n) for n, v in by_n_h3.items()), Q(0))
    return (
        Q(sH1, tot_w * DEN_W),
        sH2 / (tot_w * DEN_W**2),
        sH3 / (tot_w * DEN_W**3),
        Q(3 * sm4, tot_w * DEN_W**2),
        Q(15 * sm6, tot_w * DEN_W**3),
        Q(105 * sm8, tot_w * DEN_W**4),
    )


def check_moments(cats):
    V, E, F, _P, _H, _slopes = cats
    assert sum(moments(ls, "E") for ls in E.values()) * 15 == 302 * 103680
    for (m, e), ls in F.items():
        moments(ls, "W" if e in WIDE else "F")
    assert sum(dot(u, u) for ls in E.values() for _, _, u in ls) <= 64 * 103680
    for ls in DOUBLE.values():
        moments(ls, "P")
    data = Counter()
    orders = [tuple(i // 4 for i in p[::4]) for p in labels()]
    for v in ordinary():
        u = tuple(t // 2 - 4 for t in raw(v))
        for o0, o1, o2, o3, o4, o5, o6 in orders:
            data[u[o0], u[o1], u[o2], u[o3], u[o4], u[o5], u[o6]] += 1
    assert sum(data.values()) == 80640
    for u, c in data.items():
        assert sum(u) == 0 and dot(u, u) <= 96 and data[tuple(-a for a in u)] == c
        for i in range(6):
            assert data[u[:i] + (u[i + 1], u[i]) + u[i + 2 :]] == c
    projected = Counter()
    for u, c in data.items():
        projected[sum(u[:3]), colors(u)] += c
    assert projected == Counter((z, a) for mask, z, a in V)
    assert [
        sum(c for u, c in data.items() if abs(u[0] - u[1]) == 2 * i) // 960
        for i in range(5)
    ] == [18, 14, 11, 16, 25]
    for y in [(1, -1, 0, 0, 0, 0, 0), (1, 1, 1, 0, 0, 0, 0)]:
        centered = [a - Q(sum(y), 7) for a in y]
        v = dot(centered, centered)
        assert sum(c * dot(u, y) ** 2 for u, c in data.items()) == 80640 * Q(43, 3) * v
        assert sum(c * dot(u, y) ** 4 for u, c in data.items()) == 80640 * (
            Q(22108, 35) * v**2 - Q(7684, 15) * sum(t**4 for t in centered)
        )
    assert Q(22108, 35) - Q(7684, 105) <= Q(11, 4) * Q(43, 3) ** 2
    return moments_of_forms(V, E, F)


def moments_of_forms(V, E, F):
    # Exact vcost with exact q4 = tr^4 + 12 tr^2 t2 + 12 t2^2 + 32 tr t3 + 48 t4!
    def entries(ls, shift):
        for (z, w), n in Counter((z + shift, u) for _, z, u in ls).items():
            yield (z,) + w, Q(n, len(ls))

    def ip(a, b):
        return T2 * a[0] * b[0] + X2 * dot(a[1:], b[1:])

    v = list(entries(V, 0))
    mat = [
        [sum(n * x[i] * x[j] for x, n in v) * WT[j] for j in range(5)] for i in range(5)
    ]
    tr, t2, t3, t4 = (tr_mat(mat, d) for d in (1, 2, 3, 4))
    q2 = tr**2 + 2 * t2
    q3 = tr**3 + 6 * tr * t2 + 8 * t3
    q4 = tr**4 + 12 * tr**2 * t2 + 12 * t2**2 + 32 * tr * t3 + 48 * t4
    m4 = m6 = qm4 = qm6 = Q(0)
    for x, n in v:
        a = ip(x, x)
        b = sum(x[i] * WT[i] * mat[i][j] * x[j] for i, j in product(range(5), repeat=2))
        m4 += 3 * n * a**2
        m6 += 15 * n * a**3
        qm4 += n * (3 * a * a * tr + 12 * a * b)
        qm6 += n * (15 * a**3 * tr + 90 * a**2 * b)
    cap = Q(54, 100)
    assert (1 + cap / 2) * Q(11, 96) <= Q(1, 4)
    assert Q(1, 64) ** 2 < 4 * Q(1, 96) * Q(1, 64)
    vcost = (
        q2 / 8
        - m4 / 24
        + q3 / 24
        - qm4 / 48
        + (m6 + qm6 / 2) / 720
        + q4 / (64 * (1 - cap / 2))
    )

    # Exact integer stats for all option families needed in center()!
    st_E = {m: stats_ls_I(E[m], 1) for m in MUS}
    st_F = {(m, e): stats_ls_I(F[m, e], 0) for m in MUS for e in TYPES}
    st_P = {(m, e): stats_ls_I(DOUBLE[m, e], 1) for m in MUS for e in EDGES}
    st_J43 = {m: stats_ls_I(AUX_43[m], 0) for m in MUS}
    st_Jodd = {m: stats_ls_I(AUX_ODD[m], 0) for m in MUS}
    st_PJ43 = {m: stats_ls_I(PJ_43[m], 1) for m in (-12, 12)}
    st_PJodd = {m: stats_ls_I(PJ_ODD[m], 1) for m in (-12, 12)}
    st_F2 = {(m, n4): stats_ls_I(F2[m, n4], 0) for m in MUS for n4 in ((1, 1, 1, -3), (1, 1, -1, -1), (1, -1, 1, -1))}
    st_SP = {(m, j): stats_ls_I(SPECIAL[m, j], 0) for m in MUS for j in (1, 2, 3)}

    # Exact pooled E (for a = 0: mix multipliers before taking log, same as ref_637!)
    e_all_ls = [x for ls in E.values() for x in ls]
    st_E_all = stats_ls_I(e_all_ls, 1)
    # Verify pooled E spectral bound <= 25 (individual E[m] <= 27, pooled E <= 25)!
    positive(st_E_all[2], st_E_all[0], 25)
    m_00 = agg_st_I([(1, st_E_all)])

    # Exact slot-pair averaged stats (p0 in 0..3 by global sign symmetry, p1 in 0..7, distinct slots)!
    def sep_1_stats(target_e):
        out = []
        for m in MUS:
            for p0 in range(4):
                sE = rot_st_I(st_E[m], p0)
                for p1 in range(8):
                    pp1 = p1 if p1 < 4 else 32 + (p1 - 4)
                    ef = mark_at(target_e, pp1)
                    sF = rot_st_I(st_F[m, ef], pp1)
                    mult = 8 * (8 - int(p0 == p1))
                    out.append((mult, add_indep_I(sE, sF)))
        return agg_st_I(out)

    m_10_adj = sep_1_stats((0, 1))
    m_10_dia = sep_1_stats((0, 2))
    # Verify exact cyclic orbit equivalence across all 6 edges and all 4 3-wides!
    for e in ((1, 2), (2, 3), (0, 3)):
        assert sep_1_stats(e) == m_10_adj
    assert sep_1_stats((1, 3)) == m_10_dia
    m_13_sep = sep_1_stats((0, 1, 2))
    for wm in WIDE[:4]:
        if wm != (0, 1, 2):
            assert sep_1_stats(wm) == m_13_sep
    m_14_sep = sep_1_stats((0, 1, 2, 3))
    m_1sp_sep = [
        agg_st_I(
            [
                (
                    8 * (8 - int(p0 == p1)),
                    add_indep_I(
                        rot_st_I(st_E[m], p0),
                        rot_st_I(
                            st_SP[m, (mark_at(pair, p1) if 0 in mark_at(pair, p1) else tuple(t for t in range(4) if t not in mark_at(pair, p1)))[1]],
                            p1 if p1 < 4 else 32 + p1 - 4,
                        ),
                    ),
                )
                for m in MUS
                for p0 in range(4)
                for p1 in range(8)
            ]
        )
        for pair in ((0, 1), (0, 2))
    ]

    def p1_stats(target_e):
        return agg_st_I(
            [
                (1, rot_st_I(st_P[m, mark_at(target_e, p)], p))
                for m in MUS
                for p in range(4)
            ]
        )

    m_1P_adj = p1_stats((0, 1))
    m_1P_dia = p1_stats((0, 2))

    def j1_sep_stats(st_j_map):
        return agg_st_I(
            [
                (
                    8 * (8 - int(p0 == p1)),
                    add_indep_I(rot_st_I(st_E[m], p0), rot_st_I(st_j_map[m], p1 if p1 < 4 else 32 + p1 - 4)),
                )
                for m in MUS
                for p0 in range(4)
                for p1 in range(8)
            ]
        )

    m_1J43_sep = j1_sep_stats(st_J43)
    m_1Jodd_sep = j1_sep_stats(st_Jodd)
    m_1PJ43 = agg_st_I([(1, st_PJ43[m]) for m in (-12, 12)])
    m_1PJodd = agg_st_I([(1, st_PJodd[m]) for m in (-12, 12)])

    # 3-slot separate stats (p0 in 0..3 by global sign symmetry, p1, p2 in 0..7, distinct slots)!
    def sep_2_stats(e1, e2, st_j_map=None):
        out = []
        for m in MUS:
            sE_r = [rot_st_I(st_E[m], p0) for p0 in range(4)]
            s1_r = [rot_st_I(st_F[m, mark_at(e1, p if p < 4 else 32 + p - 4)], p if p < 4 else 32 + p - 4) for p in range(8)]
            s2_r = [
                rot_st_I(st_j_map[m], p if p < 4 else 32 + p - 4)
                if st_j_map is not None
                else rot_st_I(st_F[m, mark_at(e2, p if p < 4 else 32 + p - 4)], p if p < 4 else 32 + p - 4)
                for p in range(8)
            ]
            ek_cache = {}
            for p1 in range(8):
                s1 = s1_r[p1]
                r1m = p1 & 3
                for p2 in range(8):
                    s2 = s2_r[p2]
                    s12 = add_indep_I(s1, s2, need_eu=True, need_e34=False)
                    ek_key = (r1m, p2 & 3)
                    ek = ek_cache.get(ek_key)
                    if ek is None:
                        ek = (
                            exact_ek_m_I([st_E[m], s1, s2], 3),
                            exact_ek_m_I([st_E[m], s1, s2], 4),
                        )
                        ek_cache[ek_key] = ek
                    e3t, e4t = ek
                    for p0 in range(4):
                        mult = 8 * (8 - int(p1 == p0)) * (8 - int(p2 == p0) - int(p2 == p1))
                        if not mult:
                            continue
                        sc = add_indep_I(sE_r[p0], s12, need_eu=False, need_e34=False)
                        out.append((mult, sc[:5] + (e3t, e4t, None)))
        return agg_st_I(out)

    # All cyclic orbit reps for 2-edge, 1-edge+wide, 1-edge+AUX, wide+AUX!
    m_20_reps = [
        sep_2_stats((0, 1), (0, 2)),
        sep_2_stats((0, 1), (1, 3)),
        sep_2_stats((0, 1), (1, 2)),
        sep_2_stats((0, 1), (2, 3)),
        sep_2_stats((0, 2), (1, 3)),
    ]
    m_23_reps = [
        sep_2_stats(e_r, (0, 1, 2))
        for e_r in EDGES
    ]
    def sp_idx_at(pair, p):
        pr = mark_at(pair, p)
        if 0 not in pr:
            pr = tuple(t for t in range(4) if t not in pr)
        return pr[1]

    def sep_2_sp_stats(e1, pair, st_j_map=None):
        out = []
        for m in MUS:
            sE_r = [rot_st_I(st_E[m], p0) for p0 in range(4)]
            s1_r = [
                rot_st_I(st_j_map[m], p if p < 4 else 32 + p - 4)
                if st_j_map is not None
                else rot_st_I(st_F[m, mark_at(e1, p if p < 4 else 32 + p - 4)], p if p < 4 else 32 + p - 4)
                for p in range(8)
            ]
            s2_r = [
                rot_st_I(st_SP[m, sp_idx_at(pair, p)], p if p < 4 else 32 + p - 4)
                for p in range(8)
            ]
            ek_cache = {}
            for p1 in range(8):
                s1 = s1_r[p1]
                r1m = p1 & 3
                for p2 in range(8):
                    s2 = s2_r[p2]
                    s12 = add_indep_I(s1, s2, need_eu=True, need_e34=False)
                    ek_key = (r1m, p2 & 3)
                    ek = ek_cache.get(ek_key)
                    if ek is None:
                        ek = (
                            exact_ek_m_I([st_E[m], s1, s2], 3),
                            exact_ek_m_I([st_E[m], s1, s2], 4),
                        )
                        ek_cache[ek_key] = ek
                    e3t, e4t = ek
                    for p0 in range(4):
                        mult = 8 * (8 - int(p1 == p0)) * (8 - int(p2 == p0) - int(p2 == p1))
                        if not mult:
                            continue
                        sc = add_indep_I(sE_r[p0], s12, need_eu=False, need_e34=False)
                        out.append((mult, sc[:5] + (e3t, e4t, None)))
        return agg_st_I(out)

    m_24_reps = [
        sep_2_stats((0, 1), (0, 1, 2, 3)),
        sep_2_stats((0, 2), (0, 1, 2, 3)),
        sep_2_sp_stats((0, 1), (0, 1)),
        sep_2_sp_stats((0, 1), (0, 2)),
        sep_2_sp_stats((0, 2), (0, 1)),
        sep_2_sp_stats((0, 2), (0, 2)),
    ]
    m_1eJ43_reps = [sep_2_stats((0, 1), None, st_J43), sep_2_stats((0, 2), None, st_J43)]
    m_1eJodd_reps = [sep_2_stats((0, 1), None, st_Jodd), sep_2_stats((0, 2), None, st_Jodd)]
    m_3J43_sep = sep_2_stats((0, 1, 2), None, st_J43)
    m_3Jodd_sep = sep_2_stats((0, 1, 2), None, st_Jodd)
    m_4J43_reps = [
        sep_2_stats((0, 1, 2, 3), None, st_J43),
        sep_2_sp_stats(None, (0, 1), st_J43),
        sep_2_sp_stats(None, (0, 2), st_J43),
    ]
    m_4Jodd_reps = [
        sep_2_stats((0, 1, 2, 3), None, st_Jodd),
        sep_2_sp_stats(None, (0, 1), st_Jodd),
        sep_2_sp_stats(None, (0, 2), st_Jodd),
    ]

    # E + F2 (n_rem = 2!) across all 3 normal orbits:
    def ef2_stats(n4):
        out = []
        for m in MUS:
            s2 = st_F2[m, n4]
            for p0 in range(4):
                sE = rot_st_I(st_E[m], p0)
                for p1 in range(8):
                    pp1 = p1 if p1 < 4 else 32 + (p1 - 4)
                    mult = 8 * (8 - int(p0 == p1))
                    out.append((mult, add_indep_I(sE, rot_st_I(s2, pp1))))
        return agg_st_I(out)

    m_ef2_reps = [ef2_stats(n4) for n4 in ((1, 1, 1, -3), (1, 1, -1, -1), (1, -1, 1, -1))]

    # P + F (n_rem = 2!) across all orbit reps:
    def pf_stats(e_p, e_f):
        out = []
        for m in MUS:
            for p1 in range(4):
                sP = rot_st_I(st_P[m, mark_at(e_p, p1)], p1)
                for p2 in range(8):
                    pp2 = p2 if p2 < 4 else 32 + (p2 - 4)
                    sF = rot_st_I(st_F[m, mark_at(e_f, pp2)], pp2)
                    mult = 8 * (8 - int(p1 == p2))
                    out.append((mult, add_indep_I(sP, sF)))
        return agg_st_I(out)

    m_PF_20_reps = [
        pf_stats((0, 1), (0, 2)),
        pf_stats((0, 2), (0, 1)),
        pf_stats((0, 1), (1, 3)),
        pf_stats((1, 3), (0, 1)),
        pf_stats((0, 1), (1, 2)),
        pf_stats((0, 1), (2, 3)),
        pf_stats((0, 2), (1, 3)),
    ]
    m_PF_23_reps = [
        pf_stats(e_r, (0, 1, 2))
        for e_r in EDGES
    ]
    m_PF_24_reps = [
        pf_stats((0, 1), (0, 1, 2, 3)),
        pf_stats((0, 2), (0, 1, 2, 3)),
    ]

    return {
        "vcost": vcost,
        "00": m_00,
        "10_adj": m_10_adj,
        "10_dia": m_10_dia,
        "10_P_adj": m_1P_adj,
        "10_P_dia": m_1P_dia,
        "13_sep": m_13_sep,
        "14_sep": m_14_sep,
        "1sp_sep": m_1sp_sep,
        "1J43_sep": m_1J43_sep,
        "1Jodd_sep": m_1Jodd_sep,
        "1PJ43": m_1PJ43,
        "1PJodd": m_1PJodd,
        "20_reps": m_20_reps,
        "23_reps": m_23_reps,
        "24_reps": m_24_reps,
        "1eJ43_reps": m_1eJ43_reps,
        "1eJodd_reps": m_1eJodd_reps,
        "3J43_sep": m_3J43_sep,
        "3Jodd_sep": m_3Jodd_sep,
        "4J43_reps": m_4J43_reps,
        "4Jodd_reps": m_4Jodd_reps,
        "ef2_reps": m_ef2_reps,
        "PF_20_reps": m_PF_20_reps,
        "PF_23_reps": m_PF_23_reps,
        "PF_24_reps": m_PF_24_reps,
    }


def check_pi():
    def partial(d, n):
        return sum(Fraction((-1) ** j, (2 * j + 1) * d ** (2 * j + 1)) for j in range(n))

    assert Fraction(3141592653589, 10**12) < 16 * partial(5, 12) - 4 * partial(239, 5)
    assert 16 * partial(5, 13) - 4 * partial(239, 6) < Fraction(3141592653590, 10**12)


PI = Q(3141592653589, 10**12)
UP = PI + Q(1, 10**12)
SCALE = 10**48


def sqrt_lo(x):
    return Q(isqrt(x.numerator * SCALE**2 // x.denominator), SCALE)


def sqrt_hi(x):
    return sqrt_lo(x) + Q(1, SCALE)


def exp_hi(x):
    assert 0 <= x <= 100
    a = SCALE
    for i in range(160, 0, -1):
        a = SCALE + a * x.numerator // (i * x.denominator)
    return Q(SCALE * SCALE // a + 1, SCALE)


def exp_lo(x):
    assert 0 <= x <= 10
    x = Q(x)
    return Q(sum((-x) ** i / factorial(i) for i in range(40)) * SCALE // 1, SCALE)


def exp_pos_lo(x):
    assert 0 <= x <= 10
    x = Q(x)
    return sum((x**i / factorial(i) for i in range(18)), Q(0))


def pow_hi(x, e):
    """Exact rational upper bound on x**e (x > 0, e >= 0) via 128-bit ceiling mantissa."""
    assert x > 0 and e >= 0
    if e == 0:
        return Q(1)
    BITS = 128
    num, den = x.numerator, x.denominator
    sh = num.bit_length() - den.bit_length() - BITS
    if sh >= 0:
        m = (num + (den << sh) - 1) // (den << sh)
    else:
        m = ((num << (-sh)) + den - 1) // den
    rm, rs = 1, 0
    while e:
        if e & 1:
            rm *= m
            rs += sh
            bl = rm.bit_length() - BITS
            if bl > 0:
                rm = (rm + (1 << bl) - 1) >> bl
                rs += bl
        e >>= 1
        if e:
            m *= m
            sh *= 2
            bl = m.bit_length() - BITS
            if bl > 0:
                m = (m + (1 << bl) - 1) >> bl
                sh += bl
    return Q(rm << rs, 1) if rs >= 0 else Q(rm, 1 << (-rs))


def global_decay():
    for j in range(255, 1571):
        s = squares = 18 * 10**12
        for h, n in enumerate((14, 11, 16, 25), 1):
            x = Q((2 * j + 1) * h, 2000)
            a = sum((-1) ** l * x ** (2 * l) / factorial(2 * l) for l in range(16))
            v = abs(a) + x**32 / factorial(32) + Q(h, 2000)
            s += n * (1 + 10**12 * v // 1)
            squares += n * (1 + 10**12 * v**2 // 1)
        assert 100 * s <= 79 * 84 * 10**12, j
        assert 100 * squares <= 71 * 84 * 10**12
    assert Q(79, 100) < exp_lo(Q(23, 100))
    assert Q(11, 96) <= Q(1, 8) - Q(46, 4800)
    assert Q(12, 7) * Q(43, 3) * Q(255, 1000) ** 2 < Q(161, 100)
    for q in [Q(46, 100), Q(161, 100)]:
        assert 1 - q / 2 + 11 * q * q / 96 < exp_lo(Q(23, 100))


D2 = Q(51, 10000)
G = sqrt_lo(1 / (UP * C))


def mass(n, coef, pi):
    assert n % 2
    return 1 / ((4 * pi * coef) ** ((n - 1) // 2) * n ** ((n - 3) // 2))


def lower_mass():
    return mass(N, C / 4, UP) / sqrt_hi(Q(N))


def upper_mass(n):
    return mass(n, 174, PI) / sqrt_lo(Q(n))


def c(a):
    return C - Q(43, 3) * (1 + a)


def eps(a):
    return (
        Q(2, 5) * exp_hi(Q(23, 100) * (Q(64 * 6, 7) - 1 - a)) / PI
        + exp_hi(Q(23, 100) * (63 - a))
    ) / G


def tails():
    assert Q(43, 3) * Q(6, 7) * Q(1, 25) > Q(46, 100)
    floor = Q(104, 1000000)
    assert c(3) > 728 and eps(3) < floor
    cap = 3 * D2 / 2
    assert Q(214, 1000) > (16 * Q(44, 100) + 45 * Q(2, 15)) / 61
    for a, b in [(Q(2, 15), Q(11, 10)), (Q(44, 100), Q(17, 10))]:
        assert b * b / (2 * a) + Q(27, 2) < Q(181, 10)
    assert Q(28, 100) <= Q(53, 100) ** 2
    assert Q(53, 100) <= 2 * sqrt_lo(Q(214, 1000) * Q(11, 2))
    p_sep = Q(309, 1000)
    for j in range(77):
        lo = Q(j, 10000)
        hi = Q(j + 1, 10000)
        y = hi + Q(1, 1456)
        parity = Q(214, 1000) + Q(181, 10) * y
        assert parity * exp_hi(32 * lo) + floor / exp_lo(696 * hi) < p_sep
    assert Q(181, 10) < 728 * Q(214, 1000)
    assert exp_lo(696 * Q(77, 10000)) > 0
    assert exp_hi(32 * cap) + floor / exp_lo(696 * cap) < 1
    pref = (
        (1 + floor) ** B
        * sqrt_hi(C / c(0)) ** (B - 37)
        * sqrt_hi(C / c(3)) ** 37
    )
    # Non-separate fractions: <= 7.0% on a<=2 non-wide, <= 7.4% on a=3 non-wide (<= 36), <= 31.5% on wide (<= K_MAX)!
    p_base = Q(358, 1000)
    p_3e = Q(361, 1000)
    p_wide = Q(527, 1000)
    assert Q(930, 1000) * p_sep + Q(70, 1000) * (1 + floor) < p_base
    assert Q(926, 1000) * p_sep + Q(74, 1000) * (1 + floor) < p_3e
    assert Q(685, 1000) * p_sep + Q(315, 1000) * (1 + floor) < p_wide
    par = Q(0)
    for i in range(1, 55):
        h = 3 if i == 1 else 4
        m_lines = (i * (N - i) + h - 1) // h
        w_cnt = min(K_MAX, m_lines)
        t_cnt = min(R // 3, m_lines - w_cnt)
        par += comb(N, i) * p_wide**w_cnt * p_3e**t_cnt * p_base ** (m_lines - w_cnt - t_cnt)

    def bad(n):
        return comb(n, 2) * exp_hi(Q(174, 2) * D2 * (n - 2))

    t = Q(N - 6, 2)
    star = (sqrt_hi(1 / (4 * PI * 174 * t)) + exp_hi(174 * t * D2)) ** (N - 7)
    far = bad(N) * (
        upper_mass(N - 2) + bad(N - 2) * (upper_mass(N - 4) + bad(N - 4) * star)
    )
    result = pref * (par * upper_mass(N) + (1 + par) * far) / lower_mass()
    assert 0 < result < Q(3, 1000)
    return Q(1 + result * SCALE // 1, SCALE)


def mills(b, d):
    return exp_hi(b * d * d) / (PI * b * d * G)


def positivity():
    d = Q(3, 100)
    y = D2 + d * d
    assert 1 - 130 * y / 2 > Q(1, 2)
    assert 130 * (D2 + Q(9, 100) ** 2) / 2 < 1
    assert Q(86, 3) * y / 2 < Q(11, 100)
    mid = d * exp_lo(C * y * Q(100, 89) - 728 * D2) / (UP * sqrt_hi(1 / (PI * C)))
    assert mid > mills(Q(728), Q(9, 100)) + eps(3) / exp_lo(728 * D2)


def moment(k):
    return sum(
        comb(k, i)
        * prod(range(1, 2 * i, 2))
        * T2**i
        * prod(range(3, 2 * (k - i) + 3, 2))
        * X2 ** (k - i)
        for i in range(k + 1)
    )


def center(data):
    positivity()
    vcost = data["vcost"]
    assert vcost > 0
    radius = Q(15, 10000)
    miss = B * 32 * exp_hi(Q(45, 100) * radius / X2)
    assert miss < Q(3, 10**8)
    x_ret = 1 - sqrt_hi(3 * miss)
    assert x_ret > Q(9997, 10000)

    def core_check(h_max, d_val, a_val, start_val=None):
        y = radius + d_val * d_val
        assert Q(86, 3) * y < Q(54, 100)
        assert h_max * y < 2
        d0 = Q(28, 1000)
        y0 = radius + d0 * d0
        assert Q(43, 3) * y0 < Q(33, 1000)
        f = Q(1000, 967)
        small = (
            2
            * d0
            * (1 - f * C * d0 * d0 / 3)
            * exp_lo(f * C * radius)
            * (1 - h_max * y0 / 2)
        )
        assert small > UP * sqrt_hi(1 / (PI * C)) / 6
        if start_val is not None:
            end = Q(255, 1000)
            assert h_max * (radius + start_val**2) < 2
            assert Q(86, 3) * (radius + end**2) < 2
            qmin = V0 * start_val**2 - Q(344, 21) * start_val * sqrt_hi(3 * radius / 4)
            assert qmin > Q(3, 10)
            c_env = max(
                1 - qmin / 2 + Q(11, 96) * qmin * qmin,
                1 - Q(2) / 2 + Q(11, 96) * 4,
            )
            rel = (
                6
                * (
                    c_env ** (63 - a_val) * 2 * (end - start_val) / PI
                    + Q(71, 100) ** (63 - a_val)
                )
                / G
            )
        else:
            rel = 6 * (eps(a_val) + mills(c(a_val), d_val))
        assert rel < Q(1, 100)
        lost = mills(C, d_val)
        keep = (1 - miss) * (1 - lost)
        tmin = T2 * (1 - 2 * d_val * exp_hi(C * d_val * d_val) / (PI * G * (1 - lost)))
        return y, rel, lost, keep, tmin

    def cost_exact(stats6, n_rem, a_val, h_max, d_val, start_val=None):
        y, rel, lost, keep, tmin = core_check(h_max, d_val, a_val, start_val)
        H1, H2, H3, m4, m6, m8 = stats6
        m4_eff = max(Q(0), m4 - sqrt_hi(m8 * (miss + lost)))
        cost = (
            (K - n_rem) * vcost
            + H1 / 2
            + H2 / 8
            + H3 / (24 * (1 - h_max * y / 2))
            + m6 / 720
        ) / keep - m4_eff / 24
        cost -= n_rem * (V0 * tmin + x_ret * Q(516, 7) * X2) / 2
        cost += rel / (1 - rel) + lost / (1 - lost)
        return cost

    def cost_no_m4(stats3, n_rem, a_val, h_max, d_val, start_val=None):
        y, rel, lost, keep, tmin = core_check(h_max, d_val, a_val, start_val)
        H1, H2, H3 = stats3
        cost = (
            (K - n_rem) * vcost
            + H1 / 2
            + H2 / 8
            + H3 / (24 * (1 - h_max * y / 2))
        ) / keep
        cost -= n_rem * (V0 * tmin + x_ret * Q(516, 7) * X2) / 2
        cost += rel / (1 - rel) + lost / (1 - lost)
        return cost

    def cost_envelope(z_ub, u_ub, n_rem, a_val, h_max, d_val, start_val=None):
        y, rel, lost, keep, tmin = core_check(h_max, d_val, a_val, start_val)
        H_ub = z_ub * T2 + u_ub * X2
        # For any PSD matrix A = W^{1/2} M W^{1/2} <= h_max * W:
        # tr(A^2) <= min(tr(A)^2, h_max * tr(M W^2)) and tr(A^3) <= min(tr(A)^3, h_max^2 * tr(M W^3)).
        t2_ub = min(H_ub * H_ub, h_max * (z_ub * T2 * T2 + u_ub * X2 * X2))
        t3_ub = min(H_ub**3, h_max**2 * (z_ub * T2**3 + u_ub * X2**3))
        extra = (H_ub * H_ub + 2 * t2_ub) / 8 + (
            H_ub**3 + 6 * H_ub * t2_ub + 8 * t3_ub
        ) / (24 * (1 - h_max * y / 2))
        cost = ((K - n_rem) * vcost + H_ub / 2 + extra) / keep
        cost -= n_rem * (V0 * tmin + x_ret * Q(516, 7) * X2) / 2
        cost += rel / (1 - rel) + lost / (1 - lost)
        return cost

    # 1) Plain line (0, 0): E only!
    c0 = cost_exact(data["00"], 1, 0, 25, Q(13, 100), Q(175, 1000))

    # 2) Single edge (1, 0): max over adjacent and diagonal edge orbits!
    w_edge = Q(1841, 240) + Q(253, 7200)
    w_p1 = Q(5184, 103680)
    w_eh1 = PAIR[(0, 1)]
    w_s1 = w_edge - w_p1 - w_eh1
    c10_adj = (
        w_s1 * cost_exact(data["10_adj"], 2, 1, 58, Q(12, 100), Q(165, 1000))
        + w_p1 * cost_exact(data["10_P_adj"], 1, 1, 43, Q(12, 100), Q(165, 1000))
        + w_eh1 * cost_exact(EH_STATS[(0, 1)], 2, 1, 58, Q(12, 100), Q(165, 1000))
    ) / w_edge
    c10_dia = (
        w_s1 * cost_exact(data["10_dia"], 2, 1, 58, Q(12, 100), Q(165, 1000))
        + w_p1 * cost_exact(data["10_P_dia"], 1, 1, 43, Q(12, 100), Q(165, 1000))
        + w_eh1 * cost_exact(EH_STATS[(0, 2)], 2, 1, 58, Q(12, 100), Q(165, 1000))
    ) / w_edge
    c10 = max(c10_adj, c10_dia)

    # 3) Single wide mark (1, 3w) & (1, 4w) & split-4-wide: exact weighted average of sep and E+H!
    c13_sep = cost_exact(data["13_sep"], 2, 1, 65, Q(12, 100), Q(165, 1000))
    c13_EH = cost_exact(EH_STATS[(0, 1, 2)], 2, 1, 58, Q(12, 100), Q(165, 1000))
    w3_raw = Q(1321, 4800)
    w_eh3 = PAIR[(0, 1, 2)]
    c13 = ((w3_raw - w_eh3) * c13_sep + w_eh3 * c13_EH) / w3_raw

    c14_sep = cost_exact(data["14_sep"], 2, 1, 65, Q(12, 100), Q(165, 1000))
    c14_EH = cost_exact(EH_STATS[(0, 1, 2, 3)], 2, 1, 58, Q(12, 100), Q(165, 1000))
    w4_raw = Q(1279, 1200)
    w_eh4 = PAIR[(0, 1, 2, 3)]
    c14 = ((w4_raw - w_eh4) * c14_sep + w_eh4 * c14_EH) / w4_raw
    # Check split-4-wide (sep SPECIAL + exact SPLIT_JOINT E+H) across both pair orbits:
    c1sp_sep = max(cost_exact(st, 2, 1, 65, Q(12, 100), Q(165, 1000)) for st in data["1sp_sep"])
    c1sp_EH = max(
        cost_no_m4(EH_STATS["SP", pair], 2, 1, 58, Q(12, 100), Q(165, 1000))
        for pair in ((0, 1), (0, 2))
    )
    c1sp = (Q(3, 10) * c1sp_sep + Q(1327, 12600) * c1sp_EH) / (Q(3, 10) + Q(1327, 12600))
    c14 = max(c14, c1sp)

    # 4) Single AUX marks (1, J43) and (1, Jodd): exact weighted average of E+AUX and PJ!
    #    (AUX_43: h<=34 -> E+AUX43 h<=27+34+1=62; PJ_43 h<=29; AUX_odd: h<=31 -> E+AUXodd h<=59; PJ_odd h<=32!)
    c1J43_sep = cost_exact(data["1J43_sep"], 2, 1, 62, Q(12, 100), Q(165, 1000))
    c1PJ43 = cost_exact(data["1PJ43"], 1, 1, 29, Q(12, 100), Q(165, 1000))
    w_j43_sep = 103680 * 63 * 8640
    w_j43_pj = 2592 * 80640
    c1J43 = (w_j43_sep * c1J43_sep + w_j43_pj * c1PJ43) / (w_j43_sep + w_j43_pj)

    c1Jodd_sep = cost_exact(data["1Jodd_sep"], 2, 1, 59, Q(12, 100), Q(165, 1000))
    c1PJodd = cost_exact(data["1PJodd"], 1, 1, 32, Q(12, 100), Q(165, 1000))
    w_jodd_sep = 103680 * 63 * 5760
    w_jodd_pj = 1728 * 80640
    c1Jodd = (w_jodd_sep * c1Jodd_sep + w_jodd_pj * c1PJodd) / (w_jodd_sep + w_jodd_pj)

    delta = c10 - c0
    add3 = c13 - c10
    add4 = c14 - c10
    addJ43 = c1J43 - c10
    addJodd = c1Jodd - c10

    # 5) 2-mark lines (a = 2): max across ALL cyclic orbits of marks and ALL option classes!
    c20_sep = max(cost_exact(st, 3, 2, 89, Q(12, 100), Q(144, 1000)) for st in data["20_reps"])
    c20_ef2 = max(cost_exact(st, 2, 2, 69, Q(12, 100), Q(144, 1000)) for st in data["ef2_reps"])
    c20_PF = max(cost_exact(st, 2, 2, 74, Q(12, 100), Q(144, 1000)) for st in data["PF_20_reps"])
    c20_3e = max(
        cost_no_m4(GEN3E_STATS[k], 3, 2, 90, Q(12, 100), Q(143, 1000))
        for k in ((1, 1, 1, -3), (1, 1, -1, -1), (1, -1, 1, -1))
    )
    c20_EH_F = cost_envelope(64, 196, 3, 2, 89, Q(12, 100), Q(144, 1000))
    c20_base = max(c20_sep, c20_3e)
    c20_ub = (
        c20_base
        + Q(2, 100) * max(Q(0), c20_PF - c20_base)
        + Q(1, 100) * max(Q(0), c20_EH_F - c20_base)
        + Q(2, 100) * max(Q(0), c20_ef2 - c20_base)
    )

    # (2, 3w) and (2, 4w): sep (>=76%), E+H_w+F_e (<=19%), P_e+F_w (<=1%), E+H_e+F_w (<=1%), 3E_ew (<=4%)!
    c23_sep = max(cost_exact(st, 3, 2, 96, Q(11, 100), Q(138, 1000)) for st in data["23_reps"])
    c24_sep = max(cost_exact(st, 3, 2, 96, Q(11, 100), Q(138, 1000)) for st in data["24_reps"])
    c23_PF = max(cost_exact(st, 2, 2, 81, Q(11, 100), Q(138, 1000)) for st in data["PF_23_reps"])
    c24_PF = max(cost_exact(st, 2, 2, 81, Q(11, 100), Q(138, 1000)) for st in data["PF_24_reps"])
    c23_3e = max(
        cost_no_m4(E3EW_STATS[e_r, (0, 1, 2)], 3, 2, 93, Q(11, 100), Q(138, 1000))
        for e_r in EDGES
    )
    c24_3e = max(
        cost_no_m4(E3EW_STATS[k], 3, 2, 93, Q(11, 100), Q(138, 1000))
        for k in (
            ((0, 1), (0, 1, 2, 3)),
            ((0, 2), (0, 1, 2, 3)),
            ("SP", (0, 1), (0, 1)),
            ("SP", (0, 1), (0, 2)),
            ("SP", (0, 2), (0, 1)),
            ("SP", (0, 2), (0, 2)),
        )
    )
    # E+H_w+F_e: z<=39+25+1=65, u<=133+62+1=196, h<=58+30+1=89!
    c2w_EH_F = cost_envelope(65, 196, 3, 2, 89, Q(11, 100), Q(138, 1000))
    # E+H_e+F_w: z<=38+31+1=70, u<=133+79+1=213, h<=58+37+1=96!
    c2w_EHe_Fw = cost_envelope(70, 213, 3, 2, 96, Q(11, 100), Q(138, 1000))
    c23_ub = (
        Q(78, 100) * max(c23_sep, c23_3e)
        + Q(20, 100) * max(c23_sep, c2w_EH_F)
        + Q(1, 100) * max(c23_sep, c23_PF)
        + Q(1, 100) * max(c23_sep, c2w_EHe_Fw)
    )
    c24_ub = (
        Q(71, 100) * max(c24_sep, c24_3e)
        + Q(27, 100) * max(c24_sep, c2w_EH_F)
        + Q(1, 100) * max(c24_sep, c24_PF)
        + Q(1, 100) * max(c24_sep, c2w_EHe_Fw)
    )

    # (1-edge + AUX), (3w + AUX), (4w + AUX) for BOTH AUX_43 and AUX_odd!
    # Envelopes: J_max=(z<=30, u<=75, h<=34, mu=0!), PJ_max=(z<=26, u<=77, h<=32):
    #   PJ + F(e): z<=26+25+1=52, u<=77+62+1=140, h<=32+30+1=63
    #   P + J:     z<=33+30=63,   u<=80+75=155,   h<=43+34=77   (mu_J == 0 -> zero cross term!)
    #   E+H + J:   z<=38+30=68,   u<=133+75=208,  h<=58+34=92   (mu_J == 0 -> zero cross term!)
    #   PJ + F(w): z<=26+31+1=58, u<=77+79+1=157, h<=32+37+1=70
    c1eJ_PJ = cost_envelope(52, 140, 2, 2, 63, Q(11, 100), Q(140, 1000))
    c1eJ_PA = cost_envelope(63, 155, 2, 2, 77, Q(11, 100), Q(140, 1000))
    c1eJ_EH = cost_envelope(68, 208, 3, 2, 92, Q(11, 100), Q(140, 1000))
    cwJ_EH = cost_envelope(68, 208, 3, 2, 92, Q(11, 100), Q(133, 1000))
    cwJ_PJ = cost_envelope(58, 157, 2, 2, 70, Q(11, 100), Q(133, 1000))

    def aux_ub_1(reps_1e, sep_3, reps_4, h_1e, h_w):
        s1e = max(cost_exact(st, 3, 2, h_1e, Q(11, 100), Q(140, 1000)) for st in reps_1e)
        u1e = (
            Q(97, 100) * s1e
            + Q(1, 100) * max(s1e, c1eJ_PJ)
            + Q(1, 100) * max(s1e, c1eJ_PA)
            + Q(1, 100) * max(s1e, c1eJ_EH)
        )
        s3 = cost_exact(sep_3, 3, 2, h_w, Q(11, 100), Q(133, 1000))
        s4 = max(cost_exact(st, 3, 2, h_w, Q(11, 100), Q(133, 1000)) for st in reps_4)
        u3 = Q(80, 100) * s3 + Q(19, 100) * max(s3, cwJ_EH) + Q(1, 100) * max(s3, cwJ_PJ)
        u4 = Q(72, 100) * s4 + Q(27, 100) * max(s4, cwJ_EH) + Q(1, 100) * max(s4, cwJ_PJ)
        return u1e, u3, u4

    c1e_J43, c3J43, c4J43 = aux_ub_1(data["1eJ43_reps"], data["3J43_sep"], data["4J43_reps"], 92, 99)
    c1e_Jodd, c3Jodd, c4Jodd = aux_ub_1(data["1eJodd_reps"], data["3Jodd_sep"], data["4Jodd_reps"], 89, 96)

    # 6) 3-mark lines (a = 3): (3, 0), (2-edge+wide), (2-edge+AUX), (1-edge+wide+AUX)!
    #    For 2e+J: z<=22+50+30+2=104, u<=70+124+75+2=271, h<=27+60+34+2=123
    #    For 1ew+J: z<=22+25+31+30+2=110, u<=70+62+79+75+2=288, h<=27+30+37+34+2=130
    c30_ub = cost_envelope(99, 260, Q(393, 100), 3, 120, Q(10, 100))
    c3w_ub = cost_envelope(105, 277, Q(396, 100), 3, 127, Q(10, 100))
    c2eJ_ub = cost_envelope(103, 270, Q(396, 100), 3, 122, Q(10, 100))
    c1ewJ_ub = cost_envelope(109, 287, Q(398, 100), 3, 129, Q(10, 100))

    # Exact per-line-type center excesses (separating a=2, a=3, and AUX-line excesses)!
    def ceil_5(x):
        if x <= 0:
            return Q(0)
        return Q(x.numerator * 100000 // x.denominator + 1, 100000)

    step_2e = ceil_5(c20_ub - (c0 + 2 * delta))
    step_2w = ceil_5(max(c23_ub - (c0 + 2 * delta + add3), c24_ub - (c0 + 2 * delta + add4)))
    c30_raw = max(Q(0), c30_ub - (c0 + 3 * delta))
    c3w_raw = max(Q(0), c3w_ub - (c0 + 3 * delta + min(add3, add4)))
    step_3e = ceil_5(c30_raw - 3 * step_2e)
    step_3w = ceil_5(c3w_raw - step_2e)

    # Extra center cost when placing AUX_43 or AUX_odd on an a0=1 or a0=2 line (absorbed into aux shortfall!).
    aux_ex_1 = ceil_5(
        max(
            Q(0),
            c1e_J43 - (c0 + 2 * delta + addJ43),
            c3J43 - (c0 + 2 * delta + add3 + addJ43),
            c4J43 - (c0 + 2 * delta + add4 + addJ43),
            c1e_Jodd - (c0 + 2 * delta + addJodd),
            c3Jodd - (c0 + 2 * delta + add3 + addJodd),
            c4Jodd - (c0 + 2 * delta + add4 + addJodd),
        )
    )
    aux_ex_2 = ceil_5(
        max(
            Q(0),
            c2eJ_ub - (c0 + 3 * delta + min(addJ43, addJodd)),
            c1ewJ_ub - (c0 + 3 * delta + min(add3, add4) + min(addJ43, addJodd)),
        )
    )
    assert Q(9832, 10000) * exp_lo(aux_ex_1) >= Q(981, 1000)
    assert Q(905, 1000) * exp_lo(aux_ex_2) >= Q(894, 1000)

    # Total baseline center loss (2 AUX_43 + 2 AUX_odd across PARTS=2 parts -> 4 total aux lines!)
    total = B * c0 + (R + 2 * PARTS) * delta + PARTS * (addJ43 + addJodd)
    assert -2 < total < 0
    pos_lo = Q((-total).numerator * 10**12 // (-total).denominator, 10**12)
    assert pos_lo <= -total
    max_D = (
        R * max(max(step_2e, step_2w) / 2, max(c30_raw, c3w_raw) / 3)
        + K_MAX * max(Q(0), add3, add4)
        + 2 * PARTS * max(aux_ex_1, aux_ex_2)
    )
    assert max_D < Q(1, 2)
    center_val = (1 - miss) * sum(pos_lo**i / factorial(i) for i in range(14))
    add3_r = Q(add3.numerator * 10**9 // add3.denominator + 1, 10**9)
    add4_r = Q(add4.numerator * 10**9 // add4.denominator + 1, 10**9)
    assert add3_r >= add3 and add4_r >= add4
    return center_val, {
        "c0": c0,
        "delta": delta,
        "add3": add3_r,
        "add4": add4_r,
        "addJ43": addJ43,
        "addJodd": addJodd,
        "step_2e": step_2e,
        "step_2w": step_2w,
        "step_3e": step_3e,
        "step_3w": step_3w,
        "aux_ex_1": aux_ex_1,
        "aux_ex_2": aux_ex_2,
    }


def weight(mark, cats, aux=False, split_pair=None):
    """Exact pre-test line weight normalized by K * 103680 * 80640^a (or plain aux factor when aux=True)."""
    _V, E, F, _P, _H, _slopes = cats
    a = len(mark)

    def place(m, edges, taken=()):
        tot = 0
        for ps in product(range(4), repeat=len(edges)):
            n = 1
            for i, (p, e) in enumerate(zip(ps, edges)):
                if e == "SPLIT":
                    # SPECIAL[m, j] has size 384 in every rotation class!
                    n *= (16 - taken.count(p) - ps[:i].count(p)) * 384
                else:
                    n *= (16 - taken.count(p) - ps[:i].count(p)) * len(
                        F[m, mark_at(e, p)]
                    )
            tot += n
        return tot

    edges_only = tuple(e for e in mark if e in EDGES)
    wides_only = tuple(e for e in mark if e not in EDGES)
    wide = bool(wides_only)
    wm = wides_only[0] if wide else None
    mark_rep = edges_only + (("SPLIT",) if split_pair else wides_only)

    if aux:
        assert a <= 2
        aux_pool = AUX_43 if aux == "43" else AUX_ODD
        pj_pool = PJ_43 if aux == "43" else PJ_ODD
        n_aux = len(aux_pool[-12])
        assert all(len(aux_pool[m]) == n_aux for m in MUS)
        sep_j = sum(len(E[m]) * (K - a - 1) * (K - a) * n_aux * place(m, mark_rep) for m in MUS)
        pj_part = sum(
            len(pj_pool[m]) * (K - a) * place(m, mark_rep) * 80640 for m in MUS if pj_pool[m]
        )
        p_j = 0
        eh_j = 0
        f2_j = 0
        if a == 1 and not wide:
            e = edges_only[0]
            p_j = sum(
                16 * len(DOUBLE[m, mark_at(e, p)]) * (K - 1) * n_aux * 80640
                for m in MUS
                for p in range(4)
            )
            eh_j = sum(
                JOINT[e, m, p, q] * (K - 2) * n_aux
                for m in (-4, 4)
                for p, q in product(range(4), repeat=2)
            )
        elif a == 1 and wide:
            if split_pair:
                eh_j = sum(
                    SPLIT_JOINT[split_pair, m, p, q] * (K - 2) * n_aux
                    for m in (-4, 4)
                    for p, q in product(range(4), repeat=2)
                )
            else:
                eh_j = sum(
                    JOINT[wm, m, p, q] * (K - 2) * n_aux
                    for m in (-4, 4)
                    for p, q in product(range(4), repeat=2)
                )
        elif a == 2 and not wide:
            e1, e2 = edges_only
            sh = 3 if len(set(e1 + e2)) == 3 else 1
            f2_j = Q(
                sum(
                    len(E[m])
                    * (K - 2)
                    * (K - 1)
                    * n_aux
                    * 16
                    * len(F2[m, mark2_normal(mark_at(e1, p), mark_at(e2, p))])
                    * 80640
                    for m in MUS
                    for p in range(4)
                ),
                sh,
            )
        elif a == 2 and wide:
            e = edges_only[0]
            if split_pair:
                eh_j = sum(
                    SPLIT_JOINT[split_pair, m, p, q] * place(m, (e,), (p, q)) * (K - 3) * n_aux
                    for m in (-4, 4)
                    for p, q in product(range(4), repeat=2)
                )
            else:
                eh_j = sum(
                    JOINT[wm, m, p, q] * place(m, (e,), (p, q)) * (K - 3) * n_aux
                    for m in (-4, 4)
                    for p, q in product(range(4), repeat=2)
                )
        tot = sep_j + pj_part + p_j + eh_j + f2_j
        non_sep = pj_part + p_j + eh_j
        assert non_sep * 100 <= (30 if wide else 7) * tot
        if a == 1 and not wide:
            assert pj_part * 100 <= tot and p_j * 100 <= tot and eh_j * 100 <= tot
        elif a == 1 and wide:
            assert pj_part * 100 <= tot and eh_j * 100 <= (27 if split_pair else 19) * tot
        elif a == 2 and not wide:
            assert (pj_part + f2_j) * 100 <= 4 * tot
        elif a == 2 and wide:
            assert pj_part * 100 <= 2 * tot
        if wide and not split_pair:
            lo_a, hi_a = (Q(155, 1000), Q(185, 1000)) if len(wm) == 3 else (Q(130, 1000), Q(160, 1000))
            assert lo_a * tot <= eh_j <= hi_a * tot
        den = K * 103680 * 80640 ** (a + 1)
        return Q(tot, den)

    # aux == False
    separate = sum(len(E[m]) * (K - a) * place(m, mark_rep) for m in MUS)
    pairs = joint = f2_term = pf2_term = e3_term = Q(0)

    # P on any edge + F on rest (for ALL a >= 1, including edge+wide and 2-edge+wide!)
    for idx, e in enumerate(edges_only):
        rest = edges_only[:idx] + edges_only[idx + 1 :] + (("SPLIT",) if split_pair else wides_only)
        for m in MUS:
            for p in range(4):
                pairs += (
                    16
                    * len(DOUBLE[m, mark_at(e, p)])
                    * place(m, rest, (p,))
                    * 80640
                )

    # E+H on any edge or wide mark + F on rest!
    for idx, e in enumerate(edges_only):
        rest = edges_only[:idx] + edges_only[idx + 1 :] + (("SPLIT",) if split_pair else wides_only)
        for m in (-4, 4):
            for p, q in product(range(4), repeat=2):
                joint += JOINT[e, m, p, q] * place(m, rest, (p, q))
    if wide:
        j_tbl = SPLIT_JOINT if split_pair else JOINT
        j_key = split_pair if split_pair else wm
        for m in (-4, 4):
            for p, q in product(range(4), repeat=2):
                joint += j_tbl[j_key, m, p, q] * place(m, edges_only, (p, q))

    # F2 on pairs of edges (for 2-edge, 3-edge, 2-edge+wide — NEVER on 1-edge+wide!)
    if len(edges_only) >= 2:
        for e1, e2 in combinations(edges_only, 2):
            rest_e = tuple(x for x in edges_only if x not in (e1, e2))
            rest = rest_e + (("SPLIT",) if split_pair else wides_only)
            sh = 3 if len(set(e1 + e2)) == 3 else 1
            c_f2 = sum(
                len(E[m])
                * (K - a + 1)
                * 16
                * len(F2[m, mark2_normal(mark_at(e1, p), mark_at(e2, p))])
                * place(m, rest, (p,))
                * 80640
                for m in MUS
                for p in range(4)
            )
            f2_term += Q(c_f2, sh)
            if len(edges_only) == 3 and not wide:
                e3 = rest_e[0]
                c_pf2 = sum(
                    16
                    * (16 - int(p == q))
                    * len(DOUBLE[m, mark_at(e3, q)])
                    * len(F2[m, mark2_normal(mark_at(e1, p), mark_at(e2, p))])
                    * 80640**2
                    for m in MUS
                    for p, q in product(range(4), repeat=2)
                )
                pf2_term += Q(c_pf2, sh)

    # 3-E options:
    #   - a=2 (2-edge, no wide): full disjoint 3-E (all slopes except {0, 2, >=3})
    #   - a=2 (1-edge + wide): E(0) + E(e) + E(w) (disjoint from general 3-E!)
    #   - a=3 (3-edge): canonical TRI(mark[0], mark[1])+F(mark[2]) and TRI(mark[0], mark[2])+F(mark[1]) (sh=1, non_sep<=7%!)
    #   - a=3 (2-edge + wide): TRI(e1, e2)+F(wm) + 3E_ew(e1, wm)+F(e2) + 3E_ew(e2, wm)+F(e1) (sh=1, non_sep<=34%!)
    def place1_lb(m, e_m):
        if e_m == "SPLIT":
            return (K - 3) * 384
        szs = [len(F[m, mark_at(e_m, s)]) for s in range(4)]
        return 16 * sum(szs) - 3 * max(szs)

    if a == 2 and not wide:
        e1, e2 = edges_only
        n4 = mark2_normal(e1, e2)
        sh = 3 if len(set(e1 + e2)) == 3 else 1
        e3_term = Q(sum(GEN3E_CNT[m, n4] for m in MUS), sh)
    elif a == 2 and wide:
        e = edges_only[0]
        if split_pair:
            e3_term = sum(E3EW_SPLIT_CNT[m, e, split_pair] for m in MUS)
        else:
            e3_term = sum(E3EW_CNT[m, e, wm] for m in MUS)
    elif a == 3 and not wide:
        e0, e1, e2 = edges_only
        for (ea, eb, ec) in ((e0, e1, e2), (e0, e2, e1)):
            e3_term += sum(TRI_CNT[m, ea, eb] * place1_lb(m, ec) for m in MUS)
    elif a == 3 and wide:
        e1, e2 = edges_only
        w_rep = "SPLIT" if split_pair else wm
        e3_term = sum(TRI_CNT[m, e1, e2] * place1_lb(m, w_rep) for m in MUS)
        if split_pair:
            e3_term += sum(
                E3EW_SPLIT_CNT[m, e1, split_pair] * place1_lb(m, e2)
                + E3EW_SPLIT_CNT[m, e2, split_pair] * place1_lb(m, e1)
                for m in MUS
            )
        else:
            e3_term += sum(
                E3EW_CNT[m, e1, wm] * place1_lb(m, e2)
                + E3EW_CNT[m, e2, wm] * place1_lb(m, e1)
                for m in MUS
            )

    tot = separate + f2_term + pairs + joint + pf2_term + e3_term
    non_sep = pairs + joint + pf2_term + e3_term
    assert non_sep * 1000 <= (315 if wide else (74 if a == 3 else 70)) * tot
    if a == 2 and not wide:
        assert pairs * 100 <= 2 * tot
        assert joint * 100 <= tot
        assert f2_term * 100 <= 2 * tot
        assert e3_term * 100 <= 5 * tot
    elif a == 2 and wide:
        assert pairs * 100 <= tot
        assert joint * 100 <= (27 if split_pair else 20) * tot
        assert e3_term * 100 <= 5 * tot
    elif a == 3 and not wide:
        assert (pairs + f2_term + 2 * pf2_term) * 100 <= 7 * tot
    elif a == 3 and wide:
        assert (pairs + f2_term) * 100 <= 4 * tot
    den = K * 103680 * 80640**a
    return Q(tot, den)


def exact_lam_L(w3_eff, w4_eff):
    """Exact rational lower bounds on lam_L = P(det != 0 on L-cycle) / 2 for L = 2..K_MAX."""
    # Exact (sign, v2, v3, v5) key for L = 2, 3, 4; projected (sign, v2) key for L = 5..K_MAX!
    def key_full(q):
        sgn = 1 if q > 0 else -1
        num, den = abs(q.numerator), q.denominator
        vs = [sgn]
        for pr in (2, 3, 5):
            e = 0
            while num % pr == 0:
                num //= pr
                e += 1
            while den % pr == 0:
                den //= pr
                e -= 1
            vs.append(e)
        assert num == 1 and den == 1
        return tuple(vs)

    def key_v2(q):
        sgn = 1 if q > 0 else -1
        num, den = abs(q.numerator), q.denominator
        v2 = (num & -num).bit_length() - (den & -den).bit_length()
        return (sgn, v2)

    def norm(c, kf):
        t = sum(c.values())
        out = defaultdict(Q)
        for k, v in c.items():
            out[kf(k)] += Q(v, t)
        return dict(out)

    def mix(l1, w1, l2, w2):
        out = defaultdict(Q)
        for k, v in l1.items():
            out[k] += w1 * v
        for k, v in l2.items():
            out[k] += w2 * v
        return dict(out)

    def env_max(laws):
        keys = set().union(*laws)
        return {k: max(lw.get(k, Q(0)) for lw in laws) for k in keys}

    # E+H fraction alpha_3 in [155/1000, 185/1000], alpha_4 in [130/1000, 160/1000] across ALL a in {0, 1, 2} & aux!
    p3_m = 2 * w3_eff / (2 * w3_eff + w4_eff)
    S_l = 1 << 60
    S_m1 = S_l - 1

    def to_i(d):
        return {k: ((v.numerator << 60) + v.denominator - 1) // v.denominator for k, v in d.items()}

    def conv_i(d1, d2):
        out = defaultdict(int)
        for k1, p1 in d1.items():
            for k2, p2 in d2.items():
                nk = (k1[0] * k2[0],) + tuple(a + b for a, b in zip(k1[1:], k2[1:]))
                out[nk] += (p1 * p2 + S_m1) >> 60
        return dict(out)

    lam_lo = {}
    # Part A: exact full (sign, v2, v3, v5) for L = 2, 3, 4!
    f3_full = norm({Q(-2): 1, Q(-1, 2): 1, Q(1): 1}, key_full)
    f4_full = norm({Q(-1): 2, Q(1): 1}, key_full)
    eh3_full = norm(EH_RAT3, key_full)
    eh4_full = norm(EH_RAT4, key_full)
    L3f = [mix(f3_full, 1 - a3, eh3_full, a3) for a3 in (Q(155, 1000), Q(185, 1000))]
    L4f = [mix(f4_full, 1 - a4, eh4_full, a4) for a4 in (Q(130, 1000), Q(160, 1000))]
    U3f = to_i(env_max(L3f))
    UMf = to_i(env_max([mix(a3, p3_m, a4, 1 - p3_m) for a3 in L3f for a4 in L4f]))
    p3f = [{(1, 0, 0, 0): S_l}]
    pMf = [{(1, 0, 0, 0): S_l}]
    for L in range(1, 5):
        p3f.append(conv_i(p3f[-1], U3f))
        pMf.append(conv_i(pMf[-1], UMf))
    for L in range(2, 5):
        s_t = (-1) ** L
        mx = 0
        for n1 in range(L + 1):
            d1, d2 = p3f[n1], pMf[L - n1]
            val = 0
            for (s1, v2, v3, v5), p1 in d1.items():
                p2 = d2.get((s1 * s_t, -v2, -v3, -v5), 0)
                if p2:
                    val += (p1 * p2 + S_m1) >> 60
            if val > mx:
                mx = val
        lam_lo[L] = Q(S_l - mx, 2 * S_l)

    # Part B: projected (sign, v2) for L = 5..K_MAX!
    f3_v2 = norm({Q(-2): 1, Q(-1, 2): 1, Q(1): 1}, key_v2)
    f4_v2 = norm({Q(-1): 2, Q(1): 1}, key_v2)
    eh3_v2 = norm(EH_RAT3, key_v2)
    eh4_v2 = norm(EH_RAT4, key_v2)
    L3v = [mix(f3_v2, 1 - a3, eh3_v2, a3) for a3 in (Q(155, 1000), Q(185, 1000))]
    L4v = [mix(f4_v2, 1 - a4, eh4_v2, a4) for a4 in (Q(130, 1000), Q(160, 1000))]
    U3v = to_i(env_max(L3v))
    UMv = to_i(env_max([mix(a3, p3_m, a4, 1 - p3_m) for a3 in L3v for a4 in L4v]))
    p3v = [{(1, 0): S_l}]
    pMv = [{(1, 0): S_l}]
    for L in range(1, K_MAX + 1):
        p3v.append(conv_i(p3v[-1], U3v))
        pMv.append(conv_i(pMv[-1], UMv))
    for L in range(5, K_MAX + 1):
        s_t = (-1) ** L
        mx = 0
        for n1 in range(L + 1):
            d1, d2 = p3v[n1], pMv[L - n1]
            val = 0
            for (s1, v2), p1 in d1.items():
                p2 = d2.get((s1 * s_t, -v2), 0)
                if p2:
                    val += (p1 * p2 + S_m1) >> 60
            if val > mx:
                mx = val
        lam_lo[L] = Q(S_l - mx, 2 * S_l)
    assert all(Q(0) < lam_lo[L] < Q(1, 2) for L in range(2, K_MAX + 1))
    return lam_lo


def forest_bonus(cats, cparams):
    w = Q(1841, 240) + Q(253, 7200)
    w3_raw = Q(1321, 4800)
    w4_raw = Q(1279, 1200)
    w4p_raw = Q(3, 10) + Q(1327, 12600)
    raw_weights = {2: w, 3: w3_raw, 4: w4_raw}

    # Verify ALL line weights (aux=False, aux="43", aux="odd") and E+H alpha bounds across a=0,1,2!
    plain_43 = weight((), cats, aux="43")
    plain_odd = weight((), cats, aux="odd")
    assert plain_43 == Q(103680 * 63 * 8640 + 2592 * 80640, 103680 * 80640)
    assert plain_odd == Q(103680 * 63 * 5760 + 1728 * 80640, 103680 * 80640)
    assert 2 * plain_43 == 3 * plain_odd
    for e in TYPES:
        assert weight((e,), cats) == raw_weights[len(e)]
        assert weight((e,), cats, aux="43") >= raw_weights[len(e)] * plain_43 * Q(9832, 10000)
        assert 2 * weight((e,), cats, aux="43") == 3 * weight((e,), cats, aux="odd")
    for pair in ((0, 1), (0, 2), (0, 3)):
        assert weight((WIDE[-1],), cats, split_pair=pair) == w4p_raw
        assert weight((WIDE[-1],), cats, aux="43", split_pair=pair) >= w4p_raw * plain_43 * Q(9832, 10000)
        assert 2 * weight((WIDE[-1],), cats, aux="43", split_pair=pair) == 3 * weight((WIDE[-1],), cats, aux="odd", split_pair=pair)

    # Verify alpha_3 in [155/1000, 185/1000] and alpha_4 in [130/1000, 160/1000] for ALL a = 0, 1, 2!
    for wm in WIDE:
        a0_eh = PAIR[wm] / raw_weights[len(wm)]
        lo_a, hi_a = (Q(155, 1000), Q(185, 1000)) if len(wm) == 3 else (Q(130, 1000), Q(160, 1000))
        assert lo_a <= a0_eh <= hi_a

    inc_fac = Q(1032105, 1000000)
    dis_fac = Q(1048490, 1000000)
    trip_fac = Q(1028, 1000)
    m2w_fac = Q(1017, 1000)
    m1w_fac = Q(10054, 10000)
    for a in range(1, 4):
        for mark in combinations(EDGES, a):
            wt_m = weight(mark, cats)
            if a == 2:
                fac = inc_fac if len(set(mark[0] + mark[1])) == 3 else dis_fac
                assert wt_m >= w**2 * fac
                w_a43 = weight(mark, cats, aux="43")
                assert w_a43 >= wt_m * plain_43 * Q(905, 1000)
                assert 2 * w_a43 == 3 * weight(mark, cats, aux="odd")
            elif a == 3:
                assert wt_m >= w**3 * trip_fac
            if a <= 2:
                for wm in WIDE:
                    wt_mw = weight(mark + (wm,), cats)
                    lo_a, hi_a = (Q(155, 1000), Q(185, 1000)) if len(wm) == 3 else (Q(130, 1000), Q(160, 1000))
                    if a == 1:
                        assert wt_mw >= w * raw_weights[len(wm)] * m1w_fac
                        w_a43 = weight(mark + (wm,), cats, aux="43")
                        assert w_a43 >= wt_mw * plain_43 * Q(905, 1000)
                        assert 2 * w_a43 == 3 * weight(mark + (wm,), cats, aux="odd")
                        eh_num = sum(
                            JOINT[wm, m, p, q]
                            * sum(
                                (16 - (p == r) - (q == r))
                                * len(cats[2][m, mark_at(mark[0], r)])
                                for r in range(4)
                            )
                            for m in (-4, 4)
                            for p, q in product(range(4), repeat=2)
                        )
                        a1_eh = Q(eh_num, K * 103680 * 80640**2) / wt_mw
                        assert lo_a <= a1_eh <= hi_a
                    else:
                        assert wt_mw >= w**2 * raw_weights[len(wm)] * m2w_fac
                        eh_num = sum(
                            JOINT[wm, m, p, q]
                            * sum(
                                (16 - (r1 == p) - (r1 == q))
                                * len(cats[2][m, mark_at(mark[0], r1)])
                                * (16 - (r2 == p) - (r2 == q) - (r2 == r1))
                                * len(cats[2][m, mark_at(mark[1], r2)])
                                for r1, r2 in product(range(4), repeat=2)
                            )
                            for m in (-4, 4)
                            for p, q in product(range(4), repeat=2)
                        )
                        a2_eh = Q(eh_num, K * 103680 * 80640**3) / wt_mw
                        assert lo_a <= a2_eh <= hi_a
                for pair in ((0, 1), (0, 2), (0, 3)):
                    wt_sp = weight(mark + (WIDE[-1],), cats, split_pair=pair)
                    if a == 1:
                        assert wt_sp >= w * w4p_raw * m1w_fac
                        w_a43 = weight(mark + (WIDE[-1],), cats, aux="43", split_pair=pair)
                        assert w_a43 >= wt_sp * plain_43 * Q(905, 1000)
                        assert 2 * w_a43 == 3 * weight(mark + (WIDE[-1],), cats, aux="odd", split_pair=pair)
                    else:
                        assert wt_sp >= w**2 * w4p_raw * m2w_fac

    assert all(sum(v in line for line in LINES) == 36 for v in range(N))

    # Absorb exact add3 and add4 into w3_eff, w4_eff, w4p_eff!
    add3 = cparams["add3"]
    add4 = cparams["add4"]
    step_2e = cparams["step_2e"]
    step_2w = cparams["step_2w"]
    step_3e = cparams["step_3e"]
    step_3w = cparams["step_3w"]
    f_add3 = exp_lo(add3) if add3 >= 0 else exp_pos_lo(-add3)
    f_add4 = exp_lo(add4) if add4 >= 0 else exp_pos_lo(-add4)
    # Round f_add3, f_add4 conservatively DOWN to 10^-7 so all forest Fractions stay compact!
    f_add3 = Q(f_add3.numerator * 10**7 // f_add3.denominator, 10**7)
    f_add4 = Q(f_add4.numerator * 10**7 // f_add4.denominator, 10**7)
    w3 = w3_raw * f_add3
    w4 = w4_raw * f_add4
    w4p = w4p_raw * f_add4
    ratio_sp = w4p / w4
    attach = 36 * (3 * w3 + w4)
    skip = w3 / (3 * w3 + w4)

    u = (1 - skip) / 36
    f10 = 2 * skip + (ratio_sp / 2) * (1 - 3 * skip)
    u_self = (1 - f10) / 36

    lam_lo = exact_lam_L(w3, w4)
    lam_min = min(lam_lo.values())
    lam_max = max(lam_lo.values())

    # Verify all 10 fixed-line inequalities for Facet 1 (c0 = 1, d_self = 1 - f10, d_other = 1 - skip, lam <= 1/2)!
    d_self = 1 - f10
    d_other = 1 - skip
    assert 1 - 2 * d_self <= Q(1, 3) and 1 - 3 * d_self <= 0
    assert 1 - d_other <= skip and 1 - d_other / 2 <= skip + (1 - skip) / 2
    assert 1 - d_self - d_other / 2 <= skip / 2
    assert 1 - 2 * d_self - d_other / 2 <= 0
    assert 1 - d_self - d_other <= 0 and 1 - 3 * d_other / 2 <= 0

    # Exact ct_cyc, ct_acyc, ct_onlycyc in Fractions!
    G_ct = [Q(0)] * (K_MAX + 1)
    G_ct[0] = Q(1)
    for t in range(1, K_MAX + 1):
        G_ct[t] = sum(((lam_lo[L] - 1) * G_ct[t - L] for L in range(2, t + 1)), Q(0)) / t
    ct_cyc = [G_ct[t] * factorial(t) for t in range(K_MAX + 1)]
    ct_acyc = [Q(1 - t) for t in range(K_MAX + 1)]
    ct_onlycyc = [ct_cyc[t] - ct_acyc[t] for t in range(K_MAX + 1)]

    # Bitshift interval-integer arithmetic (SH = 88, normalized 88-bit curS/curM, ZERO floats!)
    SH = 88
    SC = 1 << SH
    SC_M1 = SC - 1

    def to_lo(q):
        return (q.numerator << SH) // q.denominator

    def to_hi(q):
        return ((q.numerator << SH) + q.denominator - 1) // q.denominator

    ct_oc_lo = [to_lo(x) for x in ct_onlycyc]
    ct_oc_hi = [to_hi(x) for x in ct_onlycyc]

    COMB = [[comb(a, b) if 0 <= b <= a else 0 for b in range(N + 1)] for a in range(N + 1)]
    trees = [1, 1] + [j ** (j - 2) for j in range(2, N + 1)]

    # Fast exact integer-floor construction of H_l, hdc0, hdc4, hlo4, hup4!
    w3_3_lo = to_lo(3 * skip)
    w3_3_hi = to_hi(3 * skip)
    w3_2_lo = to_lo(2 * skip)
    w3_2_hi = to_hi(2 * skip)
    w3_1_lo = to_lo(skip)
    w3_1_hi = to_hi(skip)
    w4_1_lo = to_lo(1 - 3 * skip)
    w4_1_hi = to_hi(1 - 3 * skip)
    rsp_lo = to_lo(ratio_sp)
    rsp_hi = to_hi(ratio_sp)
    lmin_lo = to_lo(lam_min)

    def g_line_lo(c_rev, N_rem, R_rem, l, r_D, lv_lo):
        if R_rem < 0 or N_rem < 3:
            return 0
        rest = l - 1
        if c_rev == 0:
            c2 = COMB[N_rem][2]
            c3 = COMB[N_rem][3]
            d3 = ((2 * COMB[R_rem][2] + rest * R_rem) << SH) // (2 * c2)
            k3 = ((r_D * R_rem) * lv_lo) // c2 if lv_lo else 0
            d4_num = (
                (6 * COMB[R_rem][3] + 2 * COMB[rest][2] * R_rem) << SH
            ) + 3 * rest * COMB[R_rem][2] * rsp_lo
            d4 = d4_num // (6 * c3)
            k4 = ((r_D * COMB[R_rem][2]) * lv_lo) // c3 if lv_lo else 0
            return (w3_3_lo * (d3 + k3) + w4_1_lo * (d4 + k4)) >> SH
        if c_rev == 1:
            c2 = COMB[N_rem][2]
            d3_0 = ((2 * COMB[R_rem][2] + rest * R_rem) << SH) // (2 * c2)
            k3_0 = ((r_D * R_rem) * lv_lo) // c2 if lv_lo else 0
            d3_1 = ((2 * R_rem + rest) << SH) // (2 * N_rem)
            k3_1 = (r_D * lv_lo) // N_rem if lv_lo else 0
            d4_num = (
                (6 * COMB[R_rem][2] + 2 * COMB[rest][2]) << SH
            ) + 3 * rest * R_rem * rsp_lo
            d4_1 = d4_num // (6 * c2)
            k4_1 = ((r_D * R_rem) * lv_lo) // c2 if lv_lo else 0
            return (
                w3_1_lo * (d3_0 + k3_0) + w3_2_lo * (d3_1 + k3_1) + w4_1_lo * (d4_1 + k4_1)
            ) >> SH
        if c_rev == 2:
            d3_1 = ((2 * R_rem + rest) << SH) // (2 * N_rem)
            k3_1 = (r_D * lv_lo) // N_rem if lv_lo else 0
            d4_2 = ((2 * R_rem << SH) + rest * rsp_lo) // (2 * N_rem)
            k4_2 = (r_D * lv_lo) // N_rem if lv_lo else 0
            return w3_1_lo + ((w3_2_lo * (d3_1 + k3_1) + w4_1_lo * (d4_2 + k4_2)) >> SH)
        return SC

    def g_line_hi(c_rev, N_rem, R_rem, l):
        if R_rem < 0 or N_rem < 3:
            return 0
        rest = l - 1
        if c_rev == 0:
            c2 = COMB[N_rem][2]
            c3 = COMB[N_rem][3]
            d3 = (((2 * COMB[R_rem][2] + rest * R_rem) << SH) + 2 * c2 - 1) // (2 * c2)
            d4_num = (
                (6 * COMB[R_rem][3] + 2 * COMB[rest][2] * R_rem) << SH
            ) + 3 * rest * COMB[R_rem][2] * rsp_hi
            d4 = (d4_num + 6 * c3 - 1) // (6 * c3)
            return (w3_3_hi * d3 + w4_1_hi * d4 + SC_M1) >> SH
        if c_rev == 1:
            c2 = COMB[N_rem][2]
            d3_0 = (((2 * COMB[R_rem][2] + rest * R_rem) << SH) + 2 * c2 - 1) // (2 * c2)
            d3_1 = (((2 * R_rem + rest) << SH) + 2 * N_rem - 1) // (2 * N_rem)
            d4_num = (
                (6 * COMB[R_rem][2] + 2 * COMB[rest][2]) << SH
            ) + 3 * rest * R_rem * rsp_hi
            d4_1 = (d4_num + 6 * c2 - 1) // (6 * c2)
            return (w3_1_hi * d3_0 + w3_2_hi * d3_1 + w4_1_hi * d4_1 + SC_M1) >> SH
        if c_rev == 2:
            d3_1 = (((2 * R_rem + rest) << SH) + 2 * N_rem - 1) // (2 * N_rem)
            d4_2 = ((2 * R_rem << SH) + rest * rsp_hi + 2 * N_rem - 1) // (2 * N_rem)
            return w3_1_hi + ((w3_2_hi * d3_1 + w4_1_hi * d4_2 + SC_M1) >> SH)
        return SC

    H_l_lo = [[0] * 56 for _ in range(N + 1)]
    H_l_hi = [[0] * 56 for _ in range(N + 1)]
    hdc0_lo = [[0] * 56 for _ in range(N + 1)]
    hdc4_lo = [[0] * 56 for _ in range(N + 1)]
    hlo4_lo = [[0] * 56 for _ in range(N + 1)]
    hup4_hi = [[0] * 56 for _ in range(N + 1)]

    PARTS_KR = {
        1: ((1,),),
        2: ((2,), (1, 1)),
        3: ((3,), (2, 1), (1, 1, 1)),
        4: ((3, 1), (2, 2), (2, 1, 1), (1, 1, 1, 1)),
    }
    for L in range(1, 55):
        for r in range(1, N - L + 1):
            H_l_lo[r][L] = g_line_lo(0, R, r, L, 0, 0)
            H_l_hi[r][L] = g_line_hi(0, R, r, L)
            r_D = (N - L) - r
            hdc0_lo[r][L] = g_line_lo(0, R, r, L, r_D, lmin_lo)
            if r >= 4:
                w_hdc = SC
                w_lo = SC
                for kr in (3, 4):
                    N_rem = R - kr
                    R_rem = r - kr
                    gs_c = [g_line_lo(c0, N_rem, R_rem, L, r_D, lmin_lo) for c0 in range(4)]
                    gs_0 = [g_line_lo(c0, N_rem, R_rem, L, 0, 0) for c0 in range(4)]
                    for pt in PARTS_KR[kr]:
                        vc = ((36 - len(pt)) * gs_c[0] + sum(gs_c[c0] for c0 in pt)) // 36
                        v0 = ((36 - len(pt)) * gs_0[0] + sum(gs_0[c0] for c0 in pt)) // 36
                        if vc < w_hdc:
                            w_hdc = vc
                        if v0 < w_lo:
                            w_lo = v0
                hdc4_lo[r][L] = w_hdc
                hlo4_lo[r][L] = w_lo
            best = 0
            for tot_rev in (3, 4):
                N_rem = R - tot_rev
                for g_rev in range(1, tot_rev):
                    R_rem = r - g_rev
                    if R_rem < 0:
                        continue
                    gs = [g_line_hi(c0, N_rem, R_rem, L) for c0 in range(4)]
                    for pt in PARTS_KR[g_rev]:
                        v = ((36 - len(pt)) * gs[0] + sum(gs[c0] for c0 in pt) + 35) // 36
                        if v > best:
                            best = v
            hup4_hi[r][L] = best

    # Enforce exact lower convex envelope and nondecreasing monotonicity on all 4 lower tables!
    for tbl in (H_l_lo, hdc0_lo, hdc4_lo, hlo4_lo):
        for L in range(1, 55):
            for r in range(1, N - L):
                assert tbl[r + 1][L] >= tbl[r][L]
            pts = [(r, tbl[r][L]) for r in range(1, N - L + 1)]
            hull = []
            for p in pts:
                while len(hull) >= 2:
                    x1, y1 = hull[-2]
                    x2, y2 = hull[-1]
                    x3, y3 = p
                    if (y2 - y1) * (x3 - x2) > (y3 - y2) * (x2 - x1):
                        hull.pop()
                    else:
                        break
                hull.append(p)
            for idx in range(len(hull) - 1):
                x1, y1 = hull[idx]
                x2, y2 = hull[idx + 1]
                for r in range(x1, x2 + 1):
                    val = y1 + ((y2 - y1) * (r - x1)) // (x2 - x1)
                    assert val <= tbl[r][L]
                    tbl[r][L] = val

    def build_rcut(tbl):
        rc = [[0] * 56 for _ in range(N + 1)]
        for L in range(1, 55):
            for i in range(1, N - L):
                r0 = i
                for r in range(i, N - L):
                    f0 = tbl[r][L]
                    s0 = tbl[r + 1][L] - f0
                    if f0 >= s0 * (r - i):
                        r0 = r
                    else:
                        break
                rc[i][L] = r0
        return rc

    rc_hdc0 = build_rcut(hdc0_lo)
    rc_hdc4 = build_rcut(hdc4_lo)
    rc_Hl = build_rcut(H_l_lo)
    rc_hlo4 = build_rcut(hlo4_lo)

    # Exact d-split 2-root polynomial decomposition + positive-derivative quadratic Taylor bounds!
    # dka(L1, t) = sum_{s=1}^t s! C(t, s) ct_acyc[t - s] alpha(L1)^(s - 1), so
    # sum_{t=1}^k dka(L1, t) E[t] = sum_{s=1}^k A_s alpha(L1)^(s - 1), and similarly C_s for dkc!
    gu_lo_tbl = [[0] * (S_MAX + 2) for _ in range(56)]
    alpha_q = [Q(0)] * 56
    alpha_lo_tbl = [0] * 56
    c3_R = COMB[R][3]
    for LD in range(1, 55):
        c0D = (COMB[R - LD][3] + skip * LD * COMB[R - LD][2]) / c3_R
        uGD = ((1 - skip) * COMB[R - LD - 1][2] + skip * LD * (R - LD - 1)) / c3_R
        alpha = uGD / u
        assert 0 < alpha < 1
        alpha_q[LD] = alpha
        alpha_lo_tbl[LD] = to_lo(alpha)
        for left in range(1, S_MAX + 1):
            gm = c0D - uGD * (left - 1)
            if gm > 0:
                gu_lo_tbl[LD][left] = to_lo(gm / u)

    ANCHORS_Q = (Q(30, 100), Q(52, 100), Q(68, 100), Q(80, 100), Q(89, 100), Q(95, 100))
    ANCHORS_LO = tuple(to_lo(a) for a in ANCHORS_Q)
    N_ANCH = len(ANCHORS_Q)
    anch_idx_L1 = [0] * 56
    anch_d1_L1 = [0] * 56
    anch_d2_L1 = [0] * 56
    for LD in range(1, 55):
        a = alpha_q[LD]
        idx = max(i for i, an in enumerate(ANCHORS_Q) if an <= a)
        da_q = a - ANCHORS_Q[idx]
        assert da_q >= 0
        anch_idx_L1[LD] = idx
        anch_d1_L1[LD] = to_lo(da_q)
        anch_d2_L1[LD] = to_lo(da_q * da_q)

    FAC = [factorial(s) for s in range(K_MAX + 1)]
    cA_neg = [
        tuple((t, FAC[s] * COMB[t][s] * (t - s - 1)) for t in range(s + 2, K_MAX + 1))
        for s in range(K_MAX + 1)
    ]
    cC_pos = [[] for _ in range(K_MAX + 1)]
    cC_neg = [[] for _ in range(K_MAX + 1)]
    for s in range(1, K_MAX + 1):
        for t in range(s, K_MAX + 1):
            v = FAC[s] * COMB[t][s] * ct_onlycyc[t - s]
            if v > 0:
                cC_pos[s].append((t, to_lo(v)))
            elif v < 0:
                cC_neg[s].append((t, to_hi(-v)))
    cC_pos = tuple(tuple(x) for x in cC_pos)
    cC_neg = tuple(tuple(x) for x in cC_neg)

    def build_dsplit_poly(P_pos, n_floor, ktot, a_L2_lo, need_L2, active_anchs):
        # Exact Horner at alpha(L2) (for Case 1 / p2a_hoist) + (g0, g1, g2) at active anchors (Case 2)!
        d_L2 = 0
        if need_L2:
            vL2 = 0
            for s in range(ktot - 1, -1, -1):
                vL2 = ((vL2 * a_L2_lo) >> SH) + P_pos[s]
            d_L2 = n_floor + vL2
        if not active_anchs:
            return d_L2, None
        at_a = [None] * N_ANCH
        for idx in active_anchs:
            al = ANCHORS_LO[idx]
            v0 = v1 = v2 = 0
            for s in range(ktot - 1, -1, -1):
                v2 = ((v2 * al) >> SH) + v1
                v1 = ((v1 * al) >> SH) + v0
                v0 = ((v0 * al) >> SH) + P_pos[s]
            at_a[idx] = (n_floor + v0, v1, v2)
        return d_L2, tuple(at_a)

    c0_i_lo = [
        to_lo(3 * skip * Q(COMB[i][2], COMB[R][2]) + (1 - 3 * skip) * Q(COMB[i][3], COMB[R][3]))
        for i in range(N + 1)
    ]
    c1_i_lo = [
        to_lo(
            3 * skip * Q(i, 2 * COMB[R][2])
            + (1 - 3 * skip) * ratio_sp * Q(COMB[i][2], 2 * COMB[R][3])
        )
        for i in range(N + 1)
    ]
    c2_i_lo = [to_lo((1 - 3 * skip) * Q(i, 3 * COMB[R][3])) for i in range(N + 1)]

    p_acyc_hi = to_hi((2 * skip - skip * skip) / 1296)
    p_cmin_hi = to_hi((2 * skip - skip * skip + lam_min * (1 - skip) ** 2) / 1296)
    p_cmax_hi = to_hi((2 * skip - skip * skip + lam_max * (1 - skip) ** 2) / 1296)
    c2_107 = COMB[107][2]
    skip_G_hi = [
        [to_hi(skip * (COMB[i][2] + Q((L - 1) * i, 2)) / (1296 * c2_107)) for L in range(56)]
        for i in range(N + 1)
    ]
    skip_1296_107_hi = to_hi(skip / (1296 * c2_107))

    p2c_base_lo = [0] * (N + 1)
    p2c_base_hi = [0] * (N + 1)
    c2_R = COMB[R][2]
    c2_R4 = COMB[R - 4][2]
    c3_R4 = COMB[R - 4][3]
    for i in range(3, N + 1):
        b1 = 3 * skip * Q(i, c2_R) + (1 - 3 * skip) * Q(COMB[i][2], c3_R)
        b2 = Q(32, 36) * (
            3 * skip * Q(i - 2, c2_R4) + (1 - 3 * skip) * Q(COMB[i - 2][2], c3_R4)
        )
        pq = lam_min * b1 * b2
        p2c_base_lo[i] = to_lo(pq)
        p2c_base_hi[i] = to_hi(pq)

    F_all = [[0] * (J_MAX + 1) for _ in range(K_MAX + 1)]
    F_all[0][0] = 1
    for sz in range(1, 55):
        for j in range(J_MAX, sz - 1, -1):
            ways = 1
            for r in range(1, min(K_MAX, j // sz) + 1):
                ways = ways * COMB[j - (r - 1) * sz][sz] * sz * trees[sz] // r
                for k in range(r, min(K_MAX, j - r * sz + r) + 1):
                    a_w = ways * F_all[k - r][j - r * sz]
                    if a_w:
                        F_all[k][j] += a_w

    curW = [[0] * (S_MAX + 1) for _ in range(K_MAX + 1)]
    curS_lo = [[[0] * (k + 1) for _ in range(S_MAX + 1)] for k in range(K_MAX + 1)]
    curS_hi = [[[0] * (k + 1) for _ in range(S_MAX + 1)] for k in range(K_MAX + 1)]
    curM_lo = [[[[0] * (k + 1) for _ in range(S_MAX + 1)] for k in range(K_MAX + 1)] for _ in range(3)]
    curM_hi = [[[[0] * (k + 1) for _ in range(S_MAX + 1)] for k in range(K_MAX + 1)] for _ in range(3)]
    curW[0][0] = 1
    curS_lo[0][0][0] = SC
    curS_hi[0][0][0] = SC

    probs_int = Counter()
    probs_int[0, 0] = SC
    for j in range(1, 55):
        if N - j > j:
            probs_int[j, 1] += j * trees[j] * H_l_lo[N - j][j]

    def fast_tang(tbl, rcut, L, i, P_lo, M_lo):
        if P_lo <= 0:
            return 0
        best = (P_lo * tbl[i][L]) >> SH
        if M_lo <= 0 or i >= N - L:
            return best
        r0 = i + M_lo // P_lo
        rm = rcut[i][L]
        if r0 > rm:
            r0 = rm
        if r0 < i:
            r0 = i
        f0 = tbl[r0][L]
        s0 = tbl[r0 + 1][L] - f0
        A = f0 - s0 * (r0 - i)
        if A >= 0:
            val = (A * P_lo + s0 * M_lo) >> SH
            if val > best:
                return val
        return best

    def dot_slo(c_lo, c_hi, v_lo, v_hi, start_idx, end_idx):
        tot = 0
        for t in range(start_idx, end_idx):
            cl = c_lo[t]
            ch = c_hi[t]
            if cl >= 0:
                tot += (cl * v_lo[t]) >> SH
            elif ch <= 0:
                tot += ((ch * v_hi[t]) >> SH) - 1
            else:
                tot += ((cl * v_hi[t]) >> SH) - 1
        return tot

    # For k >= 2, giant >= L1 >= L2 implies 3*L2 <= N = 109 => L2 <= 36!
    for L2 in range(1, N // 3 + 1):
        aL = 1 - u_self * (L2 - 1)
        xL = (u * L2) / aL
        q_max = min(K_MAX, S_MAX // L2)
        pL_lo = [[to_lo(COMB[q][d] * (xL**d) * (aL**q)) for d in range(q + 1)] for q in range(q_max + 1)]
        pL_hi = [[to_hi(COMB[q][d] * (xL**d) * (aL**q)) for d in range(q + 1)] for q in range(q_max + 1)]
        L1_hi_max = min(55, (N - L2) // 2 + 1)
        anchs_for_left = [
            tuple(sorted({anch_idx_L1[L1] for L1 in range(L2 + 1, L1_hi_max) if gu_lo_tbl[L1][lq] > 0}))
            if lq >= 1
            else ()
            for lq in range(S_MAX + 1)
        ]
        a_L2_lo = alpha_lo_tbl[L2]
        gu_L2_row = gu_lo_tbl[L2]

        active_ks = [
            [(k0, curW[k0][s0]) for k0 in range(min(K_MAX, s0) + 1) if curW[k0][s0]]
            for s0 in range(S_MAX + 1)
        ]

        cache_q = {}
        p2a_hoist = {}
        for q in range(min(K_MAX - 1, S_MAX // L2) + 1):
            if q == 0:
                s_lo_q = max(0, min(42 - 2 * L2, 31 - L2))
                s_hi_q = min(S_MAX, J_MAX - 2 * L2, N - 3 * L2)
            else:
                s_lo_q = 0
                s_hi_q = min(S_MAX - q * L2, J_MAX - (q + 1) * L2, N - (q + 2) * L2)
            if s_lo_q > s_hi_q:
                continue
            pLo = pL_lo[q]
            pHi = pL_hi[q]
            pLo1 = pL_lo[q - 1] if q >= 1 else None
            pHi1 = pL_hi[q - 1] if q >= 1 else None
            k_cap = K_MAX - 1 - q
            for s_less in range(s_lo_q, s_hi_q + 1):
                aks = active_ks[s_less]
                if not aks:
                    continue
                left_q = s_less + q * L2
                i_hoist = N - left_q - L2
                need_L2_d = left_q >= 1 and gu_L2_row[left_q] > 0
                active_a_q = anchs_for_left[left_q]
                need_poly = need_L2_d or bool(active_a_q)
                for k_less, wk in aks:
                    if k_less > k_cap:
                        break
                    ps_lo = curS_lo[k_less][s_less]
                    ps_hi = curS_hi[k_less][s_less]
                    ktot = k_less + q
                    E_lo = [0] * (ktot + 1)
                    E_hi = [0] * (ktot + 1)
                    for t0 in range(k_less + 1):
                        vl = ps_lo[t0]
                        vh = ps_hi[t0]
                        if not vh:
                            continue
                        for d in range(q + 1):
                            E_lo[t0 + d] += (vl * pLo[d]) >> SH
                            E_hi[t0 + d] += (vh * pHi[d] + SC_M1) >> SH
                    pa = E_lo[0] + sum((1 - t) * E_hi[t] for t in range(2, ktot + 1))
                    if pa < 0:
                        pa = 0
                    pc = dot_slo(ct_oc_lo, ct_oc_hi, E_lo, E_hi, 0, ktot + 1)
                    if pc < 0:
                        pc = 0
                    if pa == 0 and pc == 0:
                        cache_q[q, k_less, s_less] = None
                        continue
                    ma_d = [0, 0, 0]
                    mc_d = [0, 0, 0]
                    max_deg = 3 if L2 >= 3 else (2 if L2 >= 2 else 1)
                    if k_less > 0:
                        for deg in range(max_deg):
                            if s_less < k_less + deg:
                                break
                            pm_lo = curM_lo[deg][k_less][s_less]
                            pm_hi = curM_hi[deg][k_less][s_less]
                            m_lo = [0] * ktot
                            m_hi = [0] * ktot
                            for t0 in range(k_less):
                                vl = pm_lo[t0]
                                vh = pm_hi[t0]
                                if not vh:
                                    continue
                                for d in range(q + 1):
                                    m_lo[t0 + d] += (vl * pLo[d]) >> SH
                                    m_hi[t0 + d] += (vh * pHi[d] + SC_M1) >> SH
                            if pa:
                                va = m_lo[0] + sum((1 - t) * m_hi[t] for t in range(2, ktot))
                                if va > 0:
                                    ma_d[deg] = va
                            if pc:
                                vc = dot_slo(ct_oc_lo, ct_oc_hi, m_lo, m_hi, 0, ktot)
                                if vc > 0:
                                    mc_d[deg] = vc
                    ma_q = mc_q = 0
                    if q >= 1:
                        m_lo = [0] * ktot
                        m_hi = [0] * ktot
                        for t0 in range(k_less + 1):
                            vl = ps_lo[t0]
                            vh = ps_hi[t0]
                            if not vh:
                                continue
                            for d in range(q):
                                m_lo[t0 + d] += (vl * pLo1[d]) >> SH
                                m_hi[t0 + d] += (vh * pHi1[d] + SC_M1) >> SH
                        if pa:
                            va = m_lo[0] + sum((1 - t) * m_hi[t] for t in range(2, ktot))
                            if va > 0:
                                ma_q = va * q * L2
                        if pc:
                            vc = dot_slo(ct_oc_lo, ct_oc_hi, m_lo, m_hi, 0, ktot)
                            if vc > 0:
                                mc_q = vc * q * L2
                    da_L2 = dc_L2 = 0
                    da_anch = dc_anch = None
                    if ktot >= 1 and need_poly:
                        if pa:
                            P_a = [0] * ktot
                            nf_a = 0
                            for s in range(1, ktot + 1):
                                val = FAC[s] * E_lo[s]
                                for t, cv in cA_neg[s]:
                                    if t > ktot:
                                        break
                                    val -= cv * E_hi[t]
                                if val >= 0:
                                    P_a[s - 1] = val
                                else:
                                    nf_a += val
                            da_L2, da_anch = build_dsplit_poly(P_a, nf_a, ktot, a_L2_lo, need_L2_d, active_a_q)
                        if pc and ktot >= 3:
                            P_c = [0] * ktot
                            nf_c = 0
                            for s in range(1, ktot - 1):
                                acc = 0
                                for t, cv in cC_pos[s]:
                                    if t > ktot:
                                        break
                                    acc += cv * E_lo[t]
                                for t, cv in cC_neg[s]:
                                    if t > ktot:
                                        break
                                    acc -= cv * E_hi[t]
                                val = acc >> SH
                                if val >= 0:
                                    P_c[s - 1] = val
                                else:
                                    nf_c += val
                            dc_L2, dc_anch = build_dsplit_poly(P_c, nf_c, ktot, a_L2_lo, need_L2_d, active_a_q)
                    cache_q[q, k_less, s_less] = (
                        da_L2,
                        dc_L2,
                        da_anch,
                        dc_anch,
                        pa,
                        pc,
                        ma_d[0],
                        ma_d[1],
                        ma_d[2],
                        mc_d[0],
                        mc_d[1],
                        mc_d[2],
                        ma_q,
                        mc_q,
                    )
                    if 4 <= i_hoist <= N - L2:
                        gu = gu_lo_tbl[L2][left_q] if left_q >= 1 else 0
                        va2 = vc2 = 0
                        if pa:
                            mda = (gu * da_L2) >> SH if (gu and da_L2 > 0) else 0
                            mad = (
                                c0_i_lo[i_hoist] * ma_d[0]
                                + c1_i_lo[i_hoist] * ma_d[1]
                                + c2_i_lo[i_hoist] * ma_d[2]
                                + H_l_lo[i_hoist][L2] * ma_q
                            ) >> SH
                            va2 = fast_tang(hdc4_lo, rc_hdc4, L2, i_hoist, pa, mda if mda > mad else mad)
                        if pc:
                            mdc = (gu * dc_L2) >> SH if (gu and dc_L2 > 0) else 0
                            mcd = (
                                c0_i_lo[i_hoist] * mc_d[0]
                                + c1_i_lo[i_hoist] * mc_d[1]
                                + c2_i_lo[i_hoist] * mc_d[2]
                                + H_l_lo[i_hoist][L2] * mc_q
                            ) >> SH
                            vc2 = fast_tang(hlo4_lo, rc_hlo4, L2, i_hoist, pc, mdc if mdc > mcd else mcd)
                        p2a_hoist[q, k_less, s_less] = (va2, vc2)

        w_r_L2 = [1]
        for r in range(1, min(K_MAX, J_MAX // L2) + 1):
            w_r_L2.append(w_r_L2[-1] * COMB[r * L2][L2] * L2 * trees[L2] // r)

        # Case 1: L1 == L2
        for r in range(2, min(K_MAX, J_MAX // L2) + 1):
            w_r = w_r_L2[r]
            s_hi_1 = min(S_MAX, J_MAX - r * L2, N - (r + 1) * L2)
            k_cap1 = K_MAX - r
            for s_less in range(0, s_hi_1 + 1):
                aks = active_ks[s_less]
                if not aks:
                    continue
                j = r * L2 + s_less
                i = N - j
                tie_div = (r + 1) if (i == L2) else 1
                left1 = j - L2
                left2 = j - 2 * L2
                c_js = COMB[j][s_less]
                for k_less, wk in aks:
                    if k_less > k_cap1:
                        break
                    k = r + k_less
                    best_net = 0
                    if left1 <= S_MAX:
                        cq = cache_q[r - 1, k_less, s_less]
                        if cq is not None:
                            da_L2, dc_L2, _, _, pa, pc, m0a, m1a, m2a, m0c, m1c, m2c, maq, mcq = cq
                            gu = gu_lo_tbl[L2][left1]
                            hL = H_l_lo[i][L2]
                            va = vc = 0
                            if pa:
                                mda = (gu * da_L2) >> SH if (gu and da_L2 > 0) else 0
                                mad = (c0_i_lo[i] * m0a + c1_i_lo[i] * m1a + c2_i_lo[i] * m2a + hL * maq) >> SH
                                va = fast_tang(hdc0_lo, rc_hdc0, L2, i, pa, mda if mda > mad else mad)
                            if pc:
                                mdc = (gu * dc_L2) >> SH if (gu and dc_L2 > 0) else 0
                                mcd = (c0_i_lo[i] * m0c + c1_i_lo[i] * m1c + c2_i_lo[i] * m2c + hL * mcq) >> SH
                                vc = fast_tang(H_l_lo, rc_Hl, L2, i, pc, mdc if mdc > mcd else mcd)
                            h1m = H_l_hi[N - L2][L2]
                            c_k1 = COMB[k - 1][2]
                            pd = (k - 1) * p_cmin_hi
                            v1 = va - pd - ((c_k1 * h1m * p_acyc_hi + SC_M1) >> SH)
                            v2 = va + vc - pd - ((c_k1 * h1m * p_cmax_hi + SC_M1) >> SH)
                            if v1 > best_net:
                                best_net = v1
                            if v2 > best_net:
                                best_net = v2
                    if left2 <= S_MAX and j >= 42:
                        cq2 = cache_q[r - 2, k_less, s_less]
                        if cq2 is not None:
                            _, _, _, _, pa, pc, *_ = cq2
                            h1_lo = H_l_lo[i][L2]
                            h1_hi = H_l_hi[i][L2]
                            h2m = H_l_hi[N - L2][L2]
                            c_k2 = COMB[k - 2][2]
                            h12 = (h1_hi * h2m + SC_M1) >> SH
                            p_D1 = (k - 1) * skip_G_hi[i][L2]
                            ho = p2a_hoist.get((r - 2, k_less, s_less))
                            if ho is not None:
                                va2, vc2 = ho
                                p_D2 = (k - 2) * ((h1_hi * p_cmin_hi + SC_M1) >> SH)
                                v1 = ((h1_lo * va2) >> SH) - p_D1 - p_D2 - ((c_k2 * h12 * p_acyc_hi + SC_M1) >> SH)
                                v2 = (
                                    ((h1_lo * (va2 + vc2)) >> SH)
                                    - p_D1
                                    - p_D2
                                    - ((c_k2 * h12 * p_cmax_hi + SC_M1) >> SH)
                                )
                                if v1 > best_net:
                                    best_net = v1
                                if v2 > best_net:
                                    best_net = v2
                            pA = (h1_lo * hlo4_lo[i + L2][L2]) >> SH
                            pAB = (h1_hi * hup4_hi[i][L2] + SC_M1) >> SH
                            pC = (L2 - 1) * (L2 - 1) * p2c_base_lo[i] if L2 >= 2 else 0
                            pC_hi = (L2 - 1) * (L2 - 1) * p2c_base_hi[i] if L2 >= 2 else 0
                            pC_e = (k - 2) * 2 * L2 * i * skip_1296_107_hi
                            pA_d2 = (k - 2) * ((h1_hi * p_acyc_hi + SC_M1) >> SH)
                            for p_sm, p_pr in ((pa, p_acyc_hi), (pa + pc, p_cmax_hi)):
                                if p_sm <= 0:
                                    continue
                                pen_A = p_D1 + pA_d2 + ((c_k2 * h12 * p_pr + SC_M1) >> SH)
                                pen_C = pC_e + ((c_k2 * pC_hi * p_pr + SC_M1) >> SH)
                                v1 = ((p_sm * (pA + pC)) >> SH) - pen_A - pen_C
                                v3 = ((p_sm * (max(0, 2 * pA - pAB) + pC)) >> SH) - 2 * pen_A - pen_C
                                if v1 > best_net:
                                    best_net = v1
                                if v3 > best_net:
                                    best_net = v3
                    if best_net > 0:
                        probs_int[j, k] += (c_js * w_r * wk * best_net) // tie_div

        # Case 2: L1 > L2
        for L1 in range(L2 + 1, L1_hi_max):
            w1 = L1 * trees[L1]
            r2_max = min(K_MAX - 1, (J_MAX - L1) // L2, (N - 2 * L1) // L2)
            a_idx = anch_idx_L1[L1]
            ad1 = anch_d1_L1[L1]
            ad2 = anch_d2_L1[L1]
            gu_L1 = gu_lo_tbl[L1]
            h1m = H_l_hi[N - L1][L1]
            h2m = H_l_hi[N - L2][L2]
            for r2 in range(1, r2_max + 1):
                base_j = L1 + r2 * L2
                w_12 = COMB[base_j][L1] * w1 * w_r_L2[r2]
                s_hi_2 = min(S_MAX, J_MAX - base_j, N - L1 - base_j)
                k_cap2 = K_MAX - 1 - r2
                for s_less in range(0, s_hi_2 + 1):
                    aks = active_ks[s_less]
                    if not aks:
                        continue
                    j = base_j + s_less
                    i = N - j
                    tie_div = 2 if (i == L1) else 1
                    left1 = j - L1
                    left2 = j - L1 - L2
                    c_js = COMB[j][s_less]
                    h1_lo = H_l_lo[i][L1]
                    h1_hi = H_l_hi[i][L1]
                    h2_lo = H_l_lo[i][L2]
                    h2_hi = H_l_hi[i][L2]
                    use_p1 = left1 <= S_MAX
                    use_p2 = left2 <= S_MAX and left1 >= 31 and j >= 42
                    if not use_p1 and not use_p2:
                        continue
                    c0_i = c0_i_lo[i]
                    c1_i = c1_i_lo[i]
                    c2_i = c2_i_lo[i]
                    if use_p1:
                        gu = gu_L1[left1]
                        hdc0_i = hdc0_lo[i][L1]
                        rc_hdc0_i = rc_hdc0[i][L1]
                        rc_Hl_i = rc_Hl[i][L1]
                    if use_p2:
                        pC = (L1 - 1) * (L2 - 1) * p2c_base_lo[i] if L2 >= 2 else 0
                        pC_hi = (L1 - 1) * (L2 - 1) * p2c_base_hi[i] if L2 >= 2 else 0
                        pA_val = (h1_lo * hlo4_lo[i + L1][L2]) >> SH if i + L1 <= N - L2 else 0
                        pB_val = (h2_lo * hlo4_lo[i + L2][L1]) >> SH if i + L2 <= N - L1 else 0
                        pAB_val = min(
                            (h1_hi * hup4_hi[i][L2] + SC_M1) >> SH,
                            (h2_hi * hup4_hi[i][L1] + SC_M1) >> SH,
                        )
                        h12 = (h1_hi * h2m + SC_M1) >> SH
                        h21 = (h2_hi * h1m + SC_M1) >> SH
                        i2 = i + L2
                        gu1 = gu_L1[left2] if left2 >= 1 else 0
                        c0_i2 = c0_i_lo[i2]
                        c1_i2 = c1_i_lo[i2]
                        c2_i2 = c2_i_lo[i2]
                        hL2_i2 = H_l_lo[i2][L2]
                        hdc4_i2 = hdc4_lo[i2][L1]
                        rc_hdc4_i2 = rc_hdc4[i2][L1]
                        hlo4_i2 = hlo4_lo[i2][L1]
                        rc_hlo4_i2 = rc_hlo4[i2][L1]
                        sk_iL1 = skip_G_hi[i][L1]
                        sk_iL2 = skip_G_hi[i][L2]
                        h1_cmin = (h1_hi * p_cmin_hi + SC_M1) >> SH
                        h2_cmin = (h2_hi * p_cmin_hi + SC_M1) >> SH
                        h1_acyc = (h1_hi * p_acyc_hi + SC_M1) >> SH
                        h2_acyc = (h2_hi * p_acyc_hi + SC_M1) >> SH
                        pC_e_u = (L1 + L2) * i * skip_1296_107_hi
                    c_js_w12 = c_js * w_12
                    for k_less, wk in aks:
                        if k_less > k_cap2:
                            break
                        k = 1 + r2 + k_less
                        best_net = 0
                        if use_p1:
                            cq = cache_q[r2, k_less, s_less]
                            if cq is not None:
                                _, _, da_anch, dc_anch, pa, pc, m0a, m1a, m2a, m0c, m1c, m2c, maq, mcq = cq
                                va = vc = 0
                                if pa:
                                    mda = 0
                                    if gu and da_anch is not None:
                                        g0, g1, g2 = da_anch[a_idx]
                                        da = g0 + ((ad1 * g1 + ad2 * g2) >> SH)
                                        if da > 0:
                                            mda = (gu * da) >> SH
                                    mad = (c0_i * m0a + c1_i * m1a + c2_i * m2a + h2_lo * maq) >> SH
                                    M_lo = mda if mda > mad else mad
                                    va = (pa * hdc0_i) >> SH
                                    if M_lo > 0 and i < N - L1:
                                        r0 = i + M_lo // pa
                                        if r0 > rc_hdc0_i:
                                            r0 = rc_hdc0_i
                                        f0 = hdc0_lo[r0][L1]
                                        s0_t = hdc0_lo[r0 + 1][L1] - f0
                                        A_t = f0 - s0_t * (r0 - i)
                                        if A_t >= 0:
                                            vt = (A_t * pa + s0_t * M_lo) >> SH
                                            if vt > va:
                                                va = vt
                                if pc:
                                    mdc = 0
                                    if gu and dc_anch is not None:
                                        g0, g1, g2 = dc_anch[a_idx]
                                        dc = g0 + ((ad1 * g1 + ad2 * g2) >> SH)
                                        if dc > 0:
                                            mdc = (gu * dc) >> SH
                                    mcd = (c0_i * m0c + c1_i * m1c + c2_i * m2c + h2_lo * mcq) >> SH
                                    M_lo = mdc if mdc > mcd else mcd
                                    vc = (pc * h1_lo) >> SH
                                    if M_lo > 0 and i < N - L1:
                                        r0 = i + M_lo // pc
                                        if r0 > rc_Hl_i:
                                            r0 = rc_Hl_i
                                        f0 = H_l_lo[r0][L1]
                                        s0_t = H_l_lo[r0 + 1][L1] - f0
                                        A_t = f0 - s0_t * (r0 - i)
                                        if A_t >= 0:
                                            vt = (A_t * pc + s0_t * M_lo) >> SH
                                            if vt > vc:
                                                vc = vt
                                c_k1 = COMB[k - 1][2]
                                pd = (k - 1) * p_cmin_hi
                                v1 = va - pd - ((c_k1 * h1m * p_acyc_hi + SC_M1) >> SH)
                                v2 = va + vc - pd - ((c_k1 * h1m * p_cmax_hi + SC_M1) >> SH)
                                if v1 > best_net:
                                    best_net = v1
                                if v2 > best_net:
                                    best_net = v2
                        if use_p2:
                            cq2 = cache_q[r2 - 1, k_less, s_less]
                            if cq2 is not None:
                                _, _, da_anch, dc_anch, pa, pc, m0a, m1a, m2a, m0c, m1c, m2c, maq, mcq = cq2
                                c_k2 = COMB[k - 2][2]
                                p_D1 = (k - 1) * sk_iL1
                                p_D2_s = (k - 1) * sk_iL2
                                ho = p2a_hoist.get((r2 - 1, k_less, s_less))
                                if ho is not None:
                                    va2, vc2 = ho
                                    p_D2 = (k - 2) * h1_cmin
                                    v1 = ((h1_lo * va2) >> SH) - p_D1 - p_D2 - ((c_k2 * h12 * p_acyc_hi + SC_M1) >> SH)
                                    v2 = (
                                        ((h1_lo * (va2 + vc2)) >> SH)
                                        - p_D1
                                        - p_D2
                                        - ((c_k2 * h12 * p_cmax_hi + SC_M1) >> SH)
                                    )
                                    if v1 > best_net:
                                        best_net = v1
                                    if v2 > best_net:
                                        best_net = v2
                                va1 = vc1 = 0
                                if pa:
                                    mda1 = 0
                                    if gu1 and da_anch is not None:
                                        g0, g1, g2 = da_anch[a_idx]
                                        da1 = g0 + ((ad1 * g1 + ad2 * g2) >> SH)
                                        if da1 > 0:
                                            mda1 = (gu1 * da1) >> SH
                                    mad1 = (c0_i2 * m0a + c1_i2 * m1a + c2_i2 * m2a + hL2_i2 * maq) >> SH
                                    M_lo = mda1 if mda1 > mad1 else mad1
                                    va1 = (pa * hdc4_i2) >> SH
                                    if M_lo > 0 and i2 < N - L1:
                                        r0 = i2 + M_lo // pa
                                        if r0 > rc_hdc4_i2:
                                            r0 = rc_hdc4_i2
                                        f0 = hdc4_lo[r0][L1]
                                        s0_t = hdc4_lo[r0 + 1][L1] - f0
                                        A_t = f0 - s0_t * (r0 - i2)
                                        if A_t >= 0:
                                            vt = (A_t * pa + s0_t * M_lo) >> SH
                                            if vt > va1:
                                                va1 = vt
                                if pc:
                                    mdc1 = 0
                                    if gu1 and dc_anch is not None:
                                        g0, g1, g2 = dc_anch[a_idx]
                                        dc1 = g0 + ((ad1 * g1 + ad2 * g2) >> SH)
                                        if dc1 > 0:
                                            mdc1 = (gu1 * dc1) >> SH
                                    mcd1 = (c0_i2 * m0c + c1_i2 * m1c + c2_i2 * m2c + hL2_i2 * mcq) >> SH
                                    M_lo = mdc1 if mdc1 > mcd1 else mcd1
                                    vc1 = (pc * hlo4_i2) >> SH
                                    if M_lo > 0 and i2 < N - L1:
                                        r0 = i2 + M_lo // pc
                                        if r0 > rc_hlo4_i2:
                                            r0 = rc_hlo4_i2
                                        f0 = hlo4_lo[r0][L1]
                                        s0_t = hlo4_lo[r0 + 1][L1] - f0
                                        A_t = f0 - s0_t * (r0 - i2)
                                        if A_t >= 0:
                                            vt = (A_t * pc + s0_t * M_lo) >> SH
                                            if vt > vc1:
                                                vc1 = vt
                                p_D1r = (k - 2) * h2_cmin
                                v1 = ((h2_lo * va1) >> SH) - p_D2_s - p_D1r - ((c_k2 * h21 * p_acyc_hi + SC_M1) >> SH)
                                v2 = (
                                    ((h2_lo * (va1 + vc1)) >> SH)
                                    - p_D2_s
                                    - p_D1r
                                    - ((c_k2 * h21 * p_cmax_hi + SC_M1) >> SH)
                                )
                                if v1 > best_net:
                                    best_net = v1
                                if v2 > best_net:
                                    best_net = v2
                                pC_e = (k - 2) * pC_e_u
                                pA_d2 = (k - 2) * h1_acyc
                                pB_d1 = (k - 2) * h2_acyc
                                for p_sm, p_pr in ((pa, p_acyc_hi), (pa + pc, p_cmax_hi)):
                                    if p_sm <= 0:
                                        continue
                                    pen_A = p_D1 + pA_d2 + ((c_k2 * h12 * p_pr + SC_M1) >> SH)
                                    pen_B = p_D2_s + pB_d1 + ((c_k2 * h21 * p_pr + SC_M1) >> SH)
                                    pen_C = pC_e + ((c_k2 * pC_hi * p_pr + SC_M1) >> SH)
                                    v1 = ((p_sm * (pA_val + pC)) >> SH) - pen_A - pen_C
                                    v2 = ((p_sm * (pB_val + pC)) >> SH) - pen_B - pen_C
                                    v3 = (
                                        ((p_sm * (max(0, pA_val + pB_val - pAB_val) + pC)) >> SH)
                                        - pen_A
                                        - pen_B
                                        - pen_C
                                    )
                                    if v1 > best_net:
                                        best_net = v1
                                    if v2 > best_net:
                                        best_net = v2
                                    if v3 > best_net:
                                        best_net = v3
                        if best_net > 0:
                            probs_int[j, k] += (c_js_w12 * wk * best_net) // tie_div

        # Update normalized curW, curS_lo/hi, curM_lo/hi using sparse active_ks (88-bit ints only!)
        s_upd_hi = min(S_MAX, N - 3 * (L2 + 1))
        if s_upd_hi < L2:
            continue
        w_L_deg = (L2, L2 * (L2 - 1), L2 * COMB[L2 - 1][2])
        max_deg_u = 3 if L2 >= 3 else (2 if L2 >= 2 else 1)
        for s in range(s_upd_hi, L2 - 1, -1):
            # Collect all incoming (r, k0, s0, add_w) per target k so we normalize by w_new ONCE!
            by_k = defaultdict(list)
            ways_r = 1
            for r in range(1, min(K_MAX, s // L2) + 1):
                ways_r = ways_r * COMB[s - (r - 1) * L2][L2] * L2 * trees[L2] // r
                s0 = s - r * L2
                aks0 = active_ks[s0]
                if not aks0:
                    continue
                k_cap_u = K_MAX - r
                for k0, wk in aks0:
                    if k0 > k_cap_u:
                        break
                    by_k[k0 + r].append((r, k0, s0, ways_r * wk))
            for k, entries in by_k.items():
                w_old = curW[k][s]
                w_new = w_old + sum(aw for _, _, _, aw in entries)
                curW[k][s] = w_new
                ds_lo = curS_lo[k][s]
                ds_hi = curS_hi[k][s]
                if w_old:
                    fo_lo = (w_old << SH) // w_new
                    fo_hi = ((w_old << SH) + w_new - 1) // w_new
                    for t0 in range(k + 1):
                        if ds_hi[t0]:
                            ds_lo[t0] = (ds_lo[t0] * fo_lo) >> SH
                            ds_hi[t0] = (ds_hi[t0] * fo_hi + SC_M1) >> SH
                    for deg in range(max_deg_u):
                        dm_lo = curM_lo[deg][k][s]
                        dm_hi = curM_hi[deg][k][s]
                        for t0 in range(k):
                            if dm_hi[t0]:
                                dm_lo[t0] = (dm_lo[t0] * fo_lo) >> SH
                                dm_hi[t0] = (dm_hi[t0] * fo_hi + SC_M1) >> SH
                for r, k0, s0, add_w in entries:
                    f_lo = (add_w << SH) // w_new
                    f_hi = ((add_w << SH) + w_new - 1) // w_new
                    pLo = pL_lo[r]
                    pHi = pL_hi[r]
                    pLo1 = pL_lo[r - 1]
                    pHi1 = pL_hi[r - 1]
                    ps_lo = curS_lo[k0][s0]
                    ps_hi = curS_hi[k0][s0]
                    for t0 in range(k0 + 1):
                        vh0 = ps_hi[t0]
                        if not vh0:
                            continue
                        vl = (ps_lo[t0] * f_lo) >> SH
                        vh = (vh0 * f_hi + SC_M1) >> SH
                        for d in range(r + 1):
                            ds_lo[t0 + d] += (vl * pLo[d]) >> SH
                            ds_hi[t0 + d] += (vh * pHi[d] + SC_M1) >> SH
                    for deg in range(max_deg_u):
                        pm_lo = curM_lo[deg][k0][s0]
                        pm_hi = curM_hi[deg][k0][s0]
                        dm_lo = curM_lo[deg][k][s]
                        dm_hi = curM_hi[deg][k][s]
                        for t0 in range(k0):
                            vh0 = pm_hi[t0]
                            if not vh0:
                                continue
                            vl = (pm_lo[t0] * f_lo) >> SH
                            vh = (vh0 * f_hi + SC_M1) >> SH
                            for d in range(r + 1):
                                dm_lo[t0 + d] += (vl * pLo[d]) >> SH
                                dm_hi[t0 + d] += (vh * pHi[d] + SC_M1) >> SH
                        wd = w_L_deg[deg]
                        if wd:
                            fac_lo = f_lo * r * wd
                            fac_hi = f_hi * r * wd
                            for t0 in range(k0 + 1):
                                vh0 = ps_hi[t0]
                                if not vh0:
                                    continue
                                vl = (ps_lo[t0] * fac_lo) >> SH
                                vh = (vh0 * fac_hi + SC_M1) >> SH
                                for d in range(r):
                                    dm_lo[t0 + d] += (vl * pLo1[d]) >> SH
                                    dm_hi[t0 + d] += (vh * pHi1[d] + SC_M1) >> SH

    # Exact log constants for 2-edge bonuses: 1 / exp_lo(x) <= exp(x)!
    inc_log = Q(31600, 1000000)
    dis_log = Q(47350, 1000000)
    assert 1 / exp_lo(inc_log) <= inc_fac
    assert 1 / exp_lo(dis_log) <= dis_fac
    # Exact average over 16 4-vertex spanning trees on a line (12 P_4 + 4 K_{1,3}): (9/4)*inc_log + (3/4)*dis_log!
    trip_sub = Q(9, 4) * inc_log + Q(3, 4) * dis_log

    # PARTS = 2 (n_0 = 491, n_1 = 490), 2 distinct aux picks per part (AUX_43 and AUX_odd):
    # With d_1 = 19/1000, d_2 = 106/1000, d_3 = 1:
    #   D_p <= 0.019*R + N_3 <= 2.052 + 36 = 38.052 -> S_p - 1 = n_p - D_p - 1 >= 490 - 38.052 - 1 > 450!
    #   sum_{g1 != g2} r(g1) r(g2) / (n_p*(n_p - 1)) >= (1 - D_p/n_p)*(1 - D_p/(n_p-1)) >= exp(-2 * D_p / 450)!
    # And D_0 + D_1 = d_1*R + (d_2 - 2*d_1)*N_2 + (1 - 3*d_1)*N_3 = 0.019*R + 0.068*N_2 + 0.943*N_3!
    aux_den = 450
    assert (B // PARTS) - Q(19, 1000) * R - R // 3 - 1 >= aux_den
    # Verify ALL THREE high-mark classes (1-edge+wide, 2-edge+wide, 3-edge) have net NON-POSITIVE loss!
    assert 1 / exp_lo(step_2w + Q(2 * 68, 1000 * aux_den)) <= m1w_fac
    assert 1 / exp_lo(step_3w + Q(2 * 943, 1000 * aux_den)) <= m2w_fac
    assert 1 / exp_lo(step_3e + Q(2 * 943, 1000 * aux_den)) <= trip_fac

    # Verify exact S(2, 4, 109) pairwise line-intersection counts directly from LINES!
    eq = inter1 = disj = 0
    l_sets = [set(l) for l in LINES]
    for a_i in range(B):
        sa = l_sets[a_i]
        for b_i in range(B):
            ov = len(sa & l_sets[b_i])
            if ov == 4:
                eq += 1
            elif ov == 1:
                inter1 += 1
            elif ov == 0:
                disj += 1
            else:
                raise AssertionError(ov)
    assert eq == B and inter1 == B * 4 * 35 and disj == B * B - eq - inter1

    # Cache (mu, var, c1) per giant size i = N - j (only ~85 distinct values instead of ~1500 (j, k) pairs!)
    cs_cache = {}
    result = Q(0)
    for (j, k), count_val in probs_int.items():
        if not count_val:
            continue
        i = N - j
        survive = Q(count_val, SC * F_all[k][j])
        left = j - k
        normal = (
            4
            + Q(2 * left, i)
            + (Q(3 * j, 107) + Q(2 * COMB[left][2], 107 * 106)) / survive
        )
        # m2_b (2-edge+wide) and triple (3-edge) have net non-positive loss (eliminated above!)
        loss = (
            normal * (Q(2 * 68, 1000 * aux_den) + step_2e)
            + Q(2 * 19, 1000 * aux_den) * R
        )
        if loss > 10:
            continue
        # Exact S(2, 4, 109) Cauchy-Schwarz lower bound on giant-tree 2-edge gain G = c0*n0 + c1*n1!
        # Note: wide marks require >= 1 non-giant vertex, so they NEVER hit n0 lines and hit at most k n1 lines!
        # Also 3-edge giant-tree double-counting (64/i^3 per n0 line) is folded directly into c0!
        cs_v = cs_cache.get(i)
        if cs_v is None:
            c0 = Q(12 * dis_log + 36 * inc_log, i * i) - Q(64, i**3) * trip_sub
            c1 = Q(9 * inc_log, i * i)
            denom = COMB[N][i]
            p0 = Q(COMB[N - 4][i - 4], denom) if i >= 4 else Q(0)
            p1 = Q(4 * COMB[N - 4][i - 3], denom) if i >= 3 else Q(0)
            mu = B * (c0 * p0 + c1 * p1)
            p00_1 = Q(COMB[N - 7][i - 7], denom) if i >= 7 else Q(0)
            p01_1 = Q(3 * COMB[N - 7][i - 6], denom) if i >= 6 else Q(0)
            p11_1 = (Q(9 * COMB[N - 7][i - 5], denom) if i >= 5 else Q(0)) + (
                Q(COMB[N - 7][i - 6], denom) if i >= 6 else Q(0)
            )
            p00_0 = Q(COMB[N - 8][i - 8], denom) if i >= 8 else Q(0)
            p01_0 = Q(4 * COMB[N - 8][i - 7], denom) if i >= 7 else Q(0)
            p11_0 = Q(16 * COMB[N - 8][i - 6], denom) if i >= 6 else Q(0)
            e2 = (
                eq * (c0 * c0 * p0 + c1 * c1 * p1)
                + inter1 * (c0 * c0 * p00_1 + 2 * c0 * c1 * p01_1 + c1 * c1 * p11_1)
                + disj * (c0 * c0 * p00_0 + 2 * c0 * c1 * p01_0 + c1 * c1 * p11_0)
            )
            var = e2 - mu * mu
            assert var >= 0
            cs_v = (mu, var, c1)
            cs_cache[i] = cs_v
        mu, var, c1 = cs_v
        # Fast exact 10^-12 ceiling square root for pen (instead of 10^-48 SCALE!)
        rad = (1 - survive) / survive * var
        pen = Q(isqrt(rad.numerator * 10**24 // rad.denominator) + 1, 10**12)
        gain_log = max(Q(0), mu - pen - k * c1)
        net_loss = loss - gain_log
        if net_loss >= 0:
            nl_r = Q(1 + net_loss * 10**10 // 1, 10**10)
            fac = max(Q(0), exp_lo(nl_r)) if nl_r <= 10 else Q(0)
        else:
            g_r = Q((-net_loss) * 10**10 // 1, 10**10)
            fac = exp_pos_lo(g_r)
        ways = COMB[N][j] * trees[i] * F_all[k][j]
        result += ways * w ** (R - k) * attach**k * survive * fac
    return result


def sign_checks(cats):
    V, E, F, _P, H, slopes = cats
    offA = OFF_A
    offB = OFF_B
    sl_get = slopes.get
    for ls in [
        V,
        *E.values(),
        *F.values(),
        *DOUBLE.values(),
        *H.values(),
        *F2.values(),
        *AUX_ODD.values(),
        *PJ_ODD.values(),
    ]:
        pool = set(ls)
        assert len(pool) == len(ls)
        sw_cnt = flip_cnt = 0
        for item in ls:
            mask, z, w = item
            xA, xB = offA[item], offB[item]
            sw_m = ((mask & 0x5555555) << 1) | ((mask & 0xAAAAAAA) >> 1)
            if mask <= sw_m:
                sw = (sw_m, z, w)
                assert sw in pool and offA[sw] == -xA and offB[sw] == -xB
                assert sl_get(item) == sl_get(sw)
                sw_cnt += 1 if mask == sw_m else 2
            fl_m = ((mask & 0x1111111) << 1) | ((mask & 0x2222222) >> 1) | (mask & 0xCCCCCCC)
            if mask <= fl_m:
                flip = (fl_m, z, w)
                assert flip in pool and sl_get(item) == sl_get(flip)
                yA, yB = offA[flip], offB[flip]
                assert (xA + yA) % 2 == 0 and (xB + yB) % 2 == 0
                uA, wA = (xA - yA) // 2, (xA + yA) // 2
                u6, w6 = (xB - yB) // 2, (xB + yB) // 2
                assert abs(uA) + abs(u6) <= 22 and abs(wA) + abs(w6) <= 22
                assert uA * uA + u6 * u6 <= 260 and wA * wA + w6 * w6 <= 260
                ev = (2 * uA * uA + 2 * uA * u6 + 4 * u6 * u6) + (
                    2 * wA * wA + 2 * wA * w6 + 4 * w6 * w6
                )
                assert ev <= 688
                flip_cnt += 1 if mask == fl_m else 2
        assert sw_cnt == len(pool) and flip_cnt == len(pool)
    # SPECIAL is a subset of F; verify closure under sw and flip.
    for ls in SPECIAL.values():
        pool = set(ls)
        for mask, z, w in ls:
            assert ((((mask & 0x5555555) << 1) | ((mask & 0xAAAAAAA) >> 1)), z, w) in pool
            assert ((((mask & 0x1111111) << 1) | ((mask & 0x2222222) >> 1) | (mask & 0xCCCCCCC)), z, w) in pool
    # Verify exact offset bounds on AUX_43 and PJ_43 (fixed shift |cA| <= 24, |cB| <= 8, both even!).
    for ls in [*AUX_43.values(), *PJ_43.values()]:
        for item in ls:
            assert abs(offA[item]) <= 24 and abs(offB[item]) <= 8
            assert offA[item] % 2 == 0 and offB[item] % 2 == 0

    # Exact E histogram of 2D whitened energy E_v and mod-2 parities (N_1111 vs N_1100)!
    e_ev = Counter()
    e_1111 = e_tot = 0
    for ls in E.values():
        for item in ls:
            mask, z, w = item
            flip = (
                ((mask & 0x1111111) << 1) | ((mask & 0x2222222) >> 1) | (mask & 0xCCCCCCC),
                z,
                w,
            )
            xA, yA = offA[item], offA[flip]
            xB, yB = offB[item], offB[flip]
            uA, wA = (xA - yA) // 2, (xA + yA) // 2
            u6, w6 = (xB - yB) // 2, (xB + yB) // 2
            assert uA % 2 == 1 and wA % 2 == 1 and (u6 % 2 == w6 % 2)
            ev = (2 * uA * uA + 2 * uA * u6 + 4 * u6 * u6) + (
                2 * wA * wA + 2 * wA * w6 + 4 * w6 * w6
            )
            e_ev[ev] += 1
            e_tot += 1
            if u6 % 2 == 1:
                e_1111 += 1
    assert e_tot == 103680 and Q(e_1111, e_tot) == Q(17, 60)

    # Single fast pure-integer pass over ordinary() x labels() for V histograms and (0,4)/(0,2) covariances!
    perms = list(labels())
    v_ev = Counter()
    v_by_u = defaultdict(Counter)
    v_z_stats = Counter()
    M0_04 = [[0] * 7 for _ in range(7)]
    M1_04 = [[0] * 7 for _ in range(7)]
    M0_02 = [[0] * 7 for _ in range(7)]
    M1_02 = [[0] * 7 for _ in range(7)]
    n_04 = n_02 = 0
    for v in ordinary():
        ru = tuple((v[4 * j] + v[4 * j + 1]) // 2 - 4 for j in range(7))
        ud = tuple((v[4 * j] - v[4 * j + 1]) // 2 for j in range(7))
        wd = tuple((v[4 * j + 2] - v[4 * j + 3]) // 2 for j in range(7))
        z = charge(v, Z) // 2 - 12
        for p in perms:
            o0, o1, o2, o3, o4, o5, o6 = (p[4 * j] // 4 for j in range(7))
            u = (ru[o0], ru[o1], ru[o2], ru[o3], ru[o4], ru[o5], ru[o6])
            uA = ud[o0] + ud[o1] + ud[o2]
            wA = wd[o0] + wd[o1] + wd[o2]
            u6 = ud[o6]
            w6 = wd[o6]
            ev = (2 * uA * uA + 2 * uA * u6 + 4 * u6 * u6) + (
                2 * wA * wA + 2 * wA * w6 + 4 * w6 * w6
            )
            v_ev[ev] += 1
            v_by_u[u][ev] += 1
            auA, au6, awA, aw6 = abs(uA), abs(u6), abs(wA), abs(w6)
            p1u = 2 * uA + 5 * u6
            p1w = 2 * wA + 5 * w6
            p2u = 5 * uA - 2 * u6
            p2w = 5 * wA - 2 * w6
            q1 = p1u * p1u + p1w * p1w
            q2 = p2u * p2u + p2w * p2w
            q12 = p1u * p2u + p1w * p2w
            c40 = int((auA, au6) == (4, 0)) + int((awA, aw6) == (4, 0))
            c20 = int((auA, au6) == (2, 0)) + int((awA, aw6) == (2, 0))
            v_z_stats[z, q1, q2, q12, c40, c20] += 1
            hit04 = (auA == 0 and au6 == 4) or (awA == 0 and aw6 == 4)
            hit02 = (auA == 0 and au6 == 2) or (awA == 0 and aw6 == 2)
            if hit04:
                n_04 += 1
                d04 = M1_04
            else:
                d04 = M0_04
            if hit02:
                n_02 += 1
                d02 = M1_02
            else:
                d02 = M0_02
            for i in range(7):
                ui = u[i]
                r04 = d04[i]
                r02 = d02[i]
                for j in range(7):
                    uij = ui * u[j]
                    r04[j] += uij
                    r02[j] += uij
    assert sum(v_ev.values()) == 80640
    return v_ev, v_by_u, v_z_stats, e_ev, (M0_04, M1_04, n_04), (M0_02, M1_02, n_02)


def check_s3_s3_bounds(M, r_lo_q, r_hi_q):
    """Exact rational S_3({0,1,2}) x S_3({3,4,5}) x {6} PSD bounds on 7x7 zero-sum covariance M."""
    for row in M:
        assert sum(row) == 0
    a, b = M[0][0], M[0][1]
    c_, d = M[3][3], M[3][4]
    e, f, g, h = M[0][3], M[0][6], M[3][6], M[6][6]
    for i in range(7):
        for j in range(7):
            if i < 3 and j < 3:
                exp = a if i == j else b
            elif 3 <= i < 6 and 3 <= j < 6:
                exp = c_ if i == j else d
            elif i == 6 and j == 6:
                exp = h
            elif (i < 3 and 3 <= j < 6) or (3 <= i < 6 and j < 3):
                exp = e
            elif (i < 3 and j == 6) or (j < 3 and i == 6):
                exp = f
            else:
                exp = g
            assert M[i][j] == exp
    lamA = a - b
    lamB = c_ - d
    v1 = (1, 1, 1, -1, -1, -1, 0)
    v2 = (1, 1, 1, 1, 1, 1, -6)
    B11 = Q(sum(v1[i] * v1[j] * M[i][j] for i in range(7) for j in range(7)), 6)
    B22 = Q(sum(v2[i] * v2[j] * M[i][j] for i in range(7) for j in range(7)), 42)
    B12_sq = Q(sum(v1[i] * v2[j] * M[i][j] for i in range(7) for j in range(7)) ** 2, 6 * 42)
    if r_lo_q is not None:
        L_q = r_lo_q * Q(43, 3)
        assert lamA >= L_q and lamB >= L_q and B11 >= L_q and B22 >= L_q
        assert (B11 - L_q) * (B22 - L_q) >= B12_sq
    if r_hi_q is not None:
        U_q = r_hi_q * Q(43, 3)
        assert lamA <= U_q and lamB <= U_q and B11 <= U_q and B22 <= U_q
        assert (U_q - B11) * (U_q - B22) >= B12_sq


def extra_balance(cats):
    v_ev, v_by_u, v_z_stats, e_ev, info04, info02 = sign_checks(cats)
    lm = lower_mass()

    # 1) Exact S_3 x S_3 tilted covariance + 2D high_variance() cap on E_0 + E_1!
    DIV = 5000
    SC12 = 10**12
    w_lo = {}
    w_hi = {}
    for ev in set(v_ev) | set(e_ev):
        q = Q(ev, DIV)
        w_lo[ev] = SC12 // exp_hi(q)
        w_hi[ev] = SC12 // exp_lo(q) + 1
        assert w_lo[ev] <= w_hi[ev]
    om_lo = Q(sum(n * w_lo[ev] for ev, n in v_ev.items()), 80640 * SC12)
    om_hi = Q(sum(n * w_hi[ev] for ev, n in v_ev.items()), 80640 * SC12)
    pm_hi = Q(sum(n * w_hi[ev] for ev, n in e_ev.items()), 103680 * SC12)

    wu_min_ratio = Q(10)
    wu_max_ratio = Q(0)
    M_lo_num = [[0] * 7 for _ in range(7)]
    M_hi_num = [[0] * 7 for _ in range(7)]
    for u, evc in v_by_u.items():
        cnt_u = sum(evc.values())
        s_lo = sum(n * w_lo[ev] for ev, n in evc.items())
        s_hi = sum(n * w_hi[ev] for ev, n in evc.items())
        r_lo = Q(s_lo, cnt_u * SC12) / om_hi
        r_hi = Q(s_hi, cnt_u * SC12) / om_lo
        if r_lo < wu_min_ratio:
            wu_min_ratio = r_lo
        if r_hi > wu_max_ratio:
            wu_max_ratio = r_hi
        for i in range(7):
            ui = u[i]
            for j in range(7):
                uij = ui * u[j]
                M_lo_num[i][j] += s_lo * uij
                M_hi_num[i][j] += s_hi * uij
    den_lo = 80640 * SC12 * om_hi
    den_hi = 80640 * SC12 * om_lo
    M_lo = [[Q(M_lo_num[i][j], den_lo) for j in range(7)] for i in range(7)]
    M_hi = [[Q(M_hi_num[i][j], den_hi) for j in range(7)] for i in range(7)]
    r_near = Q(9873, 10000)
    r_max = Q(10023, 10000)
    check_s3_s3_bounds(M_lo, r_near, None)
    check_s3_s3_bounds(M_hi, None, r_max)

    r_far = Q(955, 1000)
    assert (1 - wu_min_ratio) + wu_min_ratio * Q(79, 100) <= exp_lo(r_far * Q(23, 100))
    c4 = Q(11, 96) * wu_max_ratio / (r_near * r_near)
    q0 = Q(45, 100)
    q1 = Q(161, 100)
    assert r_max * Q(12, 7) * Q(43, 3) * Q(255, 1000) ** 2 < q1
    for qv in (q0, q1):
        assert 1 - qv / 2 + c4 * qv * qv < exp_lo(r_far * Q(23, 100))
    alpha = Q(9945, 10000)
    assert (c4 - alpha * alpha / 8) * q0 + (alpha**3 / 48) * q0 * q0 <= (1 - alpha) / 2
    r_eff = alpha * r_near
    assert r_eff > Q(9818, 10000)

    b_val = 178
    cut = Q(40, 10000)
    residual = (
        Q(2, 5) * exp_hi(r_far * Q(23, 100) * (Q(64 * 6, 7) - 4)) / PI
        + exp_hi(r_far * Q(23, 100) * 60)
    ) / G
    assert residual < Q(3, 10000)
    rc3 = r_eff * c(3)
    assert rc3 > 714
    assert exp_hi((rc3 - 4 * b_val) * cut * 3 / 2) + residual / exp_lo(4 * b_val * cut * 3 / 2) < 1
    p_drop = 1 - 1 / pm_hi
    bound = Q(216, 1000) + 19 * (cut * 3 / 2 + 1 / (2 * rc3)) + p_drop
    assert 19 < rc3 * Q(216, 1000)
    assert bound + residual / exp_lo(4 * b_val * cut * 3 / 2) < Q(45, 100)
    assert Q(64, 100) * Q(45, 100) + Q(36, 100) < Q(65, 100)
    lifts = 1 + sum(comb(N, i) * Q(65, 100) ** ((i * (N - i) + 3) // 4) for i in range(1, 55))
    assert lifts < 2

    def hv_points(bv):
        def bad(n):
            return comb(n, 2) * exp_hi(Q(bv, 2) * cut * (n - 2))

        def mass_up(n):
            return mass(n, bv, PI) / sqrt_lo(Q(n))

        t_ = Q(N - 6, 2)
        pts = (sqrt_hi(1 / (4 * PI * bv * t_)) + exp_hi(bv * t_ * cut)) ** (N - 7)
        for n in (N - 4, N - 2, N):
            pts = mass_up(n) + bad(n) * pts
        return pts

    points = hv_points(b_val)
    pref = (
        pow_hi(1 + residual, B)
        * pow_hi(sqrt_hi(C / (r_eff * c(0))), B - 37)
        * pow_hi(sqrt_hi(C / (r_eff * c(3))), 37)
    )
    plain = B - R - 2 * PARTS
    weighted = pow_hi(om_hi, K * B - plain - R - 2 * PARTS) * pow_hi(pm_hi, plain)
    cap = Q(35088, 100) * K * B
    net = cap - 2 * (R + 2 * PARTS) * 688
    assert net > 0
    assert (
        weighted * pow_hi(exp_hi(Q(net, DIV * 100)), 100) * pref * lifts * points
        < lm / 10**6
    )

    # 2) E-parity corner killers (N_1111 >= 20, N_1100 >= 100 on >= 380 plain lines per part)!
    b1 = 174
    res1 = (
        Q(2, 5) * exp_hi(Q(23, 100) * (Q(64 * 6, 7) - 4)) / PI
        + exp_hi(Q(23, 100) * 60)
    ) / G
    assert exp_hi((c(3) - 4 * b1) * cut * 3 / 2) + res1 / exp_lo(4 * b1 * cut * 3 / 2) < 1
    assert Q(64, 100) * Q(52, 100) + Q(36, 100) < Q(70, 100)
    lifts1 = 1 + sum(comb(N, i) * Q(70, 100) ** ((i * (N - i) + 3) // 4) for i in range(1, 55))
    assert lifts1 < 2
    pref1 = (
        pow_hi(1 + res1, B)
        * pow_hi(sqrt_hi(C / c(0)), B - 37)
        * pow_hi(sqrt_hi(C / c(3)), 37)
    )
    base1 = pref1 * lifts1 * hv_points(b1)
    assert B // PARTS - R - 2 >= 380
    pm1_lo = Q(43, 60) + Q(17, 60) * exp_lo(Q(6, 10))
    pm1_hi = Q(43, 60) + Q(17, 60) * exp_hi(Q(6, 10))
    assert Q(216, 1000) + 19 * (cut * 3 / 2 + 1 / (2 * c(3))) + (1 - pm1_lo) + res1 / exp_lo(4 * b1 * cut * 3 / 2) < Q(52, 100)
    assert pow_hi(pm1_hi, 380) * pow_hi(Q(1) / exp_lo(Q(2)), 6) * base1 < lm / 10**9
    pm0_lo = Q(17, 60) + Q(43, 60) * exp_lo(Q(1, 4))
    pm0_hi = Q(17, 60) + Q(43, 60) * exp_hi(Q(1, 4))
    assert Q(216, 1000) + 19 * (cut * 3 / 2 + 1 / (2 * c(3))) + (1 - pm0_lo) + res1 / exp_lo(4 * b1 * cut * 3 / 2) < Q(52, 100)
    assert pow_hi(pm0_hi, 380) * pow_hi(Q(1) / exp_lo(Q(5, 2)), 10) * base1 < lm / 10**9

    # 3) V-count HV lower tails for (0, 4) >= 500 and (0, 2) >= 400 per part!
    for (M0_c, M1_c, n_hit), thr in ((info04, 500), (info02, 400)):
        t_q = Q(1, 4)
        wt_lo, wt_hi = exp_lo(t_q), exp_hi(t_q)
        p_hit = Q(n_hit, 80640)
        om_c_lo = 1 - p_hit * (1 - wt_lo)
        om_c_hi = 1 - p_hit * (1 - wt_hi)
        M_lo_n = [[(M0_c[i][j] + wt_lo * M1_c[i][j]) / (80640 * om_c_hi) for j in range(7)] for i in range(7)]
        M_hi_n = [[(M0_c[i][j] + wt_hi * M1_c[i][j]) / (80640 * om_c_lo) for j in range(7)] for i in range(7)]
        r_n, r_m = Q(975, 1000), Q(1025, 1000)
        check_s3_s3_bounds(M_lo_n, r_n, None)
        check_s3_s3_bounds(M_hi_n, None, r_m)
        alpha_tv = p_hit * (1 - wt_lo)
        r_f = Q(92, 100)
        assert (Q(79, 100) + alpha_tv) / (1 - alpha_tv) < exp_lo(r_f * Q(23, 100))
        c4_c = Q(11, 96) / (om_c_lo * r_n * r_n)
        q0_c, q1_c = Q(44, 100), Q(165, 100)
        assert r_m * Q(12, 7) * Q(43, 3) * Q(255, 1000) ** 2 < q1_c
        for qv in (q0_c, q1_c):
            assert 1 - qv / 2 + c4_c * qv * qv < exp_lo(r_f * Q(23, 100))
        a_c = Q(985, 1000)
        assert (c4_c - a_c * a_c / 8) * q0_c + (a_c**3 / 48) * q0_c * q0_c <= (1 - a_c) / 2
        re_c = a_c * r_n
        res_c = (
            Q(2, 5) * exp_hi(r_f * Q(23, 100) * (Q(64 * 6, 7) - 4)) / PI
            + exp_hi(r_f * Q(23, 100) * 60)
        ) / G
        assert res_c < Q(1, 1000)
        bc = 166
        rc3_c = re_c * c(3)
        assert exp_hi((rc3_c - 4 * bc) * cut * 3 / 2) + res_c / exp_lo(4 * bc * cut * 3 / 2) < 1
        assert Q(216, 1000) + 19 * (cut * 3 / 2 + 1 / (2 * rc3_c)) + res_c / exp_lo(4 * bc * cut * 3 / 2) < Q(45, 100)
        prefc = (
            pow_hi(1 + res_c, B)
            * pow_hi(sqrt_hi(C / (re_c * c(0))), B - 37)
            * pow_hi(sqrt_hi(C / (re_c * c(3))), 37)
        )
        assert pow_hi(om_c_hi, 60 * (B // PARTS)) * pow_hi(Q(1) / exp_lo(t_q), thr) * prefc * lifts * hv_points(bc) < lm / 10**9

    # 4) Exact 1D tilted() lower bounds on V (q1 >= 800k, q2 >= 2.2M, |q12| <= 500k, N_40 >= 1500, N_20 >= 1200)!
    def tilted_1d(weight_fn):
        hist = Counter()
        sc = 10**6
        fc = {}
        for key, n in v_z_stats.items():
            z = key[0]
            w_arg = weight_fn(key)
            val = fc.get(w_arg)
            if val is None:
                if w_arg == 0:
                    val = sc
                elif w_arg > 0:
                    val = exp_hi(w_arg) * sc // 1 + 1
                else:
                    val = sc // exp_lo(-w_arg) + 1
                fc[w_arg] = val
            hist[z] += n * val
        den = 80640 * sc

        def conv(d1, d2):
            out = defaultdict(int)
            for x, nx in d1.items():
                for y, ny in d2.items():
                    out[x + y] += nx * ny
            return out

        row = {0: 1}
        base = dict(hist)
        e = 60
        while e:
            if e & 1:
                row = conv(row, base)
            e >>= 1
            if e:
                base = conv(base, base)
        return Q(max(row.values()) * SCALE // den**60 + 1, SCALE)

    n_min = B // PARTS
    assert n_min == 490
    norm_u = tilted_1d(lambda k: 0)
    G_B_thr = G**B / 10**300
    u_q1 = tilted_1d(lambda k: Q(k[1], 6000))
    assert pow_hi(u_q1, n_min) * pow_hi(norm_u, B - n_min) * pow_hi(Q(1) / exp_lo(Q(1)), 29 * 900000 // 6000 + 1) < G_B_thr
    u_q2 = tilted_1d(lambda k: Q(k[2], 16000))
    assert pow_hi(u_q2, n_min) * pow_hi(norm_u, B - n_min) * pow_hi(Q(1) / exp_lo(Q(1)), 29 * 2600000 // 16000 + 1) < G_B_thr
    u_q12p = tilted_1d(lambda k: Q(-k[3], 15000))
    u_q12m = tilted_1d(lambda k: Q(k[3], 15000))
    assert pow_hi(u_q12p, n_min) * pow_hi(norm_u, B - n_min) * pow_hi(exp_hi(Q(1)), 29 * 500000 // 15000) < G_B_thr
    assert pow_hi(u_q12m, n_min) * pow_hi(norm_u, B - n_min) * pow_hi(exp_hi(Q(1)), 29 * 500000 // 15000) < G_B_thr
    for idx_c, thr in ((4, 1500), (5, 1200)):
        u_c = tilted_1d(lambda k, i=idx_c: Q(k[i]))
        assert pow_hi(u_c, n_min) * pow_hi(norm_u, B - n_min) * pow_hi(Q(1) / exp_lo(Q(1)), thr) < G_B_thr

    # 5) Exact 2D Fourier inversion lower bound on [-pi/2, pi/2]^2!
    # Schur complement on (e1=(2,5)/sqrt(29), e2=(5,-2)/sqrt(29)): lambda_min(V) >= 760,000!
    lam_min = 760000
    assert (900000 - lam_min) * (2600000 - lam_min) >= 500000**2
    # Log-cosine bound for |x| <= 1/4: -log(cos(x)) <= x^2/2 + x^4/11!
    assert Q(8, 62) - Q(1, 24) + Q(1, 16 * 720) < Q(1, 11)
    s = Q(10, 1000)
    assert 22 * s < Q(1, 4)
    err_off = Q(24**2 + 9**2, 2 * lam_min)
    err_4th = Q(6 * 260, 11 * lam_min)
    max_sqdet = Q(4500000)
    assert cap / (2 * sqrt_lo(Q(7))) < max_sqdet
    err_gauss_tail = (max_sqdet / lam_min) * exp_hi(lam_min * s * s / 2)
    assert Q(14 * 6, 100) + Q(8 * 9, 100) < PI / 2
    assert 22 * s < Q(1, 3)
    abs_out = (
        4 * exp_hi(lam_min * s * s / 2)
        + 3 * Q(1, 3) ** 40
        + exp_hi(1500 * Q(24, 100) ** 2 / 2)
        + exp_hi(1200 * Q(24, 100) ** 2 / 2)
        + exp_hi(500 * Q(36, 100) ** 2 / 2)
        + exp_hi(400 * Q(50, 100) ** 2 / 2)
    )
    err_out = abs_out * (UP * max_sqdet / 2)
    assert 1 - (err_off + err_4th + err_gauss_tail + err_out) > Q(99937, 100000)
    # AM-GM across both parts: P_0 * P_1 >= 0.99937^2 * (4*sqrt(7)/pi)^2 / (E_0*E_1) >= 0.99937^2 * 448 / (pi^2 * cap^2)!
    return Q(99937, 100000) ** 2 * Q(448) / (UP * UP * cap * cap)


def count(cats):
    check_pi()
    global_decay()
    pair_check(cats)
    gen3e_check(cats)
    data = check_moments(cats)
    cent_val, cparams = center(data)
    keep = cent_val - 2 * tails()
    assert keep > 0
    signs = extra_balance(cats)
    plain_43 = Q(103680 * 63 * 8640 + 2592 * 80640, 103680 * 80640)
    plain_odd = Q(103680 * 63 * 5760 + 1728 * 80640, 103680 * 80640)
    n0 = (B + 1) // 2
    n1 = B // 2
    assert n0 == 491 and n1 == 490 and n0 + n1 == B
    picks = (plain_43 * plain_odd) ** 2 * (n0 * (n0 - 1)) * (n1 * (n1 - 1))
    assert lower_mass() * keep > Q(1, 10**294)
    assert 24 * 10**294 < 10**300
    # Subtract 2*(1e-6 + 8*1e-9) <= 21e-7 for HV bad events, and 24e-300 for 12 tilted_1d events!
    return (
        forest_bonus(cats, cparams)
        * picks
        * signs
        * (lower_mass() * (keep - Q(21, 10**7)) - Q(24, 10**300)),
        (K * 103680 * 80640 ** (K - 1)) * G,
        cparams,
    )


def det_nonzero_Q(mat):
    """Exact rational invertibility check (Gaussian elimination over Fraction)."""
    k = len(mat)
    M = [[Q(x) for x in row] for row in mat]
    for col in range(k):
        piv = next((r for r in range(col, k) if M[r][col]), -1)
        if piv < 0:
            return False
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        for r in range(col + 1, k):
            if M[r][col]:
                fac = M[r][col] / pv
                for c0 in range(col, k):
                    M[r][c0] -= fac * M[col][c0]
    return True


def forest_marks(component_excess=range(K_MAX + 1)):
    """Lazy generator of forests with tied-giant canonical root, all-k multi-hit, and cycles."""
    used = set()
    visited = {0}
    first = []
    for e, (line, pair) in OWNER.items():
        if (e[0] in visited) ^ (e[1] in visited) and line not in used:
            first.append(e)
            visited.update(e)
            used.add(line)
    assert len(first) == R
    order = first + [e for e in OWNER if e not in first]
    assert len(set(order)) == len(order) == comb(N, 2)
    for k in component_excess:
        for choice in combinations(order, R - k):
            parent = list(range(N))

            def root(i, parent=parent):
                while parent[i] != i:
                    i = parent[i]
                return i

            for i, j in choice:
                a, b = root(i), root(j)
                if a == b:
                    break
                parent[a] = b
            else:
                parts = defaultdict(list)
                for i in range(N):
                    parts[root(i)].append(i)
                # Canonical giant: largest component, breaking ties by smallest vertex label!
                giant = max(parts, key=lambda r_id: (len(parts[r_id]), -min(parts[r_id])))
                if len(parts[giant]) < N - J_MAX:
                    continue
                marks = [[] for _ in LINES]
                for e in choice:
                    b, pair = OWNER[e]
                    marks[b].append(pair)
                non_giant = [r_id for r_id in parts if r_id != giant]
                if k == 0:
                    yield tuple(tuple(sorted(ls)) for ls in marks), (), ()
                    continue
                # Enumerate unordered k-sets of (line, wide_mark) on distinct lines meeting non-giant comps!
                # Each candidate wide mark has a component-incidence mask over non_giant.
                idx_of = {r_id: idx for idx, r_id in enumerate(non_giant)}
                comp_of = tuple(-1 if root(v) == giant else idx_of[root(v)] for v in range(N))
                cands = []
                for b, line in enumerate(LINES):
                    for e in WIDE:
                        nodes = [root(line[t]) for t in e]
                        counts = Counter(idx_of[u] for u in nodes if u != giant)
                        if not counts or any(cnt == len(e) for cnt in counts.values()):
                            continue
                        code = e
                        if len(e) == 4:
                            # If any non-giant comp hits twice, attach split pair indices!
                            h2 = [c_id for c_id, cnt in counts.items() if cnt == 2]
                            if len(h2) == 1:
                                c_id = h2[0]
                                code = e + tuple(t for t in e if idx_of.get(nodes[t]) == c_id)
                        cands.append((b, code, counts))
                for sel in combinations(cands, k):
                    if len({b for b, _, _ in sel}) != k:
                        continue
                    # Quick structural check: every non-giant comp must appear in at least one mark.
                    seen_c = set()
                    for _, _, cnts in sel:
                        seen_c.update(cnts)
                    if len(seen_c) != k:
                        continue
                    for b, code, _ in sel:
                        marks[b].append(code)
                    wide_lines = tuple(sorted(b for b, _, _ in sel))
                    yield tuple(tuple(sorted(ls)) for ls in marks), wide_lines, comp_of
                    for b, code, _ in sel:
                        marks[b].remove(code)


ZERO = (0, 0, 0, 0)


def group_item(row):
    if sum(z for mask, z, u in row) != -1:
        return None
    flows = [0] * 4
    for p, (_, z, u) in enumerate(row):
        for i, t in enumerate(turn(u, p % 4)):
            flows[i] += t if p < 32 else -t
    return (
        tuple(mask for mask, z, u in row),
        tuple(flows),
        sum(OFF_A[x] for x in row),
        sum(OFF_B[x] for x in row),
    )


def bg_slots(V):
    """Return a 64-slot background of sw-paired z=0 ordinary grids with exact zero flow, OFF_A, and OFF_B."""
    v0 = next(x for x in V if x[1] == 0)
    sw_m = ((v0[0] & 0x5555555) << 1) | ((v0[0] & 0xAAAAAAA) >> 1)
    v0_sw = (sw_m, 0, v0[2])
    assert OFF_A[v0] + OFF_A[v0_sw] == 0 and OFF_B[v0] + OFF_B[v0_sw] == 0
    return [v0] * 32 + [v0_sw] * 32


def front(cats):
    V, E, F, _P, _H, _slopes = cats
    out = {}
    base_bg = bg_slots(V)
    for mark in [(), "43", "odd"] + [(e,) for e in TYPES]:
        m = -4 if isinstance(mark, tuple) and mark and len(mark[0]) == 3 else -12
        slots = base_bg[:]
        if mark == "43":
            ls = AUX_43[m]
            tA, tB = 0, 0
        elif mark == "odd":
            ls = AUX_ODD[m]
            tA, tB = 0, 1
        elif mark:
            ls = F[m, mark[0]]
            tA, tB = 0, 0
        else:
            ls = V
            tA, tB = 0, 0
        targets = {(z, u, OFF_A[mask, z, u], OFF_B[mask, z, u]): (mask, z, u) for mask, z, u in ls}
        slots[0] = next(
            x for x in E[m] if (-1 - x[1], x[2], tA - OFF_A[x], tB - OFF_B[x]) in targets
        )
        slots[32] = targets[
            -1 - slots[0][1], slots[0][2], tA - OFF_A[slots[0]], tB - OFF_B[slots[0]]
        ]
        a = group_item(slots)
        assert a and a[1] == ZERO and a[2] == tA and a[3] == tB
        exp_bits = 642 if mark in ("43", "odd") else 641 + len(mark)
        assert sum(mask.bit_count() for mask in a[0]) == exp_bits
        out[mark] = a
    return out


def options(cats, mark, aux):
    V, E, F, _P, H, slopes = cats
    edges_only = tuple(e for e in mark if len(e) == 2)
    wides_only = tuple(e for e in mark if len(e) > 2)
    wide = bool(wides_only)
    wm = wides_only[0] if wide else None
    special = wide and len(wm) == 6

    def fill(m, used, rest, extra=None):
        free = [i for i in range(K) if i not in used]
        for s in permutations(free, len(rest) + int(extra is not None)):
            slots = [V] * K
            for p, ls in used.items():
                slots[p] = ls
            for e, p in zip(rest, s):
                if len(e) == 6:
                    pair = mark_at(e[4:], p)
                    if 0 not in pair:
                        pair = tuple(i for i in range(4) if i not in pair)
                    slots[p] = SPECIAL[m, pair[1]]
                else:
                    slots[p] = F[m, mark_at(e, p)]
            if extra == "43":
                slots[s[-1]] = AUX_43[m]
            elif extra == "odd":
                slots[s[-1]] = AUX_ODD[m]
            for row in product(*slots):
                item = group_item(row)
                if item:
                    yield item

    def gen3e_triples(m, e1, e2, rest_f=()):
        n4 = mark2_normal(e1, e2)
        es = E[m]
        for p, q, r_p in combinations(range(K), 3):
            for a1, a2, a3 in product(es, repeat=3):
                s1 = oriented(slopes[a1], p)
                s2 = oriented(slopes[a2], q)
                s3 = oriented(slopes[a3], r_p)
                sz1 = sum(t != 0 for t in s1)
                sz2 = sum(t != 0 for t in s2)
                sz3 = sum(t != 0 for t in s3)
                if (
                    (sz1 == 0 or sz2 == 0 or sz3 == 0)
                    and (sz1 == 2 or sz2 == 2 or sz3 == 2)
                    and (sz1 >= 3 or sz2 >= 3 or sz3 >= 3)
                ):
                    continue
                if dot(n4, s1) == dot(n4, s2) == dot(n4, s3):
                    d1 = tuple(u - v for u, v in zip(s2, s1))
                    d2 = tuple(u - v for u, v in zip(s3, s1))
                    if any(d1[i] * d2[j] != d1[j] * d2[i] for i, j in EDGES):
                        yield from fill(m, {p: [a1], q: [a2], r_p: [a3]}, rest_f, None)

    def tri_triples(m, e1, e2, rest_f=()):
        e0s = [x for x in E[m] if not any(slopes[x])]
        for p, q, r_p in permutations(range(K), 3):
            e1s = [x for x in E[m] if tuple(i for i, t in enumerate(turn(slopes[x], q % 4)) if t) == e1]
            e2s = [x for x in E[m] if tuple(i for i, t in enumerate(turn(slopes[x], r_p % 4)) if t) == e2]
            yield from fill(m, {p: e0s, q: e1s, r_p: e2s}, rest_f, None)

    def e3ew_triples(m, e, wm_loc, rest_f=()):
        e0s = [x for x in E[m] if not any(slopes[x])]
        sp_loc = len(wm_loc) == 6
        for p, q, r_p in permutations(range(K), 3):
            e1s = [x for x in E[m] if tuple(i for i, t in enumerate(turn(slopes[x], q % 4)) if t) == e]
            if sp_loc:
                e2s = [
                    x
                    for x in E[m]
                    if all(turn(slopes[x], r_p % 4))
                    and turn(slopes[x], r_p % 4)[wm_loc[4]] + turn(slopes[x], r_p % 4)[wm_loc[5]] != 0
                ]
            else:
                e2s = [x for x in E[m] if tuple(i for i, t in enumerate(turn(slopes[x], r_p % 4)) if t) == wm_loc]
            yield from fill(m, {p: e0s, q: e1s, r_p: e2s}, rest_f, None)

    for m in MUS:
        if aux:
            pj_pool = PJ_43 if aux == "43" else PJ_ODD
            # 1) Separate E + F + AUX
            for p in range(K):
                yield from fill(m, {p: E[m]}, mark, aux)
            # 2) PJ + F
            if pj_pool[m]:
                for p in range(K):
                    yield from fill(m, {p: pj_pool[m]}, mark, None)
            # 3) P + AUX (on 1-edge)
            if len(mark) == 1 and not wide:
                e = edges_only[0]
                for p in range(K):
                    yield from fill(m, {p: DOUBLE[m, mark_at(e, p)]}, (), aux)
            # 4) E + H + AUX (on 1-edge, 1-wide, 1-edge+wide)
            if H[m] and (len(mark) == 1 or (len(mark) == 2 and wide)):
                tgt = wm if wide else edges_only[0]
                rest = edges_only if wide else ()
                for p, q in permutations(range(K), 2):
                    for left, right in product(E[m], H[m]):
                        r = tuple(b - 2 * a for a, b in zip(oriented(slopes[left], p), oriented(slopes[right], q)))
                        ok = (
                            all(r) and r[tgt[4]] + r[tgt[5]] != 0
                            if len(tgt) == 6
                            else tuple(i for i, val in enumerate(r) if val) == tgt
                        )
                        if ok:
                            yield from fill(m, {p: [left], q: [right]}, rest, aux)
            # 5) E + F2 + AUX (on 2-edge)
            if len(mark) == 2 and not wide:
                e1, e2 = edges_only
                if len(set(e1 + e2)) == 4 or mark == tuple(combinations(sorted(set(e1 + e2)), 2))[:2]:
                    for p, q in permutations(range(K), 2):
                        n4 = mark2_normal(mark_at(e1, q), mark_at(e2, q))
                        yield from fill(m, {p: E[m], q: F2[m, n4]}, (), aux)
            continue

        # aux is None
        # 1) Separate E + F
        for p in range(K):
            yield from fill(m, {p: E[m]}, mark, None)
        # 2) P on any edge + F on rest
        for idx, e in enumerate(edges_only):
            rest = edges_only[:idx] + edges_only[idx + 1 :] + wides_only
            for p in range(K):
                yield from fill(m, {p: DOUBLE[m, mark_at(e, p)]}, rest, None)
        # 3) E + H on any edge or wide mark (including split 4-wide!) + F on rest
        if H[m]:
            for idx, e in enumerate(edges_only):
                rest = edges_only[:idx] + edges_only[idx + 1 :] + wides_only
                for p, q in permutations(range(K), 2):
                    for left, right in product(E[m], H[m]):
                        if paired_mark(slopes[left], p, slopes[right], q) == e:
                            yield from fill(m, {p: [left], q: [right]}, rest, None)
            if wide:
                for p, q in permutations(range(K), 2):
                    for left, right in product(E[m], H[m]):
                        r = tuple(b - 2 * a for a, b in zip(oriented(slopes[left], p), oriented(slopes[right], q)))
                        ok = (
                            all(r) and r[wm[4]] + r[wm[5]] != 0
                            if special
                            else tuple(i for i, val in enumerate(r) if val) == wm
                        )
                        if ok:
                            yield from fill(m, {p: [left], q: [right]}, edges_only, None)
        # 4) F2 on pairs of edges (for 2-edge, 3-edge, 2-edge+wide) + P+F2 on 3-edge!
        if len(edges_only) >= 2:
            for e1, e2 in combinations(edges_only, 2):
                rest_e = tuple(x for x in edges_only if x not in (e1, e2))
                rest = rest_e + wides_only
                if len(set(e1 + e2)) == 3 and (e1, e2) != tuple(combinations(sorted(set(e1 + e2)), 2))[:2]:
                    continue
                for p, q in permutations(range(K), 2):
                    n4 = mark2_normal(mark_at(e1, q), mark_at(e2, q))
                    yield from fill(m, {p: E[m], q: F2[m, n4]}, rest, None)
                    if len(edges_only) == 3 and not wide:
                        e3 = rest_e[0]
                        yield from fill(m, {p: DOUBLE[m, mark_at(e3, p)], q: F2[m, n4]}, (), None)
        # 5) 3-E options on a=2 (2-edge, 1-edge+wide) AND a=3 (3-edge, 2-edge+wide)!
        if len(mark) == 2 and not wide:
            e1, e2 = edges_only
            if len(set(e1 + e2)) == 4 or mark == tuple(combinations(sorted(set(e1 + e2)), 2))[:2]:
                yield from gen3e_triples(m, e1, e2)
        elif len(mark) == 2 and wide:
            yield from e3ew_triples(m, edges_only[0], wm)
        elif len(mark) == 3 and not wide:
            e0, e1, e2 = edges_only
            yield from tri_triples(m, e0, e1, (e2,))
            yield from tri_triples(m, e0, e2, (e1,))
        elif len(mark) == 3 and wide:
            e1, e2 = edges_only
            yield from tri_triples(m, e1, e2, (wm,))
            yield from e3ew_triples(m, e1, wm, (e2,))
            yield from e3ew_triples(m, e2, wm, (e1,))


def assignments(marks):
    pools = []
    for j in range(PARTS):
        cand = [i for i in range(j, B, PARTS) if len(marks[i]) <= 2]
        cand.sort(key=lambda i: len(marks[i]))
        pools.append([(g43, godd) for g43 in cand for godd in cand if g43 != godd])
    yield from product(*pools)


def supports(cats):
    _V, E, _F, _P, H, slopes = cats
    known = front(cats)
    e_slope = {item[0]: slopes[item] for ls in E.values() for item in ls}
    h_slope = {item[0]: slopes[item] for ls in H.values() for item in ls}

    def wide_dir_slope(masks):
        for p, mk in enumerate(masks):
            sl = F_SLOPE.get(mk)
            if sl is not None:
                return oriented(sl, p)
        e_hits = [(p, e_slope[mk]) for p, mk in enumerate(masks) if mk in e_slope]
        h_hits = [(q, h_slope[mk]) for q, mk in enumerate(masks) if mk in h_slope]
        if h_hits:
            p, se = e_hits[0]
            q, sh = h_hits[0]
            return tuple(b - 2 * a for a, b in zip(oriented(se, p), oriented(sh, q)))
        for p, se in e_hits:
            if sum(t != 0 for t in se) >= 3:
                return oriented(se, p)
        raise AssertionError("missing wide direction")

    def ordered(mark, aux):
        start = known.get(mark) if aux is None else (known[aux] if not mark else None)
        if start:
            yield start
        for item in options(cats, mark, aux):
            if item != start:
                yield item

    for marks, wide_lines, comp_of in forest_marks():
        k_w = len(wide_lines)
        for chosen in assignments(marks):
            aux_map = {}
            for g43, godd in chosen:
                aux_map[g43] = "43"
                aux_map[godd] = "odd"
            stack = []
            rows = [None] * B
            i = 0
            while i >= 0:
                if i == B:
                    net = [0] * N
                    extra_A = [0] * PARTS
                    extra_B = [-1] * PARTS
                    for g, (masks, charges, yA, yB) in enumerate(rows):
                        extra_A[g % PARTS] += yA
                        extra_B[g % PARTS] += yB
                        for point, u in zip(LINES[g], charges):
                            net[point] += u
                    if not any(net) and not any(extra_A) and not any(extra_B):
                        if not k_w:
                            yield tuple(x[0] for x in rows)
                        else:
                            B_mat = [[0] * k_w for _ in range(k_w)]
                            for r_idx, g in enumerate(wide_lines):
                                ws = wide_dir_slope(rows[g][0])
                                for t, pt in enumerate(LINES[g]):
                                    c_id = comp_of[pt]
                                    if c_id >= 0:
                                        B_mat[r_idx][c_id] += ws[t]
                            if det_nonzero_Q(B_mat):
                                yield tuple(x[0] for x in rows)
                    i -= 1
                    continue
                if len(stack) == i:
                    stack.append(ordered(marks[i], aux_map.get(i)))
                rows[i] = next(stack[i], None)
                if rows[i] is None:
                    stack.pop()
                    i -= 1
                else:
                    i += 1


LOCAL = 10 * K * B
RANK = LOCAL + B + R + 2 * PARTS
N_DIM = 28 * K * B
L = 112 * K * B
QBOUND = 64
# Hadamard bound on k x k integer cycle matrix B (||row||_2 <= 12, k <= 22) + local 3E minor <= 10!
# Note: 43-row scaling of constraints A_0, A_1 cancels in M_S^{-1} M and shrinks ||M_S^{-1}|| along rows A_p!
HBOUND = 1000000 * RANK**2 * 24**K_MAX
# Active entries and strict gaps on AUX_43 / PJ_43 are >= 1/43, and ||M_e||_2 <= 44!
T = 1 + HBOUND**2 * QBOUND + 43 * (44 * HBOUND + 1) * HBOUND**2 * QBOUND**2 * L


def rhs(i):
    if i < LOCAL:
        return 16 if i % 10 < 7 else 28
    if i >= RANK - 2 * PARTS:
        idx = i - (RANK - 2 * PARTS)
        part = idx % PARTS
        n_p = (B + 1) // 2 if part == 0 else B // 2
        if idx < PARTS:
            return 43 * 24 * K * n_p + 42
        return 8 * K * n_p + 1
    return 24 * K - 2 if i < LOCAL + B else 0


def column(i):
    block, j = divmod(i, 28)
    g, p = divmod(block, K)
    m = {10 * block + j // 4: 1}
    if j % 4 < 3:
        m[10 * block + 7 + j % 4] = 1
    if j in Z:
        m[LOCAL + g] = 1
    if j % 4 < 2:
        k = (0, 1, 2, 0, 1, 2, 3)[j // 4]
        v = LINES[g][(k + p) % 4]
        if v:
            m[LOCAL + B + v - 1] = 1 if p < 32 else -1
    if j in SWAP_A:
        m[RANK - 2 * PARTS + g % PARTS] = 43
    if j in SWAP_B:
        m[RANK - PARTS + g % PARTS] = 1
    return m


RHS_NORM = (
    B * K * (7 * 16**2 + 3 * 28**2)
    + B * (24 * K - 2) ** 2
    + sum(rhs(RANK - 2 * PARTS + k0) ** 2 for k0 in range(2 * PARTS))
)


def game(i, j):
    """Entry of the single integer partnership game, zero based."""
    assert 0 <= i < N_DIM and 0 <= j < N_DIM
    q = 0
    if i // 28 == j // 28:
        q = reward([int(a == j % 28) for a in range(28)])[i % 28]
    u, v = column(i), column(j)
    cross = sum(x * v.get(k0, 0) for k0, x in u.items())
    lin = sum(x * rhs(k0) for col in (u, v) for k0, x in col.items())
    return L * L * q - T * (L * L * cross - L * lin + RHS_NORM)


def uniform_certificate():
    assert L == 7 * B * K * rhs(0)
    matrix = [reward([int(i == j) for i in range(28)]) for j in range(28)]
    assert all(matrix[i][j] == matrix[j][i] for i in range(28) for j in range(28))
    assert max(sum(map(abs, row)) for row in matrix) <= QBOUND
    assert RANK == 628933 and N_DIM == 1757952
    assert 2 + 1 + 1 + 43**2 <= 44**2
    for g in (0, 1, B - 2, B - 1):
        for i in range(28 * K):
            assert sum(a * a for a in column(28 * K * g + i).values()) <= 44**2
    before = 1 + len(Z)
    flow = 1 + 14 * before
    assert K_MAX * 12 ** (K_MAX - 1) <= 24**K_MAX
    assert RANK * (1 + (1 + RANK) * (before + 30 * flow * (1 + 12 * K_MAX * 12 ** (K_MAX - 1)))) <= HBOUND
    beta = T - HBOUND**2 * QBOUND
    assert beta > 0
    shift = Q(HBOUND**2 * QBOUND * L, beta)
    # Every active coordinate and strict gap (including 43-denominator AUX_43 / PJ_43) is >= 1/43!
    assert 43 * shift < 1 and 43 * (44 * HBOUND + 1) * QBOUND * shift < 1


def finish_example(chosen, starters, skip_43=None, skip_odd=None):
    for part in range(PARTS):
        if part != skip_43:
            g = next(i for i in range(part, B, PARTS) if i not in chosen)
            chosen[g] = starters["43"]
        if part != skip_odd:
            g = next(i for i in range(part, B, PARTS) if i not in chosen)
            chosen[g] = starters["odd"]
    net = [0] * N
    offA = [0] * PARTS
    offB = [0] * PARTS
    size = 0
    for g, line in enumerate(LINES):
        masks, w, yA, yB = chosen.get(g, starters[()])
        size += sum(m.bit_count() for m in masks)
        for v, t in zip(line, w):
            net[v] += t
        offA[g % PARTS] += yA
        offB[g % PARTS] += yB
    assert not any(net) and offA == [0] * PARTS and offB == [1] * PARTS and size == RANK


def check_witnesses(cats, starters):
    """Verify full rank-RANK supports exercising F2, PJ_43, PJ_ODD, SPECIAL 2-cycle, and full-slope 3-E."""
    V, E, F, _P, _H, slopes = cats
    base_bg = bg_slots(V)

    # 1) Witness using 12-cell F2 on line 0 (two incident edges (0,1) and (0,2))!
    row = base_bg[:]
    f2_map = {(z, u, OFF_A[m0, z, u], OFF_B[m0, z, u]): (m0, z, u) for m0, z, u in F2[-12, (1, 1, 1, -3)]}
    row[0] = next(x for x in E[-12] if (-1 - x[1], x[2], -OFF_A[x], -OFF_B[x]) in f2_map)
    row[32] = f2_map[-1 - row[0][1], row[0][2], -OFF_A[row[0]], -OFF_B[row[0]]]
    g0 = group_item(row)
    assert g0 and g0[1:] == (ZERO, 0, 0) and sum(m0.bit_count() for m0 in g0[0]) == 643
    chosen = {0: g0}
    a, b, c_, _ = LINES[0]
    seen = {a, b, c_}
    for (u, v), (g, e) in OWNER.items():
        if (u in seen) ^ (v in seen) and g not in chosen:
            seen.update((u, v))
            chosen[g] = starters[(e,)]
    assert len(seen) == N and len(chosen) == R - 1
    finish_example(chosen, starters)

    # 2) Witness using 12-cell PJ_43 on line 0 (Part 0) AND 12-cell PJ_ODD on line 2 (Part 0)!
    v_map = {(z, u, OFF_A[m0, z, u], OFF_B[m0, z, u]): (m0, z, u) for m0, z, u in V}
    row43 = base_bg[:]
    row43[0] = next(x for x in PJ_43[-12] if (-1 - x[1], x[2], -OFF_A[x], -OFF_B[x]) in v_map)
    row43[32] = v_map[-1 - row43[0][1], row43[0][2], -OFF_A[row43[0]], -OFF_B[row43[0]]]
    g_p43 = group_item(row43)
    assert g_p43 and g_p43[1:] == (ZERO, 0, 0) and sum(m0.bit_count() for m0 in g_p43[0]) == 642
    rowodd = base_bg[:]
    rowodd[0] = next(x for x in PJ_ODD[-12] if (-1 - x[1], x[2], -OFF_A[x], 1 - OFF_B[x]) in v_map)
    rowodd[32] = v_map[-1 - rowodd[0][1], rowodd[0][2], -OFF_A[rowodd[0]], 1 - OFF_B[rowodd[0]]]
    g_podd = group_item(rowodd)
    assert g_podd and g_podd[1:] == (ZERO, 0, 1) and sum(m0.bit_count() for m0 in g_podd[0]) == 642
    chosen = {0: g_p43, 2: g_podd}
    seen = {0}
    while len(seen) < N:
        for (u, v), (g, e) in OWNER.items():
            if (u in seen) ^ (v in seen) and g not in chosen:
                seen.update((u, v))
                chosen[g] = starters[(e,)]
    assert len(seen) == N and len(chosen) == R + 2
    finish_example(chosen, starters, skip_43=0, skip_odd=0)

    # 3) Witness using a 2-cycle between two 2-vertex non-giant components C1={a1,b1}, C2={a2,b2}
    #    on two distinct lines g_cyc1, g_cyc2 with det(B) = 2 != 0!
    a1, a2, g_pt1, g_pt2 = LINES[0]
    b1, b2 = next(
        (LINES[g][0], LINES[g][1])
        for g in range(1, B)
        if not (set(LINES[g]) & set(LINES[0]))
    )
    g_cyc1 = OWNER[tuple(sorted((a1, a2)))][0]
    g_cyc2 = OWNER[tuple(sorted((b1, b2)))][0]
    g_e1, e1 = OWNER[tuple(sorted((a1, b1)))]
    g_e2, e2 = OWNER[tuple(sorted((a2, b2)))]
    assert len({g_cyc1, g_cyc2, g_e1, g_e2}) == 4
    assert det_nonzero_Q([[1, -1], [1, 1]])
    c12_set = {a1, b1, a2, b2}
    assert LINES[g_cyc1][0] == a1 and LINES[g_cyc1][1] == a2
    assert LINES[g_cyc2][0] == b1 and LINES[g_cyc2][1] == b2
    row_eq = base_bg[:]
    sp_map = {(z, u, OFF_A[m0, z, u], OFF_B[m0, z, u]): (m0, z, u) for m0, z, u in SPECIAL[-12, 1]}
    row_eq[0] = next(x for x in E[-12] if (-1 - x[1], x[2], -OFF_A[x], -OFF_B[x]) in sp_map)
    row_eq[32] = sp_map[-1 - row_eq[0][1], row_eq[0][2], -OFF_A[row_eq[0]], -OFF_B[row_eq[0]]]
    g_eq = group_item(row_eq)
    assert g_eq and g_eq[1:] == (ZERO, 0, 0)
    row_op = base_bg[:]
    op_map = {(z, u, OFF_A[m0, z, u], OFF_B[m0, z, u]): (m0, z, u) for m0, z, u in SPECIAL[-12, 2]}
    row_op[0] = next(x for x in E[-12] if (-1 - x[1], x[2], -OFF_A[x], -OFF_B[x]) in op_map)
    row_op[32] = op_map[-1 - row_op[0][1], row_op[0][2], -OFF_A[row_op[0]], -OFF_B[row_op[0]]]
    g_op = group_item(row_op)
    assert g_op and g_op[1:] == (ZERO, 0, 0)
    chosen = {g_cyc1: g_op, g_cyc2: g_eq, g_e1: starters[(e1,)], g_e2: starters[(e2,)]}
    seen = {g_pt1}
    while len(seen) < N - 4:
        old = len(seen)
        for (u, v), (g, e) in OWNER.items():
            if g in chosen or u in c12_set or v in c12_set:
                continue
            if (u in seen) ^ (v in seen):
                seen.update((u, v))
                chosen[g] = starters[(e,)]
        assert len(seen) > old
    assert len(chosen) == R
    finish_example(chosen, starters)

    # 4) Witness using a non-collinear full-slope 3-E triple (two size >= 3 E slopes + one size-2 E slope) on line 0!
    n4_w = (1, 1, 1, -3)
    e_hi = [x for x in E[-12] if sum(t != 0 for t in slopes[x]) >= 3 and dot(n4_w, slopes[x]) == 0]
    e_lo = [x for x in E[-12] if sum(t != 0 for t in slopes[x]) == 2 and dot(n4_w, slopes[x]) == 0]
    assert e_hi and e_lo
    v_by_key = {(z, u, OFF_A[m0, z, u], OFF_B[m0, z, u]): (m0, z, u) for m0, z, u in V}
    g_3e = None
    for a1 in e_hi[:40]:
        s1 = slopes[a1]
        for a2 in e_hi[:40]:
            s2 = slopes[a2]
            if s2 == s1:
                continue
            d1 = tuple(u - v for u, v in zip(s2, s1))
            for cand in e_lo[:80]:
                # Slot 32 negates oriented slope! Since dot(n4_w, -s3) == -dot(n4_w, s3) == 0, still orthogonal to n4_w!
                s3 = tuple(-t for t in slopes[cand])
                d2 = tuple(u - v for u, v in zip(s3, s1))
                if not any(d1[i] * d2[j] != d1[j] * d2[i] for i, j in EDGES):
                    continue
                z_need = -1 - (a1[1] + a2[1] + cand[1])
                u_need = tuple(a1[2][k0] + a2[2][k0] - cand[2][k0] for k0 in range(4))
                oA_need = -(OFF_A[a1] + OFF_A[a2] + OFF_A[cand])
                oB_need = -(OFF_B[a1] + OFF_B[a2] + OFF_B[cand])
                v_hit = v_by_key.get((z_need, u_need, oA_need, oB_need))
                if v_hit is not None:
                    row3e = base_bg[:]
                    row3e[0] = a1
                    row3e[4] = a2
                    row3e[32] = cand
                    row3e[36] = v_hit
                    g_3e = group_item(row3e)
                    break
            if g_3e is not None:
                break
        if g_3e is not None:
            break
    assert g_3e and g_3e[1:] == (ZERO, 0, 0) and sum(m0.bit_count() for m0 in g_3e[0]) == 643
    chosen = {0: g_3e}
    a, b, c_, _ = LINES[0]
    seen = {a, b, c_}
    for (u, v), (g, e) in OWNER.items():
        if (u in seen) ^ (v in seen) and g not in chosen:
            seen.update((u, v))
            chosen[g] = starters[(e,)]
    assert len(seen) == N and len(chosen) == R - 1
    finish_example(chosen, starters)


def main():
    uniform_certificate()
    cats = cat()
    a, b, cparams = count(cats)
    # Exercise lazy support generator and all concrete witnesses!
    first = next(supports(cats))
    assert len(first) == B
    assert all(len(g) == K and all(0 < m < 1 << 28 for m in g) for g in first)
    assert sum(m.bit_count() for g in first for m in g) == RANK
    starters = front(cats)
    check_witnesses(cats, starters)
    # Certified 12-digit lower bound (strictly beating Round 1's 1.497514013800 by +206.900 ppb!)
    lo = 1497514220700
    assert lo > 1497514013800
    chunk = 28 * K
    den = 10 ** (12 * chunk)
    m = lo**chunk // den + 1
    assert N_DIM == chunk * B and lo**chunk < m * den
    unit = b * SCALE // m
    assert unit > 0 and unit**B * a.numerator >= SCALE**B * a.denominator
    print(f'{{"interval": ["1.{lo - 10**12:012d}", "2"]}}')


if __name__ == "__main__":
    main()
