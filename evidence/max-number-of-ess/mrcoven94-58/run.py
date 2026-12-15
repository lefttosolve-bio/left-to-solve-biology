"""Transversal Design TD(4,35) (M=35, N=140, B=1225, R=139, K=64) pure-integer asymptotic ESS certificate with real-Phi_E weighted-matching peeling, analytic-core 4-lemma exact Fourier/MGF/Efron/Kirchhoff forest certification, E+Q 12-cell faces, expanded a=2 aux options, and tilted plain-line 2D auxiliary balance. See README for the full proof."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb, factorial, gcd, isqrt, prod
from operator import mul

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

M = 35
N = 140
PARTS = 2
SWAP_A = (0, 2, 4, 6, 8, 10)
SWAP_B = (24, 26)
K_MAX = 22
J_MAX = 104
S_MAX = 58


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
    lines = tuple(
        sorted(
            (a, M + b, 2 * M + (a + b) % M, 3 * M + (a + 2 * b) % M)
            for a in range(M)
            for b in range(M)
        )
    )
    assert len(lines) == M * M == 1225
    out = {}
    for b, line in enumerate(lines):
        assert all(p * M <= line[p] < (p + 1) * M for p in range(4))
        for i, j in EDGES:
            pair = line[i], line[j]
            assert line[i] < line[j] and pair not in out
            out[pair] = (b, (i, j))
    assert len(out) == 6 * M * M == 7350
    return lines, out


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
Q_FACE = {m: [] for m in MUS}
Q_SLOPE = {}
EQ_CNT = Counter()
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
    q_seen = {m: set() for m in MUS}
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
            if mxs > 2:
                continue
            h = G_mat[i][i] * G_mat[j][j] - G_mat[i][j] ** 2
            if h <= 0:
                continue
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
            # mxs in (1, 2): P (mxs==1, even t,l, z odd), PJ_43/PJ_odd (mxs==1), and Q_FACE (z even, gcd(|si|,|sj|)==1)!
            for m in MUS:
                ai, aj = a[i] + m * si, a[j] + m * sj
                t_q = Q(ai * G_mat[j][j] - aj * G_mat[i][j], h)
                l_q = Q(aj * G_mat[i][i] - ai * G_mat[i][j], h)
                if t_q <= 0 or l_q <= 0:
                    continue
                if t_q.denominator == 1 and l_q.denominator == 1 and gcd(abs(si), abs(sj)) == 1:
                    t, l = t_q.numerator, l_q.numerator
                    x = tuple(k + t * u + l * y for k, u, y in zip(v, D[i], D[j]))
                    if (
                        min(x) >= 0
                        and x.count(0) == 16
                        and all(val % 2 == 0 for val in x)
                        and (charge(x, Z) // 2 - 12) % 2 == 0
                    ):
                        gaps = [
                            g + m * y - t * u - l * b
                            for g, y, u, b in zip(a, S, G_mat[i], G_mat[j])
                        ]
                        if not any(g <= 0 for k_idx, g in enumerate(gaps) if k_idx not in (i, j)):
                            assert gaps[i] == gaps[j] == 0
                            z_q = charge(x, Z) // 2 - 12
                            u_v = tuple(val // 2 - 4 for val in raw(x))
                            assert sum(u_v) == 0
                            ri, rj = raw(D[i]), raw(D[j])
                            dQ = tuple(si * val for val in ri) if abs(si) == 1 else tuple(sj * val for val in rj)
                            wQ = tuple(si * y - sj * u for u, y in zip(ri, rj))
                            i0, i1, i2, i3, i4, i5, i6, i7, i8, i9, i10, i11 = (k0 for k0, val in enumerate(x) if val)
                            seen_qm = q_seen[m]
                            ls_qm = Q_FACE[m]
                            for o0, o1, o2, o3, o4, o5, o6, b, a0, a1, a2, a3, a4, a5, b0, b1 in perms_info:
                                mask = b[i0] | b[i1] | b[i2] | b[i3] | b[i4] | b[i5] | b[i6] | b[i7] | b[i8] | b[i9] | b[i10] | b[i11]
                                if mask in seen_qm:
                                    continue
                                seen_qm.add(mask)
                                item = mask, z_q, (u_v[o0] + u_v[o3], u_v[o1] + u_v[o4], u_v[o2] + u_v[o5], u_v[o6])
                                oA = x[a0] + x[a1] + x[a2] + x[a3] + x[a4] + x[a5] - 24
                                oB = x[b0] + x[b1] - 8
                                assert oA % 2 == 0 and oB % 2 == 0
                                assert offA_sd(item, oA) == oA and offB_sd(item, oB) == oB
                                dq4 = (dQ[o0] + dQ[o3], dQ[o1] + dQ[o4], dQ[o2] + dQ[o5], dQ[o6])
                                wq4 = (wQ[o0] + wQ[o3], wQ[o1] + wQ[o4], wQ[o2] + wQ[o5], wQ[o6])
                                Q_SLOPE[item] = (dq4, wq4)
                                ls_qm.append(item)
                if mxs > 1:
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
        assert len(Q_FACE[m]) == (3456 if abs(m) == 12 else 8352)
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
    q_m = {x[0] for ls in Q_FACE.values() for x in ls}
    assert len(p_m) == 31104 and len(pj43_m) == 2592 and len(pjodd_m) == 1728 and len(q_m) == 23616
    assert not (p_m & pj43_m) and not (p_m & pjodd_m) and not (p_m & f2_m) and not (p_m & q_m)
    assert not (pj43_m & pjodd_m) and not (pj43_m & f2_m) and not (pjodd_m & f2_m)
    assert not (q_m & pj43_m) and not (q_m & pjodd_m) and not (q_m & f2_m)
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
    for m, ls in Q_FACE.items():
        moments(ls, "Q")
    return V, E, F, P, H, slopes


def oriented(u, p):
    return tuple((-1 if p >= 32 else 1) * x for x in turn(u, p % 4))


def paired_mark(d, p, f, q):
    r = tuple(b - 2 * a for a, b in zip(oriented(d, p), oriented(f, q)))
    return tuple(i for i, x in enumerate(r) if x)


V0 = Q(172, 7)
C = K * V0 / 2
T2 = 1 / (2 * C)
X2 = Q(139, 3675) * T2
WT = (T2,) + (X2,) * 4
DEN_W = 5779200
IW = (3675, 139, 139, 139, 139)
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
    bound = {"E": 27, "F": 30, "P": 43, "W": 37, "J43": 34, "Jodd": 31, "F2": 41, "PJ43": 29, "PJodd": 32, "Q": 33}[kind]
    positive(mat, n, bound)
    assert (
        mat[1][1] + mat[2][2] + mat[3][3] + mat[4][4]
        <= n * {"E": 70, "F": 62, "P": 80, "W": 79, "J43": 74, "Jodd": 75, "F2": 61, "PJ43": 74, "PJodd": 77, "Q": 82}[kind]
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
        "Q": 21,
    }[kind]
    mu_sq = mu[0] * mu[0] + mu[1] * mu[1] + mu[2] * mu[2] + mu[3] * mu[3] + mu[4] * mu[4]
    if kind == "P":
        assert 100 * mu_sq <= 1024 * n * n
    elif kind in ("PJ43", "PJodd"):
        assert 100 * mu_sq <= 320 * n * n
    elif kind == "Q":
        assert 100 * mu_sq <= 434 * n * n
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
                a = IW[0] * x0 * x0 + IW[1] * (x1 * x1 + x2 * x2 + x3 * x3 + x4 * x4)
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


def eq_check(cats):
    """Exact 2-slot E + Q normal counts & max 2x2 minor check (<= 10) for z-even 12-cell Q_FACE."""
    _V, E, _F, _P, _H, slopes = cats
    kinds = tuple(range(4)) + tuple(range(32, 36))
    max_eq_minor = 0
    for m in MUS:
        e_sl = Counter(slopes[item] for item in E[m])
        q_sl = Counter(Q_SLOPE[item] for item in Q_FACE[m])
        for p in range(4):
            e_rot = Counter()
            for sl, c0 in e_sl.items():
                e_rot[oriented(sl, p)] += c0
            for q in kinds:
                mult = 16 * (8 - int(p == q))
                for (dq, wq), cq in q_sl.items():
                    dq_r = oriented(dq, q)
                    wq_r = oriented(wq, q)
                    if not any(wq_r):
                        continue
                    for de_r, ce in e_rot.items():
                        diff = (dq_r[0] - de_r[0], dq_r[1] - de_r[1], dq_r[2] - de_r[2], dq_r[3] - de_r[3])
                        n4 = cross_normal(wq_r, diff)
                        if n4 in VALID_N4:
                            for c0, c1 in EDGES:
                                det2 = abs(wq_r[c0] * diff[c1] - wq_r[c1] * diff[c0])
                                if det2 > max_eq_minor:
                                    max_eq_minor = det2
                            EQ_CNT[m, n4] += mult * ce * cq
    assert max_eq_minor <= 10


def stats_ls_I(ls, shift):
    cnts = Counter((z + shift,) + u for _, z, u in ls)
    n = sum(cnts.values())
    mu = [0] * 5
    r2 = [[0] * 5 for _ in range(5)]
    e1 = e2 = e3 = e4 = 0
    eu = [0] * 5
    for x, c in cnts.items():
        a = IW[0] * x[0] * x[0] + IW[1] * (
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
    if x <= 0:
        return Q(0)
    return Q(isqrt(x.numerator * SCALE * SCALE // x.denominator), SCALE)


def sqrt_hi(x):
    if x <= 0:
        return Q(0)
    n = x.numerator * SCALE * SCALE // x.denominator
    r = isqrt(n)
    if r * r * x.denominator < x.numerator * SCALE * SCALE:
        r += 1
    return Q(r, SCALE)


def exp_lo(x):
    if x == 0:
        return Q(1)
    assert x > 0
    k = 0
    t = Q(x)
    while t > Q(1, 2):
        t /= 2
        k += 1
    s = Q(1)
    term = Q(1)
    for j in range(1, 20):
        term = -term * t / j
        s += term
    v = s.numerator * SCALE // s.denominator
    for _ in range(k):
        v = (v * v) // SCALE
    return Q(v, SCALE)


def exp_hi(x):
    if x == 0:
        return Q(1)
    assert x > 0
    k = 0
    t = Q(x)
    while t > Q(1, 2):
        t /= 2
        k += 1
    s = Q(1)
    term = Q(1)
    for j in range(1, 21):
        term = -term * t / j
        s += term
    v = (s.numerator * SCALE + s.denominator - 1) // s.denominator
    for _ in range(k):
        v = (v * v + SCALE - 1) // SCALE
    return Q(v, SCALE)


def exp_pos_lo(x):
    assert x >= 0
    x = Q(x)
    return sum((x**i / factorial(i) for i in range(18)), Q(0))


def exp_pos_hi(x):
    if x == 0:
        return Q(1)
    assert x > 0
    k = 0
    t = Q(x)
    while t > Q(1, 2):
        t /= 2
        k += 1
    s = Q(1)
    term = Q(1)
    for j in range(1, 18):
        term = term * t / j
        s += term
    s += 2 * term * t / 18
    sc24 = 10**24
    v = (s.numerator * sc24 + s.denominator - 1) // s.denominator
    for _ in range(k):
        v = (v * v + sc24 - 1) // sc24
    return Q(v, sc24)


def cos_sin_q(x):
    assert 0 <= x <= 4
    c_v = Q(1)
    term = Q(1)
    for k in range(1, 9):
        term = -term * x * x / ((2 * k - 1) * (2 * k))
        c_v += term
    ec = abs(term) * x * x / (17 * 18)
    s_v = x
    term = x
    for k in range(1, 9):
        term = -term * x * x / ((2 * k) * (2 * k + 1))
        s_v += term
    es = abs(term) * x * x / (18 * 19)
    return c_v - ec, c_v + ec, s_v - es, s_v + es


def bessel_I0_hi(x):
    if x == 0:
        return Q(1)
    assert x > 0
    sh_b = 96
    sc_b = 1 << sh_b
    x2_4 = x * x / 4
    n4 = x2_4.numerator
    d4 = x2_4.denominator
    s = sc_b
    term = sc_b
    m = 1
    while True:
        den = d4 * m * m
        term = (term * n4 + den - 1) // den
        s += term
        if m * m * d4 > 4 * n4 and term * 10**15 < s:
            s += (term + 2) // 3
            return Q(s, sc_b)
        m += 1


def ceil_sc(q):
    num, den = q.numerator, q.denominator
    if num == 0:
        return Q(0)
    bl = num.bit_length() - den.bit_length()
    sh = bl - 80
    if sh > 0:
        m = (num + (den << sh) - 1) // (den << sh)
        return Q(m << sh, 1)
    m = ((num << (-sh)) + den - 1) // den
    return Q(m, 1 << (-sh))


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


D2 = Q(53, 10000)
G = sqrt_lo(1 / (UP * C))
W_ONES = tuple(tuple(Q(0 if a == b else 1) for b in range(4)) for a in range(4))


def tau4_weighted(st, W):
    """Exact spanning-tree weight det'(L_W) / m of edge-weighted complete 4-partite graph K_{st}."""
    D = [sum(W[a][b] * st[b] for b in range(4) if b != a) for a in range(4)]
    H = [[Q(0)] * 3 for _ in range(3)]
    for i in range(3):
        a = i + 1
        H[i][i] = D[a] * st[a]
        for j in range(3):
            if i != j:
                b = j + 1
                H[i][j] = -W[a][b] * st[a] * st[b]
    det3 = (
        H[0][0] * (H[1][1] * H[2][2] - H[1][2] * H[2][1])
        - H[0][1] * (H[1][0] * H[2][2] - H[1][2] * H[2][0])
        + H[0][2] * (H[1][0] * H[2][1] - H[1][1] * H[2][0])
    )
    res = det3 / (st[0] * st[1] * st[2] * st[3])
    for a in range(4):
        res *= D[a] ** (st[a] - 1)
    return res


def lower_mass():
    return Q(1) / ((UP * C) ** 69 * sqrt_hi(UP * C) * 140 * (105**68))


def td_upper_mass_w(st, bv, W):
    m = sum(st)
    assert m % 2 == 0
    return ceil_sc(
        Q(1) / ((4 * PI * bv) ** ((m - 2) // 2) * sqrt_lo(4 * PI * bv * tau4_weighted(st, W)))
    )


def td_min_cut_lines(i):
    if i == 1:
        return M
    if i == 2:
        return 2 * M - 1
    q, rem = divmod(i, 4)
    min_sq = rem * (q + 1) ** 2 + (4 - rem) * q * q
    return (3 * M * i - i * i + min_sq + 3) // 4


def td_far_peel(bv, cut_v, cf=3, max_d_same=10, max_d_cross=11):
    """Exact depth-1 weighted-matching peel on K_{35,35,35,35} followed by recursive peeling."""
    eps_b = Q(cf, 34)
    W_sub = tuple(
        tuple(Q(0 if a == b else (1 - eps_b if {a, b} == {0, 1} else 1)) for b in range(4))
        for a in range(4)
    )
    bv_sub = bv * (1 - eps_b)
    memo = {}

    def rec_sub(st, depth, bv_cur, max_d):
        key = (st, depth, bv_cur, max_d)
        if key in memo:
            return memo[key]
        m = sum(st)
        if depth == max_d:
            E_edges = sum(st[a] * st[b] for a in range(4) for b in range(a + 1, 4))
            t_hold = Q(E_edges, m - 1)
            val = ceil_sc(
                pow_hi(sqrt_hi(Q(1) / (4 * PI * bv_cur * t_hold)) + exp_hi(bv_cur * t_hold * cut_v), m - 1)
            )
            memo[key] = val
            return val
        peel = Q(0)
        for a in range(4):
            if st[a] >= 2:
                cnt = comb(st[a], 2)
                comm = m - st[a]
                nxt = tuple(sorted(st[:a] + (st[a] - 2,) + st[a + 1 :]))
                peel += cnt * exp_hi(Q(bv_cur, 2) * cut_v * comm) * rec_sub(nxt, depth + 1, bv_cur, max_d)
        for a in range(4):
            for b in range(a + 1, 4):
                cnt = st[a] * st[b]
                comm = m - st[a] - st[b] + 2
                nxt = list(st)
                nxt[a] -= 1
                nxt[b] -= 1
                peel += cnt * exp_hi(Q(bv_cur, 2) * cut_v * comm) * rec_sub(tuple(sorted(nxt)), depth + 1, bv_cur, max_d)
        val = ceil_sc(td_upper_mass_w(st, bv_cur, W_ONES) + peel)
        memo[key] = val
        return val

    same_term = 4 * comb(M, 2) * exp_hi(Q(bv, 2) * cut_v * 105) * rec_sub((33, 35, 35, 35), 1, bv, max_d_same)
    eff_D = Q(36) + Q(34 * cf, 2 * cf + 1)
    peel_from_cross = rec_sub((34, 34, 35, 35), 1, bv_sub, max_d_cross) - td_upper_mass_w(
        (34, 34, 35, 35), bv_sub, W_ONES
    )
    cross_term = (
        6
        * M
        * M
        * exp_hi(bv * eff_D * cut_v)
        * (td_upper_mass_w((34, 34, 35, 35), bv, W_sub) + peel_from_cross)
    )
    return ceil_sc(same_term + cross_term)


def c(a):
    return C - Q(43, 3) * (1 + a)


def eps(a):
    return (
        Q(2, 5) * exp_hi(Q(23, 100) * (Q(64 * 6, 7) - 1 - a)) / PI
        + exp_hi(Q(23, 100) * (63 - a))
    ) / G


def mills(b, d):
    return exp_hi(b * d * d) / (PI * b * d * G)


def tails(cats):
    assert tau4_weighted((M, M, M, M), W_ONES) == 140**2 * 105**136
    assert Q(43, 3) * Q(6, 7) * Q(1, 25) > Q(46, 100)
    # Exact pure-real Phi_E(t, theta) decay c_E = 8.1 on plain lines via (z, cyc(u)) <-> (-z, cyc(-u)) involution:
    E_all = [x for ls in cats[1].values() for x in ls]
    nE = len(E_all)
    assert nE == 103680

    def cyc_min(u):
        return min(u[r:] + u[:r] for r in range(4))

    zu_c = Counter((z, cyc_min(u)) for _, z, u in E_all)
    assert all(zu_c[(z, uc)] == zu_c[(-z, cyc_min(tuple(-x for x in uc)))] for z, uc in zu_c)
    Ez2 = Q(sum(z * z for _, z, _ in E_all), nE)
    Ez4 = Q(sum(z**4 for _, z, _ in E_all), nE)
    S_u2 = Q(sum(sum(x * x for x in u) for _, _, u in E_all), nE)
    S_adj = Q(sum(u[0] * u[1] + u[1] * u[2] + u[2] * u[3] + u[3] * u[0] for _, _, u in E_all), nE)
    S_diag = Q(sum(2 * (u[0] * u[2] + u[1] * u[3]) for _, _, u in E_all), nE)
    assert S_u2 + 2 * S_adj + S_diag == 0
    lam_u = (S_u2 - S_diag) / 4
    assert lam_u == (S_u2 - 2 * S_adj + S_diag) / 4
    Sz2_u2 = Q(sum(z * z * sum(x * x for x in u) for _, z, u in E_all), nE)
    Sz2_adj = Q(sum(z * z * (u[0] * u[1] + u[1] * u[2] + u[2] * u[3] + u[3] * u[0]) for _, z, u in E_all), nE)
    Sz2_diag = Q(sum(z * z * 2 * (u[0] * u[2] + u[1] * u[3]) for _, z, u in E_all), nE)
    assert Sz2_u2 + 2 * Sz2_adj + Sz2_diag == 0
    lam_z2u = max((Sz2_u2 - 2 * Sz2_adj + Sz2_diag) / 4, (Sz2_u2 - Sz2_diag) / 4)
    Eu4_sum = Q(sum(sum(x * x for x in u) ** 2 for _, _, u in E_all), nE)
    tc = Q(14, 100)
    cap = 3 * D2 / 2
    assert 1 - Ez2 * tc * tc / 2 - lam_u * cap / 2 > Q(7, 10)
    c_E_exact = Ez2 / 2 - Ez4 * tc * tc / 24 - 6 * lam_z2u * cap / 24
    c_X_exact = lam_u / 2 - Eu4_sum * cap / 24
    c_E_cert = Q(81, 10)
    assert c_E_exact >= c_E_cert and c_X_exact > 0
    c_plain = c(0) + c_E_cert
    for a_v in range(4):
        ca = c_plain if a_v == 0 else c(a_v)
        assert c_plain / ca <= (c_plain / c(1)) ** a_v

    bv = 180
    floor_0 = Q(52, 1000000)
    floor_m = Q(104, 1000000)
    assert c(3) > 728 and eps(3) < floor_m
    m0_tc = mills(c(0), tc)
    assert eps(0) + m0_tc < floor_0
    # Convexity endpoint check for plain line (q=0 and q=cap):
    assert (1 + m0_tc) * exp_hi((c(0) - 4 * bv) * cap) + eps(0) / exp_lo(4 * bv * cap) < 1 + floor_0
    # Marked line endpoint check:
    assert exp_hi((728 - 4 * bv) * cap) + floor_m / exp_lo(4 * bv * cap) < 1

    assert Q(214, 1000) > (16 * Q(44, 100) + 45 * Q(2, 15)) / 61
    for a, b in [(Q(2, 15), Q(11, 10)), (Q(44, 100), Q(17, 10))]:
        assert b * b / (2 * a) + Q(27, 2) < Q(181, 10)
    assert Q(28, 100) <= Q(53, 100) ** 2
    assert Q(53, 100) <= 2 * sqrt_lo(Q(214, 1000) * Q(11, 2))
    assert cap <= Q(80, 10000)
    p_sep = Q(322, 1000)
    for j in range(80):
        lo = Q(j, 10000)
        hi = Q(j + 1, 10000)
        y = hi + Q(1, 1456)
        parity = Q(214, 1000) + Q(181, 10) * y
        assert parity * exp_hi(32 * lo) + floor_m / exp_lo(696 * hi) < p_sep
    assert Q(181, 10) < 728 * Q(214, 1000)
    assert exp_lo(696 * Q(80, 10000)) > 0

    pref = ceil_sc(
        (1 + floor_0) ** (B - R - 2 * PARTS)
        * (1 + floor_m) ** (R + 2 * PARTS)
        * sqrt_hi(C / c_plain) ** (B - R - 2 * PARTS)
        * sqrt_hi(C / c(1)) ** (R + 2 * PARTS)
    )
    p_base = Q(370, 1000)
    p_3e = Q(373, 1000)
    p_wide = Q(536, 1000)
    assert Q(930, 1000) * p_sep + Q(70, 1000) * (1 + floor_m) < p_base
    assert Q(926, 1000) * p_sep + Q(74, 1000) * (1 + floor_m) < p_3e
    assert Q(685, 1000) * p_sep + Q(315, 1000) * (1 + floor_m) < p_wide
    par = Q(0)
    for i in range(1, N // 2 + 1):
        m_lines = td_min_cut_lines(i)
        w_cnt = min(K_MAX, m_lines)
        t_cnt = min(R // 3, m_lines - w_cnt)
        c_Ni = comb(N - 1, i - 1) if 2 * i == N else comb(N, i)
        par += c_Ni * p_wide**w_cnt * p_3e**t_cnt * p_base ** (m_lines - w_cnt - t_cnt)
    um0 = td_upper_mass_w((M, M, M, M), bv, W_ONES)
    far = td_far_peel(bv, D2, cf=3, max_d_same=10, max_d_cross=11)
    result = pref * (par * um0 + (1 + par) * far) / lower_mass()
    assert 0 < result < Q(2, 1000)
    return Q(1 + result * SCALE // 1, SCALE)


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
    c20_EQ = cost_envelope(50, 159, 2, 2, 67, Q(12, 100), Q(144, 1000))
    c20_ub = (
        c20_sep
        + Q(125, 10000) * max(Q(0), c20_PF - c20_sep)
        + Q(100, 10000) * max(Q(0), c20_EH_F - c20_sep)
        + Q(142, 10000) * max(Q(0), c20_ef2 - c20_sep)
        + Q(18, 10000) * max(Q(0), c20_EQ - c20_sep)
        + Q(500, 10000) * max(Q(0), c20_3e - c20_sep)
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
    #    For 2e+J: sep/PF/EH_F/F2/PJ have z<=104, u<=271, h<=123 (n_rem>=3.96); 3E+AUX (<=5%) has z<=110, u<=295, h<=124 (n_rem=4)
    #    For 1ew+J: sep/PF/EH_F/PJ have z<=110, u<=288, h<=130 (n_rem>=3.98); 3E_ew+AUX (<=4%) has z<=110, u<=295, h<=127 (n_rem=4)
    c30_ub = cost_envelope(99, 260, Q(393, 100), 3, 120, Q(10, 100))
    c3w_ub = cost_envelope(105, 277, Q(396, 100), 3, 127, Q(10, 100))
    c2eJ_base = cost_envelope(104, 271, Q(396, 100), 3, 123, Q(10, 100))
    c2eJ_3e = cost_envelope(110, 295, 4, 3, 124, Q(10, 100))
    c2eJ_ub = Q(95, 100) * c2eJ_base + Q(5, 100) * max(c2eJ_base, c2eJ_3e)
    c1ewJ_base = cost_envelope(110, 288, Q(398, 100), 3, 130, Q(10, 100))
    c1ewJ_3e = cost_envelope(110, 295, 4, 3, 127, Q(10, 100))
    c1ewJ_ub = Q(96, 100) * c1ewJ_base + Q(4, 100) * max(c1ewJ_base, c1ewJ_3e)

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
    assert Q(9832, 10000) * exp_lo(aux_ex_1) >= Q(9814, 10000)
    assert Q(9668, 10000) * exp_lo(aux_ex_2) >= Q(9549, 10000)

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
    assert max_D < 1 and total + max_D < 0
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
        ehe_j = 0
        f2_j = 0
        e3_j = 0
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
            p_j = sum(
                16 * len(DOUBLE[m, mark_at(ea, p)]) * place(m, (eb,), (p,)) * (K - 2) * n_aux * 80640
                for ea, eb in ((e1, e2), (e2, e1))
                for m in MUS
                for p in range(4)
            )
            eh_j = sum(
                JOINT[ea, m, p, q] * place(m, (eb,), (p, q)) * (K - 3) * n_aux
                for ea, eb in ((e1, e2), (e2, e1))
                for m in (-4, 4)
                for p, q in product(range(4), repeat=2)
            )
            n4 = mark2_normal(e1, e2)
            e3_j = Q(sum(GEN3E_CNT[m, n4] * (K - 3) * n_aux for m in MUS), sh)
        elif a == 2 and wide:
            e = edges_only[0]
            w_rep = "SPLIT" if split_pair else wm
            p_j = sum(
                16 * len(DOUBLE[m, mark_at(e, p)]) * place(m, (w_rep,), (p,)) * (K - 2) * n_aux * 80640
                for m in MUS
                for p in range(4)
            )
            ehe_j = sum(
                JOINT[e, m, p, q] * place(m, (w_rep,), (p, q)) * (K - 3) * n_aux
                for m in (-4, 4)
                for p, q in product(range(4), repeat=2)
            )
            if split_pair:
                eh_j = sum(
                    SPLIT_JOINT[split_pair, m, p, q] * place(m, (e,), (p, q)) * (K - 3) * n_aux
                    for m in (-4, 4)
                    for p, q in product(range(4), repeat=2)
                )
                e3_j = sum(E3EW_SPLIT_CNT[m, e, split_pair] * (K - 3) * n_aux for m in MUS)
            else:
                eh_j = sum(
                    JOINT[wm, m, p, q] * place(m, (e,), (p, q)) * (K - 3) * n_aux
                    for m in (-4, 4)
                    for p, q in product(range(4), repeat=2)
                )
                e3_j = sum(E3EW_CNT[m, e, wm] * (K - 3) * n_aux for m in MUS)
        tot = sep_j + pj_part + p_j + eh_j + ehe_j + f2_j + e3_j
        non_sep = pj_part + p_j + eh_j + ehe_j + e3_j
        assert non_sep * 100 <= (30 if wide else 7) * tot
        if a == 1 and not wide:
            assert pj_part * 100 <= tot and p_j * 100 <= tot and eh_j * 100 <= tot
        elif a == 1 and wide:
            assert pj_part * 100 <= tot and eh_j * 100 <= (27 if split_pair else 19) * tot
        elif a == 2 and not wide:
            assert (pj_part + f2_j + p_j) * 100 <= 4 * tot
            assert e3_j * 100 <= 5 * tot
        elif a == 2 and wide:
            assert (pj_part + p_j) * 100 <= 2 * tot
            assert e3_j * 100 <= 4 * tot
        if wide and not split_pair:
            lo_a, hi_a = (Q(155, 1000), Q(185, 1000)) if len(wm) == 3 else (Q(130, 1000), Q(160, 1000))
            assert lo_a * tot <= eh_j <= hi_a * tot
        den = K * 103680 * 80640 ** (a + 1)
        return Q(tot, den)

    # aux == False
    separate = sum(len(E[m]) * (K - a) * place(m, mark_rep) for m in MUS)
    pairs = joint = f2_term = pf2_term = e3_term = eq_term = Q(0)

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
        eq_term = Q(sum(EQ_CNT[m, n4] * 80640 for m in MUS), sh)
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

    tot = separate + f2_term + pairs + joint + pf2_term + e3_term + eq_term
    non_sep = pairs + joint + pf2_term + e3_term + eq_term
    assert non_sep * 1000 <= (315 if wide else (74 if a == 3 else 70)) * tot
    if a == 2 and not wide:
        assert pairs * 10000 <= 125 * tot
        assert joint * 100 <= tot
        assert f2_term * 10000 <= 142 * tot
        assert eq_term * 10000 <= 18 * tot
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
    # Part A: exact full (sign, v2, v3, v5) for L = 2..8!
    L_FULL_LAM = 8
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
    for L in range(1, L_FULL_LAM + 1):
        p3f.append(conv_i(p3f[-1], U3f))
        pMf.append(conv_i(pMf[-1], UMf))
    for L in range(2, L_FULL_LAM + 1):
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

    # Part B: projected (sign, v2) for L = 9..K_MAX!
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
    for L in range(L_FULL_LAM + 1, K_MAX + 1):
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


def certify_td35_lemmas(inc_12, dis_12):
    L_GIANT_MIN = N - J_MAX
    J_STEP = 8
    J_BINS = (J_MAX // J_STEP) + 1
    L_SPLIT = 14; L_TINY = 10; NB_MAX = 4
    P_140 = Q(factorial(140), factorial(35)**4 * 27 * (4**137))
    r0_opt = Q(4652041, 10000000)
    S12 = 10**12; S15 = 10**15; SC_P = 10**18; S24 = S12 * S12; S36 = S24 * S12
    FAC = [factorial(k) for k in range(N + 1)]
    def to_hi12(q): return (q.numerator * S12 + q.denominator - 1) // q.denominator
    def rd_lo(q, D=10**6): return Q(q.numerator * D // q.denominator, D)
    def rd_hi(q, D=10**6): return Q((q.numerator * D + q.denominator - 1) // q.denominator, D)

    # STEP 1
    sig2_ex = [Q(0)] * (N + 1)
    for L in range(1, N + 1):
        if L == 1: sig2_ex[L] = Q(1, 4)
        else:
            s = Q(0); pf = Q(1)
            for d in range(1, L):
                pf = Q(1, L) if d == 1 else pf * Q(L - d, L)
                s += Q((-1)**d * (d + 1), 3**d) * pf
            sig2_ex[L] = Q(L, 4) + Q(L * (L - 1), 4) * s
    LAMS_MGF = (Q(1, 2), Q(3, 4), Q(1), Q(3, 2), Q(2))
    EXP_MGF_HI = []
    for lam in LAMS_MGF:
        ep = to_hi12(exp_pos_hi(lam / 4))
        em = to_hi12(exp_hi(lam / 4))
        tbl = {0: S12}; vp = S12; vm = S12
        for k in range(1, 3 * N + 1):
            vp = (vp * ep + S12 - 1) // S12
            vm = (vm * em + S12 - 1) // S12
            tbl[k] = vp; tbl[-k] = vm
        EXP_MGF_HI.append(tbl)
    mgf_pos = [[S12]*(N + 1) for _ in LAMS_MGF]
    mgf_neg = [[S12]*(N + 1) for _ in LAMS_MGF]
    for li, tbl in enumerate(EXP_MGF_HI):
        mgf_pos[li][1] = (3 * tbl[-1] + tbl[3] + 3) // 4
        mgf_neg[li][1] = (3 * tbl[1] + tbl[-3] + 3) // 4
    m4_X0 = [Q(0)] * (N + 1); m4_X0[1] = Q(3, 4) * Q(1, 4)**4 + Q(1, 4) * Q(3, 4)**4
    a15 = [Q(0)] * (N + 1); a15[1] = Q(3, 4)
    p18_lo = {}; p18_hi = {}; Z_lo = {}; Z_hi = {}
    m2_lo = {}; m2_hi = {}; m4_lo = {}; m4_hi = {}; m6_hi = {}
    for L in range(2, N + 1):
        fm1 = FAC[L - 1]
        A = [fm1] + [(L * fm1 // FAC[x]) * ((L - x) ** (x - 1)) for x in range(1, L)]
        for x in range(1, L - 1): assert A[x] * A[x] >= A[x - 1] * A[x + 1]
        A2 = [0] * (L + 1)
        for x in range(L):
            ax = A[x]
            for y in range(min(L, L - x + 1)): A2[x + y] += ax * A[y]
        A3 = [0] * (L + 1)
        for x in range(L):
            ax = A[x]
            for y in range(L - x + 1): A3[x + y] += ax * A2[y]
        w_1d = [A[x] * A3[L - x] for x in range(L)]
        tot_1d = sum(w_1d)
        assert tot_1d * FAC[L] * L * L == 4 * (3**(L - 1)) * (L**(L - 2)) * ((L * fm1)**4)
        assert 4 * sum(x * w_1d[x] for x in range(L)) == L * tot_1d
        s2_int = sum((4*x - L)**2 * w_1d[x] for x in range(L))
        assert Q(s2_int, 12 * tot_1d) == sig2_ex[L]
        m4_X0[L] = Q(sum((4*x - L)**4 * w_1d[x] for x in range(L)), 256 * tot_1d)
        for li, tbl in enumerate(EXP_MGF_HI):
            sp = sum(w_1d[x] * tbl[4*x - L] for x in range(L))
            sn = sum(w_1d[x] * tbl[L - 4*x] for x in range(L))
            mgf_pos[li][L] = (sp + tot_1d - 1) // tot_1d
            mgf_neg[li][L] = (sn + tot_1d - 1) // tot_1d
        sh_A = max(0, max(A).bit_length() - 80)
        A_lo = [a >> sh_A for a in A] if sh_A else A
        A_hi = [(a + (1 << sh_A) - 1) >> sh_A for a in A] if sh_A else A
        vs_hi = []
        for m in range(L + 1):
            lo_x = max(0, m - (L - 1)); hi_x = min(m, L - 1)
            den_lo = num_hi = 0
            for x in range(lo_x, hi_x + 1):
                d = 2 * x - m
                den_lo += A_lo[x] * A_lo[m - x]
                num_hi += A_hi[x] * A_hi[m - x] * d * d
            vs_hi.append(Q(0) if den_lo == 0 else Q((num_hi * S12 + den_lo - 1) // den_lo, S12))
        hull = []
        for m in range(L + 1):
            while len(hull) >= 2:
                x1, y1 = hull[-2]; x2, y2 = hull[-1]; x3, y3 = m, vs_hi[m]
                if (y2 - y1) * (x3 - x2) <= (y3 - y2) * (x2 - x1): hull.pop()
                else: break
            hull.append((m, vs_hi[m]))
        half = Q(L, 2)
        for idx in range(len(hull) - 1):
            x1, y1 = hull[idx]; x2, y2 = hull[idx + 1]
            if x1 <= half <= x2:
                b_L = (y2 - y1) / (x2 - x1); a_L = y1 + b_L * (half - x1); break
        for m in range(L + 1): assert vs_hi[m] <= a_L + b_L * (m - half)
        a15[L] = rd_hi(Q(3, 2) * a_L, 10**8)
        r_num = r0_opt.numerator; r_den = r0_opt.denominator
        p_num = [1] * L; p_den = [1] * L
        for x in range(1, L): p_num[x] = p_num[x - 1] * r_num
        for x in range(L - 2, -1, -1): p_den[x] = p_den[x + 1] * r_den
        Q_int = [A[x] * p_num[x] * p_den[x] for x in range(L)]
        W_int = sum(Q_int)
        Z_num = tot_1d * (r_num ** L) * (r_den ** (3 * L - 4))
        Z_den = W_int ** 4
        Z_lo[L] = Q(Z_num * S15 // Z_den, S15)
        Z_hi[L] = Q((Z_num * S15 + Z_den - 1) // Z_den, S15)
        pl18 = [(Q_int[x] * SC_P) // W_int for x in range(L)]
        ph18 = [(Q_int[x] * SC_P + W_int - 1) // W_int for x in range(L)]
        p18_lo[L] = pl18; p18_hi[L] = ph18
        m2_lo[L] = Q(sum((4*x - L)**2 * pl18[x] for x in range(L)), 16 * SC_P)
        m2_hi[L] = Q(sum((4*x - L)**2 * ph18[x] for x in range(L)), 16 * SC_P)
        m4_lo[L] = Q(sum((4*x - L)**4 * pl18[x] for x in range(L)), 256 * SC_P)
        m4_hi[L] = Q(sum((4*x - L)**4 * ph18[x] for x in range(L)), 256 * SC_P)
        m6_hi[L] = Q(sum((4*x - L)**6 * ph18[x] for x in range(L)), 4096 * SC_P)

    # STEP 2A: C_FAR=137/1000 + C_NEAR=1400/10000 (L>=10, |alpha|<=2.00)
    H_DEN = 64; N_G = 202; D_HALF = Q(1, 2 * H_DEN)
    C_FAR = Q(137, 1000); C_NEAR = Q(1400, 10000)
    J_NEAR_MAX = 2 * H_DEN; L_NEAR_MIN = 10
    c1_lo, c1_hi, s1_lo, s1_hi = cos_sin_q(Q(1, 4 * H_DEN))
    assert c1_hi - c1_lo < Q(1, 10**25) and s1_hi - s1_lo < Q(1, 10**25)
    S24_T = 10**24
    c_step = c1_lo.numerator * S24_T // c1_lo.denominator
    s_step = s1_lo.numerator * S24_T // s1_lo.denominator
    cj = [S24_T]; sj = [0]
    for j in range(1, N_G + 1):
        cj.append((cj[-1] * c_step - sj[-1] * s_step) // S24_T)
        sj.append((sj[-1] * c_step + cj[-1] * s_step) // S24_T)
    COS_XA = []; SIN_XA = []; COS_LA4 = []; SIN_LA4 = []; EFAR_18 = []; ENEAR_18 = []
    for j in range(N_G + 1):
        c1, s1 = cj[j], sj[j]
        c2 = (c1*c1 - s1*s1) // S24_T; s2 = (2*c1*s1) // S24_T
        c4 = (c2*c2 - s2*s2) // S24_T; s4 = (2*c2*s2) // S24_T
        a_hi = min(UP, Q(2 * j + 1, 2 * H_DEN))
        ca_lo, _, _, _ = cos_sin_q(a_hi)
        e1 = exp_lo(C_FAR * (1 - ca_lo))
        EFAR_18.append(e1.numerator * SC_P // e1.denominator)
        if j <= J_NEAR_MAX:
            en1 = exp_lo(C_NEAR * a_hi * a_hi / 2)
            ENEAR_18.append(en1.numerator * SC_P // en1.denominator)
        else: ENEAR_18.append(0)
        cx = [SC_P]; sx = [0]; cc, ss = S24_T, 0
        for x in range(1, N):
            cc, ss = (cc*c4 - ss*s4) // S24_T, (ss*c4 + cc*s4) // S24_T
            cx.append(cc // 10**6); sx.append(ss // 10**6)
        COS_XA.append(cx); SIN_XA.append(sx)
        cl = [SC_P]; sl = [0]; cc, ss = S24_T, 0
        for Lv in range(1, N + 1):
            cc, ss = (cc*c1 - ss*s1) // S24_T, (ss*c1 + cc*s1) // S24_T
            cl.append(cc // 10**6); sl.append(ss // 10**6)
        COS_LA4.append(cl); SIN_LA4.append(sl)

    def pow18_lo(base_18, ec):
        t_18 = SC_P; bc = base_18
        while ec:
            if ec & 1: t_18 = (t_18 * bc) // SC_P
            ec >>= 1
            if ec: bc = (bc * bc) // SC_P
        return t_18

    sub_far_cache = {}; sub_near_cache = {}
    for L in range(3, N + 1):
        ph = p18_hi[L]
        act_x = [x for x in range(L) if ph[x] >= 10**6]
        x0, x1 = act_x[0], act_x[-1] + 1; ph_s = ph[x0:x1]
        tail_x_err = sum(ph[x] for x in range(L) if x < x0 or x >= x1)
        eps_far = Q(1, 10**6) if L < 36 else Q(2, 10**8)
        eps_18 = eps_far.numerator * SC_P // eps_far.denominator
        c_chk = C_NEAR * L if L >= L_NEAR_MIN else C_FAR * L
        j_start = 1
        while j_start < 12:
            a_try = Q(2 * (j_start + 1) - 1, 2 * H_DEN)
            if m2_lo[L] - c_chk > max(Q(0), m4_hi[L]/12 + m2_hi[L]**2/4 - c_chk*c_chk/2)*a_try*a_try + (c_chk**3/6)*(a_try**4):
                j_start += 1
            else: break
        a0 = Q(2 * j_start - 1, 2 * H_DEN)
        assert m2_lo[L] - c_chk > max(Q(0), m4_hi[L]/12 + m2_hi[L]**2/4 - c_chk*c_chk/2)*a0*a0 + (c_chk**3/6)*(a0**4), L
        M1_18 = sum(abs(4*x - L)*ph[x] for x in range(L)) // 4 + 10**6
        M2_18 = sum((4*x - L)**2*ph[x] for x in range(L)) // 16 + 10**6
        M3_18 = sum(abs(4*x - L)**3*ph[x] for x in range(L)) // 64 + 10**6
        M5_18 = sum(abs(4*x - L)**5*ph[x] for x in range(L)) // 1024 + 10**6
        err1 = M1_18 // 128 + tail_x_err + 10**6
        err2 = M2_18 // (2 * 128**2) + tail_x_err + 10**6
        err3 = M3_18 // (6 * 128**3) + tail_x_err + 10**6
        err5 = M5_18 // (120 * 128**5) + tail_x_err + 10**6
        err5 += sum((4*x - L)**4*ph[x] for x in range(L) if x < x0 or x >= x1)//(256*24*128**4) + sum(abs(4*x - L)*ph[x] for x in range(L) if x < x0 or x >= x1)//(4*128)
        y1p = y2p = y3p = y4p = None
        for j in range(j_start, N_G + 1):
            use_near = (L >= L_NEAR_MIN and j <= J_NEAR_MAX)
            tgt = pow18_lo(ENEAR_18[j] if use_near else EFAR_18[j], L) + eps_18
            cx_s = COS_XA[j][x0:x1]; sx_s = SIN_XA[j][x0:x1]; cl = COS_LA4[j][L]; sl = SIN_LA4[j][L]
            r0u = sum(map(mul, ph_s, cx_s)); i0u = sum(map(mul, ph_s, sx_s))
            Re0 = (r0u*cl + i0u*sl) // S36; Im0 = (i0u*cl - r0u*sl) // S36
            if isqrt(Re0*Re0 + Im0*Im0) + 10**5 + err1 <= tgt: continue
            if y1p is None: y1p = [(4*x - L)*ph[x] for x in range(x0, x1)]
            r1u = sum(map(mul, y1p, cx_s)); i1u = sum(map(mul, y1p, sx_s))
            Re1 = -(i1u*cl - r1u*sl) // (4*S36); Im1 = (r1u*cl + i1u*sl) // (4*S36)
            m_p = isqrt((Re0 + Re1//128)**2 + (Im0 + Im1//128)**2) + 10**5
            m_m = isqrt((Re0 - Re1//128)**2 + (Im0 - Im1//128)**2) + 10**5
            if max(m_p, m_m) + err2 <= tgt: continue
            if y2p is None: y2p = [(4*x - L)**2*ph[x] for x in range(x0, x1)]
            r2u = sum(map(mul, y2p, cx_s)); i2u = sum(map(mul, y2p, sx_s))
            Re2 = -(r2u*cl + i2u*sl) // (16*S36); Im2 = -(i2u*cl - r2u*sl) // (16*S36)
            mod2 = isqrt(Re2*Re2 + Im2*Im2) + 10**5
            if max(m_p, m_m) + mod2 // (2*128**2) + err3 <= tgt: continue
            if y3p is None:
                y3p = [(4*x - L)**3*ph[x] for x in range(x0, x1)]
                y4p = [(4*x - L)**4*ph[x] for x in range(x0, x1)]
            r3u = sum(map(mul, y3p, cx_s)); i3u = sum(map(mul, y3p, sx_s))
            Re3 = (i3u*cl - r3u*sl) // (64*S36); Im3 = -(r3u*cl + i3u*sl) // (64*S36)
            r4u = sum(map(mul, y4p, cx_s)); i4u = sum(map(mul, y4p, sx_s))
            Re4 = (r4u*cl + i4u*sl) // (256*S36); Im4 = (i4u*cl - r4u*sl) // (256*S36)
            mod3 = isqrt(Re3*Re3 + Im3*Im3) + 10**5; mod4 = isqrt(Re4*Re4 + Im4*Im4) + 10**5
            if max(m_p, m_m) + mod2//(2*128**2) + mod3//(6*128**3) + mod4//(24*128**4) + err5 <= tgt: continue
            c_L_n = C_NEAR * L
            q_err_sub = (mod2 + mod3//128 + mod4//(2*128**2)) // (2 * 2048**2) + err5 + 10**5
            for s_i in range(-15, 16, 2):
                dc = s_i
                re_c = Re0 + (Re1*dc)//2048 + (Re2*dc*dc)//(2*2048**2) + (Re3*dc**3)//(6*2048**3) + (Re4*dc**4)//(24*2048**4)
                im_c = Im0 + (Im1*dc)//2048 + (Im2*dc*dc)//(2*2048**2) + (Im3*dc**3)//(6*2048**3) + (Im4*dc**4)//(24*2048**4)
                re_d1 = Re1 + (Re2*dc)//2048 + (Re3*dc*dc)//(2*2048**2) + (Re4*dc**3)//(24*2048**3)
                im_d1 = Im1 + (Im2*dc)//2048 + (Im3*dc*dc)//(2*2048**2) + (Im4*dc**3)//(24*2048**3)
                mp_s = isqrt((re_c + re_d1//2048)**2 + (im_c + im_d1//2048)**2)
                mm_s = isqrt((re_c - re_d1//2048)**2 + (im_c - im_d1//2048)**2)
                if use_near:
                    key_m = (j, s_i - 1); key_p = (j, s_i + 1)
                    bm = sub_near_cache.get(key_m)
                    if bm is None:
                        am_q = max(Q(0), Q(j, H_DEN) + Q(s_i - 1, 2048))
                        eq = exp_lo(C_NEAR * am_q * am_q / 2)
                        bm = eq.numerator * SC_P // eq.denominator
                        sub_near_cache[key_m] = bm
                    bp = sub_near_cache.get(key_p)
                    if bp is None:
                        ap_q = Q(j, H_DEN) + Q(s_i + 1, 2048)
                        eq = exp_lo(C_NEAR * ap_q * ap_q / 2)
                        bp = eq.numerator * SC_P // eq.denominator
                        sub_near_cache[key_p] = bp
                    tm = pow18_lo(bm, L); tp = pow18_lo(bp, L)
                    ap_q = Q(j, H_DEN) + Q(s_i + 1, 2048)
                    c2a2 = c_L_n * c_L_n * ap_q * ap_q
                    g2_err = (c2a2.numerator * tm // c2a2.denominator) // (2 * 2048**2) + 1
                    assert mm_s + q_err_sub + g2_err <= tm + eps_18 and mp_s + q_err_sub + g2_err <= tp + eps_18, (L, j, s_i)
                else:
                    key_s = (j, s_i); base_s = sub_far_cache.get(key_s)
                    if base_s is None:
                        ca_s, _, _, _ = cos_sin_q(min(UP, Q(j, H_DEN) + Q(s_i + 1, 2048)))
                        es_q = exp_lo(C_FAR * (1 - ca_s))
                        base_s = es_q.numerator * SC_P // es_q.denominator
                        sub_far_cache[key_s] = base_s
                    ts = pow18_lo(base_s, L)
                    assert max(mp_s, mm_s) + q_err_sub <= ts + eps_18, (L, j, s_i)

    # STEP 2B: Certified 4-Tier
    def exp_neg_int18(x_q):
        if x_q == 0: return SC_P, SC_P
        k = 0; t = x_q
        while t > Q(1, 4): t /= 2; k += 1
        S24_e = 10**24
        t_lo = t.numerator * S24_e // t.denominator; t_hi = t_lo + 1
        s_lo = s_hi = p_lo = p_hi = S24_e
        for j in range(1, 15):
            p_lo = (p_lo * t_lo) // (j * S24_e)
            p_hi = (p_hi * t_hi + j * S24_e - 1) // (j * S24_e)
            if j & 1: s_lo -= p_hi; s_hi -= p_lo
            else: s_lo += p_lo; s_hi += p_hi
        s_lo = max(0, s_lo - (p_hi * t_hi) // (15 * S24_e) - 1)
        for _ in range(k):
            s_lo = (s_lo * s_lo) // S24_e
            s_hi = (s_hi * s_hi + S24_e - 1) // S24_e
        return s_lo // 10**6, (s_hi + 10**6 - 1) // 10**6

    r0_core = Q(88, 100); r_far = Q(220, 100)
    def tier_params(L):
        if L < 24:
            return Q(27, 10000), Q(25, 100000), Q(115, 10000000), Q(44, 10000), Q(15, 10000), Q(42, 100000), Q(7, 100000)
        elif L < 45:
            return Q(255, 100000), Q(15, 100000), Q(110, 10000000), Q(44, 10000), Q(12, 10000), Q(25, 100000), Q(4, 100000)
        elif L < 80:
            return Q(245, 100000), Q(8, 100000), Q(106, 10000000), Q(44, 10000), Q(9, 10000), Q(14, 100000), Q(2, 100000)
        else:
            return Q(235, 100000), Q(7, 100000), Q(104, 10000000), Q(44, 10000), Q(7, 10000), Q(12, 100000), Q(25, 1000000)

    for L in range(L_SPLIT, N + 1):
        c4_q, v_pad_q, c6_ph_q, c3_q, e3_q, im_add_q, re_add_q = tier_params(L)
        re_add_18 = re_add_q.numerator * SC_P // re_add_q.denominator
        ph = p18_hi[L]; pl = p18_lo[L]
        act_x = [x for x in range(L) if ph[x] >= 10**6]
        x0, x1 = act_x[0], act_x[-1] + 1; ph_s = ph[x0:x1]
        tail_x_err = sum(ph[x] for x in range(L) if x < x0 or x >= x1)
        vL = m2_hi[L] + v_pad_q * L; a0 = Q(5, 2 * H_DEN)
        assert v_pad_q*L/2 + min(Q(0), (m4_lo[L]/24 + c4_q*L - vL*vL/8)*a0*a0) > (m6_hi[L]/720 + vL*c4_q*L/2 + (c4_q*L)**2*a0*a0/2 + vL*c6_ph_q*L*L*a0*a0)*(a0**4), L
        M2_18 = sum((4*x - L)**2*ph[x] for x in range(L)) // 16 + 10**6
        M3_18 = sum(abs(4*x - L)**3*ph[x] for x in range(L)) // 64 + 10**6
        M5_18 = sum(abs(4*x - L)**5*ph[x] for x in range(L)) // 1024 + 10**6
        m3_lo_q = Q(sum((4*x - L)**3*(pl[x] if 4*x >= L else ph[x]) for x in range(L)), 64*SC_P)
        m3_hi_q = Q(sum((4*x - L)**3*(ph[x] if 4*x >= L else pl[x]) for x in range(L)), 64*SC_P)
        m1_abs = Q(max(abs(sum((4*x - L)*(pl[x] if 4*x >= L else ph[x]) for x in range(L))),
                       abs(sum((4*x - L)*(ph[x] if 4*x >= L else pl[x]) for x in range(L)))), 4*SC_P)
        assert max(abs(-m3_lo_q/6 + c3_q*L), abs(-m3_hi_q/6 + c3_q*L)) <= e3_q*L*(1 - m2_hi[L]*a0*a0/2), L
        assert m1_abs*a0 + (c3_q*L*m2_hi[L]/2 + Q(M5_18, SC_P)/120)*(a0**5) <= im_add_q, L
        j_max = int((min(Q(130, 100), Q(52, 10) / sqrt_lo(Q(L))) + Q(77, 100)) * H_DEN) + 1
        yp = [(4*x - L)*ph[x] for x in range(x0, x1)]; y2p = [(4*x - L)**2*ph[x] for x in range(x0, x1)]
        err3_18 = M3_18 // (6 * 128**3) + tail_x_err + 10**6
        for j in range(3, j_max + 1):
            al = Q(j, H_DEN); al_lo = al - D_HALF; al_hi = al + D_HALF
            cx_s = COS_XA[j][x0:x1]; sx_s = SIN_XA[j][x0:x1]; cl = COS_LA4[j][L]; sl = SIN_LA4[j][L]
            r0u = sum(map(mul, ph_s, cx_s)); i0u = sum(map(mul, ph_s, sx_s))
            Re0 = (r0u*cl + i0u*sl) // S36; Im0 = (i0u*cl - r0u*sl) // S36
            r1u = sum(map(mul, yp, cx_s)); i1u = sum(map(mul, yp, sx_s))
            Re1 = -(i1u*cl - r1u*sl) // (4*S36); Im1 = (r1u*cl + i1u*sl) // (4*S36)
            r2u = sum(map(mul, y2p, cx_s)); i2u = sum(map(mul, y2p, sx_s))
            Re2 = -(r2u*cl + i2u*sl) // (16*S36); Im2 = -(i2u*cl - r2u*sl) // (16*S36)
            al2 = al*al; al4 = al2*al2; al6 = al4*al2
            U_lo = vL*al_lo*al_lo/2 + c4_q*L*(al_lo**4) + c6_ph_q*L*L*(al_lo**6)
            if U_lo < 16:
                U0 = vL*al2/2 + c4_q*L*al4 + c6_ph_q*L*L*al6
                U_hi = vL*al_hi*al_hi/2 + c4_q*L*(al_hi**4) + c6_ph_q*L*L*(al_hi**6)
                T0_lo_18, T0_18 = exp_neg_int18(U0)
                _, T_max_18 = exp_neg_int18(U_lo); T_min_18, _ = exp_neg_int18(U_hi)
                U1 = vL*al + 4*c4_q*L*al*al2 + 6*c6_ph_q*L*L*al*al4
                U1_hi = vL*al_hi + 4*c4_q*L*(al_hi**3) + 6*c6_ph_q*L*L*(al_hi**5)
                U2_lo = vL + 12*c4_q*L*al_lo*al_lo + 30*c6_ph_q*L*L*(al_lo**4)
                U1_18 = U1.numerator * SC_P // U1.denominator
                T1_18 = -(U1_18 * T0_lo_18) // SC_P
                T1_err_18 = ((U1_18 + 1)*(T0_18 - T0_lo_18) + SC_P - 1) // SC_P + (T0_lo_18 // SC_P) + 2
                U1h2_18 = (U1_hi*U1_hi).numerator * SC_P // (U1_hi*U1_hi).denominator + 1
                U2l_18 = U2_lo.numerator * SC_P // U2_lo.denominator
                T2_18 = (U1h2_18*T_max_18 + SC_P - 1)//SC_P - (U2l_18*T_min_18)//SC_P
                A_q = Re0 - T0_18 + re_add_18; B_q = Re1 - T1_18; C_q = Re2 - T2_18
                if C_q >= 0 and abs(B_q)*128 <= C_q: min_q = A_q - (B_q*B_q)//(2*C_q) - 1
                else: min_q = A_q - abs(B_q)//128 + C_q//(2*128*128) - 1
                assert min_q - T1_err_18//128 - err3_18 >= 0, (L, j)
            c3L = c3_q * L
            c3_a3_18 = (c3L*al*al2).numerator * SC_P // (c3L*al*al2).denominator
            c3_3a2_18 = (3*c3L*al2).numerator * SC_P // (3*c3L*al2).denominator
            g0 = Im0 + (c3_a3_18*Re0)//SC_P; g1 = Im1 + (c3_3a2_18*Re0 + c3_a3_18*Re1)//SC_P
            re0_loc = Q(abs(Re0) + abs(Re1)//128 + M2_18//(2*128**2) + 10**6, SC_P)
            im2_loc = Q(abs(Im2) + M3_18//128 + 10**6, SC_P)
            re1_loc = Q(abs(Re1) + M2_18//128 + 10**6, SC_P)
            re2_loc = Q(abs(Re2) + M3_18//128 + 10**6, SC_P)
            g2_q = im2_loc + c3L*(6*al_hi*re0_loc + 6*al_hi*al_hi*re1_loc + (al_hi**3)*re2_loc)
            g2_18 = (g2_q.numerator*SC_P + g2_q.denominator - 1) // g2_q.denominator
            lhs_im = max(abs(g0 + g1//128), abs(g0 - g1//128)) + g2_18//(2*128*128) + err3_18 + 10**6
            Re_lo_cell = max(0, Re0 - abs(Re1)//128 - abs(Re2)//(2*128*128) - err3_18)
            rhs_im_q = e3_q*L*(al_lo**3)*Q(Re_lo_cell, SC_P) + im_add_q
            assert lhs_im <= rhs_im_q.numerator * SC_P // rhs_im_q.denominator, (L, j)

    # STEP 3: Analytic 3D Gaussian Core on [0, 0.55] + 19 shells on [0.55, 2.20] + far!
    S_core_hi = [Q(0)]*(N+1); C4_core_hi = [Q(0)]*(N+1); psi3_hi = [Q(0)]*(N+1); psi7_hi = [Q(0)]*(N+1); eta_tail = [Q(0)]*(N+1)
    L_3A_MAX = 14
    c4_cos_ub = [None]*(L_3A_MAX)
    r0_2 = r0_core * r0_core
    for L in range(1, L_3A_MAX):
        tot = 4 if L == 1 else 4 * (3**(L - 1)) * (L**(L - 2))
        facL = FAC[L]
        e4_d1 = e4_d3 = e3_d3 = e5_d3 = e6_d1 = e6_d2 = e6_d3 = e8_y0 = e2_chk = 0
        for x0 in range(L + 1):
            for x1 in range(L - x0 + 1):
                for x2 in range(L - x0 - x1 + 1):
                    x3 = L - x0 - x1 - x2
                    if L == 1: cnt = 1 if max(x0, x1, x2, x3) == 1 else 0
                    else:
                        if max(x0, x1, x2, x3) == L: continue
                        num = facL * L * L; den = FAC[x0]*FAC[x1]*FAC[x2]*FAC[x3]
                        for xc in (x0, x1, x2, x3):
                            if xc == 0: den *= L
                            else: num *= (L - xc)**(xc - 1)
                        cnt = num // den
                    if not cnt: continue
                    y0, y1, y2, y3 = 4*x0 - L, 4*x1 - L, 4*x2 - L, 4*x3 - L
                    d1 = y0 + y1; d2 = y0 - y3; d3 = 2*y0
                    d1_2 = d1*d1; d2_2 = d2*d2; d3_2 = d3*d3
                    e2_chk += cnt*d1_2; e4_d1 += cnt*d1_2*d1_2; e4_d3 += cnt*d3_2*d3_2
                    e3_d3 += cnt*d3*d3_2; e5_d3 += cnt*d3*d3_2*d3_2
                    e6_d1 += cnt*d1_2*d1_2*d1_2; e6_d2 += cnt*d2_2*d2_2*d2_2; e6_d3 += cnt*d3_2*d3_2*d3_2
                    yn2 = y0*y0 + y1*y1 + y2*y2 + y3*y3; yn4 = yn2*yn2; e8_y0 += cnt*yn4*yn4
        e2_chk = Q(e2_chk, 16 * tot); e4_d1 = Q(e4_d1, 256 * tot); e4_d3 = Q(e4_d3, 256 * tot)
        e3_d3 = Q(e3_d3, 64 * tot); e5_d3 = Q(e5_d3, 1024 * tot)
        e6_d1 = Q(e6_d1, 4096 * tot); e6_d2 = Q(e6_d2, 4096 * tot); e6_d3 = Q(e6_d3, 4096 * tot)
        e8_y0 = Q(e8_y0, 65536 * tot)
        assert e2_chk == sig2_ex[L]
        M4_min = min(e4_d1, e4_d3 / 9); M4_max = max(e4_d1, e4_d3 / 9)
        M3_s = e3_d3 / (3 * sqrt_lo(Q(3)))
        assert e3_d3 * e5_d3 >= 0 and abs(e5_d3) * r0_2 <= 60 * abs(e3_d3)
        M3_max = abs(M3_s)
        B6 = 4*(e6_d2/8 - e6_d1); A6 = e6_d1 - B6/4; C6 = 3*(e6_d3/27 - A6 - Q(7, 12)*B6)
        M6_max = A6 + max(B6/4, Q(7, 12)*B6) + max(Q(0), C6/3)
        SL = sig2_ex[L]
        c4_cos_ub[L] = (SL, (M4_max + 3*SL*SL) / 12)
        def poly_ok(c4_v):
            a0 = c4_v + M4_min/24 - SL*SL/8; a1 = SL**3/48 - SL*c4_v/2 - M6_max/720
            a2 = SL*SL*c4_v/8 - c4_v*c4_v/2 - SL**4/384; a3 = SL*c4_v*c4_v/4 - SL**3*c4_v/48
            a4 = c4_v**3/6 - SL*SL*c4_v*c4_v/16; a5 = -SL*c4_v**3/12; a6 = -c4_v**4/24
            coefs = (a0, a1, a2, a3, a4, a5, a6)
            for s_k in range(16):
                ta = r0_2 * s_k / 16; tb = r0_2 * (s_k + 1) / 16
                val = Q(0); pa = Q(1); pb = Q(1)
                for ak in coefs:
                    val += ak * (pa if ak >= 0 else pb)
                    pa *= ta; pb *= tb
                if val < 0: return False
            return True
        lo_c = 0; hi_c = 400
        assert poly_ok(Q(hi_c, 2000))
        while lo_c < hi_c:
            mid_c = (lo_c + hi_c) // 2
            if poly_ok(Q(mid_c, 2000)): hi_c = mid_c
            else: lo_c = mid_c + 1
        c4_try = Q(lo_c, 2000)
        re_edge = exp_lo(SL*r0_2/2 + c4_try*r0_2*r0_2)
        assert re_edge > Q(1, 5)
        M7_ub = sqrt_hi(M6_max * e8_y0)
        S_core_hi[L] = SL; C4_core_hi[L] = c4_try
        psi3_hi[L] = (M3_max / 6) / re_edge; psi7_hi[L] = (M7_ub / 5040) / re_edge

    assert sqrt_hi(Q(3)) / 2 * r0_core < Q(765, 1000)
    p1_core_lo = rd_lo(sqrt_lo(1 - r0_2 / 4), 10**6)
    psi_core_hi = (r0_core**3) / (12 * sqrt_lo(Q(3)) * p1_core_lo)
    assert psi_core_hi < Q(4, 100)
    sq3_lo = rd_lo(sqrt_lo(Q(3)), 10**8); sq3_hi = rd_hi(sqrt_hi(Q(3)), 10**8)
    PI6 = rd_lo(PI, 10**8); UP6 = rd_hi(UP, 10**8)
    for L in range(L_SPLIT, N + 1):
        c4_q, v_pad_q, c6_ph_q, c3_q, e3_q, im_add_q, re_add_q = tier_params(L)
        vL = rd_hi(m2_hi[L] + v_pad_q * L, 10**8)
        phi0 = rd_lo(min(Q(130, 100), Q(52, 10) / sqrt_lo(Q(L))), 10**4)
        e_p2 = rd_hi(Q(1, 4) / vL, 10**9); e_p4 = rd_hi(Q(3, 16) / (vL*vL), 10**9); e_p6 = rd_hi(Q(15, 64) / (vL**3), 10**9)
        e_p1 = rd_hi(Q(1, 2) / sqrt_lo(vL), 10**9); e_p3 = rd_hi(sqrt_hi(e_p2 * e_p4), 10**9)
        pen_const = rd_hi(4*c4_q*L*e_p4 + 4*c6_ph_q*L*L*e_p6, 10**9)
        cub_4 = rd_hi((4*c4_q*L*e_p1) / sq3_lo, 10**9)
        S_eff = rd_hi(vL + 12*c4_q*L*e_p2 + cub_4/2 + 2*c6_ph_q*L*L*(15*e_p4 + (10/sq3_lo)*e_p3), 10**9)
        C4_eff = rd_hi(Q(7, 12)*c4_q*L + cub_4/2
                  + c6_ph_q*L*L*((10/sq3_lo)*e_p3 + Q(15*7, 12)*e_p2 + (Q(7, 4)*sq3_hi)*e_p1*r0_core + Q(7, 16)*r0_2), 10**9)
        a_ph = (4*c3_q + 10*e3_q)*L; b_ph = (3*c3_q + Q(9, 2)*e3_q)*L
        pen_const = rd_hi(pen_const + Q(3, 2) * a_ph * a_ph * e_p6, 10**9)
        C4_eff = rd_hi(C4_eff + Q(3, 2) * b_ph * b_ph * e_p2, 10**9)
        Z_g_lo = rd_lo(Q(1) / sqrt_hi(8 * UP6 * vL), 10**9)
        g_tail = rd_hi(exp_hi(rd_lo(2*vL*phi0*phi0, 10**6)) / sqrt_lo(2*PI6*vL*phi0*phi0), 10**9)
        add_err = rd_hi((4 * (re_add_q + (1 + im_add_q)**3 * im_add_q) * phi0) / (PI6 * Z_lo[L]), 10**9)
        d0 = phi0 - Q(4, 100)
        A_out = rd_lo(4 * C_FAR * L * p1_core_lo, 10**5)
        h_st = rd_hi((UP6 - d0) / 16, 10**5)
        ot_sum = Q(0)
        for st_i in range(16):
            x_st = d0 + st_i * h_st
            if x_st >= PI6: break
            _, c_hi_st, _, _ = cos_sin_q(x_st)
            omc_lo = rd_lo(max(Q(0), 1 - c_hi_st), 10**6)
            ot_sum += h_st * rd_hi(exp_hi(rd_lo(A_out * omc_lo, 10**6)), 10**9)
        out_phi = rd_hi(ot_sum / (PI6 * Z_lo[L]), 10**9)
        eps_out = rd_hi((Q(5, 10**6) if L < 36 else Q(1, 10**7)) / Z_lo[L], 10**9)
        pref_L = (Z_g_lo / Z_hi[L]) * exp_lo(pen_const) * (1 - g_tail) - add_err - out_phi - eps_out
        S_core_hi[L] = S_eff; C4_core_hi[L] = C4_eff
        eta_tail[L] = max(Q(0), rd_hi(1 - pref_L, 10**9))
        psi3_hi[L] = rd_hi((c3_q / sq3_lo + (sq3_hi / 2) * e3_q) * L, 10**9)
        psi7_hi[L] = Q(0)

    EXP_AL_HI = [Q(1)] * (N + 1)
    for L in range(3, N + 1): EXP_AL_HI[L] = exp_hi(4 * C_FAR * L)
    GAUSS_PREF_HI = [Q(1)] * (N + 1)
    for L in range(L_NEAR_MIN, N + 1):
        GAUSS_PREF_HI[L] = rd_hi(Q(1) / (sqrt_lo(8 * PI6 * C_NEAR * L) * Z_lo[L]), 10**8)

    # ANALYTIC 3D GAUSSIAN CORE UPPER BOUND ON [0, r_an = 0.58]!
    # Use c4_cos_ub (G_an=1, eps_an=0!) for L=1..13, and Gaussian core (C_NEAR=0.1400) for L>=14!
    r_an = Q(58, 100); u_an = r_an * r_an
    L_AN_GAUSS = L_3A_MAX  # 14
    C_in = [Q(0)] * (N + 1); G_an = [Q(1)] * (N + 1); eps_an = [Q(0)] * (N + 1)
    C_in[1] = Q(1, 4)  # exact since 1 - u/4 + u^2/36 <= exp(-u/4) on u <= 1.33!
    assert Q(1, 32) - u_an / 384 >= Q(1, 36)
    C_in[2] = Q(332, 1000)
    assert (1 - u_an / 6 + u_an * u_an / 72)**2 <= exp_lo(C_in[2] * u_an)
    for L in range(3, L_AN_GAUSS):
        SL, c4_d = c4_cos_ub[L]
        lo_c = 0; hi_c = int(SL * 10000)
        while lo_c < hi_c:
            mid = (lo_c + hi_c + 1) // 2; c_try = Q(mid, 10000)
            if SL - c_try >= max(Q(0), c4_d - c_try*c_try/2)*u_an + (c_try**3/6)*(u_an**2): lo_c = mid
            else: hi_c = mid - 1
        C_in[L] = Q(lo_c, 10000)
    # Phi-tail for r_b = r_an = 0.50 (works for ALL r in [0, 0.50]!):
    phi_c_an = rd_lo(Q(2) - (sq3_hi / 2) * r_an, 10**4)  # >= 1.566!
    C_min_an = 4 - u_an / 2; S_max_an = rd_hi((r_an**3) / (4 * sq3_lo), 10**6)
    half_pi = PI6 / 2
    slabs_an = []
    if phi_c_an < half_pi:
        _, c1h, _, _ = cos_sin_q(phi_c_an)
        slabs_an.append((half_pi - phi_c_an, rd_lo(max(Q(0), 4 - 4*c1h - S_max_an), 10**5)))
        p_st = half_pi
    else:
        p_st = phi_c_an
    for idx in range(4):
        p1 = p_st + (UP6 - p_st) * idx / 4; p2 = p_st + (UP6 - p_st) * (idx + 1) / 4
        _, c1h, _, s1h = cos_sin_q(p1)
        slabs_an.append((p2 - p1, rd_lo(max(Q(0), 4 - C_min_an * c1h - S_max_an * s1h), 10**5)))
    for L in range(L_AN_GAUSS, N + 1):
        C_in[L] = C_NEAR * L
        G_an[L] = GAUSS_PREF_HI[L]
        eps_f = Q(1, 10**6) if L < 36 else Q(2, 10**8)
        tail_ph = sum(dw * exp_hi(C_FAR * L * ex_lo) for dw, ex_lo in slabs_an) / (PI6 * Z_lo[L])
        eps_an[L] = rd_hi(tail_ph + (4 * eps_f) / Z_lo[L], 10**9)
    # Notice: for ANY partition (L_0, L_1, ..., L_k) of m vertices, on r in [0, r_an]:
    #   prod |Phi_{L_c}(x)| <= (prod G_an[L_c]) * exp(- (sum C_in[L_c]) * r^2 / 2) + sum eps_an[L_c]
    #   (using prod min(1, g_c + e_c) <= prod g_c + sum e_c since |Phi| <= 1 and g_c, e_c >= 0?
    #    WAIT: prod_c min(1, a_c + e_c) <= prod_c min(1, a_c) + sum_c e_c <= prod_c a_c + sum_c e_c!
    #    PROOF: let v_c = min(1, a_c + e_c) <= 1 and u_c = min(1, a_c) <= 1. Then 0 <= v_c - u_c <= e_c,
    #    so prod v_c - prod u_c = sum_c (prod_{i<c} u_i)(v_c - u_c)(prod_{j>c} v_j) <= sum_c e_c!
    #    And prod u_c <= prod a_c! 100% EXACT EVEN WHEN G_an[L] > 1!!)
    vol_an = (r_an**3) / (3 * PI6 * PI6)
    def gauss_an_int_hi(Sig_lo, prod_G, sum_eps):
        # Upper bound on int_0^{r_an} (r^2 / pi^2) * [prod_G * exp(-Sig_lo*r^2/2) + sum_eps] dr!
        # Using int_0^{r_an} r^2/pi^2 exp(-S r^2/2) dr = 2/(2*pi*S)^{3/2} - int_{r_an}^inf >= ...
        # Wait: exact lower bound on tail int_{r_an}^inf (r^2/pi^2) exp(-S r^2/2) dr >= (r_an / (UP6^2 * S)) * exp_lo(S * u_an / 2)!
        # WAIT: we need Sig_hi for the subtracted tail? NO! We are bounding a SINGLE function exp(-Sig_lo*r^2/2) on [0, r_an],
        # whose OWN integral on [0, r_an] is EXACTLY 2/(2*pi*Sig_lo)^{3/2} - int_{r_an}^inf (r^2/pi^2) exp(-Sig_lo*r^2/2) dr!
        # So using the SAME Sig_lo in both terms is 100% EXACT!
        I_inf = Q(2) / (2 * PI6 * Sig_lo * sqrt_lo(2 * PI6 * Sig_lo))
        tail_lo = (r_an / (UP6 * UP6 * Sig_lo)) * exp_lo(rd_hi(Sig_lo * u_an / 2, 10**6))
        return prod_G * max(Q(0), I_inf - tail_lo) + sum_eps * vol_an

    # Compute analytic core [0, r_an] upper bounds for:
    #   (a) full_3d_hi[jb][kv][st]: min Sig_lo, max prod_G, max sum_eps!
    #   (b) P_max_single[m] (m=36..140)
    #   (c) P_max_sum[m] (m=36..140)
    #   (d) P_max_giant[jb][m] (m=36..140, where non-giant comps sum to <= j_hi = min(J_MAX, 8*jb+7)!)
    JM1 = J_MAX + 1
    def min_sum_jks(arr):
        dp_t = [[Q(10**9)]*JM1 for _ in range(K_MAX + 1)]; dp_t[0][0] = Q(0)
        for ks in range(1, K_MAX + 1):
            prev = dp_t[ks - 1]; cur = dp_t[ks]
            for ss in range(ks, min(JM1, ks * (L_TINY - 1) + 1)):
                best = Q(10**9)
                for Lv in range(1, min(L_TINY, ss + 1)):
                    pv = prev[ss - Lv]
                    if pv < 10**8 and pv + arr[Lv] < best: best = pv + arr[Lv]
                cur[ss] = best
        dp_s = [[Q(10**9)]*JM1 for _ in range(K_MAX + 1)]; dp_s[0][0] = Q(0)
        for ks in range(1, K_MAX + 1):
            prev = dp_s[ks - 1]; cur = dp_s[ks]
            for ss in range(ks, min(JM1, ks * (L_SPLIT - 1) + 1)):
                best = Q(10**9)
                for Lv in range(1, min(L_SPLIT, ss + 1)):
                    pv = prev[ss - Lv]
                    if pv < 10**8 and pv + arr[Lv] < best: best = pv + arr[Lv]
                cur[ss] = best
        dp_all = [[Q(10**9)]*JM1 for _ in range(K_MAX + 1)]; dp_all[0][0] = Q(0)
        for ks in range(1, K_MAX + 1):
            prev = dp_all[ks - 1]; cur = dp_all[ks]
            for ss in range(ks, JM1):
                best = Q(10**9)
                for Lv in range(1, min(71, ss + 1)):
                    pv = prev[ss - Lv]
                    if pv < 10**8 and pv + arr[Lv] < best: best = pv + arr[Lv]
                cur[ss] = best
        B2 = [Q(10**9)] * JM1
        for L1 in range(L_SPLIT, 71):
            for L2 in range(L1, min(71, JM1 - L1)):
                c = arr[L1] + arr[L2]
                if c < B2[L1 + L2]: B2[L1 + L2] = c
        res = [[[Q(10**9)]*5 for _ in range(K_MAX + 1)] for _ in range(J_BINS)]
        for jb in range(J_BINS):
            j_lo = jb * J_STEP; j_hi = min(J_MAX, j_lo + J_STEP - 1)
            for kv in range(K_MAX + 1):
                b0 = b1 = b2 = b3 = b4 = Q(10**9)
                rt = dp_t[kv]; rs = dp_s[kv]; ra = dp_all[kv]
                rs1 = dp_s[kv - 1] if kv >= 1 else None
                rs2 = dp_s[kv - 2] if kv >= 2 else None
                for jv in range(j_lo, j_hi + 1):
                    ag = arr[N - jv]
                    if rt[jv] < 10**8 and rt[jv] + ag < b0: b0 = rt[jv] + ag
                    if rs[jv] < 10**8 and rs[jv] + ag < b1: b1 = rs[jv] + ag
                    if rs1 is not None and jv >= L_SPLIT:
                        for L1 in range(L_SPLIT, min(71, jv - (kv - 1) + 1)):
                            if rs1[jv - L1] < 10**8 and rs1[jv - L1] + arr[L1] + ag < b2: b2 = rs1[jv - L1] + arr[L1] + ag
                    if rs2 is not None and jv >= 2 * L_SPLIT:
                        for sb in range(2 * L_SPLIT, jv - (kv - 2) + 1):
                            if B2[sb] < 10**8 and rs2[jv - sb] < 10**8 and rs2[jv - sb] + B2[sb] + ag < b3: b3 = rs2[jv - sb] + B2[sb] + ag
                    if ra[jv] < 10**8 and ra[jv] + ag < b4: b4 = ra[jv] + ag
                b1 = min(b0, b1); b2 = min(b1, b2); b3 = min(b2, b3); b4 = min(b3, b4)
                res[jb][kv] = [b0, b1, b2, b3, b4]
        return res

    def max_sum_jks(arr):
        dp_t = [[Q(-1)]*JM1 for _ in range(K_MAX + 1)]; dp_t[0][0] = Q(0)
        for ks in range(1, K_MAX + 1):
            prev = dp_t[ks - 1]; cur = dp_t[ks]
            for ss in range(ks, min(JM1, ks * (L_TINY - 1) + 1)):
                best = Q(-1)
                for Lv in range(1, min(L_TINY, ss + 1)):
                    pv = prev[ss - Lv]
                    if pv >= 0 and pv + arr[Lv] > best: best = pv + arr[Lv]
                cur[ss] = best
        dp_s = [[Q(-1)]*JM1 for _ in range(K_MAX + 1)]; dp_s[0][0] = Q(0)
        for ks in range(1, K_MAX + 1):
            prev = dp_s[ks - 1]; cur = dp_s[ks]
            for ss in range(ks, min(JM1, ks * (L_SPLIT - 1) + 1)):
                best = Q(-1)
                for Lv in range(1, min(L_SPLIT, ss + 1)):
                    pv = prev[ss - Lv]
                    if pv >= 0 and pv + arr[Lv] > best: best = pv + arr[Lv]
                cur[ss] = best
        dp_all = [[Q(-1)]*JM1 for _ in range(K_MAX + 1)]; dp_all[0][0] = Q(0)
        for ks in range(1, K_MAX + 1):
            prev = dp_all[ks - 1]; cur = dp_all[ks]
            for ss in range(ks, JM1):
                best = Q(-1)
                for Lv in range(1, min(71, ss + 1)):
                    pv = prev[ss - Lv]
                    if pv >= 0 and pv + arr[Lv] > best: best = pv + arr[Lv]
                cur[ss] = best
        B2 = [Q(-1)] * JM1
        for L1 in range(L_SPLIT, 71):
            for L2 in range(L1, min(71, JM1 - L1)):
                c = arr[L1] + arr[L2]
                if c > B2[L1 + L2]: B2[L1 + L2] = c
        res = [[[Q(0)]*5 for _ in range(K_MAX + 1)] for _ in range(J_BINS)]
        for jb in range(J_BINS):
            j_lo = jb * J_STEP; j_hi = min(J_MAX, j_lo + J_STEP - 1)
            for kv in range(K_MAX + 1):
                b0 = b1 = b2 = b3 = b4 = Q(-1)
                rt = dp_t[kv]; rs = dp_s[kv]; ra = dp_all[kv]
                rs1 = dp_s[kv - 1] if kv >= 1 else None
                rs2 = dp_s[kv - 2] if kv >= 2 else None
                for jv in range(j_lo, j_hi + 1):
                    ag = arr[N - jv]
                    if rt[jv] >= 0 and rt[jv] + ag > b0: b0 = rt[jv] + ag
                    if rs[jv] >= 0 and rs[jv] + ag > b1: b1 = rs[jv] + ag
                    if rs1 is not None and jv >= L_SPLIT:
                        for L1 in range(L_SPLIT, min(71, jv - (kv - 1) + 1)):
                            if rs1[jv - L1] >= 0 and rs1[jv - L1] + arr[L1] + ag > b2: b2 = rs1[jv - L1] + arr[L1] + ag
                    if rs2 is not None and jv >= 2 * L_SPLIT:
                        for sb in range(2 * L_SPLIT, jv - (kv - 2) + 1):
                            if B2[sb] >= 0 and rs2[jv - sb] >= 0 and rs2[jv - sb] + B2[sb] + ag > b3: b3 = rs2[jv - sb] + B2[sb] + ag
                    if ra[jv] >= 0 and ra[jv] + ag > b4: b4 = ra[jv] + ag
                b1 = max(b0, b1); b2 = max(b1, b2); b3 = max(b2, b3); b4 = max(b3, b4)
                res[jb][kv] = [max(Q(0), b0), max(Q(0), b1), max(Q(0), b2), max(Q(0), b3), max(Q(0), b4)]
        return res

    Sig_lo_jks = min_sum_jks(C_in)
    eps_an_jks = max_sum_jks(eps_an)
    # Upper bound on prod G_an[L_c]: since G_an[L] == 1 for L < 10 and G_an[L] <= 1.011 for L >= 10,
    # ln(G_an[L]) <= G_an[L] - 1, or even simpler: exact product DP via max_sum on G_an[L] - 1 -> wait, exact prod DP is tiny!
    # Even simpler: G_an[L] <= 1.011 for L >= 10, and there are at most min(kv, 10) comps >= 10 -> use exact prod DP!
    G12 = [to_hi12(G_an[L]) for L in range(N + 1)]
    def max_prod_jks(arr12):
        dp_t = [[0]*JM1 for _ in range(K_MAX + 1)]; dp_t[0][0] = S12
        for ks in range(1, K_MAX + 1):
            prev = dp_t[ks - 1]; cur = dp_t[ks]
            for ss in range(ks, min(JM1, ks * (L_TINY - 1) + 1)):
                best = 0
                for Lv in range(1, min(L_TINY, ss + 1)):
                    if prev[ss - Lv]:
                        c = (prev[ss - Lv] * arr12[Lv] + S12 - 1) // S12
                        if c > best: best = c
                cur[ss] = best
        dp_s = [[0]*JM1 for _ in range(K_MAX + 1)]; dp_s[0][0] = S12
        for ks in range(1, K_MAX + 1):
            prev = dp_s[ks - 1]; cur = dp_s[ks]
            for ss in range(ks, min(JM1, ks * (L_SPLIT - 1) + 1)):
                best = 0
                for Lv in range(1, min(L_SPLIT, ss + 1)):
                    if prev[ss - Lv]:
                        c = (prev[ss - Lv] * arr12[Lv] + S12 - 1) // S12
                        if c > best: best = c
                cur[ss] = best
        dp_all = [[0]*JM1 for _ in range(K_MAX + 1)]; dp_all[0][0] = S12
        for ks in range(1, K_MAX + 1):
            prev = dp_all[ks - 1]; cur = dp_all[ks]
            for ss in range(ks, JM1):
                best = 0
                for Lv in range(1, min(71, ss + 1)):
                    if prev[ss - Lv]:
                        c = (prev[ss - Lv] * arr12[Lv] + S12 - 1) // S12
                        if c > best: best = c
                cur[ss] = best
        B2 = [0] * JM1
        for L1 in range(L_SPLIT, 71):
            for L2 in range(L1, min(71, JM1 - L1)):
                c = (arr12[L1] * arr12[L2] + S12 - 1) // S12
                if c > B2[L1 + L2]: B2[L1 + L2] = c
        res = [[[Q(1)]*5 for _ in range(K_MAX + 1)] for _ in range(J_BINS)]
        for jb in range(J_BINS):
            j_lo = jb * J_STEP; j_hi = min(J_MAX, j_lo + J_STEP - 1)
            for kv in range(K_MAX + 1):
                b0 = b1 = b2 = b3 = b4 = 0
                rt = dp_t[kv]; rs = dp_s[kv]; ra = dp_all[kv]
                rs1 = dp_s[kv - 1] if kv >= 1 else None; rs2 = dp_s[kv - 2] if kv >= 2 else None
                for jv in range(j_lo, j_hi + 1):
                    ag = arr12[N - jv]
                    if rt[jv]: b0 = max(b0, (rt[jv] * ag + S12 - 1) // S12)
                    if rs[jv]: b1 = max(b1, (rs[jv] * ag + S12 - 1) // S12)
                    if rs1 is not None and jv >= L_SPLIT:
                        for L1 in range(L_SPLIT, min(71, jv - (kv - 1) + 1)):
                            if rs1[jv - L1]: b2 = max(b2, ((rs1[jv - L1] * arr12[L1] + S12 - 1) // S12 * ag + S12 - 1) // S12)
                    if rs2 is not None and jv >= 2 * L_SPLIT:
                        for sb in range(2 * L_SPLIT, jv - (kv - 2) + 1):
                            if B2[sb] and rs2[jv - sb]: b3 = max(b3, ((rs2[jv - sb] * B2[sb] + S12 - 1) // S12 * ag + S12 - 1) // S12)
                    if ra[jv]: b4 = max(b4, (ra[jv] * ag + S12 - 1) // S12)
                b1 = max(b0, b1); b2 = max(b1, b2); b3 = max(b2, b3); b4 = max(b3, b4)
                res[jb][kv] = [Q(x, S12) for x in (b0, b1, b2, b3, b4)]
        return res
    G_an_jks = max_prod_jks(G12)

    # Analytic core for P_max_sum[m] (any <= K_MAX comps summing to m):
    # Compute exact min C_in per vertex (c_in_min_rate <= C_in[L]/L for all L=1..140!):
    c_in_min_rate = min(C_in[Lv] / Lv for Lv in range(1, N + 1))
    c_in_min_rate = rd_lo(c_in_min_rate, 10**5)
    for Lv in range(1, N + 1): assert C_in[Lv] >= c_in_min_rate * Lv, (Lv, C_in[Lv])
    # Wait: that means for ANY partition of m vertices, sum C_in[L_c] >= C_NEAR * m!!
    # And prod G_an[L_c] <= G_an[10]**(m // 10) and sum eps_an <= max(eps_an) * (m // 10)!
    # Even tighter: compute exact max prod G_an and max sum eps_an over <= K_MAX+1 comps summing to m!
    dp_G_any = [0]*(N + 1); dp_G_any[0] = S12
    dp_e_any = [Q(-1)]*(N + 1); dp_e_any[0] = Q(0)
    for _ in range(K_MAX):
        nG = dp_G_any[:]; ne = dp_e_any[:]
        for s_t in range(1, N + 1):
            bG = nG[s_t]; be = ne[s_t]
            for Lv in range(1, s_t + 1):
                if dp_G_any[s_t - Lv]:
                    cG = (dp_G_any[s_t - Lv] * G12[Lv] + S12 - 1) // S12
                    if cG > bG: bG = cG
                if dp_e_any[s_t - Lv] >= 0 and dp_e_any[s_t - Lv] + eps_an[Lv] > be: be = dp_e_any[s_t - Lv] + eps_an[Lv]
            nG[s_t] = bG; ne[s_t] = be
        dp_G_any = nG; dp_e_any = ne

    # Per-jb P_max_giant[jb][m]: complement of U (subset of non-giant comps of a forest in bin jb, so remaining non-giant size <= j_hi!)
    # So L0 >= N - j_hi, remaining non-giant comps have total size <= min(j_hi, m - (N - j_hi))!
    # Check: in bin jb, giant has size L0 >= N - j_hi, and total size of remaining comps is m in [N - j_hi, N]!
    def r1_global_hi(r):
        if r == 0: return Q(1)
        s_c = max(Q(0), 3 - 4 * r * r / (PI6 * PI6))
        v2 = sqrt_hi((1 + s_c * s_c / 3) / 4)
        if r <= Q(150, 100):
            y_a = r * r / 4 - Q(1, 36) * (r**4)
            v1 = sqrt_hi(max(Q(0), 1 - y_a))
            return rd_hi(min(v1, v2), 10**6)
        return rd_hi(v2, 10**6)

    def make_B_shell(r_a, r_b, is_far=False):
        B_sh = [S12] * (N + 1)
        r_use = r_far if is_far else r_a
        r1_sh = r1_global_hi(r_use)
        s_c = max(Q(0), 3 - 4 * r_use * r_use / (PI6 * PI6))
        r2_sh = s_c / 3
        if (not is_far) and r_use <= Q(150, 100):
            r2_sh = min(r2_sh, 1 - r_use * r_use / 6 + (r_use**4) / 72)
        r2_sh = rd_hi(min(Q(1), r2_sh), 10**6)
        B_sh[1] = min(S12, to_hi12(r1_sh)); B_sh[2] = min(S12, to_hi12(r2_sh))
        use_gcore = (not is_far) and r_b <= Q(135, 100)
        if use_gcore:
            phi_c = rd_lo(Q(2) - (sq3_hi / 2) * r_b, 10**4)
            C_max_a = 4 - r_a * r_a / 2 + (r_a**4) / 24
            C_min_b = max(Q(0), 4 - r_b * r_b / 2)
            S_max_b = rd_hi((r_b**3) / (4 * sq3_lo), 10**6)
            pts_1 = [phi_c + (half_pi - phi_c) * t / 6 for t in range(7)]
            pts_2 = [half_pi, (half_pi + UP6) / 2, UP6]
            phi_slabs = []
            for idx in range(6):
                p1, p2 = pts_1[idx], pts_1[idx + 1]
                _, c1_h, _, _ = cos_sin_q(p1); _, _, _, s2_h = cos_sin_q(p2)
                phi_slabs.append((p2 - p1, rd_lo(max(Q(0), 4 - C_max_a * c1_h - S_max_b * s2_h), 10**5)))
            for idx in range(2):
                p1, p2 = pts_2[idx], pts_2[idx + 1]
                _, c1_h, _, s1_h = cos_sin_q(p1)
                phi_slabs.append((p2 - p1, rd_lo(max(Q(0), 4 - C_min_b * c1_h - S_max_b * s1_h), 10**5)))
        for L in range(3, N + 1):
            A_L = 4 * C_FAR * L; eps_f = Q(1, 10**6) if L < 36 else Q(2, 10**8)
            b_v = (EXP_AL_HI[L] * bessel_I0_hi(rd_hi(A_L * r1_sh, 10**6)) + 5 * eps_f) / Z_lo[L]
            if is_far and L == 3: b_v = min(b_v, Q(1, 3) + Q(2, 3) * r1_sh)
            if (not is_far) and L < L_3A_MAX and r_a > 0:
                SL, c4_d = c4_cos_ub[L]
                v_m = max(1 - SL * r_a * r_a + c4_d * (r_a**4), 1 - SL * r_b * r_b + c4_d * (r_b**4))
                if v_m < 1: b_v = min(b_v, sqrt_hi(max(Q(0), v_m)))
            if use_gcore and L >= L_NEAR_MIN:
                tail_ph = sum(dw * exp_hi(C_FAR * L * ex_lo) for dw, ex_lo in phi_slabs) / (PI6 * Z_lo[L])
                g_b = GAUSS_PREF_HI[L] * exp_hi(C_NEAR * L * r_a * r_a / 2) + tail_ph + (4 * eps_f) / Z_lo[L]
                if g_b < b_v: b_v = g_b
            B_sh[L] = min(S12, to_hi12(b_v))
        return B_sh

    def shell_dp_fast(B_sh):
        dp_t = [[0]*JM1 for _ in range(K_MAX + 1)]; dp_t[0][0] = S12
        for ks in range(1, K_MAX + 1):
            prev = dp_t[ks - 1]; cur = dp_t[ks]
            for ss in range(ks, min(JM1, ks * (L_TINY - 1) + 1)):
                best = 0
                for Lv in range(1, min(L_TINY, ss + 1)):
                    pv = prev[ss - Lv]
                    if pv:
                        c = (pv * B_sh[Lv] + S12 - 1) // S12
                        if c > best: best = c
                cur[ss] = best
        dp_s = [[0]*JM1 for _ in range(K_MAX + 1)]; dp_s[0][0] = S12
        for ks in range(1, K_MAX + 1):
            prev = dp_s[ks - 1]; cur = dp_s[ks]
            for ss in range(ks, min(JM1, ks * (L_SPLIT - 1) + 1)):
                best = 0
                for Lv in range(1, min(L_SPLIT, ss + 1)):
                    pv = prev[ss - Lv]
                    if pv:
                        c = (pv * B_sh[Lv] + S12 - 1) // S12
                        if c > best: best = c
                cur[ss] = best
        dp_any = [0]*(N + 1); dp_any[0] = S12
        for _ in range(K_MAX):
            ndp = dp_any[:]
            for s_t in range(1, N + 1):
                best = ndp[s_t]
                for Lv in range(1, s_t + 1):
                    pv = dp_any[s_t - Lv]
                    if pv:
                        c = (pv * B_sh[Lv] + S12 - 1) // S12
                        if c > best: best = c
                ndp[s_t] = best
            dp_any = ndp
        dp_all = [[0]*JM1 for _ in range(K_MAX + 1)]; dp_all[0][0] = S12
        for ks in range(1, K_MAX + 1):
            prev = dp_all[ks - 1]; cur = dp_all[ks]
            for ss in range(ks, JM1):
                best = 0
                for Lv in range(1, min(71, ss + 1)):
                    pv = prev[ss - Lv]
                    if pv:
                        c = (pv * B_sh[Lv] + S12 - 1) // S12
                        if c > best: best = c
                cur[ss] = best

        B2 = [0] * JM1
        for L1 in range(L_SPLIT, 71):
            b1v = B_sh[L1]
            for L2 in range(L1, min(71, JM1 - L1)):
                c = (b1v * B_sh[L2] + S12 - 1) // S12
                if c > B2[L1 + L2]: B2[L1 + L2] = c
        res = [[[0]*5 for _ in range(K_MAX + 1)] for _ in range(J_BINS)]
        for jb in range(J_BINS):
            j_lo = jb * J_STEP; j_hi = min(J_MAX, j_lo + J_STEP - 1)
            for kv in range(K_MAX + 1):
                b0 = b1 = b2 = b3 = b4 = 0
                rt = dp_t[kv]; rs = dp_s[kv]; ra = dp_all[kv]
                rs1 = dp_s[kv - 1] if kv >= 1 else None; rs2 = dp_s[kv - 2] if kv >= 2 else None
                for jv in range(j_lo, j_hi + 1):
                    bg = B_sh[N - jv]
                    if rt[jv]: b0 = max(b0, (rt[jv] * bg + S12 - 1) // S12)
                    if rs[jv]: b1 = max(b1, (rs[jv] * bg + S12 - 1) // S12)
                    if rs1 is not None and jv >= L_SPLIT:
                        for L1 in range(L_SPLIT, min(71, jv - (kv - 1) + 1)):
                            if rs1[jv - L1]: b2 = max(b2, ((rs1[jv - L1] * B_sh[L1] + S12 - 1) // S12 * bg + S12 - 1) // S12)
                    if rs2 is not None and jv >= 2 * L_SPLIT:
                        for sb in range(2 * L_SPLIT, jv - (kv - 2) + 1):
                            if B2[sb] and rs2[jv - sb]: b3 = max(b3, ((rs2[jv - sb] * B2[sb] + S12 - 1) // S12 * bg + S12 - 1) // S12)
                    if ra[jv]: b4 = max(b4, (ra[jv] * bg + S12 - 1) // S12)
                b1 = max(b0, b1); b2 = max(b1, b2); b3 = max(b2, b3); b4 = max(b3, b4)
                res[jb][kv] = [b0, b1, b2, b3, b4]
        return res, dp_any

    B_far = make_B_shell(r_far, UP6, is_far=True)
    far_jks, far_any = shell_dp_fast(B_far)
    out_3d_hi = [[[Q(far_jks[jb][kv][st], S12) for st in range(5)] for kv in range(K_MAX + 1)] for jb in range(J_BINS)]
    # Initialize full_3d_hi, P_max_single, P_max_sum, P_max_giant_jb with ANALYTIC CORE on [0, 0.55] + far!
    full_3d_hi = [[[Q(far_jks[jb][kv][st], S12) for st in range(5)] for kv in range(K_MAX + 1)] for jb in range(J_BINS)]
    for jb in range(J_BINS):
        for kv in range(K_MAX + 1):
            for st in range(5):
                if Sig_lo_jks[jb][kv][st] < 10**8:
                    full_3d_hi[jb][kv][st] += gauss_an_int_hi(Sig_lo_jks[jb][kv][st], G_an_jks[jb][kv][st], eps_an_jks[jb][kv][st])
    P_max_single = [Q(B_far[m], S12) for m in range(N + 1)]
    P_max_sum = [Q(far_any[m], S12) for m in range(N + 1)]
    for m in range(L_GIANT_MIN, N + 1):
        P_max_single[m] += gauss_an_int_hi(C_in[m], G_an[m], eps_an[m])
        P_max_sum[m] += gauss_an_int_hi(c_in_min_rate * m, Q(dp_G_any[m], S12), dp_e_any[m])


    # ONLY 6 shells on [0.58, 0.88] + 10 mid shells on [0.88, 2.20] = 16 shells total!
    edges_in = [Q(58, 100), Q(62, 100), Q(66, 100), Q(71, 100), Q(76, 100), Q(82, 100), Q(88, 100)]
    edges_mid = [Q(88, 100), Q(93, 100), Q(99, 100), Q(106, 100), Q(114, 100), Q(124, 100),
                 Q(136, 100), Q(150, 100), Q(170, 100), Q(194, 100), Q(220, 100)]
    for edges, is_mid in ((edges_mid, True), (edges_in, False)):
        for s_idx in range(len(edges) - 1):
            r_a, r_b = edges[s_idx], edges[s_idx + 1]
            vol = (r_b**3 - r_a**3) / (3 * PI6 * PI6)
            B_sh = make_B_shell(r_a, r_b, is_far=False)
            sh_jks, sh_any = shell_dp_fast(B_sh)
            for jb in range(J_BINS):
                for kv in range(K_MAX + 1):
                    for st in range(5):
                        add_v = vol * Q(sh_jks[jb][kv][st], S12)
                        full_3d_hi[jb][kv][st] += add_v
                        if is_mid: out_3d_hi[jb][kv][st] += add_v
            for m in range(L_GIANT_MIN, N + 1):
                P_max_single[m] += vol * Q(B_sh[m], S12)
                P_max_sum[m] += vol * Q(sh_any[m], S12)


    C4_jks = max_sum_jks(C4_core_hi); eta_jks = max_sum_jks(eta_tail)
    Psi3_jks = max_sum_jks(psi3_hi); Psi7_jks = max_sum_jks(psi7_hi)

    dp_t2 = [[Q(-1)]*JM1 for _ in range(K_MAX + 1)]; dp_t2[0][0] = Q(0)
    for k2 in range(1, K_MAX + 1):
        prev = dp_t2[k2 - 1]; cur = dp_t2[k2]
        for ss in range(2*k2, min(JM1, k2 * (L_TINY - 1) + 1)):
            best = Q(-1)
            for Lv in range(2, min(L_TINY, ss + 1)):
                if prev[ss - Lv] >= 0 and prev[ss - Lv] + S_core_hi[Lv] > best: best = prev[ss - Lv] + S_core_hi[Lv]
            cur[ss] = best
    dp_s2 = [[Q(-1)]*JM1 for _ in range(K_MAX + 1)]; dp_s2[0][0] = Q(0)
    for k2 in range(1, K_MAX + 1):
        prev = dp_s2[k2 - 1]; cur = dp_s2[k2]
        for ss in range(2*k2, min(JM1, k2 * (L_SPLIT - 1) + 1)):
            best = Q(-1)
            for Lv in range(2, min(L_SPLIT, ss + 1)):
                if prev[ss - Lv] >= 0 and prev[ss - Lv] + S_core_hi[Lv] > best: best = prev[ss - Lv] + S_core_hi[Lv]
            cur[ss] = best
    dp_a2 = [[Q(-1)]*JM1 for _ in range(K_MAX + 1)]; dp_a2[0][0] = Q(0)
    for k2 in range(1, K_MAX + 1):
        prev = dp_a2[k2 - 1]; cur = dp_a2[k2]
        for ss in range(2*k2, JM1):
            best = Q(-1)
            for Lv in range(2, min(71, ss + 1)):
                if prev[ss - Lv] >= 0 and prev[ss - Lv] + S_core_hi[Lv] > best: best = prev[ss - Lv] + S_core_hi[Lv]
            cur[ss] = best
    B2_S = [Q(-1)] * JM1
    for L1 in range(L_SPLIT, 71):
        for L2 in range(L1, min(71, JM1 - L1)):
            if S_core_hi[L1] + S_core_hi[L2] > B2_S[L1 + L2]: B2_S[L1 + L2] = S_core_hi[L1] + S_core_hi[L2]

    sig_cache = {}
    R_lo = [[[[Q(0)]*5 for _ in range(K_MAX + 1)] for _ in range(K_MAX + 1)] for _ in range(J_BINS)]
    R_hi = [[[Q(1)]*5 for _ in range(K_MAX + 1)] for _ in range(J_BINS)]
    for jb in range(J_BINS):
        for st in range(5): R_lo[jb][0][0][st] = Q(1)
    for jb in range(J_BINS):
        j_lo = jb * J_STEP; j_hi = min(J_MAX, j_lo + J_STEP - 1)
        for kv in range(1, K_MAX + 1):
            # NO artificial max(Q(1), ...) clamp! full_3d_hi / P_140 IS a rigorous upper bound on R(F)!
            for st in range(5): R_hi[jb][kv][st] = full_3d_hi[jb][kv][st] / P_140
            for k1v in range(kv + 1):
                k2_all = kv - k1v
                for st in range(5):
                    best_S = Q(-1)
                    for jv in range(max(j_lo, kv), j_hi + 1):
                        rem = jv - k1v
                        if rem < 2 * k2_all: continue
                        sg = k1v * S_core_hi[1] + S_core_hi[N - jv]
                        if st == 0:
                            if dp_t2[k2_all][rem] >= 0 and sg + dp_t2[k2_all][rem] > best_S: best_S = sg + dp_t2[k2_all][rem]
                        elif st == 1:
                            if dp_s2[k2_all][rem] >= 0 and sg + dp_s2[k2_all][rem] > best_S: best_S = sg + dp_s2[k2_all][rem]
                        elif st == 2:
                            if k2_all >= 1 and rem >= L_SPLIT:
                                rs = dp_s2[k2_all - 1]
                                for L1 in range(L_SPLIT, min(71, rem - 2*(k2_all - 1) + 1)):
                                    if rs[rem - L1] >= 0 and sg + rs[rem - L1] + S_core_hi[L1] > best_S: best_S = sg + rs[rem - L1] + S_core_hi[L1]
                        elif st == 3:
                            if k2_all >= 2 and rem >= 2 * L_SPLIT:
                                rs = dp_s2[k2_all - 2]
                                for sb in range(2 * L_SPLIT, rem - 2*(k2_all - 2) + 1):
                                    if B2_S[sb] >= 0 and rs[rem - sb] >= 0 and sg + rs[rem - sb] + B2_S[sb] > best_S: best_S = sg + rs[rem - sb] + B2_S[sb]
                        else:
                            if dp_a2[k2_all][rem] >= 0 and sg + dp_a2[k2_all][rem] > best_S: best_S = sg + dp_a2[k2_all][rem]
                    if best_S < 0:
                        R_lo[jb][kv][k1v][st] = R_lo[jb][kv][k1v][st - 1] if st > 0 else Q(0)
                        continue
                    Sig_hi = rd_hi(best_S, 10**5)
                    gc = sig_cache.get(Sig_hi)
                    if gc is None:
                        G_lo_v = rd_lo(Q(2) / (2 * UP6 * Sig_hi * sqrt_hi(2 * UP6 * Sig_hi)), 10**12)
                        sr = sqrt_hi(Sig_hi) * r0_core; sr_lo = sqrt_lo(Sig_hi) * r0_core
                        cm_v = rd_hi(sqrt_hi(Q(2) / PI6) * (sr + Q(1) / sr_lo) * exp_hi(rd_lo(Sig_hi * r0_2 / 2, 10**6)), 10**12)
                        gc = (G_lo_v, cm_v)
                        sig_cache[Sig_hi] = gc
                    G_lo, core_miss = gc
                    q_pen = C4_jks[jb][kv][st] * 15 / (Sig_hi * Sig_hi)
                    p3 = Psi3_jks[jb][kv][st]; p7 = Psi7_jks[jb][kv][st]
                    ph_pen = (p3*p3 * 105 / (Sig_hi**3) + 2*p3*p7 * 10395 / (Sig_hi**5) + p7*p7 * 2027025 / (Sig_hi**7)) / 2
                    P_lo = (1 - eta_jks[jb][kv][st]) * G_lo * max(Q(0), 1 - core_miss - q_pen - ph_pen) - out_3d_hi[jb][kv][st]
                    R_lo[jb][kv][k1v][st] = max(Q(0), P_lo / P_140)
                for st in range(1, 5):
                    if R_lo[jb][kv][k1v][st - 1] > 0 and R_lo[jb][kv][k1v][st] > R_lo[jb][kv][k1v][st - 1]:
                        R_lo[jb][kv][k1v][st] = R_lo[jb][kv][k1v][st - 1]
            for st in range(5):
                for k1v in range(1, kv + 1):
                    if R_lo[jb][kv][k1v - 1][st] > 0 and R_lo[jb][kv][k1v][st] > R_lo[jb][kv][k1v - 1][st]:
                        R_lo[jb][kv][k1v][st] = R_lo[jb][kv][k1v - 1][st]

    R_lo_min_jb = [
        min(R_lo[jb][kv][k1v][4] for kv in range(1, K_MAX + 1) for k1v in range(kv + 1) if R_lo[jb][kv][k1v][4] > 0)
        for jb in range(J_BINS)
    ]
    R_lo_min = min(R_lo_min_jb)



    # STEP 3.5: MGF boxes with per-jb R_lo_min_jb!
    dp_mp = []; dp_mn = []
    for li in range(len(LAMS_MGF)):
        mp_arr = mgf_pos[li]; mn_arr = mgf_neg[li]
        dpp = [0]*(N + 1); dpp[0] = S12; dpn = [0]*(N + 1); dpn[0] = S12
        for _ in range(K_MAX):
            ndpp = dpp[:]; ndpn = dpn[:]
            for s_t in range(1, N + 1):
                bp = ndpp[s_t]; bn = ndpn[s_t]
                for Lv in range(1, s_t + 1):
                    if dpp[s_t - Lv]:
                        cp = (dpp[s_t - Lv] * mp_arr[Lv] + S12 - 1) // S12
                        if cp > bp: bp = cp
                    if dpn[s_t - Lv]:
                        cn = (dpn[s_t - Lv] * mn_arr[Lv] + S12 - 1) // S12
                        if cn > bn: bn = cn
                ndpp[s_t] = bp; ndpn[s_t] = bn
            dpp = ndpp; dpn = ndpn
        dp_mp.append(dpp); dp_mn.append(dpn)

    # For a forest with giant size i (so non-giant size j = N - i, bin jb = j // J_STEP):
    #   bf_single_i[i] = P_max_single[i] / (R_lo_min_jb[jb] * P_140)   (when i >= L_GIANT_MIN)
    #   bf_sum_i[i] = P_max_sum[N - i] / (R_lo_min_jb[jb] * P_140)     (when N - i >= L_GIANT_MIN)
    #   AND conservative global bf_single[m], bf_sum[m] (dividing by R_lo_min) for general m (used in Ed3s/Ed4s where j is arbitrary)!
    bf_single = [Q(0)]*(N + 1); bf_sum = [Q(0)]*(N + 1)
    bf_single_i = [Q(0)]*(N + 1); bf_sum_i = [Q(0)]*(N + 1)
    for m in range(L_GIANT_MIN, N + 1):
        bf_single[m] = P_max_single[m] / (R_lo_min * P_140)
        bf_sum[m] = P_max_sum[m] / (R_lo_min * P_140)
    for iv in range(L_GIANT_MIN, N + 1):
        jv = N - iv; jb = jv // J_STEP
        rlo_v = R_lo_min_jb[jb]
        bf_single_i[iv] = P_max_single[iv] / (rlo_v * P_140)
        if jv >= L_GIANT_MIN:
            bf_sum_i[iv] = P_max_sum[jv] / (rlo_v * P_140)

    # Multi-Delta tails tail_B_multi[i][Del] for Del in 4..14 AND standard Delta_i, Delta4_i!
    DEL_LIST = tuple(range(4, 21))
    tail_B_multi = [{} for _ in range(N + 1)]
    Delta_i = [0]*(N + 1); tail_B_i = [Q(0)]*(N + 1)
    Delta4_i = [0]*(N + 1); tail_B4_i = [Q(0)]*(N + 1)
    for i in range(1, N + 1):
        j = N - i
        if j == 0: continue
        use_single = (i <= j)
        bf_v = (bf_sum_i[i] if (i >= L_GIANT_MIN and j >= L_GIANT_MIN) else bf_sum[j]) if use_single else (bf_single_i[i] if i >= L_GIANT_MIN else bf_single[i])
        m = i if use_single else j
        def p_tail(Del):
            best = Q(1)
            for li, lam in enumerate(LAMS_MGF):
                mp = Q(mgf_pos[li][m] if use_single else dp_mp[li][m], S12)
                mn = Q(mgf_neg[li][m] if use_single else dp_mn[li][m], S12)
                cand = 4 * bf_v * (mp + mn) * exp_hi(lam * Del)
                if cand < best: best = cand
            return best
        for Del in DEL_LIST:
            tail_B_multi[i][Del] = p_tail(Del)
        for Del in range(5, 18):
            pt = p_tail(Del)
            if pt <= Q(12, 1000): Delta_i[i] = Del; tail_B_i[i] = pt; break
        else: Delta_i[i] = 18; tail_B_i[i] = p_tail(18)
        for Del in range(5, 20):
            pt = p_tail(Del)
            if pt <= Q(2, 10000): Delta4_i[i] = Del; tail_B4_i[i] = pt; break
        else: Delta4_i[i] = 18; tail_B4_i[i] = p_tail(18)

    # STEP 4: Kirchhoff (with R_max_B4[i] too!)
    E_sq_lc = [Q(0)]*(N + 1); dp_a15 = [Q(-1)]*(N + 1); dp_a15[0] = Q(0)
    for _ in range(K_MAX):
        ndp = dp_a15[:]
        for s_t in range(1, N + 1):
            best = ndp[s_t]
            for Lv in range(1, s_t + 1):
                if dp_a15[s_t - Lv] >= 0 and dp_a15[s_t - Lv] + a15[Lv] > best: best = dp_a15[s_t - Lv] + a15[Lv]
            ndp[s_t] = best
        dp_a15 = ndp
    for m in range(1, N + 1): E_sq_lc[m] = rd_hi(dp_a15[m], 10**8)
    dp_m4 = [Q(-1)]*(N + 1); dp_m4[0] = Q(0); dp_v1 = [Q(-1)]*(N + 1); dp_v1[0] = Q(0)
    for _ in range(K_MAX):
        nm4 = dp_m4[:]; nv1 = dp_v1[:]
        for s_t in range(1, N + 1):
            bm = nm4[s_t]; bv = nv1[s_t]
            for Lv in range(1, s_t + 1):
                if dp_m4[s_t - Lv] >= 0 and dp_m4[s_t - Lv] + m4_X0[Lv] > bm: bm = dp_m4[s_t - Lv] + m4_X0[Lv]
                if dp_v1[s_t - Lv] >= 0 and dp_v1[s_t - Lv] + sig2_ex[Lv] / 3 > bv: bv = dp_v1[s_t - Lv] + sig2_ex[Lv] / 3
            nm4[s_t] = bm; nv1[s_t] = bv
        dp_m4 = nm4; dp_v1 = nv1
    E_d4_unc_forest = [rd_hi(16 * (dp_m4[m] + 3 * dp_v1[m] * dp_v1[m]), 10**8) for m in range(N + 1)]
    E_d4_unc_single = [rd_hi(16 * m4_X0[m], 10**8) for m in range(N + 1)]
    eq_cnt = 1225; inter1_a = 1225 * 34; disj_cnt = 1225*1225 - eq_cnt - 4*inter1_a
    D35_4 = 35**4; D1190_3 = 1190**3; D1190_4 = 1190**4; D35_1190_3 = 35 * D1190_3
    PERMS_12 = tuple(p for p in permutations(range(4)) if p[0] < p[3])
    OTH_3 = ((1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2))
    DISJ_3 = ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2))
    INC_TRIPS = tuple((i, j, l) for i in range(4) for j in range(4) if j != i for l in range(j + 1, 4) if l != i)
    REM_3 = tuple(tuple(b for b in range(4) if b != a) for a in range(4))
    REM_PAIRS = tuple(tuple((REM_3[a][i1], REM_3[a][i2], REM_3[a][3 - i1 - i2]) for i1 in range(3) for i2 in range(i1 + 1, 3)) for a in range(4))
    ALL_PAIRS_4 = ((0,1,2,3), (0,2,1,3), (0,3,1,2), (1,2,0,3), (1,3,0,2), (2,3,0,1))
    def kirchhoff_raw(st, need_var=False, check_inc=False):
        s0, s1, s2, s3 = st; m = s0 + s1 + s2 + s3
        if s0 == 0:
            nz = [x for x in st if x > 0]; k = len(nz)
            if k <= 1: return 0, 0, 0, 0, 0, 0
            if k == 2: a, b = nz; return 0, ((a + b - 1) * SC_P + a * b - 1) // (a * b), 0, 0, 0, 0
            a0, a1, a2 = nz; d0, d1, d2 = m - a0, m - a1, m - a2
            m00 = a1*d1; m01 = -a1*a2; m11 = a2*d2; det = m00*m11 - m01*m01
            i0 = (a0 - 1)*SC_P // (a0*d0); i1 = (a1 - 1)*SC_P // (a1*d1); i2 = (a2 - 1)*SC_P // (a2*d2)
            g11 = m11*SC_P // det; g12 = (-m01)*SC_P // det; g22 = m00*SC_P // det
            r01 = i0 + i1 + 2 + g11 + 1; r02 = i0 + i2 + 2 + g22 + 1; r12 = i1 + i2 + 2 + g11 + g22 + 2 - 2*g12
            Rm = max(r01, r02, r12)
            t0l = i0 + g12; t0h = i0 + 1 + g12 + 1; t1l = i1 + g11 - g12 - 1; t1h = i1 + 1 + g11 + 1 - g12
            t2l = i2 + g22 - g12 - 1; t2h = i2 + 1 + g22 + 1 - g12
            p0 = (r01*r02 + SC_P - 1)//SC_P - (0 if t0l <= 0 <= t0h else min(t0l*t0l, t0h*t0h)//SC_P)
            p1 = (r01*r12 + SC_P - 1)//SC_P - (0 if t1l <= 0 <= t1h else min(t1l*t1l, t1h*t1h)//SC_P)
            p2 = (r02*r12 + SC_P - 1)//SC_P - (0 if t2l <= 0 <= t2h else min(t2l*t2l, t2h*t2h)//SC_P)
            cmin = min(a0*a1, a0*a2, a1*a2)
            return cmin * (p0 + p1 + p2), Rm, 0, 0, 0, (a0*a1*a2*(p0+p1+p2) if check_inc else 0)
        d0, d1, d2, d3 = m - s0, m - s1, m - s2, m - s3
        a00 = s1*d1; a01 = -s1*s2; a02 = -s1*s3; a11 = s2*d2; a12 = -s2*s3; a22 = s3*d3
        c00 = a11*a22 - a12*a12; c01 = -(a01*a22 - a12*a02); c02 = a01*a12 - a11*a02
        c11 = a00*a22 - a02*a02; c12 = -(a00*a12 - a01*a02); c22 = a00*a11 - a01*a01
        det = a00*c00 + a01*c01 + a02*c02
        id0 = (s0-1)*SC_P//(s0*d0); id1 = (s1-1)*SC_P//(s1*d1); id2 = (s2-1)*SC_P//(s2*d2); id3 = (s3-1)*SC_P//(s3*d3)
        g11 = c00*SC_P//det; g12 = c01*SC_P//det; g13 = c02*SC_P//det
        g22 = c11*SC_P//det; g23 = c12*SC_P//det; g33 = c22*SC_P//det
        r01_l = id0 + id1 + g11 - 2; r01_h = id0 + id1 + g11 + 3
        r02_l = id0 + id2 + g22 - 2; r02_h = id0 + id2 + g22 + 3
        r03_l = id0 + id3 + g33 - 2; r03_h = id0 + id3 + g33 + 3
        r12_l = id1 + id2 + g11 + g22 - 2*g12 - 2; r12_h = id1 + id2 + g11 + g22 - 2*g12 + 4
        r13_l = id1 + id3 + g11 + g33 - 2*g13 - 2; r13_h = id1 + id3 + g11 + g33 - 2*g13 + 4
        r23_l = id2 + id3 + g22 + g33 - 2*g23 - 2; r23_h = id2 + id3 + g22 + g33 - 2*g23 + 4
        Rm = max(r01_h, r02_h, r03_h, r12_h, r13_h, r23_h)
        id_lo = (id0, id1, id2, id3); id_hi = (id0+1, id1+1, id2+1, id3+1)
        g_lo = ((0,0,0,0), (0,g11,g12,g13), (0,g12,g22,g23), (0,g13,g23,g33))
        g_hi = ((1,1,1,1), (1,g11+1,g12+1,g13+1), (1,g12+1,g22+1,g23+1), (1,g13+1,g23+1,g33+1))
        R_hi_m = ((0,r01_h,r02_h,r03_h), (r01_h,0,r12_h,r13_h), (r02_h,r12_h,0,r23_h), (r03_h,r13_h,r23_h,0))
        R_lo_m = ((0,r01_l,r02_l,r03_l), (r01_l,0,r12_l,r13_l), (r02_l,r12_l,0,r23_l), (r03_l,r13_l,r23_l,0))
        Eg_hi = 0; inc_hi = 0; g4_lo_s = 0; g4_hi_s = 0
        g3_lo_acc = [0, 0, 0, 0]; g3_hi_acc = [0, 0, 0, 0]
        for i, j, l in INC_TRIPS:
            t_lo = id_lo[i] + g_lo[i][i] - g_hi[i][l] - g_hi[j][i] + g_lo[j][l]
            t_hi = id_hi[i] + g_hi[i][i] - g_lo[i][l] - g_lo[j][i] + g_hi[j][l]
            t2_lo = 0 if (t_lo <= 0 <= t_hi) else (t_lo*t_lo if abs(t_lo) < abs(t_hi) else t_hi*t_hi) // SC_P
            pi_h = (R_hi_m[i][j]*R_hi_m[i][l] + SC_P - 1) // SC_P - t2_lo
            cmin = min(st[i]*st[j], st[i]*st[l], st[j]*st[l])
            Eg_hi += cmin * pi_h
            if check_inc: inc_hi += st[i] * st[j] * st[l] * pi_h
            if need_var:
                ta = max(abs(t_lo), abs(t_hi)); t2_hi = (ta*ta + SC_P - 1) // SC_P
                pi_l = (R_lo_m[i][j]*R_lo_m[i][l]) // SC_P - t2_hi
                om = 6 - i - j - l
                g3_lo_acc[om] += pi_l; g3_hi_acc[om] += pi_h
                g4_lo_s += (pi_l * inc_12) // SC_P; g4_hi_s += (pi_h * inc_12 + SC_P - 1) // SC_P
        n0_ub = s0 * s1
        for a, b, c, d in DISJ_3:
            t_lo = g_lo[a][c] - g_hi[a][d] - g_hi[b][c] + g_lo[b][d]
            t_hi = g_hi[a][c] - g_lo[a][d] - g_lo[b][c] + g_hi[b][d]
            t2_lo = 0 if (t_lo <= 0 <= t_hi) else (t_lo*t_lo if abs(t_lo) < abs(t_hi) else t_hi*t_hi) // SC_P
            pd_h = (R_hi_m[a][b]*R_hi_m[c][d] + SC_P - 1) // SC_P - t2_lo
            Eg_hi += n0_ub * pd_h
            if need_var:
                ta = max(abs(t_lo), abs(t_hi)); t2_hi = (ta*ta + SC_P - 1) // SC_P
                pd_l = (R_lo_m[a][b]*R_lo_m[c][d]) // SC_P - t2_hi
                g4_lo_s += (pd_l * dis_12) // SC_P; g4_hi_s += (pd_h * dis_12 + SC_P - 1) // SC_P
        if not need_var: return Eg_hi, Rm, 0, 0, 0, inc_hi
        sub_3e_hi = 0; sub_3e_lo = 0
        for a in range(4):
            b0, b1, b2 = OTH_3[a]
            pr_h = ((R_hi_m[a][b0]*R_hi_m[a][b1] + SC_P - 1)//SC_P * R_hi_m[a][b2] + SC_P - 1)//SC_P
            pr_l = ((R_lo_m[a][b0]*R_lo_m[a][b1])//SC_P * R_lo_m[a][b2])//SC_P
            sub_3e_hi += (pr_h * (3 * inc_12) + SC_P - 1) // SC_P; sub_3e_lo += (pr_l * (3 * inc_12)) // SC_P
        w_p3 = 2 * inc_12 + dis_12
        for p0, p1, p2, p3 in PERMS_12:
            pr_h = ((R_hi_m[p0][p1]*R_hi_m[p1][p2] + SC_P - 1)//SC_P * R_hi_m[p2][p3] + SC_P - 1)//SC_P
            pr_l = ((R_lo_m[p0][p1]*R_lo_m[p1][p2])//SC_P * R_lo_m[p2][p3])//SC_P
            sub_3e_hi += (pr_h * w_p3 + SC_P - 1) // SC_P; sub_3e_lo += (pr_l * w_p3) // SC_P
        g4_lo_12 = max(0, g4_lo_s - sub_3e_hi); g4_hi_12 = max(0, g4_hi_s - sub_3e_lo)
        g3_lo_12 = ((g3_lo_acc[0]*inc_12)//SC_P, (g3_lo_acc[1]*inc_12)//SC_P, (g3_lo_acc[2]*inc_12)//SC_P, (g3_lo_acc[3]*inc_12)//SC_P)
        g3_hi_12 = ((g3_hi_acc[0]*inc_12 + SC_P - 1)//SC_P, (g3_hi_acc[1]*inc_12 + SC_P - 1)//SC_P, (g3_hi_acc[2]*inc_12 + SC_P - 1)//SC_P, (g3_hi_acc[3]*inc_12 + SC_P - 1)//SC_P)
        q0, q1, q2, q3 = 35 - s0, 35 - s1, 35 - s2, 35 - s3; q = (q0, q1, q2, q3)
        p2 = (s0*(s0-1), s1*(s1-1), s2*(s2-1), s3*(s3-1))
        r2 = (s0*q0, s1*q1, s2*q2, s3*q3)
        q2t = (q0*(q0-1), q1*(q1-1), q2*(q2-1), q3*(q3-1))
        p_all = s0*s1*s2*s3; g4h2 = g4_hi_12*g4_hi_12
        mu_num = B * (g4_lo_12*p_all + g3_lo_12[0]*q0*s1*s2*s3 + g3_lo_12[1]*q1*s0*s2*s3 + g3_lo_12[2]*q2*s0*s1*s3 + g3_lo_12[3]*q3*s0*s1*s2)
        e_eq_n = g4h2*p_all + g3_hi_12[0]*g3_hi_12[0]*q0*s1*s2*s3 + g3_hi_12[1]*g3_hi_12[1]*q1*s0*s2*s3 + g3_hi_12[2]*g3_hi_12[2]*q2*s0*s1*s3 + g3_hi_12[3]*g3_hi_12[3]*q3*s0*s1*s2
        e_i1_n = 0
        for a in range(4):
            r0, r1, r2i = REM_3[a]; pb2_all = p2[r0]*p2[r1]*p2[r2i]; s_in = g4h2*pb2_all
            for d, o0, o1 in ((r0, r1, r2i), (r1, r0, r2i), (r2i, r0, r1)):
                gd = g3_hi_12[d]; s_in += (2*g4_hi_12*gd*r2[d] + gd*gd*q2t[d])*p2[o0]*p2[o1]
            for d, e, f in REM_PAIRS[a]: s_in += 2*g3_hi_12[d]*g3_hi_12[e]*r2[d]*r2[e]*p2[f]
            e_i1_n += q[a]*g3_hi_12[a]*g3_hi_12[a]*pb2_all + st[a]*s_in
        e_disj_n = g4h2*p2[0]*p2[1]*p2[2]*p2[3]
        for d in range(4):
            o0, o1, o2 = OTH_3[d]; gd = g3_hi_12[d]
            e_disj_n += (2*g4_hi_12*gd*r2[d] + gd*gd*q2t[d])*p2[o0]*p2[o1]*p2[o2]
        for d, e, o0, o1 in ALL_PAIRS_4:
            e_disj_n += 2*g3_hi_12[d]*g3_hi_12[e]*r2[d]*r2[e]*p2[o0]*p2[o1]
        t_eq = (eq_cnt * e_eq_n + D35_4 * S12 - 1) // (D35_4 * S12)
        t_i1 = (inter1_a * e_i1_n + D35_1190_3 * S12 - 1) // (D35_1190_3 * S12)
        t_dj = (disj_cnt * e_disj_n + D1190_4 * S12 - 1) // (D1190_4 * S12)
        t_mu2 = (mu_num * mu_num) // (D35_4 * D35_4 * S12)
        return Eg_hi, Rm, mu_num, max(0, t_eq + t_i1 + t_dj - t_mu2), max(g3_hi_12), inc_hi

    mu_bal_num = [0]*(N + 1); lo4 = [36]*(N + 1); hi4 = [-1]*(N + 1)
    for iv in range(44, N + 1):
        qb, rb = divmod(iv, 4)
        st_b = tuple(sorted([qb + (1 if a < rb else 0) for a in range(4)]))
        _, _, mu_bal_num[iv], _, _, _ = kirchhoff_raw(st_b, need_var=True)
        lo4[iv] = max(1, (iv - 4 * Delta4_i[iv] + 3) // 4)
        hi4[iv] = min(35, (iv + 4 * Delta4_i[iv]) // 4)
    for s0 in range(36):
        for s1 in range(s0, 36):
            for s2 in range(s1, 36):
                for s3 in range(max(s2, 3 - s0 - s1 - s2), min(35, 70 - s0 - s1 - s2) + 1):
                    _, _, _, _, _, inc_h = kirchhoff_raw((s0, s1, s2, s3), need_var=False, check_inc=True)
                    assert inc_h <= (s0 + s1 + s2 + s3 - 1) * SC_P
    Eg_raw = [0]*(N + 1); Rm_raw = [0]*(N + 1); Rm_b4 = [0]*(N + 1)
    vc_raw = [0]*(N + 1); c1_raw = [0]*(N + 1); mu_raw = [0]*(N + 1)
    kap_num = [0]*(N + 1); kap_den = [1]*(N + 1)
    for i0 in range(36):
        for i1 in range(i0, 36):
            for i2 in range(i1, 36):
                for i3 in range(max(i2, L_GIANT_MIN - i0 - i1 - i2), 36):
                    iv = i0 + i1 + i2 + i3
                    in_b4 = (lo4[iv] <= i0 and i3 <= hi4[iv])
                    Eg, Rm, mu_n, vc_n, c1_n, _ = kirchhoff_raw((i0, i1, i2, i3), need_var=in_b4)
                    if Eg > Eg_raw[iv]: Eg_raw[iv] = Eg
                    if Rm > Rm_raw[iv]: Rm_raw[iv] = Rm
                    if in_b4:
                        if Rm > Rm_b4[iv]: Rm_b4[iv] = Rm
                        if vc_n > vc_raw[iv]: vc_raw[iv] = vc_n
                        if c1_n > c1_raw[iv]: c1_raw[iv] = c1_n
                        if mu_n > mu_raw[iv]: mu_raw[iv] = mu_n
                        diff_n = mu_bal_num[iv] - mu_n
                        if diff_n > 0:
                            d2_16 = (4*i0 - iv)**2 + (4*i1 - iv)**2 + (4*i2 - iv)**2 + (4*i3 - iv)**2
                            if d2_16 > 0 and diff_n * kap_den[iv] > kap_num[iv] * d2_16:
                                kap_num[iv] = diff_n; kap_den[iv] = d2_16
    E_giant_glob = [Q(Eg_raw[iv], SC_P) for iv in range(N + 1)]
    R_max_glob = [Q(Rm_raw[iv], SC_P) for iv in range(N + 1)]
    R_max_b4 = [Q(Rm_b4[iv], SC_P) for iv in range(N + 1)]
    mu_lo_L4 = [Q(0)]*(N + 1); var_hi_L4 = [Q(1)]*(N + 1); c1_hi_L4 = [Q(1)]*(N + 1)
    for iv in range(44, N + 1):
        jv = N - iv
        mu_bal_v = Q(mu_bal_num[iv], D35_4 * S12); c1_v = Q(c1_raw[iv], S12)
        if jv == 0:
            mu_lo_L4[iv] = mu_bal_v; var_hi_L4[iv] = Q(1, 10**12); c1_hi_L4[iv] = c1_v; continue
        mu_max_v = Q(mu_raw[iv], D35_4 * S12); vc_max_v = Q(vc_raw[iv], S12)
        kap_v = Q(kap_num[iv] * 16, kap_den[iv] * D35_4 * S12)
        E_d2 = a15[iv] if iv <= jv else E_sq_lc[jv]
        E_d4 = (bf_sum_i[iv] * E_d4_unc_single[iv]) if iv <= jv else (bf_single_i[iv] * E_d4_unc_forest[jv])
        mu_lo_L4[iv] = max(Q(0), mu_bal_v - kap_v * E_d2 - tail_B4_i[iv] * mu_max_v)
        var_hi_L4[iv] = vc_max_v + kap_v * kap_v * E_d4 + tail_B4_i[iv] * mu_max_v * mu_max_v
        c1_hi_L4[iv] = c1_v
    return {
        'R_lo': R_lo, 'R_hi': R_hi, 'R_lo_min': R_lo_min, 'L_SPLIT': L_SPLIT, 'L_TINY': L_TINY, 'NB_MAX': NB_MAX,
        'DEL_LIST': DEL_LIST, 'tail_B_multi': tail_B_multi,
        'Delta_i': Delta_i, 'tail_B_i': tail_B_i, 'Delta4_i': Delta4_i, 'tail_B4_i': tail_B4_i,
        'a15': a15, 'E_sq_lc': E_sq_lc, 'E_d4_unc_single': E_d4_unc_single, 'E_d4_unc_forest': E_d4_unc_forest,
        'bf_single': bf_single, 'bf_sum': bf_sum, 'bf_single_i': bf_single_i, 'bf_sum_i': bf_sum_i,
        'E_giant_glob': E_giant_glob, 'R_max_glob': R_max_glob, 'R_max_b4': R_max_b4,
        'mu_lo_L4': mu_lo_L4, 'var_hi_L4': var_hi_L4, 'c1_hi_L4': c1_hi_L4,
    }

def self_deg_q(L):
    q, rem = divmod(L, 4)
    return Q(L * L - (rem * (q + 1) ** 2 + (4 - rem) * q * q), L)


def min_e2_e3_other3(i, Delta):
    lo = max(0, (i - 4 * Delta + 3) // 4)
    hi = min(M, (i + 4 * Delta) // 4)
    min_e2 = 10**18
    min_e3 = 10**18
    min_i = hi
    for ia in range(lo, hi + 1):
        rem = i - ia
        for ib in range(lo, hi + 1):
            for ic in range(ib, hi + 1):
                id_ = rem - ib - ic
                if ic <= id_ <= hi:
                    e2 = ib * ic + ib * id_ + ic * id_
                    e3 = ib * ic * id_
                    if e2 < min_e2:
                        min_e2 = e2
                    if e3 < min_e3:
                        min_e3 = e3
                    if ib < min_i:
                        min_i = ib
    return min_e2, min_e3, min_i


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
        assert 2 * weight((WIDE[-1],), cats, aux="43", split_pair=pair) == 3 * weight(
            (WIDE[-1],), cats, aux="odd", split_pair=pair
        )

    for wm in WIDE:
        a0_eh = PAIR[wm] / raw_weights[len(wm)]
        lo_a, hi_a = (Q(155, 1000), Q(185, 1000)) if len(wm) == 3 else (Q(130, 1000), Q(160, 1000))
        assert lo_a <= a0_eh <= hi_a

    inc_fac = Q(1033336, 1000000)
    dis_fac = Q(1050359, 1000000)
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
                assert w_a43 >= wt_m * plain_43 * Q(9668, 10000)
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
                        assert w_a43 >= wt_mw * plain_43 * Q(9668, 10000)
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
                        assert w_a43 >= wt_sp * plain_43 * Q(9668, 10000)
                        assert 2 * w_a43 == 3 * weight(mark + (WIDE[-1],), cats, aux="odd", split_pair=pair)
                    else:
                        assert wt_sp >= w**2 * w4p_raw * m2w_fac

    # Verify TD(4, 35) point degrees and exact per-part pairwise line intersections directly from LINES!
    assert all(sum(v in line for line in LINES) == M for v in range(N))
    eq = disj = 0
    inter1_by_part = [0, 0, 0, 0]
    for a_i in range(B):
        la = LINES[a_i]
        for b_i in range(B):
            lb = LINES[b_i]
            hits = [p for p in range(4) if la[p] == lb[p]]
            nh = len(hits)
            if nh == 4:
                eq += 1
            elif nh == 1:
                inter1_by_part[hits[0]] += 1
            elif nh == 0:
                disj += 1
            else:
                raise AssertionError(nh)
    assert eq == B and inter1_by_part == [B * (M - 1)] * 4 and disj == B * B - eq - 4 * B * (M - 1)

    add3 = cparams["add3"]
    add4 = cparams["add4"]
    step_2e = cparams["step_2e"]
    step_2w = cparams["step_2w"]
    step_3e = cparams["step_3e"]
    step_3w = cparams["step_3w"]
    f_add3 = exp_lo(add3) if add3 >= 0 else exp_pos_lo(-add3)
    f_add4 = exp_lo(add4) if add4 >= 0 else exp_pos_lo(-add4)
    f_add3 = Q(f_add3.numerator * 10**7 // f_add3.denominator, 10**7)
    f_add4 = Q(f_add4.numerator * 10**7 // f_add4.denominator, 10**7)
    w3 = w3_raw * f_add3
    w4 = w4_raw * f_add4
    w4p = w4p_raw * f_add4
    ratio_sp = w4p / w4
    attach = Q(4 * M, 3) * (3 * w3 + w4)
    skip = w3 / (3 * w3 + w4)
    u = (1 - skip) / M
    f10 = 2 * skip + (ratio_sp / 2) * (1 - 3 * skip)
    u_self = (1 - f10) / M

    # Exact log constants for 2-edge bonuses (with E+Q!) & aux_den = 562 verification!
    inc_log = Q(32791, 1000000)
    dis_log = Q(49131, 1000000)
    assert 1 / exp_lo(inc_log) <= inc_fac
    assert 1 / exp_lo(dis_log) <= dis_fac
    aux_den = 562
    aux_short_1 = 186
    aux_short_2 = 79
    assert (B // PARTS) - Q(aux_short_1, 10000) * R - R // 3 - 1 >= aux_den
    assert 1 / exp_lo(step_2w + Q(2 * aux_short_2, 10000 * aux_den)) <= m1w_fac
    assert 1 / exp_lo(step_3w + Q(2 * 943, 1000 * aux_den)) <= m2w_fac
    assert 1 / exp_lo(step_3e + Q(2 * 943, 1000 * aux_den)) <= trip_fac

    # Verify all 10 fixed-line inequalities for Facet 1 (c0=1, d_self=1-f10, d_other=1-skip, lam<=1/2)!
    d_self = 1 - f10
    d_other = 1 - skip
    assert 1 - 2 * d_self <= Q(1, 3) and 1 - 3 * d_self <= 0
    assert 1 - d_other <= skip and 1 - d_other / 2 <= skip + (1 - skip) / 2
    assert 1 - d_self - d_other / 2 <= skip / 2
    assert 1 - 2 * d_self - d_other / 2 <= 0
    assert 1 - d_self - d_other <= 0 and 1 - 3 * d_other / 2 <= 0

    # Certify all 4 TD(4, 35) probabilistic/analytic/combinatorial lemmas in pure integer arithmetic!
    L_GIANT_MIN = N - J_MAX
    J_STEP = 8
    J_BINS = (J_MAX // J_STEP) + 1
    L_cert = certify_td35_lemmas(32791 * 10**6, 49131 * 10**6)
    R_lo = L_cert["R_lo"]
    R_hi = L_cert["R_hi"]
    L_SPLIT = L_cert["L_SPLIT"]
    L_TINY = L_cert["L_TINY"]
    DEL_LIST = L_cert["DEL_LIST"]
    tail_B_multi = L_cert["tail_B_multi"]
    Delta_i = L_cert["Delta_i"]
    tail_B_i = L_cert["tail_B_i"]
    tail_B4_i = L_cert["tail_B4_i"]
    a15 = L_cert["a15"]
    E_sq_lc = L_cert["E_sq_lc"]
    E_d4_unc_single = L_cert["E_d4_unc_single"]
    E_d4_unc_forest = L_cert["E_d4_unc_forest"]
    bf_single = L_cert["bf_single"]
    bf_sum = L_cert["bf_sum"]
    bf_single_i = L_cert["bf_single_i"]
    bf_sum_i = L_cert["bf_sum_i"]
    E_giant_glob = L_cert["E_giant_glob"]
    R_max_glob = L_cert["R_max_glob"]
    R_max_b4 = L_cert["R_max_b4"]
    mu_lo_L4 = L_cert["mu_lo_L4"]
    var_hi_L4 = L_cert["var_hi_L4"]
    c1_hi_L4 = L_cert["c1_hi_L4"]

    COMB = [[comb(a, b) if 0 <= b <= a else 0 for b in range(N + 1)] for a in range(N + 1)]
    trees = [1, 1] + [j ** (j - 2) for j in range(2, N + 1)]
    SH = 64
    SC = 1 << SH
    SC_M1 = SC - 1
    S12 = 10**12

    def to_lo(q):
        return (q.numerator << SH) // q.denominator

    def to_hi(q):
        return ((q.numerator << SH) + q.denominator - 1) // q.denominator

    def to12_hi(q):
        return (q.numerator * S12 + q.denominator - 1) // q.denominator

    def to12_lo(q):
        return (q.numerator * S12) // q.denominator

    def sh_from12_lo(v12):
        return (v12 << SH) // S12 if v12 > 0 else 0

    def sh_from12_hi(v12):
        return ((v12 << SH) + S12 - 1) // S12 if v12 > 0 else 0

    def ceil_div(a, b):
        return (a + b - 1) // b if a > 0 else 0

    lam_lo = exact_lam_L(w3, w4)
    lam_min = min(lam_lo.values())
    lam_max = max(lam_lo.values())
    G_ct = [Q(0)] * (K_MAX + 1)
    G_ct[0] = Q(1)
    for t in range(1, K_MAX + 1):
        G_ct[t] = sum(((lam_lo[L] - 1) * G_ct[t - L] for L in range(2, t + 1)), Q(0)) / t
    ct_cyc = [G_ct[t] * factorial(t) for t in range(K_MAX + 1)]
    ct_acyc = [Q(1 - t) for t in range(K_MAX + 1)]
    ct_onlycyc = [ct_cyc[t] - ct_acyc[t] for t in range(K_MAX + 1)]
    ct_oc_lo = [to_lo(x) for x in ct_onlycyc]
    ct_oc_hi = [to_hi(x) for x in ct_onlycyc]
    R_lo_sh = [
        [[[to_lo(R_lo[jb][kv][k1v][st]) for st in range(5)] for k1v in range(K_MAX + 1)] for kv in range(K_MAX + 1)]
        for jb in range(J_BINS)
    ]

    w3_3_lo = to_lo(3 * skip)
    w3_1_lo = to_lo(skip)
    w4_1_lo = to_lo(1 - 3 * skip)
    w3_3_hi = to_hi(3 * skip)
    w3_2_hi = to_hi(2 * skip)
    w3_1_hi = to_hi(skip)
    w4_1_hi = to_hi(1 - 3 * skip)
    rsp_lo = to_lo(ratio_sp)
    rsp_hi = to_hi(ratio_sp)
    lmin_lo = to_lo(lam_min)

    sq3_lo12 = to12_lo(sqrt_lo(Q(3)))
    sq3_hi12 = to12_hi(sqrt_hi(Q(3)))
    a15_12 = [to12_hi(a15[m]) for m in range(N + 1)]
    Esq_12 = [to12_hi(E_sq_lc[m]) for m in range(N + 1)]
    tb_12 = [to12_hi(tail_B_i[m]) for m in range(N + 1)]
    Ed3s_12 = [0] * (N + 1)
    Ed3a_12 = [0] * (N + 1)
    sa15_12 = [0] * (N + 1)
    sEsq_12 = [0] * (N + 1)
    sEd4s_12 = [0] * (N + 1)
    sEd4a_12 = [0] * (N + 1)
    qEd4s_12 = [0] * (N + 1)
    qEd4a_12 = [0] * (N + 1)
    sEd4G_12 = [0] * (N + 1)
    qEd4G_12 = [0] * (N + 1)
    Ed3G_12 = [0] * (N + 1)
    for m in range(1, N // 2 + 1):
        bf_m = max(bf_single[N - m], bf_sum[N - m])
        ed4s = Q(9, 16) if m == 1 else bf_m * E_d4_unc_single[m]
        ed4a = bf_m * max(E_d4_unc_single[m], E_d4_unc_forest[m])
        Ed3s_12[m] = to12_hi(Q(3, 4) * sqrt_hi(Q(3, 4))) if m == 1 else to12_hi(sqrt_hi(a15[m] * ed4s))
        Ed3a_12[m] = to12_hi(sqrt_hi(E_sq_lc[m] * ed4a))
        sa15_12[m] = to12_hi(sqrt_hi(a15[m]))
        sEsq_12[m] = to12_hi(sqrt_hi(E_sq_lc[m]))
        s4s = sqrt_hi(ed4s)
        s4a = sqrt_hi(ed4a)
        sEd4s_12[m] = to12_hi(s4s)
        sEd4a_12[m] = to12_hi(s4a)
        qEd4s_12[m] = to12_hi(sqrt_hi(s4s))
        qEd4a_12[m] = to12_hi(sqrt_hi(s4a))
    for m in range(N // 2 + 1, N):
        Ed3a_12[m] = Ed3a_12[N - m]
        sEsq_12[m] = sEsq_12[N - m]
        sEd4a_12[m] = sEd4a_12[N - m]
        qEd4a_12[m] = qEd4a_12[N - m]
    for iv in range(L_GIANT_MIN, N):
        jv = N - iv
        if iv <= jv:
            ed4g = bf_sum_i[iv] * E_d4_unc_single[iv]
            esq_g = a15[iv]
        else:
            ed4g = bf_single_i[iv] * E_d4_unc_forest[jv]
            esq_g = min(a15[iv], E_sq_lc[jv])
        s4g = sqrt_hi(ed4g)
        sEd4G_12[iv] = to12_hi(s4g)
        qEd4G_12[iv] = to12_hi(sqrt_hi(s4g))
        Ed3G_12[iv] = to12_hi(sqrt_hi(esq_g * ed4g))

    e2_box = [0] * (N + 1)
    e3_box = [0] * (N + 1)
    imin_box = [0] * (N + 1)
    for r in range(1, N + 1):
        e2_box[r], e3_box[r], imin_box[r] = min_e2_e3_other3(r, Delta_i[r])

    # Precompute Pareto-optimal Delta list in DEL_LIST (4..20) per i for 100%-elementary union-bound v_b:
    #   P(S' cap B) >= max(0, pa - tb),  E[1_{S'} 1_B D] >= max(0, c0*m0 + c1*m1 - (c0*left + c1*2*(left - k_rem))*tb)!
    # Keep <= 4 Pareto Deltas per i covering tb from ~1e-2 down to <= 1e-6 (so even tiny pa at large j stays tight!).
    vb_list = [[] for _ in range(N + 1)]
    TB_BUCKETS = (Q(5, 100), Q(3, 1000), Q(1, 10000), Q(1, 10**6))
    for iv in range(1, N + 1):
        seen_im = set()
        for thr in TB_BUCKETS:
            for Del in DEL_LIST:
                tb_q = tail_B_multi[iv].get(Del, Q(1))
                if tb_q <= thr:
                    e2b, e3b, imb = min_e2_e3_other3(iv, Del)
                    if imb not in seen_im:
                        seen_im.add(imb)
                        c0v = to_lo(skip * Q(e2b, M * M) + (1 - 3 * skip) * Q(e3b, M**3))
                        c1v = to_lo(skip * Q(imb, M * M) + (1 - 3 * skip) * ratio_sp * Q(imb * imb, 2 * M**3))
                        vb_list[iv].append((c0v, c1v, to_hi(tb_q)))
                    break
        if not vb_list[iv]:
            c0v = to_lo(skip * Q(e2_box[iv], M * M) + (1 - 3 * skip) * Q(e3_box[iv], M**3))
            c1v = to_lo(skip * Q(imin_box[iv], M * M) + (1 - 3 * skip) * ratio_sp * Q(imin_box[iv] ** 2, 2 * M**3))
            vb_list[iv].append((c0v, c1v, to_hi(tail_B_i[iv])))

    def get_att_int(r, L, r_D, orig_r=None):
        if r <= 0:
            return 0, 0, 0, 0, 0
        if orig_r is not None and imin_box[orig_r] < 1:
            return 0, 0, 0, 0, 0
        tb = tb_12[orig_r] if orig_r is not None else 0
        r2 = r * r
        r3 = r2 * r
        E_eta2 = a15_12[L]
        if r_D == 0 and orig_r is None:
            if L == 1:
                return sh_from12_lo((N * N * S12) // r2), sh_from12_lo((N * N * N * S12) // r3), SC, SC, SC
            if L == 2:
                f3 = S12 + (4 * (r - 1) * S12) // (3 * r2)
                f4 = (64 * 34 * 35 * 35 * S12) // r3 if r == 138 else S12
                f3cr = (8 * 70 * S12) // (3 * r) if r == 138 else S12
                f4crr = (64 * 35 * 35 * S12) // (3 * r2) if r == 138 else S12
                return sh_from12_lo(f3), sh_from12_lo(f4), sh_from12_lo(f3cr), sh_from12_lo(f4crr), SC
            E_sq = E_eta2
            E_3 = Ed3s_12[L]
            f3 = S12 if r >= L else max(0, S12 - ceil_div(16 * E_sq, 6 * r2))
            qp = ceil_div(4 * (2 * L - r) * E_sq, L * r2) if 2 * L > r else 0
            cp = ceil_div(64 * E_3 * S12, 3 * sq3_lo12 * r3)
            f4 = max(0, S12 - qp - cp)
            cub3 = ceil_div(2 * E_3 * S12, L * sq3_lo12)
            pen_num = ceil_div(r * E_eta2, 2 * L) + cub3 - (3 * r * S12) // 8
            f3cr = (S12 + (8 * (-pen_num)) // (3 * (L - 1) * r)) if pen_num <= 0 else max(0, S12 - ceil_div(8 * pen_num, 3 * (L - 1) * r))
            pen_num4 = ceil_div(r2 * E_eta2, 16 * L) + ceil_div(r * cub3, 4) + ceil_div(3 * L * E_sq, 8) - (3 * r2 * S12) // 64
            f4crr = (S12 + (64 * (-pen_num4)) // (3 * (L - 1) * r2)) if pen_num4 <= 0 else max(0, S12 - ceil_div(64 * pen_num4, 3 * (L - 1) * r2))
            pen_ccr = (
                ceil_div(3 * r * E_eta2, 16)
                + ceil_div(r * E_3 * S12, 4 * sq3_lo12 * L)
                + ceil_div(7 * E_3, 4)
                - (3 * (3 * L - 2) * r * S12) // 64
            )
            f4ccr = (S12 + (64 * (-pen_ccr)) // (3 * (L - 1) * (L - 2) * r)) if pen_ccr <= 0 else max(0, S12 - ceil_div(64 * pen_ccr, 3 * (L - 1) * (L - 2) * r))
            return sh_from12_lo(f3), sh_from12_lo(f4), sh_from12_lo(f3cr), sh_from12_lo(f4crr), sh_from12_lo(f4ccr)
        m = min(orig_r, N - orig_r) if orig_r is not None else min(r, N - r)
        E_sq = Esq_12[m]
        E_3 = Ed3a_12[m]
        f3 = max(0, S12 - ceil_div(16 * E_sq, 6 * r2) - 2 * tb)
        f4 = max(0, S12 - ceil_div(16 * E_sq, 2 * r2) - ceil_div(64 * E_3 * S12, 3 * sq3_lo12 * r3) - 3 * tb)
        if L <= 1:
            f3cr = f4crr = f4ccr = S12
        else:
            s_n2d = ceil_div(sEd4s_12[L] * sEsq_12[m], S12)
            e_n2d = ceil_div(sq3_hi12 * s_n2d, 2 * S12)
            pen_num = ceil_div(r * E_eta2, 2 * L) + ceil_div(2 * e_n2d, L) - (3 * r * S12) // 8
            if orig_r is None and pen_num <= 0:
                f3cr = S12 + (8 * (-pen_num)) // (3 * (L - 1) * r)
            else:
                f3cr = max(0, (S12 if pen_num <= 0 else max(0, S12 - ceil_div(8 * pen_num, 3 * (L - 1) * r))) - 3 * tb)
            pen_num4 = ceil_div(r2 * E_eta2, 16 * L) + ceil_div(r * e_n2d, 2 * L) + ceil_div(3 * L * E_sq, 8) - (3 * r2 * S12) // 64
            if orig_r is None and pen_num4 <= 0:
                f4crr = S12 + (64 * (-pen_num4)) // (3 * (L - 1) * r2)
            else:
                f4crr = max(0, (S12 if pen_num4 <= 0 else max(0, S12 - ceil_div(64 * pen_num4, 3 * (L - 1) * r2))) - 4 * tb)
            if L <= 2:
                f4ccr = S12
            else:
                pen_ccr = (
                    ceil_div(3 * r * E_eta2, 16)
                    + ceil_div(r * Ed3s_12[L] * S12, 4 * sq3_lo12 * L)
                    + ceil_div(7 * s_n2d, 4)
                    - (3 * (3 * L - 2) * r * S12) // 64
                )
                if orig_r is None and pen_ccr <= 0:
                    f4ccr = S12 + (64 * (-pen_ccr)) // (3 * (L - 1) * (L - 2) * r)
                else:
                    f4ccr = max(0, (S12 if pen_ccr <= 0 else max(0, S12 - ceil_div(64 * pen_ccr, 3 * (L - 1) * (L - 2) * r))) - 4 * tb)
        return sh_from12_lo(f3), sh_from12_lo(f4), sh_from12_lo(f3cr), sh_from12_lo(f4crr), sh_from12_lo(f4ccr)

    def get_k_int(r, L, r_D, orig_r=None):
        if r_D <= 0 or r <= 0:
            return 0, 0
        if orig_r is not None and imin_box[orig_r] < 1:
            return 0, 0
        tb = tb_12[orig_r] if orig_r is not None else 0
        m_r = min(orig_r, N - orig_r) if orig_r is not None else min(r, N - r)
        m_d = min(r_D, N - r_D)
        e_ndz = ceil_div(ceil_div(sa15_12[L] * qEd4a_12[m_r], S12) * qEd4a_12[m_d], S12)
        fk3 = max(0, S12 - ceil_div(16 * e_ndz, 3 * L * r * r_D) - 3 * tb)
        t1 = ceil_div(r_D * Esq_12[m_r], 8)
        t2 = ceil_div(r * e_ndz, 2 * L)
        t3 = ceil_div(sq3_hi12 * ceil_div(sEd4a_12[m_r] * sEsq_12[m_d], S12), 2 * S12)
        fk4 = max(0, S12 - ceil_div(64 * (t1 + t2 + t3), 3 * r * r * r_D) - 4 * tb)
        return sh_from12_lo(fk3), sh_from12_lo(fk4)

    def g_line_lo_td(R_rem, l, r_D, lv_lo, orig_r=None):
        if R_rem <= 0:
            return 0
        rest = l - 1
        D2_n = N * N
        D3_n = N**3
        a3, a4, a3cr, a4crr, a4ccr = get_att_int(R_rem, l, r_D, orig_r)
        ak3, ak4 = get_k_int(R_rem, l, r_D, orig_r) if (lv_lo and r_D > 0) else (0, 0)
        d3 = (((R_rem * R_rem << SH) // D2_n) * a3 + ((rest * R_rem << SH) // D2_n) * a3cr) >> SH
        k3 = ((((2 * r_D * R_rem) * lv_lo) // D2_n) * ak3) >> SH if ak3 else 0
        d4 = (
            (((R_rem**3 << SH) // D3_n) * a4)
            + ((((rest * (rest - 1) * R_rem) << SH) // D3_n) * a4ccr)
            + (((3 * rest * R_rem * R_rem * rsp_lo) // (2 * D3_n)) * a4crr)
        ) >> SH
        k4 = ((((3 * r_D * R_rem * R_rem) * lv_lo) // D3_n) * ak4) >> SH if ak4 else 0
        return (w3_3_lo * (d3 + k3) + w4_1_lo * (d4 + k4)) >> SH

    def g_line_hi_td(c_rev, R_rem, l):
        if R_rem <= 0:
            return 0
        rest = l - 1
        D1 = 105
        p = min(D1, R_rem)
        q = min(D1, rest)
        if c_rev == 0:
            d3 = min(SC, ((p * p + q * p) << SH) // (D1 * D1))
            d4 = min(SC, (((2 * p**3 + 2 * q * q * p) << SH) + 3 * q * p * p * rsp_hi) // (2 * D1**3))
            return min(SC, (w3_3_hi * d3 + w4_1_hi * d4 + SC_M1) >> SH)
        if c_rev == 1:
            d3_0 = min(SC, ((p * p + q * p) << SH) // (D1 * D1))
            d3_1 = min(SC, ((2 * p + q) << SH) // (2 * D1))
            d4_1 = min(SC, (((6 * p * p + 2 * q * q) << SH) + 6 * q * p * rsp_hi) // (6 * D1 * D1))
            return min(SC, (w3_1_hi * d3_0 + w3_2_hi * d3_1 + w4_1_hi * d4_1 + SC_M1) >> SH)
        if c_rev == 2:
            d3_1 = min(SC, ((2 * p + q) << SH) // (2 * D1))
            d4_2 = min(SC, ((2 * p << SH) + q * rsp_hi) // (2 * D1))
            return min(SC, w3_1_hi + ((w3_2_hi * d3_1 + w4_1_hi * d4_2 + SC_M1) >> SH))
        return SC

    L_MAX = N // 2 + 1
    c1_2p_lo = [[0] * (L_MAX + 1) for _ in range(N + 1)]
    sA_2p_hi = [[0] * (L_MAX + 1) for _ in range(N + 1)]
    eB_2p_hi = [[0] * (L_MAX + 1) for _ in range(N + 1)]
    s3_hi12 = to12_hi(3 * skip)
    s4_hi12 = to12_hi(1 - 3 * skip)
    rsp_hi12 = to12_hi(ratio_sp)
    for L in range(1, L_MAX):
        s_n2 = sEd4s_12[L]
        q_n4 = qEd4s_12[L]
        E_n3 = Ed3s_12[L]
        # Exact balanced TD(4,35) constant terms (matching sA_2p_hi / eB_2p_hi exact polynomial deficits):
        c_3cr = L if L >= 2 else 0
        c_4crr = L if L >= 2 else 0
        c_4ccr = L * L if L >= 3 else 0
        for i in range(L_GIANT_MIN, N - L + 1):
            m = min(i, N - i)
            s_d2 = sEd4G_12[i]
            q_d4 = qEd4G_12[i]
            E_d3 = Ed3G_12[i]
            nd_L2 = ceil_div(sa15_12[1] * sEsq_12[m], S12) if L == 1 else ceil_div(q_n4 * q_d4, S12)
            c1_d3 = ((i * i + c_3cr * i) << SH) // (N * N)
            c1_d4 = (((i**3 + c_4ccr * i) << SH) + (3 * c_4crr * i * i * rsp_lo) // 2) // (N**3)
            c1_2p_lo[i][L] = (w3_3_lo * c1_d3 + w4_1_lo * c1_d4) >> SH
            t3_d2 = ceil_div(s_d2, 6 * M * M)
            t4_d2 = ceil_div(i * s_d2, 8 * M**3)
            t3_nd = ceil_div(i * nd_L2, 6 * L * M * M)
            t4_nd = ceil_div(i * i * nd_L2, 16 * L * M**3)
            t3_n2 = t4_n2 = t3_eB = t4_eB = 0
            t4_eB += ceil_div(E_d3 * S12, 3 * sq3_lo12 * M**3)
            if L >= 2:
                s_n2d = ceil_div(s_n2 * sEsq_12[m], S12)
                e_n2d = ceil_div(sq3_hi12 * s_n2d, 2 * S12)
                t3_n2 += ceil_div(i * s_n2, 12 * L * M * M)
                t3_nd += ceil_div(nd_L2, 6 * M * M)
                t3_eB += ceil_div(e_n2d, 3 * L * M * M)
                t4_n2 += ceil_div(i * i * s_n2 * rsp_hi12, 32 * L * M**3 * S12)
                t4_nd += ceil_div(i * nd_L2 * rsp_hi12, 8 * M**3 * S12)
                t4_d2 += ceil_div(3 * L * s_d2 * rsp_hi12, 16 * M**3 * S12)
                t4_eB += ceil_div(i * e_n2d * rsp_hi12, 4 * L * M**3 * S12)
            if L >= 3:
                t4_n2 += ceil_div(i * s_n2, 16 * M**3)
                t4_nd += ceil_div(L * nd_L2, 16 * M**3)
                t4_eB += ceil_div(i * E_n3 * S12, 12 * sq3_lo12 * L * M**3) + ceil_div(7 * s_n2d, 12 * M**3)
            sA_2p_hi[i][L] = sh_from12_hi(ceil_div(s3_hi12 * (t3_d2 + t3_n2 + t3_nd) + s4_hi12 * (t4_d2 + t4_n2 + t4_nd), S12))
            eB_2p_hi[i][L] = sh_from12_hi(ceil_div(s3_hi12 * t3_eB + s4_hi12 * t4_eB, S12))

    def amgm_prod(c1_sh, sA_sh, eB_sh, va_sh, h2m_sh):
        if va_sh <= 0:
            return 0
        sq_hv = (isqrt(((h2m_sh >> 32) + 1) * ((va_sh >> 32) + 1)) + 1) << 32
        pen = ((sq_hv * sA_sh + SC_M1) >> SH) + ((h2m_sh * eB_sh + SC_M1) >> SH)
        res = ((c1_sh * va_sh) >> SH) - pen
        return res if res > 0 else 0

    # Transpose tables to [L][r] for fast inner-loop indexing!
    H_l_lo = [[0] * (N + 1) for _ in range(L_MAX + 1)]
    H_l_hi = [[0] * (N + 1) for _ in range(L_MAX + 1)]
    hdc0_lo = [[0] * (N + 1) for _ in range(L_MAX + 1)]
    hdc4_lo = [[0] * (N + 1) for _ in range(L_MAX + 1)]
    hlo4_lo = [[0] * (N + 1) for _ in range(L_MAX + 1)]
    hup4_hi = [[0] * (N + 1) for _ in range(L_MAX + 1)]
    PARTS_KR = {1: ((1,),), 2: ((2,), (1, 1)), 3: ((3,), (2, 1), (1, 1, 1)), 4: ((3, 1), (2, 2), (2, 1, 1), (1, 1, 1, 1))}
    for L in range(1, L_MAX):
        for r in range(1, N - L + 1):
            r_D = (N - L) - r
            # Exact r_D = (N - L) - r (with lv_lo = 0) for H_l_lo!
            H_l_lo[L][r] = g_line_lo_td(r, L, r_D, 0)
            H_l_hi[L][r] = g_line_hi_td(0, r, L)
            hdc0_lo[L][r] = g_line_lo_td(r, L, r_D, lmin_lo)
            if r >= L_GIANT_MIN:
                gc0 = g_line_lo_td(r - 4, L, r_D, lmin_lo, orig_r=r)
                g00 = g_line_lo_td(r - 4, L, r_D, 0, orig_r=r)
                gc = (gc0, gc0, max(w3_1_lo, gc0), SC)
                g0 = (g00, g00, max(w3_1_lo, g00), SC)
                wc = w0 = SC
                for kr in (3, 4):
                    for pt in PARTS_KR[kr]:
                        wc = min(wc, ((M - len(pt)) * gc[0] + sum(gc[c0] for c0 in pt)) // M)
                        w0 = min(w0, ((M - len(pt)) * g0[0] + sum(g0[c0] for c0 in pt)) // M)
                hdc4_lo[L][r] = wc
                hlo4_lo[L][r] = w0
            best = 0
            for tot_rev in (3, 4):
                for g_rev in range(1, tot_rev):
                    if r - g_rev < 0:
                        continue
                    gs = [g_line_hi_td(c0, r - g_rev, L) for c0 in range(4)]
                    for pt in PARTS_KR[g_rev]:
                        v = ((M - len(pt)) * gs[0] + sum(gs[c0] for c0 in pt) + M - 1) // M
                        if v > best:
                            best = v
            hup4_hi[L][r] = best

    for tbl in (H_l_lo, hdc0_lo, hdc4_lo, hlo4_lo):
        for L in range(1, L_MAX):
            row = tbl[L]
            for r in range(2, N - L + 1):
                if row[r] < row[r - 1]:
                    row[r] = row[r - 1]
            pts = [(r, row[r]) for r in range(1, N - L + 1)]
            hull = []
            for pt in pts:
                while len(hull) >= 2:
                    x1, y1 = hull[-2]
                    x2, y2 = hull[-1]
                    x3, y3 = pt
                    if (y2 - y1) * (x3 - x2) > (y3 - y2) * (x2 - x1):
                        hull.pop()
                    else:
                        break
                hull.append(pt)
            for idx in range(len(hull) - 1):
                x1, y1 = hull[idx]
                x2, y2 = hull[idx + 1]
                for r in range(x1, x2 + 1):
                    row[r] = y1 + ((y2 - y1) * (r - x1)) // (x2 - x1)

    def build_rcut(tbl):
        rc = [[0] * (N + 1) for _ in range(L_MAX + 1)]
        for L in range(1, L_MAX):
            row = tbl[L]
            rcL = rc[L]
            for i in range(1, N - L):
                r0 = i
                for r in range(i, N - L):
                    f0 = row[r]
                    s0 = row[r + 1] - f0
                    if f0 >= s0 * (r - i):
                        r0 = r
                    else:
                        break
                rcL[i] = r0
        return rc

    rc_hdc0 = build_rcut(hdc0_lo)
    rc_Hl = build_rcut(H_l_lo)
    rc_hdc4 = build_rcut(hdc4_lo)
    rc_hlo4 = build_rcut(hlo4_lo)

    gu_det = [to_lo((1 - u * (j - 1)) / u) if (j >= 1 and 1 - u * (j - 1) > 0) else 0 for j in range(N + 1)]
    FAC = [factorial(s) for s in range(K_MAX + 1)]
    dkc_1 = [sum(FAC[s] * COMB[t][s] * ct_onlycyc[t - s] for s in range(1, t + 1)) for t in range(K_MAX + 1)]
    dkc_1_lo = [to_lo(x) for x in dkc_1]
    dkc_1_hi = [to_hi(x) for x in dkc_1]
    p_acyc_hi = to_hi((2 * skip - skip * skip) / (M * M))
    p_cmin_hi = to_hi((2 * skip - skip * skip + lam_min * (1 - skip) ** 2) / (M * M))
    p_cmax_hi = to_hi((2 * skip - skip * skip + lam_max * (1 - skip) ** 2) / (M * M))
    skip_G_hi = [[to_hi(skip * (Q(i * i, 105**2) + Q((L - 1) * i, 105**2)) / (M * M)) for L in range(L_MAX + 1)] for i in range(N + 1)]
    skip_M2_hi = to_hi(skip / (M * M * 105**2))
    p2c_base_lo = [0] * (N + 1)
    p2c_base_hi = [0] * (N + 1)
    for i in range(4, N + 1):
        im = imin_box[i]
        b1 = Q(1, M) * (skip * Q(2 * im, M) + (1 - 3 * skip) * Q(im * im, M * M))
        im2 = max(0, im - 2)
        b2 = Q(M - 4, M) * Q(1, M) * (skip * Q(2 * im2, M) + (1 - 3 * skip) * Q(im2 * im2, M * M))
        p2c_base_lo[i] = to_lo(lam_min * b1 * b2 * (1 - tail_B_i[i]))
        b1h = Q(1, M) * (2 * skip * Q(min(M, i), M) + (1 - 3 * skip) * Q(min(M, i) ** 2, M * M))
        p2c_base_hi[i] = to_hi(lam_min * b1h * b1h)

    F_nb = [[[0] * (J_MAX + 1) for _ in range(K_MAX + 1)] for _ in range(5)]
    F_nb[0][0][0] = 1
    for sz in range(1, L_MAX):
        for j in range(J_MAX, sz - 1, -1):
            ways = 1
            for r in range(1, min(K_MAX, j // sz) + 1):
                ways = ways * COMB[j - (r - 1) * sz][sz] * sz * trees[sz] // r
                for k in range(r, min(K_MAX, j - r * sz + r) + 1):
                    for st_old in range(5):
                        aw = ways * F_nb[st_old][k - r][j - r * sz]
                        if not aw:
                            continue
                        if sz < L_TINY:
                            st_new = st_old
                        elif sz < L_SPLIT:
                            st_new = 1 if st_old == 0 else st_old
                        else:
                            st_new = min(3, (0 if st_old <= 1 else st_old - 1) + r) + 1
                        F_nb[st_new][k][j] += aw
    F_all = [[sum(F_nb[st][k][j] for st in range(5)) for j in range(J_MAX + 1)] for k in range(K_MAX + 1)]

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

    curW = [[0] * (S_MAX + 1) for _ in range(K_MAX + 1)]
    curS_lo = [[[0] * (k + 1) for _ in range(S_MAX + 1)] for k in range(K_MAX + 1)]
    curS_hi = [[[0] * (k + 1) for _ in range(S_MAX + 1)] for k in range(K_MAX + 1)]
    curM_lo = [[[[0] * (k + 1) for _ in range(S_MAX + 1)] for k in range(K_MAX + 1)] for _ in range(2)]
    curM_hi = [[[[0] * (k + 1) for _ in range(S_MAX + 1)] for k in range(K_MAX + 1)] for _ in range(2)]
    curW[0][0] = 1
    curS_lo[0][0][0] = curS_hi[0][0][0] = SC

    probs_R = Counter()
    probs_R[0, 0] = SC
    for j in range(1, L_MAX):
        if N - j > j:
            v = j * trees[j] * H_l_lo[j][N - j]
            st = 0 if j < L_TINY else (1 if j < L_SPLIT else 2)
            probs_R[j, 1] += (v * R_lo_sh[j // J_STEP][1][1 if j == 1 else 0][st]) >> SH

    for L2 in range(1, N // 3 + 1):
        aL = 1 - u_self * self_deg_q(L2)
        xL = (u * L2) / aL
        q_max = min(K_MAX, S_MAX // L2)
        pL_lo = [[to_lo(COMB[q][d] * (xL**d) * (aL**q)) for d in range(q + 1)] for q in range(q_max + 1)]
        pL_hi = [[to_hi(COMB[q][d] * (xL**d) * (aL**q)) for d in range(q + 1)] for q in range(q_max + 1)]
        L1_hi_max = min(L_MAX, (N - L2) // 2 + 1)
        active_ks = [[(k0, curW[k0][s0]) for k0 in range(min(K_MAX, s0) + 1) if curW[k0][s0]] for s0 in range(S_MAX + 1)]

        # Precompute 1-peel/2-peel cache (and hoist L2 2-peel va2, vc2!) with inlined tangent/v_b:
        t_hdc0_2 = hdc0_lo[L2]; r_hdc0_2 = rc_hdc0[L2]
        t_Hl_2 = H_l_lo[L2]; r_Hl_2 = rc_Hl[L2]
        t_hdc4_2 = hdc4_lo[L2]; r_hdc4_2 = rc_hdc4[L2]
        t_hlo4_2 = hlo4_lo[L2]; r_hlo4_2 = rc_hlo4[L2]
        h2m = H_l_hi[L2][N - L2]
        N_m_L2 = N - L2

        cache_q = {}
        p2a_hoist = {}
        for q in range(min(K_MAX - 1, S_MAX // L2) + 1):
            s_hi_q = min(S_MAX - q * L2, J_MAX - (q + 1) * L2, N - (q + 2) * L2)
            if s_hi_q < 0:
                continue
            pLo = pL_lo[q]
            pHi = pL_hi[q]
            pLo1 = pL_lo[q - 1] if q >= 1 else None
            pHi1 = pL_hi[q - 1] if q >= 1 else None
            k_cap = K_MAX - 1 - q
            for s_less in range(0, s_hi_q + 1):
                aks = active_ks[s_less]
                if not aks:
                    continue
                left_q = s_less + q * L2
                i_h = N - left_q - L2
                gu_h = gu_det[left_q + L2]
                vbl_h = vb_list[i_h] if i_h >= 1 else ()
                do_hoist = (L_GIANT_MIN <= i_h <= N_m_L2)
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
                    pa = E_lo[0]
                    for t in range(2, ktot + 1):
                        pa += (1 - t) * E_hi[t]
                    if pa < 0:
                        pa = 0
                    pc = dot_slo(ct_oc_lo, ct_oc_hi, E_lo, E_hi, 0, ktot + 1)
                    if pc < 0:
                        pc = 0
                    if not pa and not pc:
                        continue
                    da1 = sum(t * E_lo[t] for t in range(1, ktot + 1)) if (pa and ktot >= 1) else 0
                    dc1 = max(0, dot_slo(dkc_1_lo, dkc_1_hi, E_lo, E_hi, 1, ktot + 1)) if (pc and ktot >= 3) else 0
                    m0a = m1a = m0c = m1c = 0
                    if k_less > 0:
                        for deg in (0, 1):
                            if deg == 1 and s_less < k_less + 1:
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
                                va = m_lo[0]
                                for t in range(2, ktot):
                                    va += (1 - t) * m_hi[t]
                                if va > 0:
                                    if deg == 0:
                                        m0a = va
                                    else:
                                        m1a = va
                            if pc:
                                vc = dot_slo(ct_oc_lo, ct_oc_hi, m_lo, m_hi, 0, ktot)
                                if vc > 0:
                                    if deg == 0:
                                        m0c = vc
                                    else:
                                        m1c = vc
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
                            va = m_lo[0]
                            for t in range(2, ktot):
                                va += (1 - t) * m_hi[t]
                            if va > 0:
                                m0a += va * q * L2
                                if L2 >= 2:
                                    m1a += va * q * 2 * (L2 - 1)
                        if pc:
                            vc = dot_slo(ct_oc_lo, ct_oc_hi, m_lo, m_hi, 0, ktot)
                            if vc > 0:
                                m0c += vc * q * L2
                                if L2 >= 2:
                                    m1c += vc * q * 2 * (L2 - 1)
                    cache_q[q, k_less, s_less] = (pa, pc, da1, dc1, m0a, m1a, m0c, m1c)
                    if do_hoist:
                        va2 = vc2 = 0
                        deg1_q = 2 * (left_q - ktot)
                        if pa:
                            v_a = (pa * t_hdc4_2[i_h]) >> SH
                            M_a = (gu_h * da1) >> SH
                            rc_v = r_hdc4_2[i_h]
                            if M_a > 0 and i_h < N_m_L2:
                                r0 = i_h + M_a // pa
                                if r0 > rc_v:
                                    r0 = rc_v
                                f0 = t_hdc4_2[r0]; s0 = t_hdc4_2[r0 + 1] - f0; A_v = f0 - s0 * (r0 - i_h)
                                if A_v >= 0:
                                    tv = (A_v * pa + s0 * M_a) >> SH
                                    if tv > v_a:
                                        v_a = tv
                            v_b = v_a
                            if (m0a or m1a) and i_h < N_m_L2:
                                for c0v, c1v, tbv in vbl_h:
                                    pb = pa - tbv
                                    if pb <= 0:
                                        continue
                                    m0b = m0a - left_q * tbv
                                    m1b = m1a - deg1_q * tbv
                                    mb = ((c0v * m0b if m0b > 0 else 0) + (c1v * m1b if m1b > 0 else 0)) >> SH
                                    if mb <= 0:
                                        continue
                                    r0 = i_h + mb // pb
                                    if r0 > rc_v:
                                        r0 = rc_v
                                    f0 = t_hdc4_2[r0]; s0 = t_hdc4_2[r0 + 1] - f0; A_v = f0 - s0 * (r0 - i_h)
                                    if A_v >= 0:
                                        tv = (A_v * pb + s0 * mb) >> SH
                                        if tv > v_b:
                                            v_b = tv
                            va2 = v_b
                        if pc:
                            v_a = (pc * t_hlo4_2[i_h]) >> SH
                            M_a = (gu_h * dc1) >> SH
                            rc_v = r_hlo4_2[i_h]
                            if M_a > 0 and i_h < N_m_L2:
                                r0 = i_h + M_a // pc
                                if r0 > rc_v:
                                    r0 = rc_v
                                f0 = t_hlo4_2[r0]; s0 = t_hlo4_2[r0 + 1] - f0; A_v = f0 - s0 * (r0 - i_h)
                                if A_v >= 0:
                                    tv = (A_v * pc + s0 * M_a) >> SH
                                    if tv > v_a:
                                        v_a = tv
                            v_b = v_a
                            if (m0c or m1c) and i_h < N_m_L2:
                                for c0v, c1v, tbv in vbl_h:
                                    pb = pc - tbv
                                    if pb <= 0:
                                        continue
                                    m0b = m0c - left_q * tbv
                                    m1b = m1c - deg1_q * tbv
                                    mb = ((c0v * m0b if m0b > 0 else 0) + (c1v * m1b if m1b > 0 else 0)) >> SH
                                    if mb <= 0:
                                        continue
                                    r0 = i_h + mb // pb
                                    if r0 > rc_v:
                                        r0 = rc_v
                                    f0 = t_hlo4_2[r0]; s0 = t_hlo4_2[r0 + 1] - f0; A_v = f0 - s0 * (r0 - i_h)
                                    if A_v >= 0:
                                        tv = (A_v * pb + s0 * mb) >> SH
                                        if tv > v_b:
                                            v_b = tv
                            vc2 = v_b
                        p2a_hoist[q, k_less, s_less] = (va2, vc2)

        w_r_L2 = [1]
        for r in range(1, min(K_MAX, J_MAX // L2) + 1):
            w_r_L2.append(w_r_L2[-1] * COMB[r * L2][L2] * L2 * trees[L2] // r)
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
                jb = j // J_STEP
                tie_div = (r + 1) if (i == L2) else 1
                left1 = j - L2
                left2 = j - 2 * L2
                c_js_wr = COMB[j][s_less] * w_r
                gu1 = gu_det[j]
                vbl_i = vb_list[i]
                rc_hdc0_i = r_hdc0_2[i]; rc_Hl_i = r_Hl_2[i]
                t_hdc0_i = t_hdc0_2[i]; t_Hl_i = t_Hl_2[i]
                i_lt_N2 = i < N_m_L2
                nb_ub = 0 if L2 < L_TINY else (1 if L2 < L_SPLIT else min(4, 1 + r + s_less // L_SPLIT))
                use_p1_r = left1 <= S_MAX
                use_p2_r = left2 <= S_MAX and j >= 32
                if use_p2_r:
                    c1_i = c1_2p_lo[i][L2]; sA_i = sA_2p_hi[i][L2]; eB_i = eB_2p_hi[i][L2]
                    h1_hi = H_l_hi[L2][i]; h12 = (h1_hi * h2m + SC_M1) >> SH
                    sk_i = skip_G_hi[i][L2]
                    h1_cm_i = (h1_hi * p_cmin_hi + SC_M1) >> SH
                    h1_ac_i = (h1_hi * p_acyc_hi + SC_M1) >> SH
                    pA = amgm_prod(c1_i, sA_i, eB_i, hlo4_lo[L2][i + L2], H_l_hi[L2][i + L2])
                    pAB = (h1_hi * hup4_hi[L2][i] + SC_M1) >> SH
                    pC = (L2 - 1) * (L2 - 1) * p2c_base_lo[i] if L2 >= 2 else 0
                    pC_hi = (L2 - 1) * (L2 - 1) * p2c_base_hi[i] if L2 >= 2 else 0
                    pC_eu = 2 * L2 * i * skip_M2_hi
                rlo_jb = R_lo_sh[jb]
                for k_less, wk in aks:
                    if k_less > k_cap1:
                        break
                    k = r + k_less
                    k1_ub = r if L2 == 1 else min(k_less, max(0, 2 * k_less - s_less))
                    best_net = 0
                    if use_p1_r:
                        cq = cache_q.get((r - 1, k_less, s_less))
                        if cq is not None:
                            pa, pc, da1, dc1, m0a, m1a, m0c, m1c = cq
                            va = vc = 0
                            deg1_1 = 2 * (left1 - (k - 1))
                            if pa:
                                v_a = (pa * t_hdc0_i) >> SH
                                M_a = (gu1 * da1) >> SH
                                if M_a > 0 and i_lt_N2:
                                    r0 = i + M_a // pa
                                    if r0 > rc_hdc0_i:
                                        r0 = rc_hdc0_i
                                    f0 = t_hdc0_2[r0]; s0 = t_hdc0_2[r0 + 1] - f0; A_v = f0 - s0 * (r0 - i)
                                    if A_v >= 0:
                                        tv = (A_v * pa + s0 * M_a) >> SH
                                        if tv > v_a:
                                            v_a = tv
                                v_b = v_a
                                if (m0a or m1a) and i_lt_N2:
                                    for c0v, c1v, tbv in vbl_i:
                                        pb = pa - tbv
                                        if pb <= 0:
                                            continue
                                        m0b = m0a - left1 * tbv
                                        m1b = m1a - deg1_1 * tbv
                                        mb = ((c0v * m0b if m0b > 0 else 0) + (c1v * m1b if m1b > 0 else 0)) >> SH
                                        if mb <= 0:
                                            continue
                                        r0 = i + mb // pb
                                        if r0 > rc_hdc0_i:
                                            r0 = rc_hdc0_i
                                        f0 = t_hdc0_2[r0]; s0 = t_hdc0_2[r0 + 1] - f0; A_v = f0 - s0 * (r0 - i)
                                        if A_v >= 0:
                                            tv = (A_v * pb + s0 * mb) >> SH
                                            if tv > v_b:
                                                v_b = tv
                                va = v_b
                            if pc:
                                v_a = (pc * t_Hl_i) >> SH
                                M_a = (gu1 * dc1) >> SH
                                if M_a > 0 and i_lt_N2:
                                    r0 = i + M_a // pc
                                    if r0 > rc_Hl_i:
                                        r0 = rc_Hl_i
                                    f0 = t_Hl_2[r0]; s0 = t_Hl_2[r0 + 1] - f0; A_v = f0 - s0 * (r0 - i)
                                    if A_v >= 0:
                                        tv = (A_v * pc + s0 * M_a) >> SH
                                        if tv > v_a:
                                            v_a = tv
                                v_b = v_a
                                if (m0c or m1c) and i_lt_N2:
                                    for c0v, c1v, tbv in vbl_i:
                                        pb = pc - tbv
                                        if pb <= 0:
                                            continue
                                        m0b = m0c - left1 * tbv
                                        m1b = m1c - deg1_1 * tbv
                                        mb = ((c0v * m0b if m0b > 0 else 0) + (c1v * m1b if m1b > 0 else 0)) >> SH
                                        if mb <= 0:
                                            continue
                                        r0 = i + mb // pb
                                        if r0 > rc_Hl_i:
                                            r0 = rc_Hl_i
                                        f0 = t_Hl_2[r0]; s0 = t_Hl_2[r0 + 1] - f0; A_v = f0 - s0 * (r0 - i)
                                        if A_v >= 0:
                                            tv = (A_v * pb + s0 * mb) >> SH
                                            if tv > v_b:
                                                v_b = tv
                                vc = v_b
                            c_k1 = COMB[k - 1][2]
                            pd = (k - 1) * p_cmin_hi
                            c1 = va - pd - ((c_k1 * h2m * p_acyc_hi + SC_M1) >> SH)
                            c2 = va + vc - pd - ((c_k1 * h2m * p_cmax_hi + SC_M1) >> SH)
                            if c1 > best_net:
                                best_net = c1
                            if c2 > best_net:
                                best_net = c2
                    if use_p2_r:
                        cq2 = cache_q.get((r - 2, k_less, s_less))
                        if cq2 is not None:
                            pa, pc = cq2[0], cq2[1]
                            c_k2 = COMB[k - 2][2]
                            p_D1 = (k - 1) * sk_i
                            ho = p2a_hoist.get((r - 2, k_less, s_less))
                            if ho is not None:
                                va2, vc2 = ho
                                if ((c1_i * (va2 + vc2)) >> SH) > best_net:
                                    p_D2 = (k - 2) * h1_cm_i
                                    c1 = amgm_prod(c1_i, sA_i, eB_i, va2, h2m) - p_D1 - p_D2 - ((c_k2 * h12 * p_acyc_hi + SC_M1) >> SH)
                                    c2 = amgm_prod(c1_i, sA_i, eB_i, va2 + vc2, h2m) - p_D1 - p_D2 - ((c_k2 * h12 * p_cmax_hi + SC_M1) >> SH)
                                    if c1 > best_net:
                                        best_net = c1
                                    if c2 > best_net:
                                        best_net = c2
                            pC_e = (k - 2) * pC_eu
                            pA_d2 = (k - 2) * h1_ac_i
                            for p_sm, p_pr in ((pa, p_acyc_hi), (pa + pc, p_cmax_hi)):
                                if p_sm <= 0:
                                    continue
                                pen_A = p_D1 + pA_d2 + ((c_k2 * h12 * p_pr + SC_M1) >> SH)
                                pen_C = pC_e + ((c_k2 * pC_hi * p_pr + SC_M1) >> SH)
                                c1 = ((p_sm * (pA + pC)) >> SH) - pen_A - pen_C
                                c2 = ((p_sm * (max(0, 2 * pA - pAB) + pC)) >> SH) - 2 * pen_A - pen_C
                                if c1 > best_net:
                                    best_net = c1
                                if c2 > best_net:
                                    best_net = c2
                    if best_net > 0:
                        sr = (best_net * rlo_jb[k][k1_ub][nb_ub]) >> SH
                        if sr:
                            probs_R[j, k] += (c_js_wr * wk * sr) // tie_div

        for L1 in range(L2 + 1, L1_hi_max):
            w1 = L1 * trees[L1]
            r2_max = min(K_MAX - 1, (J_MAX - L1) // L2, (N - 2 * L1) // L2)
            h1m = H_l_hi[L1][N - L1]
            N_m_L1 = N - L1
            t_hdc0_1 = hdc0_lo[L1]; r_hdc0_1 = rc_hdc0[L1]
            t_Hl_1 = H_l_lo[L1]; r_Hl_1 = rc_Hl[L1]
            t_hdc4_1 = hdc4_lo[L1]; r_hdc4_1 = rc_hdc4[L1]
            t_hlo4_1 = hlo4_lo[L1]; r_hlo4_1 = rc_hlo4[L1]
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
                    jb = j // J_STEP
                    tie_div = 2 if (i == L1) else 1
                    left1 = j - L1
                    left2 = j - L1 - L2
                    use_p1 = left1 <= S_MAX
                    use_p2 = left2 <= S_MAX and left1 >= 24 and j >= 32
                    if not use_p1 and not use_p2:
                        continue
                    c_js_w12 = COMB[j][s_less] * w_12
                    gu1 = gu_det[j]
                    vbl_i = vb_list[i]
                    rc_hdc0_i = r_hdc0_1[i]; rc_Hl_i = r_Hl_1[i]
                    t_hdc0_i = t_hdc0_1[i]; t_Hl_i = t_Hl_1[i]
                    i_lt_N1 = i < N_m_L1
                    nb_ub = 0 if L1 < L_TINY else (1 if L1 < L_SPLIT else (2 if L2 < L_SPLIT else min(4, 2 + r2 + s_less // L_SPLIT)))
                    if use_p2:
                        h1_hi = H_l_hi[L1][i]; h2_hi = H_l_hi[L2][i]
                        c1_1 = c1_2p_lo[i][L1]; sA_1 = sA_2p_hi[i][L1]; eB_1 = eB_2p_hi[i][L1]
                        c1_2 = c1_2p_lo[i][L2]; sA_2 = sA_2p_hi[i][L2]; eB_2 = eB_2p_hi[i][L2]
                        i2 = i + L2
                        gu_p2_b = gu_det[j - L2]
                        vbl_i2 = vb_list[i2] if i2 <= N else ()
                        i2_le_N1 = i2 <= N_m_L1
                        i2_lt_N1 = i2 < N_m_L1
                        if i2_le_N1:
                            rc_hdc4_i2 = r_hdc4_1[i2]; rc_hlo4_i2 = r_hlo4_1[i2]
                            t_hdc4_i2 = t_hdc4_1[i2]; t_hlo4_i2 = t_hlo4_1[i2]
                        h12 = (h1_hi * h2m + SC_M1) >> SH
                        h21 = (h2_hi * h1m + SC_M1) >> SH
                        pA = amgm_prod(c1_1, sA_1, eB_1, hlo4_lo[L2][i + L1], H_l_hi[L2][i + L1]) if i + L1 <= N_m_L2 else 0
                        pB = amgm_prod(c1_2, sA_2, eB_2, hlo4_lo[L1][i2], H_l_hi[L1][i2]) if i2_le_N1 else 0
                        pAB = min((h1_hi * hup4_hi[L2][i] + SC_M1) >> SH, (h2_hi * hup4_hi[L1][i] + SC_M1) >> SH)
                        pC = (L1 - 1) * (L2 - 1) * p2c_base_lo[i] if L2 >= 2 else 0
                        pC_hi = (L1 - 1) * (L2 - 1) * p2c_base_hi[i] if L2 >= 2 else 0
                        sk1 = skip_G_hi[i][L1]; sk2 = skip_G_hi[i][L2]
                        h1_cm = (h1_hi * p_cmin_hi + SC_M1) >> SH; h2_cm = (h2_hi * p_cmin_hi + SC_M1) >> SH
                        h1_ac = (h1_hi * p_acyc_hi + SC_M1) >> SH; h2_ac = (h2_hi * p_acyc_hi + SC_M1) >> SH
                        pC_eu = (L1 + L2) * i * skip_M2_hi
                        pABC = pA + pB + pC
                    rlo_jb = R_lo_sh[jb]
                    for k_less, wk in aks:
                        if k_less > k_cap2:
                            break
                        k = 1 + r2 + k_less
                        k1_ub = r2 if L2 == 1 else min(k_less, max(0, 2 * k_less - s_less))
                        best_net = 0
                        if use_p1:
                            cq = cache_q.get((r2, k_less, s_less))
                            if cq is not None:
                                pa, pc, da1, dc1, m0a, m1a, m0c, m1c = cq
                                va = vc = 0
                                deg1_1 = 2 * (left1 - (k - 1))
                                if pa:
                                    v_a = (pa * t_hdc0_i) >> SH
                                    M_a = (gu1 * da1) >> SH
                                    if M_a > 0 and i_lt_N1:
                                        r0 = i + M_a // pa
                                        if r0 > rc_hdc0_i:
                                            r0 = rc_hdc0_i
                                        f0 = t_hdc0_1[r0]; s0 = t_hdc0_1[r0 + 1] - f0; A_v = f0 - s0 * (r0 - i)
                                        if A_v >= 0:
                                            tv = (A_v * pa + s0 * M_a) >> SH
                                            if tv > v_a:
                                                v_a = tv
                                    v_b = v_a
                                    if (m0a or m1a) and i_lt_N1:
                                        for c0v, c1v, tbv in vbl_i:
                                            pb = pa - tbv
                                            if pb <= 0:
                                                continue
                                            m0b = m0a - left1 * tbv
                                            m1b = m1a - deg1_1 * tbv
                                            mb = ((c0v * m0b if m0b > 0 else 0) + (c1v * m1b if m1b > 0 else 0)) >> SH
                                            if mb <= 0:
                                                continue
                                            r0 = i + mb // pb
                                            if r0 > rc_hdc0_i:
                                                r0 = rc_hdc0_i
                                            f0 = t_hdc0_1[r0]; s0 = t_hdc0_1[r0 + 1] - f0; A_v = f0 - s0 * (r0 - i)
                                            if A_v >= 0:
                                                tv = (A_v * pb + s0 * mb) >> SH
                                                if tv > v_b:
                                                    v_b = tv
                                    va = v_b
                                if pc:
                                    v_a = (pc * t_Hl_i) >> SH
                                    M_a = (gu1 * dc1) >> SH
                                    if M_a > 0 and i_lt_N1:
                                        r0 = i + M_a // pc
                                        if r0 > rc_Hl_i:
                                            r0 = rc_Hl_i
                                        f0 = t_Hl_1[r0]; s0 = t_Hl_1[r0 + 1] - f0; A_v = f0 - s0 * (r0 - i)
                                        if A_v >= 0:
                                            tv = (A_v * pc + s0 * M_a) >> SH
                                            if tv > v_a:
                                                v_a = tv
                                    v_b = v_a
                                    if (m0c or m1c) and i_lt_N1:
                                        for c0v, c1v, tbv in vbl_i:
                                            pb = pc - tbv
                                            if pb <= 0:
                                                continue
                                            m0b = m0c - left1 * tbv
                                            m1b = m1c - deg1_1 * tbv
                                            mb = ((c0v * m0b if m0b > 0 else 0) + (c1v * m1b if m1b > 0 else 0)) >> SH
                                            if mb <= 0:
                                                continue
                                            r0 = i + mb // pb
                                            if r0 > rc_Hl_i:
                                                r0 = rc_Hl_i
                                            f0 = t_Hl_1[r0]; s0 = t_Hl_1[r0 + 1] - f0; A_v = f0 - s0 * (r0 - i)
                                            if A_v >= 0:
                                                tv = (A_v * pb + s0 * mb) >> SH
                                                if tv > v_b:
                                                    v_b = tv
                                    vc = v_b
                                c_k1 = COMB[k - 1][2]
                                pd = (k - 1) * p_cmin_hi
                                c1 = va - pd - ((c_k1 * h1m * p_acyc_hi + SC_M1) >> SH)
                                c2 = va + vc - pd - ((c_k1 * h1m * p_cmax_hi + SC_M1) >> SH)
                                if c1 > best_net:
                                    best_net = c1
                                if c2 > best_net:
                                    best_net = c2
                        if use_p2:
                            cq2 = cache_q.get((r2 - 1, k_less, s_less))
                            if cq2 is not None:
                                pa, pc, da1, dc1, m0a, m1a, m0c, m1c = cq2
                                c_k2 = COMB[k - 2][2]
                                p_D1 = (k - 1) * sk1
                                p_D2s = (k - 1) * sk2
                                ho = p2a_hoist.get((r2 - 1, k_less, s_less))
                                if ho is not None:
                                    va2, vc2 = ho
                                    if ((c1_1 * (va2 + vc2)) >> SH) > best_net:
                                        p_D2 = (k - 2) * h1_cm
                                        c1 = amgm_prod(c1_1, sA_1, eB_1, va2, h2m) - p_D1 - p_D2 - ((c_k2 * h12 * p_acyc_hi + SC_M1) >> SH)
                                        c2 = amgm_prod(c1_1, sA_1, eB_1, va2 + vc2, h2m) - p_D1 - p_D2 - ((c_k2 * h12 * p_cmax_hi + SC_M1) >> SH)
                                        if c1 > best_net:
                                            best_net = c1
                                        if c2 > best_net:
                                            best_net = c2
                                if i2_le_N1 and ((c1_2 * (pa + pc)) >> SH) > best_net:
                                    va1 = vc1 = 0
                                    deg1_2 = 2 * (left2 - (k - 2))
                                    if pa:
                                        v_a = (pa * t_hdc4_i2) >> SH
                                        M_a = (gu_p2_b * da1) >> SH
                                        if M_a > 0 and i2_lt_N1:
                                            r0 = i2 + M_a // pa
                                            if r0 > rc_hdc4_i2:
                                                r0 = rc_hdc4_i2
                                            f0 = t_hdc4_1[r0]; s0 = t_hdc4_1[r0 + 1] - f0; A_v = f0 - s0 * (r0 - i2)
                                            if A_v >= 0:
                                                tv = (A_v * pa + s0 * M_a) >> SH
                                                if tv > v_a:
                                                    v_a = tv
                                        v_b = v_a
                                        if (m0a or m1a) and i2_lt_N1:
                                            for c0v, c1v, tbv in vbl_i2:
                                                pb = pa - tbv
                                                if pb <= 0:
                                                    continue
                                                m0b = m0a - left2 * tbv
                                                m1b = m1a - deg1_2 * tbv
                                                mb = ((c0v * m0b if m0b > 0 else 0) + (c1v * m1b if m1b > 0 else 0)) >> SH
                                                if mb <= 0:
                                                    continue
                                                r0 = i2 + mb // pb
                                                if r0 > rc_hdc4_i2:
                                                    r0 = rc_hdc4_i2
                                                f0 = t_hdc4_1[r0]; s0 = t_hdc4_1[r0 + 1] - f0; A_v = f0 - s0 * (r0 - i2)
                                                if A_v >= 0:
                                                    tv = (A_v * pb + s0 * mb) >> SH
                                                    if tv > v_b:
                                                        v_b = tv
                                        va1 = v_b
                                    if pc:
                                        v_a = (pc * t_hlo4_i2) >> SH
                                        M_a = (gu_p2_b * dc1) >> SH
                                        if M_a > 0 and i2_lt_N1:
                                            r0 = i2 + M_a // pc
                                            if r0 > rc_hlo4_i2:
                                                r0 = rc_hlo4_i2
                                            f0 = t_hlo4_1[r0]; s0 = t_hlo4_1[r0 + 1] - f0; A_v = f0 - s0 * (r0 - i2)
                                            if A_v >= 0:
                                                tv = (A_v * pc + s0 * M_a) >> SH
                                                if tv > v_a:
                                                    v_a = tv
                                        v_b = v_a
                                        if (m0c or m1c) and i2_lt_N1:
                                            for c0v, c1v, tbv in vbl_i2:
                                                pb = pc - tbv
                                                if pb <= 0:
                                                    continue
                                                m0b = m0c - left2 * tbv
                                                m1b = m1c - deg1_2 * tbv
                                                mb = ((c0v * m0b if m0b > 0 else 0) + (c1v * m1b if m1b > 0 else 0)) >> SH
                                                if mb <= 0:
                                                    continue
                                                r0 = i2 + mb // pb
                                                if r0 > rc_hlo4_i2:
                                                    r0 = rc_hlo4_i2
                                                f0 = t_hlo4_1[r0]; s0 = t_hlo4_1[r0 + 1] - f0; A_v = f0 - s0 * (r0 - i2)
                                                if A_v >= 0:
                                                    tv = (A_v * pb + s0 * mb) >> SH
                                                    if tv > v_b:
                                                        v_b = tv
                                        vc1 = v_b
                                    if ((c1_2 * (va1 + vc1)) >> SH) > best_net:
                                        p_D1r = (k - 2) * h2_cm
                                        c1 = amgm_prod(c1_2, sA_2, eB_2, va1, h1m) - p_D2s - p_D1r - ((c_k2 * h21 * p_acyc_hi + SC_M1) >> SH)
                                        c2 = amgm_prod(c1_2, sA_2, eB_2, va1 + vc1, h1m) - p_D2s - p_D1r - ((c_k2 * h21 * p_cmax_hi + SC_M1) >> SH)
                                        if c1 > best_net:
                                            best_net = c1
                                        if c2 > best_net:
                                            best_net = c2
                                if (((pa + pc) * pABC) >> SH) > best_net:
                                    pC_e = (k - 2) * pC_eu
                                    pA_d2 = (k - 2) * h1_ac
                                    pB_d1 = (k - 2) * h2_ac
                                    for p_sm, p_pr in ((pa, p_acyc_hi), (pa + pc, p_cmax_hi)):
                                        if p_sm <= 0:
                                            continue
                                        pen_A = p_D1 + pA_d2 + ((c_k2 * h12 * p_pr + SC_M1) >> SH)
                                        pen_B = p_D2s + pB_d1 + ((c_k2 * h21 * p_pr + SC_M1) >> SH)
                                        pen_C = pC_e + ((c_k2 * pC_hi * p_pr + SC_M1) >> SH)
                                        c1 = ((p_sm * (pA + pC)) >> SH) - pen_A - pen_C
                                        c2 = ((p_sm * (pB + pC)) >> SH) - pen_B - pen_C
                                        c3 = ((p_sm * (max(0, pA + pB - pAB) + pC)) >> SH) - pen_A - pen_B - pen_C
                                        if c1 > best_net:
                                            best_net = c1
                                        if c2 > best_net:
                                            best_net = c2
                                        if c3 > best_net:
                                            best_net = c3
                        if best_net > 0:
                            sr = (best_net * rlo_jb[k][k1_ub][nb_ub]) >> SH
                            if sr:
                                probs_R[j, k] += (c_js_w12 * wk * sr) // tie_div

        s_upd_hi = min(S_MAX, N - 3 * (L2 + 1))
        if s_upd_hi < L2:
            continue
        w_L_deg = (L2, 2 * (L2 - 1) if L2 >= 2 else 0)
        max_deg_u = 2 if L2 >= 2 else 1
        for s in range(s_upd_hi, L2 - 1, -1):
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

    total = Q(0)
    for (j, k), cv in probs_R.items():
        if not cv:
            continue
        i = N - j
        left = j - k
        jb = j // J_STEP
        r_hi_avg = sum(F_nb[st][k][j] * R_hi[jb][k][st] for st in range(5)) / F_all[k][j]
        survive_raw = Q(cv, SC * F_all[k][j])
        survive_for_pen = min(Q(1), survive_raw / r_hi_avg)
        if survive_for_pen <= 0:
            continue
        rm_eff = R_max_glob[i]
        if i >= 44 and R_max_b4[i] > 0:
            rm_eff = min(R_max_glob[i], R_max_b4[i] + tail_B4_i[i] * R_max_glob[i] / survive_for_pen)
        normal = E_giant_glob[i] + rm_eff * left + (Q(left, M) + Q(COMB[left][2], M * M)) / survive_for_pen
        loss = normal * (Q(2 * aux_short_2, 10000 * aux_den) + step_2e) + Q(2 * aux_short_1, 10000 * aux_den) * R
        if loss > 10:
            continue
        rad = (1 - survive_for_pen) / survive_for_pen * var_hi_L4[i]
        pen = Q(isqrt(rad.numerator * 10**24 // rad.denominator) + 1, 10**12)
        gain_log = max(Q(0), mu_lo_L4[i] - pen - k * c1_hi_L4[i])
        nl = loss - gain_log
        if nl >= 0:
            nl_r = Q(1 + nl * 10**10 // 1, 10**10)
            fac = max(Q(0), exp_lo(nl_r)) if nl_r <= 10 else Q(0)
        else:
            g_r = Q((-nl) * 10**10 // 1, 10**10)
            fac = exp_pos_lo(g_r)
        ways = COMB[N][j] * trees[i] * F_all[k][j]
        total += ways * w ** (R - k) * attach**k * survive_raw * fac
    return total * Q(3**136, 4**136)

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
    # Verify Q_FACE closure under sw and flip (preserving canonical tangent plane) and ev <= 688!
    def canon_q_tan(dq, wq):
        g = 0
        for v in wq:
            g = gcd(g, abs(v))
        if not g:
            return (dq, (0, 0, 0, 0))
        w_n = tuple(v // g for v in wq)
        for v in w_n:
            if v:
                if v < 0:
                    w_n = tuple(-t for t in w_n)
                break
        i0 = next(idx for idx, v in enumerate(w_n) if v)
        tq = Q(dq[i0], w_n[i0])
        return (tuple(Q(dq[idx]) - tq * w_n[idx] for idx in range(4)), w_n)

    for ls in Q_FACE.values():
        pool = set(ls)
        assert len(pool) == len(ls)
        sw_cnt = flip_cnt = 0
        for item in ls:
            mask, z, w = item
            xA, xB = offA[item], offB[item]
            assert xA % 2 == 0 and xB % 2 == 0
            ct = canon_q_tan(*Q_SLOPE[item])
            sw_m = ((mask & 0x5555555) << 1) | ((mask & 0xAAAAAAA) >> 1)
            if mask <= sw_m:
                sw = (sw_m, z, w)
                assert sw in pool and offA[sw] == -xA and offB[sw] == -xB
                assert canon_q_tan(*Q_SLOPE[sw]) == ct
                sw_cnt += 1 if mask == sw_m else 2
            fl_m = ((mask & 0x1111111) << 1) | ((mask & 0x2222222) >> 1) | (mask & 0xCCCCCCC)
            if mask <= fl_m:
                flip = (fl_m, z, w)
                assert flip in pool and canon_q_tan(*Q_SLOPE[flip]) == ct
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

    # Exact E histogram of 2D whitened energy E_v, (z, u, ev) for tilted c_plain, and mod-2 parities!
    e_ev = Counter()
    e_zuev = Counter()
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
            e_zuev[z, w, ev] += 1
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
    return v_ev, v_by_u, v_z_stats, e_ev, e_zuev, (M0_04, M1_04, n_04), (M0_02, M1_02, n_02)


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
    v_ev, v_by_u, v_z_stats, e_ev, e_zuev, info04, info02 = sign_checks(cats)
    lm = lower_mass()

    # 1) Exact S_3 x S_3 tilted covariance + tilted pure-real Phi_E plain-line decay + 2D HV cap (TD(4,35), DIV=6000)!
    DIV = 6000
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
    pm_lo = Q(sum(n * w_lo[ev] for ev, n in e_ev.items()), 103680 * SC12)
    pm_hi = Q(sum(n * w_hi[ev] for ev, n in e_ev.items()), 103680 * SC12)

    # Certify pure-real tilted Phi_E(t, theta) decay c_E_tilt = 79/10 on plain lines (|t| <= 14/100, ||x||^2 <= 3*cut/2)!
    def cyc_min(u):
        return min(u[r:] + u[:r] for r in range(4))

    zuev_cyc = Counter()
    for (z, u, ev), cnt in e_zuev.items():
        zuev_cyc[z, cyc_min(u), ev] += cnt
    assert all(
        zuev_cyc[z, uc, ev] == zuev_cyc[-z, cyc_min(tuple(-x for x in uc)), ev]
        for z, uc, ev in zuev_cyc
    )
    Z_e_lo = 103680 * SC12 * pm_lo
    Z_e_hi = 103680 * SC12 * pm_hi
    Ez2_t_lo = Q(sum(cnt * w_lo[ev] * z * z for (z, _, ev), cnt in e_zuev.items()), Z_e_hi)
    Ez2_t_hi = Q(sum(cnt * w_hi[ev] * z * z for (z, _, ev), cnt in e_zuev.items()), Z_e_lo)
    Ez4_t_hi = Q(sum(cnt * w_hi[ev] * z**4 for (z, _, ev), cnt in e_zuev.items()), Z_e_lo)
    Su2_t_lo = Q(sum(cnt * w_lo[ev] * sum(x * x for x in u) for (_, u, ev), cnt in e_zuev.items()), Z_e_hi)
    Su2_t_hi = Q(sum(cnt * w_hi[ev] * sum(x * x for x in u) for (_, u, ev), cnt in e_zuev.items()), Z_e_lo)

    def tilt_signed_bounds(fn):
        s_lo = s_hi = 0
        for (z, u, ev), cnt in e_zuev.items():
            val = fn(z, u)
            if val >= 0:
                s_lo += cnt * w_lo[ev] * val
                s_hi += cnt * w_hi[ev] * val
            else:
                s_lo += cnt * w_hi[ev] * val
                s_hi += cnt * w_lo[ev] * val
        return (
            Q(s_lo, Z_e_hi if s_lo >= 0 else Z_e_lo),
            Q(s_hi, Z_e_lo if s_hi >= 0 else Z_e_hi),
        )

    Sadj_t_lo, Sadj_t_hi = tilt_signed_bounds(lambda z, u: u[0] * u[1] + u[1] * u[2] + u[2] * u[3] + u[3] * u[0])
    Sdiag_t_lo, Sdiag_t_hi = tilt_signed_bounds(lambda z, u: 2 * (u[0] * u[2] + u[1] * u[3]))
    # Slot-averaged tilted E (uniform p in 0..63) is exactly 4-cyclic symmetric on 1^perp (sum(u) == 0):
    assert all(sum(u) == 0 for _, u, _ in e_zuev)
    lam_u_t_lo = min((Su2_t_lo - Sdiag_t_hi) / 4, (Su2_t_lo - 2 * Sadj_t_hi + Sdiag_t_lo) / 4)
    lam_u_t_hi = max((Su2_t_hi - Sdiag_t_lo) / 4, (Su2_t_hi - 2 * Sadj_t_lo + Sdiag_t_hi) / 4)
    Sz2u2_t_hi = Q(sum(cnt * w_hi[ev] * z * z * sum(x * x for x in u) for (z, u, ev), cnt in e_zuev.items()), Z_e_lo)
    Sz2adj_lo, Sz2adj_hi = tilt_signed_bounds(lambda z, u: z * z * (u[0] * u[1] + u[1] * u[2] + u[2] * u[3] + u[3] * u[0]))
    Sz2diag_lo, Sz2diag_hi = tilt_signed_bounds(lambda z, u: z * z * 2 * (u[0] * u[2] + u[1] * u[3]))
    lam_z2u_t_hi = max((Sz2u2_t_hi - 2 * Sz2adj_lo + Sz2diag_hi) / 4, (Sz2u2_t_hi - Sz2diag_lo) / 4)
    Eu4_t_hi = Q(sum(cnt * w_hi[ev] * sum(x * x for x in u) ** 2 for (_, u, ev), cnt in e_zuev.items()), Z_e_lo)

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
    r_near = Q(9894, 10000)
    r_max = Q(10019, 10000)
    check_s3_s3_bounds(M_lo, r_near, None)
    check_s3_s3_bounds(M_hi, None, r_max)

    r_far = Q(964, 1000)
    assert (1 - wu_min_ratio) + wu_min_ratio * Q(79, 100) <= exp_lo(r_far * Q(23, 100))
    c4 = Q(11, 96) * wu_max_ratio / (r_near * r_near)
    q0 = Q(45, 100)
    q1 = Q(161, 100)
    assert r_max * Q(12, 7) * Q(43, 3) * Q(255, 1000) ** 2 < q1
    for qv in (q0, q1):
        assert 1 - qv / 2 + c4 * qv * qv < exp_lo(r_far * Q(23, 100))
    alpha = Q(9956, 10000)
    assert (c4 - alpha * alpha / 8) * q0 + (alpha**3 / 48) * q0 * q0 <= (1 - alpha) / 2
    r_eff = alpha * r_near
    assert r_eff > Q(9850, 10000)

    b_val = 178
    cut = Q(46, 10000)
    tc_t = Q(14, 100)
    cap_q_t = 3 * cut / 2
    assert 1 - Ez2_t_hi * tc_t * tc_t / 2 - lam_u_t_hi * cap_q_t / 2 > Q(7, 10)
    c_E_tilt = Q(79, 10)
    assert Ez2_t_lo / 2 - Ez4_t_hi * tc_t * tc_t / 24 - 6 * lam_z2u_t_hi * cap_q_t / 24 >= c_E_tilt
    assert lam_u_t_lo / 2 - Eu4_t_hi * cap_q_t / 24 > 0
    c_plain_t = r_eff * c(0) + c_E_tilt
    for a_v in range(4):
        ca = c_plain_t if a_v == 0 else r_eff * c(a_v)
        assert c_plain_t / ca <= (c_plain_t / (r_eff * c(1))) ** a_v

    residual = (
        Q(2, 5) * exp_hi(r_far * Q(23, 100) * (Q(64 * 6, 7) - 4)) / PI
        + exp_hi(r_far * Q(23, 100) * 60)
    ) / G
    m0_tc_t = mills(r_eff * c(0), tc_t)
    res_plain = residual + m0_tc_t
    assert res_plain < Q(3, 10000)
    rc3 = r_eff * c(3)
    assert rc3 > 717
    assert exp_hi((rc3 - 4 * b_val) * cap_q_t) + residual / exp_lo(4 * b_val * cap_q_t) < 1
    assert (1 + m0_tc_t) * exp_hi((r_eff * c(0) - 4 * b_val) * cap_q_t) + residual / exp_lo(4 * b_val * cap_q_t) < 1 + res_plain
    p_drop = 1 - 1 / pm_hi
    bound = Q(216, 1000) + 19 * (cap_q_t + 1 / (2 * rc3)) + p_drop
    assert 19 < rc3 * Q(216, 1000)
    assert bound + residual / exp_lo(4 * b_val * cap_q_t) < Q(48, 100)
    assert Q(64, 100) * Q(48, 100) + Q(36, 100) < Q(67, 100)
    lifts = 1 + sum(
        (comb(N - 1, i - 1) if 2 * i == N else comb(N, i)) * Q(67, 100) ** td_min_cut_lines(i)
        for i in range(1, N // 2 + 1)
    )
    assert lifts < 2

    def td_hv_points(bv):
        return ceil_sc(td_upper_mass_w((M, M, M, M), bv, W_ONES) + td_far_peel(bv, cut, cf=3, max_d_same=10, max_d_cross=11))

    points = td_hv_points(b_val)
    n_marks_tot = R + 2 * PARTS
    pref = (
        pow_hi(1 + res_plain, B)
        * pow_hi(sqrt_hi(C / c_plain_t), B - n_marks_tot)
        * pow_hi(sqrt_hi(C / (r_eff * c(1))), n_marks_tot)
    )
    plain = B - n_marks_tot
    weighted = pow_hi(om_hi, K * B - plain - n_marks_tot) * pow_hi(pm_hi, plain)
    cap = Q(35033, 100) * K * B
    net = cap - 2 * n_marks_tot * 688
    assert weighted * pow_hi(exp_hi(Q(net, DIV * 100)), 100) * pref * lifts * points < lm / 10**6

    # 2) E-parity corner killers (470 plain lines per part >= 612 - 139 - 2)!
    b1 = 174
    res1 = (Q(2, 5) * exp_hi(Q(23, 100) * (Q(64 * 6, 7) - 4)) / PI + exp_hi(Q(23, 100) * 60)) / G
    assert exp_hi((c(3) - 4 * b1) * cut * 3 / 2) + res1 / exp_lo(4 * b1 * cut * 3 / 2) < 1
    assert Q(64, 100) * Q(56, 100) + Q(36, 100) < Q(72, 100)
    lifts1 = 1 + sum(
        (comb(N - 1, i - 1) if 2 * i == N else comb(N, i)) * Q(72, 100) ** td_min_cut_lines(i)
        for i in range(1, N // 2 + 1)
    )
    assert lifts1 < 2
    pref1 = pow_hi(1 + res1, B) * pow_hi(sqrt_hi(C / c(0)), B - 48) * pow_hi(sqrt_hi(C / c(3)), 48)
    base1 = pref1 * lifts1 * td_hv_points(b1)
    assert B // PARTS - R - 2 >= 470
    pm1_lo = Q(43, 60) + Q(17, 60) * exp_lo(Q(6, 10))
    pm1_hi = Q(43, 60) + Q(17, 60) * exp_hi(Q(6, 10))
    pm0_lo = Q(17, 60) + Q(43, 60) * exp_lo(Q(1, 4))
    pm0_hi = Q(17, 60) + Q(43, 60) * exp_hi(Q(1, 4))
    assert Q(216, 1000) + 19 * (cut * 3 / 2 + 1 / (2 * c(3))) + (1 - pm1_lo) + res1 / exp_lo(4 * b1 * cut * 3 / 2) < Q(56, 100)
    assert Q(216, 1000) + 19 * (cut * 3 / 2 + 1 / (2 * c(3))) + (1 - pm0_lo) + res1 / exp_lo(4 * b1 * cut * 3 / 2) < Q(56, 100)
    assert pow_hi(pm1_hi, 470) * pow_hi(Q(1) / exp_lo(Q(2)), 6) * base1 < lm / 10**9
    assert pow_hi(pm0_hi, 470) * pow_hi(Q(1) / exp_lo(Q(5, 2)), 10) * base1 < lm / 10**9

    # 3) V-count HV lower tails for (0, 4) >= 600 and (0, 2) >= 500 per part!
    for (M0_c, M1_c, n_hit), thr in ((info04, 600), (info02, 500)):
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
        res_c = (Q(2, 5) * exp_hi(r_f * Q(23, 100) * (Q(64 * 6, 7) - 4)) / PI + exp_hi(r_f * Q(23, 100) * 60)) / G
        assert res_c < Q(1, 1000)
        bc = 166
        rc3_c = re_c * c(3)
        assert exp_hi((rc3_c - 4 * bc) * cut * 3 / 2) + res_c / exp_lo(4 * bc * cut * 3 / 2) < 1
        assert Q(216, 1000) + 19 * (cut * 3 / 2 + 1 / (2 * rc3_c)) + res_c / exp_lo(4 * bc * cut * 3 / 2) < Q(48, 100)
        prefc = pow_hi(1 + res_c, B) * pow_hi(sqrt_hi(C / (re_c * c(0))), B - 48) * pow_hi(sqrt_hi(C / (re_c * c(3))), 48)
        assert pow_hi(om_c_hi, 60 * (B // PARTS)) * pow_hi(Q(1) / exp_lo(t_q), thr) * prefc * lifts * td_hv_points(bc) < lm / 10**9

    # 4) 1D tilted() lower bounds on V with n_min = 612 and G_B_thr = G**B / 10**384!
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
    assert n_min == 612
    norm_u = tilted_1d(lambda k: 0)
    G_B_thr = G**B / 10**384
    u_q1 = tilted_1d(lambda k: Q(k[1], 6000))
    assert pow_hi(u_q1, n_min) * pow_hi(norm_u, B - n_min) * pow_hi(Q(1) / exp_lo(Q(1)), 29 * 1100000 // 6000 + 1) < G_B_thr
    u_q2 = tilted_1d(lambda k: Q(k[2], 16000))
    assert pow_hi(u_q2, n_min) * pow_hi(norm_u, B - n_min) * pow_hi(Q(1) / exp_lo(Q(1)), 29 * 3200000 // 16000 + 1) < G_B_thr
    u_q12p = tilted_1d(lambda k: Q(-k[3], 15000))
    u_q12m = tilted_1d(lambda k: Q(k[3], 15000))
    assert pow_hi(u_q12p, n_min) * pow_hi(norm_u, B - n_min) * pow_hi(exp_hi(Q(1)), 29 * 600000 // 15000) < G_B_thr
    assert pow_hi(u_q12m, n_min) * pow_hi(norm_u, B - n_min) * pow_hi(exp_hi(Q(1)), 29 * 600000 // 15000) < G_B_thr
    for idx_c, thr in ((4, 1900), (5, 1500)):
        u_c = tilted_1d(lambda k, i=idx_c: Q(k[i]))
        assert pow_hi(u_c, n_min) * pow_hi(norm_u, B - n_min) * pow_hi(Q(1) / exp_lo(Q(1)), thr) < G_B_thr

    # 5) Exact 2D Fourier inversion lower bound on [-pi/2, pi/2]^2 (lam_min = 940,000)!
    lam_min = 940000
    assert (1100000 - lam_min) * (3200000 - lam_min) >= 600000**2
    assert Q(8, 62) - Q(1, 24) + Q(1, 16 * 720) < Q(1, 11)
    s = Q(9, 1000)
    assert 22 * s < Q(1, 4)
    err_off = Q(24**2 + 9**2, 2 * lam_min)
    err_4th = Q(6 * 260, 11 * lam_min)
    max_sqdet = Q(5600000)
    assert cap / (2 * sqrt_lo(Q(7))) < max_sqdet
    err_gauss_tail = (max_sqdet / lam_min) * exp_hi(lam_min * s * s / 2)
    assert Q(14 * 6, 100) + Q(8 * 9, 100) < PI / 2
    assert 22 * s < Q(1, 3)
    abs_out = (
        4 * exp_hi(lam_min * s * s / 2)
        + 3 * Q(1, 3) ** 40
        + exp_hi(1900 * Q(24, 100) ** 2 / 2)
        + exp_hi(1500 * Q(24, 100) ** 2 / 2)
        + exp_hi(600 * Q(36, 100) ** 2 / 2)
        + exp_hi(500 * Q(50, 100) ** 2 / 2)
    )
    err_out = abs_out * (UP * max_sqdet / 2)
    assert 1 - (err_off + err_4th + err_gauss_tail + err_out) > Q(99949, 100000)
    return Q(99949, 100000) ** 2 * Q(448) / (UP * UP * cap * cap)


def count(cats):
    check_pi()
    global_decay()
    pair_check(cats)
    gen3e_check(cats)
    eq_check(cats)
    data = check_moments(cats)
    cent_val, cparams = center(data)
    keep = cent_val - 2 * tails(cats)
    assert keep > 0
    signs = extra_balance(cats)
    plain_43 = Q(103680 * 63 * 8640 + 2592 * 80640, 103680 * 80640)
    plain_odd = Q(103680 * 63 * 5760 + 1728 * 80640, 103680 * 80640)
    n0 = (B + 1) // 2
    n1 = B // 2
    assert n0 == 613 and n1 == 612 and n0 + n1 == B
    picks = (plain_43 * plain_odd) ** 2 * (n0 * (n0 - 1)) * (n1 * (n1 - 1))
    assert lower_mass() * keep > Q(1, 10**376)
    assert 24 * 10**376 < 10**384
    return (
        forest_bonus(cats, cparams)
        * picks
        * signs
        * (lower_mass() * (keep - Q(21, 10**7)) - Q(24, 10**384)),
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
    while len(visited) < N:
        old_n = len(visited)
        for e, (line, pair) in OWNER.items():
            if (e[0] in visited) ^ (e[1] in visited) and line not in used:
                first.append(e)
                visited.update(e)
                used.add(line)
        assert len(visited) > old_n
    assert len(first) == R
    order = first + [e for e in OWNER if e not in first]
    assert len(set(order)) == len(order) == 6 * M * M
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

    def gen3e_triples(m, e1, e2, rest_f=(), extra=None):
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
                        yield from fill(m, {p: [a1], q: [a2], r_p: [a3]}, rest_f, extra)

    def tri_triples(m, e1, e2, rest_f=()):
        e0s = [x for x in E[m] if not any(slopes[x])]
        for p, q, r_p in permutations(range(K), 3):
            e1s = [x for x in E[m] if tuple(i for i, t in enumerate(turn(slopes[x], q % 4)) if t) == e1]
            e2s = [x for x in E[m] if tuple(i for i, t in enumerate(turn(slopes[x], r_p % 4)) if t) == e2]
            yield from fill(m, {p: e0s, q: e1s, r_p: e2s}, rest_f, None)

    def e3ew_triples(m, e, wm_loc, rest_f=(), extra=None):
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
            yield from fill(m, {p: e0s, q: e1s, r_p: e2s}, rest_f, extra)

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
            # 3) P on any edge + F on rest + AUX (for a=1 and a=2!)
            for idx, e in enumerate(edges_only):
                rest = edges_only[:idx] + edges_only[idx + 1 :] + wides_only
                for p in range(K):
                    yield from fill(m, {p: DOUBLE[m, mark_at(e, p)]}, rest, aux)
            # 4) E + H on any edge or wide mark + F on rest + AUX
            if H[m]:
                for idx, e in enumerate(edges_only):
                    rest = edges_only[:idx] + edges_only[idx + 1 :] + wides_only
                    for p, q in permutations(range(K), 2):
                        for left, right in product(E[m], H[m]):
                            if paired_mark(slopes[left], p, slopes[right], q) == e:
                                yield from fill(m, {p: [left], q: [right]}, rest, aux)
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
                                yield from fill(m, {p: [left], q: [right]}, edges_only, aux)
            # 5) E + F2 + AUX and 3-E + AUX (on a=2!)
            if len(mark) == 2 and not wide:
                e1, e2 = edges_only
                if len(set(e1 + e2)) == 4 or mark == tuple(combinations(sorted(set(e1 + e2)), 2))[:2]:
                    for p, q in permutations(range(K), 2):
                        n4 = mark2_normal(mark_at(e1, q), mark_at(e2, q))
                        yield from fill(m, {p: E[m], q: F2[m, n4]}, (), aux)
                    yield from gen3e_triples(m, e1, e2, (), aux)
            elif len(mark) == 2 and wide:
                yield from e3ew_triples(m, edges_only[0], wm, (), aux)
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
        # 5) 3-E and E+Q options on a=2 (2-edge, 1-edge+wide) AND 3-E on a=3 (3-edge, 2-edge+wide)!
        if len(mark) == 2 and not wide:
            e1, e2 = edges_only
            if len(set(e1 + e2)) == 4 or mark == tuple(combinations(sorted(set(e1 + e2)), 2))[:2]:
                yield from gen3e_triples(m, e1, e2)
                n4 = mark2_normal(e1, e2)
                for p, q in permutations(range(K), 2):
                    for left in E[m]:
                        de_r = oriented(slopes[left], p)
                        for right in Q_FACE[m]:
                            dq, wq = Q_SLOPE[right]
                            wq_r = oriented(wq, q)
                            if not any(wq_r):
                                continue
                            dq_r = oriented(dq, q)
                            diff = (dq_r[0] - de_r[0], dq_r[1] - de_r[1], dq_r[2] - de_r[2], dq_r[3] - de_r[3])
                            if cross_normal(wq_r, diff) == n4:
                                yield from fill(m, {p: [left], q: [right]}, (), None)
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
    assert LOCAL == 784000 and RANK == 785368 and N_DIM == 2195200 and L == 8780800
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
    while len(seen) < N:
        old_s = len(seen)
        for (u, v), (g, e) in OWNER.items():
            if (u in seen) ^ (v in seen) and g not in chosen:
                seen.update((u, v))
                chosen[g] = starters[(e,)]
        assert len(seen) > old_s
    assert len(seen) == N and len(chosen) == R - 1
    finish_example(chosen, starters)

    # 5) Witness using 2-slot E + Q (z-even 12-cell Q_FACE) on line 0 (two incident edges (0,1) and (0,2))!
    n4_q = (1, 1, 1, -3)
    q_map = defaultdict(list)
    for item in Q_FACE[-4]:
        dq, wq = Q_SLOPE[item]
        if any(wq):
            q_map[item[1], item[2], OFF_A[item], OFF_B[item]].append((item, dq, wq))
    g_eq = None
    for e_it in E[-4]:
        de = slopes[e_it]
        cands = q_map.get((-1 - e_it[1], e_it[2], -OFF_A[e_it], -OFF_B[e_it]))
        if not cands:
            continue
        for q_it, dq, wq in cands:
            # Slot 32 negates oriented slopes!
            dq_r = tuple(-t for t in dq)
            wq_r = tuple(-t for t in wq)
            diff = (dq_r[0] - de[0], dq_r[1] - de[1], dq_r[2] - de[2], dq_r[3] - de[3])
            if cross_normal(wq_r, diff) == n4_q:
                row_eq2 = base_bg[:]
                row_eq2[0] = e_it
                row_eq2[32] = q_it
                g_eq = group_item(row_eq2)
                break
        if g_eq is not None:
            break
    assert g_eq and g_eq[1:] == (ZERO, 0, 0) and sum(m0.bit_count() for m0 in g_eq[0]) == 643
    chosen = {0: g_eq}
    a, b, c_, _ = LINES[0]
    seen = {a, b, c_}
    while len(seen) < N:
        old_s = len(seen)
        for (u, v), (g, e) in OWNER.items():
            if (u in seen) ^ (v in seen) and g not in chosen:
                seen.update((u, v))
                chosen[g] = starters[(e,)]
        assert len(seen) > old_s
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
        (LINES[g][1], LINES[g][0])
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
    assert LINES[g_cyc2][0] == b2 and LINES[g_cyc2][1] == b1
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
    while len(seen) < N:
        old_s = len(seen)
        for (u, v), (g, e) in OWNER.items():
            if (u in seen) ^ (v in seen) and g not in chosen:
                seen.update((u, v))
                chosen[g] = starters[(e,)]
        assert len(seen) > old_s
    assert len(seen) == N and len(chosen) == R - 1
    finish_example(chosen, starters)

    # 5) Witness using 2-slot E + Q (z-even 12-cell Q_FACE) on line 0 (two incident edges (0,1) and (0,2))!
    n4_q = (1, 1, 1, -3)
    q_map = defaultdict(list)
    for item in Q_FACE[-4]:
        dq, wq = Q_SLOPE[item]
        if any(wq):
            q_map[item[1], item[2], OFF_A[item], OFF_B[item]].append((item, dq, wq))
    g_eq = None
    for e_it in E[-4]:
        de = slopes[e_it]
        cands = q_map.get((-1 - e_it[1], e_it[2], -OFF_A[e_it], -OFF_B[e_it]))
        if not cands:
            continue
        for q_it, dq, wq in cands:
            # Slot 32 negates oriented slopes!
            dq_r = tuple(-t for t in dq)
            wq_r = tuple(-t for t in wq)
            diff = (dq_r[0] - de[0], dq_r[1] - de[1], dq_r[2] - de[2], dq_r[3] - de[3])
            if cross_normal(wq_r, diff) == n4_q:
                row_eq2 = base_bg[:]
                row_eq2[0] = e_it
                row_eq2[32] = q_it
                g_eq = group_item(row_eq2)
                break
        if g_eq is not None:
            break
    assert g_eq and g_eq[1:] == (ZERO, 0, 0) and sum(m0.bit_count() for m0 in g_eq[0]) == 643
    chosen = {0: g_eq}
    a, b, c_, _ = LINES[0]
    seen = {a, b, c_}
    while len(seen) < N:
        old_s = len(seen)
        for (u, v), (g, e) in OWNER.items():
            if (u in seen) ^ (v in seen) and g not in chosen:
                seen.update((u, v))
                chosen[g] = starters[(e,)]
        assert len(seen) > old_s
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
    # Certified 12-digit lower bound (strictly beating Round 5's 1.497514351726 by +48.318 ppb and #736's 1.497514220700 by +179.344 ppb!)
    lo = 1497514400044
    assert lo > 1497514351726
    chunk = 28 * K
    den = 10 ** (12 * chunk)
    m = lo**chunk // den + 1
    assert N_DIM == chunk * B and lo**chunk < m * den
    unit = b * SCALE // m
    assert unit > 0 and unit**B * a.numerator >= SCALE**B * a.denominator
    print(f'{{"interval": ["1.{lo - 10**12:012d}", "2"]}}')


if __name__ == "__main__":
    main()
