"""Exact integer certificate for A_4^{GC,RC}(16, 8, 8)."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from math import comb, perm

N, D, W = 16, 8, 8
M = 3840
UPPER = 18208
LETTERS = "ATCG"
COMP = dict(zip("ATCG", "TAGC", strict=True))
DG_SHIFT = 0x005A
DT_SHIFT = 0x00FF


def rc_word(w):
    return "".join(COMP[c] for c in reversed(w))


def build_code():
    """Construct the shifted affine-invariant ExtBCH_GF4 [16, 7, 8]_4 code."""
    # GF(16) = F_2[a] / (a^4 + a + 1), primitive polynomial 0x13
    mul = [[0] * 16 for _ in range(16)]
    for a in range(16):
        for b in range(16):
            r = 0
            for i in range(4):
                if (b >> i) & 1:
                    r ^= a << i
            for i in range(6, 3, -1):
                if (r >> i) & 1:
                    r ^= 0x13 << (i - 4)
            mul[a][b] = r
    pw = [[1] * 16 for _ in range(16)]
    for a in range(16):
        for e in range(1, 16):
            pw[a][e] = mul[pw[a][e - 1]][a]
    omega = pw[2][5]  # primitive cube root of unity in GF(4) subset GF(16)

    # Parity-check rows over F_2 (low 16 bits = g, high 16 bits = t, c_x = g_x*omega + t_x)
    rows = [0x0000FFFF, 0xFFFF0000]
    for e in (1, 2, 3, 5, 10):
        for bit in range(4):
            row = 0
            for x in range(16):
                xe = 0 if x == 0 else pw[x][e]
                wxe = mul[omega][xe]
                if (wxe >> bit) & 1:
                    row |= 1 << x
                if (xe >> bit) & 1:
                    row |= 1 << (16 + x)
            rows.append(row)

    # RREF over F_2
    basis = []
    for v in rows:
        for b in basis:
            p = b.bit_length() - 1
            if (v >> p) & 1:
                v ^= b
        if v:
            p = v.bit_length() - 1
            basis = [b ^ v if (b >> p) & 1 else b for b in basis]
            basis.append(v)
            basis.sort(reverse=True)
    assert len(basis) == 18

    pivs = [b.bit_length() - 1 for b in basis]
    piv_set = set(pivs)
    gens = []
    for c in range(32):
        if c not in piv_set:
            gv = 1 << c
            for b, p in zip(basis, pivs, strict=True):
                if (b >> c) & 1:
                    gv |= 1 << p
            gens.append(gv)
    assert len(gens) == 14

    code = [0]
    for gv in gens:
        code += [x ^ gv for x in code]
    assert len(code) == 16384

    # Extract GC-weight-8 words in the RC-invariant shifted coset (DG_SHIFT, DT_SHIFT)
    doubled = []
    for cw in code:
        g = (cw & 0xFFFF) ^ DG_SHIFT
        if g.bit_count() == W:
            t = (cw >> 16) ^ DT_SHIFT
            w = "".join(LETTERS[2 * ((g >> i) & 1) + ((t >> i) & 1)] for i in range(N))
            doubled.append(w)
    assert len(doubled) == 2 * M
    doubled_set = set(doubled)
    assert len(doubled_set) == 2 * M

    # Canonical representatives w < rc(w)
    reps = sorted(w for w in doubled_set if w < rc_word(w))
    assert len(reps) == M
    return reps


def certify_code(reps):
    """Independently certify all DNA, GC-weight, RC, and pairwise Hamming constraints."""
    assert len(LETTERS) == 4 and len(set(LETTERS)) == 4
    for g_bit in (0, 1):
        for t_bit in (0, 1):
            ch = LETTERS[2 * g_bit + t_bit]
            mate = LETTERS[2 * g_bit + (1 - t_bit)]
            assert COMP[ch] == mate and COMP[mate] == ch
            assert (ch in "CG") == (mate in "CG") == bool(g_bit)

    assert len(reps) == M
    doubled = []
    min_self_d = N + 1
    for idx, w in enumerate(reps):
        assert isinstance(w, str) and len(w) == N
        assert not idx or reps[idx - 1] < w
        gc = 0
        for ch in w:
            assert ch in COMP
            if ch == "C" or ch == "G":
                gc += 1
        assert gc == W
        rw = rc_word(w)
        assert len(rw) == N and w < rw
        sd = sum(a != b for a, b in zip(w, rw, strict=True))
        assert sd >= D
        if sd < min_self_d:
            min_self_d = sd
        doubled.append(w)
        doubled.append(rw)

    assert len(doubled) == 2 * M
    assert len(set(doubled)) == 2 * M

    # Re-encode every doubled string directly into (g, t) bit planes and verify round trip
    char_to_code = {ch: i for i, ch in enumerate(LETTERS)}
    by_g = {}
    for w in doubled:
        g = 0
        t = 0
        for i, ch in enumerate(w):
            v = char_to_code[ch]
            if v & 2:
                g |= 1 << i
            if v & 1:
                t |= 1 << i
        assert g.bit_count() == W
        assert "".join(LETTERS[2 * ((g >> i) & 1) + ((t >> i) & 1)] for i in range(N)) == w
        by_g.setdefault(g, []).append(t)

    masks = sorted(by_g)
    total_words = 0
    for g in masks:
        ts = sorted(by_g[g])
        assert len(ts) == len(set(ts))
        by_g[g] = ts
        total_words += len(ts)
    assert total_words == 2 * M

    # Exhaustively certify ALL unordered pairs of distinct words in C union rc(C):
    # - Within each GC mask g: test every unordered pair (t1, t2) directly.
    # - Across distinct GC masks (g1, g2):
    #     if popcount(g1 ^ g2) >= D, then popcount((g1 ^ g2) | (t1 ^ t2)) >= popcount(g1 ^ g2) >= D;
    #     if popcount(g1 ^ g2) < D, directly test EVERY pair (t1, t2) in by_g[g1] x by_g[g2].
    pairs_checked = 0
    direct_cross_pairs = 0
    min_dist = N + 1

    for g in masks:
        ts = by_g[g]
        k = len(ts)
        for i in range(k):
            t1 = ts[i]
            for j in range(i + 1, k):
                d = (t1 ^ ts[j]).bit_count()
                assert d >= D
                if d < min_dist:
                    min_dist = d
        pairs_checked += k * (k - 1) // 2

    n_masks = len(masks)
    for i in range(n_masks):
        g1 = masks[i]
        ts1 = by_g[g1]
        k1 = len(ts1)
        for j in range(i + 1, n_masks):
            g2 = masks[j]
            u = g1 ^ g2
            wu = u.bit_count()
            ts2 = by_g[g2]
            k2 = len(ts2)
            if wu >= D:
                if wu < min_dist:
                    min_dist = wu
                pairs_checked += k1 * k2
            else:
                for t1 in ts1:
                    for t2 in ts2:
                        d = (u | (t1 ^ t2)).bit_count()
                        assert d >= D
                        if d < min_dist:
                            min_dist = d
                direct_cross_pairs += k1 * k2
                pairs_checked += k1 * k2

    expected_pairs = (2 * M) * (2 * M - 1) // 2
    assert pairs_checked == expected_pairs
    assert min_dist == D
    assert min_self_d == D
    assert M > max(3264, 3776)
    return {
        "n_gc_masks": n_masks,
        "min_self_distance": min_self_d,
        "min_pairwise_distance": min_dist,
        "unordered_word_pairs_certified": pairs_checked,
        "direct_cross_mask_word_pairs_checked": direct_cross_pairs,
    }


DUAL = {
    (0, 0): [0, 0, 108009257983, 10648323245, 649587803, 29245562, 820709, 0, 18953],
    (1, 0): [18265102712212, 4688569999734, 469209700758, 30303342006, 1493583509, 62889403, 4825949, 2240811],
    (1, 1): [21494901732418, 3170106532620, 235364514844, 11541933504, 359606478, 0, 0, 1026776],
    (2, 0): [26680682262130, 4964582546523, 416393179299, 21839295358, 675832765, 0, 8079388],
    (2, 1): [55803012516120, 6472321720824, 362306747544, 10876134164, 0, 0, 14932154],
    (2, 2): [19087496105772, 1772472472940, 63157556080, 0, 0, 23380184, 0],
    (3, 0): [37807121673740, 5476394327357, 363565801760, 12787316526, 0, 20086438],
    (3, 1): [33595831061708, 3330851558901, 124810511933, 0, 0, 17274088],
    (3, 2): [27118281943209, 1709512526600, 0, 0, 1084689668, 0],
    (3, 3): [1428053390340, 0, 0, 2776770481, 595022246, 0],
    (4, 0): [15399138525676, 2578574388385, 130054712922, 0, 0],
    (4, 1): [25737259941584, 1824594922111, 0, 188936982, 0],
    (4, 2): [2010477423079, 0, 0, 5553540962, 0],
    (4, 4): [0, 531223048283, 0, 0, 14756195786],
    (5, 0): [23063602551114, 2312676339582, 0, 0],
    (5, 3): [0, 1416594795423, 0, 0],
    (5, 4): [0, 339882894068, 0, 0],
    (5, 5): [0, 0, 62164359720, 0],
    (6, 0): [3655816679271, 0, 0],
    (6, 1): [14355211696891, 459418179436, 0],
    (6, 5): [0, 3822369520964, 0],
    (7, 0): [0, 80099837227097],
    (7, 7): [0, 94640625947519],
    (8, 1): [73101079781944],
}
CELLS = {
    (4, 2, 0, 0): 76055178962097,
    (5, 1, 0, 0): 307088601058720,
}


@cache
def kraw(n, a, j):
    return sum((-1) ** i * comb(j, i) * comb(n - j, a - i) for i in range(a + 1))


@cache
def contrast(a, b, ell, r):
    return sum(
        (-1) ** i * comb(ell, i) * perm(W - r - a, ell - i)
        * perm(N - W - r - b, ell - i) * perm(r, i) ** 2
        for i in range(ell + 1)
    )


def kernel(idx, r, j, t):
    a, b, *tail = idx
    u, v = W - r, N - W - r
    if a > u or b > v:
        return 0
    if len(tail) == 2:
        c, d = tail
        return comb(u - j, a) * comb(v - t, b) * comb(u - a, c) * comb(v - b, d)
    ell, = tail
    return kraw(u, a, j) * kraw(v, b, t) * contrast(a, b, ell, r)


def collisions(idx, m):
    a, b, c, d = idx
    cells = (
        comb(N, a) * comb(N - a, b) * comb(N - a - b, c)
        * comb(N - a - b - c, d) * (1 << (a + b))
    )
    hits = m * comb(W, a) * comb(N - W, b) * comb(W - a, c) * comb(N - W - b, d)
    q, e = divmod(hits, cells)
    return (cells - e) * q * q + e * (q + 1) ** 2


def upper_bound():
    """Exclude any doubled code of size m = 36,418, proving A_4^{GC,RC}(16, 8, 8) <= 18,208."""
    m = 36418
    raw = {
        (a, b, ell): v
        for (a, b), row in DUAL.items()
        for ell, v in enumerate(row)
        if v
    }
    raw.update(CELLS)
    coeff = {}
    for idx, v in raw.items():
        a, b, *tail = idx
        assert 0 <= a <= W and 0 <= b <= N - W and v > 0
        if len(tail) == 1:
            assert 0 <= tail[0] <= min(W - a, N - W - b)
        else:
            c, d = tail
            assert 0 <= c <= W - a and 0 <= d <= N - W - b
        assert kernel(idx, 0, 0, 0) > 0
        coeff[idx] = v

    def score(r, j, t):
        return sum(
            c * (kernel(idx, r, j, t) + kernel(idx, r, t, j))
            for idx, c in coeff.items()
        )

    values = [
        score(r, j, t)
        for r in range(W + 1)
        for j in range(W - r + 1)
        for t in range(N - W - r + 1)
        if 2 * r + j + t >= D
    ]
    diag = score(0, 0, 0)
    max_off = max(values)
    cap = m * diag + m * (m - 1) * max_off
    floor = 2 * sum(coeff[idx] * collisions(idx, m) for idx in CELLS)
    assert diag == 3251404798297240552
    assert max_off == 27294918617816
    assert floor - cap == 6014913350204570208
    assert len(values) == 215
    assert floor > cap
    assert m % 2 == 0
    return (m >> 1) - 1


if __name__ == "__main__":
    reps = build_code()
    stats = certify_code(reps)
    upper = upper_bound()
    assert upper == UPPER
    record = json.dumps(
        {
            "table": "GC,RC",
            "n": N,
            "d": D,
            "w": W,
            "size": M,
            "doubled_size": 2 * M,
            "upper_bound": upper,
            **stats,
            "words": reps,
        },
        separators=(",", ":"),
    )
    claim = json.dumps({"interval": [str(M), str(upper)]})
    assert len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)
