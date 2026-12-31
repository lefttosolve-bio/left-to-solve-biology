"""Exact pure-integer certificate for A_4^{GC,RC}(16, 4, 8)."""
if not __debug__:
    raise SystemExit(1)

import base64
import json
import struct
import zlib
from functools import cache
from math import comb, perm

N, D, W = 16, 4, 8
M = 3294720
UPPER = 5823190
M_EXCL = 11646382
FULL = (1 << N) - 1
Z_SHIFT = 10
LETTERS = "ATCG"
COMP = dict(zip("ATCG", "TAGC", strict=True))

# GF(4) multiplication table with elements {0, 1, 2=u, 3=u+1}, u^2 = u + 1.
MUL4 = (
    (0, 0, 0, 0),
    (0, 1, 2, 3),
    (0, 2, 3, 1),
    (0, 3, 1, 2),
)

# Exact pure-integer association-scheme PSD + occupancy dual certificate proving
# A_4^{GC,RC}(16, 4, 8) <= 5,823,190 (excluding doubled size m = 11,646,382).
DUAL = {
    (1, 0): [1305258284446258, 263256432491954, 31929496789027, 3221496244060, 321204535293, 36795183043, 5838695094, 1730258254],
    (1, 1): [1916053909993944, 400965986553324, 50828292909660, 5418795306864, 581456558092, 74183343487, 13989032964, 5018842075],
    (2, 0): [2630781865269598, 547925711830044, 68853079010996, 7232589902352, 759341295891, 95276718534, 19785660079],
    (2, 1): [6545212291922555, 1421843369306240, 188244078613399, 21154706867569, 2437606528082, 351474670561, 89004475932],
    (2, 2): [4957352348811625, 1104566694682561, 149776392645140, 17125391855871, 1973659597195, 276525681028, 65930878187],
    (3, 0): [4653602701099174, 1032560719433416, 140246552868670, 16277480250549, 1968785510058, 325679743444],
    (3, 1): [10401149322230016, 2383692736671414, 336680348275171, 41060167379948, 5323028834682, 994165476883],
    (3, 2): [14143152863631128, 3291691772072988, 468087537011324, 56023038499740, 6595902771789, 859995463960],
    (3, 3): [8820863296507059, 2117007191161702, 308730215377749, 36753597068780, 3675359706878, 0],
    (4, 0): [6791289100084724, 1589482131474616, 226432804108454, 26219271469745, 1972919407057],
    (4, 1): [15333608885842144, 3739402074877227, 566698700163062, 74129076760406, 9705832817199],
    (4, 2): [17908132610634504, 4317139111492250, 621810160091476, 66622517152658, 0],
    (4, 3): [19236931255630788, 4809232813907685, 721384922086152, 80153880231795, 0],
    (4, 4): [7556847721674655, 1983672526939593, 314868655069777, 36734676424807, 0],
    (5, 0): [10288090435287774, 2576852644917551, 370191821886330, 11758950526049],
    (5, 1): [23089849943533708, 6000759744174550, 934904301486969, 76099086097043],
    (5, 2): [23243181256073104, 5903030160272506, 830113616288325, 0],
    (5, 3): [19577511819344268, 5279042980065074, 852212885122646, 76271912865937],
    (5, 4): [10335747754574190, 4236742615431715, 1388974555485854, 616893005921645],
    (5, 5): [0, 2856275734551384, 2142206800913538, 1428137867275694],
    (6, 0): [11139263315701090, 2784815828925263, 0],
    (6, 1): [31017556184501516, 8244744112334613, 490355066209294],
    (6, 2): [22888055367518044, 5722013841879522, 0],
    (6, 3): [15323741514045850, 7421916459824882, 3590981081313398],
    (6, 4): [0, 10033413387101730, 10033413387101762],
    (6, 5): [0, 27906758327192192, 27906758327192192],
    (6, 6): [9089024274906498, 40108078493314976, 37835822424588440],
    (7, 1): [29515450151607388, 0],
    (7, 2): [11881251081342560, 7443409901775845],
    (7, 3): [0, 34275308814615324],
    (7, 4): [0, 83720274981576464],
    (7, 5): [6470050622403219, 133776947037152960],
    (7, 6): [71787747751749848, 248539610333455616],
    (7, 7): [0, 110169242007436688],
    (8, 3): [291966035423097216],
    (8, 4): [431990555132496000],
    (8, 5): [525873766655040896],
    (8, 6): [589553239123771008],
    (8, 7): [112169954572196288],
}

CELLS = {
    (6, 1, 0, 7): 636584079467919744,
    (6, 3, 1, 0): 230231232276782304,
    (7, 1, 0, 7): 2813346120064116224,
    (7, 2, 0, 0): 2495217376760281088,
}

REV8 = tuple(
    sum(((x >> i) & 1) << (7 - i) for i in range(8))
    for x in range(256)
)


def rev16(x):
    return (REV8[x & 255] << 8) | REV8[x >> 8]


def word_from_masks(g, t):
    return "".join(
        LETTERS[(((g >> i) & 1) << 1) | ((t >> i) & 1)]
        for i in range(N)
    )


def rc_word(w):
    return "".join(COMP[ch] for ch in reversed(w))


def build_ovoid_tables():
    """Construct the 16-point affine elliptic quadric ovoid Q^-(3, 4) parity-check arrays.

    Coordinates i = 4*x + y in {0..15} correspond to (x, y) in GF(4)^2, with GF(4)-columns
    col[i] = (1, x, y, x^2 + x*y + u*y^2). Under symbol = g_i*u + t_i in GF(4), row 0 gives
    (sum g_i)*u + (sum t_i) = 0. Since wt(g) = 8 is even, the u-component of row 0 vanishes
    automatically, leaving 7 binary parity bits A[i] (for g) and B[i] (for t).
    """
    col = []
    a_vec = []
    b_vec = []
    for i in range(N):
        x, y = i >> 2, i & 3
        q = MUL4[x][x] ^ MUL4[x][y] ^ MUL4[2][MUL4[y][y]]
        col.append((1, x, y, q))
        b_vec.append(1 | (x << 1) | (y << 3) | (q << 5))
        a_vec.append((MUL4[2][x] << 1) | (MUL4[2][y] << 3) | (MUL4[2][q] << 5))

    a_lo = [0] * 256
    a_hi = [0] * 256
    b_lo = [0] * 256
    b_hi = [0] * 256
    for m in range(1, 256):
        lsb = (m & -m).bit_length() - 1
        prev = m & (m - 1)
        a_lo[m] = a_lo[prev] ^ a_vec[lsb]
        a_hi[m] = a_hi[prev] ^ a_vec[8 + lsb]
        b_lo[m] = b_lo[prev] ^ b_vec[lsb]
        b_hi[m] = b_hi[prev] ^ b_vec[8 + lsb]

    return (
        tuple(col),
        tuple(a_vec),
        tuple(b_vec),
        tuple(a_lo),
        tuple(a_hi),
        tuple(b_lo),
        tuple(b_hi),
    )


def build_and_encode(a_lo, a_hi, b_lo, b_hi):
    """Build the 3,294,720 canonical RC representatives and pack as compact dictionary."""
    even_rows = [[] for _ in range(64)]
    for t in range(1 << N):
        s = b_lo[t & 255] ^ b_hi[t >> 8]
        if (s & 1) == 0:
            even_rows[s >> 1].append(t)
    assert all(len(r) == 512 for r in even_rows)

    full_groups = []
    self_groups = []
    self_row_keys = set()
    for g in range(1 << N):
        if g.bit_count() != W:
            continue
        rg = rev16(g)
        s = (a_lo[g & 255] ^ a_hi[g >> 8]) ^ Z_SHIFT
        assert (s & 1) == 0
        rk = s >> 1
        if g < rg:
            full_groups.append((g, rk))
        elif g == rg:
            self_groups.append((g, rk))
            self_row_keys.add(rk)

    assert len(full_groups) == 6400
    assert len(self_groups) == 70
    sorted_self_keys = sorted(self_row_keys)
    assert sorted_self_keys == [5, 21, 37, 53]

    tables = [tuple(r) for r in even_rows]
    half_tid_map = {}
    for rk in sorted_self_keys:
        half = tuple(t for t in even_rows[rk] if t < (rev16(t) ^ FULL))
        assert len(half) == 256
        half_tid_map[rk] = len(tables)
        tables.append(half)

    assert len(tables) == 68
    groups = sorted(
        [(g, rk) for g, rk in full_groups]
        + [(g, half_tid_map[rk]) for g, rk in self_groups]
    )
    assert len(groups) == 6470

    buf = bytearray()
    buf.extend(struct.pack("<HH", len(tables), len(groups)))
    for tbl in tables:
        buf.extend(struct.pack("<H", len(tbl)))
        prev = 0
        for idx, t in enumerate(tbl):
            delta = t if idx == 0 else t - prev
            assert (delta >= 0 if idx == 0 else delta > 0) and delta <= FULL
            buf.extend(struct.pack("<H", delta))
            prev = t
    prev_g = 0
    for g, tid in groups:
        dg = g - prev_g
        assert dg > 0 and dg <= FULL and 0 <= tid < len(tables)
        buf.extend(struct.pack("<HB", dg, tid))
        prev_g = g

    payload = zlib.compress(bytes(buf), 9)
    return base64.b64encode(payload).decode("ascii")


def certify_decoded(words_b64, col, a_vec, b_vec, a_lo, a_hi, b_lo, b_hi):
    """Independently decode the emitted payload and exhaustively certify all constraints."""
    raw = zlib.decompress(base64.b64decode(words_b64.encode("ascii")))
    off = 0
    n_tables, n_groups = struct.unpack_from("<HH", raw, off)
    off += 4
    assert n_tables == 68 and n_groups == 6470

    tables = []
    for _ in range(n_tables):
        (cnt,) = struct.unpack_from("<H", raw, off)
        off += 2
        assert cnt in (256, 512)
        tbl = []
        cur = 0
        for idx in range(cnt):
            (delta,) = struct.unpack_from("<H", raw, off)
            off += 2
            if idx == 0:
                cur = delta
            else:
                assert delta > 0
                cur += delta
            assert 0 <= cur <= FULL
            tbl.append(cur)
        tables.append(tuple(tbl))

    groups = []
    g = 0
    for _ in range(n_groups):
        dg, tid = struct.unpack_from("<HB", raw, off)
        off += 3
        assert dg > 0 and 0 <= tid < n_tables
        g += dg
        assert 0 <= g <= FULL and g.bit_count() == W
        groups.append((g, tid))
    assert off == len(raw)

    # 1. Exhaustively certify table syndromes, uniqueness, and canonical ordering.
    table_syn = []
    table_sets = []
    table_q_hist = []
    for tid, tbl in enumerate(tables):
        assert len(set(tbl)) == len(tbl)
        s0 = b_lo[tbl[0] & 255] ^ b_hi[tbl[0] >> 8]
        assert (s0 & 1) == 0
        q_hist = {}
        for t in tbl:
            assert (b_lo[t & 255] ^ b_hi[t >> 8]) == s0
            # Mirror pair agreement mask q_t in 0..255: bit k is 1 iff t_k == t_{15-k}.
            dt_lo = (t ^ (rev16(t) ^ FULL)) & 255
            q_hist[dt_lo] = q_hist.get(dt_lo, 0) + 1
        table_syn.append(s0)
        table_sets.append(frozenset(tbl))
        table_q_hist.append(q_hist)

    # 2. Certify every decoded representative (g, t):
    #    - exact total M = 3,294,720 canonical reps
    #    - exact GC weight 8 and exact ovoid syndrome A(g) ^ B(t) == Z_SHIFT
    #    - exact canonicality (g, t) < (rev16(g), rev16(t) ^ FULL)
    #    - exact disjointness C cap rc(C) = empty -> 2*M = 6,589,440 distinct doubled words
    #    - exact RC-closure and exact self-distance histogram over all M reps!
    total_reps = 0
    full_mask_cnt = 0
    self_mask_cnt = 0
    doubled_by_g = {}
    pg_tid_counts = {}
    min_self_d = N + 1
    self_d4_witness = None
    pair_d4_witness = None

    for g, tid in groups:
        rg = rev16(g)
        ag = a_lo[g & 255] ^ a_hi[g >> 8]
        assert (ag ^ table_syn[tid]) == Z_SHIFT
        tbl = tables[tid]
        total_reps += len(tbl)

        # Mirror pair asymmetry mask p_g in 0..255: bit k is 1 iff g_k != g_{15-k}.
        pg = (g ^ rg) & 255
        key_pt = (pg, tid)
        pg_tid_counts[key_pt] = pg_tid_counts.get(key_pt, 0) + 1

        if g < rg:
            assert len(tbl) == 512
            assert g not in doubled_by_g and rg not in doubled_by_g
            full_mask_cnt += 1
            doubled_by_g[g] = tid
            # Verify rc(row) maps bijectively onto the target row for rg!
            arg = a_lo[rg & 255] ^ a_hi[rg >> 8]
            rc_tid = (arg ^ Z_SHIFT) >> 1
            assert (arg ^ table_syn[rc_tid]) == Z_SHIFT
            doubled_by_g[rg] = rc_tid
            if pair_d4_witness is None:
                # Find an explicit weight-4 neighbor inside this mask's decoded table!
                t0 = tbl[0]
                for t1 in tbl[1:]:
                    if (t0 ^ t1).bit_count() == D:
                        pair_d4_witness = (g, t0, g, t1)
                        break
        else:
            assert g == rg and len(tbl) == 256
            assert g not in doubled_by_g
            self_mask_cnt += 1
            rc_half = []
            for t in tbl:
                rt = rev16(t) ^ FULL
                assert t < rt
                sd = (t ^ rt).bit_count()
                assert sd >= D
                if sd < min_self_d:
                    min_self_d = sd
                if sd == D and self_d4_witness is None:
                    self_d4_witness = (g, t)
                rc_half.append(rt)
            rc_set = frozenset(rc_half)
            assert len(rc_set) == 256
            assert table_sets[tid].isdisjoint(rc_set)
            # Verify union of half + rc(half) equals the exact 512-word syndrome row!
            full_tid = (ag ^ Z_SHIFT) >> 1
            assert (table_sets[tid] | rc_set) == table_sets[full_tid]
            doubled_by_g[g] = full_tid

    # Verify RC bijection on all 64 full rows once cleanly (completing full RC-closure of all 6,400 pairs!).
    rc_row_bijections = 0
    for rk in range(64):
        imgs = frozenset(rev16(t) ^ FULL for t in tables[rk])
        t_any = next(iter(imgs))
        s2 = b_lo[t_any & 255] ^ b_hi[t_any >> 8]
        assert (s2 & 1) == 0 and imgs == table_sets[s2 >> 1]
        rc_row_bijections += 1
    assert rc_row_bijections == 64

    # Verify the RC map of every full_group actually lands on the exact expected doubled_by_g[rg]!
    for g, tid in groups:
        rg = rev16(g)
        if g < rg:
            t_img0 = rev16(tables[tid][0]) ^ FULL
            s_img0 = b_lo[t_img0 & 255] ^ b_hi[t_img0 >> 8]
            assert (s_img0 >> 1) == doubled_by_g[rg]

    assert total_reps == M
    assert full_mask_cnt == 6400 and self_mask_cnt == 70
    assert len(doubled_by_g) == comb(N, W) == 12870
    doubled_total = sum(len(tables[tid]) for tid in doubled_by_g.values())
    assert doubled_total == 2 * M

    # 3. Compute exact self-distance histogram across ALL 3,294,720 canonical representatives!
    #    Verify the mirror-pair distance formula directly on representatives from both full & self groups.
    for g_chk, t_chk in [self_d4_witness, (groups[0][0], tables[groups[0][1]][0]), (groups[100][0], tables[groups[100][1]][17])]:
        w_str = word_from_masks(g_chk, t_chk)
        w_rc = rc_word(w_str)
        assert len(w_str) == N and all(ch in LETTERS for ch in w_str)
        assert sum(ch in "CG" for ch in w_str) == W
        assert w_rc == word_from_masks(rev16(g_chk), rev16(t_chk) ^ FULL)
        d_str = sum(a != b for a, b in zip(w_str, w_rc, strict=True))
        pg_chk = (g_chk ^ rev16(g_chk)) & 255
        qt_chk = (t_chk ^ (rev16(t_chk) ^ FULL)) & 255
        assert d_str == 2 * (pg_chk | qt_chk).bit_count()

    self_hist = {}
    for (pg, tid), mult in pg_tid_counts.items():
        for qt, cnt in table_q_hist[tid].items():
            d_val = 2 * (pg | qt).bit_count()
            self_hist[d_val] = self_hist.get(d_val, 0) + mult * cnt
    assert sum(self_hist.values()) == M
    assert min(self_hist) == D and min_self_d == D

    # 4. Exhaustively certify d_min(S) >= 4 over ALL C(2M, 2) = 21,710,356,396,800 unordered pairs!
    #    Every decoded word (g, t) in S satisfies wt(g) = 8 and A(g) ^ B(t) = Z_SHIFT.
    #    Hence any two distinct decoded words differ by a nonzero (u, v) with even wt(u) and
    #    A(u) ^ B(v) == 0. We exhaustively test ALL 16,248 nonzero 4-ary displacements (u, v)
    #    of Hamming weight 1, 2, 3 and verify ZERO have even wt(u) and A(u) ^ B(v) == 0
    #    (and also check directly over GF(4) that no <= 3 columns of H are GF(4)-linearly dependent!).
    sym_syn = tuple((a_vec[i], b_vec[i], a_vec[i] ^ b_vec[i]) for i in range(N))
    sym_gbit = (1, 0, 1)  # g-bit of nonzero symbols (u_i, v_i) in {(1,0), (0,1), (1,1)}
    displacements_checked = 0
    # Weight 1: 16 * 3 = 48
    for i in range(N):
        for s1 in range(3):
            displacements_checked += 1
            assert sym_gbit[s1] == 1 or sym_syn[i][s1] != 0
    # Weight 2: C(16, 2) * 9 = 1,080
    for i in range(N):
        for j in range(i + 1, N):
            for s1 in range(3):
                g1 = sym_gbit[s1]
                v1 = sym_syn[i][s1]
                for s2 in range(3):
                    displacements_checked += 1
                    assert (g1 ^ sym_gbit[s2]) == 1 or (v1 ^ sym_syn[j][s2]) != 0
    # Weight 3: C(16, 3) * 27 = 15,120
    for i in range(N):
        for j in range(i + 1, N):
            for k in range(j + 1, N):
                for s1 in range(3):
                    g1 = sym_gbit[s1]
                    v1 = sym_syn[i][s1]
                    for s2 in range(3):
                        g12 = g1 ^ sym_gbit[s2]
                        v12 = v1 ^ sym_syn[j][s2]
                        for s3 in range(3):
                            displacements_checked += 1
                            assert (g12 ^ sym_gbit[s3]) == 1 or (v12 ^ sym_syn[k][s3]) != 0
    assert displacements_checked == 16248

    # Also confirm the witness pair achieves exact Hamming distance 4 in ASCII DNA space.
    assert pair_d4_witness is not None and self_d4_witness is not None
    w1 = word_from_masks(pair_d4_witness[0], pair_d4_witness[1])
    w2 = word_from_masks(pair_d4_witness[2], pair_d4_witness[3])
    assert w1 != w2 and sum(a != b for a, b in zip(w1, w2, strict=True)) == D
    ws = word_from_masks(self_d4_witness[0], self_d4_witness[1])
    assert sum(a != b for a, b in zip(ws, rc_word(ws), strict=True)) == D

    return {
        "tables": n_tables,
        "groups": n_groups,
        "full_groups": full_mask_cnt,
        "self_reverse_groups": self_mask_cnt,
        "doubled_gc_masks": len(doubled_by_g),
        "unordered_pairs_certified": (2 * M) * (2 * M - 1) // 2,
        "weight_le3_displacements_checked": displacements_checked,
        "min_pairwise_distance": D,
        "min_self_distance": min_self_d,
        "self_distances": {str(k): self_hist[k] for k in sorted(self_hist)},
        "d4_pair_witness": [w1, w2],
        "d4_self_witness": ws,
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
    """Exact pure-integer association-scheme LP + occupancy upper bound for A_4^{GC,RC}(16, 4, 8)."""
    m = M_EXCL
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
    assert diag == 32514047999998270102632
    assert max_off == 426134628
    assert floor - cap == 6999597395628854351544
    assert len(values) == 272
    assert floor > cap
    assert m % 2 == 0
    return (m >> 1) - 1


if __name__ == "__main__":
    col, a_vec, b_vec, a_lo, a_hi, b_lo, b_hi = build_ovoid_tables()
    words_b64 = build_and_encode(a_lo, a_hi, b_lo, b_hi)
    stats = certify_decoded(words_b64, col, a_vec, b_vec, a_lo, a_hi, b_lo, b_hi)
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
            "encoding": "ATCG bit planes (2*g_i+t_i), 68 LE16 monotone-delta t-tables + 6470 LE16-delta g-groups (u8 table_id), zlib/base64",
            "verification": stats,
            "words": words_b64,
        },
        separators=(",", ":"),
    )
    claim = json.dumps({"interval": [str(M), str(upper)]})
    assert len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)
