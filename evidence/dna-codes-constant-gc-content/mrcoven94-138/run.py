"""Certified interval for A_4^(GC)(20, 11, 10) in pure Python 3.12 exact integer arithmetic.

Proves:
    2,136 <= A_4^(GC)(20, 11, 10) <= 47,852

- Lower bound (2,136): exact weight-10 constant-GC slice of the [20, 6, 11]_4 linear code
  obtained from the extended quaternary quadratic residue code QR(29) [30, 15, 12]_4 by
  shortening at the x -> -x invariant 9-set S_9 = {0, +-1, +-3, +-4, +-5} (mod 29) and
  puncturing infinity, projected via the symmetric GF(2)-linear GC form
  (U, V) = (679 * 1025, 376 * 1025) with shift S_MASK = 0x401. Its binary GC image has
  rank 11 (kernel size 2, containing a weight-12 codeword), so its 9-dimensional binary
  dual U_9 (512 vectors, all even weights 0, 4, 6, 8, 10, 12, 14, 16, 20) boosts the
  weight-10 layer to 1,068 * 2 = 2,136 words. Including all 28 self-complementary fixed
  points excluded by reverse-complement codes yields +24 words (+1.1364%) over
  Gaborit-King (2010) / SAMP (2011) (2,112), +604 words (+39.4256%) over doubled
  Aboluion-Smith-Perkins (2012) (2 * 766 = 1,532), and +12 words (+0.5650%) over doubled
  open RC PR #729 (2 * 1,062 = 2,124). All 2,136 literal 20-char ASCII DNA strings are
  emitted verbatim and directly certified across all 2,280,180 unordered pairs.

- Upper bound (47,852 = 4 * 11,963): exact pure-integer PSD (57 terms) + occupancy
  (3 cells) association-scheme dual refutation of m = 11,964 on S(19, 9) at d = 11,
  certifying A_4^(GC)(19, 11, 9) <= 11,963, lifted by exact 1-step GC Johnson
  partitioning A_4^(GC)(20, 11, 10) <= 4 * A_4^(GC)(19, 11, 9) <= 47,852 (-119 below raw
  S(20, 10) Delsarte LP 47,971, -6 below direct S(20, 10) PSD+occupancy 47,858, and -7
  below 2 * #729 + 1 = 47,859).
"""

if not __debug__:
    raise SystemExit(1)

from functools import cache
import hashlib
import json
from math import comb, perm

# Primary table cell parameters
N = 20
D = 11
W = 10
EXPECTED_LOWER = 2136
EXPECTED_UPPER = 47852

# Exact shortening/puncturing and GC projection parameters on QR(29) [30, 15, 12]_4
S9 = (0, 1, 3, 4, 5, 28, 26, 25, 24)
PUNC = 29
U10 = 679
V10 = 376
U_MASK = U10 * 1025
V_MASK = V10 * 1025
S_MASK = 0x401
T_OFFSET = 0x3FF
MASK20 = (1 << N) - 1

ALPHABET = "ATCG"
VALID_CHARS = frozenset("ACGT")
GC_CHARS = frozenset("CG")
COMP_TABLE = str.maketrans("ACGT", "TGCA")
GC_SWAP_TABLE = str.maketrans("ATCG", "CGAT")

# GF(4) = {0, 1, w, w^2} with w^2 + w + 1 = 0 encoded as {0, 1, 2, 3}
MUL4 = (
    (0, 0, 0, 0),
    (0, 1, 2, 3),
    (0, 2, 3, 1),
    (0, 3, 1, 2),
)
CONJ4 = (0, 1, 3, 2)
INV4 = (0, 1, 3, 2)

# Upper-bound scheme parameters: S(19, 9) at d = 11 lifted by 1-step GC Johnson (factor 4)
N19 = 19
W19 = 9
M_EXCL_19 = 11964
UB_19 = 11963

# Pure-integer PSD dual weights (a, b, ell, coeff) on S(19, 9) at d = 11 (57 terms)
PSD_19 = (
    (0, 0, 2, 90629468586),
    (0, 0, 3, 4791027774),
    (0, 0, 4, 121163397),
    (0, 0, 5, 1964835),
    (0, 1, 0, 11571036175308),
    (0, 1, 1, 2137962076687),
    (0, 1, 2, 121722971091),
    (0, 1, 3, 3312118840),
    (0, 1, 4, 55252044),
    (0, 2, 0, 16316556794305),
    (0, 2, 1, 1792940675466),
    (0, 2, 2, 65859366035),
    (0, 2, 3, 1271258433),
    (0, 3, 0, 9319212461295),
    (0, 3, 1, 742330801001),
    (0, 3, 2, 20651925608),
    (0, 4, 0, 2481783656732),
    (0, 4, 1, 184960291524),
    (1, 0, 0, 1061132868268),
    (1, 0, 1, 1545309340259),
    (1, 0, 2, 106401917591),
    (1, 0, 3, 3132526522),
    (1, 0, 4, 52813904),
    (1, 1, 0, 28636564680789),
    (1, 1, 1, 2371135453587),
    (1, 1, 2, 77675611324),
    (1, 1, 3, 1380839706),
    (1, 2, 0, 23126108626647),
    (1, 2, 1, 1290494708196),
    (1, 2, 2, 28927153282),
    (1, 3, 0, 9896387645824),
    (1, 3, 1, 393293625396),
    (1, 4, 0, 2774404382218),
    (2, 0, 0, 2841605388140),
    (2, 0, 1, 1133140755768),
    (2, 0, 2, 54587339721),
    (2, 0, 3, 1154227716),
    (2, 1, 0, 19136718745964),
    (2, 1, 1, 1096540178426),
    (2, 1, 2, 24925595228),
    (2, 2, 0, 11041666665954),
    (2, 2, 1, 416666666710),
    (2, 3, 0, 3125000001283),
    (3, 0, 1, 502232142384),
    (3, 0, 2, 20089285687),
    (3, 1, 0, 6999999999263),
    (3, 1, 1, 281250000033),
    (3, 2, 0, 3125000001859),
    (4, 0, 1, 281249999832),
    (4, 0, 3, 1),
    (4, 1, 0, 1093750003617),
    (5, 0, 0, 3125000011490),
    (5, 0, 1, 1112),
    (5, 0, 2, 115),
    (5, 0, 3, 6),
    (5, 0, 4, 1),
    (6, 0, 0, 19204),
)

# Pure-integer occupancy cell weights (a, b, c, d, coeff) on S(19, 9) at d = 11 (3 cells)
CELLS_19 = (
    (0, 5, 0, 0, 100000000000000),
    (1, 4, 0, 0, 11219059770517),
    (4, 1, 0, 0, 64999999999203),
)


def verify_gf4_axioms() -> None:
    """Verify all GF(4) arithmetic, conjugation, and inverse table axioms."""
    for a in range(4):
        assert MUL4[a][0] == 0 and MUL4[0][a] == 0
        assert MUL4[a][1] == a and MUL4[1][a] == a
        assert CONJ4[a] == MUL4[a][a]
        if a != 0:
            assert MUL4[a][INV4[a]] == 1
        for b in range(4):
            assert MUL4[a][b] == MUL4[b][a]
            assert CONJ4[a ^ b] == CONJ4[a] ^ CONJ4[b]
            assert CONJ4[MUL4[a][b]] == MUL4[CONJ4[a]][CONJ4[b]]
            for c in range(4):
                assert MUL4[MUL4[a][b]][c] == MUL4[a][MUL4[b][c]]
                assert MUL4[a][b ^ c] == MUL4[a][b] ^ MUL4[a][c]
    assert MUL4[2][2] ^ 2 ^ 1 == 0


def build_qr29() -> list[list[int]]:
    """Construct the extended quaternary QR(29) [30, 15, 12]_4 code from first principles."""
    is_qr = [False] * 29
    for x in range(1, 29):
        is_qr[(x * x) % 29] = True
    assert sum(is_qr) == 14

    mat = [[0] * 30 for _ in range(29)]
    for i in range(29):
        mat[i][i] = 2
        mat[i][29] = 2
        for j in range(29):
            if j != i and is_qr[(j - i) % 29]:
                mat[i][j] = 1

    # Row-reduce over GF(4)
    rk = 0
    for col in range(30):
        if rk == 15:
            break
        sel = -1
        for r in range(rk, 29):
            if mat[r][col] != 0:
                sel = r
                break
        if sel == -1:
            continue
        mat[rk], mat[sel] = mat[sel], mat[rk]
        inv = INV4[mat[rk][col]]
        mat[rk] = [MUL4[x][inv] for x in mat[rk]]
        for r in range(29):
            if r != rk and mat[r][col] != 0:
                fac = mat[r][col]
                mat[r] = [mat[r][j] ^ MUL4[fac][mat[rk][j]] for j in range(30)]
        rk += 1
    assert rk == 15
    for r in range(15, 29):
        assert all(v == 0 for v in mat[r])

    qr = mat[:15]
    # Certify Hermitian self-duality: <r_i, r_j>_H = sum_k r_i[k] * conj(r_j[k]) == 0
    for i in range(15):
        for j in range(i, 15):
            ip = 0
            for k in range(30):
                ip ^= MUL4[qr[i][k]][CONJ4[qr[j][k]]]
            assert ip == 0
    return qr


@cache
def kraw(n: int, a: int, j: int) -> int:
    return sum(
        (-1 if i & 1 else 1) * comb(j, i) * comb(n - j, a - i)
        for i in range(a + 1)
    )


def verify_all_pairs_bitparallel(words: list[str]) -> list[int]:
    """Certify exact Hamming distances across all C(m, 2) unordered pairs directly on literal strings."""
    m = len(words)
    # Build 20 x 4 character-plane bitmasks directly from the literal ASCII strings
    planes = [[0, 0, 0, 0] for _ in range(N)]
    idx_map = {"A": 0, "T": 1, "C": 2, "G": 3}
    for i, w in enumerate(words):
        bit = 1 << i
        for pos, ch in enumerate(w):
            planes[pos][idx_map[ch]] |= bit

    # Sanity check partition of unity on every position
    full_mask = (1 << m) - 1
    for pos in range(N):
        p0, p1, p2, p3 = planes[pos]
        assert (p0 | p1 | p2 | p3) == full_mask
        assert (p0 & p1) == 0 and (p0 & p2) == 0 and (p0 & p3) == 0
        assert (p1 & p2) == 0 and (p1 & p3) == 0 and (p2 & p3) == 0

    hist = [0] * (N + 1)
    # For each i, compute Hamming distance to all j > i simultaneously via exact 5-bit adder tree
    for i in range(m - 1):
        wi = words[i]
        above = full_mask ^ ((1 << (i + 1)) - 1)
        # 5-bit binary counter (b0..b4) across all j > i
        b0 = b1 = b2 = b3 = b4 = 0
        for pos in range(N):
            diff = above & ~planes[pos][idx_map[wi[pos]]]
            c0 = b0 & diff
            b0 ^= diff
            c1 = b1 & c0
            b1 ^= c0
            c2 = b2 & c1
            b2 ^= c1
            c3 = b3 & c2
            b3 ^= c2
            b4 ^= c3
        # Exact distance distribution over all j > i
        # Note: sum of popcounts across all 21 exact patterns equals (m - 1 - i)!
        # Decode bit-planes b4..b0 into exact distance masks using a binary tree
        nb4 = above & ~b4
        nb3 = above & ~b3
        nb2 = above & ~b2
        nb1 = above & ~b1
        nb0 = above & ~b0

        # Split by (b4, b3, b2) -> 6 valid 3-bit prefixes (0..5, since distance <= 20)
        p4_0 = nb4
        p4_1 = b4
        assert (p4_1 & b3) == 0  # distance cannot be >= 24

        # Prefix masks for d in [0..3], [4..7], [8..11], [12..15], [16..19], [20..23]
        g0 = p4_0 & nb3 & nb2
        g1 = p4_0 & nb3 & b2
        g2 = p4_0 & b3 & nb2
        g3 = p4_0 & b3 & b2
        g4 = p4_1 & nb3 & nb2
        g5 = p4_1 & nb3 & b2
        assert (p4_1 & b3) == 0

        # Instant certification that zero pairs have distance <= 7
        assert g0 == 0 and g1 == 0
        # For g2 (distances 8, 9, 10, 11): only d = 11 (b1=1, b0=1) may be nonzero
        assert (g2 & nb1) == 0
        assert (g2 & b1 & nb0) == 0
        hist[11] += (g2 & b1 & b0).bit_count()

        for base, grp in ((12, g3), (16, g4)):
            if grp:
                l0 = grp & nb1
                l1 = grp & b1
                if l0:
                    hist[base] += (l0 & nb0).bit_count()
                    hist[base + 1] += (l0 & b0).bit_count()
                if l1:
                    hist[base + 2] += (l1 & nb0).bit_count()
                    hist[base + 3] += (l1 & b0).bit_count()
        if g5:
            assert (g5 & b1) == 0 and (g5 & b0) == 0
            hist[20] += g5.bit_count()

    total_pairs = m * (m - 1) // 2
    assert sum(hist) == total_pairs
    assert all(hist[k] == 0 for k in range(D))
    assert hist[D] > 0
    return hist


def build_and_verify_lower_bound() -> tuple[dict, list[str]]:
    """Construct and directly certify the 2,136-word (20, 11, 10) ordinary constant-GC DNA code."""
    verify_gf4_axioms()
    qr = build_qr29()

    in_s9 = set(S9)
    assert len(in_s9) == 9 and PUNC not in in_s9
    # Verify S_9 is invariant under x -> -x (mod 29)
    for x in S9:
        assert ((29 - x) % 29) in in_s9

    left_coords = [x for x in range(1, 15) if x not in in_s9]
    right_coords = [29 - x for x in left_coords]
    kept = left_coords + right_coords
    assert len(kept) == N

    # Reorder columns as [S9 (9 cols), kept (20 cols), PUNC (1 col)] and RREF on first 9 cols
    mat = [
        [qr[r][c] for c in S9] + [qr[r][c] for c in kept] + [qr[r][PUNC]]
        for r in range(15)
    ]
    for c in range(9):
        sel = -1
        for r in range(c, 15):
            if mat[r][c] != 0:
                sel = r
                break
        assert sel != -1
        mat[c], mat[sel] = mat[sel], mat[c]
        inv = INV4[mat[c][c]]
        mat[c] = [MUL4[x][inv] for x in mat[c]]
        for r in range(15):
            if r != c and mat[r][c] != 0:
                fac = mat[r][c]
                mat[r] = [mat[r][j] ^ MUL4[fac][mat[c][j]] for j in range(30)]

    # Rows 9..14 restricted to kept (cols 9..28) form the [20, 6, 11]_4 linear code
    bp: list[int] = []
    bq: list[int] = []
    for r in range(9, 15):
        assert all(mat[r][c] == 0 for c in range(9))
        for sc in (1, 2):
            p = 0
            q = 0
            for j in range(N):
                val = MUL4[sc][mat[r][9 + j]]
                if val & 2:
                    p |= 1 << j
                if val & 1:
                    q |= 1 << j
            bp.append(p)
            bq.append(q)
    assert len(bp) == 12

    # Enumerate all 2^12 = 4,096 codewords of [20, 6, 11]_4 and verify minimum weight == 11
    wp = [0]
    wq = [0]
    for b in range(12):
        gb_p, gb_q = bp[b], bq[b]
        wp.extend([x ^ gb_p for x in wp])
        wq.extend([x ^ gb_q for x in wq])
    assert len(wp) == 4096
    min_wt_parent = min((wp[i] | wq[i]).bit_count() for i in range(1, 4096))
    assert min_wt_parent == D

    # Verify coordinatewise GC map (U_MASK, V_MASK) is bijective on every coordinate
    assert (U_MASK | V_MASK) == MASK20
    not_u = (~U_MASK) & MASK20
    for j in range(N):
        uj = (U_MASK >> j) & 1
        vj = (V_MASK >> j) & 1
        sj = (S_MASK >> j) & 1
        tj_off = (T_OFFSET >> j) & 1
        images = set()
        for sym in range(4):
            pj = (sym >> 1) & 1
            qj = sym & 1
            gj = ((pj & uj) ^ (qj & vj)) ^ sj
            tj = ((qj & uj) ^ (pj & (1 ^ uj))) ^ tj_off
            images.add((gj << 1) | tj)
        assert images == {0, 1, 2, 3}

    # Verify exact rank-11 binary GC image, kernel size 2 (weight-12 word), and 9-dim dual U_9
    g_basis: list[int] = []
    for b in range(12):
        gv = (bp[b] & U_MASK) ^ (bq[b] & V_MASK)
        for row in g_basis:
            piv = (row & -row).bit_length() - 1
            if (gv >> piv) & 1:
                gv ^= row
        if gv:
            piv = (gv & -gv).bit_length() - 1
            for r_i in range(len(g_basis)):
                if (g_basis[r_i] >> piv) & 1:
                    g_basis[r_i] ^= gv
            g_basis.append(gv)
    assert len(g_basis) == 11

    ker_words = [i for i in range(4096) if ((wp[i] & U_MASK) ^ (wq[i] & V_MASK)) == 0]
    assert len(ker_words) == 2 and ker_words[0] == 0
    ker_nonzero_wt = (wp[ker_words[1]] | wq[ker_words[1]]).bit_count()
    assert ker_nonzero_wt == 12

    pivs = [(row & -row).bit_length() - 1 for row in g_basis]
    is_piv = set(pivs)
    u_basis = []
    for c in range(N):
        if c not in is_piv:
            vec = 1 << c
            for r_i, piv in enumerate(pivs):
                if (g_basis[r_i] >> c) & 1:
                    vec |= 1 << piv
            u_basis.append(vec)
    assert len(u_basis) == 9

    u_space = [0]
    for ub in u_basis:
        u_space.extend([x ^ ub for x in u_space])
    assert len(u_space) == 512
    assert MASK20 in u_space
    # Verify exact Poisson/Krawtchouk weight-10 layer size identity
    poisson_num = sum(
        (-1 if (u & S_MASK).bit_count() & 1 else 1) * kraw(N, W, u.bit_count())
        for u in u_space
    )
    assert poisson_num % 256 == 0 and poisson_num // 256 == EXPECTED_LOWER

    u_wt_dist: dict[str, int] = {}
    for w_k in range(N + 1):
        cnt = sum(1 for u in u_space if u.bit_count() == w_k)
        if cnt:
            assert (w_k & 1) == 0
            u_wt_dist[str(w_k)] = cnt

    # Decode all 2,136 constant-GC weight-10 literal 20-char ASCII DNA strings
    # Display coordinate order (0..9, 19..10) aligns x -> -x with literal string reversal
    display_order = tuple(range(10)) + tuple(range(19, 9, -1))
    words_list: list[str] = []
    gc_masks_seen: set[int] = set()
    for i in range(4096):
        p = wp[i]
        q = wq[i]
        g = ((p & U_MASK) ^ (q & V_MASK)) ^ S_MASK
        if g.bit_count() == W:
            gc_masks_seen.add(g)
            t = (q & U_MASK) ^ (p & not_u) ^ T_OFFSET
            wstr = "".join(
                ALPHABET[(((g >> j) & 1) << 1) | ((t >> j) & 1)]
                for j in display_order
            )
            words_list.append(wstr)

    assert len(gc_masks_seen) == EXPECTED_LOWER // 2
    words_list.sort()
    assert len(words_list) == EXPECTED_LOWER

    # Direct string-level certification: length, alphabet, GC weight, strict order (distinctness)
    for idx, w in enumerate(words_list):
        assert len(w) == N
        assert set(w) <= VALID_CHARS
        assert sum(1 for ch in w if ch in GC_CHARS) == W
        if idx > 0:
            assert words_list[idx - 1] < w

    # Certify Watson-Crick closure and exact self-RC distance histogram (including 28 fixed points)
    w_set = set(words_list)
    assert len(w_set) == EXPECTED_LOWER
    self_rc_hist = [0] * (N + 1)
    for w in words_list:
        rc = w[::-1].translate(COMP_TABLE)
        assert rc in w_set
        d_rc = sum(1 for a, b in zip(w, rc) if a != b)
        self_rc_hist[d_rc] += 1
    assert sum(self_rc_hist) == EXPECTED_LOWER
    assert self_rc_hist[0] == 28

    # Direct exact pairwise certification across all C(2,136, 2) = 2,280,180 unordered pairs
    hist = verify_all_pairs_bitparallel(words_list)

    # Extra character-by-character cross-check on a 128-word subsample (8,128 pairs)
    step = EXPECTED_LOWER // 128
    sample = [words_list[k * step] for k in range(128)]
    for i in range(len(sample)):
        wi = sample[i]
        for j in range(i + 1, len(sample)):
            wj = sample[j]
            assert sum(1 for a, b in zip(wi, wj) if a != b) >= D

    # Canonical SHA-256 over concatenated sorted 20-char ASCII DNA strings
    words_sha256 = hashlib.sha256("".join(words_list).encode("ascii")).hexdigest()

    payload = {
        "qr29_shortened_S9": list(S9),
        "qr29_punctured": PUNC,
        "kept_display_order_qr29": [kept[j] for j in display_order],
        "gc_projection_u10": U10,
        "gc_projection_v10": V10,
        "gc_shift_hex": f"0x{S_MASK:05x}",
        "parent_code_size": 4096,
        "parent_min_distance": min_wt_parent,
        "gc_image_rank": 11,
        "gc_kernel_size": 2,
        "gc_kernel_nonzero_weight": ker_nonzero_wt,
        "distinct_gc_masks": len(gc_masks_seen),
        "dual_gc_dim": 9,
        "dual_gc_weight_distribution": u_wt_dist,
        "watson_crick_closed": True,
        "self_rc_fixed_points": self_rc_hist[0],
        "self_rc_distance_histogram": {
            str(k): self_rc_hist[k] for k in range(N + 1) if self_rc_hist[k]
        },
        "distance_histogram_unordered": {
            str(k): hist[k] for k in range(N + 1) if hist[k]
        },
        "total_unordered_pairs": EXPECTED_LOWER * (EXPECTED_LOWER - 1) // 2,
        "words_sha256": words_sha256,
        "words": words_list,
    }
    return payload, words_list


@cache
def contrast19(a: int, b: int, ell: int, r: int) -> int:
    return sum(
        (-1 if i & 1 else 1)
        * comb(ell, i)
        * perm(W19 - r - a, ell - i)
        * perm(N19 - W19 - r - b, ell - i)
        * (perm(r, i) ** 2)
        for i in range(ell + 1)
    )


def psd_kernel19(a: int, b: int, ell: int, r: int, j: int, t: int) -> int:
    u = W19 - r
    v = N19 - W19 - r
    if a > u or b > v:
        return 0
    return kraw(u, a, j) * kraw(v, b, t) * contrast19(a, b, ell, r)


def cell_kernel19(a: int, b: int, c: int, d: int, r: int, j: int, t: int) -> int:
    u = W19 - r
    v = N19 - W19 - r
    if a > u or b > v:
        return 0
    return comb(u - j, a) * comb(v - t, b) * comb(u - a, c) * comb(v - b, d)


def cell_collisions19(a: int, b: int, c: int, d: int, m: int) -> int:
    num_cells = (
        comb(N19, a)
        * comb(N19 - a, b)
        * comb(N19 - a - b, c)
        * comb(N19 - a - b - c, d)
        * (1 << (a + b))
    )
    hits = (
        m
        * comb(W19, a)
        * comb(N19 - W19, b)
        * comb(W19 - a, c)
        * comb(N19 - W19 - b, d)
    )
    q, e = divmod(hits, num_cells)
    return (num_cells - e) * q * q + e * (q + 1) * (q + 1)


def verify_upper_bound(words_20: list[str]) -> dict:
    """Certify A_4^(GC)(19, 11, 9) <= 11,963 via exact integer PSD+occupancy dual, then lift x4 to 47,852."""
    # 1. Validate every PSD and occupancy cell dual term
    seen_psd = set()
    for a, b, ell, coeff in PSD_19:
        assert 0 <= a <= W19 and 0 <= b <= N19 - W19
        assert 0 <= ell <= min(W19 - a, N19 - W19 - b)
        assert (a, b, ell) != (0, 0, 0)
        assert isinstance(coeff, int) and coeff > 0
        assert (a, b, ell) not in seen_psd
        seen_psd.add((a, b, ell))

    seen_cells = set()
    for a, b, c, d, coeff in CELLS_19:
        assert 0 <= a <= W19 and 0 <= b <= N19 - W19
        assert 0 <= c <= W19 - a and 0 <= d <= N19 - W19 - b
        assert (a, b, c, d) != (0, 0, 0, 0)
        assert isinstance(coeff, int) and coeff > 0
        assert (a, b, c, d) not in seen_cells
        seen_cells.add((a, b, c, d))

    def score_psd(r: int, j: int, t: int) -> int:
        return sum(coeff * psd_kernel19(a, b, ell, r, j, t) for a, b, ell, coeff in PSD_19)

    def score_cell(r: int, j: int, t: int) -> int:
        return sum(coeff * cell_kernel19(a, b, c, d, r, j, t) for a, b, c, d, coeff in CELLS_19)

    def score(r: int, j: int, t: int) -> int:
        return score_psd(r, j, t) + score_cell(r, j, t)

    # 2. Verify 1-step GC Johnson first-coordinate partition + A<->C, T<->G isometry on our explicit code
    slices_19: dict[str, list[str]] = {"A": [], "T": [], "C": [], "G": []}
    for w in words_20:
        first = w[0]
        tail = w[1:]
        if first in ("A", "T"):
            # Map S(19, 10) bijectively and isometrically to S(19, 9) via A<->C, T<->G
            tail = tail.translate(GC_SWAP_TABLE)
        assert len(tail) == N19 and sum(1 for ch in tail if ch in GC_CHARS) == W19
        slices_19[first].append(tail)
    assert sum(len(v) for v in slices_19.values()) == len(words_20)

    # 3. Empirical kernel sanity check on a 64-word subset of S(19, 9):
    #    confirm ordered-pair PSD sum >= 0 and occupancy sum >= exact integer floor!
    emp_words = slices_19["C"][:64]
    assert len(emp_words) == 64
    emp_triples: dict[tuple[int, int, int], int] = {}
    for x in emp_words:
        for y in emp_words:
            r = j = t = 0
            for cx, cy in zip(x, y):
                gx = cx in GC_CHARS
                gy = cy in GC_CHARS
                if gx and not gy:
                    r += 1
                elif gx and gy and cx != cy:
                    j += 1
                elif (not gx) and (not gy) and cx != cy:
                    t += 1
            key = (r, j, t)
            emp_triples[key] = emp_triples.get(key, 0) + 1
    assert sum(emp_triples.values()) == len(emp_words) * len(emp_words)
    emp_psd_sum = sum(cnt * score_psd(r, j, t) for (r, j, t), cnt in emp_triples.items())
    emp_cell_sum = sum(cnt * score_cell(r, j, t) for (r, j, t), cnt in emp_triples.items())
    emp_cell_floor = sum(
        coeff * cell_collisions19(a, b, c, d, len(emp_words))
        for a, b, c, d, coeff in CELLS_19
    )
    assert emp_psd_sum >= 0
    assert emp_cell_sum >= emp_cell_floor

    # 4. Exhaustive exact integer check over ALL admissible (r, j, t) triples in S(19, 9) with 2r + j + t >= 11
    s0 = score(0, 0, 0)
    h_floor = sum(
        coeff * cell_collisions19(a, b, c, d, M_EXCL_19)
        for a, b, c, d, coeff in CELLS_19
    )
    u_max = None
    triples_checked = 0
    for r in range(W19 + 1):
        u_rem = W19 - r
        v_rem = N19 - W19 - r
        for j in range(u_rem + 1):
            for t in range(v_rem + 1):
                if 2 * r + j + t >= D:
                    val = score(r, j, t)
                    if u_max is None or val > u_max:
                        u_max = val
                    triples_checked += 1
    assert u_max is not None and triples_checked == 280

    cap = M_EXCL_19 * s0 + M_EXCL_19 * (M_EXCL_19 - 1) * u_max
    gap = h_floor - cap
    assert gap > 0

    # 5. Exact 1-step GC Johnson lifting: A_4^(GC)(20, 11, 10) <= 4 * A_4^(GC)(19, 11, 9)
    ub_19 = M_EXCL_19 - 1
    assert ub_19 == UB_19
    ub_20 = 4 * ub_19
    assert ub_20 == EXPECTED_UPPER
    assert EXPECTED_LOWER <= ub_20

    return {
        "method": "S(19,9)_PSD_plus_occupancy_lifted_1step_GC_Johnson",
        "base_n": N19,
        "base_w": W19,
        "base_d": D,
        "psd_terms": len(PSD_19),
        "occupancy_cells": [[a, b, c, d] for a, b, c, d, _ in CELLS_19],
        "triples_checked": triples_checked,
        "m_excluded_19": M_EXCL_19,
        "ub_19": ub_19,
        "johnson_factor": 4,
        "ub_20": ub_20,
        "S0": str(s0),
        "U": str(u_max),
        "H": str(h_floor),
        "cap": str(cap),
        "gap": str(gap),
        "first_coord_slice_sizes": {k: len(v) for k, v in slices_19.items()},
    }


def main() -> None:
    lb_payload, words_list = build_and_verify_lower_bound()
    ub_payload = verify_upper_bound(words_list)

    record = {
        "table": "GC",
        "n": N,
        "d": D,
        "w": W,
        "size": EXPECTED_LOWER,
        "upper_bound": EXPECTED_UPPER,
        "construction": "QR29_shortened_S9_punctured_inf_rank11_GC_slice_with_self_RC_fixed_points",
        "lower_bound_certificate": lb_payload,
        "upper_bound_certificate": ub_payload,
    }
    claim = {"interval": [str(EXPECTED_LOWER), str(EXPECTED_UPPER)]}
    print(json.dumps(record, separators=(",", ":")))
    print(json.dumps(claim))


if __name__ == "__main__":
    main()
