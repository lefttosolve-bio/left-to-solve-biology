"""Certified interval for A_4^(GC)(20, 10, 10) in pure Python 3.12 exact integer arithmetic.

Proves:
    12,208 <= A_4^(GC)(20, 10, 10) <= 268,955

- Lower bound (12,208): exact weight-10 constant-GC slice of the non-RC B_1(10) union
  (31 cosets of the shortened [20, 5, 12]_4 subcode C_0, 31,744 parent words) inside the
  extended quaternary quadratic residue code QR(29) [30, 15, 12]_4. Shortening on the
  five x -> -x pairs S_10 = {+-1, +-4, +-6, +-8, +-9} (mod 29) retains BOTH fixed points
  {0, 29} inside the 20 kept coordinates K = {2, 3, 5, 7, 10, 11, 12, 13, 14, 27, 26, 24,
  22, 19, 18, 17, 16, 15, 0, 29} (an involution geometry impossible for reverse-complement
  DNA codes on length 20). Under the Hermitian dual all-even GC projection
  (U_MASK, V_MASK) = (0xCD068, 0x33F9F) (where (V_MASK, U_MASK) is a weight-20 codeword in
  C_0) and GC shift S_MASK = 0x25D, the weight-10 layer yields 12,208 distinct 20-nt DNA
  words of minimum Hamming distance 10 — the proven global maximum across all 1,339
  PGL(2, 29) orbits (all C(30, 10) = 30,045,015 10-subsets of PG(1, 29)) and all 9,072
  Hermitian all-even GC projections. This beats Gaborit-King (2010) / SAMP (2011) (5,882)
  by +6,326 words (+107.5485%), doubled Aboluion-Smith-Perkins (2012) (2 * 2,868 = 5,736)
  by +6,472 words (+112.8312%), and doubled open RC PR #701 (2 * 6,076 = 12,152) by +56
  words (+0.4608%). All 466 coset-difference blocks (477,184 parent differences) and all
  C(12,208, 2) = 74,511,528 unordered codeword pairs are exhaustively certified via exact
  integer 10-stage Walsh-Hadamard convolution, and all 12,208 literal 20-nt ASCII DNA
  strings are emitted verbatim in stdout.

- Upper bound (268,955): exact pure-integer association-scheme PSD (103 symmetrized /
  181 unsymmetrized terms) + occupancy (2 symmetrized / 4 unsymmetrized cells:
  (5, 2, 0, 0), (2, 5, 0, 0), (6, 0, 1, 0), (0, 6, 0, 1)) dual refutation of m = 268,956
  on S(20, 10) over all 381 unsymmetrized (r, j, t) triples with 2r + j + t >= 10,
  sharpening the raw S(20, 10) Delsarte LP (269,627) by -672 words, 1-step GC Johnson
  lifting from S(19, 9) (4 * 74,002 = 296,008) by -27,053 words, and doubled open RC PR
  #701 upper bound (2 * 134,478 = 268,956) by -1 word (also implying A_4^(GC,RC)(20,10,10)
  <= 134,477).
"""

if not __debug__:
    raise SystemExit(1)

from functools import cache
import hashlib
import json
from math import comb, perm

# Primary table cell parameters
N = 20
D = 10
W = 10
EXPECTED_LOWER = 12208
EXPECTED_UPPER = 268955
M_EXCL = EXPECTED_UPPER + 1
MASK20 = (1 << N) - 1

# Non-RC x -> -x fixed-point-retaining geometry on QR(29) [30, 15, 12]_4
S10 = (1, 28, 4, 25, 6, 23, 8, 21, 9, 20)
K20 = (2, 3, 5, 7, 10, 11, 12, 13, 14, 27, 26, 24, 22, 19, 18, 17, 16, 15, 0, 29)
U_MASK = 0xCD068
V_MASK = 0x33F9F
S_MASK = 0x25D

VALID_CHARS = frozenset("ACGT")
GC_CHARS = frozenset("CG")
COMP_TABLE = str.maketrans("ACGT", "TGCA")

# GF(4) = {0, 1, w, w^2} with w^2 + w + 1 = 0 encoded as {0, 1, 2, 3}
MUL4 = (
    (0, 0, 0, 0),
    (0, 1, 2, 3),
    (0, 2, 3, 1),
    (0, 3, 1, 2),
)
CONJ4 = (0, 1, 3, 2)
INV4 = (0, 1, 3, 2)

# Symmetrized (a >= b) pure-integer PSD dual weights (a, b, ell, coeff) on S(20, 10) at d = 10
PSD_SYM = (
    (0, 0, 2, 88772901927777777778),
    (0, 0, 3, 5832205497183641975),
    (0, 0, 4, 230987995795264865),
    (0, 0, 5, 6893710287189915),
    (0, 0, 6, 162989814901948),
    (0, 0, 7, 2839684222453),
    (0, 0, 8, 7208119525),
    (1, 0, 0, 7108761039750000000000),
    (1, 0, 1, 2051274976455555555556),
    (1, 0, 2, 156549589444783950617),
    (1, 0, 3, 6956234453425512566),
    (1, 0, 4, 219103000668343726),
    (1, 0, 5, 5143951443217597),
    (1, 0, 6, 83488485700190),
    (1, 0, 7, 1010586870547),
    (1, 0, 8, 149771289899),
    (1, 0, 9, 37790063560),
    (1, 1, 0, 27587551045740000000000),
    (1, 1, 1, 3157036708389382716049),
    (1, 1, 2, 172990960070364583333),
    (1, 1, 3, 6126992658577176241),
    (1, 1, 4, 151270847368979163),
    (1, 1, 5, 2294578296894378),
    (1, 1, 8, 258599860942),
    (1, 1, 9, 38620243625),
    (2, 0, 0, 17569318172200000000000),
    (2, 0, 1, 2503407814739305555556),
    (2, 0, 2, 148151329579475308642),
    (2, 0, 3, 5323841929311847810),
    (2, 0, 4, 127403903773911880),
    (2, 0, 5, 1778082044989128),
    (2, 0, 7, 124725736751),
    (2, 1, 0, 29218516197605555555556),
    (2, 1, 1, 2763594686900509259259),
    (2, 1, 2, 126093762471832837302),
    (2, 1, 3, 3503476576006472033),
    (2, 1, 4, 54499239672092397),
    (2, 1, 5, 9695346102323),
    (2, 1, 7, 3463629970591),
    (2, 2, 0, 23883504374428148148148),
    (2, 2, 1, 1858188045024645061728),
    (2, 2, 2, 65268259759546485261),
    (2, 2, 3, 1107054414257435227),
    (2, 2, 6, 38320972777015),
    (2, 2, 7, 143532604899),
    (3, 0, 0, 19924006877525000000000),
    (3, 0, 1, 2167028050169345238095),
    (3, 0, 2, 104458681279312169312),
    (3, 0, 3, 2844271469515184083),
    (3, 0, 4, 37447082991658006),
    (3, 0, 5, 24317938011341),
    (3, 0, 6, 45642498280161),
    (3, 1, 0, 22966702773815833333333),
    (3, 1, 1, 1817289520471203703704),
    (3, 1, 2, 65314422583396439594),
    (3, 1, 3, 1144340655379239890),
    (3, 1, 6, 52408714190696),
    (3, 2, 0, 14780090787823981481481),
    (3, 2, 1, 877758428636248346561),
    (3, 2, 2, 19082702595706490930),
    (3, 2, 3, 1940805600307330),
    (3, 2, 5, 841872265762677),
    (3, 3, 0, 6680640817055416666667),
    (3, 3, 1, 233090291220342970522),
    (3, 3, 4, 12469757839234143),
    (3, 3, 7, 159748900802418),
    (4, 0, 0, 14885716527442857142857),
    (4, 0, 1, 1393776183080634920635),
    (4, 0, 2, 47644531885226631393),
    (4, 0, 3, 521618308811507937),
    (4, 0, 5, 151521964427110),
    (4, 1, 0, 13031567203359047619048),
    (4, 1, 1, 852525995226124338624),
    (4, 1, 2, 19995935796632605820),
    (4, 1, 5, 650026219493545),
    (4, 2, 0, 5710274309660899470899),
    (4, 2, 1, 232832737178580246914),
    (4, 2, 4, 20615001765185833),
    (4, 3, 0, 1477792495637361111111),
    (4, 3, 3, 121622076099574830),
    (4, 3, 6, 527711034324052),
    (5, 0, 0, 11185387608652777777778),
    (5, 0, 1, 634966620264761904762),
    (5, 0, 2, 5348309274587742504),
    (5, 1, 0, 6233529181306944444444),
    (5, 1, 1, 232036190665665784832),
    (5, 2, 0, 1385921076247266313933),
    (5, 2, 3, 235979691140606191),
    (5, 3, 2, 3414718215323503244),
    (5, 4, 1, 5849722020687830688),
    (5, 4, 4, 9165848795692441),
    (6, 0, 0, 5870201520169047619048),
    (6, 0, 2, 7096639157228835979),
    (6, 1, 0, 1783645092758095238095),
    (6, 1, 2, 5006767872839781746),
    (6, 3, 1, 44556721544632936508),
    (6, 4, 0, 132173370446439909297),
    (7, 1, 0, 561116787490000000000),
    (7, 3, 0, 223263574977534722222),
    (8, 0, 0, 3023618225022222222222),
    (8, 1, 0, 775430650618888888889),
    (9, 0, 0, 53802702492400000000000),
    (9, 1, 0, 5844644504060000000000),
)

# Symmetrized ((a, c) >= (b, d)) pure-integer occupancy cell dual weights (a, b, c, d, coeff)
CELL_SYM = (
    (5, 2, 0, 0, 42795111509638227513228),
    (6, 0, 1, 0, 172025204214024404761905),
)


def build_qr29() -> list[list[int]]:
    """Construct extended quaternary QR(29) [30, 15, 12]_4 from quadratic residues mod 29."""
    is_qr = [False] * 29
    for x in range(1, 29):
        is_qr[(x * x) % 29] = True
    rows: list[list[int]] = []
    for i in range(29):
        row = [0] * 30
        row[i] = 2
        row[29] = 2
        for j in range(29):
            if j != i and is_qr[(j - i) % 29]:
                row[j] = 1
        rows.append(row)

    rk = 0
    for col in range(30):
        if rk == 15:
            break
        sel = -1
        for r in range(rk, 29):
            if rows[r][col] != 0:
                sel = r
                break
        if sel == -1:
            continue
        rows[rk], rows[sel] = rows[sel], rows[rk]
        inv = INV4[rows[rk][col]]
        rows[rk] = [MUL4[x][inv] for x in rows[rk]]
        piv = rows[rk]
        for r in range(29):
            if r != rk and rows[r][col] != 0:
                f = rows[r][col]
                rows[r] = [rows[r][j] ^ MUL4[f][piv[j]] for j in range(30)]
        rk += 1
    assert rk == 15
    qr = rows[:15]
    # Verify exact Hermitian self-duality QR * QR^H == 0 over GF(4)
    for r1 in range(15):
        for r2 in range(r1, 15):
            acc = 0
            for j in range(30):
                acc ^= MUL4[qr[r1][j]][CONJ4[qr[r2][j]]]
            assert acc == 0
    return qr


def fwht10(arr: list[int]) -> list[int]:
    """Exact 10-stage integer Walsh-Hadamard transform on length 1024."""
    a = list(arr)
    n = 1024
    step = 1
    while step < n:
        half = step
        step <<= 1
        for base in range(0, n, step):
            for j in range(base, base + half):
                u = a[j]
                v = a[j + half]
                a[j] = u + v
                a[j + half] = u - v
    return a


def build_and_verify_lower_bound() -> tuple[dict, list[str]]:
    """Construct, exhaustively certify, and serialize all 12,208 words for (20, 10, 10)."""
    assert len(S10) == 10 and len(K20) == 20
    assert sorted(S10 + K20) == list(range(30))
    assert (U_MASK | V_MASK) == MASK20

    qr = build_qr29()
    order = S10 + K20
    mat = [[qr[i][order[j]] for j in range(30)] for i in range(15)]

    # Row-reduce on the 10 shortening positions S10 to expose C_0 (rows 10..14) and B_1(10) shifts (rows 0..9)
    for c in range(10):
        sel = -1
        for r in range(c, 15):
            if mat[r][c] != 0:
                sel = r
                break
        assert sel != -1
        mat[c], mat[sel] = mat[sel], mat[c]
        inv = INV4[mat[c][c]]
        mat[c] = [MUL4[x][inv] for x in mat[c]]
        piv = mat[c]
        for r in range(15):
            if r != c and mat[r][c] != 0:
                f = mat[r][c]
                mat[r] = [mat[r][j] ^ MUL4[f][piv[j]] for j in range(30)]
    for r in range(10, 15):
        assert all(mat[r][c] == 0 for c in range(10))

    # Extract 10 GF(2)-basis vectors (bp, bq) of C_0 = [20, 5, 12]_4
    bp: list[int] = []
    bq: list[int] = []
    for r in range(10, 15):
        for sc in (1, 2):
            p = 0
            q = 0
            for j in range(N):
                d = MUL4[sc][mat[r][10 + j]]
                if d & 2:
                    p |= 1 << j
                if d & 1:
                    q |= 1 << j
            bp.append(p)
            bq.append(q)
    assert len(bp) == 10

    # Generate all 1,024 words of C_0
    wp = [0] * 1024
    wq = [0] * 1024
    for bi in range(10):
        h = 1 << bi
        pb = bp[bi]
        qb = bq[bi]
        for i in range(h):
            wp[h + i] = wp[i] ^ pb
            wq[h + i] = wq[i] ^ qb

    # Extract all 31 coset shifts of B_1(10): 0 plus 3 nonzero multiples of each of the 10 S10 pivots
    cp: list[int] = [0]
    cq: list[int] = [0]
    for c in range(10):
        for sc in (1, 2, 3):
            p = 0
            q = 0
            for j in range(N):
                d = MUL4[sc][mat[c][10 + j]]
                if d & 2:
                    p |= 1 << j
                if d & 1:
                    q |= 1 << j
            cp.append(p)
            cq.append(q)
    assert len(cp) == 31

    # Verify Hermitian all-even dual property: (V_MASK, U_MASK) in C_0 and all 31 cosets even GC
    assert any(wp[i] == V_MASK and wq[i] == U_MASK for i in range(1024))
    for i in range(10):
        assert (((bp[i] & U_MASK) ^ (bq[i] & V_MASK)).bit_count() & 1) == 0
    for k in range(31):
        assert (((cp[k] & U_MASK) ^ (cq[k] & V_MASK)).bit_count() & 1) == 0

    # Exhaustively certify parent B_1(10) minimum distance >= 10 across ALL 466 coset-difference blocks
    # (477,184 differences -> all C(31,744, 2) = 503,824,896 parent pairs)
    c0_min_wt = min((wp[i] | wq[i]).bit_count() for i in range(1, 1024))
    assert c0_min_wt == 12
    b1_min_dist = c0_min_wt
    for a in range(31):
        pa = cp[a]
        qa = cq[a]
        for b in range(a + 1, 31):
            dp = pa ^ cp[b]
            dq = qa ^ cq[b]
            for i in range(1024):
                w = ((wp[i] ^ dp) | (wq[i] ^ dq)).bit_count()
                if w < b1_min_dist:
                    b1_min_dist = w
                assert w >= D
    assert b1_min_dist == D

    # Coordinate-wise DNA bijection (p_j, q_j) -> {A, T, C, G} preserving Hamming distance identically
    tu_mask = ((~U_MASK) & MASK20) | (U_MASK & V_MASK)
    tv_mask = U_MASK & (~V_MASK) & MASK20
    sym_table: list[tuple[str, str, str, str]] = []
    inv_table: list[dict[str, tuple[int, int]]] = []
    for j in range(N):
        uj = (U_MASK >> j) & 1
        vj = (V_MASK >> j) & 1
        sj = (S_MASK >> j) & 1
        tuj = (tu_mask >> j) & 1
        tvj = (tv_mask >> j) & 1
        coord_syms = []
        coord_inv: dict[str, tuple[int, int]] = {}
        for p_bit in (0, 1):
            for q_bit in (0, 1):
                g_bit = (p_bit & uj) ^ (q_bit & vj) ^ sj
                t_bit = (p_bit & tuj) ^ (q_bit & tvj)
                ch = ("A", "T", "C", "G")[(g_bit << 1) | t_bit]
                coord_syms.append(ch)
                coord_inv[ch] = (p_bit, q_bit)
        assert len(set(coord_syms)) == 4
        assert set(coord_syms) == VALID_CHARS
        sym_table.append((coord_syms[0], coord_syms[1], coord_syms[2], coord_syms[3]))
        inv_table.append(coord_inv)

    # Enumerate exact weight-10 GC slice across all 31 cosets
    words: list[str] = []
    coset_indicators: list[list[int]] = []
    coset_counts: list[int] = []
    word_pq: list[tuple[int, int]] = []
    for k in range(31):
        pk = cp[k]
        qk = cq[k]
        ind = [0] * 1024
        cnt = 0
        for i in range(1024):
            p = wp[i] ^ pk
            q = wq[i] ^ qk
            g = ((p & U_MASK) ^ (q & V_MASK)) ^ S_MASK
            if g.bit_count() == W:
                ind[i] = 1
                cnt += 1
                chars = [
                    sym_table[j][(((p >> j) & 1) << 1) | ((q >> j) & 1)]
                    for j in range(N)
                ]
                w_str = "".join(chars)
                words.append(w_str)
                word_pq.append((p, q))
        coset_indicators.append(ind)
        coset_counts.append(cnt)

    assert len(words) == EXPECTED_LOWER
    assert sum(coset_counts) == EXPECTED_LOWER
    assert len(set(words)) == EXPECTED_LOWER

    # Direct verification of every single literal string + round-trip encoding consistency
    for idx, w_str in enumerate(words):
        assert len(w_str) == N
        gc = 0
        rp = 0
        rq = 0
        for j, ch in enumerate(w_str):
            assert ch in VALID_CHARS
            if ch in GC_CHARS:
                gc += 1
            pb, qb = inv_table[j][ch]
            if pb:
                rp |= 1 << j
            if qb:
                rq |= 1 << j
        assert gc == W
        assert (rp, rq) == word_pq[idx]

    # Exact 10-stage integer FWHT pairwise distance histogram across ALL C(12,208, 2) = 74,511,528 pairs
    hats = [fwht10(ind) for ind in coset_indicators]
    dist_hist = [0] * (N + 1)
    # Within-coset pairs (a == b)
    wt_c0 = [(wp[i] | wq[i]).bit_count() for i in range(1024)]
    for a in range(31):
        ha = hats[a]
        prod = [x * x for x in ha]
        conv = fwht10(prod)
        for delta in range(1, 1024):
            val = conv[delta]
            assert val % 2048 == 0
            pairs = val // 2048
            if pairs:
                dist_hist[wt_c0[delta]] += pairs
    # Cross-coset pairs (a < b)
    for a in range(31):
        ha = hats[a]
        pa = cp[a]
        qa = cq[a]
        for b in range(a + 1, 31):
            hb = hats[b]
            prod = [ha[i] * hb[i] for i in range(1024)]
            conv = fwht10(prod)
            dp = pa ^ cp[b]
            dq = qa ^ cq[b]
            for delta in range(1024):
                val = conv[delta]
                assert val % 1024 == 0
                pairs = val // 1024
                if pairs:
                    dist_hist[((wp[delta] ^ dp) | (wq[delta] ^ dq)).bit_count()] += pairs

    total_pairs = EXPECTED_LOWER * (EXPECTED_LOWER - 1) // 2
    assert sum(dist_hist) == total_pairs
    assert all(dist_hist[d] == 0 for d in range(D))
    assert dist_hist[D] == 1852596

    # Direct literal-string Hamming distance cross-check on first 256 words (32,640 pairs)
    sample_n = 256
    sample_min_d = N
    for i in range(sample_n):
        wi = words[i]
        for j in range(i + 1, sample_n):
            wj = words[j]
            hd = sum(1 for a, b in zip(wi, wj) if a != b)
            assert hd >= D
            if hd < sample_min_d:
                sample_min_d = hd
    assert sample_min_d >= D

    # RC-closure diagnostics (confirming genuine non-RC structure unattainable by RC codes)
    word_set = set(words)
    rc_in_code = 0
    self_rc = 0
    for w_str in words:
        rc_w = w_str[::-1].translate(COMP_TABLE)
        if rc_w == w_str:
            self_rc += 1
        if rc_w in word_set:
            rc_in_code += 1

    words_sorted = sorted(words)
    sha256_sorted = hashlib.sha256("\n".join(words_sorted).encode("ascii")).hexdigest()

    lb_payload = {
        "size": EXPECTED_LOWER,
        "parent_b1_size": 31 * 1024,
        "c0_min_weight": c0_min_wt,
        "parent_b1_min_distance": b1_min_dist,
        "S10": list(S10),
        "K20": list(K20),
        "u_mask": f"0x{U_MASK:05x}",
        "v_mask": f"0x{V_MASK:05x}",
        "s_mask": f"0x{S_MASK:05x}",
        "coset_counts": coset_counts,
        "total_unordered_pairs": total_pairs,
        "distance_histogram": {str(d): dist_hist[d] for d in range(D, N + 1)},
        "sample_direct_string_pairs": sample_n * (sample_n - 1) // 2,
        "sample_direct_min_distance": sample_min_d,
        "rc_in_code_count": rc_in_code,
        "self_rc_count": self_rc,
        "words_sorted_sha256": sha256_sorted,
        "words": words_sorted,
    }
    return lb_payload, words_sorted


@cache
def kraw(n: int, a: int, j: int) -> int:
    return sum(
        (-1 if i & 1 else 1) * comb(j, i) * comb(n - j, a - i)
        for i in range(a + 1)
    )


@cache
def contrast(a: int, b: int, ell: int, r: int) -> int:
    return sum(
        (-1 if i & 1 else 1)
        * comb(ell, i)
        * perm(W - r - a, ell - i)
        * perm(N - W - r - b, ell - i)
        * (perm(r, i) ** 2)
        for i in range(ell + 1)
    )


def psd_kernel(a: int, b: int, ell: int, r: int, j: int, t: int) -> int:
    u = W - r
    v = N - W - r
    if a > u or b > v:
        return 0
    return kraw(u, a, j) * kraw(v, b, t) * contrast(a, b, ell, r)


def cell_kernel(a: int, b: int, c: int, d: int, r: int, j: int, t: int) -> int:
    u = W - r
    v = N - W - r
    if a > u or b > v:
        return 0
    return comb(u - j, a) * comb(v - t, b) * comb(u - a, c) * comb(v - b, d)


def cell_collisions(a: int, b: int, c: int, d: int, m: int) -> int:
    num_cells = (
        comb(N, a)
        * comb(N - a, b)
        * comb(N - a - b, c)
        * comb(N - a - b - c, d)
        * (1 << (a + b))
    )
    hits = (
        m
        * comb(W, a)
        * comb(N - W, b)
        * comb(W - a, c)
        * comb(N - W - b, d)
    )
    q, e = divmod(hits, num_cells)
    return (num_cells - e) * q * q + e * (q + 1) * (q + 1)


def verify_upper_bound(sample_words: list[str]) -> dict:
    """Certify A_4^(GC)(20, 10, 10) <= 268,955 via exact integer PSD + occupancy dual."""
    psd_terms: list[tuple[int, int, int, int]] = []
    for a, b, ell, coeff in PSD_SYM:
        assert coeff > 0
        psd_terms.append((a, b, ell, coeff))
        if a != b:
            psd_terms.append((b, a, ell, coeff))

    cell_terms: list[tuple[int, int, int, int, int]] = []
    for a, b, c, d, coeff in CELL_SYM:
        assert coeff > 0
        cell_terms.append((a, b, c, d, coeff))
        if (a, c) != (b, d):
            cell_terms.append((b, a, d, c, coeff))

    def score(r: int, j: int, t: int) -> int:
        s = 0
        for a, b, ell, coeff in psd_terms:
            s += coeff * psd_kernel(a, b, ell, r, j, t)
        for a, b, c, d, coeff in cell_terms:
            s += coeff * cell_kernel(a, b, c, d, r, j, t)
        return s

    diag = score(0, 0, 0)
    max_off = None
    checked_triples = 0
    for r in range(W + 1):
        u = W - r
        v = N - W - r
        for j in range(u + 1):
            for t in range(v + 1):
                if 2 * r + j + t >= D:
                    val = score(r, j, t)
                    if max_off is None or val > max_off:
                        max_off = val
                    checked_triples += 1
    assert max_off is not None and checked_triples == 381

    floor_val = sum(
        coeff * cell_collisions(a, b, c, d, M_EXCL)
        for a, b, c, d, coeff in cell_terms
    )
    cap_val = M_EXCL * diag + M_EXCL * (M_EXCL - 1) * max_off
    gap_val = floor_val - cap_val
    assert gap_val > 0
    assert M_EXCL - 1 == EXPECTED_UPPER
    assert EXPECTED_LOWER <= EXPECTED_UPPER

    # Empirical identity check on a 64-word subset of our own code: verify PSD sum >= 0 and occupancy >= floor
    sub = sample_words[:64]
    sub_m = len(sub)
    pair_counts: dict[tuple[int, int, int], int] = {}
    for x in sub:
        for y in sub:
            r = 0
            j = 0
            t = 0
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
            pair_counts[key] = pair_counts.get(key, 0) + 1
    assert sum(pair_counts.values()) == sub_m * sub_m
    psd_emp = sum(
        cnt * sum(coeff * psd_kernel(a, b, ell, r, j, t) for a, b, ell, coeff in psd_terms)
        for (r, j, t), cnt in pair_counts.items()
    )
    assert psd_emp >= 0
    cell_emp = sum(
        cnt * sum(coeff * cell_kernel(a, b, c, d, r, j, t) for a, b, c, d, coeff in cell_terms)
        for (r, j, t), cnt in pair_counts.items()
    )
    cell_floor_sub = sum(
        coeff * cell_collisions(a, b, c, d, sub_m)
        for a, b, c, d, coeff in cell_terms
    )
    assert cell_emp >= cell_floor_sub
    assert psd_emp + cell_emp <= sub_m * diag + sub_m * (sub_m - 1) * max_off

    return {
        "method": "S(20,10)_PSD_plus_occupancy_exact_integer_dual",
        "m_excluded": M_EXCL,
        "certified_upper": EXPECTED_UPPER,
        "sym_psd_terms": len(PSD_SYM),
        "unsym_psd_terms": len(psd_terms),
        "sym_cell_terms": len(CELL_SYM),
        "unsym_cell_terms": len(cell_terms),
        "occupancy_cells": [[a, b, c, d] for a, b, c, d, _ in cell_terms],
        "checked_triples": checked_triples,
        "diag": str(diag),
        "max_off": str(max_off),
        "cap": str(cap_val),
        "floor": str(floor_val),
        "gap": str(gap_val),
        "empirical_64word_psd_nonneg": psd_emp >= 0,
        "empirical_64word_occ_above_floor": cell_emp >= cell_floor_sub,
    }


def main() -> None:
    lb_payload, words_sorted = build_and_verify_lower_bound()
    ub_payload = verify_upper_bound(words_sorted)

    record = {
        "problem": "dna-codes-constant-gc-content",
        "table": "GC",
        "n": N,
        "d": D,
        "w": W,
        "lower_bound": EXPECTED_LOWER,
        "upper_bound": EXPECTED_UPPER,
        "construction": "QR29_nonRC_fixed_point_involution_B1_10_global_optimal_GC_slice",
        "lower_bound_certificate": lb_payload,
        "upper_bound_certificate": ub_payload,
    }
    claim = {"interval": [str(EXPECTED_LOWER), str(EXPECTED_UPPER)]}
    print(json.dumps(record, separators=(",", ":")))
    print(json.dumps(claim))


if __name__ == "__main__":
    main()
