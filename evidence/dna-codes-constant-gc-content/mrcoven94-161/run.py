r"""Exact pure-integer verifier for 56 <= A_4^{GC,RC}(14, 9, 7) <= 274.

Certifies:
1. Lower bound A_4^{GC,RC}(14, 9, 7) >= 56 (112 distinct DNA words in C union rc(C)):
   a 100% pure-algebraic 2-seed Z_7 x Z_2^2 reverse-complement constant-GC DNA code
   with constant self-RC state (r, j, t) = (3, 2, 2) (d_H(x, rc(x)) = 10 for all 112 words),
   uniform per-position base balance (28 of each base at every coordinate), and exact
   minimum Hamming distance 9 across all C(112, 2) = 6,216 unordered pairs.
2. Upper bound A_4^{GC,RC}(14, 9, 7) <= 274 (strict pure-RC separation below both the
   raw S(14, 7) Delsarte LP ceiling floor(557.31 / 2) = 278 and the ordinary constant-GC
   halved ceiling floor(550 / 2) = 275): a pure-integer Farkas refutation of M = 275
   (m = 550 words) combining 16 degree-<=3 S(14, 7) PSD modes, 4 degree-3 occupancy cells,
   odd-r self-pair parity on S(14, 7), and a single symmetric Watson-Crick mirror-pair
   collision inequality (weight 1), yielding exact integer contradiction margin
   +2,753,670,300 > 0 at common denominator L = 2,425,500, followed by hereditary
   monotonicity.

Uses only Python 3.12 stdlib exact integer arithmetic (zero floats, zero divisions `/`).
"""

if not __debug__:
    raise SystemExit(1)

from functools import cache
import hashlib
import json
from math import comb, gcd, lcm, perm

N = 14
D = 9
W = 7
W2 = 7

SEEDS_Z7_Z2SQ = (
    "AAATCACCCGCGAT",
    "AAGCTGCCCTATTG",
)

CANONICAL_REPS_56 = (
    "AAATCACCCGCGAT", "AAGCTATAGCCCAC", "AAGCTGCCCTATTG", "AATAGGCTGCAGCT",
    "AATCACATCCGCGA", "AATGGCGGATCCAT", "ACAAATCGCGATCC", "ACACCCGATCGAAT",
    "ACCCGACATATCGA", "ACCGCTTTACTAGG", "ACCTAGTAGCGGTA", "ACGTTCGTAACGGA",
    "AGCGCCTACACTAA", "AGCTATACAGCCCA", "AGGCAATGCTTGCA", "AGTACCTGGTAAGC",
    "AGTGTTTCTAGGCG", "ATAAGCTCCCACAG", "ATAGGCATTGCAGC", "ATATTCGGGTGTCG",
    "ATCACAAATCCGCG", "ATCATGGCATTCGC", "ATCCGTTGAACGTC", "ATGGCGATGATCCA",
    "CAAATCACGCGATC", "CAAGCTGCTATTGC", "CACAAATCGATCCG", "CACCCGATATCGAA",
    "CATGGATGCCATTC", "CCCGACAAATATCG", "CCGACACGAATATC", "CCGCTTAGTACTAG",
    "CCGTTATTCGAACG", "CCTAGCGCTAAACA", "CGAATGGTCCATGA", "CGACGTTACGGATA",
    "CGCTTACGGTACTA", "CGTTATCGTCGAAC", "CTAGCGCACTAAAC", "CTATAAGCACAGCC",
    "CTGCAAGTTGCCTA", "CTTACCGTAGGTAC", "GACACCCTCGAATA", "GATCATGATTCGCC",
    "GCAAGCTTATTGCC", "GCCTAGCTAAACAC", "GCGCCTAAACACTA", "GCGGATCTTTGTGA",
    "GCTATAAACAGCCC", "GCTGTGGGCTTATA", "GGATCATTTCGCCA", "GTTATCCCGTCGAA",
    "TAAGCTAGCCCACA", "TACCTAGGCGGTAA", "TAGCGCCCACTAAA", "TCGACGTCGGATAA",
)

EXPECTED_SHA_REPS = "6c59f8088e813cb2d13319468f0d447deed44edebfa8f1938d652d7b42bca27a"
EXPECTED_SHA_FULL = "2d2e7923e90445718d84023c6874dbc84421f22c741e6c0a5cb52df44b67bb13"

# GC<->AT-symmetric pure-integer Farkas certificate refuting M = 275 (m = 550 words):
# 16 degree-<=3 PSD modes + 4 degree-3 occupancy cells + 1 symmetric WC-mirror inequality (w_wc = 1).
TARGET_M_REFUTED = 275
TARGET_WORDS_REFUTED = 550

PSD_WEIGHTS = (
    ((0, 0, 2), 22549),
    ((0, 0, 3), 28450),
    ((0, 1, 0), 3797),
    ((1, 0, 0), 3797),
    ((0, 1, 1), 51226),
    ((1, 0, 1), 51226),
    ((0, 1, 2), 85351),
    ((1, 0, 2), 85351),
    ((0, 2, 0), 7573),
    ((2, 0, 0), 7573),
    ((0, 2, 1), 52159),
    ((2, 0, 1), 52159),
    ((1, 1, 0), 104384),
    ((1, 1, 1), 250363),
    ((1, 2, 0), 125182),
    ((2, 1, 0), 125182),
)

CL_WEIGHTS = (
    ((0, 3, 0, 0), 250250),
    ((3, 0, 0, 0), 250250),
    ((1, 2, 0, 0), 49597),
    ((2, 1, 0, 0), 49597),
)

WC_MIRROR_WEIGHT = 1
WC_Q_NONWC = 31
WC_Q_EVEN = 12

COMP_TABLE = str.maketrans("ACGT", "TGCA")
SW3_TABLE = str.maketrans("ACGT", "TGCA")
SWGC_TABLE = str.maketrans("ACGT", "CATG")
GC_SET = frozenset("CG")
DNA_ALPHABET = frozenset("ACGT")


def rc(word: str) -> str:
    return word.translate(COMP_TABLE)[::-1]


def shift_z7(word: str, step: int) -> str:
    """Simultaneous palindrome-preserving Z_7 cyclic shift of the 7 mirror pairs {i, 13-i}."""
    out = [""] * N
    for i in range(W):
        j = (i + step) % W
        out[j] = word[i]
        out[N - 1 - j] = word[N - 1 - i]
    return "".join(out)


def orbit_z7_z2sq_reps(seed: str) -> list[str]:
    orb: set[str] = set()
    for step in range(W):
        w = shift_z7(seed, step)
        for use_sw3 in (False, True):
            v1 = w.translate(SW3_TABLE) if use_sw3 else w
            for use_swgc in (False, True):
                v = v1.translate(SWGC_TABLE) if use_swgc else v1
                rv = rc(v)
                orb.add(v if v < rv else rv)
    return sorted(orb)


def hamming(x: str, y: str) -> int:
    dist = 0
    for a, b in zip(x, y):
        if a != b:
            dist += 1
    return dist


def pair_state(x: str, y: str) -> tuple[int, int, int]:
    """Association-scheme state (r, j, t) on S(14, 7)."""
    r = 0
    j = 0
    t = 0
    for a, b in zip(x, y):
        ag = a in GC_SET
        bg = b in GC_SET
        if ag and not bg:
            r += 1
        elif ag and bg and a != b:
            j += 1
        elif (not ag) and (not bg) and a != b:
            t += 1
    return (r, j, t)


@cache
def kraw(n_val: int, a: int, j: int) -> int:
    total = 0
    for i in range(a + 1):
        term = comb(j, i) * comb(n_val - j, a - i)
        if i & 1:
            total -= term
        else:
            total += term
    return total


@cache
def contrast(a: int, b: int, ell: int, r: int) -> int:
    total = 0
    for i in range(ell + 1):
        pr = perm(r, i)
        term = comb(ell, i) * perm(W - r - a, ell - i) * perm(W2 - r - b, ell - i) * pr * pr
        if i & 1:
            total -= term
        else:
            total += term
    return total


def psd_val(a: int, b: int, ell: int, r: int, j: int, t: int) -> int:
    u = W - r
    v = W2 - r
    if a > u or b > v:
        return 0
    return kraw(u, a, j) * kraw(v, b, t) * contrast(a, b, ell, r)


def cell_val(a: int, b: int, c: int, d: int, r: int, j: int, t: int) -> int:
    u = W - r
    v = W2 - r
    if a > u or b > v:
        return 0
    return comb(u - j, a) * comb(v - t, b) * comb(u - a, c) * comb(v - b, d)


def coll_min_sq(a: int, b: int, c: int, d: int, m_val: int) -> int:
    nc = (
        comb(N, a)
        * comb(N - a, b)
        * comb(N - a - b, c)
        * comb(N - a - b - c, d)
        * (1 << (a + b))
    )
    hits = m_val * comb(W, a) * comb(W2, b) * comb(W - a, c) * comb(W2 - b, d)
    q, rem = divmod(hits, nc)
    return (nc - rem) * q * q + rem * (q + 1) * (q + 1)


def verify_lower_bound() -> tuple[dict, list[str]]:
    # 1. Reconstruct all 56 canonical RC pairs from the 2 exact Z_7 x Z_2^2 seeds.
    orb0 = orbit_z7_z2sq_reps(SEEDS_Z7_Z2SQ[0])
    orb1 = orbit_z7_z2sq_reps(SEEDS_Z7_Z2SQ[1])
    assert len(orb0) == 28 and len(orb1) == 28
    assert set(orb0).isdisjoint(set(orb1))
    reconstructed_reps = sorted(orb0 + orb1)
    reps = list(CANONICAL_REPS_56)
    assert reconstructed_reps == reps
    assert len(reps) == 56
    assert reps == sorted(set(reps))

    # 2. Construct full RC closure U = C union rc(C) (112 distinct DNA words).
    full_set: set[str] = set()
    self_hist: dict[int, int] = {}
    self_state_hist: dict[str, int] = {}
    for w in reps:
        assert len(w) == N
        assert set(w) <= DNA_ALPHABET
        assert sum(ch in GC_SET for ch in w) == W
        rw = rc(w)
        assert w < rw
        assert len(rw) == N and sum(ch in GC_SET for ch in rw) == W
        d_self = hamming(w, rw)
        assert d_self >= D
        self_hist[d_self] = self_hist.get(d_self, 0) + 1
        st_self = pair_state(w, rw)
        assert st_self[0] % 2 == 1 and st_self[1] % 2 == 0 and st_self[2] % 2 == 0
        key = f"({st_self[0]},{st_self[1]},{st_self[2]})"
        self_state_hist[key] = self_state_hist.get(key, 0) + 2
        full_set.add(w)
        full_set.add(rw)

    full = sorted(full_set)
    assert len(full) == 112
    assert self_hist == {10: 56}
    assert self_state_hist == {"(3,2,2)": 112}

    # 3. Verify invariance of U under all 4 generators of Z_7 x Z_2^3 (order 56).
    assert all(shift_z7(w, 1) in full_set for w in full)
    assert all(w.translate(SW3_TABLE) in full_set for w in full)
    assert all(w.translate(SWGC_TABLE) in full_set for w in full)
    assert all(rc(w) in full_set for w in full)

    # 4. Exhaustive pairwise Hamming distance certification across all C(112, 2) = 6,216 pairs.
    all_hist: dict[int, int] = {}
    min_all = N + 1
    for i in range(len(full)):
        wi = full[i]
        for j in range(i + 1, len(full)):
            d = hamming(wi, full[j])
            assert d >= D
            if d < min_all:
                min_all = d
            all_hist[d] = all_hist.get(d, 0) + 1
    assert min_all == D
    assert sum(all_hist.values()) == comb(112, 2) == 6216

    rr_hist: dict[int, int] = {}
    rrc_hist: dict[int, int] = {}
    for i in range(len(reps)):
        ri = reps[i]
        for j in range(i + 1, len(reps)):
            d_rr = hamming(ri, reps[j])
            d_rrc = hamming(ri, rc(reps[j]))
            assert d_rr >= D and d_rrc >= D
            rr_hist[d_rr] = rr_hist.get(d_rr, 0) + 1
            rrc_hist[d_rrc] = rrc_hist.get(d_rrc, 0) + 1
    assert sum(rr_hist.values()) == comb(56, 2) == 1540
    assert sum(rrc_hist.values()) == comb(56, 2) == 1540
    for d_val in range(N + 1):
        assert 2 * rr_hist.get(d_val, 0) + 2 * rrc_hist.get(d_val, 0) + self_hist.get(d_val, 0) == all_hist.get(d_val, 0)

    # 5. Exact uniform positionwise base balance and global base counts.
    global_counts = {"A": 0, "C": 0, "G": 0, "T": 0}
    per_pos_counts = []
    for pos in range(N):
        pc = {"A": 0, "C": 0, "G": 0, "T": 0}
        for w in full:
            ch = w[pos]
            pc[ch] += 1
            global_counts[ch] += 1
        assert pc == {"A": 28, "C": 28, "G": 28, "T": 28}
        per_pos_counts.append(pc["C"] + pc["G"])
    assert global_counts == {"A": 392, "C": 392, "G": 392, "T": 392}
    assert per_pos_counts == [56] * N

    # 6. Exact mirror-pair invariants on U112 + live sanity check of every UB inequality type.
    g_mir = 0
    w_gc = 0
    w_at = 0
    for x in full:
        for p in range(W):
            a = x[p]
            b = x[N - 1 - p]
            ag = a in GC_SET
            bg = b in GC_SET
            if ag and bg:
                g_mir += 1
                if a != b:
                    w_gc += 1
            elif (not ag) and (not bg) and a != b:
                w_at += 1
    assert g_mir == 224 and w_gc == 112 and w_at == 112

    # Verify all 16 PSD sums >= 0, all 4 CL collision bounds, and WC-mirror identity on U112.
    m_wit = len(full)
    st_counts: dict[tuple[int, int, int], int] = {}
    for x in full:
        for y in full:
            st_xy = pair_state(x, y)
            st_counts[st_xy] = st_counts.get(st_xy, 0) + 1
    assert st_counts[(0, 0, 0)] == m_wit
    for (a, b, ell), _w in PSD_WEIGHTS:
        s_psd = sum(cnt * psd_val(a, b, ell, *st_xy) for st_xy, cnt in st_counts.items())
        assert s_psd >= 0
    for (a, b, c, d), _w in CL_WEIGHTS:
        s_cell = sum(cnt * cell_val(a, b, c, d, *st_xy) for st_xy, cnt in st_counts.items())
        assert s_cell >= coll_min_sq(a, b, c, d, m_wit)
    lhs_ksym_112 = sum(
        cnt * (comb(W - r - j, 2) + comb(W2 - r - t, 2))
        for (r, j, t), cnt in st_counts.items()
        if (r, j, t) != (0, 0, 0)
    )
    assert lhs_ksym_112 + 13 * (w_gc + w_at) >= 2604 * m_wit - 711872

    # 7. Canonical SHA-256 digests.
    sha_reps = hashlib.sha256(("\n".join(reps) + "\n").encode("ascii")).hexdigest()
    sha_full = hashlib.sha256(("\n".join(full) + "\n").encode("ascii")).hexdigest()
    assert sha_reps == EXPECTED_SHA_REPS
    assert sha_full == EXPECTED_SHA_FULL

    cert = {
        "n": N,
        "d": D,
        "w": W,
        "rc_pairs": len(reps),
        "closure_words": len(full),
        "group": "Z_7 x Z_2^2 (2 seeds x 28 RC pairs = 56 RC pairs; Z_7 x Z_2^3 order 56 on closure)",
        "seeds": list(SEEDS_Z7_Z2SQ),
        "min_distance_all": min_all,
        "min_distance_self_rc": 10,
        "self_rc_distance_histogram": {str(k): self_hist[k] for k in sorted(self_hist)},
        "self_rc_scheme_state_histogram": self_state_hist,
        "rep_rep_distance_histogram": {str(k): rr_hist[k] for k in sorted(rr_hist)},
        "rep_rc_other_distance_histogram": {str(k): rrc_hist[k] for k in sorted(rrc_hist)},
        "all_pairs_distance_histogram": {str(k): all_hist[k] for k in sorted(all_hist)},
        "global_base_counts": global_counts,
        "per_position_uniform_base_count": 28,
        "mirror_pair_counts_on_closure": {"G_mir": g_mir, "W_GC": w_gc, "W_AT": w_at},
        "sha256_reps": sha_reps,
        "sha256_full": sha_full,
        "words": reps,
    }
    return cert, full


def verify_upper_bound() -> dict:
    # 1. Enumerate all S(14, 7) association-scheme states and odd-r self-RC states.
    all_states = [
        (r, j, t)
        for r in range(W + 1)
        for j in range(W - r + 1)
        for t in range(W2 - r + 1)
    ]
    assert len(all_states) == 204
    admissible = [s for s in all_states if 2 * s[0] + s[1] + s[2] >= D]
    assert len(admissible) == 111

    # Odd-W Self-Pair Parity Theorem (N = 14, W = 7):
    # Every x in S(14, 7) has 2*n_GG(x) + r(x, rc(x)) = 7 => r(x, rc(x)) in {1, 3, 5, 7} odd,
    # j(x, rc(x)) = 2*(n_GG - w_GC) even, t(x, rc(x)) = 2*(n_AA - w_AT) even,
    # and w_GC(x) + w_AT(x) = (14 - 2*r - j - t) // 2 with d_H(x, rc(x)) = 2*r + j + t >= 10.
    self_states = [s for s in admissible if s[0] % 2 == 1 and s[1] % 2 == 0 and s[2] % 2 == 0]
    assert len(self_states) == 17
    for r, j, t in self_states:
        assert (2 * r + j + t) % 2 == 0 and (2 * r + j + t) >= 10
        assert (N - 2 * r - j - t) % 2 == 0
        wtot = (N - 2 * r - j - t) // 2
        assert 0 <= wtot <= 2

    # 2. Verify exact discrete convexity cuts behind the symmetric WC-Mirror Collision Inequality.
    m = TARGET_WORDS_REFUTED
    assert m == 2 * TARGET_M_REFUTED == 550
    q_nw = WC_Q_NONWC
    q_ev = WC_Q_EVEN
    sl_nw = 2 * q_nw              # 62
    con_nw = q_nw * (q_nw + 1)    # 992
    sl_ev = 4 * q_ev + 1          # 49
    con_ev = 4 * q_ev * (q_ev + 1)  # 624
    for c in range(m + 1):
        assert c * (c - 1) - (sl_nw * c - con_nw) == (c - q_nw) * (c - q_nw - 1) >= 0
    for k in range(TARGET_M_REFUTED + 1):
        c = 2 * k
        assert c * (c - 1) - (sl_ev * c - con_ev) == 4 * (k - q_ev) * (k - q_ev - 1) >= 0

    b_wc = 28      # 7 mirror pairs x 4 WC patterns {(C,G),(G,C),(A,T),(T,A)}, each fixed by free rc => even count
    b_nonwc = 700  # 2 * C(14, 2) * 4 - 28 = 728 - 28
    assert b_wc + b_nonwc == 2 * comb(N, 2) * 4 == 728
    hits_per_word = 2 * comb(W, 2)
    assert hits_per_word == 42
    wc_slope_diff = sl_nw - sl_ev
    assert wc_slope_diff == 13
    wc_const_pos = b_nonwc * con_nw + b_wc * con_ev
    assert wc_const_pos == 711872
    wc_rhs = wc_const_pos - sl_nw * hits_per_word * m
    assert wc_rhs == -720328

    # 3. Verify positivity, symmetry, primitive gcd, and common integer denominator L.
    all_weights = [w for _, w in PSD_WEIGHTS] + [w for _, w in CL_WEIGHTS] + [WC_MIRROR_WEIGHT]
    assert all(w > 0 for w in all_weights)
    assert gcd(*all_weights) == 1
    psd_dict = dict(PSD_WEIGHTS)
    for (a, b, ell), w in PSD_WEIGHTS:
        assert a + b + ell >= 1 and a + b + ell <= 3
        assert psd_dict[(b, a, ell)] == w
    cl_dict = dict(CL_WEIGHTS)
    for (a, b, c, d), w in CL_WEIGHTS:
        assert a + b + c + d == 3 and c == 0 and d == 0
        assert cl_dict[(b, a, d, c)] == w

    denoms = [psd_val(*mt, 0, 0, 0) for mt, _ in PSD_WEIGHTS]
    denoms.extend(m * cell_val(*ct, 0, 0, 0) for ct, _ in CL_WEIGHTS)
    L = lcm(*denoms)
    assert L == 2425500
    for dv in denoms:
        assert dv > 0 and L % dv == 0

    # 4. Exact pure-integer Farkas accumulation at scale L.
    rhs_L = WC_MIRROR_WEIGHT * wc_rhs * L
    coeff_B_L = [0] * len(admissible)
    coeff_p_L = [0] * len(self_states)

    for mt, w in PSD_WEIGHTS:
        p0 = psd_val(*mt, 0, 0, 0)
        scale = L // p0
        rhs_L += w * L
        for idx, s in enumerate(admissible):
            coeff_B_L[idx] -= w * psd_val(*mt, *s) * scale
        for idx, s in enumerate(self_states):
            coeff_p_L[idx] -= w * psd_val(*mt, *s) * scale

    for ct, w in CL_WEIGHTS:
        c0 = cell_val(*ct, 0, 0, 0)
        cmin = coll_min_sq(*ct, m)
        scale_c = L // c0
        scale_mc = L // (m * c0)
        rhs_L += w * (L - cmin * scale_mc)
        for idx, s in enumerate(admissible):
            coeff_B_L[idx] -= w * cell_val(*ct, *s) * scale_c
        for idx, s in enumerate(self_states):
            coeff_p_L[idx] -= w * cell_val(*ct, *s) * scale_c

    for idx, (r, j, t) in enumerate(admissible):
        ksym = comb(W - r - j, 2) + comb(W2 - r - t, 2)
        coeff_B_L[idx] -= WC_MIRROR_WEIGHT * m * ksym * L
    for idx, (r, j, t) in enumerate(self_states):
        ksym = comb(W - r - j, 2) + comb(W2 - r - t, 2)
        wtot = (N - 2 * r - j - t) // 2
        coeff_p_L[idx] -= WC_MIRROR_WEIGHT * m * (ksym + wc_slope_diff * wtot) * L

    # 5. Exact strict integer contradiction:
    # Since B_s >= 0 with sum B_s = m - 2 = 548, and p_s >= 0 with sum p_s = 1:
    # LHS >= 548 * min(coeff_B_L) + min(coeff_p_L) > RHS_L.
    min_B_L = min(coeff_B_L)
    min_p_L = min(coeff_p_L)
    min_B_state = admissible[coeff_B_L.index(min_B_L)]
    min_p_state = self_states[coeff_p_L.index(min_p_L)]
    lhs_lb_L = (m - 2) * min_B_L + min_p_L
    margin_L = lhs_lb_L - rhs_L

    assert min_B_L == -14591346000
    assert min_p_L == -31933251900
    assert lhs_lb_L == -8027990859900
    assert rhs_L == -8030744530200
    assert margin_L == 2753670300
    assert lhs_lb_L > rhs_L

    return {
        "method": "S(14,7) degree-<=3 PSD + degree-3 occupancy + odd-r self-pair parity + symmetric WC-mirror collision cut",
        "refuted_rc_pairs": TARGET_M_REFUTED,
        "refuted_closure_words": m,
        "certified_rc_upper": TARGET_M_REFUTED - 1,
        "hereditary_monotonicity": "Deleting M - 275 RC pairs from any M >= 275 code yields a 275-pair RC code, refuted above.",
        "total_scheme_states": len(all_states),
        "admissible_states": len(admissible),
        "odd_r_self_states": len(self_states),
        "active_psd_modes": len(PSD_WEIGHTS),
        "active_cl_cells": len(CL_WEIGHTS),
        "wc_mirror_weight": WC_MIRROR_WEIGHT,
        "wc_mirror_parameters": {
            "q_nonwc": q_nw,
            "q_even_wc": q_ev,
            "even_wc_buckets": b_wc,
            "nonwc_buckets": b_nonwc,
            "slope_diff": wc_slope_diff,
            "wc_rhs_m550": wc_rhs,
        },
        "common_denominator_L": L,
        "min_B_L": min_B_L,
        "min_B_state": list(min_B_state),
        "min_p_L": min_p_L,
        "min_p_state": list(min_p_state),
        "lhs_lower_bound_L": lhs_lb_L,
        "rhs_upper_bound_L": rhs_L,
        "strict_margin_L": margin_L,
        "psd_weights": [[list(mt), w] for mt, w in PSD_WEIGHTS],
        "cl_weights": [[list(ct), w] for ct, w in CL_WEIGHTS],
    }


def main() -> None:
    lb_cert, _full = verify_lower_bound()
    ub_cert = verify_upper_bound()
    report = {
        "problem": "dna-codes-constant-gc-content",
        "cell": "A_4^{GC,RC}(14, 9, 7)",
        "interval": ["56", "274"],
        "lower_bound_certificate": lb_cert,
        "upper_bound_certificate": ub_cert,
    }
    print(json.dumps(report, separators=(",", ":")))
    print(json.dumps({"interval": ["56", "274"]}))


if __name__ == "__main__":
    main()
