r"""Exact pure-integer verifier for 36 <= A_4^{GC,RC}(18, 13, 9) <= 74.

Certifies:
1. Lower bound A_4^{GC,RC}(18, 13, 9) >= 36 (72 distinct DNA words in C union rc(C)):
   a 100% pure-algebraic 2-seed transposed-AG(2, 3) reverse-complement constant-GC DNA
   code under G_18 = (Z_3 x Z_3) x Z_2(sw_3) beating Gaborit-King (2005/2010),
   Aboluion-Smith-Perkins (2012), and Limbachiya-Rao-Gupta (2016) by +71.4286%
   (21 -> 36, +15 RC pairs / +30 words) while matching sibling ordinary constant-GC PR
   #751 (mrcoven94-68, A_4^{GC}(18, 13, 9) in [72, 150]) in closure size (72) and
   distance enumerator {13: 1512, 14: 648, 15: 288, 18: 108}. Every pair satisfies
   constant self-RC Hamming distance d_H(x, rc(x)) = 14 (states {(5,4,0): 24,
   (5,0,4): 24, (5,2,2): 24} on U = C union rc(C)), exact uniform 18/18/18/18
   per-position base balance at all 18 coordinates, rev-invariance, exact dihedral
   normalization rc * T_(p,q) = T_(q,p) * rc, and exact minimum Hamming distance 13.
2. Upper bound A_4^{GC,RC}(18, 13, 9) <= 74 (strict pure-RC separation below the raw
   S(18, 9) Delsarte LP ceiling floor(196.444/2) = 98, below the clique-3 ordinary GC
   ceiling floor(188/2) = 94, and below sibling PR #751's halved ordinary constant-GC
   ceiling floor(150/2) = 75): an elementary 8-feature cleared-denominator pure-integer
   Gram sum-of-squares Master Identity verified directly across all 385 orbit
   representatives of S(18, 9)^2 (plus exact equality LHS = RHS = 1,090,437,120 on the
   concrete 72-word witness), combined with:
   - a self-contained pure-integer proof of the unconditional local distant-neighbor
     bound 5*a_x + 2*b_x <= 62 (weighted center+noncenter bin collision plus the
     exact quadratic non-center-bin polynomial (2u + v - 8)(u + v - 5) >= 0 for (11,4)),
   - the 36 even Watson-Crick mirror-pair buckets and even self-RC distance bonus at
     d_self = 14 (which alone refutes M = 76 by +19,148,800 > 0), and
   - the Odd-Half-Sum Mirror-Pair Parity Theorem at M = 75 (m = 150): since
     sum_{p=0}^8 g_p = (150 * 9) // 2 = 675 is odd, at least one mirror pair {p*, 17-p*}
     has odd GC count and odd AT count, forcing F_1 >= 2 and F_2 >= 2 and therefore
     3,264 * (F_1 + F_2) >= 13,056, refuting ALL 2,926 self-RC profiles (n0, n1, n2)
     at M = 75 with exact tightest strict integer margin +6,528 > 0 (4,414,638,336 >
     4,414,631,808 at (0, 6, 69), S_wc = 288), followed by hereditary monotonicity.

Uses only Python 3.12 stdlib exact integer arithmetic (zero floats, zero divisions `/`).
"""

if not __debug__:
    raise SystemExit(1)

import hashlib
import json
from math import comb, gcd

N = 18
D = 13
W = 9

SEEDS_AG23_SW3 = (
    "AAGATTTGGGTGAAGGCC",
    "AAGGACGCCTAAGATCAC",
)

CANONICAL_REPS_36 = (
    "AAGATTTGGGTGAAGGCC", "AAGGACGCCTAAGATCAC", "AAGTGGCGCAGATGGATT", "AATCACTAGCGCAGCAAG",
    "ACCAGTATAGAACCGCAG", "ACCGCGTTCTTCCACATA", "ACCTTCTAAACCTCTGGC", "ACGCCGAGACCAATATGA",
    "AGAACGCCGCACTAAGAT", "AGAGGTGCCATTAGATGG", "AGATTAGGTGCCGTGAAG", "AGTATAACCAGAGCCGCA",
    "ATAACCAGTAAGCGCAGC", "ATACACCTTCTTGCGCCA", "ATTGGTCATTCGTTCGCG", "ATTTGGAAGGGTGAACGC",
    "CACCTTATATCTGGCACC", "CACGGCCTTCACATATTC", "CACTAGAATCCGCAGGAA", "CATATTGGTCGTTCTCGG",
    "CCACGGTCTATATTCCAC", "CCAGTATAACAGGAACCG", "CCGGAAGTGGGTTTAGAA", "CGACGCGAATGACCAATA",
    "CGCAAGTGGGAAGGTTTA", "CGGTCTCCAAATCTTCCA", "CTTATACACTTCCGGCAC", "GAACGACGCGATCACTAA",
    "GAAGTGCCGTGGATTAGA", "GACGCCAAGATATGACCA", "GCCAAGGACAATATGACC", "GCGCTTGCTTACTGGTTA",
    "GGCTCTTGCTGGTTATAC", "GGTAGATTACCGTGGAGA", "TAGAATCACGCCGCAAGA", "TTAGGTAGACGCGGTGAA",
)

EXPECTED_SHA_REPS = "a36a2471b785d339b9393cadcf4252d911ae85f93252a7775087926ca6e094be"
EXPECTED_SHA_FULL = "50d690c7b006a1107a32521d6c115ffebefa189ba6400722f9ab70830d9bbc95"

# Primitive cleared-denominator 8-feature Gram SOS Master Identity constants (gcd == 1)
GRAM_WEIGHTS = (3264, 3264, 11, 88, 88, 18496, 6936, 6936)
BUCKET_WEIGHT = 46240
CONST_TERM = 114784
DIST_WEIGHT = 36992
DIAG_P = 4479840

COMP_TABLE = str.maketrans("ACGT", "TGCA")
SW3_TABLE = str.maketrans("ACGT", "TGCA")
GC_SET = frozenset("CG")
DNA_ALPHABET = frozenset("ACGT")

PHI = {"C": 1, "G": -1, "A": 0, "T": 0}
PSI = {"A": 1, "T": -1, "C": 0, "G": 0}
GAM = {"C": 1, "G": 1, "A": 0, "T": 0}


def rc(word: str) -> str:
    return word.translate(COMP_TABLE)[::-1]


def rev(word: str) -> str:
    return word[::-1]


def shift_ag23_transposed(word: str, p: int, q: int) -> str:
    """Transposed AG(2, 3) translation T_(p, q) on left 3x3 grid and transposed right 3x3 mirror grid.

    Left half positions 3*r + c (0..8) shift by (p, q) mod 3;
    right half mirror positions 17 - (3*r + c) (17..9) shift by (q, p) mod 3.
    Satisfies exact dihedral normalization rc(T_(p, q)(w)) == T_(q, p)(rc(w)).
    """
    out = [""] * N
    for r in range(3):
        rp = (r + p) % 3
        rq = (r + q) % 3
        for c in range(3):
            cq = (c + q) % 3
            cp = (c + p) % 3
            src_l = 3 * r + c
            dst_l = 3 * rp + cq
            dst_r = 17 - (3 * rq + cp)
            out[dst_l] = word[src_l]
            out[dst_r] = word[17 - src_l]
    return "".join(out)


def orbit_ag23_sw3_reps(seed: str) -> list[str]:
    orb: set[str] = set()
    for p in range(3):
        for q in range(3):
            w = shift_ag23_transposed(seed, p, q)
            for v in (w, w.translate(SW3_TABLE)):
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
    """Association-scheme state (r, j, t) on S(18, 9)."""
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


def make_orbit_rep_pair(r: int, j: int, t: int) -> tuple[list[str], list[str]]:
    u = W - r
    x = ["C"] * W + ["A"] * W
    y = (
        ["C"] * (u - j)
        + ["G"] * j
        + ["A"] * r
        + ["A"] * (u - t)
        + ["T"] * t
        + ["C"] * r
    )
    assert len(x) == N and len(y) == N
    assert sum(1 for c in x if c in GC_SET) == W
    assert sum(1 for c in y if c in GC_SET) == W
    return x, y


def feature_vectors(word: str | list[str]) -> tuple[list[int], ...]:
    """Eight elementary integer feature vectors Phi_1..Phi_8 for a word in S(18, 9)."""
    ph = [PHI[c] for c in word]
    ps = [PSI[c] for c in word]
    gm = [GAM[c] for c in word]
    zz = [2 * g - 1 for g in gm]
    f1 = ph
    f2 = ps
    f3 = [17 * zz[i] * zz[k] + 1 for i in range(N) for k in range(i + 1, N)]
    f4 = [ph[i] * (17 * gm[k] - 8) for i in range(N) for k in range(N) if i != k]
    f5 = [ps[i] * (17 * (1 - gm[k]) - 8) for i in range(N) for k in range(N) if i != k]
    f6 = [ph[i] * ps[k] for i in range(N) for k in range(N) if i != k]
    f7 = [ph[i] * ph[k] for i in range(N) for k in range(i + 1, N)]
    f8 = [ps[i] * ps[k] for i in range(N) for k in range(i + 1, N)]
    return (f1, f2, f3, f4, f5, f6, f7, f8)


def dot_int(a: list[int], b: list[int]) -> int:
    total = 0
    for x, y in zip(a, b):
        total += x * y
    return total


def min_sq_int(total: int, buckets: int) -> int:
    """Exact minimum of sum_{b=1}^{buckets} c_b^2 for integers c_b with sum c_b = total."""
    assert buckets > 0
    q, rem = divmod(total, buckets)
    return rem * (q + 1) * (q + 1) + (buckets - rem) * q * q


def min_sq_even(total: int, buckets: int) -> int:
    """Exact minimum of sum_{b=1}^{buckets} (2*k_b)^2 for integers k_b with sum (2*k_b) = total."""
    assert total % 2 == 0 and buckets > 0
    return 4 * min_sq_int(total // 2, buckets)


def verify_lower_bound() -> tuple[dict, list[str]]:
    # 1. Reconstruct 36 canonical representatives from the 2 transposed-AG(2,3) x Z_2(sw_3) seeds
    orbits = [orbit_ag23_sw3_reps(s) for s in SEEDS_AG23_SW3]
    assert [len(o) for o in orbits] == [18, 18]
    assert set(orbits[0]).isdisjoint(orbits[1])
    reconstructed = sorted(orbits[0] + orbits[1])
    reps = list(CANONICAL_REPS_36)
    assert reconstructed == reps
    assert len(reps) == 36
    assert reps == sorted(set(reps))

    # 2. Verify alphabet, length, GC weight, canonical orientation, and closure size 72
    full_set: set[str] = set()
    self_hist: dict[int, int] = {}
    self_state_hist: dict[tuple[int, int, int], int] = {}
    for w in reps:
        assert len(w) == N
        assert set(w) <= DNA_ALPHABET
        assert sum(1 for c in w if c in GC_SET) == W
        rw = rc(w)
        assert w < rw
        assert w not in full_set and rw not in full_set
        full_set.add(w)
        full_set.add(rw)
        d_self = hamming(w, rw)
        assert d_self >= D
        self_hist[d_self] = self_hist.get(d_self, 0) + 1
        st_w = pair_state(w, rw)
        st_r = pair_state(rw, w)
        assert st_w == st_r
        assert 2 * st_w[0] + st_w[1] + st_w[2] == d_self
        self_state_hist[st_w] = self_state_hist.get(st_w, 0) + 2

    full_words = sorted(full_set)
    assert len(full_words) == 72

    # 3. Verify exact dihedral normalization rc * T_(p,q) == T_(q,p) * rc, sw_3, and rev invariance
    for w in full_words:
        assert rc(w) in full_set
        assert w.translate(SW3_TABLE) in full_set
        assert rev(w) in full_set
        for p in range(3):
            for q in range(3):
                tw = shift_ag23_transposed(w, p, q)
                assert tw in full_set
                assert rc(tw) == shift_ag23_transposed(rc(w), q, p)

    # 4. Exhaustive pairwise Hamming distance verification across all C(72, 2) = 2,556 pairs
    all_hist: dict[int, int] = {}
    min_d = N + 1
    for i in range(72):
        wi = full_words[i]
        for j in range(i + 1, 72):
            d = hamming(wi, full_words[j])
            assert d >= D
            if d < min_d:
                min_d = d
            all_hist[d] = all_hist.get(d, 0) + 1
    assert min_d == D
    assert sum(all_hist.values()) == comb(72, 2)

    rr_hist: dict[int, int] = {}
    rrc_hist: dict[int, int] = {}
    for i in range(36):
        wi = reps[i]
        for j in range(i + 1, 36):
            d_rr = hamming(wi, reps[j])
            d_rrc = hamming(wi, rc(reps[j]))
            assert d_rr >= D and d_rrc >= D
            rr_hist[d_rr] = rr_hist.get(d_rr, 0) + 1
            rrc_hist[d_rrc] = rrc_hist.get(d_rrc, 0) + 1
    assert sum(rr_hist.values()) == comb(36, 2)
    assert sum(rrc_hist.values()) == comb(36, 2)
    for d in range(N + 1):
        assert 2 * rr_hist.get(d, 0) + 2 * rrc_hist.get(d, 0) + self_hist.get(d, 0) == all_hist.get(d, 0)

    # 5. Exact base balance, GC masks, and WC mirror statistics on U_72
    global_bases = {b: 0 for b in "ACGT"}
    per_pos_bases = [{b: 0 for b in "ACGT"} for _ in range(N)]
    gc_masks: dict[str, int] = {}
    g_mir = 0
    w_gc = 0
    w_at = 0
    for w in full_words:
        mask = "".join("1" if c in GC_SET else "0" for c in w)
        gc_masks[mask] = gc_masks.get(mask, 0) + 1
        for i, c in enumerate(w):
            global_bases[c] += 1
            per_pos_bases[i][c] += 1
        for p in range(N // 2):
            a = w[p]
            b = w[N - 1 - p]
            if (a in GC_SET) and (b in GC_SET):
                g_mir += 1
                if a != b:
                    w_gc += 1
            elif (a not in GC_SET) and (b not in GC_SET) and a != b:
                w_at += 1

    assert global_bases == {"A": 324, "C": 324, "G": 324, "T": 324}
    assert all(cnt == {"A": 18, "C": 18, "G": 18, "T": 18} for cnt in per_pos_bases)
    assert len(gc_masks) == 36 and set(gc_masks.values()) == {2}
    assert self_hist == {14: 36}
    assert self_state_hist == {(5, 4, 0): 24, (5, 0, 4): 24, (5, 2, 2): 24}
    assert all_hist == {13: 1512, 14: 648, 15: 288, 18: 108}
    assert rr_hist == {13: 386, 14: 162, 15: 64, 18: 18}
    assert rrc_hist == {13: 370, 14: 144, 15: 80, 18: 36}
    assert (g_mir, w_gc, w_at) == (144, 72, 72)

    sha_reps = hashlib.sha256(("\n".join(reps) + "\n").encode("ascii")).hexdigest()
    sha_full = hashlib.sha256(("\n".join(full_words) + "\n").encode("ascii")).hexdigest()
    assert sha_reps == EXPECTED_SHA_REPS
    assert sha_full == EXPECTED_SHA_FULL

    cert = {
        "n": N,
        "d": D,
        "w": W,
        "rc_pairs": 36,
        "closure_words": 72,
        "construction": "2-seed transposed-AG(2,3) (Z_3 x Z_3) x Z_2(sw_3) algebraic RC code",
        "seeds": list(SEEDS_AG23_SW3),
        "orbit_sizes_rc_pairs": [18, 18],
        "dihedral_normalization_verified": "rc(T_(p,q)(w)) == T_(q,p)(rc(w)) for all 72 words and 9 shifts",
        "rev_invariant": True,
        "sw3_invariant": True,
        "min_hamming_distance": min_d,
        "self_rc_distance_histogram": {str(k): self_hist[k] for k in sorted(self_hist)},
        "self_rc_scheme_state_histogram_U72": {
            f"({k[0]},{k[1]},{k[2]})": self_state_hist[k] for k in sorted(self_state_hist)
        },
        "pairwise_distance_histogram_all_U72": {str(k): all_hist[k] for k in sorted(all_hist)},
        "pairwise_distance_histogram_rep_rep": {str(k): rr_hist[k] for k in sorted(rr_hist)},
        "pairwise_distance_histogram_rep_rc_other": {str(k): rrc_hist[k] for k in sorted(rrc_hist)},
        "global_base_counts_U72": global_bases,
        "per_position_uniform_balance": 18,
        "distinct_gc_masks_U72": len(gc_masks),
        "mirror_totals_U72": {"G_mir": g_mir, "W_GC": w_gc, "W_AT": w_at},
        "sha256_canonical_reps_36": sha_reps,
        "sha256_full_closure_72": sha_full,
        "words": reps,
    }
    return cert, full_words


def verify_pointwise_and_master_identity(full_words: list[str]) -> dict:
    # 1. Verify primitive GCD == 1
    g_all = gcd(*GRAM_WEIGHTS, BUCKET_WEIGHT, CONST_TERM, DIST_WEIGHT)
    assert g_all == 1

    # 2. Verify Pointwise Identity across all 385 orbit representatives (r, j, t) of S(18, 9)^2
    states_checked = 0
    diag_seen = None
    for r in range(W + 1):
        u = W - r
        for j in range(u + 1):
            for t in range(u + 1):
                x, y = make_orbit_rep_pair(r, j, t)
                fx = feature_vectors(x)
                fy = feature_vectors(y)
                p_xy = 0
                for wt, vx, vy in zip(GRAM_WEIGHTS, fx, fy):
                    p_xy += wt * dot_int(vx, vy)
                if (r, j, t) == (0, 0, 0):
                    diag_seen = p_xy
                bkt = comb(u - j, 2) + comb(u - t, 2)
                h = 2 * r + j + t
                lhs = p_xy + BUCKET_WEIGHT * bkt
                rhs = CONST_TERM + DIST_WEIGHT * (h - 13) * (h - 16)
                assert lhs == rhs
                states_checked += 1
    assert states_checked == 385
    assert diag_seen == DIAG_P
    assert DIAG_P + BUCKET_WEIGHT * 72 == CONST_TERM + DIST_WEIGHT * 208

    # 3. Concrete evaluation on the 72-word witness U_72
    m = len(full_words)
    assert m == 72
    feat_dims = [len(v) for v in feature_vectors(full_words[0])]
    assert feat_dims == [18, 18, 153, 306, 306, 306, 153, 153]
    sums = [[0] * d for d in feat_dims]
    for w in full_words:
        fv = feature_vectors(w)
        for s_idx in range(8):
            acc = sums[s_idx]
            vec = fv[s_idx]
            for k in range(feat_dims[s_idx]):
                acc[k] += vec[k]
    norm_sqs = [sum(v * v for v in acc) for acc in sums]
    sos_u72 = sum(wt * ns for wt, ns in zip(GRAM_WEIGHTS, norm_sqs))

    bkt_counts: dict[tuple[int, int, str, str], int] = {}
    for i in range(N):
        for k in range(i + 1, N):
            for a in "CG":
                for b in "CG":
                    bkt_counts[(i, k, a, b)] = 0
            for a in "AT":
                for b in "AT":
                    bkt_counts[(i, k, a, b)] = 0
    assert len(bkt_counts) == 1224
    for w in full_words:
        for i in range(N):
            gi = w[i] in GC_SET
            for k in range(i + 1, N):
                if (w[k] in GC_SET) == gi:
                    bkt_counts[(i, k, w[i], w[k])] += 1
    assert sum(bkt_counts.values()) == 72 * m
    sum_cb2 = sum(c * c for c in bkt_counts.values())

    # Verify WC mirror buckets (36 buckets) all have even occupancy and sum S_wc = 4 * 36 = 144
    wc_pairs = (("C", "G"), ("G", "C"), ("A", "T"), ("T", "A"))
    wc_sum = 0
    wc_cnt = 0
    for p in range(N // 2):
        for a, b in wc_pairs:
            c = bkt_counts[(p, N - 1 - p, a, b)]
            assert c % 2 == 0
            wc_sum += c
            wc_cnt += 1
    assert wc_cnt == 36 and wc_sum == 144

    # Direct RHS over all 72^2 = 5,184 ordered pairs of U_72
    pair_poly_sum = 0
    for x in full_words:
        for y in full_words:
            h = hamming(x, y)
            pair_poly_sum += (h - 13) * (h - 16)
    lhs_u72 = sos_u72 + BUCKET_WEIGHT * sum_cb2
    rhs_u72 = CONST_TERM * m * m + DIST_WEIGHT * pair_poly_sum
    assert lhs_u72 == rhs_u72 == 1090437120
    assert norm_sqs == [0, 0, 2036736, 0, 0, 0, 1152, 1152]

    return {
        "primitive_gcd": g_all,
        "orbit_states_verified": states_checked,
        "feature_dimensions": feat_dims,
        "gram_weights": list(GRAM_WEIGHTS),
        "bucket_weight": BUCKET_WEIGHT,
        "const_term": CONST_TERM,
        "dist_weight": DIST_WEIGHT,
        "diag_P": DIAG_P,
        "witness_U72_feature_norm_sqs": norm_sqs,
        "witness_U72_sos": sos_u72,
        "witness_U72_sum_cb2": sum_cb2,
        "witness_U72_wc_mirror_sum": wc_sum,
        "witness_U72_lhs_eq_rhs": lhs_u72,
    }


def verify_local_bound_5a_2b_le_62() -> dict:
    """Self-contained pure-integer proof that 5*a_x + 2*b_x <= 62 for any code in {A,C,G,T}^18 with d >= 13."""
    # 1. Unconditional tail a >= 13 via (s, t) = (1, 0):
    #    For a >= 14: 6*a^2 > 5*a^2 + 13*a <=> a > 13.
    #    For a == 13: min_sq_int(18*13, 54) = 1026 > 5*13^2 + 13*13 = 1014 (margin +12).
    a13_lhs = min_sq_int(18 * 13, 54)
    a13_rhs = 5 * 13 * 13 + 13 * 13
    assert a13_lhs == 1026 and a13_rhs == 1014 and a13_lhs > a13_rhs

    # 2. Unconditional tail b >= 31 via (s, t) = (0, 1):
    #    (17*b)^2 / 54 + b^2 / 18 = (146/27)*b^2 > 5*b^2 + 13*b <=> 11*b > 351, true for all b >= 32 (11*32 = 352).
    #    For b == 31: min_sq_int(17*31, 54) + min_sq_int(31, 18) = 5210 > 5*31^2 + 13*31 = 5208 (margin +2).
    assert 11 * 32 > 351
    b31_lhs = min_sq_int(17 * 31, 54) + min_sq_int(31, 18)
    b31_rhs = 5 * 31 * 31 + 13 * 31
    assert b31_lhs == 5210 and b31_rhs == 5208 and b31_lhs > b31_rhs

    # 3. Weighted center + non-center bin collision over all (a, b) in [0..12] x [0..30] with 5a + 2b >= 63
    weights = ((1, 1), (2, 1), (3, 2))
    tested_pairs = 0
    refuted_by_weighted = 0
    remaining: list[tuple[int, int]] = []
    for a in range(13):
        for b in range(31):
            if 5 * a + 2 * b < 63:
                continue
            tested_pairs += 1
            ok = False
            for s, t in weights:
                lhs = min_sq_int(18 * s * a + 17 * t * b, 54) + t * t * min_sq_int(b, 18)
                rhs = s * s * (5 * a * a + 13 * a) + 10 * s * t * a * b + t * t * (5 * b * b + 13 * b)
                if lhs > rhs:
                    ok = True
                    break
            if ok:
                refuted_by_weighted += 1
            else:
                remaining.append((a, b))
    assert remaining == [(11, 4)]

    # 4. Exact quadratic non-center-bin certificate for the lone remaining pair (a, b) = (11, 4):
    #    For all integers (u, v) in {0..11} x {0..4}, (2u + v - 8)(u + v - 5) >= 0,
    #    yet sum_{k=1}^{54} (2u_k + v_k - 8)(u_k + v_k - 5) <= -4 < 0.
    nonneg_checked = 0
    for u in range(12):
        for v in range(5):
            assert (2 * u + v - 8) * (u + v - 5) >= 0
            nonneg_checked += 1
    assert nonneg_checked == 60
    a, b = 11, 4
    u2_max = 5 * a * a + 13 * a
    v2_max = 5 * b * b + 13 * b - min_sq_int(b, 18)
    uv_max = 5 * a * b
    cert_11_4 = 2 * u2_max + 3 * uv_max + v2_max - 18 * (18 * a) - 13 * (17 * b) + 40 * 54
    assert cert_11_4 == -4

    return {
        "bound": "5*a_x + 2*b_x <= 62",
        "tail_a_ge_13_margin_at_13": a13_lhs - a13_rhs,
        "tail_b_ge_31_margin_at_31": b31_lhs - b31_rhs,
        "box_pairs_5a_2b_ge_63_tested": tested_pairs,
        "refuted_by_weighted_bin_collision": refuted_by_weighted,
        "lone_exception_pair": [11, 4],
        "exception_11_4_polynomial": "(2*u + v - 8)*(u + v - 5) >= 0 on {0..11} x {0..4}",
        "exception_11_4_domain_points_checked": nonneg_checked,
        "exception_11_4_sum_upper_bound": cert_11_4,
    }


def verify_upper_bound_74() -> dict:
    """Certify A_4^{GC,RC}(18, 13, 9) <= 74 via Odd-Half-Sum Mirror-Pair Parity + 36 Even WC Buckets."""
    # 1. Odd-Half-Sum Mirror-Pair Parity Theorem at M = 75 (m = 150):
    #    In any RC-closed U subset S(18, 9) of size m = 150, g_{17-p} == g_p for all p in 0..8,
    #    so 2 * sum_{p=0}^8 g_p = sum_{i=0}^{17} g_i = 150 * 9 = 1,350 => sum_{p=0}^8 g_p = 675 (ODD!).
    #    Hence at least one mirror pair p* in 0..8 has g_{p*} = g_{17-p*} ODD and
    #    a_{p*} = a_{17-p*} = 150 - g_{p*} ODD, forcing:
    #      (c_{p*,C} - c_{p*,G})^2 >= 1, (c_{17-p*,C} - c_{17-p*,G})^2 >= 1  =>  F_1 >= 2,
    #      (c_{p*,A} - c_{p*,T})^2 >= 1, (c_{17-p*,A} - c_{17-p*,T})^2 >= 1  =>  F_2 >= 2,
    #    and therefore w_1 * F_1 + w_2 * F_2 >= 3,264 * (2 + 2) = 13,056!
    m75 = 150
    total_gc_hits = m75 * W
    assert total_gc_hits == 1350 and total_gc_hits % 2 == 0
    half_gc_sum = total_gc_hits // 2
    assert half_gc_sum == 675 and half_gc_sum % 2 == 1
    parity_sos_lb = GRAM_WEIGHTS[0] * 2 + GRAM_WEIGHTS[1] * 2
    assert parity_sos_lb == 13056

    # 2. Exhaustive refutation of all C(75 + 2, 2) = 2,926 self-RC profiles (n0, n1, n2) at M = 75
    profiles_75 = 0
    worst_75: tuple[int, tuple[int, int, int], int, int, int] | None = None
    for n2 in range(76):
        for n1 in range(76 - n2):
            n0 = 75 - n1 - n2
            s_wc = 2 * n1 + 4 * n2
            lhs_min = parity_sos_lb + BUCKET_WEIGHT * (
                min_sq_even(s_wc, 36) + min_sq_int(72 * m75 - s_wc, 1188)
            )
            rhs_max = CONST_TERM * m75 * m75 + DIST_WEIGHT * (m75 * (208 + 2 * 62) - 4 * n2)
            margin = lhs_min - rhs_max
            assert margin > 0
            if worst_75 is None or margin < worst_75[0]:
                worst_75 = (margin, (n0, n1, n2), s_wc, lhs_min, rhs_max)
            profiles_75 += 1

    assert profiles_75 == comb(75 + 2, 2) == 2926
    assert worst_75 is not None
    assert worst_75[0] == 6528
    assert worst_75[1] == (0, 6, 69)
    assert worst_75[2] == 288
    assert worst_75[3] == 4414638336
    assert worst_75[4] == 4414631808

    # 3. Also record un-assisted M = 76 (m = 152) refutation (SOS >= 0, zero parity needed)
    m76 = 152
    profiles_76 = 0
    worst_76: tuple[int, tuple[int, int, int], int] | None = None
    for n2 in range(77):
        for n1 in range(77 - n2):
            n0 = 76 - n1 - n2
            s_wc = 2 * n1 + 4 * n2
            lhs_min = BUCKET_WEIGHT * (
                min_sq_even(s_wc, 36) + min_sq_int(72 * m76 - s_wc, 1188)
            )
            rhs_max = CONST_TERM * m76 * m76 + DIST_WEIGHT * (m76 * (208 + 2 * 62) - 4 * n2)
            margin = lhs_min - rhs_max
            assert margin > 0
            if worst_76 is None or margin < worst_76[0]:
                worst_76 = (margin, (n0, n1, n2), s_wc)
            profiles_76 += 1
    assert profiles_76 == comb(76 + 2, 2) == 3003
    assert worst_76 is not None and worst_76[0] == 19148800

    return {
        "upper_bound_rc_pairs": 74,
        "refuted_M": 75,
        "refuted_m": m75,
        "odd_half_gc_sum": half_gc_sum,
        "parity_sos_lower_bound": parity_sos_lb,
        "wc_mirror_buckets": 36,
        "non_wc_buckets": 1188,
        "profiles_checked_M75": profiles_75,
        "tightest_profile_M75_n0_n1_n2": list(worst_75[1]),
        "tightest_S_wc_M75": worst_75[2],
        "tightest_lhs_min_M75": worst_75[3],
        "tightest_rhs_max_M75": worst_75[4],
        "tightest_strict_margin_M75": worst_75[0],
        "unassisted_M76_profiles_checked": profiles_76,
        "unassisted_M76_tightest_margin": worst_76[0],
        "unassisted_M76_tightest_profile": list(worst_76[1]),
        "hereditary_monotonicity": "Any M >= 75 RC code contains a 75-pair RC subcode, contradicting M = 75.",
    }


def main() -> None:
    lb_cert, full_words = verify_lower_bound()
    id_cert = verify_pointwise_and_master_identity(full_words)
    local_cert = verify_local_bound_5a_2b_le_62()
    ub_cert = verify_upper_bound_74()

    report = {
        "problem": "dna-codes-constant-gc-content",
        "cell": "A_4^{GC,RC}(18, 13, 9)",
        "interval": ["36", "74"],
        "lower_bound_certificate": lb_cert,
        "master_identity_certificate": id_cert,
        "local_bound_certificate": local_cert,
        "upper_bound_certificate": ub_cert,
    }
    print(json.dumps(report, separators=(",", ":")))
    print(json.dumps({"interval": ["36", "74"]}))


if __name__ == "__main__":
    main()
