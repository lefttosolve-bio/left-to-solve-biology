r"""Exact pure-integer verifier for 20 <= A_4^{GC,RC}(20, 15, 10) <= 37.

Certifies:
1. Lower bound A_4^{GC,RC}(20, 15, 10) >= 20 (40 distinct DNA words in C union rc(C)):
   a 100% pure-algebraic 2-seed Z_5 x Z_2(sw_3) reverse-complement constant-GC DNA code
   beating Gaborit-King (2005/2010), Aboluion-Smith-Perkins (2012), and
   Limbachiya-Rao-Gupta (2016) by +33.3333% (15 -> 20, +5 RC pairs / +10 words), with
   constant self-RC association-scheme state (r, j, t) = (6, 2, 2) (d_H(x, rc(x)) = 16
   on all 40 words), exact uniform 10/10/10/10 per-position base balance at all 20
   coordinates, only four pairwise distances {15, 16, 17, 20} across all C(40, 2) = 780
   unordered pairs, and exact minimum Hamming distance 15.
2. Upper bound A_4^{GC,RC}(20, 15, 10) <= 37 (strict pure-RC separation below both the
   raw S(20, 10) Delsarte LP ceiling floor(78.6207 / 2) = 39 and the ordinary constant-GC
   halved ceiling floor(76 / 2) = 38): an elementary 7-feature pure-integer Gram
   sum-of-squares Master Identity verified directly across all 506 orbit representatives
   of S(20, 10)^2 (plus exact equality LHS = RHS = 27,360,000 on the concrete 40-word
   witness), which simultaneously re-proves A_4^{GC}(20, 15, 10) <= 76 (RHS(77) = -394,440)
   and refutes M = 38 (m = 76) RC pairs via the RC Mirror-Pair Obstruction on the 40
   Watson-Crick mirror-pair buckets (unconditional integer lower bound LHS >= 508,288 > 0,
   and 2,310,400 > 0 via zero-sum rigidity), followed by hereditary monotonicity.

Uses only Python 3.12 stdlib exact integer arithmetic (zero floats, zero divisions `/`).
"""

if not __debug__:
    raise SystemExit(1)

import hashlib
import json
from math import comb, gcd

N = 20
D = 15
W = 10

SEEDS_Z5_SW3 = (
    "AACTGATCGCATCTCTGGCT",
    "ACACTTTACCTGGACCTACG",
)

CANONICAL_REPS_20 = (
    "AACTGATCGCATCTCTGGCT", "AAGCCTGAGACGATGAGTTC", "ACACTTTACCTGGACCTACG", "ACTACACCTTACTGGCGCTA",
    "ACTGATCGCACATCTTTGGC", "ACTTGCGTAGGAGTACGAAC", "AGCGTCAGTCTAAGGTGTAG", "ATCGCGGTCATTCCACATCA",
    "ATGTGGAATGCCTGAATGCG", "CAAGCATGAGGATGCGTTCA", "CACTATACCTCTGGAGCTAC", "CATCGAGGTCTCCATATCAC",
    "CCAAGGATGAATGCGTTCAG", "CGGTTTCTACACGCTAGTCA", "CTTGAGTAGCAGAGTCCGAA", "GACTTGCGTAAGTAGGAACC",
    "GATGTGGAATCTGACTGCGA", "GCATCCAGGTCCATTTCACA", "GCGTAAGTCCGTAAGGTGTA", "TCGGTCTCTACGCTAGTCAA",
)

EXPECTED_SHA_REPS = "7e59ec063494147c598eb4ddb6b83f1f35571bc3ec9c04a7cc6b45ffce8d4af0"
EXPECTED_SHA_FULL = "42c7c7c8d4d55a3df5305651435f8e9e39485e562fb3df32e072faf2c0c033f0"

GRAM_WEIGHTS = (912, 912, 361, 1, 2, 2, 722)
BUCKET_WEIGHT = 2888
DIST_WEIGHT = 1444
CONST_TERM = 9880
DIAG_P = 183160

COMP_TABLE = str.maketrans("ACGT", "TGCA")
SW3_TABLE = str.maketrans("ACGT", "TGCA")
GC_SET = frozenset("CG")
DNA_ALPHABET = frozenset("ACGT")

PHI = {"C": 1, "G": -1, "A": 0, "T": 0}
PSI = {"A": 1, "T": -1, "C": 0, "G": 0}
GAM = {"C": 1, "G": 1, "A": 0, "T": 0}


def rc(word: str) -> str:
    return word.translate(COMP_TABLE)[::-1]


def shift_m5(word: str, step: int) -> str:
    """Simultaneous mirror-preserving Z_5 cyclic shift on two 5-blocks of mirror pairs {0..4} and {5..9}."""
    out = [""] * N
    for blk in (0, 5):
        for i in range(5):
            src = blk + i
            dst = blk + (i + step) % 5
            out[dst] = word[src]
            out[N - 1 - dst] = word[N - 1 - src]
    return "".join(out)


def orbit_z5_sw3_reps(seed: str) -> list[str]:
    orb: set[str] = set()
    for step in range(5):
        ws = shift_m5(seed, step)
        for v in (ws, ws.translate(SW3_TABLE)):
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
    """Association-scheme state (r, j, t) on S(20, 10)."""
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
    x = ["C"] * W + ["A"] * W
    y = (
        ["A"] * r
        + ["G"] * j
        + ["C"] * (W - r - j)
        + ["C"] * r
        + ["T"] * t
        + ["A"] * (W - r - t)
    )
    return x, y


def feature_inner_products(x: list[str], y: list[str]) -> tuple[int, int, int, int, int, int, int]:
    """Exact inner products <Phi_s(x), Phi_s(y)> for the 7 elementary integer feature maps."""
    p1 = 0
    p2 = 0
    p3 = 0
    for a, b in zip(x, y):
        p1 += PHI[a] * PHI[b]
        p2 += PSI[a] * PSI[b]
        p3 += (2 * GAM[a] - 1) * (2 * GAM[b] - 1)

    p4 = 0
    for i in range(N):
        gxi = GAM[x[i]]
        gyi = GAM[y[i]]
        for k in range(i + 1, N):
            vx = 10 if gxi == GAM[x[k]] else -9
            vy = 10 if gyi == GAM[y[k]] else -9
            p4 += vx * vy

    p5 = 0
    p6 = 0
    p7 = 0
    for i in range(N):
        px = PHI[x[i]]
        py = PHI[y[i]]
        sx = PSI[x[i]]
        sy = PSI[y[i]]
        for k in range(N):
            if k == i:
                continue
            if px and py:
                p5 += (px * (10 if GAM[x[k]] == 1 else -9)) * (py * (10 if GAM[y[k]] == 1 else -9))
            if sx and sy:
                p6 += (sx * (10 if GAM[x[k]] == 0 else -9)) * (sy * (10 if GAM[y[k]] == 0 else -9))
            p7 += (px * PSI[x[k]]) * (py * PSI[y[k]])

    return (p1, p2, p3, p4, p5, p6, p7)


def feature_vectors(word: str) -> tuple[list[int], list[int], list[int], list[int], list[int], list[int], list[int]]:
    f1 = [PHI[c] for c in word]
    f2 = [PSI[c] for c in word]
    f3 = [2 * GAM[c] - 1 for c in word]
    f4 = [10 if GAM[word[i]] == GAM[word[k]] else -9 for i in range(N) for k in range(i + 1, N)]
    f5 = [PHI[word[i]] * (10 if GAM[word[k]] == 1 else -9) for i in range(N) for k in range(N) if k != i]
    f6 = [PSI[word[i]] * (10 if GAM[word[k]] == 0 else -9) for i in range(N) for k in range(N) if k != i]
    f7 = [PHI[word[i]] * PSI[word[k]] for i in range(N) for k in range(N) if k != i]
    return (f1, f2, f3, f4, f5, f6, f7)


def verify_lower_bound() -> tuple[dict, list[str]]:
    # 1. Reconstruct all 20 canonical RC pairs directly from the 2 exact Z_5 x Z_2(sw_3) seeds.
    orb0 = orbit_z5_sw3_reps(SEEDS_Z5_SW3[0])
    orb1 = orbit_z5_sw3_reps(SEEDS_Z5_SW3[1])
    assert len(orb0) == 10 and len(orb1) == 10
    assert set(orb0).isdisjoint(set(orb1))
    reconstructed = sorted(orb0 + orb1)
    reps = list(CANONICAL_REPS_20)
    assert reconstructed == reps
    assert len(reps) == 20 and reps == sorted(set(reps))

    # 2. Construct full RC closure U = C union rc(C) (40 distinct DNA words).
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
        st = pair_state(w, rw)
        assert st[0] % 2 == 0 and st[1] % 2 == 0 and st[2] % 2 == 0
        key = f"({st[0]},{st[1]},{st[2]})"
        self_state_hist[key] = self_state_hist.get(key, 0) + 2
        full_set.add(w)
        full_set.add(rw)

    full = sorted(full_set)
    assert len(full) == 40
    assert self_hist == {16: 20}
    assert self_state_hist == {"(6,2,2)": 40}

    # 3. Verify invariance of U under all 3 generators of Z_5 x Z_2^2 (order 20).
    assert all(shift_m5(w, 1) in full_set for w in full)
    assert all(w.translate(SW3_TABLE) in full_set for w in full)
    assert all(rc(w) in full_set for w in full)

    # 4. Exhaustive direct pairwise Hamming distance certification across all C(40, 2) = 780 pairs.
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
    assert sum(all_hist.values()) == comb(40, 2) == 780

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
    assert sum(rr_hist.values()) == comb(20, 2) == 190
    assert sum(rrc_hist.values()) == comb(20, 2) == 190
    for d_val in range(N + 1):
        assert 2 * rr_hist.get(d_val, 0) + 2 * rrc_hist.get(d_val, 0) + self_hist.get(d_val, 0) == all_hist.get(d_val, 0)

    # 5. Exact uniform per-position 10/10/10/10 base balance and global counts.
    global_counts = {"A": 0, "C": 0, "G": 0, "T": 0}
    for pos in range(N):
        pc = {"A": 0, "C": 0, "G": 0, "T": 0}
        for w in full:
            ch = w[pos]
            pc[ch] += 1
            global_counts[ch] += 1
        assert pc == {"A": 10, "C": 10, "G": 10, "T": 10}
    assert global_counts == {"A": 200, "C": 200, "G": 200, "T": 200}

    # 6. Mirror-pair invariants on U40.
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
    assert g_mir == 80 and w_gc == 40 and w_at == 40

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
        "group": "Z_5 x Z_2(sw_3) (2 seeds x 10 RC pairs = 20 RC pairs; Z_5 x Z_2^2 order 20 on closure)",
        "seeds": list(SEEDS_Z5_SW3),
        "min_distance_all": min_all,
        "min_distance_self_rc": 16,
        "self_rc_distance_histogram": {str(k): self_hist[k] for k in sorted(self_hist)},
        "self_rc_scheme_state_histogram": self_state_hist,
        "rep_rep_distance_histogram": {str(k): rr_hist[k] for k in sorted(rr_hist)},
        "rep_rc_other_distance_histogram": {str(k): rrc_hist[k] for k in sorted(rrc_hist)},
        "all_pairs_distance_histogram": {str(k): all_hist[k] for k in sorted(all_hist)},
        "global_base_counts": global_counts,
        "per_position_uniform_base_count": 10,
        "mirror_pair_counts_on_closure": {"G_mir": g_mir, "W_GC": w_gc, "W_AT": w_at},
        "sha256_reps": sha_reps,
        "sha256_full": sha_full,
        "words": reps,
    }
    return cert, full


def verify_upper_bound(witness_full: list[str]) -> dict:
    # 1. Verify primitive positive Gram weights.
    assert all(w > 0 for w in GRAM_WEIGHTS)
    assert gcd(*GRAM_WEIGHTS, BUCKET_WEIGHT, DIST_WEIGHT, CONST_TERM) == 1

    # 2. Verify the exact 7-feature Gram sum-of-squares polynomial identity across ALL 506 orbits of S(20, 10)^2:
    #    P(x, y) + 2888 * (C(a_GC(x, y), 2) + C(a_AT(x, y), 2)) == 9880 + 1444 * (d_H(x, y) - 15) * (d_H(x, y) - 20)
    orbits_checked = 0
    admissible_checked = 0
    even_self_checked = 0
    diag_val = -1
    for r in range(W + 1):
        for j in range(W - r + 1):
            for t in range(W - r + 1):
                x, y = make_orbit_rep_pair(r, j, t)
                ips = feature_inner_products(x, y)
                p_xy = sum(w * ip for w, ip in zip(GRAM_WEIGHTS, ips))
                d_xy = 2 * r + j + t
                k_sym = comb(W - r - j, 2) + comb(W - r - t, 2)
                rhs = CONST_TERM + DIST_WEIGHT * (d_xy - 15) * (d_xy - 20)
                assert p_xy + BUCKET_WEIGHT * k_sym == rhs
                if (r, j, t) == (0, 0, 0):
                    diag_val = p_xy
                orbits_checked += 1
                if d_xy >= D:
                    admissible_checked += 1
                    if r % 2 == 0 and j % 2 == 0 and t % 2 == 0:
                        even_self_checked += 1
    assert orbits_checked == 506
    assert admissible_checked == 174
    assert even_self_checked == 29
    assert diag_val == DIAG_P

    # 3. Verify Master Identity polynomial factorization for general code size m:
    #    9880*m*(m-1) + 183160*m - 2888*(720*m - 30400) == 760*(m - 76)*(13*m - 1520)
    #    where 1520 = 2 * C(20, 2) * 4 buckets, total hits = 2 * C(10, 2) * m = 90*m,
    #    and c(c-1) = (c-4)(c-5) + 8*c - 20 => sum(8*c - 20) = 720*m - 30400.
    n_buckets = 2 * comb(N, 2) * 4
    assert n_buckets == 1520
    hits_per_word = 2 * comb(W, 2)
    assert hits_per_word == 90
    for c in range(100):
        assert c * (c - 1) == (c - 4) * (c - 5) + 8 * c - 20
        assert (c - 4) * (c - 5) >= 0
    for m_val in range(101):
        lhs_poly = CONST_TERM * m_val * (m_val - 1) + DIAG_P * m_val - BUCKET_WEIGHT * (8 * hits_per_word * m_val - 20 * n_buckets)
        rhs_poly = 760 * (m_val - 76) * (13 * m_val - 1520)
        assert lhs_poly == rhs_poly

    master_rhs_77 = 760 * (77 - 76) * (13 * 77 - 1520)
    master_rhs_76 = 760 * (76 - 76) * (13 * 76 - 1520)
    assert master_rhs_77 == -394440 and master_rhs_77 < 0
    assert master_rhs_76 == 0

    # 4. Concrete verification of EXACT Master Identity equality on our 40-word witness U40!
    m_wit = len(witness_full)
    vecs = [feature_vectors(w) for w in witness_full]
    sos_norms = []
    for s in range(7):
        dim = len(vecs[0][s])
        tot_sq = 0
        for d_idx in range(dim):
            sm = 0
            for u in range(m_wit):
                sm += vecs[u][s][d_idx]
            tot_sq += sm * sm
        sos_norms.append(tot_sq)
    assert sos_norms == [0, 0, 0, 212800, 0, 0, 6880]
    sos_total_40 = sum(w * sq for w, sq in zip(GRAM_WEIGHTS, sos_norms))
    assert sos_total_40 == 5180160

    b_counts: dict[tuple[int, int, str, str], int] = {}
    for w in witness_full:
        for i in range(N):
            gi = w[i] in GC_SET
            for k in range(i + 1, N):
                if gi == (w[k] in GC_SET):
                    key = (i, k, w[i], w[k])
                    b_counts[key] = b_counts.get(key, 0) + 1
    zero_buckets = n_buckets - len(b_counts)
    buck_exc_40 = zero_buckets * (-4) * (-5) + sum((c - 4) * (c - 5) for c in b_counts.values())
    assert buck_exc_40 == 7040

    dist_exc_40 = 0
    for i in range(m_wit):
        for j in range(m_wit):
            if i == j:
                continue
            d_ij = hamming(witness_full[i], witness_full[j])
            dist_exc_40 += (d_ij - 15) * (20 - d_ij)
    assert dist_exc_40 == 1280

    lhs_40 = sos_total_40 + BUCKET_WEIGHT * buck_exc_40 + DIST_WEIGHT * dist_exc_40
    rhs_40 = 760 * (m_wit - 76) * (13 * m_wit - 1520)
    assert lhs_40 == rhs_40 == 27360000

    # 5. RC Mirror-Pair Obstruction refuting M = 38 (m = 76) RC pairs (strict pure-RC separation <= 37 < 38):
    #    - 40 Watson-Crick mirror buckets (10 mirror pairs {p, 19-p} x 4 WC patterns {(C,G),(G,C),(A,T),(T,A)}),
    #      each fixed by free involution rc => even occupancy c_b = 2*k_b.
    #    - For all even c = 2*k: (c-4)(c-5) - (12 - 3*c) == 4*(k-1)*(k-2) >= 0.
    #    - For every word x in U, let s(x) be the count of WC mirror pairs in x (also the count of WC buckets hit by x).
    #      Then d_H(x, rc(x)) = 20 - 2*s(x) is even and >= 15 => >= 16 => s(x) in {0, 1, 2}.
    #    - Combining the 40 WC buckets (weighted by 2888) and the 76 self-RC distance terms (weighted by 1444):
    #      LHS >= 2888 * (40*12 - 3*sum s(x)) + 1444 * sum (5 - 2*s(x)) * (2*s(x))
    #           = 2888 * (480 - 2 * sum s(x)*(s(x)-1))
    #          >= 2888 * (480 - 2 * 76 * 2) = 2888 * 176 = 508,288 > 0 = RHS(76).
    #    - Stronger zero-sum rigidity corollary: RHS(76) = 0 forces d_H(x, rc(x)) = 20 => s(x) = 0 for all x,
    #      so c_b = 0 on all 40 WC buckets => LHS >= 2888 * 40 * (-4) * (-5) = 2,310,400 > 0.
    wc_buckets = 4 * W
    assert wc_buckets == 40
    for k in range(39):
        c = 2 * k
        assert (c - 4) * (c - 5) - (12 - 3 * c) == 4 * (k - 1) * (k - 2) >= 0
    max_s_penalty = 0
    for s_val in (0, 1, 2):
        d_self = N - 2 * s_val
        assert d_self >= 16 and d_self % 2 == 0
        dist_contrib = DIST_WEIGHT * (d_self - 15) * (20 - d_self)
        net_term = dist_contrib - BUCKET_WEIGHT * 3 * s_val
        assert net_term == -2 * BUCKET_WEIGHT * s_val * (s_val - 1)
        if -net_term > max_s_penalty:
            max_s_penalty = -net_term
    assert max_s_penalty == 4 * BUCKET_WEIGHT == 11552

    rc_m76_unconditional_lb = BUCKET_WEIGHT * (wc_buckets * 12) - 76 * max_s_penalty
    rc_m76_rigidity_lb = BUCKET_WEIGHT * wc_buckets * (-4) * (-5)
    assert rc_m76_unconditional_lb == 508288 and rc_m76_unconditional_lb > master_rhs_76
    assert rc_m76_rigidity_lb == 2310400 and rc_m76_rigidity_lb > master_rhs_76

    return {
        "method": "Elementary 7-feature integer Gram sum-of-squares Master Identity + RC Mirror-Pair Obstruction",
        "gram_feature_weights": list(GRAM_WEIGHTS),
        "bucket_weight": BUCKET_WEIGHT,
        "distance_weight": DIST_WEIGHT,
        "constant_term": CONST_TERM,
        "diagonal_P": DIAG_P,
        "orbit_states_verified": orbits_checked,
        "admissible_states": admissible_checked,
        "even_self_rc_states": even_self_checked,
        "witness_U40_master_identity": {
            "sos_norms": sos_norms,
            "sos_total": sos_total_40,
            "bucket_excess": buck_exc_40,
            "distance_excess": dist_exc_40,
            "lhs": lhs_40,
            "rhs": rhs_40,
        },
        "master_rhs_m77": master_rhs_77,
        "master_rhs_m76": master_rhs_76,
        "certified_gc_upper": 76,
        "wc_mirror_buckets": wc_buckets,
        "rc_m76_unconditional_lhs_lb": rc_m76_unconditional_lb,
        "rc_m76_rigidity_lhs_lb": rc_m76_rigidity_lb,
        "refuted_rc_pairs": 38,
        "certified_rc_upper": 37,
        "hereditary_monotonicity": "Deleting M - 38 RC pairs from any M >= 38 code yields a 38-pair RC code, refuted above.",
    }


def main() -> None:
    lb_cert, full = verify_lower_bound()
    ub_cert = verify_upper_bound(full)
    report = {
        "problem": "dna-codes-constant-gc-content",
        "cell": "A_4^{GC,RC}(20, 15, 10)",
        "interval": ["20", "37"],
        "lower_bound_certificate": lb_cert,
        "upper_bound_certificate": ub_cert,
    }
    print(json.dumps(report, separators=(",", ":")))
    print(json.dumps({"interval": ["20", "37"]}))


if __name__ == "__main__":
    main()
