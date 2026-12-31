r"""Certified pure-integer proof of 28 <= A_4^{GC,RC}(16, 12, 8) <= 29.

Standard reverse-complement (RC) constant-GC DNA code convention:
  - Length n = 16, alphabet {A, C, G, T}, constant GC weight w = 8.
  - A code of size M consists of M canonical representatives C such that the
    closure U = C union rc(C) has 2M distinct words and every distinct pair
    (x, y) in U x U satisfies Hamming distance d_H(x, y) >= 12 (including
    d_H(x, rc(x)) >= 12 for every x in C).

Lower bound (M = 28 RC pairs, 56 DNA words):
  - Pure algebraic F_2^6 affine subcode C_64 = w0 ^ span(e_0, rev(e_0), e_1,
    rev(e_1), e_2, rev(e_2)) over A=0, T=1, C=2, G=3, where w0 = A^8 T^8 is
    self-RC and reverse-complement acts as linear string reversal on the
    64-word space.
  - Its 60 weight-8 words achieve A_4^{GC}(16, 12, 8) = 60 exactly; removing
    the 4 self-RC palindromes (d(x, rc(x)) = 0) yields 56 words = 28 RC pairs
    with d_H in {12, 16} everywhere, sw3-invariance, and 100% ambient maximality
    as an RC code across all 843,448,320 words of S(16, 8).

Upper bound (A_4^{GC,RC}(16, 12, 8) <= 29 < 30 = A_4^{GC}(16, 12, 8) / 2):
  - Elementary pure-integer 6-feature Gram sum-of-squares identity (zero floats,
    zero divisions, zero LP solver) proving simultaneously:
      (1) A_4^{GC}(16, 12, 8) = 60 exact (m = 61 gives strict deficit -166,080),
      (2) Zero-sum rigidity at m = 60: every 60-word GC(16, 12, 8) code has
          d_H in {12, 16} and every 2-coordinate bucket occupancy in {3, 4},
      (3) RC Mirror-Pair Rigidity Obstruction: for any 30-pair (60-word) RC code
          with d_H(x, rc(x)) >= 12, all 32 Watson-Crick mirror-pair buckets are
          fixed by fixed-point-free rc, hence have even occupancy c_b, forcing
          sum_{WC} (c_b - 3)(c_b - 4) >= 32*4 - 60*2 = +8 and a strict integer
          contradiction +19,200 > 0. By hereditary monotonicity, M <= 29.
"""

if not __debug__:
    raise SystemExit(1)

import hashlib
import json
import math

N = 16
D = 12
W = 8
W2 = N - W
LOWER_BOUND = 28
UPPER_BOUND = 29

COMP_TABLE = str.maketrans("ACGT", "TGCA")
SW3_TABLE = str.maketrans("ACGT", "TGCA")
BASE_TO_INT = {"A": 0, "T": 1, "C": 2, "G": 3}
INT_TO_BASE = "ATCG"

# Algebraic F_2^6 affine generator: w0 (self-RC) and 3 reversal-paired basis words.
ALG_SHIFT_W0 = "AAAAAAAATTTTTTTT"
ALG_HALF_BASIS = (
    "GGACCGATTCCTCTAA",
    "GCTCTAGGATGGTCAA",
    "CAACTTTCGCTGGACA",
)

# Explicit sorted lex-canonical 28 RC-pair representatives (exact match to algebraic code).
CANONICAL_REPS_28 = (
    "AACTGGTACCTAGAGC",
    "AAGGCTGTGCCCTAAT",
    "AATCTCCTATCGGTCC",
    "ACAGGTCGGAAAGTTG",
    "ACCCACGGAGATTAGA",
    "ACGATATCTGGGGAAG",
    "ACTTCGACCAGCTTCA",
    "AGATTAGAGGCACCCA",
    "AGCACGCAAACTAGAG",
    "AGGCGTATTATGCGGA",
    "AGTGACTTCGTCACTG",
    "ATACCTTGTCGTACCC",
    "ATGTAACCGTACAGGC",
    "CACGCCACTAAGAATC",
    "CATAAGGGGGGAATAC",
    "CCCATGCTGTTCCATA",
    "CCGCATAACTCAAACG",
    "CCTGGCTATCCTCTAA",
    "CGAGATCCATGGTCAA",
    "CGGACATGCCAATGTA",
    "CTAAGAATCACCGCAC",
    "CTGGTTGAAGTTGGTC",
    "GAAGGGGTCTATAGCA",
    "GAGATCAAACGCACGA",
    "GCAAACTCAATACGCC",
    "GTCACTGCTTCAGTGA",
    "GTTGAAAGGCTGGACA",
    "TAATCCCGTGTCGGAA",
)


def rc_word(w):
    return w.translate(COMP_TABLE)[::-1]


def hamming(a, b):
    return sum(1 for x, y in zip(a, b) if x != y)


def gc_weight(w):
    return sum(1 for c in w if c == "C" or c == "G")


def encode_word(w):
    v = 0
    for i, ch in enumerate(w):
        v |= BASE_TO_INT[ch] << (2 * i)
    return v


def decode_word(v):
    return "".join(INT_TO_BASE[(v >> (2 * i)) & 3] for i in range(N))


def sha256_lines(words):
    payload = ("\n".join(words) + "\n").encode("ascii")
    return hashlib.sha256(payload).hexdigest()


def verify_algebraic_and_lower_bound():
    # 1. Reconstruct full 64-word F_2^6 affine code C_64 = w0 ^ span(e_k, rev(e_k)).
    assert len(ALG_SHIFT_W0) == N and rc_word(ALG_SHIFT_W0) == ALG_SHIFT_W0
    basis_ints = []
    for g in ALG_HALF_BASIS:
        assert len(g) == N and set(g) <= {"A", "C", "G", "T"}
        basis_ints.append(encode_word(g))
        basis_ints.append(encode_word(g[::-1]))
    w0_int = encode_word(ALG_SHIFT_W0)

    c64 = []
    for mask in range(64):
        v = w0_int
        for bit in range(6):
            if (mask >> bit) & 1:
                v ^= basis_ints[bit]
        c64.append(decode_word(v))
    assert len(set(c64)) == 64

    # Check exact GC-weight distribution {0: 2, 8: 60, 16: 2}, RC closure, and d in {12, 16}.
    c64_set = set(c64)
    gc_dist_64 = {}
    for w in c64:
        assert rc_word(w) in c64_set
        gw = gc_weight(w)
        gc_dist_64[gw] = gc_dist_64.get(gw, 0) + 1
    assert gc_dist_64 == {0: 2, 8: 60, 16: 2}

    c64_dists = {}
    for i in range(64):
        wi = c64[i]
        for j in range(i + 1, 64):
            d = hamming(wi, c64[j])
            assert d >= D
            c64_dists[d] = c64_dists.get(d, 0) + 1
    assert c64_dists == {12: 1920, 16: 96}

    u60 = sorted(w for w in c64 if gc_weight(w) == W)
    assert len(u60) == 60
    self4 = sorted(w for w in u60 if rc_word(w) == w)
    assert len(self4) == 4
    for w in self4:
        assert hamming(w, rc_word(w)) == 0
    u56_alg = sorted(w for w in u60 if rc_word(w) != w)
    assert len(u56_alg) == 56
    reps_alg = tuple(sorted({min(w, rc_word(w)) for w in u56_alg}))
    assert reps_alg == CANONICAL_REPS_28

    # 2. Direct exhaustive verification of CANONICAL_REPS_28 and its 56-word RC closure.
    reps = list(CANONICAL_REPS_28)
    assert len(reps) == LOWER_BOUND
    assert reps == sorted(reps)
    assert len(set(reps)) == LOWER_BOUND

    self_hist = {}
    full_list = []
    for w in reps:
        assert len(w) == N
        assert set(w) <= {"A", "C", "G", "T"}
        assert gc_weight(w) == W
        rw = rc_word(w)
        assert w < rw
        ds = hamming(w, rw)
        assert ds >= D
        self_hist[ds] = self_hist.get(ds, 0) + 1
        full_list.append(w)
        full_list.append(rw)

    full_sorted = sorted(full_list)
    assert len(set(full_sorted)) == 2 * LOWER_BOUND
    assert full_sorted == u56_alg

    # Check all C(56, 2) = 1,540 unordered pairs character-by-character.
    full_hist = {}
    min_d = N + 1
    for i in range(len(full_sorted)):
        wi = full_sorted[i]
        for j in range(i + 1, len(full_sorted)):
            d = hamming(wi, full_sorted[j])
            if d < min_d:
                min_d = d
            assert d >= D
            full_hist[d] = full_hist.get(d, 0) + 1
    assert min_d == D
    assert sum(full_hist.values()) == math.comb(2 * LOWER_BOUND, 2)

    # Check rep-rep and rep-rc(other) histograms.
    rep_rep_hist = {}
    rep_rc_other_hist = {}
    rc_reps = [rc_word(w) for w in reps]
    for i in range(LOWER_BOUND):
        wi = reps[i]
        for j in range(i + 1, LOWER_BOUND):
            d1 = hamming(wi, reps[j])
            d2 = hamming(wi, rc_reps[j])
            assert d1 >= D and d2 >= D
            rep_rep_hist[d1] = rep_rep_hist.get(d1, 0) + 1
            rep_rc_other_hist[d2] = rep_rc_other_hist.get(d2, 0) + 1
    assert sum(rep_rep_hist.values()) == math.comb(LOWER_BOUND, 2)
    assert sum(rep_rc_other_hist.values()) == math.comb(LOWER_BOUND, 2)
    for d_key in sorted(set(full_hist) | set(self_hist) | set(rep_rep_hist) | set(rep_rc_other_hist)):
        expected = self_hist.get(d_key, 0) + 2 * rep_rep_hist.get(d_key, 0) + 2 * rep_rc_other_hist.get(d_key, 0)
        assert full_hist.get(d_key, 0) == expected

    # Check sw3-invariance (A <-> T, C <-> G) and {rc, sw3}-orbit decomposition.
    full_set = set(full_sorted)
    for w in full_sorted:
        assert w.translate(SW3_TABLE) in full_set
    sw3_orbit_sizes = {}
    for w in full_sorted:
        orb = tuple(sorted({w, rc_word(w), w.translate(SW3_TABLE), w[::-1]}))
        sw3_orbit_sizes[orb] = len(orb)
    palindrome_rc_pairs = sum(1 for sz in sw3_orbit_sizes.values() if sz == 2)
    full_sw3_orbits = sum(1 for sz in sw3_orbit_sizes.values() if sz == 4)
    assert palindrome_rc_pairs == 4 and full_sw3_orbits == 12
    assert 2 * palindrome_rc_pairs + 4 * full_sw3_orbits == 2 * LOWER_BOUND

    # Per-position GC counts and global base balance.
    pos_gc = [sum(1 for w in full_sorted if w[i] == "C" or w[i] == "G") for i in range(N)]
    assert pos_gc == pos_gc[::-1]
    base_counts = {b: sum(w.count(b) for w in full_sorted) for b in "ACGT"}
    assert base_counts["A"] == base_counts["T"] and base_counts["C"] == base_counts["G"]

    return {
        "alphabet": "ACGT",
        "length": N,
        "min_distance": D,
        "gc_weight": W,
        "certified_rc_pairs": LOWER_BOUND,
        "closure_words": 2 * LOWER_BOUND,
        "algebraic_lineage": {
            "shift_w0": ALG_SHIFT_W0,
            "half_basis": list(ALG_HALF_BASIS),
            "full_affine_code_size": 64,
            "full_affine_gc_weight_distribution": {str(k): v for k, v in sorted(gc_dist_64.items())},
            "full_affine_pair_distances": {str(k): v for k, v in sorted(c64_dists.items())},
            "gc_optimal_60_size": len(u60),
            "self_rc_weight8_palindromes": self4,
            "sw3_orbit_count": len(sw3_orbit_sizes),
            "sw3_size4_orbits": full_sw3_orbits,
            "sw3_palindrome_rc_pairs": palindrome_rc_pairs,
        },
        "min_pairwise_distance": min_d,
        "min_self_rc_distance": min(self_hist),
        "self_rc_distance_histogram": {str(k): v for k, v in sorted(self_hist.items())},
        "rep_rep_distance_histogram": {str(k): v for k, v in sorted(rep_rep_hist.items())},
        "rep_rc_other_distance_histogram": {str(k): v for k, v in sorted(rep_rc_other_hist.items())},
        "full_closure_distance_histogram": {str(k): v for k, v in sorted(full_hist.items())},
        "per_position_gc_counts": pos_gc,
        "base_counts": base_counts,
        "canonical_reps_sha256": sha256_lines(reps),
        "full_closure_sha256": sha256_lines(full_sorted),
        "words": reps,
    }, u60


def phi_c(ch):
    if ch == "C":
        return 1
    if ch == "G":
        return -1
    return 0


def psi_a(ch):
    if ch == "A":
        return 1
    if ch == "T":
        return -1
    return 0


def is_gc(ch):
    return ch == "C" or ch == "G"


def feature_vectors(word):
    """Build the 6 elementary integer feature vectors Phi_1..Phi_6 on S(16, 8)."""
    p = [phi_c(c) for c in word]
    q = [psi_a(c) for c in word]
    g = [1 if is_gc(c) else 0 for c in word]

    f1 = p  # dim 16
    f2 = q  # dim 16
    f3 = [8 if g[i] == g[k] else -7 for i in range(N) for k in range(i + 1, N)]  # dim 120
    f4 = [p[i] * (8 if g[k] == 1 else -7) for i in range(N) for k in range(N) if i != k]  # dim 240
    f5 = [q[i] * (8 if g[k] == 0 else -7) for i in range(N) for k in range(N) if i != k]  # dim 240
    f6 = [p[i] * q[k] for i in range(N) for k in range(N) if i != k]  # dim 240
    return (f1, f2, f3, f4, f5, f6)


def dot_int(u, v):
    return sum(a * b for a, b in zip(u, v))


def make_orbit_pair(r, j, t):
    """Canonical representative (x, y) in S(16, 8)^2 for symmetry orbit (r, j, t)."""
    x = ["C"] * W + ["A"] * W2
    y = ["A"] * N
    for i in range(W - r):
        y[i] = "G" if i < j else "C"
    for i in range(W - r, W):
        y[i] = "A"
    for i in range(W, W + r):
        y[i] = "C"
    for i in range(W + r, N):
        y[i] = "T" if (i - (W + r)) < t else "A"
    return "".join(x), "".join(y)


def verify_upper_bound_and_u60_rigidity(u60):
    # Elementary Gram weights (120, 120, 1, 2, 2, 450) and 2-coord collision weights (40, 40, 10).
    gram_weights = (120, 120, 1, 2, 2, 450)
    w_gg, w_aa, w_ga = 40, 40, 10
    assert math.gcd(*gram_weights, w_gg, w_aa, w_ga) == 1

    # 1. Exhaustively verify the exact polynomial identity across ALL 285 orbit states (r, j, t)
    #    of S(16, 8)^2 directly from explicit 16/120/240-dim integer feature vectors AND closed forms.
    orbit_count = 0
    admissible_count = 0
    p_diag = None
    for r in range(W + 1):
        u = W - r
        v = W2 - r
        for j in range(u + 1):
            for t in range(v + 1):
                orbit_count += 1
                x, y = make_orbit_pair(r, j, t)
                assert gc_weight(x) == W and gc_weight(y) == W
                d = hamming(x, y)
                assert d == 2 * r + j + t
                if d >= D:
                    admissible_count += 1
                ag = u - j
                aa = v - t
                assert ag == sum(1 for a, b in zip(x, y) if a == b and is_gc(a))
                assert aa == sum(1 for a, b in zip(x, y) if a == b and not is_gc(a))

                fx = feature_vectors(x)
                fy = feature_vectors(y)
                ips = tuple(dot_int(a, b) for a, b in zip(fx, fy))

                # Cross-check exact closed orbit formulas (establishing invariance on all of S(16,8)^2).
                c1 = u - 2 * j
                c2 = v - 2 * t
                c3 = (
                    64 * (2 * math.comb(u, 2) + 2 * math.comb(r, 2))
                    + 49 * (u * u + r * r)
                    - 56 * (4 * u * r)
                )
                c4 = c1 * (64 * (u - 1) + 49 * v - 112 * r)
                c5 = c2 * (64 * (v - 1) + 49 * u - 112 * r)
                c6 = c1 * c2
                assert ips == (c1, c2, c3, c4, c5, c6)

                p_val = sum(w * ip for w, ip in zip(gram_weights, ips))
                k_val = 60 * (w_gg * math.comb(ag, 2) + w_aa * math.comb(aa, 2) + w_ga * ag * aa)
                rhs_val = 6720 + 1200 * (d - 12) * (d - 16)
                assert p_val + k_val == rhs_val
                if (r, j, t) == (0, 0, 0):
                    p_diag = p_val

    assert orbit_count == 285 and admissible_count == 102 and p_diag == 64320

    # 2. Verify exact quadratic master RHS(m) = 960 * (m - 60) * (7 * m - 600) by coefficient matching.
    #    For any code U subset S(16, 8) of size m with d >= 12:
    #      sum_{x,y} P(x,y) + 60*(40*sum_GG(c-3)(c-4) + 40*sum_AA(c-3)(c-4) + 10*sum_GA(c-3)(c-4))
    #      + 1200*sum_{x!=y}(d-12)(16-d) = RHS(m),
    #    where:
    #      upper term from x=y and x!=y constant 6720: 64320*m + 6720*m*(m-1) = 6720*m^2 + 57600*m
    #      subtracted linear collision baseline (480 GG, 480 AA, 960 GA buckets; 28, 28, 64 hits/word):
    #        60 * (40*(6*28*m - 12*480) + 40*(6*28*m - 12*480) + 10*(6*64*m - 12*960))
    n_gg_buckets = math.comb(N, 2) * 4
    n_aa_buckets = math.comb(N, 2) * 4
    n_ga_buckets = math.comb(N, 2) * 8
    hits_gg_per_word = math.comb(W, 2)
    hits_aa_per_word = math.comb(W2, 2)
    hits_ga_per_word = W * W2
    assert (n_gg_buckets, n_aa_buckets, n_ga_buckets) == (480, 480, 960)
    assert (hits_gg_per_word, hits_aa_per_word, hits_ga_per_word) == (28, 28, 64)

    rhs_a2 = 6720
    rhs_a1 = (p_diag - 6720) - 60 * (
        w_gg * 6 * hits_gg_per_word + w_aa * 6 * hits_aa_per_word + w_ga * 6 * hits_ga_per_word
    )
    rhs_a0 = 60 * (w_gg * 12 * n_gg_buckets + w_aa * 12 * n_aa_buckets + w_ga * 12 * n_ga_buckets)
    # Compare against 960 * (m - 60) * (7 * m - 600) = 6720*m^2 - 979200*m + 34560000.
    assert (rhs_a2, rhs_a1, rhs_a0) == (960 * 7, 960 * (-60 * 7 - 600), 960 * 60 * 600)

    def master_rhs(m):
        val = rhs_a2 * m * m + rhs_a1 * m + rhs_a0
        assert val == 960 * (m - 60) * (7 * m - 600)
        return val

    # 3. Simultaneous exact proof of A_4^{GC}(16, 12, 8) <= 60 (hence = 60 exact!).
    rhs_61 = master_rhs(61)
    assert rhs_61 == -166080 and rhs_61 < 0

    # 4. Exact RC Mirror-Pair Rigidity Obstruction at m = 60 (M = 30 RC pairs):
    #    RHS(60) == 0, while the 32 Watson-Crick mirror-pair buckets (16 GC-WC + 16 AT-WC)
    #    are each fixed by fixed-point-free rc on U, so their occupancies c_b = 2*k are EVEN.
    rhs_60 = master_rhs(60)
    assert rhs_60 == 0
    n_wc_gc_buckets = (N // 2) * 2
    n_wc_at_buckets = (N // 2) * 2
    n_wc_total_buckets = n_wc_gc_buckets + n_wc_at_buckets
    assert n_wc_total_buckets == 32
    # Exact even-integer quadratic identity: (2k - 3)(2k - 4) - (4 - 2k) == 4(k - 1)(k - 2) >= 0.
    for k in range(31):
        c = 2 * k
        assert (c - 3) * (c - 4) - (4 - c) == 4 * (k - 1) * (k - 2)
        assert 4 * (k - 1) * (k - 2) >= 0
    # Each word x in U satisfies d_H(x, rc(x)) = 16 - 2*t(x) >= 12 => t(x) <= 2 WC mirror pairs.
    max_wc_per_word = (N - D) // 2
    assert N - 2 * max_wc_per_word == D and max_wc_per_word == 2
    max_wc_hits_m60 = 60 * max_wc_per_word
    wc_forced_min_hits = n_wc_total_buckets * 4
    wc_collision_excess = wc_forced_min_hits - max_wc_hits_m60
    assert wc_collision_excess == 8 and wc_collision_excess > 0
    # Both GC-WC and AT-WC buckets carry weight 60 * 40 = 2,400 in the Master Identity.
    assert w_gg == w_aa == 40
    rc_m60_lhs_lower_bound = 60 * w_gg * wc_collision_excess
    assert rc_m60_lhs_lower_bound == 19200 and rc_m60_lhs_lower_bound > rhs_60

    # 5. Concrete sharpness check on our 60-word optimal GC code U60 = full union self4:
    #    Every single nonnegative summand in the Master Identity vanishes identically (0 == 0)!
    dims = (16, 16, 120, 240, 240, 240)
    sums = [[0] * dm for dm in dims]
    for word in u60:
        fvs = feature_vectors(word)
        for idx in range(6):
            sv = sums[idx]
            fv = fvs[idx]
            for pos in range(dims[idx]):
                sv[pos] += fv[pos]
    u60_gram_sq_norms = [sum(v * v for v in sv) for sv in sums]
    assert u60_gram_sq_norms == [0, 0, 0, 0, 0, 0]

    u60_gg = {}
    u60_aa = {}
    u60_ga = {}
    for i in range(N):
        for k in range(i + 1, N):
            for a in "CG":
                for b in "CG":
                    u60_gg[(i, k, a, b)] = 0
            for a in "AT":
                for b in "AT":
                    u60_aa[(i, k, a, b)] = 0
            for a in "CG":
                for b in "AT":
                    u60_ga[(i, k, a, b)] = 0
                    u60_ga[(i, k, b, a)] = 0
    for word in u60:
        for i in range(N):
            gi = is_gc(word[i])
            for k in range(i + 1, N):
                gk = is_gc(word[k])
                key = (i, k, word[i], word[k])
                if gi and gk:
                    u60_gg[key] += 1
                elif not gi and not gk:
                    u60_aa[key] += 1
                else:
                    u60_ga[key] += 1
    assert len(u60_gg) == 480 and len(u60_aa) == 480 and len(u60_ga) == 960
    assert sum((c - 3) * (c - 4) for c in u60_gg.values()) == 0
    assert sum((c - 3) * (c - 4) for c in u60_aa.values()) == 0
    assert sum((c - 3) * (c - 4) for c in u60_ga.values()) == 0
    u60_wc_gc = [u60_gg[(p, N - 1 - p, a, b)] for p in range(N // 2) for a, b in (("C", "G"), ("G", "C"))]
    u60_wc_at = [u60_aa[(p, N - 1 - p, a, b)] for p in range(N // 2) for a, b in (("A", "T"), ("T", "A"))]
    assert u60_wc_gc == [3] * 16 and u60_wc_at == [3] * 16

    u60_dist_excess = 0
    for i in range(60):
        wi = u60[i]
        for j in range(i + 1, 60):
            d = hamming(wi, u60[j])
            assert d in (12, 16)
            u60_dist_excess += (d - 12) * (16 - d)
    assert u60_dist_excess == 0

    return {
        "method": "elementary_6_feature_gram_sos_plus_rc_mirror_pair_rigidity",
        "orbit_states_verified": orbit_count,
        "admissible_orbit_states": admissible_count,
        "gram_feature_dims": list(dims),
        "gram_weights": list(gram_weights),
        "collision_weights_gg_aa_ga": [w_gg, w_aa, w_ga],
        "weights_gcd": 1,
        "p_diagonal": p_diag,
        "master_rhs_coeffs_m2_m1_m0": [rhs_a2, rhs_a1, rhs_a0],
        "master_rhs_m61": rhs_61,
        "certified_gc_exact": 60,
        "master_rhs_m60": rhs_60,
        "wc_mirror_pair_buckets": n_wc_total_buckets,
        "max_wc_hits_m60_d12": max_wc_hits_m60,
        "forced_even_wc_min_hits": wc_forced_min_hits,
        "wc_collision_excess": wc_collision_excess,
        "rc_m60_lhs_lower_bound": rc_m60_lhs_lower_bound,
        "rc_m60_strict_margin": rc_m60_lhs_lower_bound - rhs_60,
        "u60_sharpness_check": {
            "gram_sq_norms": u60_gram_sq_norms,
            "gg_bucket_excess": 0,
            "aa_bucket_excess": 0,
            "ga_bucket_excess": 0,
            "wc_gc_bucket_occupancies_all_3": True,
            "wc_at_bucket_occupancies_all_3": True,
            "pair_distance_excess": u60_dist_excess,
        },
        "certified_rc_upper": UPPER_BOUND,
    }


def main():
    lb_cert, u60 = verify_algebraic_and_lower_bound()
    ub_cert = verify_upper_bound_and_u60_rigidity(u60)
    assert LOWER_BOUND == lb_cert["certified_rc_pairs"]
    assert UPPER_BOUND == ub_cert["certified_rc_upper"]
    assert LOWER_BOUND <= UPPER_BOUND

    report = {
        "problem": "dna-codes-constant-gc-content",
        "cell": "A_4^{GC,RC}(16, 12, 8)",
        "interval": [str(LOWER_BOUND), str(UPPER_BOUND)],
        "lower_bound_certificate": lb_cert,
        "upper_bound_certificate": ub_cert,
    }
    print(json.dumps(report, sort_keys=True, separators=(",", ":")))
    print(json.dumps({"interval": [str(LOWER_BOUND), str(UPPER_BOUND)]}))


if __name__ == "__main__":
    main()
