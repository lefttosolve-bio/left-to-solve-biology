r"""Exact pure-integer certificate for 14 <= A_4^{GC,RC}(12, 9, 6) <= 21.

Lower bound (14 reverse-complement pairs = 28 distinct 12-letter DNA words):
  Generated from 4 explicit seed words under the mirror-preserving Z_6
  coordinate automorphism pi = (0 1 2 3 4 5)(11 10 9 8 7 6) (commuting with
  Watson-Crick reverse complement rc), yielding 4 disjoint <pi, rc>-orbits of
  sizes 6 + 6 + 1 + 1 = 14 canonical RC pairs (28 words). All constraints
  (length 12, alphabet {A, C, G, T}, constant GC weight 6, distinctness,
  rc-closure, self-RC distance >= 9, and all C(28, 2) = 378 pairwise Hamming
  distances >= 9) are verified directly character-by-character from scratch.

Upper bound (A_4^{GC,RC}(12, 9, 6) <= 21, strictly below floor(A_4^{GC}/2) = 22
and raw S(12, 6) Delsarte LP floor(46.588/2) = 23):
  1. Exact 3-mode degree-1 S(11, 5) association-scheme PSD dual (equivalently
     exact integer constant-GC Plotkin / Cauchy-Schwarz bound) certifies
     A_4^{GC}(11, 9, 5) <= 11, and by GC <-> AT involution A_4^{GC}(11, 9, 6) <= 11.
  2. One-step Johnson counting certifies A_4^{GC}(12, 9, 6) <= 44 and proves
     that any m = 44 word code U in S(12, 6) at d >= 9 must have exact
     coordinate-symbol multiplicity c_{i, a} = 11 for every i in {0..11} and
     every a in {A, C, G, T}, locking T_1 = sum_{x != y} (12 - d_H(x, y)) = 5280.
  3. RC Mirror-Pair Collision Obstruction refutes M = 22 (m = 44): every
     ordered pair (x, y) in U has agreement a(x, y) = 12 - d_H(x, y) in {0..3}
     with C(a, 2) <= a (and strictly C(2, 2) = 1 = 2 - 1 on self-pairs at
     d_H(x, rc(x)) = 10), capping 2-coordinate agreements at T_2 <= T_1 - W_tot
     <= 5280. Meanwhile, every word x in U has even self-RC distance >= 9, so
     d_H(x, rc(x)) >= 10 and at most 1 of the 6 mirror pairs {k, 11-k} can be
     Watson-Crick complementary. Across all 60 non-mirror coordinate pairs
     (>= 60 * 80 = 4800) plus all 6 mirror pairs (24 WC buckets receiving
     W_tot in {0..44} hits and 72 non-WC buckets receiving 264 - W_tot hits,
     yielding >= 496), T_2 >= 5296 > 5280 for every W_tot in {0..44}.
     Contradiction -> M = 22 is impossible -> A_4^{GC,RC}(12, 9, 6) <= 21.

Uses pure Python 3.12 stdlib exact integer arithmetic (zero floats, zero
floating-point division, zero ctypes) and rejects -O / -OO.
"""

if not __debug__:
    raise SystemExit(1)

from functools import cache
import hashlib
import json
from math import comb, perm

N = 12
D = 9
W = 6
LOWER_BOUND = 14
UPPER_BOUND = 21

ALPHABET = ("A", "C", "G", "T")
GC_SET = frozenset(("C", "G"))
COMP_MAP = {"A": "T", "T": "A", "C": "G", "G": "C"}
WC_PAIRS = frozenset((("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")))

# Mirror-preserving Z_6 coordinate automorphism pi = (0 1 2 3 4 5)(11 10 9 8 7 6):
# old coordinate i maps to new coordinate PI[i].
PI = (1, 2, 3, 4, 5, 0, 11, 6, 7, 8, 9, 10)

# Four explicit <pi, rc>-orbit generator seeds (sizes 6 + 6 + 1 + 1 = 14 RC pairs).
SEEDS = (
    "AACCTTTCACGC",
    "AATAGGACCGAG",
    "ACACACTGTGTG",
    "CCCCCCAAAAAA",
)

# Exact 3-mode degree-1 S(11, 5) association-scheme PSD dual weights proving
# A_4^{GC}(11, 9, 5) <= 11: F(r, j, t) = 2*K_{0,0,1} + 11*K_{0,1,0} + 11*K_{1,0,0}
#                                      = 181 - 22*(2*r + j + t).
S11_N = 11
S11_W = 5
S11_W2 = S11_N - S11_W
S11_PSD_MODES = (
    ((0, 0, 1), 2),
    ((0, 1, 0), 11),
    ((1, 0, 0), 11),
)


def rc_word(word: str) -> str:
    return "".join(COMP_MAP[ch] for ch in reversed(word))


def apply_pi(word: str) -> str:
    out = [""] * N
    for idx, ch in enumerate(word):
        out[PI[idx]] = ch
    return "".join(out)


def hamming(a: str, b: str) -> int:
    dist = 0
    for ca, cb in zip(a, b):
        if ca != cb:
            dist += 1
    return dist


def sha256_lines(words: list[str]) -> str:
    payload = ("\n".join(words) + "\n").encode("ascii")
    return hashlib.sha256(payload).hexdigest()


@cache
def krawtchouk(n: int, a: int, j: int) -> int:
    total = 0
    for i in range(a + 1):
        term = comb(j, i) * comb(n - j, a - i)
        if i & 1:
            total -= term
        else:
            total += term
    return total


@cache
def johnson_contrast(w: int, w2: int, a: int, b: int, ell: int, r: int) -> int:
    total = 0
    for i in range(ell + 1):
        term = (
            comb(ell, i)
            * perm(w - r - a, ell - i)
            * perm(w2 - r - b, ell - i)
            * (perm(r, i) ** 2)
        )
        if i & 1:
            total -= term
        else:
            total += term
    return total


def psd_kernel(w: int, w2: int, a: int, b: int, ell: int, r: int, j: int, t: int) -> int:
    u = w - r
    v = w2 - r
    if a > u or b > v:
        return 0
    return krawtchouk(u, a, j) * krawtchouk(v, b, t) * johnson_contrast(w, w2, a, b, ell, r)


def min_ordered_offdiag_collisions(total_hits: int, num_buckets: int) -> int:
    """Exact minimum of sum_{b=1}^{num_buckets} c_b * (c_b - 1) over integers c_b >= 0
    summing to total_hits."""
    assert total_hits >= 0 and num_buckets >= 1
    q, rem = divmod(total_hits, num_buckets)
    low = (num_buckets - rem) * q * (q - 1)
    high = rem * (q + 1) * q
    return low + high


def verify_lower_bound() -> tuple[list[str], list[str], dict]:
    # 1. Verify group axioms for PI: bijection on {0..11}, order 6, commutes with rev.
    assert len(PI) == N and sorted(PI) == list(range(N))
    for i in range(N):
        assert PI[N - 1 - i] == N - 1 - PI[i], "PI must commute with coordinate reversal"
    cur = list(range(N))
    for step in range(1, 7):
        cur = [PI[x] for x in cur]
        if step < 6:
            assert cur != list(range(N)), "PI order must be exactly 6"
        else:
            assert cur == list(range(N)), "PI^6 must equal identity"

    # 2. Expand the 4 <pi, rc>-orbits and verify pairwise disjointness & exact sizes.
    full_set: set[str] = set()
    orbit_records: list[dict] = []
    for seed in SEEDS:
        assert len(seed) == N
        assert all(ch in ALPHABET for ch in seed)
        assert apply_pi(rc_word(seed)) == rc_word(apply_pi(seed))
        orb: set[str] = set()
        w = seed
        for _ in range(6):
            orb.add(w)
            orb.add(rc_word(w))
            w = apply_pi(w)
        assert w == seed
        assert len(orb) % 2 == 0
        assert orb.isdisjoint(full_set), "Orbits must be pairwise disjoint"
        full_set.update(orb)
        orbit_records.append(
            {
                "seed": seed,
                "rc_pairs": len(orb) // 2,
                "closure_words": len(orb),
                "self_rc_distance": hamming(seed, rc_word(seed)),
            }
        )

    assert [rec["rc_pairs"] for rec in orbit_records] == [6, 6, 1, 1]
    assert len(full_set) == 2 * LOWER_BOUND

    full_words = sorted(full_set)
    rep_set: set[str] = set()
    for w in full_words:
        rw = rc_word(w)
        assert rw in full_set
        assert rw != w, "No self-RC fixed points allowed"
        assert rc_word(rw) == w
        rep_set.add(w if w < rw else rw)
    reps = sorted(rep_set)
    assert len(reps) == LOWER_BOUND
    rc_reps = [rc_word(w) for w in reps]
    assert set(reps).isdisjoint(set(rc_reps))
    assert sorted(reps + rc_reps) == full_words

    # 3. Direct character-by-character verification of all constraints on all 28 words.
    for w in full_words:
        assert len(w) == N
        assert all(ch in ALPHABET for ch in w)
        assert sum(1 for ch in w if ch in GC_SET) == W

    self_hist: dict[int, int] = {}
    min_self = N + 1
    for w in reps:
        sd = hamming(w, rc_word(w))
        assert sd >= D
        assert sd % 2 == 0
        if sd < min_self:
            min_self = sd
        self_hist[sd] = self_hist.get(sd, 0) + 1
    assert sum(self_hist.values()) == LOWER_BOUND

    rep_rep_hist: dict[int, int] = {}
    rep_rc_other_hist: dict[int, int] = {}
    min_rep_rep = N + 1
    min_rep_rc_other = N + 1
    for i in range(LOWER_BOUND):
        wi = reps[i]
        for j in range(i + 1, LOWER_BOUND):
            wj = reps[j]
            d1 = hamming(wi, wj)
            assert d1 >= D
            if d1 < min_rep_rep:
                min_rep_rep = d1
            rep_rep_hist[d1] = rep_rep_hist.get(d1, 0) + 1

            d2 = hamming(wi, rc_word(wj))
            assert d2 >= D
            if d2 < min_rep_rc_other:
                min_rep_rc_other = d2
            rep_rc_other_hist[d2] = rep_rc_other_hist.get(d2, 0) + 1

    full_hist: dict[int, int] = {}
    min_full = N + 1
    m_full = len(full_words)
    for i in range(m_full):
        wi = full_words[i]
        for j in range(i + 1, m_full):
            d = hamming(wi, full_words[j])
            assert d >= D
            if d < min_full:
                min_full = d
            full_hist[d] = full_hist.get(d, 0) + 1

    assert sum(full_hist.values()) == comb(m_full, 2)
    assert min_full == D
    assert min_self == 10
    for dist_val in range(D, N + 1):
        expected = (
            self_hist.get(dist_val, 0)
            + 2 * rep_rep_hist.get(dist_val, 0)
            + 2 * rep_rc_other_hist.get(dist_val, 0)
        )
        assert full_hist.get(dist_val, 0) == expected

    # 4. Exact empirical coordinate-balance, T1, T2, and mirror-pair statistics on C U rc(C).
    pos_counts = []
    emp_t1 = 0
    for pos in range(N):
        counts = {ch: 0 for ch in ALPHABET}
        for w in full_words:
            counts[w[pos]] += 1
        assert sum(counts.values()) == m_full
        assert counts["A"] + counts["T"] + counts["C"] + counts["G"] == m_full
        pos_counts.append(counts)
        for ch in ALPHABET:
            emp_t1 += counts[ch] * (counts[ch] - 1)

    emp_t1_pairs = sum(2 * cnt * (N - dist_val) for dist_val, cnt in full_hist.items())
    emp_t2_pairs = sum(2 * cnt * comb(N - dist_val, 2) for dist_val, cnt in full_hist.items())
    assert emp_t1 == emp_t1_pairs

    emp_t2_nonmir = 0
    emp_t2_mir = 0
    for i in range(N):
        for j in range(i + 1, N):
            buckets: dict[tuple[str, str], int] = {}
            for w in full_words:
                key = (w[i], w[j])
                buckets[key] = buckets.get(key, 0) + 1
            coll = sum(c * (c - 1) for c in buckets.values())
            if i + j == N - 1:
                emp_t2_mir += coll
            else:
                emp_t2_nonmir += coll
    assert emp_t2_nonmir + emp_t2_mir == emp_t2_pairs

    emp_wc_hits = 0
    for w in full_words:
        wc_count = sum(1 for k in range(N // 2) if (w[k], w[N - 1 - k]) in WC_PAIRS)
        assert wc_count <= 1
        assert hamming(w, rc_word(w)) == 2 * (N // 2 - wc_count)
        emp_wc_hits += wc_count
    assert emp_wc_hits == 2 * self_hist.get(10, 0)

    cert = {
        "alphabet": list(ALPHABET),
        "n": N,
        "d": D,
        "w": W,
        "rc_pairs": LOWER_BOUND,
        "closure_words": m_full,
        "group": {
            "name": "mirror-preserving Z_6",
            "order": 6,
            "permutation": list(PI),
            "commutes_with_rc": True,
        },
        "orbits": orbit_records,
        "min_self_rc_distance": min_self,
        "min_rep_rep_distance": min_rep_rep,
        "min_rep_rc_other_distance": min_rep_rc_other,
        "min_full_closure_distance": min_full,
        "self_rc_distance_histogram": {str(k): v for k, v in sorted(self_hist.items())},
        "rep_rep_distance_histogram": {str(k): v for k, v in sorted(rep_rep_hist.items())},
        "rep_rc_other_distance_histogram": {
            str(k): v for k, v in sorted(rep_rc_other_hist.items())
        },
        "full_closure_distance_histogram": {
            str(k): v for k, v in sorted(full_hist.items())
        },
        "empirical_closure_invariants": {
            "T1": emp_t1,
            "T2_total": emp_t2_pairs,
            "T2_non_mirror": emp_t2_nonmir,
            "T2_mirror": emp_t2_mir,
            "wc_mirror_hits": emp_wc_hits,
        },
        "sha256_canonical_reps": sha256_lines(reps),
        "sha256_full_closure": sha256_lines(full_words),
        "words": reps,
    }
    return reps, full_words, cert


def verify_upper_bound(full_words: list[str]) -> dict:
    # === Stage 1: Exact S(11, 5) at d = 9 pure-integer PSD dual (A_4^{GC}(11, 9, 5) <= 11) ===
    all_s11_states = [
        (r, j, t)
        for r in range(min(S11_W, S11_W2) + 1)
        for j in range(S11_W - r + 1)
        for t in range(S11_W2 - r + 1)
    ]
    adm_s11_states = [s for s in all_s11_states if 2 * s[0] + s[1] + s[2] >= D]
    assert len(all_s11_states) == 112
    assert len(adm_s11_states) == 31

    for (a, b, ell), weight in S11_PSD_MODES:
        assert weight > 0
        assert not (a == 0 and b == 0 and ell == 0)

    # Verify exact algebraic identity F(r, j, t) == 181 - 22*(2r + j + t) on ALL 147 states!
    for r, j, t in all_s11_states:
        f_val = sum(
            weight * psd_kernel(S11_W, S11_W2, a, b, ell, r, j, t)
            for (a, b, ell), weight in S11_PSD_MODES
        )
        assert f_val == 181 - 22 * (2 * r + j + t)

    f0 = sum(
        weight * psd_kernel(S11_W, S11_W2, a, b, ell, 0, 0, 0)
        for (a, b, ell), weight in S11_PSD_MODES
    )
    f_max = max(
        sum(
            weight * psd_kernel(S11_W, S11_W2, a, b, ell, r, j, t)
            for (a, b, ell), weight in S11_PSD_MODES
        )
        for r, j, t in adm_s11_states
    )
    assert f0 == 181
    assert f_max == -17
    neg_f_max = -f_max
    assert neg_f_max > 0
    # For any S(11, 5) code of size m at d >= 9:
    #   0 <= sum_{x, y} F(x, y) <= m * F(0, 0, 0) + m * (m - 1) * F_max
    #   ==> (m - 1) * (-F_max) <= F(0, 0, 0)  ==>  m <= 1 + F(0, 0, 0) // (-F_max).
    s11_ub = 1 + (f0 // neg_f_max)
    assert s11_ub == 11
    assert (s11_ub + 1 - 1) * neg_f_max > f0  # 11 * 17 = 187 > 181 refutes m = 12!

    # Cross-check identical elementary integer Cauchy-Schwarz bound: 17 * m <= 198!
    cs_lhs_coeff = (2 * S11_W * S11_W - 2 * S11_N * S11_W + S11_N * S11_N) - 2 * S11_N * (S11_N - D)
    cs_rhs = 2 * S11_N * S11_N - 2 * S11_N * (S11_N - D)
    assert cs_lhs_coeff == 17
    assert cs_rhs == 198
    assert cs_rhs // cs_lhs_coeff == 11
    assert cs_lhs_coeff * 12 > cs_rhs

    # Empirically verify nonnegativity of the 3 S(11, 5) PSD modes on every punctured GC subcode of our witness!
    subcodes_checked = 0
    for pos in range(N):
        for sym in ("C", "G"):
            sub = [w[:pos] + w[pos + 1 :] for w in full_words if w[pos] == sym]
            assert len(sub) <= s11_ub
            subcodes_checked += 1
            for (a, b, ell), _ in S11_PSD_MODES:
                s_val = 0
                for x in sub:
                    for y in sub:
                        r = sum(1 for cx, cy in zip(x, y) if (cx in GC_SET) and (cy not in GC_SET))
                        j = sum(1 for cx, cy in zip(x, y) if (cx in GC_SET) and (cy in GC_SET) and cx != cy)
                        t = sum(1 for cx, cy in zip(x, y) if (cx not in GC_SET) and (cy not in GC_SET) and cx != cy)
                        s_val += psd_kernel(S11_W, S11_W2, a, b, ell, r, j, t)
                assert s_val >= 0
    assert subcodes_checked == 2 * N

    # === Stage 2: 1-step Johnson bound + exact column-multiplicity rigidity at m = 44 ===
    # Since A_4^{GC}(11, 9, 6) = A_4^{GC}(11, 9, 5) <= 11 by GC <-> AT bijection (A<->C, T<->G):
    #   W * m <= 2 * N * s11_ub  ==>  6 * m <= 24 * 11 = 264  ==>  m <= 44.
    gc_ub = (2 * N * s11_ub) // W
    assert gc_ub == 44
    assert W * gc_ub == 2 * N * s11_ub  # EXACT equality forces every c_{i, a} == 11!
    m_refute = gc_ub
    rc_halving_ub = gc_ub // 2
    assert rc_halving_ub == 22

    # At m = 44, c_{i, a} = 11 for all 12 positions i and all 4 letters a -> exact T1:
    t1_exact = N * len(ALPHABET) * s11_ub * (s11_ub - 1)
    assert t1_exact == 5280

    # === Stage 3: RC Mirror-Pair Collision Obstruction refuting M = 22 (m = 44) ===
    # 3a. Verify pointwise C(a, 2) <= a for all admissible agreement counts a in {0, 1, 2, 3}.
    for a in range(N - D + 1):
        assert comb(a, 2) <= a
    # Verify self-pair tightening on even d_self in {10, 12}:
    for d_self in (10, 12):
        a_self = N - d_self
        expected_drop = 1 if d_self == 10 else 0
        assert comb(a_self, 2) == a_self - expected_drop

    # 3b. Exhaustively verify Watson-Crick mirror-pair classification over all 16 symbol pairs.
    wc_cnt = 0
    non_wc_cnt = 0
    for u in ALPHABET:
        for v in ALPHABET:
            # Under rc on a mirror pair (u, v), image is (comp(v), comp(u)).
            pair_dist = (1 if u != COMP_MAP[v] else 0) + (1 if v != COMP_MAP[u] else 0)
            if (u, v) in WC_PAIRS:
                assert pair_dist == 0
                wc_cnt += 1
            else:
                assert pair_dist == 2
                non_wc_cnt += 1
    assert wc_cnt == 4 and non_wc_cnt == 12
    num_mirror_pairs = N // 2
    num_non_mirror_pairs = comb(N, 2) - num_mirror_pairs
    assert num_mirror_pairs == 6 and num_non_mirror_pairs == 60
    # Since each non-WC mirror pair adds 2 to d_H(x, rc(x)), d_H(x, rc(x)) >= 9 forces >= 5
    # non-WC mirror pairs, hence at most 1 WC mirror pair per word!
    max_wc_per_word = (N - ((D + 1) // 2) * 2) // 2
    assert max_wc_per_word == 1
    max_w_tot = m_refute * max_wc_per_word
    assert max_w_tot == 44

    # 3c. Non-mirror 2-coordinate collision lower floor across all 60 non-mirror pairs:
    nonmir_per_pair = min_ordered_offdiag_collisions(m_refute, 16)
    assert nonmir_per_pair == 80
    lb_t2_nonmir = num_non_mirror_pairs * nonmir_per_pair
    assert lb_t2_nonmir == 4800

    # 3d. Exhaustively refute EVERY integer W_tot in {0..44} (total hits in 24 WC buckets):
    wc_buckets = num_mirror_pairs * wc_cnt
    non_wc_buckets = num_mirror_pairs * non_wc_cnt
    assert wc_buckets == 24 and non_wc_buckets == 72
    total_mirror_hits = num_mirror_pairs * m_refute
    assert total_mirror_hits == 264

    min_plain_gap = None
    min_plain_w_tot = None
    min_plain_lb_mir = None
    min_tight_gap = None
    min_tight_w_tot = None

    for w_tot in range(max_w_tot + 1):
        lb_mir_wc = min_ordered_offdiag_collisions(w_tot, wc_buckets)
        lb_mir_nonwc = min_ordered_offdiag_collisions(total_mirror_hits - w_tot, non_wc_buckets)
        lb_mir = lb_mir_wc + lb_mir_nonwc
        lb_t2 = lb_t2_nonmir + lb_mir
        plain_gap = lb_t2 - t1_exact
        tight_gap = lb_t2 - (t1_exact - w_tot)
        assert plain_gap > 0, f"Plain contradiction must hold strictly at W_tot={w_tot}"
        assert tight_gap > 0, f"Tightened contradiction must hold strictly at W_tot={w_tot}"
        if min_plain_gap is None or plain_gap < min_plain_gap:
            min_plain_gap = plain_gap
            min_plain_w_tot = w_tot
            min_plain_lb_mir = lb_mir
        if min_tight_gap is None or tight_gap < min_tight_gap:
            min_tight_gap = tight_gap
            min_tight_w_tot = w_tot

    assert min_plain_gap == 16 and min_plain_w_tot == 44 and min_plain_lb_mir == 496
    assert min_tight_gap == 60 and min_tight_w_tot == 44

    rc_ub = rc_halving_ub - 1
    assert rc_ub == UPPER_BOUND

    return {
        "method": "S(11,5)_degree1_PSD_Johnson_rigidity_plus_RC_mirror_pair_collision_obstruction",
        "s11_5_d9_bound": {
            "n": S11_N,
            "w": S11_W,
            "d": D,
            "all_states_checked": len(all_s11_states),
            "admissible_states_checked": len(adm_s11_states),
            "psd_modes": [{"mode": list(m), "weight": wt} for m, wt in S11_PSD_MODES],
            "F0": f0,
            "F_max_admissible": f_max,
            "exact_linear_identity": "F(r,j,t) == 181 - 22*(2*r + j + t)",
            "cauchy_schwarz_lhs_coeff": cs_lhs_coeff,
            "cauchy_schwarz_rhs": cs_rhs,
            "certified_A4_GC_11_9_5_ub": s11_ub,
            "witness_subcodes_psd_checked": subcodes_checked,
        },
        "johnson_rigidity_at_m44": {
            "certified_A4_GC_12_9_6_ub": gc_ub,
            "naive_rc_halving_ub": rc_halving_ub,
            "forced_column_symbol_multiplicity": s11_ub,
            "exact_T1_at_m44": t1_exact,
        },
        "rc_mirror_pair_refutation_of_M22": {
            "refuted_rc_pairs": rc_halving_ub,
            "refuted_closure_words": m_refute,
            "non_mirror_pairs": num_non_mirror_pairs,
            "mirror_pairs": num_mirror_pairs,
            "non_mirror_min_offdiag_per_pair": nonmir_per_pair,
            "non_mirror_T2_floor": lb_t2_nonmir,
            "mirror_wc_buckets": wc_buckets,
            "mirror_non_wc_buckets": non_wc_buckets,
            "max_wc_hits_checked": max_w_tot,
            "min_mirror_T2_floor": min_plain_lb_mir,
            "min_total_T2_floor": lb_t2_nonmir + min_plain_lb_mir,
            "T2_cap_plain": t1_exact,
            "min_contradiction_gap_plain": min_plain_gap,
            "min_plain_gap_at_W_tot": min_plain_w_tot,
            "min_contradiction_gap_tightened": min_tight_gap,
            "min_tight_gap_at_W_tot": min_tight_w_tot,
            "certified_A4_GC_RC_12_9_6_ub": rc_ub,
        },
    }


def main() -> None:
    _, full_words, lb_cert = verify_lower_bound()
    ub_cert = verify_upper_bound(full_words)
    assert lb_cert["rc_pairs"] == LOWER_BOUND
    assert ub_cert["rc_mirror_pair_refutation_of_M22"]["certified_A4_GC_RC_12_9_6_ub"] == UPPER_BOUND
    assert LOWER_BOUND <= UPPER_BOUND

    report = {
        "problem": "dna-codes-constant-gc-content",
        "variant": "reverse-complement",
        "parameters": {"n": N, "d": D, "w": W},
        "lower_bound_certificate": lb_cert,
        "upper_bound_certificate": ub_cert,
    }
    print(json.dumps(report, sort_keys=True, separators=(",", ":")))
    print(json.dumps({"interval": [str(LOWER_BOUND), str(UPPER_BOUND)]}))


if __name__ == "__main__":
    main()
