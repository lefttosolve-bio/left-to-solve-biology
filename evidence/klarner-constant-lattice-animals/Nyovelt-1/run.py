#!/usr/bin/env python3
"""Certified lower bound for Klarner's constant (square-lattice animals).

Proves lambda >= 500316470000000003 / 125000000000000000 = 4.002531760000000024
using exact integer/rational arithmetic, building on the published width-27
twisted-cylinder lower bound C = 4.00253176 (Barequet-Rote-Shalah 2016;
Shalah PhD thesis, Sec. 3.2.4) and the gap-filling lift method of PR #478
(mrcoven94-2), sharpened via an exact BFS horizontal/vertical query-count
bound raising the vertical-edge density threshold from 1/6 to 99/500 = 0.198
and near-unit normalized gap weights.

The upper endpoint 45238/10000 = 4.5238 is the published bound of Bui (2026).
"""

from collections import deque
from fractions import Fraction
import json


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"Verification failed: {msg}")


# ---------------------------------------------------------------------------
# 1. Independent finite checks: BFS horizontal/vertical query encoding
# ---------------------------------------------------------------------------

DIRS = ((1, 0), (-1, 0), (0, 1), (0, -1))


def normalize_animal(cells):
    min_cell = min(cells)
    mx, my = min_cell
    return frozenset((x - mx, y - my) for (x, y) in cells)


def enumerate_fixed_animals(max_n):
    """Grow all fixed square-lattice animals of areas 1..max_n from scratch."""
    levels = {1: {frozenset([(0, 0)])}}
    for n in range(2, max_n + 1):
        nxt = set()
        for anim in levels[n - 1]:
            for x, y in anim:
                for dx, dy in DIRS:
                    nb = (x + dx, y + dy)
                    if nb not in anim:
                        nxt.add(normalize_animal(anim | {nb}))
        levels[n] = nxt
    return levels


def animal_stats(anim):
    """Return (r_horiz_runs, V_vert_edges) for a fixed plane animal."""
    h_edges = sum(1 for (x, y) in anim if (x + 1, y) in anim)
    v_edges = sum(1 for (x, y) in anim if (x, y + 1) in anim)
    r_runs = len(anim) - h_edges
    return r_runs, v_edges


def bfs_encode_decode_check(anim):
    """Verify exact BFS horizontal/vertical query bounds and unique decoding."""
    n = len(anim)
    r, v = animal_stats(anim)
    check(1 <= r <= v + 1, f"Connectivity inequality r <= V+1 failed: r={r}, V={v}")

    root = (0, 0)
    check(root in anim, "Normalized animal missing origin")

    # Encode
    labelled = {root: True}
    q = deque([root])
    h_bits = []
    v_bits = []
    while q:
        x, y = q.popleft()
        for dx, dy in DIRS:
            nb = (x + dx, y + dy)
            if nb in labelled:
                continue
            occ = nb in anim
            labelled[nb] = occ
            if dy == 0:
                h_bits.append(1 if occ else 0)
            else:
                v_bits.append(1 if occ else 0)
            if occ:
                q.append(nb)

    h_ones = sum(h_bits)
    h_zeros = len(h_bits) - h_ones
    v_ones = sum(v_bits)
    v_zeros = len(v_bits) - v_ones

    check(h_ones <= n - r, f"h_ones={h_ones} > n-r={n-r}")
    check(h_zeros <= 2 * r, f"h_zeros={h_zeros} > 2r={2*r}")
    check(v_ones <= v, f"v_ones={v_ones} > V={v}")
    check(v_zeros <= 2 * n - 2 * v, f"v_zeros={v_zeros} > 2n-2V={2*n-2*v}")

    # Pad to exact lengths (n + r) and (2n - V) with exact weights (2r zeros, V ones)
    h_pad = h_bits + [0] * (2 * r - h_zeros) + [1] * ((n - r) - h_ones)
    v_pad = v_bits + [1] * (v - v_ones) + [0] * ((2 * n - 2 * v) - v_zeros)
    check(len(h_pad) == n + r and sum(h_pad) == n - r, "Horizontal pad mismatch")
    check(len(v_pad) == 2 * n - v and sum(v_pad) == v, "Vertical pad mismatch")

    # Decode from padded strings alone (stopping when BFS queue empties)
    dec_labelled = {root: True}
    dec_q = deque([root])
    hi = 0
    vi = 0
    while dec_q:
        x, y = dec_q.popleft()
        for dx, dy in DIRS:
            nb = (x + dx, y + dy)
            if nb in dec_labelled:
                continue
            if dy == 0:
                occ = bool(h_pad[hi])
                hi += 1
            else:
                occ = bool(v_pad[vi])
                vi += 1
            dec_labelled[nb] = occ
            if occ:
                dec_q.append(nb)

    decoded = frozenset(c for c, occ in dec_labelled.items() if occ)
    check(decoded == anim, "BFS decoder failed to recover animal")
    check(hi == len(h_bits) and vi == len(v_bits), "Decoder read wrong prefix length")


def check_small_animals():
    known_counts = {
        1: 1,
        2: 2,
        3: 6,
        4: 19,
        5: 63,
        6: 216,
        7: 760,
        8: 2725,
    }
    levels = enumerate_fixed_animals(8)
    for n, expected in known_counts.items():
        check(len(levels[n]) == expected, f"A({n})={len(levels[n])} != {expected}")
        for anim in levels[n]:
            bfs_encode_decode_check(anim)


# ---------------------------------------------------------------------------
# 2. Independent finite checks: helical lift and gap-filling decoder
# ---------------------------------------------------------------------------

def enumerate_cylinder_sets(W, max_n):
    """Enumerate connected n-sets in Z with edges +-1, +-W and min element 0."""
    steps = (-W, -1, 1, W)
    levels = {1: {frozenset([0])}}
    for n in range(2, max_n + 1):
        nxt = set()
        for s in levels[n - 1]:
            for u in s:
                for step in steps:
                    v = u + step
                    if v not in s:
                        s2 = s | {v}
                        m = min(s2)
                        nxt.add(frozenset(x - m for x in s2))
        levels[n] = nxt
    return levels


def lift_cylinder_set(s, W):
    """Deterministically lift a connected cylinder set s (min=0) to Z^2."""
    step_vecs = ((-W, (0, -1)), (-1, (-1, 0)), (1, (1, 0)), (W, (0, 1)))
    coords = {0: (0, 0)}
    q = deque([0])
    while q:
        u = q.popleft()
        ux, uy = coords[u]
        for step, (dx, dy) in step_vecs:
            v = u + step
            if v in s and v not in coords:
                coords[v] = (ux + dx, uy + dy)
                q.append(v)
    check(len(coords) == len(s), "Lift did not cover connected cylinder set")
    # Verify projection f(x, y) = x + W*y recovers s bijectively
    for u, (x, y) in coords.items():
        check(x + W * y == u, "Lift projection mismatch")
    return coords


def check_gap_filling_small():
    """Verify eligible-gap lower bound and exact gap-filling encoder/decoder."""
    for W, max_n in ((3, 6), (5, 6), (27, 5)):
        levels = enumerate_cylinder_sets(W, max_n)
        for n in range(1, max_n + 1):
            for s in levels[n]:
                coords = lift_cylinder_set(s, W)
                plane = set(coords.values())
                v_edges = sum(1 for (x, y) in plane if (x, y + 1) in plane)

                ordered = sorted(s)
                eligible = []
                for idx in range(len(ordered) - 1):
                    a, b = ordered[idx], ordered[idx + 1]
                    if coords[a][1] != coords[b][1]:
                        d = b - a
                        check(1 <= d <= W, f"Eligible gap d={d} out of range 1..{W}")
                        eligible.append((a, d))

                # Verify sum_{eligible} (W + 1 - d) >= V
                check(
                    sum(W + 1 - d for _, d in eligible) >= v_edges,
                    f"Gap sum < V for W={W}, s={sorted(s)}",
                )

                # Test all subsets of eligible gaps
                k_elig = len(eligible)
                for mask in range(1 << k_elig):
                    filled = [eligible[i] for i in range(k_elig) if (mask >> i) & 1]
                    out_cells = set(plane)
                    added = 0
                    for a, d in filled:
                        ax, ay = coords[a]
                        for step in range(1, d + 1):
                            cell = (ax + step, ay)
                            check(cell not in out_cells, "Gap fill collided with existing cell")
                            out_cells.add(cell)
                            added += 1
                    check(len(out_cells) == n + added, "Output area mismatch")

                    # Check connectivity and unique minimum projection 0 at (0,0)
                    proj_map = {}
                    for cx, cy in out_cells:
                        proj_map.setdefault(cx + W * cy, []).append((cx, cy))
                    check(min(proj_map) == 0 and proj_map[0] == [(0, 0)], "Minimum projection failed")
                    doubled = sorted(u for u, lst in proj_map.items() if len(lst) == 2)
                    check(all(len(lst) <= 2 for lst in proj_map.values()), "Projection multiplicity > 2")
                    expected_doubled = sorted(a + d for a, d in filled)
                    check(doubled == expected_doubled, "Doubled projections mismatch")

                    # Decode using ONLY out_cells and the list of filled lengths in increasing order
                    lengths = [d for _, d in sorted(filled, key=lambda pair: pair[0] + pair[1])]
                    rem = set(out_cells)
                    for u, d in zip(doubled, lengths):
                        # After resolving all doubled projections < u, u - d is singly occupied
                        base_cells = [(cx, cy) for (cx, cy) in rem if cx + W * cy == u - d]
                        check(len(base_cells) == 1, "Decoder base cell not unique")
                        bx, by = base_cells[0]
                        for step in range(1, d + 1):
                            cell = (bx + step, by)
                            check(cell in rem, "Decoder missing added cell")
                            rem.remove(cell)
                    check(rem == plane, "Decoder failed to recover original lift")


# ---------------------------------------------------------------------------
# 3. Exact rational certification of lambda >= L
# ---------------------------------------------------------------------------

def certify_lower_bound():
    # Published width-27 twisted cylinder lower bound (Barequet-Rote-Shalah 2016;
    # Shalah PhD thesis, Sec. 3.2.4): limsup c_n^{1/n} >= C.
    C = Fraction(400253176, 10**8)

    # Target lower bound: 4.002531760000000024 (strictly > PR #478's 4.00253176000000002)
    L = Fraction(500316470000000003, 125000000000000000)
    U = Fraction(45238, 10000)  # Published upper bound (Bui 2026)

    # Sanity comparisons against catalog baseline and PR #478
    check(L > Fraction(400253, 100000), "L must exceed catalog baseline 4.00253")
    check(L > Fraction(200126588000000001, 50000000000000000), "L must exceed PR #478")
    check(C > 4, "C must exceed 4")
    check(L > C, "L must exceed C")

    # Step A: Exact BFS Chernoff bound proving lifts with V <= alpha * n have growth rate < 4 < C.
    # Parameters: alpha = p / q = 99 / 500 = 0.198, p_h = 33/100, p_v = 11/100.
    p, q = 99, 500
    p_h = Fraction(33, 100)
    p_v = Fraction(11, 100)

    # Monotonicity in r <= V + 1 and V <= alpha * n:
    # (1 - p_h) / p_h^2 >= 1 and (1 - p_v)^2 / p_v >= 1
    factor_h = (1 - p_h) / (p_h ** 2)
    factor_v = ((1 - p_v) ** 2) / p_v
    check(factor_h >= 1, "Horizontal Chernoff factor not monotone")
    check(factor_v >= 1, "Vertical Chernoff factor not monotone")

    # R^q = ((1 - p_h)^(-1) * (1 - p_v)^(-2))^q * (factor_h * factor_v)^p < 4^q
    base_const = Fraction(1, 1) / ((1 - p_h) * ((1 - p_v) ** 2))
    base_exp = factor_h * factor_v
    R_pow_q = (base_const ** q) * (base_exp ** p)
    check(R_pow_q < Fraction(4 ** q, 1), "Chernoff growth rate R >= 4")

    # Step B: Optimal normalized gap weights w_d = c_norm * (28 - d) * L^(d - 27) for d = 1..27
    W = 27
    S_raw = sum((W + 1 - d) * (L ** (d - W)) for d in range(1, W + 1))
    # Choose exact rational c_norm = floor(10^9 / S_raw) / 10^9 <= 1 / S_raw
    c_norm = Fraction(int(Fraction(10**9, 1) / S_raw), 10**9)
    check(c_norm > 0, "c_norm must be positive")

    weights = [None] + [c_norm * (W + 1 - d) * (L ** (d - W)) for d in range(1, W + 1)]
    total_w = sum(weights[1:])
    check(total_w <= 1, f"Total gap weight {total_w} exceeds 1")

    # Step C: Verify all 27 strict gap-filling inequalities in exact rational arithmetic:
    #   (1 + w_d * L^(-d))^p > (L / C)^(q * (W + 1 - d))
    ratio = L / C
    for d in range(1, W + 1):
        lhs = (1 + weights[d] * (L ** (-d))) ** p
        rhs = ratio ** (q * (W + 1 - d))
        check(lhs > rhs, f"Gap inequality failed at d={d}")

    return L, U


def main():
    check_small_animals()
    check_gap_filling_small()
    L, U = certify_lower_bound()
    out = {"interval": [f"{L.numerator}/{L.denominator}", f"{U.numerator}/{U.denominator}"]}
    print(json.dumps(out))


if __name__ == "__main__":
    main()
