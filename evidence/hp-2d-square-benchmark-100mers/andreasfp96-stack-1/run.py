"""Certified optimality proof for S85 in hp-2d-square-benchmark-100mers.

Proves in exact integer arithmetic that the maximum number of non-bonded H-H
contacts for S85 on Z^2 is C_max(S85) = 53 (minimum energy E_min(S85) = -53):
  1. Upper bound C <= 53: Any set S of m = 59 vertices in Z^2 with w occupied columns
     and h occupied rows satisfies w * h >= m, hence w + h >= 16 (since 15^2 = 225 < 4*59 = 236).
     Row-by-row and column-by-column edge counting gives at most (m - h) + (m - w)
     <= 2*m - 16 = 102 induced edges. Since any valid fold is injective, the 49
     bonded H-H pairs occupy 49 distinct induced edges disjoint from non-bonded
     contacts, leaving at most 102 - 49 = 53 non-bonded H-H contacts.
  2. Lower bound C >= 53: Exhibits and verifies an explicit 85-residue
     self-avoiding fold of S85 achieving C = 53 non-bonded H-H contacts.

Prints the target sequence, explicit move string, and verification details,
and prints {"interval": ["53", "53"]} on its last non-empty line.
"""
import json
from fractions import Fraction

TARGET = "S85"
S85 = "HHHHPPPPHHHHHHHHHHHHPPPPPPHHHHHHHHHHHHPPPHHHHHHHHHHHHPPPHHHHHHHHHHHHPPPHPPHHPPHHPPHPH"
MOVES = "RUURULLDDLDLLURURULURULLDDDLDDDRRRRRDRDDLULULLLDRRDRDLLULLUULUUUUURULLDLDRDLDRDLDRDR"

STEPS = {"R": (1, 0), "L": (-1, 0), "U": (0, 1), "D": (0, -1)}


def prove_upper_bound(seq):
    """Return exact integer upper bound on non-bonded H-H contacts for seq."""
    n = len(seq)
    m = sum(1 for ch in seq if ch == "H")
    bonded_hh = sum(1 for i in range(n - 1) if seq[i] == "H" and seq[i + 1] == "H")

    # For any non-empty finite S subset Z^2 of size m with w occupied columns and h occupied rows,
    # S subset X x Y implies w * h >= m.
    # For each w in 1..m, the minimum possible h is ceil(m / w).
    min_w_plus_h = min(w + (m + w - 1) // w for w in range(1, m + 1))

    # Cross-check with AM-GM inequality in exact integer arithmetic:
    # (w + h)^2 >= 4 * w * h >= 4 * m.
    assert (min_w_plus_h - 1) ** 2 < 4 * m <= min_w_plus_h ** 2

    max_induced_edges = 2 * m - min_w_plus_h
    upper_contacts = max_induced_edges - bonded_hh
    return m, bonded_hh, min_w_plus_h, max_induced_edges, upper_contacts


def verify_fold(seq, moves):
    """Verify self-avoidance of moves and return exact non-bonded H-H contact count."""
    assert len(moves) == len(seq) - 1, "move string length mismatch"
    coords = [(0, 0)]
    for mv in moves:
        assert mv in STEPS, f"invalid move {mv!r}"
        dx, dy = STEPS[mv]
        x, y = coords[-1]
        coords.append((x + dx, y + dy))

    assert len(coords) == len(seq)
    assert len(set(coords)) == len(seq), "fold is not self-avoiding"
    for i in range(len(coords) - 1):
        d = abs(coords[i][0] - coords[i + 1][0]) + abs(coords[i][1] - coords[i + 1][1])
        assert d == 1, "consecutive residues are not lattice neighbors"

    n = len(seq)
    contacts = 0
    for i in range(n):
        if seq[i] != "H":
            continue
        xi, yi = coords[i]
        for j in range(i + 2, n):
            if seq[j] != "H":
                continue
            xj, yj = coords[j]
            if abs(xi - xj) + abs(yi - yj) == 1:
                contacts += 1
    return contacts


def enclosure():
    m, bonded_hh, min_wh, max_edges, upper = prove_upper_bound(S85)
    lower = verify_fold(S85, MOVES)
    assert lower <= upper, "inconsistent bounds"
    assert lower == 53 and upper == 53, f"expected exact 53, got [{lower}, {upper}]"
    print(f"Target: {TARGET} (length {len(S85)}, H={m}, bonded_HH={bonded_hh})")
    print(f"Upper bound: min(w+h)={min_wh}, E_max={max_edges}, C <= {upper} (E >= -{upper})")
    print(f"Fold ({len(MOVES)} moves): {MOVES}")
    print(f"Verified fold: self-avoiding=True, C = {lower} (E = -{lower})")
    return Fraction(lower), Fraction(upper)


lo, hi = enclosure()
print(json.dumps({"interval": [str(lo), str(hi)]}))
