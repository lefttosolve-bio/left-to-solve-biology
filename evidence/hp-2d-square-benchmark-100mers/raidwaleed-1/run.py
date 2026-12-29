"""Certified exact optimality proof for the 2D HP square-lattice benchmark S85.

Problem: hp-2d-square-benchmark-100mers (target: S85, best known E = -53).
This script certifies BOTH sides of C*(S85) = 53 (equivalently E*(S85) = -53):

1. Lower bound C*(S85) >= 53 (E*(S85) <= -53):
   Explicit 84-move self-avoiding walk on Z^2 achieving 53 non-bonded H-H
   topological contacts, verified by rebuilding coordinates, checking unit steps
   and injectivity, and counting all H-H contact pairs (i, j) with j >= i + 2.

2. Upper bound C*(S85) <= 53 (E*(S85) >= -53):
   Exact discrete isoperimetric bound on Z^2 for the set S of N_H = 59 H-sites:
   - Let R and C be the sets of non-empty rows and columns of S, with |R| = r,
     |C| = c. Since S is a subset of C x R, we have r * c >= |S| = 59.
   - Each non-empty row y in R contributes at least 2 distinct horizontal
     boundary edges of S (at min x and max x in row y), and each non-empty
     column x in C contributes at least 2 distinct vertical boundary edges of S
     (at min y and max y in column x). Horizontal and vertical edges are
     disjoint, so the edge boundary satisfies |dS| >= 2*(r + c).
   - Because (r + c)^2 = (r - c)^2 + 4*r*c >= 4*59 = 236 > 225 = 15^2 and
     r + c is an integer, we have r + c >= 16, hence |dS| >= 32.
   - By the handshaking identity in the 4-regular lattice Z^2,
     2*|E(Z^2[S])| + |dS| = 4*|S| = 236, so |E(Z^2[S])| <= (236 - 32)/2 = 102.
   - By injectivity of the walk, the 49 consecutive H-H chain bonds of S85 map
     to 49 distinct edges in E(Z^2[S]), disjoint from the non-bonded H-H
     contacts. Therefore C(walk) = |E(Z^2[S])| - 49 <= 102 - 49 = 53.

All arithmetic is exact integer arithmetic; zero floating-point operations.
"""
import json

S85 = (
    "HHHHPPPPHHHHHHHHHHHHPPPPPPHHHHHHHHHHHHPPPHHHHHHHHHHHH"
    "PPPHHHHHHHHHHHHPPPHPPHHPPHHPPHPH"
)
MOVES_S85 = (
    "RDRURRDLDDLULDDRDRURRDLDLLLULUUUULLURULLDD"
    "LDRRRDDDDRDLLUULURULLDDDRDLLULURULURULURUR"
)
DELTA = {"R": (1, 0), "L": (-1, 0), "U": (0, 1), "D": (0, -1)}


def verify_walk_and_count_contacts(seq, moves):
    assert len(moves) == len(seq) - 1
    x, y = 0, 0
    coords = [(x, y)]
    occupied = {(x, y): 0}
    for step_idx, ch in enumerate(moves, start=1):
        assert ch in DELTA, f"invalid move {ch!r}"
        dx, dy = DELTA[ch]
        x, y = x + dx, y + dy
        # Verify unit L1 step
        px, py = coords[-1]
        assert abs(x - px) + abs(y - py) == 1
        # Verify self-avoidance (injectivity)
        assert (x, y) not in occupied, f"self-intersection at step {step_idx}"
        occupied[(x, y)] = step_idx
        coords.append((x, y))

    assert len(coords) == len(seq) and len(occupied) == len(seq)

    contacts = 0
    bonded_hh = 0
    for i, (cx, cy) in enumerate(coords):
        if seq[i] != "H":
            continue
        for dx, dy in DELTA.values():
            j = occupied.get((cx + dx, cy + dy))
            if j is not None and j > i and seq[j] == "H":
                if j == i + 1:
                    bonded_hh += 1
                else:
                    contacts += 1
    return coords, contacts, bonded_hh


def verify_isoperimetric_upper_bound(seq):
    n_h = seq.count("H")
    bonded_hh = sum(
        1 for i in range(len(seq) - 1) if seq[i] == "H" and seq[i + 1] == "H"
    )
    # Exact integer proof of min_{r*c >= n_h} (r + c):
    # Find largest integer s with s^2 < 4 * n_h; then r + c >= s + 1.
    s = 0
    while (s + 1) * (s + 1) < 4 * n_h:
        s += 1
    min_r_plus_c = s + 1
    assert (min_r_plus_c - 1) ** 2 < 4 * n_h <= min_r_plus_c ** 2
    # Independent exhaustive check over all positive integers r <= n_h:
    for r in range(1, n_h + 1):
        c_min = (n_h + r - 1) // r  # ceil(n_h / r)
        assert r * c_min >= n_h and r * (c_min - 1) < n_h
        assert r + c_min >= min_r_plus_c

    min_perimeter = 2 * min_r_plus_c
    # Handshaking identity: 2 * |E(Z^2[S])| + |dS| = 4 * n_h
    assert (4 * n_h - min_perimeter) % 2 == 0
    max_total_hh_edges = (4 * n_h - min_perimeter) // 2
    max_contacts = max_total_hh_edges - bonded_hh
    return {
        "n_h": n_h,
        "bonded_hh": bonded_hh,
        "min_r_plus_c": min_r_plus_c,
        "min_perimeter": min_perimeter,
        "max_total_hh_edges": max_total_hh_edges,
        "max_contacts": max_contacts,
    }


def main():
    assert len(S85) == 85
    coords, contacts, bonded_hh = verify_walk_and_count_contacts(S85, MOVES_S85)
    ub = verify_isoperimetric_upper_bound(S85)

    assert ub["n_h"] == 59
    assert bonded_hh == ub["bonded_hh"] == 49
    assert ub["min_perimeter"] == 32
    assert ub["max_total_hh_edges"] == 102
    assert contacts == 53
    assert ub["max_contacts"] == 53
    assert contacts == ub["max_contacts"]

    print(json.dumps({
        "sequence_name": "S85",
        "length": len(S85),
        "sequence": S85,
        "moves": MOVES_S85,
        "contacts_lower_bound": contacts,
        "contacts_upper_bound": ub["max_contacts"],
        "energy_optimal": -contacts,
        "proof_summary": ub,
    }))
    print(json.dumps({"interval": [str(contacts), str(ub["max_contacts"])]}))


if __name__ == "__main__":
    main()
