"""Exact certificate for A_4^{GC,RC}(14, 11, 7) = 9."""
import json
from collections import Counter
from itertools import combinations, product
from math import comb

if not __debug__:
    raise SystemExit("Verification requires assertions. Remove -O or -OO.")

N, D, W = 14, 11, 7
BASES = "ACGT"
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}
WORDS = (
    "ATGAGCTTGGATGG",
    "CGACACCTTTAGTC",
    "GGCGGTTATTTCGA",
    "TTTTTGGCGTTGGC",
    "TGGTGAGTCAGCTT",
    "TACCTCCAAGGAGT",
    "GTACTTGACCCTTG",
    "CTGGCTGGATAACT",
    "CCTGTACTCGTTCA",
)


def rc(x):
    return "".join(COMP[a] for a in reversed(x))


def distance(x, y):
    assert len(x) == len(y) == N
    return sum(a != b for a, b in zip(x, y))


def witness():
    assert len(set(WORDS)) == len(WORDS) == 9
    for x in WORDS:
        assert len(x) == N and set(x) <= set(BASES)
        assert sum(a in "CG" for a in x) == W
        assert rc(rc(x)) == x

    direct = Counter(distance(x, y) for x, y in combinations(WORDS, 2))
    crossed = Counter(distance(x, rc(y)) for x, y in product(WORDS, repeat=2))
    diagonal = Counter(distance(x, rc(x)) for x in WORDS)
    assert min(direct) >= D and min(crossed) >= D
    assert direct == {11: 36}
    assert crossed == {11: 72, 12: 8, 14: 1}
    assert diagonal == {12: 8, 14: 1}

    doubled = WORDS + tuple(map(rc, WORDS))
    assert len(set(doubled)) == 18
    assert Counter(distance(x, y) for x, y in combinations(doubled, 2)) == {
        11: 144, 12: 8, 14: 1
    }


def histograms(total):
    for a in range(total + 1):
        for c in range(total - a + 1):
            for g in range(total - a - c + 1):
                yield a, c, g, total - a - c - g


def exclude_ten():
    # Select ten rows and adjoin their RC images. D > 0 ensures disjointness.
    m = len(WORDS) + 1
    assert m == 10 and D > 0 and N % 2 == 0
    half = N // 2
    assert sorted(COMP.values()) == list(BASES)
    for a, b in product(BASES, repeat=2):
        assert COMP[COMP[a]] == a
        assert (a == b) == (COMP[a] == COMP[b])

    # A mirrored pair (a,b) contributes either zero or two mate agreements.
    local = {(a == COMP[b]) + (b == COMP[a]) for a, b in product(BASES, repeat=2)}
    assert local == {0, 2}
    totals = {0}
    for _ in range(half):
        totals = {s + t for s in totals for t in local}
    cap = N - D
    mate_cap = max(s for s in totals if s <= cap)
    assert (cap, mate_cap) == (3, 2)
    pair_bound = m * mate_cap + (comb(2 * m, 2) - m) * cap

    # Column LP dual. Check every inequality and every equality case.
    costs = {h: sum(comb(k, 2) for k in h) for h in histograms(2 * m)}
    assert len(costs) == comb(2 * m + 3, 3) == 1771
    minimum = min(costs.values())
    tight = {h for h, cost in costs.items() if cost == minimum}
    assert tight == {(5, 5, 5, 5)}
    assert N * minimum == pair_bound == 560
    # Thus all columns minimize and every pair attains its own cap.

    # For two rows with mirrored letters (a,b) and (c,d), verify the
    # contribution to the dot product of their signed incidence vectors.
    for a, b, c, d in product(BASES, repeat=4):
        dot = sum(
            ((a == t) - (COMP[b] == t)) * ((c == t) - (COMP[d] == t))
            for t in BASES
        )
        direct = (a == c) + (b == d)
        crossed = (a == COMP[d]) + (b == COMP[c])
        assert dot == direct - crossed

    # First expansion of ||sum_i V_i||^2, over ordered row pairs.
    norm2 = m * (N - mate_cap) + m * (m - 1) * (cap - cap)
    assert norm2 == 120 and norm2 % 8 == 0

    # Second expansion, over all (left position, letter) entries.
    # Each letter's five occurrences split between originals and images.
    (balanced,) = tight
    residues = {0}
    for _ in range(half):
        for count in balanced:
            squares = {(k - (count - k)) ** 2 % 8 for k in range(count + 1)}
            assert squares == {1}
            residues = {(s + t) % 8 for s in residues for t in squares}
    assert residues == {4} and norm2 % 8 not in residues


if __name__ == "__main__":
    witness()
    exclude_ten()
    print(json.dumps({"table": "GC,RC", "n": N, "d": D, "w": W, "words": WORDS}))
    print(json.dumps({"interval": [str(len(WORDS))] * 2}))
