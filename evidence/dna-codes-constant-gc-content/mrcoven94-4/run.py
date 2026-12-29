"""Ordinary constant-GC codes: 24 <= A_4^GC(18, 14, 9) <= 28."""
import json
from collections import Counter
from itertools import combinations
from math import comb

if not __debug__:
    raise SystemExit(1)

N, D, W = 18, 14, 9
BASES = "ACGT"
COMP = dict(zip(BASES, "TGCA"))
SEEDS = ("TGGCGCTTACTTGTGCAT", "CCGAGAATGCAAAGCTTC")


def shift(x):
    # Rotate the two blocks separately. Complement only the wrapped tail letter.
    return x[1:12] + x[0] + x[13:] + COMP[x[12]]


def witness():
    words = []
    for seed in SEEDS:
        x = seed
        for _ in range(12):
            words.append(x)
            x = shift(x)
        assert x == seed
    assert len(set(words)) == len(words) == 24
    for x in words:
        assert len(x) == N and set(x) <= set(BASES)
        assert sum(a in "GC" for a in x) == W

    distances = Counter(
        sum(a != b for a, b in zip(x, y))
        for x, y in combinations(words, 2)
    )
    assert min(distances) >= D and distances == {14: 264, 16: 12}
    assert all(Counter(col) == dict.fromkeys(BASES, 6) for col in zip(*words))
    # Any additional word agrees six times per column across these rows.
    assert N * 6 > len(words) * (N - D)
    return words


def column_bound(m):
    # A column contributes one agreement for each equal unordered pair.
    costs = {}
    for a in range(m + 1):
        for c in range(m - a + 1):
            for g in range(m - a - c + 1):
                h = (a, c, g, m - a - c - g)
                costs[h] = sum(comb(t, 2) for t in h)
    assert len(costs) == comb(m + 3, 3)
    least = min(costs.values())
    tight = {tuple(sorted(h)) for h, v in costs.items() if v == least}
    return N * least, comb(m, 2) * (N - D), tight


def upper_bound():
    lower, cap, tight = column_bound(29)
    assert tight == {(7, 7, 7, 8)}
    assert lower == 1638 > 1624 == cap

    # Equality at 28 forces every pair to have distance exactly D.
    assert column_bound(28) == (1512, 1512, {(7, 7, 7, 7)})

    # At 27, append the unique deficient letter of each column.
    assert column_bound(27) == (1404, 1404, {(6, 7, 7, 7)})
    assert 2 * 7 * N - 27 * W == W
    # Each row agrees with this extension in exactly t positions.
    possible = [t for t in range(N + 1)
                if 5 * t + 6 * (N - t) == 26 * (N - D)]
    assert possible == [N - D]
    return 28


def symmetry_bound():
    # Track source positions and complement flags under powers of shift.
    assert all(COMP[a] != a and COMP[COMP[a]] == a
               and (a in "GC") == (COMP[a] in "GC") for a in BASES)
    identity = [(i, 0) for i in range(N)]
    powers = [identity]
    for k in range(1, 13):
        p = powers[-1]
        i, flag = p[12]
        powers.append(p[1:12] + p[:1] + p[13:] + [(i, flag ^ 1)])
    assert powers[12] == identity
    assert all(powers[6][i] == (i, 1) for i in range(12, N))
    periods = [k for k in range(1, 13) if 12 % k == 0 and 6 % k != 0]
    assert periods == [4, 12]
    assert [m for m in range(25, 29) if m % 4 == 0] == [28]
    assert 28 % 12 != 0  # A 28-word invariant set needs a 4-cycle of words.

    # In a pair fixed by shift^4, disagreement is constant on each triple.
    perm = [i for i, flag in powers[4]]
    assert sorted(perm) == list(range(N))
    for i, j in enumerate(perm):
        assert i != j and perm[perm[j]] == i
    assert D % 3 != 0  # Contradicts equidistance at 28.


if __name__ == "__main__":
    code = witness()
    upper = upper_bound()
    symmetry_bound()
    print(json.dumps({"table": "GC", "n": N, "d": D, "w": W, "words": code}))
    print(json.dumps({"interval": [str(len(code)), str(upper)]}))
