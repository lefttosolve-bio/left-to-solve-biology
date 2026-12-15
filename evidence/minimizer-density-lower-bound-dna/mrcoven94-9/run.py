"""Exact DNA forward selector and exhaustive certificate for (w, k) = (7, 1)."""

if not __debug__:
    raise SystemExit(1)

import json
from fractions import Fraction
from itertools import product

DNA = "ACGT"
W, K = 7, 1
N = W + K

# Default offset indexed by the minimum mask, most significant bit first.
# Index 0 is padding.
DEFAULT = (
    "0655445633564455222244563333445411111111335344552222222233334453"
    "0650405630004450222244563333445411111111311144512222225233334452"
)

# For each candidate i, compare the letters following minima at i and i+2.
CANDIDATES = {
    0b0001010: (3,),
    0b0010101: (2,),
    0b0101010: (1, 3),
    0b0101011: (1,),
    0b1010101: (0, 2),
}


def f(window):
    """Return a zero-based offset using only this seven-letter window."""
    assert len(window) == W
    least = min(window)
    mask = 0
    for letter in window:
        mask = 2 * mask + (letter == least)
    for i in CANDIDATES.get(mask, ()):
        if window[i + 1] < window[i + 3]:
            return i
    return int(DEFAULT[mask])


def necklace_counts():
    """Count rotation classes independently by subtracting shorter periods."""
    words = {}
    classes = {}
    for p in range(1, N + 1):
        if N % p == 0:
            words[p] = 4**p - sum(words[d] for d in words if p % d == 0)
            classes[p], remainder = divmod(words[p], p)
            assert remainder == 0
    assert sum(words.values()) == 4**N
    return classes


def verify():
    assert (W, K, N) == (7, 1, 8)
    assert len(DEFAULT) == 2**W
    offsets = {}
    for letters in product(DNA, repeat=W):
        window = "".join(letters)
        x = f(window)
        assert 0 <= x < W and window[x] == min(window)
        offsets[window] = x
    assert len(offsets) == 4**W

    classes = necklace_counts()
    bound = sum(count * ((p + W - 1) // W) for p, count in classes.items())
    observed = dict.fromkeys(classes, 0)
    seen = set()
    charged = 0
    for letters in product(DNA, repeat=N):
        start = "".join(letters)
        if start in seen:
            continue
        context = start
        period = cost = advance = 0
        while context not in seen:
            seen.add(context)
            x = offsets[context[:-1]]
            y = offsets[context[1:]]
            jump = 1 + y - x
            assert 0 <= jump <= W
            advance += jump
            cost += jump > 0
            period += 1
            context = context[1:] + context[0]
        assert context == start and period in classes
        assert advance == period
        assert cost == (period + W - 1) // W
        observed[period] += 1
        charged += cost

    assert observed == classes == {1: 4, 2: 6, 4: 60, 8: 8160}
    assert len(seen) == 4**N == 65536
    excess = charged - bound
    assert excess == 0 and bound == 16390
    density = Fraction(charged, len(seen))
    assert density == Fraction(8195, 32768)
    print("w", W, "k", K, "contexts", len(seen), "charged", charged,
          "bound", bound, "excess", excess)
    print(json.dumps({"interval": [str(density), str(density)]}))


if __name__ == "__main__":
    verify()
