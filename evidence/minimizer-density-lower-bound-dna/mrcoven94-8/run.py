"""Exact forward sampling certificate for DNA with (w, k) = (8, 1)."""

if not __debug__:
    raise SystemExit(1)

import json
from fractions import Fraction
from itertools import product

W, K = 8, 1
N = W + K
DNA = "ACGT"

# Offset by minimum mask. Index zero is unused.
TABLE = bytes(map(int, (
    "0766556544645567333355634464556622222222446455223333556344645567"
    "1111111141111111333355334464511122222222444455223333553344645566"
    "0060500044600060330300004000506022222222446452223333556344600067"
    "1111511111111111333353334464511122222222444452223333553344445567"
)))

# Mask -> (first block start, block length, offset if first < second).
# The second block starts three positions after the first.
EXCEPTIONS = {
    0b00100100: (3, 2, 5),
    0b01001001: (2, 2, 4),
    0b10010010: (1, 2, 3),
    0b00110110: (4, 1, 3),
    0b01101101: (3, 1, 2),
    0b10110110: (4, 1, 3),
    0b11011011: (2, 1, 1),
}


def f(window):
    """Select a zero-based offset in an eight-letter DNA window."""
    assert len(window) == W
    least = min(window)
    mask = 0
    for base in window:
        mask = 2 * mask + (base == least)
    if mask in EXCEPTIONS:
        i, size, alternate = EXCEPTIONS[mask]
        j = i + 3
        if window[i:i + size] < window[j:j + size]:
            return alternate
    return TABLE[mask]


def necklace_counts():
    """Count classes by least period, independently of the selector."""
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
    assert (W, K, N) == (8, 1, 9)
    assert len(TABLE) == 1 << W
    offsets = bytearray()
    for window in product(DNA, repeat=W):
        x = f(window)
        assert 0 <= x < W and window[x] == min(window)
        offsets.append(x)
    assert len(offsets) == 4**W

    classes = necklace_counts()
    bound = sum(count * ((p + W - 1) // W) for p, count in classes.items())
    observed = {p: 0 for p in classes}
    seen = bytearray(4**N)
    total = charged = 0
    for start in range(4**N):
        if seen[start]:
            continue
        c = start
        period = cost = advance = 0
        while not seen[c]:
            seen[c] = 1
            # Base-four digits are in A,C,G,T order, first digit highest.
            prefix = c // 4
            first, suffix = divmod(c, 4**W)
            jump = 1 + offsets[suffix] - offsets[prefix]
            assert 0 <= jump <= W
            advance += jump
            cost += jump > 0
            period += 1
            c = 4 * suffix + first
        assert c == start and period in classes
        assert advance == period
        assert cost == (period + W - 1) // W
        observed[period] += 1
        total += period
        charged += cost

    assert observed == classes == {1: 4, 3: 20, 9: 29120}
    assert total == 4**N and all(seen)
    excess = charged - bound
    assert excess == 0 and bound == 58264
    density = str(Fraction(charged, total))
    print("w", W, "k", K, "contexts", total, "charged", charged,
          "bound", bound, "excess", excess)
    print(json.dumps({"interval": [density, density]}))


if __name__ == "__main__":
    verify()
