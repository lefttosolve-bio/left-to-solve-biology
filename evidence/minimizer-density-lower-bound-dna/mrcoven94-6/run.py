"""An optimal forward selector on ten DNA bases and its exact certificate."""

if not __debug__:
    raise SystemExit(1)

import json
from fractions import Fraction
from itertools import product

W, K = 10, 1
N = W + K
DNA = "ACGT"

# One decimal offset per minimum mask, with unused entry 0.
TABLE = tuple(map(int, (
    "9988778966667788555575896666778944444444664477885555555566667788"
    "3333338333337389555573836666778944444444444444445555555566667787"
    "2222728962227782222272896662778944444444662277825555555566667788"
    "3333338333337333333333336663778944444444444444445555555566667766"
    "1181718166117788551111816666778111114111661177885555551166667788"
    "3333338333337383555571816666778144444444444474845555555566667787"
    "2222728262227782222272226622778242224222622272825555552266667788"
    "3333338333337383333333336333773344444444444444445555555566667555"
    "0980778966007780555575896666778944440400600077805555555566667780"
    "3300038033007080555500006666778944444444444470805555555566667787"
    "2222728962227782222272896662778944444444660077805555555566667780"
    "3333338333337383333333336663778944444444444444845555555566667766"
    "1181718166117781551111816666778141114111661171115555511166667781"
    "3311138133117181555571116661778144444444444471115555555566667787"
    "2222728262227782222272226622778242224222622222825552552266662282"
    "3333338333337383333333336333733344444444444444445555555566667784"
)))


def f(window):
    """Select one position (0 to 9) in a ten-letter DNA string."""
    assert len(window) == W
    least = min(window)
    mask = 0
    for letter in window:
        mask = 2 * mask + (letter == least)
    return TABLE[mask]


def rotation_check():
    """Check every nonempty circular minimum mask independently."""
    used = set()
    total = charged = 0
    for start in range(1, 1 << N):
        if start in used:
            continue
        bits = format(start, '011b')
        count = cost = 0
        while int(bits, 2) not in used:
            used.add(int(bits, 2))
            left, right = int(bits[:-1], 2), int(bits[1:], 2)
            # An empty restriction recalculates its minimum independently.
            xs = (TABLE[left],) if left else range(W)
            ys = (TABLE[right],) if right else range(W)
            jumps = {1 + y - x for x in xs for y in ys}
            assert 0 <= min(jumps) <= max(jumps) <= W
            assert 0 not in jumps or jumps == {0}
            count += 1
            cost += 0 not in jumps
            bits = bits[1:] + bits[:1]
        assert int(bits, 2) == start
        assert (count, cost) == ((1, 1) if start == (1 << N) - 1 else (N, 2))
        multiplicity = sum(b ** bits.count('0') for b in range(4))
        total += count * multiplicity
        charged += cost * multiplicity
    assert len(used) == (1 << N) - 1
    return total, charged


def dna_count():
    """Tabulate f on all windows, then visit each DNA context exactly once."""
    offsets = bytes(f(''.join(word)) for word in product(DNA, repeat=W))
    assert len(offsets) == 4**W
    keep = 4**(W - 1)
    total = charged = 0
    for prefix, x in enumerate(offsets):
        base = (prefix % keep) * 4
        for y in offsets[base:base + 4]:
            jump = 1 + y - x
            assert 0 <= jump <= W
            total += 1
            charged += jump > 0
    return total, charged


def verify():
    assert W >= 3 and K % W == 1 and N == 11
    assert len(TABLE) == 1 << W and all(0 <= v < W for v in TABLE)
    # Every selected position is marked, even though the lower bound
    # imposes no requirement to select a minimum.
    for mask in range(1, 1 << W):
        assert mask & (1 << (W - 1 - TABLE[mask]))
    total, charged = dna_count()
    assert (total, charged) == rotation_check()
    assert total == 4**N
    # 11 is prime. The only proper-period contexts are the four constants.
    full_classes, remainder = divmod(4**N - 4, N)
    assert remainder == 0
    bound = 4 + 2 * full_classes
    assert charged == bound
    density = str(Fraction(charged, total))
    print("w", W, "k", K, "contexts", total, "charged", charged,
          "bound", bound, "excess", charged - bound)
    print(json.dumps({"interval": [density, density]}))


if __name__ == "__main__":
    verify()
