"""Deterministic checks of the signed-matrix reduction, including real layout pairs."""
import itertools
import pathlib
import random
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools/checkers"))
from tanglegram_maximum_crossing_number import derive, max_agreement

rng = random.Random(20261230)

def brute_matrix(A):
    m, n = len(A), len(A[0])
    return max(sum(x[i] * A[i][j] * y[j] for i in range(m) for j in range(n))
               for x in itertools.product((-1, 1), repeat=m)
               for y in itertools.product((-1, 1), repeat=n))

for m in range(1, 6):
    for n in range(1, 6):
        for _ in range(12):
            A = [[rng.choice((0, 0, 0, -3, -1, 1, 2)) for _ in range(n)] for _ in range(m)]
            assert max_agreement(A) == brute_matrix(A), A

def balanced(labels):
    if len(labels) == 1:
        return labels[0]
    k = len(labels) // 2
    return [balanced(labels[:k]), balanced(labels[k:])]

# The Walsh signed matching from markdaviswork-code PR #1235, reproduced
# here as a regression fixture rather than an original research result.
def walsh_matching(k):
    p = []
    for x in range(1 << k):
        v = 0
        for b in range(k):
            a = k - 1 - b
            mask = (1 << min(a, b)) - 1
            parity = ((x >> (b + 1)) & v & mask).bit_count() % 2
            v = 2 * v + (((x >> b) & 1) ^ parity)
        p.append(v)
    assert sorted(p) == list(range(1 << k))
    return p

p = walsh_matching(5)
L = balanced(list(range(32)))
R = balanced(sorted(range(32), key=p.__getitem__))
assert derive({"L": L, "R": R}) == ("n=32", 220)
assert derive({"L": R, "R": L}) == ("n=32", 220)
assert derive({"L": L, "R": L}) == ("n=32", 0)
print("300 exact signed-matrix controls and three 32-leaf regressions passed")
