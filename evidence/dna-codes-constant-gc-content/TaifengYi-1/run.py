"""Exact lower witness and column-count LP dual for A4^(GC,RC)(15,12,7)."""
import json
from itertools import combinations, product
from math import comb

N, D, W = 15, 12, 7
CODE = [
    "CGATAGGACTCTGAA",
    "GATAAGAGGCGACAT",
    "GCCCAATATGATCTG",
    "ATATGTGGAGAGCGT",
    "TGAGTATGGGTCAAC",
    "AACGCTAAGACGACA",
]


def rc(x):
    return x[::-1].translate(str.maketrans("ACGT", "TGCA"))


def check():
    for x in CODE:
        if len(x) != N or set(x) - set("ACGT") or x.count("G") + x.count("C") != W:
            raise ValueError(x)
    closure = CODE + list(map(rc, CODE))
    if any(sum(a != b for a, b in zip(x, y)) < D
           for x, y in combinations(closure, 2)):
        raise ValueError("distance or distinctness")

    k = len(CODE) + 1
    # The middle letter differs. Each mirrored pair contributes 0 or 2.
    if any(rc(c) == c for c in "ACGT") or any(
        (a == rc(b)) != (b == rc(a)) for a, b in product("ACGT", repeat=2)
    ):
        raise ValueError("complement")
    cap = N - D
    upper = (comb(2*k, 2) - k) * cap + k * (cap - cap % 2)

    # Enumerate every labelled column histogram for the putative 2k rows.
    costs = [sum(comb(t, 2) for t in h)
             for h in product(range(2*k + 1), repeat=4) if sum(h) == 2*k]
    dual = min(costs)
    if len(costs) != comb(2*k + 3, 3) or N * dual <= upper:
        raise ValueError("incomplete or infeasibility not established")
    print(json.dumps(dict(table="A4^GC,RC", n=N, d=D, w=W, words=CODE,
                          histograms=len(costs), dual=dual,
                          required=N*dual, allowed=upper)))
    print(json.dumps({"interval": [str(len(CODE)), str(k - 1)]}))


if __name__ == "__main__":
    check()
