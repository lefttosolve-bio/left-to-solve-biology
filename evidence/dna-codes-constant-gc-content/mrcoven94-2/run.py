"""Exact certificate for A_4^GC(19, 15, 9), ordinary constant GC content."""

import json
from itertools import combinations
from math import comb

N, D, W = 19, 15, 9
WORDS = """
ACTCGACGTTTGGAGACTA
CTCGACGTTTGGAGACTAA
TCGACGTTTGGAGACTAAC
CGACGTTTGGAGACTAACT
GACGTTTGGAGACTAACTC
ACGTTTGGAGACTAACTCG
CGTTTGGAGACTAACTCGA
GTTTGGAGACTAACTCGAC
TTTGGAGACTAACTCGACG
TTGGAGACTAACTCGACGT
TGGAGACTAACTCGACGTT
GGAGACTAACTCGACGTTT
GAGACTAACTCGACGTTTG
AGACTAACTCGACGTTTGG
GACTAACTCGACGTTTGGA
ACTAACTCGACGTTTGGAG
CTAACTCGACGTTTGGAGA
TAACTCGACGTTTGGAGAC
AACTCGACGTTTGGAGACT
""".split()


def lower_bound():
    if len(WORDS) != N or len(set(WORDS)) != N:
        raise ValueError("Expected 19 distinct words")
    seed = WORDS[0]
    for i, word in enumerate(WORDS):
        if len(word) != N or not set(word) <= set("ACGT"):
            raise ValueError(f"Invalid length or alphabet at row {i}")
        if word.count("C") + word.count("G") != W:
            raise ValueError(f"Wrong GC content at row {i}")
        if word != seed[i:] + seed[:i]:
            raise ValueError(f"Wrong rotation at row {i}")

    for x, y in combinations(WORDS, 2):
        distance = sum(a != b for a, b in zip(x, y, strict=True))
        if distance != D:  # This witness is equidistant.
            raise ValueError(f"Unexpected distance {distance} for {x}, {y}")
    return len(WORDS)


def upper_bound():
    # Any larger code would have a 20-word subset. For each possible
    # column of this subset, count agreeing pairs plus the GC entries.
    m = 20
    checked = 0
    for a in range(m + 1):
        for c in range(m - a + 1):
            for g in range(m - a - c + 1):
                t = m - a - c - g
                pairs = sum(comb(k, 2) for k in (a, c, g, t))
                if pairs + c + g < 50:
                    raise ArithmeticError("Invalid column inequality")
                checked += 1
    if checked != comb(m + 3, 3):
        raise ArithmeticError("Incomplete histogram enumeration")

    # Sum the column inequality and subtract the known total GC count.
    required = N * 50 - m * W
    allowed = comb(m, 2) * (N - D)
    if required <= allowed:
        raise ArithmeticError("No contradiction for 20 words")
    return m - 1


if __name__ == "__main__":
    lo, hi = lower_bound(), upper_bound()
    if lo != hi:
        raise ArithmeticError("Bounds do not coincide")
    print(json.dumps({"interval": [str(lo), str(hi)]}))
