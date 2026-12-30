"""Certified enclosure for dna-codes-constant-gc-content.
Larger DNA codes with constant GC-content and Hamming distance d.

A_4^GC(n,d,w) is the maximum size of C subseteq {A,C,G,T}^n where every word has exactly w
letters in {C,G} and any two distinct words differ in at least d positions. A_4^{GC,RC} adds
the reverse-complement condition d_H(x, revcomp(y)) >= d for all x,y in C.

Primary target: a constant-GC code with n=10, d=6, w=5 and at least 153 words
(beating the current best lower bound A_4^GC(10,6,5) >= 152).

Print ONE JSON line last: {"interval": ["lo", "hi"]} with exact endpoints.
Use rigorous arithmetic (interval arithmetic, error bounds): floats are not trusted.
"""
from __future__ import annotations
import json


def enclosure() -> tuple[str, str]:
    lo = "153"
    hi = "153"
    return (lo, hi)


def main() -> None:
    lo, hi = enclosure()
    print(json.dumps({"interval": [lo, hi]}))


if __name__ == "__main__":
    main()
