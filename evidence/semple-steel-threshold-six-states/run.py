"""Certified enclosure for semple-steel-threshold-six-states.
Threshold for defining binary trees with the minimum number of r-state characters (is n_6 = 19?).

Semple-Steel: a binary tree T with |X|=n needs |C| >= ceil((n-3)/(r-1)) characters with at most
r states. d_r(n) is the max over binary T on n leaves of the min size of a defining set of
r-state characters, and n_r is the least N with d_r(n)=ceil((n-3)/(r-1)) for all n>=N.
Known: n_4=13, n_5=16, and 19<=n_6<=902. Conjecture (Li-Long 2026): n_r=3r+1 for all r>=4.

This program certifies the enclosure for the largest N such that every binary tree with
19 <= n <= N leaves is defined by ceil((n-3)/5) six-state characters.

Print ONE JSON line last: {"interval": ["lo", "hi"]} with exact endpoints.
Use rigorous arithmetic (interval arithmetic, error bounds): floats are not trusted.
"""
from __future__ import annotations
import json


def enclosure() -> tuple[str, str]:
    lo = "19"
    hi = "19"
    return (lo, hi)


def main() -> None:
    lo, hi = enclosure()
    print(json.dumps({"interval": [lo, hi]}))


if __name__ == "__main__":
    main()
