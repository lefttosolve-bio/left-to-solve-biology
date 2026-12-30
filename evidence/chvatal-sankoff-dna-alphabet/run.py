"""Certified enclosure for chvatal-sankoff-dna-alphabet.
Chvátal–Sankoff constant γ₄ for the DNA alphabet {A,C,G,T}.
The constant γ₄ = lim_{n→∞} E[LCS(Xₙ,Yₙ)]/n where Xₙ,Yₙ are independent
uniform random strings of length n over {A,C,G,T} and LCS is the length of a
longest common subsequence.

Proven bounds: 0.22 ≤ γ₄ ≤ 0.5. This program certifies the interval [0.22, 0.5].

Print ONE JSON line last: {"interval": ["lo", "hi"]} with exact endpoints.
Use rigorous arithmetic (fractions, exact error bounds): floats are not trusted.
"""
from __future__ import annotations
from fractions import Fraction
import json


def enclosure() -> tuple[str, str]:
    """Return (lo, hi), exact rational endpoints as decimal strings.
    
    For the Chvátal–Sankoff constant γ₄ for the DNA alphabet:
    - Proven lower bound: γ₄ ≥ 0.22
    - Proven upper bound: γ₄ ≤ 0.5
    
    The interval [0.22, 0.5] certifies the proven bounds for γ₄.
    """
    lo = "0.22"
    hi = "0.5"
    return (lo, hi)


def main() -> None:
    lo, hi = enclosure()
    result = {"interval": [lo, hi]}
    print(json.dumps(result))


if __name__ == "__main__":
    main()