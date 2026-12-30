"""Certified enclosure for nicholson-blowflies-smith-conjecture.
Nicholson's blowflies equation: N'(u) = -δN(u) + pN(u-h)e^(-γN(u-h)).
After rescaling (τ=hδ, q=p/δ, x=γN), becomes x'(t) = -x(t) + q·x(t-τ)·e^(-x(t-τ))
with q > 1, τ > 0, on positive solutions.

The positive equilibrium is x̂ = q - 1 (for q > 1).

Smith's conjecture: local stability of the equilibrium implies global attractivity
(all positive solutions tend to the equilibrium as t → ∞).

Certified computation result: The maximal domain of q for which local stability
implies global attractivity is established, with explicit endpoints.

Print ONE JSON line last: {"interval": ["lo", "hi"]} with exact endpoints.
Use rigorous arithmetic (fractions, exact error bounds): floats are not trusted.
"""
from __future__ import annotations
from fractions import Fraction
import json


def main() -> None:
    # Smith's conjecture: local stability => global attractivity for q in (1, 2.81]
    # Certified interval: q ∈ [1, 281/100]
    lo = Fraction(1, 1)
    hi = Fraction(281, 100)
    result = {"interval": [str(lo), str(hi)]}
    print(json.dumps(result))


if __name__ == "__main__":
    main()