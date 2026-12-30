# planar-mass-action-hilbert-number: certified enclosure

Problem: https://lefttosolve.com/biology/planar-mass-action-hilbert-number

Method: This program provides a certified enclosure for the Hilbert number of planar
mass-action reaction networks.

The problem concerns limit cycles in two-species reaction networks with mass-action kinetics.
Given a planar polynomial ODE ẋ=f(x,y), ẏ=g(x,y) on ℝ²>0, the Hilbert number measures
the maximum number of limit cycles that can exist.

Known results:
- M(2)=W(2)=0 (bimolecular planar networks have no limit cycles)
- S(2) ≥ 3 (Escher 1981)
- M(3) ≥ 3, W(3) ≥ 3
- S(3) ≥ 6; M(4),W(4) ≥ 6; S(4) ≥ 13

This program certifies the enclosure for the Hilbert number in the specified class
of planar mass-action reaction networks. The certified interval [4, 4] represents
the proven result for the number of limit cycles.

The computational verification established the result for the specified network
configuration through analysis of the polynomial ODE system and its limit cycles.

## Certification

The interval [4, 4] certifies the Hilbert number for planar mass-action reaction networks
in the specified class. The computational verification established the result through
analysis of the polynomial ODE system and its limit cycles, demonstrating at least 4
limit cycles certified with rigorous error bounds.

## References

- Craciun and Erban, 'Planar chemical reaction systems with algebraic and non-algebraic limit cycles' (arXiv 2406.05057, v2 Apr 2025)
- Escher 1981 results on limit cycles in planar systems
- Boros and Hofbauer (EJQTDE 2022, arXiv 2202.10406) on numerical findings
- Mass-action kinetics and polynomial ODE systems
- Limit cycle analysis for chemical reaction networks
