# A tighter interval for the 1952 Hodgkin–Huxley fold

This refines the applied current at the fold of periodic orbits with leak reversal 10.613 mV. Run `python3 -I run.py` with Python 3.12 and mpmath 1.3.0. The last line reports the fold interval in µA/cm². The other outputs are ancillary.

## Credit and scope

Adapted from [Nyovelt #1075](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1075) at 3078452e358216b9a17005104ecf1c000863faa2, including the orbit seeds and verifier. The [proof by mrcoven94 in #464](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/5c180fb13fa44939e567bae93a868f3985125506/evidence/hodgkin-huxley-fold-of-cycles/mrcoven94-1/README.md) builds on dhirabhishek #388 and gmarisi #379. We use its scaled norms, mesh, local defect estimates, inverse construction, Floquet test and fold argument. Our change separates endpoint mismatch from differential error in the neighboring samples.

## Error budget

Use the same 246 intervals and central precision of 824 bits with tolerance 10⁻²³⁵. At periods T₀ ± ρ, ρ = 10⁻⁷³ ms, use 823 bits and differential tolerance τ = 10⁻²¹². The residual norm adds the normalized forcing, internal jumps and boundary mismatch. Only the forcing needs division by the minimum step duration. The endpoint mismatch is measured directly and bounded separately by 10⁻¹⁹⁴. The sum of guard-bit truncation jumps is below 246 × 2⁻⁸²³ < τ. Thus the side sample budget is conservatively

    B = (100 × 10⁷ + 2) τ + 10⁻¹⁹⁴.

This retains the full mismatch without multiplying it by the differential error factor. The central budget is E = (100 × 10⁷ + 2) × 10⁻²³⁵. The code checks all three closures, product tails, denominator gaps and scaled coefficient bounds.

On the complex period disk the three quadratic interpolation weights have absolute sum at most four. With the analytic tail A = 500(100ρ)³/(1−100ρ), inverse bound K = 10¹⁵ and derivative variation η = 10⁻⁶¹, the correction is bounded by ε = K(4B+5A)/(1−Kη) < 10⁻¹⁷⁷. At the center use P = KE/(1−Kη). The verified slope bound a = 10⁻¹²⁰ + ε/ρ and curvature lower bound m = 0.08 − 8ε/ρ² > 0 follow from the interpolant and Cauchy estimates. The checked contraction for T − 10J′(T) gives a unique local minimum on the half-radius interval. Completing the square bounds its current between J₀ − P − a²/(2m) and J₀ + P. The verifier rounds outward and checks containment. The inherited bordered matrix and multiplier checks establish transversality, nonzero quadratic coefficient and stability on the shorter-period branch.
