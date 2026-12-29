# A tighter interval for the 1952 Hodgkin–Huxley fold

This refines the applied current at the fold of periodic orbits with leak reversal 10.613 mV. Run `python3 -I run.py` with Python 3.12 and mpmath 1.3.0. The last line reports the fold interval in µA/cm². The other outputs are ancillary.

## Credit and scope

Adapted from [Nyovelt #1075](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1075) at 3078452e358216b9a17005104ecf1c000863faa2, including the orbit seeds and verifier. The [proof by mrcoven94 in #464](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/5c180fb13fa44939e567bae93a868f3985125506/evidence/hodgkin-huxley-fold-of-cycles/mrcoven94-1/README.md) builds on dhirabhishek #388 and gmarisi #379. We use its scaled norms, mesh, local defect estimates, inverse construction, Floquet test and fold argument. We separate endpoint mismatch from differential error and bound the current component directly.

## Error budget

Use the same 246 intervals and central precision of 824 bits with tolerance 10⁻²³⁵. At periods T₀ ± ρ, ρ = 10⁻⁷³ ms, use 823 bits and differential tolerance τ = 10⁻²¹². The residual norm adds the normalized forcing, internal jumps and boundary mismatch. Only the forcing needs division by the minimum step duration. The endpoint mismatch is measured directly and bounded separately by 10⁻¹⁹⁴. The sum of guard-bit truncation jumps is below 246 × 2⁻⁸²³ < τ. Thus the side sample budget is conservatively

    B = (100 × 10⁷ + 2) τ + 10⁻¹⁹⁴.

This retains the full mismatch without multiplying it by the differential error factor. At the center we can cancel the duration in the field error before estimating the normalized defect. Write τ₀ = 10⁻²³⁵ and let S be the local fixed-point scale. In the scaled component maximum norm, the field approximation in items 1–3 of #464 has error below 10⁶τ₀ before integration. The degree cap here is N ≤ 500. The low-order terms 200N/S and N(N+1)/(2S) are each below 0.00002τ₀ since Sτ₀ ≥ 10¹⁰. The duration used for integration is floor(dᵢ S)/S ≤ dᵢ. Consequently the local defect is bounded by

    dᵢ × 10⁶τ₀ + (10⁷ + 3N + N(N+1)/2)/S.

The second term includes duration flooring and coefficient rounding. After division by dᵢ > 1/100 it contributes less than τ₀. Allow 2τ₀ for jumps and endpoint discrepancy. This gives E = 1000003τ₀ at the center. The disk estimate still uses the original uniform budget. The code checks all three closures, product tails, denominator gaps and scaled coefficient bounds.

On the complex period disk the three quadratic interpolation weights have absolute sum at most four. With the analytic tail A = 500(100ρ)³/(1−100ρ), inverse bound K = 10¹⁵ and derivative variation η = 10⁻⁶¹, the correction is bounded by ε = K(4B+5A)/(1−Kη) < 10⁻¹⁷⁷. At the center use P = KE/(1−Kη).

## Current component of the inverse

Keep ε and P for the full nonlinear correction. The current is one of the four unknowns determined by the bordered shooting solve in #464. Its scale is one. Propagation from the initial section to reconstruct the rest of the orbit therefore contributes no further factor to the current error.

For unit forcing and jump data, the sum of node impulse norms is at most 1000 (the weighted local growth estimate gives 20 × 990000 / 19895 < 1000). Transport to the end costs at most 401 in the scaled norm. The inverse shooting matrix has norm below 220, so take R = 220 × 401 × 1000. A pure endpoint discrepancy enters this solve directly and costs at most 220. With b = 10⁻¹⁹⁴, bounds for the current correction on the disk and at the center are respectively

    D = R [4(B − b) + 5A + ηε] + 220 × 4b,
    C = R (E + ηP).

Here ηε and ηP bound the nonlinear remainder using the full solution radii. Only the identified endpoint term receives the smaller factor. Applying Cauchy estimates to the holomorphic current correction gives slope bound a = 10⁻¹²⁰ + D/ρ at the center and curvature lower bound m = 0.08 − 8D/ρ² > 0 on the half-radius interval. The checked contraction for T − 10J′(T) gives a unique local minimum there. Completing the square bounds its current between J₀ − C − a²/(2m) and J₀ + C. Outward rounding gives an interval of width 10⁻²¹⁹ µA/cm². The inherited bordered matrix and multiplier checks establish transversality, nonzero quadratic coefficient and stability on the shorter-period branch.
