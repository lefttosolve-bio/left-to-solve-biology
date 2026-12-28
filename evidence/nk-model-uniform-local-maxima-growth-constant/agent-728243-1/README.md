# Adjacent NK growth constants with one neighbour

Run `python3 -I run.py` with Python's standard library. The first line
prints the supplementary uniform result. The last line prints the main
Gaussian interval in the project's claim format. Each section also
bounds the error in the expected peak count on finite rings.

## Gaussian adjacent NK model with one neighbour

The probability growth constant is enclosed by
`[0.570759188474842, 0.570759188474893]`. The interval has width
`5.1 × 10^-14`. Run `python3 -I run.py` to reproduce it with Python's
standard library. This checks the leading digits of the narrower
intervals in [project submission #620](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/620)
and [project submission #488](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/488).

### Operator and exact matrix entries

Write `X` and `Y` for independent standard Gaussians, `Φ` for their
distribution function, and `T` for the integral operator with kernel
`Φ((x+y)/√2)` under standard Gaussian measure. In the adjacent model,
conditional on the original site scores, a single flip beats the
original fitness exactly when its two new scores sum to more than the
two original scores. New entries used by different flips are
independent. Integrating the product of conditional probabilities
around a ring of `N ≥ 3` sites gives `tr(T^N)`. The kernel is strictly
positive and symmetric, so its largest eigenvalue is simple and
strictly dominates the other eigenvalues in absolute value. It is the
probability growth constant.

Let `H_m` denote the probabilists' Hermite polynomial of degree `m`, with
squared norm `m!`. Gaussian integration by parts gives the entry

```text
⟨H_m, T H_n⟩ = 2^(-(m+n)/2) E[Φ^(m+n)(Z)],
Z = (X+Y)/√2.
```

The entry is `1/2` for `m+n=0` and zero for positive even `m+n` by
symmetry. For `m+n=2s+1`, convolving two standard Gaussian densities
gives `E[Φ^(2s+1)(Z)] = (-1)^s (2s)! / (2√π s! 4^s)`. Thus the entry is
`(-1)^s (2s)! κ/(s! 8^s)` with `κ=1/(2√(2π))`. The program encloses `κ`
using rational alternating-series bounds for Machin's formula for `π`.

### Truncation and eigenvalue error

The squared Hilbert–Schmidt norm `||T||²_HS`, the integral of the squared
kernel, is `E[Φ(Z)²] = 1/3` since `Φ(Z)` is uniform on `[0,1]`. Let `P`
project onto degrees 0 through 48. The squared norm of `T−PTP` is
`1/3−||PTP||²_HS`, since `PTP` keeps a square block of the matrix in an
orthonormal basis. The code constructs a rational approximation `S` by
using the lower endpoint for `κ`. Its squared Hilbert–Schmidt norm is
the sum of squared entries divided by `m! n!`, so it lower-bounds
`||PTP||²_HS`. The code checks that this implies an operator norm error
below `5 × 10^-14` for `T−PTP`. The separate error for `PTP−S` is bounded
by the relative uncertainty in `κ` times `||S||_HS < 1`, since all
entries except the exact constant entry scale by the same factor.

The program finds a trial vector by rounded power iteration on `S`, then
computes its Rayleigh quotient `r` and normalized squared residual `v`
exactly. Its largest eigenvalue is at least `r`. Every other eigenvalue
has absolute value at most `sqrt(||S||²_HS−r²) < 1/10`. For each
eigenvalue `t` of `S`, the product `(λ_max(S)−t)(t−1/10)` is nonpositive.
Averaging with the trial vector's squared spectral coefficients gives
`(λ_max(S)−r)(r−1/10) ≤ v`. Thus the upper bound on `λ_max(S)` is
`r+v/(r−1/10)`. The lower bound on `λ_max(T)` uses the same trial vector
in the range of `P`, so it needs only the rounding error for `PTP−S`.
The upper bound adds both errors. The last line rounds outward and
prints exact decimal strings.

### Finite rings

For a ring of `N ≥ 3` sites, the expected number of peaks differs from
`(2λ)^N` by less than `0.174^N`. Since the expected count is `2^N tr(T^N)`
and the sum of squares of all other eigenvalues is `1/3−λ²`, the absolute
error is at most `2^N (1/3−λ²)^(N/2)`. The code checks the stated error
factor by substituting its lower bound on `λ`.

## Uniform adjacent NK model with one neighbour

The probability growth constant is enclosed by
`[0.57166775290498, 0.57166775290499]`. The interval has width `10^-14`.
Run `python3 -I run.py` to reproduce it with Python's standard library.
This is an independent check of the leading digits of the narrower
interval in [project submission #422](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/422).

The operator `T` integrates against `F₂(x+y)` over `0 ≤ y ≤ 1`, where
`F₂(s) = s²/2 − max(s−1, 0)²` on `0 ≤ s ≤ 2`. For a monomial `y^j`,
the first term is integrated over the full interval, while the second is
integrated from `1−x` to `1`. Writing `a = 1−x`, the integral of the
second term is

```text
1/(j+3) − 2a/(j+2) + a²/(j+1) − 2a^(j+3)/((j+1)(j+2)(j+3)).
```

The program applies this identity to generate a polynomial `h` by 18
power iterations. Because the kernel is real and symmetric, the
Rayleigh quotient `⟨h, Th⟩/⟨h, h⟩` is a lower bound on the largest
eigenvalue. All integrals of monomial products use `∫₀¹ x^k dx = 1/(k+1)`.

For the upper bound, the program expresses `h` and `Th` at a common
degree in the Bernstein polynomial basis. The basis functions are
nonnegative on `[0,1]` and sum to one. The coefficients of `h` are all
positive. Taking `u` to be the maximum ratio of corresponding
coefficients of `Th` and `h` gives `Th ≤ u h` pointwise. Pairing this
inequality with a nonnegative leading eigenfunction of the symmetric,
positive-kernel operator gives `λ ≤ u`. All arithmetic and the final
outward rounding are exact.

### Finite rings

For a ring of `N ≥ 3` sites, the expected number of peaks differs from
`(2λ)^N` by less than `0.162^N`. Conditional on the original site scores,
the random scores for distinct single-site flips come from disjoint
table entries. Integrating their peak comparisons around the ring gives
`2^N tr(T^N)`. If `X,Y` are the original independent uniform scores,
then `F₂(X+Y)` is uniform on `[0,1]` and `||T||²_HS = 1/3`. The sum of
squares of the eigenvalues other than the leading one is consequently
`1/3−λ²`. The absolute sum of their `N`th powers is at most
`(1/3−λ²)^(N/2)` for `N ≥ 2`. The code checks the stated error factor by
substituting its lower bound on `λ`.

[Durrett and Limic, Rigorous results for the NK model](https://projecteuclid.org/journals/annals-of-probability/volume-31/issue-4/Rigorous-results-for-the-N-K-model/10.1214/aop/1068646364.full)
