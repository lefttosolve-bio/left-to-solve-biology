# A certified lower bound of 99439/250000 for the square lattice

This revision raises the original 0.396 lower bound in this pull request to 0.397756. The recovery rate is one and each infected nearest neighbour contributes λ to the infection rate. This yields 0.397756, compared with 0.397718654952 in [PR 369](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/369). The exact threshold remains open.

## Reproduction and provenance

Run `python -I run.py` with Python 3.12, NumPy 2.2.6 and assertions enabled. The last line gives the exact interval. The optional `--expand` flag prints the signed integer generator multipliers before that line. The SHA-256 digest is over little-endian signed 64-bit entries including the empty set at index zero. In a local run Γ was −1569867492907463. Different platforms can propose different vectors. The output interval is conditional on the integer check succeeding on the actual vector.

The geometry, family enumeration and 150,000 selected pairs were adapted from TheBeems, PR 369 at commit e049852d6ff053e6c120a1f21a33ee68841c05f2, following [ryouiki](https://github.com/ryouiki/left-to-solve-biology/tree/6bd863a27eac1109d2e0735a1286389e4ae3b6a7), [PR 330](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/330) and [PR 328](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/328). The stationary LP and hit-coordinate approach follow [Cho](https://arxiv.org/abs/2505.13609), [PR 108](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/108) and [PR 194](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/194).

This version uses a new Anderson-accelerated search at the target itself. It normalizes the signed weights to sum to one, updates each nonsingleton using its residual divided by the outgoing rate and projects out recent residual differences. It rounds the final weights at scale 10^15. The proof checks birth and death coefficients separately before combining them in unbounded integers. It uses only the singleton and union bounds on the final residual.

## The calculation

For a finite set A let u(A) be the probability under the upper invariant measure that some site in A is infected and ρ the singleton value. The event is a union over the sites of A. Thus u is monotone and submodular, u(∅) = 0 and ρ ≤ u(A) ≤ |A|ρ for nonempty A. Symmetry identifies translates, rotations and reflections.

Fix p = 99439, q = 250000. Apply stationarity to the local hit indicator at rate p/q. A loss occurs exactly upon recovery of the unique infected site in A. A gain requires A vacant and the exterior source infected. For each finite A this gives

    0 = q Σ_{x∈A} [u(A−x) − u(A)]
        + p Σ_{x∈A, y∉A, x∼y} [u(A+y) − u(A)].

The second sum counts directed edges with multiplicity. Linear combination with the signed weights produced by propose gives zero. The verifier generates all terms directly. Call a class exterior if it occurs in a birth but has no generator row. For each such X choose subsets A and B with union X. For coefficient z use

    z u(X) ≤ z u(A) + max(z,0) [u(B) − u(A∩B)].

For negative z this is monotonicity. For positive z this is submodularity. In the one-legal-deletion case A = X−x. B is a prefix in order of distance from x containing x. The prefix is shortened until B belongs to the family. The intersection is B−x. If there are two legal deletions, use a longest legal pair unless the input specifies a different legal pair. The choice affects the margin only.

After these substitutions write r(A) for the resulting coefficient. Discard the empty set. Substitution of the elementary singleton bounds gives

    0 ≤ Σ r(A) u(A) ≤ ρ Σ max(r(A), |A|r(A))
      = Γ ρ,

where the computed Γ must be strictly negative.

Thus ρ is zero. Countability makes the upper invariant law concentrated on the all-vacant state. This law, obtained from full occupancy, is invariant under lattice symmetries and dominates all invariant measures by attractiveness. Monotonicity of the upper invariant law in λ gives the lower bound. For the upper endpoint restrict to a coordinate line and use the classical [Holley–Liggett bound](https://doi.org/10.1214/aop/1176995567).


## Finite LP and error analysis

The LP may use nonnegative normalized cylinder probabilities on a 13 by 13 square with symmetry equalities on translated hit events, the displayed generator equations, and objective ρ. Every term fits after translation. Monotonicity, submodularity and the singleton bounds are nonnegative sums of cylinder probabilities. Moving the residual to the singleton and dividing by −Γ yields a rational dual proof of ρ ≤ 0.

Grow connected shapes through 13 sites. At sizes 11, 12, 13 the caps on the sum of coordinate spans and on Manhattan diameter are respectively (10,9), (9,7), (8,6). Close under deletion. Sort first by size then by the least tight rectangle code under square symmetries. The width is stored above bit 55 and the low bits encode occupancy row by row. Width plus height never exceeds 13, so at most 42 occupancy bits are needed. All pair choices are reconstructed from cell indices and checked against the family. The program rebuilds all 1,918,157 nonempty generator classes and 9,662,566 exterior classes.

Each generator has at most 13 deaths and 52 directed outward edges. Each death gives two terms. Each birth gives the diagonal and at most three replacement terms. Thus the absolute sums for the two separate arrays are bounded by 26 and 208 times the total absolute multiplier mass, respectively. The program checks the larger bound is below 2^63. No signed partial sum can overflow. The final multiplications by p and q and summation use Python integers. Floating point enters the search only. Failure to obtain a negative total raises an error before an interval is printed.
