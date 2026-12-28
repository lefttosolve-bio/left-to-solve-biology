# Equal spectra, different robustness in two nine-neuron networks

The interval `[1,1]` means **yes to part (b)** at the standard CTLN
parameters. The two witnesses are known. The new calculation concerns the
first loss of stability when each directed connection may vary separately.
It gives a sharp threshold for each graph and proves that the thresholds
differ even though the graphs agree under every shared change of the two
CTLN parameters. Part (a) and minimum order are outside this claim.

## Graphs and result

Use drive 1 and all nine vertices as the support. In row i, bit j of a
mask records the absence of j → i for i ≠ j, with vertices numbered 0 to 8.
The missing-edge matrix N has diagonal zero. The masks in order are
`[160, 24, m, 128, 320, 130, 10, 272, 10]`.

* The graph with m = 290 is jaykobdetar's [#54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54).
* Switching the input to vertex 2 from vertex 6 to vertex 8 gives m = 98.
  This is one of the two nearby changes identified in bigdog69-lab's
  [#257](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/257).
  The other is a relabeling by exchanging 6 and 8. That work also studied
  simultaneous changes in the two shared parameters.

For either graph write A = 4(I − W) = I + 3J + 3N at ε = 1/4, δ = 1/2,
where J is all ones. The equilibrium solves Ax = 4·1. Both give

```
x = (232, 88, 400, 280, 124, 16, 196, 340, 196) / 1729.
```

For general shared parameters, rows 6 and 8 of N agree. The subspace
x₆ = x₈ is invariant for I − W, the two restrictions there agree, and
the induced map on the one-dimensional quotient is multiplication by ε.
Thus the characteristic polynomials agree. Any full-support equilibrium
lies in that subspace. The graphs therefore have the same tests for
positive, strictly stable full support under shared parameter changes.

Now replace ε on each present arc by ε(1+uᵢⱼ) and δ on each absent arc
by δ(1+vᵢⱼ), independently, with each error in [−r,r]. The diagonal stays
fixed. This is a heterogeneous threshold-linear extension of the CTLN.
Only the unperturbed witnesses are needed for the contract. Equivalently,
write A + F with |Fᵢⱼ| ≤ r Dᵢⱼ, where D is zero on the diagonal and
1 + Nᵢⱼ elsewhere. The same box describes independent relative errors
of at most r/3 in the actual off-diagonal weights Wᵢⱼ.

For every matrix in the box the equilibrium is positive and strictly
stable exactly when 0 ≤ r < R, with these strict enclosures.

| m | Lower bound L for R | Upper bound H for R |
|---|---|---|
| 290 | 0.0000963231841561146520 | 0.0000963231841561146521 |
| 98 | 0.0001032959403229079577 | 0.0001032959403229079578 |

The second margin is between 7.2389% and 7.2390% larger. At the threshold
a unique corner of the box loses strict stability through a simple
conjugate pair. The equilibrium remains positive. The sign matrix of
that corner in **A coordinates** is `SIGN` in the program for both graphs.
The result concerns local linear stability. It makes no prediction of a
nonlinear bifurcation, experimental tolerance or clinical effect.

## Contract check

Run `python3 -I -B -S run.py` from this directory. The standard library
suffices. For each graph the program checks legality, a missing edge,
the exact solution, positivity and all Hurwitz determinants. Full support
makes the off-support conditions vacuous. Even the stronger nominal
nondegeneracy test follows since every principal matrix and each such
matrix with a column replaced by 4·1 have determinant 1 modulo 3.

The active Jacobian is −A/4. Faddeev–LeVerrier gives the descending
coefficients of det(sI+A) as `[1,36,90,678,1314,2988,4593,4113,3546,1729]`.
Scaling time by four preserves strict stability. For coefficients p₀
through p₉ the zero-based Hurwitz matrix has entries p[2j+1−i] with
out-of-range entries zero. Elimination without row swaps checks successive
ratios of leading minors. The last minor is p₉ times the eighth.

## Proof of the robustness bounds

**Positivity.** With x the nominal solution, the program verifies
2|A⁻¹| (HD) x < x componentwise. In the norm maxᵢ |yᵢ|/xᵢ this implies
‖A⁻¹F‖ < 1/2 for the whole box. The Neumann series gives an inverse
and moves the solution by less than 1 in that norm.

**Spectral enclosures.** Each call to `inspect` treats an entire real
matrix box M + E, |E| ≤ h. Let V be the computed complex basis, U its
checked inverse and Z the diagonal of the centers z. All quantities use
rational real and imaginary parts. The residual bound is entrywise

```
U(M + E)V = Z + T,
|T| ≤ |UMV − Z| + |U| h |V| ≤ B.
```

The centers and rounded basis vectors are only guesses. No accuracy
assumption enters this bound. The modulus bounds use integer square roots
on scaled squared moduli, then add one grid step for the upper bound.
All remaining bounds use rational arithmetic. A guessed vector bound is
accepted only after a strict rational inequality check.

Each row sum of B is below 1/4. The discs centered at zᵢ of radius 1/4
are pairwise disjoint except for the two centers at 1. By Gershgorin
counting, or continuation from Z to Z + T, each isolated disc contains
one simple eigenvalue. The cluster at 1 and the large real disc lie
strictly in the right half-plane. Conjugacy handles the negative
frequencies. The only disc in the strip 3/2 < Im λ < 5/2 is k = 3 in
both boxes. This identifies the same critical branch throughout.

**Bounding eigenvectors.** For an isolated disc k, set
gᵢ = |zᵢ − zₖ| − 1/4 for i ≠ k, using a lower bound in the code.
The program finds a positive vector q with qₖ = 1 and

```
gᵢ qᵢ > Σⱼ Bᵢⱼ qⱼ    for i ≠ k.
```

For a right eigenvector w in basis coordinates, the eigenvalue equation
implies gᵢ|wᵢ| ≤ Σⱼ Bᵢⱼ |wⱼ| off k. The maximum of |wᵢ|/qᵢ must occur
at k by the strict inequality. Hence wₖ is nonzero and we can normalize
w = eₖ + a with aₖ = 0 and |a| ≤ X, where X is q with entry k set to
zero. Applying the same test to the transpose gives a left row
(eₖ + b)ᵀ with bₖ = 0 and |b| ≤ Y. This is an ordinary transpose.

For k = 1 and 5, using that E is real, the program checks

```
Re (UMV)ₖₖ > Σᵢⱼ |Re(Uₖᵢ Vⱼₖ)| hᵢⱼ + (BX)ₖ.
```

The k-th equation now gives Re λ > 0 for these two other pairs.

**Derivative signs for k = 3.** Write uᵢ = Uₖᵢ and vⱼ = Vⱼₖ.
In original coordinates the left and right vectors differ from u and v
by at most dy = |U|ᵀY and dx = |V|X. Their bilinear pairing is
1 + bᵀa, within t = YᵀX < 1 of 1. Differentiating the simple eigenvalue
equation and multiplying by the left vector gives the product of the
left entry i and right entry j divided by this pairing. Consequently

```
|∂λ/∂Eᵢⱼ − uᵢ vⱼ| ≤
  (|uᵢ| dxⱼ + dyᵢ |vⱼ| + dyᵢ dxⱼ + |uᵢ vⱼ| t) / (1 − t).
```

The checker requires this error to be strictly below
−SIGNᵢⱼ Re(uᵢ vⱼ) for each tested coordinate.

**From 72 dimensions to one.** Fix any r in [L,H]. The first box
has M = A and h = HD. The sign test there covers 67 coordinates, all
except `FREE`. Moving each of those 67 entries to its specified endpoint
strictly decreases Re λ whenever it changes. Let C be the entrywise
product of SIGN and D. On the resulting face the 67 entries of F equal
r Cᵢⱼ. The second box encloses these faces for every r in [L,H] using
midpoint (L+H)Cᵢⱼ/2 and half-width (H−L)Dᵢⱼ/2 on the fixed entries and
the full original intervals on the other five. Its sign tests cover all
five remaining coordinates. Thus A + rC uniquely minimizes Re λ. The
same strict signs along the corner path give a strictly negative
derivative with respect to r.

At L, exact Hurwitz tests certify stability of that corner. At H, the
eighth leading minor is strictly negative. A matrix with all eigenvalues
in the closed right half-plane would give nonnegative minors by adding
a positive scalar times I and taking the limit. Hence the critical
pair has negative real part at H. Continuity and strict monotonicity
give the unique R in (L,H). Nesting of the boxes extends the conclusion
to all smaller and larger radii.
