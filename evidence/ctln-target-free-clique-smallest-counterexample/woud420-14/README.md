# A sharp weight threshold and a size law for a family of CTLNs

For **every legal weight pair with δ/ε < 3**, every sufficiently large order has a stable full-support nonclique. Here is an explicit construction, a sharp ceiling for this construction and an asymptotically exact formula for its smallest order. The ceiling and size law apply to the seven-class family defined below. Other digraphs could work above this ceiling or use fewer vertices.

Use the coordinates

    s = 1/ε − 1,     t = 1 + δ/ε,     η = 4 − t.

Legality means t > 2 and s(t−2) > 1. Let L(s,t) be the smallest order in this family with positive stable full support. For 2 < t < 4 the following estimate holds uniformly over legal s as t tends to 4 from below.

    η² L(s,t) = 6 + 16/s + o(1).

For t ≥ 4 there is no such member. The interval [1,1] answers the separate yes/no question (b) at standard parameters. A direct rational solution and all stability determinants at that point are included.

## Construction and explicit sufficient order

Take seven classes of sizes (1,1,1,k,k,1,m) for positive integers k,m. Each class is a directed clique without loops. Between classes include all directed edges except the following missing blocks. Number the classes 0 through 6. Bit j of row i means every edge from class j to class i is missing. The seven decimal row masks are

    24, 4, 1, 32, 34, 3, 1.

This is a nonclique, for instance 3 to 0 is missing. The order is n = 2k + m + 4. When η > 0 choose

    k = max(3, ceil((3 + 1/η)/2)),
    m ≥ ceil((24 + 64/s) k²).

Any larger integer m works as well. In particular L is finite, and the prescription gives every order above that explicit threshold. The contribution here is to scale the two middle classes together and prove both the sufficient and necessary estimates. The underlying missing blocks also occur with different multiplicities in [PR 253](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/253), which treats a square about the standard weights. See also [PR 124](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/124), [the seven-neuron census](https://github.com/woud420/left-to-solve-biology/tree/fd66df45fd0e9d6fb98513caee367612e1f8a523/evidence/ctln-target-free-clique-smallest-counterexample/woud420-13) and [PR 270](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/270) on the weight range of one eight-neuron example.

## Reduction

Write N for the seven-by-seven missing-block matrix, U for the diagonal matrix of class sizes, and J for the all-ones matrix. The full scaled negative active Jacobian (I−W)/ε acts by the identity on within-class differences. Its restriction to vectors constant in each class is

    K = I + B,     B = (tN + sJ) U.

For drive one, solve (I + tNU)y = 1. The determinant and all seven Cramer numerators have positive constant term and nonnegative coefficients after substituting k = 1+v, t = 2+y₀. The last column of N vanishes, so m drops out. The checker verifies the signs exactly. The vector of activities is y divided by ε(1 + s 1ᵀUy), hence strictly positive. There are no off-support conditions.

For the standard weights ε = 1/4, δ = 1/2 use k = 3 and m = 408. The seven activities are (614,14,914,140,98,872,914)/282719. The program separately solves and substitutes the rational system Kx = 4·1 and verifies all seven leading Hurwitz determinants of det(zI + K). This proves existence at the standard point without relying on any prior example.

## Positive stability up to the claimed limit

For k ≥ 3 first set b = 2k−3 and T = 4−1/b. We check at t = T simultaneously for every k ≥ 3, s ≥ 1/2 and m ≥ (24+64/s)k². Put

    v = k−3,     w = 2s−1,     y₀ = m − (24+64/s)k²,     g = 2b.

All three variables v,w,y₀ are nonnegative. In the last column only the product sm occurs in B, and 2sm = (24(1+w)+128)k² + (1+w)y₀. This makes gK a polynomial matrix with integer coefficients. Form det(zI + gK) and divide exactly by (z+g)². The removed roots are strictly negative. For the remaining monic quintic all five leading Hurwitz determinants have positive constant term and no negative coefficients in v,w,y₀. Their numbers of nonzero coefficients are 12, 42, 156, 345 and 750. The Routh–Hurwitz criterion proves strict positive stability of K.

For the desired t ≤ T use s′ = sT/t. Since s > 1/2, the endpoint check applies to s′, and the required lower bound on m only decreases. Now

    K(s,t) = (1−t/T) I + (t/T) K(s′,T).

This affine transformation of the eigenvalues preserves positive real parts. The prescribed k ensures t ≤ T. As η decreases to zero the prescribed k satisfies ηk = 1/2 + O(η). Taking the least allowed m gives the asserted upper estimate, with error O(η) uniform in legal s.

## Necessity and the size law

Write det(xI+B) = x² Q(x). The checker computes the identity

    Q(x) = x⁵ + sn x⁴ − st(n+3k)x³
           + (2kt³ + st²(2km+12k+2))x²
           − (kt⁴ + st³(km+8k+1))x
           + 2kt⁵ + st⁴(2km+8k).

It checks s = 0 and 1 symbolically in x,t,k,m. The determinant is affine in s by the rank-one update, so this proves it for all s.

The positive matrix B has every row sum at least sn+t and some strictly greater. Its Perron root ρ therefore exceeds sn+t, as can be seen by multiplying the row-sum inequalities by a positive left Perron vector. Among the five eigenvalues corresponding to Q, the other four have real parts summing to sn−ρ, since the trace of B is sn. Stability would require each real part greater than −1. Thus t < 4 is necessary.

Now take 3 ≤ t < 4 and suppose a member works. Write Q(z+1) = z⁵ + a₁z⁴ + ⋯ + a₅. Its roots are strictly in the left half-plane, so a₄ > 0 and a₁a₂ > a₃. In a₄/s the term involving 1/s is (5 + kt³η)/s. Replace 1/s by the larger number t−2. Expanding with u = t−3 gives

    0 < a₄/s < m(4−3t + kt²η)
                − k(10+60u+66u²+34u³+9u⁴+u⁵)
                − (6+10u+5u²+u³).

Consequently ηk > (3t−4)/t² ≥ 1/2. The last inequality follows from (t−2)(4−t) ≥ 0. The other coefficients needed are

    a₁ = sn+5,
    a₂ = 10 + s(nη−3kt),
    a₃ = 10 + 6sn − 3st(n+3k) + st²(2km+12k+2) + 2kt³.

As η tends to zero, k tends to infinity. Positivity of a₂ gives nη/k > 3t − 10/(sk), whence k/n = O(η) and m/n = 1 + O(η). Since 1/s < 2, these estimates are uniform. Dividing the expression for a₃ by a₁k now gives 32 + O(η), with the leading term from 2st²km. Applying the second Hurwitz inequality gives

    nη/k > 3t − 10/(sk) + a₃/(sa₁k) = 12 + 32/s + O(η).

Multiply by ηk > 1/2, using positivity of the right side near the limit. This gives nη² ≥ 6 + 16/s − O(η). Combined with the construction it proves the size law.

## Reproduction

Run python3 -I run.py. The arithmetic uses unbounded integers and exact fractions. Each polynomial is a sparse map of exponent tuples to integer coefficients. Determinants are Leibniz sums grouped by the subset of columns already used. When inserting column j the number of previously used larger columns gives the new inversion count. Hurwitz minor h uses entries a_(2j+1−i) with zero-based indices i,j below h, leading coefficient a₀ and zeros outside the coefficient range. No sampling, floating-point eigenvalues or external files are needed.
