# Adjacent NK growth constants — certificate by @bigdegenenergy

## Scope and checks

The formal, single-interval submission (claim.json and the JSON on stdout) is scoped to the uniform K=1 warm-up only. Its enclosure [0.5716677529049893, 0.5716677529049953] has width 6.0e-15, strictly inside the Durrett–Limic record [0.571455, 0.609273]. In addition, the same program constructs and checks independent supplementary enclosures of both main targets, named on stderr. They are not additional keys or encoded fields of the formal interval. All three width tests must succeed before the formal claim is printed. The Gaussian comparison in the question is the numerical 0.5707, not a previous certified error bar.

Run `python run.py` on one CPU; the calculation is sized for seconds, not minutes. The only floating-point calculation is a candidate finder for K=2. Bernstein matrices, coefficients used for validation, products, extrema and decimal rounding in the verifier all use Python arbitrary-precision integers or fractions, with no fixed-width integer guard needed.

## Transfer interpretation

Condition on the fitness table entries at the all-zero state. Given these iid values, comparisons with all the one-flip mutants are independent: whenever two mutants change the same window they use distinct singleton entries there. The conditional peak probability is therefore a product over cyclic windows of F applied to the sum of the reference values in each window, where F is the CDF of an independent sum of the same size. The normalization of fitness cancels. For uniform triples the transfer is

    (A f)(x,y) = integral_0^1 F3(x+y+z) f(y,z) dz,

and for Gaussian pairs, on standard normal probability measure mu, it is

    (T f)(x) = integral Phi((x+y)/sqrt(2)) f(y) dmu(y).

Shifting/scaling a Gaussian base law by a common mean and positive scale makes no change to comparisons. For windows of size m, define Z_j as the expectation of a product of j consecutive factors in an open chain of j+m-1 iid entries. This is the integral of the j-th transfer power on 1. These factors are nonnegative, increasing in all coordinates and bounded by 1. Product measure has positive association on increasing functions (in one dimension use the expectation of the product of two same-sign differences on iid draws; induct by conditioning in higher dimensions). Thus Z_(j+k) is at least Z_j Z_k, and the root limit exists by superadditivity of the logs. On N sites, dropping m-1 wrap-around factors gives an upper bound Z_(N-m+1); positive association gives a lower bound Z_(N-m+1) times (1/2)^(m-1), since each factor has mean 1/2. The cyclic and open probabilities have the same exponential rate.

## Uniform pairs

For 0 to 2 the kernel CDF is s^2/2 minus (s-1)_+^2. Acting on y^j, integrating the first part directly gives the terms of degree at most two in the code. For the second integral substitute t=1-y: integrate (x-t)^2 (1-t)^j for t from 0 to x by the binomial theorem. This gives exactly the remaining terms in T. Take h=T^16(1) and t=Th. Integration of monomials gives the Rayleigh quotient as an exact lower bound by self-adjointness. At degree d=deg(t), x^j has Bernstein coefficients binom(i,j)/binom(d,j) at index i (zero for i below j). The basis is nonnegative and sums to 1. The code checks strict coefficient positivity of h, so the maximum ratio of coefficients of t and h bounds t/h from above everywhere. Iteration bounds open probabilities by a constant times this ratio to the power j. The identification of the rate with the largest eigenvalue is also the stated Durrett–Limic result.

## Uniform triples: exact polynomial transfer

Here the shifted pair makes A nonsymmetric. A Rayleigh quotient of A is not a valid general lower bound. The supplementary certificate instead uses order comparison on BOTH sides: with h bounded above and away from zero, Lh <= Ah <= Uh iterates by positivity, and comparison to 1 sandwiches the root limit between L and U. This proves the lower bound directly on probabilities rather than assuming a variational formula. All inequalities may be a.e.; the value on a triangle edge does not affect the integrals.

Use the two triangles with barycentric coordinates (a,b,c)=(x,y,1-x-y) below the antidiagonal and (1-x,1-y,x+y-1) above. The coordinate t of integration is z for the first triangle and 1-z for the second. The three intervals for t have endpoints 0,c,c+a,1. On each interval split its length (one of c,a,b) into u=t-left and v=right-t. The four coordinates in each row below form tetrahedral barycentric coordinates. The third column is the source triangle coordinate of (y,z), with the same triangle orientation in the first two rows and the opposite in the last. The final column gives 6 times the CDF for a lower target; for an upper target subtract it from 6 by symmetry.

    interval      coordinates     source triple     6 F3
    [0,c]         a,b,u,v         b,u,a+v           (1-v)^3
    [c,c+a]       b,c,u,v         b,c+u,v           p(u)
    [c+a,1]       a,c,u,v         a+c,v,u           p(a+u)

Here p(q)=1+3q+3q^2-2q^3. Indeed 6 F3(s)=s^3-3(s-1)_+^3+3(s-2)_+^3 on [0,3], by inclusion-exclusion on the simplex; for the lower target s is 1-v, 1+u or 1+a+u. The degree-three Bernstein coefficients of p are 1,2,4,5 in order. For (1-v)^3 the coefficient is 1 exactly when the v count is zero, otherwise 0.

Write B_alpha = multinomial(d;alpha) times barycentric monomial X^alpha for total degree d. Substitution of grouped barycentric coordinates pulls back a Bernstein array by simply grouping the index counts (multinomial theorem). In multiplying a degree-n basis element at alpha by a cubic at beta, the output at gamma=alpha+beta has weight product_i binom(gamma_i,beta_i) divided by binom(n+3,3). Integration along u in the split pair u+v=r uses the integer beta integral; a tetrahedral element at counts I,J,U,V becomes 1/(n+4) times the triangular element with unsplit counts I,J and split-coordinate count U+V+1. These rules, including the factor 1/6 from the CDF, give exactly the integer matrix A with denominator ad in the program. Multiplication by (a+b+c)^4 gives the separate elevation matrix E with denominator ed. This compares Ah and h at the same degree n+4.

A least-squares degree reduction and normalized iteration suggest a pair of test polynomials. Only after rounding the candidate to Python integers does certification begin. It checks strict positivity and takes the exact minimum and maximum of ratios of transferred to elevated coefficients. These imply both pointwise comparisons, by nonnegativity and partition of unity of the triangular basis. The computational cost at fixed n is small: the matrix construction uses 3 binom(n+3,3) binom(6,3) elementary contributions per orientation, and the matrices have O(n^4) storage.

## Gaussian pairs: Galerkin enclosure on the full line

Use probabilists' Hermite polynomials H_i, generated by exp(tx-t^2/2); H_i/sqrt(i!) are a complete orthonormal basis of normal L^2. The kernel coefficient in the product basis at (i,j) is d_k/sqrt(i!j!), k=i+j. Indeed multiplying by the two generating functions and integrating translates the Gaussian means by t,u, giving Phi((t+u)/2) by convolution. Its mixed derivatives at zero are d_0=1/2, d_k=0 for positive even k and d_k=(-1)^r (2r-1)!! / (sqrt(2 pi) 2^k) for k=2r+1 (empty product is 1). Differentiation under the Gaussian expectation is justified by local exponential domination. This avoids domain truncation altogether.

Project at indices 0 through D=54. The squared Hilbert–Schmidt error consists of omitted squared coefficients, bounded by the sum over all k>D of d_k^2 2^k/k!, using the binomial theorem. Each summand is at most 2^(-k), since ((2r-1)!!)^2 <= (2r+1)!. Thus the operator norm error is at most 2^(-D/2), also a bound on the largest-eigenvalue perturbation by the variational principle.

In the scaled signed basis (-1)^floor(i/2) H_i/i!, the finite transfer matrix has entries |d_(i+j)|/j!: the two signs cancel (-1)^r whenever i+j is odd. Thus it is entrywise nonnegative, with Perron root equal to its largest eigenvalue, and coefficientwise matrix sandwiches are legitimate here. The common constant 1/sqrt(2 pi) is bounded with exact fractions using pi=16 atan(1/5)-4 atan(1/239) (tangent addition), alternating series remainders and integer square roots. The two rational matrices sandwich the true Galerkin matrix entry by entry. The normalized power iteration only generates a test vector: given the final strictly positive h, exact component ratios of the two matrix-vector products certify the Perron bounds by order comparison. Adding the Hilbert–Schmidt error on each side gives a full-space spectral enclosure.

Finally the largest eigenvalue gives the open Gaussian rate: the operator is compact self-adjoint; its top eigenvalue is at least 1/2 by testing 1. Its squared Hilbert–Schmidt norm is 1/3 since Phi((X+Y)/sqrt(2)) is uniform when X,Y are independent standard normals. Hence all other eigenvalues have absolute value at most sqrt(1/3-1/4), strictly below the top. A top eigenfunction can be taken nonnegative (taking absolute value cannot lower its Rayleigh quotient), so its scalar product with 1 is positive. The spectral expansion of the open expectation then has the claimed root limit.
