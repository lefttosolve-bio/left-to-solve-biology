# A uniform parameter neighborhood for every CTLN order from nine

Let s = 1/ε − 1 and t = 1 + δ/ε. For every integer n ≥ 9, there is an n-vertex digraph whose full-support CTLN equilibrium is strictly positive and linearly stable throughout the same closed parameter square |s−3|, |t−3| ≤ 1/448. For n ≥ 53 the construction covers the larger square |s−3|, |t−3| ≤ 1/256. Each witness is a nonclique, and the parameter squares are legal because (t−2)s>1. The standard parameters are the center (3,3). The submitted [1,1] answers the desk's standard-parameter existence question.

The witnesses build on [PR #121](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/121), including the nine-neuron graph from [PR #54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54). Candidate #637 by CleitinBala studies stability boundaries and larger regions for that single fixed graph. The result here uses one common square for all orders.

## Finite orders

In terms of the missing-arc matrix N, the scaled active matrix is A=I+sJ+tN. Write L(t)=I+tN. The checker constructs integer polynomials q(t) and p(t) satisfying L(t)p(t)=q(t)·1 coefficient by coefficient. Here q is det(L), and the vector recurrence is p_0=1, p_k=q_k·1−N p_(k−1). The terminal identity checks the highest coefficient. The checker proves that q and all components of p have the same strict sign throughout the t interval, using exact Bernstein coefficients and bisection when needed. Then y=p/q is a positive solution of L(t)y=1, and the full CTLN equilibrium is the positive vector (θ/ε) y/(1+s·sum(y)).

For stability write A=I+t(N+ζJ), with ζ=s/t. For a fixed ζ, if the scaled matrix is positive stable at the largest allowed t, it is positive stable at every smaller positive t. Each eigenvalue of A has the form 1+tλ for an eigenvalue λ of N+ζJ. This reduces certification to one real parameter, the coefficient of J at t_max.

The determinant is affine in that coefficient because J has rank one. The checker reconstructs its coefficients from two integer matrices. It removes the common unit-eigenvalue factors, then translates to the active characteristic polynomial. For the h-th Hurwitz determinant, the resulting polynomial degree in the coefficient of J is at most h. The checker reconstructs the polynomial by exact integer interpolation, then certifies its positivity throughout the complete required interval by rational Bernstein bounds. Bareiss elimination computes all leading determinants exactly. The retained unit factors are strictly stable.

## Infinite tail

The larger witnesses are clique blow-ups of a seven-vertex graph with class sizes (1,1,1,3,4,1,k), k ≥ 42. A zero missing column for the growing class makes the normalized equilibrium independent of k. The quotient characteristic determinant is affine in k and in s separately. Each coefficient at index i has degree at most i in t. The degree of the j-th Hurwitz determinant is consequently at most j in k and s and at most j(j+1)/2 in t.

The checker reconstructs the Newton forward coefficients in k−42, then interpolates each as an exact polynomial in s−3 and t−3. It proves each nonzero coefficient positive throughout the larger square by bounding all nonconstant terms by their absolute sums. At every integer k ≥ 42 the binomial factors are nonnegative and the constant forward coefficient is positive. Strict positivity of the normalized equilibrium follows from the corresponding determinant polynomials. The within-class difference modes have eigenvalue one.

Run python3 -I run.py. The checker uses only standard-library exact integer and rational arithmetic.
