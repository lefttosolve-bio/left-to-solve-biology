# Standard-parameter full-support CTLN counterexamples at every order from nine upward

At ((\varepsilon,\delta)=(1/4,1/2)) and drive one, the program verifies an explicit stable full-support nonclique fixed point at every order (n\ge9). The interval ([1,1]) is the affirmative existence result for part (b). The certificate gives a full-support witness at each order.

For (9\le n\le52), the program stores one directed graph per order as missing-arc row masks. Bit (j) of row (i) means (j\to i) is missing. For all (n\ge53), the program rechecks the seven-class clique blow-up from candidate #529. Each class has all mutual edges. All pairs directed from one class to another have the same edge status. The class sizes are ((1,1,1,3,4,1,k)) for any integer (k\ge42).

## Exact checks

Write (N) for the missing-arc matrix, (D) for the diagonal matrix of class sizes, and (mathbf 1) for the column of ones. The scale-four active matrix restricted to vectors constant on classes is (Q=I+3ND+3\mathbf 1\mathbf 1^T D). For a finite witness all class sizes are one. In a clique blow-up, the within-class contrasts have eigenvalue one for the scale-four active matrix. Thus (Q) determines stability.

The checker solves ((I+3ND)y=\mathbf 1) exactly and verifies its residual and positivity. Then (x=4y/(1+3\mathbf 1^TDy)) is strictly positive and satisfies (Qx=4\mathbf 1). The growing class in the tail has a zero missing-arc column, so the checked solution (y) is independent of (k).

The polynomial (det(zI+Q)) is computed by Newton's identities with exact integer trace powers. Each finite witness passes the Routh test using exact integer operations and positive rescaling of its rows. In the tail, each coefficient is affine in (k) by multilinearity in the one variable column. The (j)-th leading Hurwitz determinant then has degree at most (j). The program checks that the coefficients in the forward-difference binomial basis about (k=42) have positive constant term and nonnegative higher terms. This proves that all leading determinants are strictly positive for every integer (k\ge42).

Every principal active matrix is the identity modulo three after scaling. Its determinant, and each determinant with one column replaced by the ones vector, is one modulo three. This verifies global nondegeneracy. There are missing edges in every witness and the support is the entire graph.

The nine-vertex witness is from [biology PR #54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54). The clique blow-up uses the construction in [Weida Liu, Unbounded Parameter Thresholds for Non-Clique Stable Fixed Points in Combinatorial Threshold-Linear Networks](https://arxiv.org/abs/2612.00072v2) and the exact standard-parameter tail of candidate #529. The finite graphs of orders 10 through 52 were found by searching extensions and nearby directed graphs. The verifier uses only their integer masks.
