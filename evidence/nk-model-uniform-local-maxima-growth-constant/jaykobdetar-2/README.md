# Certified interval for uniform K=2 adjacent NK fitness landscapes

The local-maximum probability growth constant for uniform [0,1] base fitness and window length **three** (K=2 in the Left to Solve catalogue, k=3 in Hwang et al.) is enclosed by

    1556089/2500000 <= lambda <= 1244873/2000000

that is, [0.6224356, 0.6224365], of width 9e-7. The expected number of local maxima has exponential base 2 lambda, not lambda. This claim is just for the specified random mathematical model, not for observed biological systems. The separate Gaussian K=1 case is not part of this particular machine-readable claim.

## Replay

Run `python3 run.py` here. Only the standard library is required. The certificate reconstructs the exact test polynomials using rational arithmetic, uses integers for the sign checks, and validates the transfer implementation against independently integrated point evaluations. Nothing is fetched. The sole output is the claimed interval. No approximation or measured floating-point value enters the proof.

## From the random model to the bound

The independent base fitness terms at the reference genotype are uniform variables x_1,...,x_N. Conditional on these, each of the N single-coordinate mutants changes exactly three contributions. The mutant's corresponding new table entries are independent uniforms, also independent between mutants: at a given window, their local bit configurations differ in the position of the single flip. Thus the probability that the reference genotype is a local maximum is the circular integral of the product of F3(x_i+x_{i+1}+x_{i+2}), with uniform measure, where F3 is the CDF of a sum of three uniforms. This is Eq. (42) of [Hwang, Schmiegelt, Ferretti and Krug, *Universality classes of interaction structures for NK fitness landscapes*, §3.2.3](https://arxiv.org/html/1708.06556#S3.SS2.SSS3); their Eq. (64) likewise uses the grouped transfer kernel on pairs. Their k is our K+1.

Use the positive transfer `(T h)(x,y) = integral_0^1 F3(x+y+z) h(y,z) dz`. The code proves pointwise that h is strictly positive and `lo*h < T h < hi*h`. Because h is bounded above and bounded away from zero on the two closed triangles, comparison and iteration bound the open-chain integral of N-2 factors above and below by positive constants times `hi^(N-2)` and `lo^(N-2)`, respectively.

The same exponential bounds hold for the circular probability without assuming the transfer is symmetric. The circular probability is at most the open-chain integral, by dropping two factors between 0 and 1. For the lower bound restrict x_(N-1), x_N to [1/2,1], an event of probability 1/4. Both wrapping factors are then at least F3(1/2)=1/48. The remaining open-chain integrand is coordinatewise nondecreasing, so its conditional expectation under this restriction is at least its unrestricted expectation, by coupling each restricted uniform variable to a larger one. The fixed factor `(1/4)*(1/48)^2` disappears upon taking Nth roots. This comparison proves the enclosure for the growth constant defined in the catalogue. Existence is also standard from the transfer construction; alternatively, the open-chain probabilities with m factors are submultiplicative with a two-factor gap: P_(m+n+2) <= P_m P_n because the disjoint factor blocks use disjoint variables after dropping the middle two factors. The sequence a_k=log P_(k-2) for k>=2 is then subadditive on that domain, and the usual division argument yields the limit (decompose into blocks of length k with remainder in {2,...,k+1}). Circular and open rates agree by the fixed-factor comparison.

## Exact polynomial certificate

Let t=x+y. The test function has piecewise-polynomial form p(t,y) plus q(t,y) when t>=1. Start from p=1, q=0 and apply T 15 times to generate h; the next iterate is Th. The form is preserved. Write the kernel polynomials
`K0(s)=s^3/6`, `K1(s)=K0(s)-(s-1)^3/2`, and `K2(s)=K1(s)+(s-2)^3/2`. These are the branches of F3 on [0,1], [1,2], [2,3] by the exact inclusion-exclusion formula.

For t<=1 the breakpoints in z are `0 <= 1-t <= 1-y <= 1`. Thus integrate K1 times (p+q) over [0,1], subtract K1 times q over [0,1-y], and add the K0-K1 correction times p over [0,1-t]. For t>=1 the breakpoints are `0 <= 1-y <= 2-t <= 1`; integrate K2 times (p+q) on [0,1], subtract K1 times q on [0,1-y], and add the K1-K2 correction times (p+q) on [0,2-t]. In these formulas the kernel argument is t+z, and the polynomial arguments are (y+z,z). The two corrections follow by integrating the matching monomial against a shifted cube, using
`integral_0^v z^j (z-v)^3 dz = -6*v^(j+4)/((j+1)(j+2)(j+3)(j+4))`.
These identities prove that the split integration in the integer/rational replay computes the actual transfer. At the common boundary t=1 the expressions agree because either split is the same definite integral.

Finally transform each triangle to the unit square: for t<=1 use y=t*u; for t>=1 put t=2-s, y=1-s*u, with u,s in [0,1]. Compute every tensor Bernstein coefficient of h, hi*h-Th and Th/lo-h. All are strictly positive. The normalized coefficients are checked as integers: in degree n the coefficient of x^j in the kth Bernstein output is multiplied by n! and equals `k!/(k-j)! * (n-j)!` for k>=j, zero otherwise; apply this formula in each coordinate. Bernstein basis functions are nonnegative and sum to one, so positivity holds globally, including the boundary.

AI assistance: OpenAI Codex. This is a certified computation, not a Lean proof.
