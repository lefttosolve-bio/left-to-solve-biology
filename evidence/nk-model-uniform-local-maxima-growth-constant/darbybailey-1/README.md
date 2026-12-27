# Uniform adjacent NK model, K = 2

The local-peak probability has exponential growth constant λ in the exact interval

    0.622436055683209265924 ≤ λ ≤ 0.622436055683209265926.

The width is 2 × 10⁻²¹. Both endpoints address the uniform K=2 main target on the board. The separate Gaussian K=1 main target and uniform K=1 warm-up have their own earlier certificates.

## From a cycle to an open transfer operator

Condition on the N independent uniform [0,1] contributions at the all-zero genotype. A one-site flip replaces exactly three contributions. Across different flips, the replacement entries are distinct table entries and are mutually independent, also independent of all conditioned entries. Thus the conditional probability of a local peak is the product of the cumulative distribution F of the sum of three independent uniform variables, evaluated at consecutive overlapping triple sums around the cycle (N≥3). Ties have probability zero. For 0≤s≤3 the exact cumulative distribution is

    6F(s) = s³ − 3(s−1)₊³ + 3(s−2)₊³.

For the positive operator (Tf)(x,y)=∫₀¹ F(x+y+z)f(y,z) dz, define A_N=∫_[0,1]² T^(N−2)1. This is the unconditioned product with the two wraparound factors omitted. Since F≤1, the true cyclic probability p_N≤A_N. On the subset x₁≥1/2 both omitted factors are at least F(1/2)=1/48. The integral of the open product over that subset is at least A_N/2 because the product is nondecreasing in x₁. Hence A_N/4608≤p_N≤A_N.

A finite strictly positive continuous test function h with ℓh≤Th≤uh therefore proves ℓ≤λ≤u. Specifically, use min h and max h to compare A_N to the integral of T^(N−2)h, apply the inequalities iteratively, and take Nth roots. Existence of the limit also follows directly: for two consecutive open blocks of lengths N and M, deleting the two triple factors crossing their common boundary only increases their product. Their other factors integrate independently, hence A_(N+M) ≤ A_N A_M. Set A_1=A_2=1; cuts next to a singleton delete at most two factors and give the same inequality. All A_N>0; Fekete’s lemma applied to log A_N yields a limit of A_N^(1/N), and the two-sided comparison transfers it to p_N. Self-adjointness is unnecessary. The quantity here is the growth constant of the probability; the expected number of peaks has exponential base 2λ.

## Exact two-triangle certificate

Put x≥0, y≥0 on the unit square. For x+y≤1 store h as a polynomial in (x,y), and for x+y≥1 as a polynomial in (1−x,1−y). At fixed x,y the formulas for h(y,z) and F(x+y+z) change only at z=1−y and z=1−x−y or z=2−x−y inside (0,1). On the lower triangle the sorted cutoffs are 0, 1−x−y, 1−y, 1. On the upper triangle they are 0, 1−y, 2−x−y, 1. Integrating a piece of total degree d+3 at affine endpoints gives degree at most d+4 on each triangle. Integrals along the internal boundary agree by continuity.

The standalone program constructs a degree-24 rational h by 45 rounds of collocation iteration with deterministic integer rounding. Interpolation at the triangular grid (i/d,j/d), i+j≤d, is exact using bivariate forward differences. Rounding is used only to choose a test function. The certificate then evaluates Th by exact univariate monomial integration at the complete degree-28 grid on each triangle and interpolates it exactly. In the upper integration piece use w=1−z; both branches become sums of monomial moments with rational endpoints. All denominators and powers of grid spacing are restored explicitly when forming the final ratios. The two pieces of h have identical boundary grid values by construction, which implies identical traces.

Convert h and Th to degree-28 triangular Bernstein coefficients. For monomial x^a y^b its coefficient at (i,j) is (i)_a(j)_b/(28)_(a+b), using falling factorials and zero when a>i or b>j. Each basis polynomial is nonnegative, and together they sum to one. All 870 denominator coefficients are strictly positive. The smallest and largest ratios of corresponding coefficients bound Th/h on the full square. Outward decimal rounding produces the interval above. No floating-point operations contribute to the claimed endpoints.

## Independent replay and attribution

Run `python3 -I run.py` to reproduce the certificate from this directory. It constructs the test polynomial from scratch.

Earlier uniform K=2 enclosures include [PR #34](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/34) and [PR #37](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/37). Both use a two-triangle transfer operator and positive polynomial bounds. PR #37 gives [0.622436048, 0.622436061]. The enclosure here lies strictly inside it and reduces the width from 1.3 × 10⁻⁸ to 2 × 10⁻²¹.

Problem statement and precision target: https://lefttosolve.com/biology/p/nk-model-uniform-local-maxima-growth-constant

Background transfer-operator analysis: R. Durrett and V. Limic, *Rigorous Results for the NK Model*, Annals of Probability (2003), https://sites.math.duke.edu/~rtd/reprints/paper127.pdf . Evans and Steinsaltz, *Estimating some features of NK fitness landscapes*, Annals of Applied Probability (2002), https://doi.org/10.1214/aoap/1037125864 . The resulting interval is a local computational certificate pending external review.
