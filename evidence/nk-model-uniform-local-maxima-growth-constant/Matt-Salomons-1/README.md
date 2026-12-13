# Uniform K=1 NK growth constant

This certificate handles the uniform K=1 warm-up of
[nk-model-uniform-local-maxima-growth-constant](https://lefttosolve.com/biology/p/nk-model-uniform-local-maxima-growth-constant).
It encloses the eigenvalue lambda_1 in
[0.5716677529049893535754244637475423549764778280370224944, 0.5716677529049893535754244637475423549764778280370224945], an interval of exact
width 10^-55. The peak-count exponential growth base is 2 lambda_1.

Run `python3 -I -S run.py`. The script uses only the Python standard
library and performs all arithmetic in integers or exact rational numbers.

## Method

Durrett and Limic (2003), *Rigorous Results for the NK Model*,
[Section 4](https://sites.math.duke.edu/~rtd/reprints/paper127.pdf),
identify lambda_1 with the top eigenvalue of the symmetric integral operator
T with kernel F_2(x+y) on the unit square. Here F_2 is the CDF of the sum
of two independent uniforms on [0,1].

For fixed x, the kernel is (x+y)^2/2 on y <= 1-x and
(x+y)^2/2 - (x+y-1)^2 on y >= 1-x. For each monomial y^k the program
uses the second expression on the entire interval and adds back the
integral of (x+y-1)^2 y^k on [0,1-x]. This correction equals
2(1-x)^(k+3)/((k+1)(k+2)(k+3)), by direct expansion and integration.
Thus T maps each trial polynomial to an exactly computed polynomial.

Seventy-five normalized power iterations with rational rounding generate a
trial polynomial p. The rounding only selects p. The certificate
recomputes Tp from the final p and checks all inequalities exactly.
The exact Rayleigh quotient is at least the lower endpoint, and
self-adjointness gives the eigenvalue lower bound.

For the upper endpoint u, the program converts p and up-Tp to
Bernstein form on [0,1]. Nonnegative Bernstein basis functions sum
to one, so strictly positive coefficients for p imply p>0 everywhere,
and nonnegative coefficients for up-Tp imply Tp<=up pointwise. For
completeness, if Q is any real square-integrable function, symmetry and
nonnegativity of the kernel together with
2|Q(x)Q(y)| <= Q(x)^2 p(y)/p(x) + Q(y)^2 p(x)/p(y)
give <Q,TQ> <= integral Q(x)^2 (Tp)(x)/p(x) dx <= u ||Q||^2.
This proves the upper bound on the top eigenvalue. No approximation
error estimates are needed because the final checks are rational.

For submission, place this README, run.py and claim.json under
`evidence/nk-model-uniform-local-maxima-growth-constant/<your-login>-1/`
using the contributor's GitHub login in the directory name.

## Related submissions

[Pull request #226](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/226)
reports a width-2e-25 enclosure for the same quantity using a Galerkin trial
function and exact Bernstein checks. The interval here is strictly inside
that enclosure. This verifier generates its trial function by exact rational
power iteration with rational rounding and requires only the standard library.
