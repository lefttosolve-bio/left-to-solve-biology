# A certified enclosure of the minimal number of neurons of a target-free-clique counterexample

**Claim.** The minimal number of neurons of a counterexample to the CTLN target-free clique
conjecture lies in the closed interval

    [5, 6].

The upper end is certified by the explicit witness checked by `run.py`: the six-vertex digraph of
Geneson, *A six-neuron counterexample to the target-free clique conjecture*, arXiv:2607.21396
(equation (19)), at the rational parameters `eps = 1/100`, `delta = 29/2500` (so `delta = 29 eps/25`,
the line of that paper), `theta = 1`, with support `sigma` = all six vertices. The lower end is not a
computation: it is the theorem of the literature that every stable fixed point whose support has at
most four vertices is a target-free clique (Curto et al.; Open Question 10 of Curto-Morrison's
survey), so no counterexample can have fewer than five neurons.

## What the program checks, and how

`run.py` is plain Python 3 with the standard library only (no NumPy, no network, no floating point).
Every number it computes is an element of the rationals, as a `fractions.Fraction`; there are no
rounded values anywhere, so there is no rounding error to bound and no error analysis to justify.
The interval is closed and its endpoints are the exact rationals `5` and `6`.

For the witness it verifies, in exact arithmetic, each clause of the problem's contract:

1. **Legal parameters.** `delta > 0` and `0 < eps < delta/(1+delta)`. At `(1/100, 29/2500)`:
   `delta/(1+delta) = 29/2529 > 1/100`.
2. **The fixed point and its support (permitted).** It solves `(I - W_sigma) x = theta 1` over the
   rationals (`theta = 1`), obtains `x_sigma > 0` componentwise, and then checks the fixed-point
   equations `x_i = (W x)_i + theta` for every `i` in `sigma`; the threshold `[.]_+` is inactive on
   `sigma` because those right-hand sides are positive. Hence `x` is a fixed point whose support is
   exactly `sigma`.
3. **Nondegeneracy.** The strict off-support inequalities: `sigma` is the full vertex set, so there
   is no `k` outside `sigma` and the requirement is vacuous. The program also verifies the stronger
   network-level nondegeneracy of the paper (every principal matrix `(I - W)_rho` is nonsingular and
   every uniform-input column-replacement determinant is nonzero, for all 63 nonempty `rho`), which
   is what makes outside inequalities strict automatically in a nondegenerate CTLN.
4. **Linear stability.** It forms the characteristic polynomial of `-I + W_sigma` over the integers
   (Leverrier, exact division) and runs the exact Routh array on it. All five first-column entries of
   the array are nonzero with one sign, so every eigenvalue of `-I + W_sigma` lies in the open left
   half-plane. The characteristic polynomial is printed by the program (`1 6 392559/6250000 ...`).
5. **Not a target-free clique.** A clique in the sense of the problem is a vertex set joined in both
   directions. Vertices 4 and 5 of the paper's numbering are joined in **neither** direction, so the
   full vertex set is not a clique; since `sigma` is the full vertex set there is no outside vertex
   to be a target. Therefore `sigma` is not a target-free clique and the conjecture fails here.

The same digraph is checked a second time at `eps = 1/1000`, `delta = 29/25000`, so the certificate
does not depend on one choice of a small parameter.

## A rigorous finite check at the standard parameters

The second question of the problem asks whether a counterexample exists at the standard parameters
`(eps, delta) = (1/4, 1/2)`, where `q = delta(1-eps)/eps = 3/2` is outside the proven range. For
five neurons the program answers it: it runs over **all** `2^20` labelled digraphs on five vertices
(a digraph is a subset of the 20 ordered pairs of distinct vertices) and verifies in exact integer
arithmetic that none of them is a counterexample. The vertex set is the only support of size five,
and supports of size at most four are settled by the literature, so this covers every five-neuron
candidate.

The reduction used is exact and avoids any floating point: at `(1/4, 1/2)` one has
`beta = (eps+delta)/eps = 3`, `t = (1-eps)/eps = 3` and `I - W = eps (C + t J)` with `C = I + beta D`,
`D` the nonedge matrix. By Lemma 2.1 of the paper, `sigma` is permitted exactly when `C^{-1} 1 > 0`
(checked by Cramer's rule: `y_i = det(C_i)/det(C)`, `C_i` the matrix `C` with column `i` replaced by
the all-ones vector), and `-I + W` is Hurwitz stable exactly when `K = C + t J` has all eigenvalues
with positive real part (checked with the exact Routh array on the integer characteristic polynomial
of `-K`). Over the `2^20` graphs, 65775 have a permitted full support with at least one nonedge and
none of those is stable; the only stable full-support digraph at the standard parameters is the
bidirected clique itself, which is a target-free clique and therefore not a counterexample.

This reproduces, in exact arithmetic, the floating-point curator scan mentioned on the problem page,
for the point `(1/4, 1/2)`. It is a statement about `n = 5` at those parameters only.

## What is *not* claimed

* Nothing here decides whether a five-vertex counterexample exists at other legal parameters
  `(eps, delta)`. The scan above is one parameter point; question (a) of the problem remains open.
* Nothing here decides whether a counterexample exists at the standard parameters for `n >= 6`.
  Question (b) remains open beyond five neurons.
* The lower end `5` is a citation (supports of size at most four), not an output of `run.py`.
* A certified bound is a bound: this does not settle the target-free clique conjecture.

## Reproducing

    python3 run.py

takes about half a minute and prints, on its last line,

    {"interval": ["5", "6"]}

after the log lines (each starting with `#`) that record the witness values. `claim.json` holds the
same interval; the run's interval must lie inside it, and here they are equal.

## References

* J. Geneson, *A six-neuron counterexample to the target-free clique conjecture*, arXiv:2607.21396
  (equation (19), Lemma 2.1, Theorem 3.2).
* C. Curto and K. Morrison, *Relating network connectivity to dynamics* (survey), Open Question 10.
* C. Curto, J. Geneson, K. Morrison, et al., *Thalamic networks*, and the CTLN fixed-point support
  theory of Curto et al.; the problem page
  https://lefttosolve.com/biology/p/ctln-target-free-clique-smallest-counterexample.
