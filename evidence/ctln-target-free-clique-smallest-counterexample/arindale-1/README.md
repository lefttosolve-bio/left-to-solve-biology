# Fixed standard-parameter CTLN minimum is nine neurons

At the fixed standard parameters $(\varepsilon,\delta)=(1/4,1/2)$ and drive $\theta=1$, the
minimum number of neurons of a counterexample to the target-free clique conjecture is exactly
**9**.  The claimed interval is therefore `["9","9"]` for the fixed-parameter question of part
(b): in particular the answer to part (b) is **yes**, and the minimum at these weights (not the
over-all minimum over legal weights, which PR #5 gives as 6) is 9.  The nine-neuron witness is
the one from PR #54 (`jaykobdetar-1`); the exhaustive exclusion of supports of orders two
through eight reimplements and extends the degree-ordered enumeration of PR #222
(`CleitinBala-3`), which built on PR #138 (`woud420-5`).

`object.json` is the nine-neuron witness in the trusted checker's format (`n=9`,
$(\varepsilon,\delta)=(1/4,1/2)$, full support); `tools/checkers/ctln_target_free_clique_smallest_counterexample.py`
re-derives the value 9 from it.

## Exact witness (upper bound)

With missing-input matrix $N_{ij}=1$ iff the arc $j\to i$ is absent, the witness has row masks
`[160,24,290,128,320,130,10,272,10]` (54 present arcs, 18 missing arcs, so it is not a clique).
At $(\varepsilon,\delta)=(1/4,1/2)$, $K=4(I-W)=I+3J+3N$ has entries 4 on the diagonal and 3 or
6 off the diagonal.  `run.py` checks over `fractions.Fraction`:

* legality of $(\varepsilon,\delta)$ and exact solution of $(I-W)x=1$;
* $x_i>0$ for all nine vertices (minimum coordinate $x_{\min}=16/1729$), and the exact residual;
* the exact characteristic polynomial of $-I+W$ by Faddeev--LeVerrier;
* strict positivity of all nine leading Hurwitz minors (and of all polynomial coefficients), so
  $-I+W$ is Hurwitz stable;
* full support (no off-support inequalities) and non-clique support, so this is a counterexample;
* as a stronger nondegeneracy check, every one of the $2^9-1=511$ nonempty principal systems and
  every uniform-input column replacement has a nonzero exact Bareiss determinant.

## Reduction of the lower bound to finite active cores

Write $N$ for the $0/1$ missing-arc matrix ($N_{ii}=0$) and $K=I+3J+3N$ on a support of size
$n$.  A stable positive full-support fixed point requires $Kx=4\mathbf 1$, $x>0$, and all
eigenvalues of $K$ with strictly positive real part (equivalently $\det(sI+K)$ Hurwitz).  A
clique with an outside target cannot be a support: its uniform clique solution gives the target
a strictly positive input, contradicting the strict off-support inequality.  Hence every
counterexample support is non-clique.

If a missing row is zero, solving $(I+3N)z=\mathbf 1$ gives $z_i=1$; a nonzero entry in column
$i$ would force another positive coordinate to be negative.  Thus zero rows are isolated
(universal) vertices; removing them leaves a **core** in which every vertex has positive missing
row degree.  Orders two through seven are handled by exact integer/vectorized Faddeev--LeVerrier
enumerating graded cores (with universal vertices restored at every order), canonical
degree-preserving symmetry reduction, row-dominance pruning, and exact Hurwitz and Cramer tests.
Order eight uses the missing-arc/reciprocal cost $h=L+w$ (missing arcs $L$, unordered reciprocal
missing pairs $w$): strict stability implies $0<c_2=196-9h$, so $h\le21$.  Hermite--Biehler and
Maclaurin necessary inequalities, together with the exact residue classes $c_k\bmod 3^k$ from
$\det(zI+K)=\sum_j3^jb_j(z+1)^{8-j}$, show exhaustively over integer polynomials that no Hurwitz
polynomial exists for $h=19,20,21$ (function `possible`).  Thus $h\le18$ suffices.

For $h\le18$ the program enumerates all core degree sequences with sum $L\le18$, using exact
row-mask symmetry/dominance/budget constraints, computes characteristic coefficients via Newton
identities from exact traces of $B=J+N$, prunes by positivity, Hermite--Biehler/Maclaurin bounds
and the Hurwitz minors $H_3,H_4$, then applies exact Bareiss Hurwitz and Cramer determinants to
every surviving candidate.  Zero survivors remain; the clique and nine-neuron witness serve as
positive controls.  Runs with assertions enabled; it prints the interval on the last line.

## Error analysis

Every decision is made in exact arbitrary-precision Python `int` or `fractions.Fraction`; no
floating-point comparison is used for a decision.  The batched character-coefficient pipeline
uses NumPy `float64` matrices only to compute integer-valued matrix products and traces: for
$n\le8$, entries of $B=J+N$ are in $\{1,2\}$, row sums are at most $16$, powers $B^k$ ($k\le4$)
used in products have nonnegative integer entries and dot products bounded well below $2^{53}$
(the conservative Hadamard/trace bounds are below $10^{12}$), so every intermediate integer is
exactly representable in IEEE-754 binary64 and all additions/multiplications are exact.  Integer
`int64` Faddeev--LeVerrier batches for $n\le7$ assert $2n2^n(6n)^n<2^{63}$; all exact-tail
determinants, polynomial filters and witness computations use Python arbitrary-precision
integers/`Fraction`, so there is no numerical error or rounding tolerance.

Observed single-core run (CPython 3.12, NumPy 2.2.6, assertions enabled): 4 min 21 s wall time,
about 115 MB peak resident memory, final stdout line `{"interval": ["9", "9"]}`.  Progress lines
are diagnostics on stderr/stdout; only the last stdout line is the claim.
