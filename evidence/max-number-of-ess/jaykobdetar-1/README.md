# 80,640 strict local maxima on the simplex in dimension 28

For the abstract symmetric matrix-game question, index strategies by the 28
cells of a 4-row, 7-column rectangle. The diagonal of the payoff matrix A is
zero. Off-diagonal entries are 490 if the two cells share a row or column, and
1,000 otherwise. We certify 80,640 distinct supports of strict local maxima
of x^T A x on the simplex. The last line of run.py encloses the rate
beta = 80640^(1/28) of this construction, **not** the unknown optimum gamma.
Integer powering proves that beta exceeds the previous catalog lower bound
15120^(1/24). The announced cardinality is a lower bound, not a claim that
all maxima of the 28-strategy matrix have been enumerated.

## Finite proof

Choose three distinct pairs among the four rows to form a tree, and choose a
multiset of four singleton rows. The seven columns comprise those seven
masks: the corresponding support has ten cells. We use sorted column masks
as canonical representatives. Distinct representatives have disjoint
sets of permutations because different multisets cannot become equal by
reordering. For one multiset, exactly 7! divided by the product of the
multiplicity factorials different supports are generated; there is no
quotient for row permutations. Each can be checked just once because column
permutations preserve A. The verifier generates these representatives
from scratch and checks their payoffs and curvatures using only fractions.

For a support I with distinguished last strategy b, use tangent basis
e_i - e_b, i in I without b. The negative of its quadratic form has the
symmetric matrix H[i,j] = A[i,b] + A[j,b] - A[i,j], because A[b,b]=0.
Positive pivots in exact elimination establish that H is positive
definite. Hx = (A[i,b]) is the stationarity system on that face.
The verifier checks every support coordinate strictly positive after
restoring the b coordinate; all on-support payoffs equal the payoff at b,
and all off-support payoffs are strictly lower. This gives a strict
local maximum: second order is strictly negative along the face, and
off-face directions with positive off-face mass have a strictly negative
first-order contribution. More explicitly, write a perturbation as a
face tangent perturbation plus off-face mass times a bounded vector.
The quadratic cross term is O(off-face mass times perturbation size);
the negative linear off-face term absorbs it in a sufficiently small
neighborhood. Different supports give different maxima.

## Replication

One matrix gives an asymptotic bound, not just a one-size record. For k
copies, use A on each diagonal block and the constant M=1001 on all
off-diagonal blocks. Given certified maximizers y_j and values
v_j = y_j^T A y_j, choose positive block masses t_j proportional to
1/(M-v_j). The common on-support payoff is M - t_j(M-v_j);
off-support gaps within each block preserve strictness after scaling by
t_j. Write a within-support tangent variation in each block as
delta_t_j*y_j + z_j, with each z_j summing to zero and sum(delta_t_j)=0.
Cross terms within the blocks vanish by stationarity, and between the
blocks the quadratic form depends only on the masses. The tangent
quadratic form is the sum of the strictly negative face forms on z_j
and sum((v_j-M)*delta_t_j^2). It is negative for any nonzero variation.
Thus each of the 80640^k ordered choices is a distinct strict local
maximum at dimension 28k. Taking limsup gives gamma >= beta.

## Controls and comparison

A 3-by-8 rectangle with these same entry values regenerates 15,120
certified supports of the same tree form. Changing the low entry to
501 in the 4-by-7 controls yields zero certified supports of that form,
so the counter is not unconditional. We use exact powers to check both
printed decimals and strict improvement. No hardware-specific arithmetic
or floating-point tolerance is required.

The benchmark and support criterion are from Bomze, Schachinger and
Ullrich, *The complexity of simple models – a study of worst and typical
hard cases for the Standard Quadratic Optimization Problem*, Mathematics
of Operations Research 43(3), 651–674 (2018), Table 1. The 3-by-8 rook
construction is a relabeling of their size-24 circulant construction.
The verifier does not execute any third-party code.
