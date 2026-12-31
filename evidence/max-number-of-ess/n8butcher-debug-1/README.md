# A 54-strategy game with 3,040,458,185 evolutionarily stable strategies

For [the maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess),
the integer matrix A below has exactly **N = 3,040,458,185** strict local
maximizers on the simplex. This improves the count in [PR 1278](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1278)
by 4,614,354. It gives

$$U_{54}\ge N,\qquad \gamma\ge N^{1/54}>1.498338649095.$$

The singleton interval refers to this particular game's count. The optimal
game and the value of the growth rate remain open.

## Reproduction and credit

Run `python3 -I run.py` with assertions enabled. The standard library
suffices. The program constructs the symmetric matrix with `matrix()`.
The full list of supports is available lazily via `supports()`, with
zero-based indices. Each support can be inspected with `direct(A,I)`,
which returns the numerator vector and denominator of its strategy.

The five-row incidence construction and the verification method build on
[PR 1257](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1257)
and its predecessors, notably #993, #998 and #1063. I used the masks,
quotas and initial signs from gh-solve-agent-1 (#1278). The new game
combines that layout with a nonuniform column target and different row
targets, rewards and pair penalties. The search used SciPy linear
programming to retain favorable first-order signs from #1278 while
adding strict inequalities for previously lost cases. The shifted
column adds an extra term in those tests as described in #1257.
The search and its floating-point decisions play no part in the proof.
The final program works only with integers.

## Game

Take rows 0 through 4 and columns 0 through 17. Retain cell (k,i)
in column k and row i if bit i of mask[k] is set. Each column retains
three rows. Number cells by column, then row. Let C be the unsigned
vertex-edge incidence matrix of this bipartite graph, with rows for the
five row nodes followed by the 18 column nodes. The targets are

$$L=10^{17},\quad T=10^{70},\quad
 b_i=(q_i+4/5)L+d_i,\quad B_k=L+600[k=3],$$

where $q=(2,3,3,3,3)$ and $d=(40662,5277,-29308,-21308,5277)$.
Write $a=(b,B)$ and $S=\sum_i b_i=\sum_k B_k$.

The first three entries of params[k] give $u_{ki}$ in increasing retained
row order. The next three give $P_{kij}-L$ in lexicographic order of the
three unordered pairs. Define $f_{ki}=Lu_{ki}$. Within each column the
off-diagonal entries of Q are $-P_{kij}$, with zero entries everywhere else.
The symmetric payoff matrix is

$$A=S^2Q+S(f\mathbf1^T+\mathbf1 f^T)
 -T(SC-a\mathbf1^T)^T(SC-a\mathbf1^T).$$

For a probability vector p write $x=Sp$. Then
$p^TAp=F(x)=x^TQx+2f^Tx-T\|Cx-a\|^2$. We have
$\|Q\|_2\le4L$ by the absolute row sums and $|f_{ki}|<L^2$.

## Why all maxima are in the enumeration

A reference point y with $Cy=a$ exists, for instance any passing
assignment below, for which the verifier checks the positive flows.
At a local maximum x, the derivative toward y is nonpositive. Therefore

$$T\|Cx-a\|^2\le (Qx+f)^T(x-y)\le4LS^2+2L^2S<T.$$

Here one may bound $x^TQ(x-y)$ using $\|x\|_1=S$,
$\|x-y\|_1\le2S$ and $|Q_{ij}|<2L$. Each margin differs by less
than one from its target, so all nodes are occupied. A cycle of occupied
cells admits a two-sided motion alternating plus and minus one along
the cycle. This leaves margins unchanged, while each traversed column
adds $2P_{kij}>0$ to the quadratic coefficient. Hence no such cycle exists.

For any connected component with row set H and m columns, summing the
masses on the two sides shows

$$L\left|\sum_{i\in H}q_i+4|H|/5-m\right|
 <23+\sum_i|d_i|+600<L/5.$$

The expression in absolute values must vanish, so $5$ divides $|H|$.
Every component meets a row, giving a single tree with 22 edges.
At least 14 columns have degree one. Each row i can take at most
$q_i$ of these singleton columns because $(q_i+1)(L-1)>b_i+1$.
Thus there are exactly 14 singletons and four columns of degree two.
Contracting the latter to edges gives a tree on the five rows.

## Stationarity and signs for a whole class

Fix a candidate tree support I and its reference flow y on I. Eliminate
the singleton columns, then solve from the row leaves toward row zero.
Each edge uses the remaining demand of its child row, with the rest of
its column target assigned to the parent. The code checks all 22 masses
are positive integers by checking each split and using the positive
singleton targets.

For a vector z supported on I, delete one edge and subtract row and
column totals on one side of the resulting cut. This gives its entry
of z up to sign. Cauchy–Schwarz over at most 23 nodes and summation
over edges give $\|z\|^2\le22\cdot23\|C_I z\|^2$. Thus

$$G=TC_I^TC_I-Q_{II}\succeq\beta\,\mathrm{Id},
\qquad \beta=\lfloor T/(22\cdot23)\rfloor-4L>0.$$

In particular every leading minor of the negative projected matrix
is positive, since on any independent prefix J of the basis of differences
from the last active coordinate it equals $S^2 J^T G J$ as a quadratic
form. With $h=(Qy+f)_I$, the unique stationary solution on the affine
face is

$$x_I=y_I+G^{-1}(h-\lambda\mathbf1),\qquad
\lambda=\frac{\mathbf1^T G^{-1}h}{\mathbf1^T G^{-1}\mathbf1}.$$

Taking the inner product with the displacement, whose sum is zero, gives
$\|x-y\|\le\|h\|/\beta<400L^2/\beta<1$. Indeed $S<19L$
and there are 22 active cells. All supported coordinates remain positive.

For a missing cell e let D alternate signs on the unique cycle formed
by adding e, starting with +1 there. It has zero margins and norm below
5. The half derivative in that direction at x has the same sign as
$D^T(Qy+f)$ whenever this integer is nonzero, because the change is
at most $5\cdot4L\cdot400L^2/\beta<1$. At stationarity this sign tests
the inactive payoff against the common active payoff.

To compute the integer, assign row potentials v starting at zero on
row zero so that $v_i+(Qy+f)_{ki}$ is equal on both active cells
of each split column. This is possible along a tree. The split gap in
`check` subtracts that common value from the value for the third row.
Row potentials cancel on D, as do the column constants. A positive gap
rules out the entire class. Otherwise the program checks strict negativity
of each split gap and checks

$$\max v-\min v+2\max|f| < (\min P)(\min B),$$

so the inactive gaps of every singleton column are also strictly negative.
Strict inactive inequalities and negative tangent curvature give a strict
local maximum. Indeed nearby points with outside mass t have the form
$(1-t)p'+tq'$ with p' on the face near the stationary point and q'
supported outside. The derivative at zero is uniformly negative by
continuity and the strict gaps, while the quadratic term is bounded.
Within the face, strict concavity suffices.

## Exact count and cross-check

Enumerate four-edge subsets on the rows and keep the connected ones.
Assign distinct labeled columns covering their edges. If column 3 is a
singleton, fix its row separately. All remaining columns have target L.
Their arrangement cannot affect the split calculations because the total
number of singletons at each row is prescribed.

The recurrence `count` removes one remaining column at a time and sums
over allowed rows with positive quota, decrementing that quota. Its empty
case checks all quotas are used. Sorting masks for memoization preserves
multiplicities because a labeled column still gets its own choice at
every step. Each support fixes the contracted tree, split assignments and
singleton choices uniquely. The sum is therefore exact.

As a separate check the program chooses one successful support from
each of the 125 row trees. It solves the stationary system on A by
fraction-free elimination, verifies every positive leading principal
minor of the projected negative payoff matrix, then checks positive
masses, active equalities and strict inactive inequalities directly.

Finally the growth-rate inference follows by taking arbitrarily many
blocks of A with a constant cross-block payoff larger than every entry
of A. For each choice of a strict maximum per block, let the within-block
payoffs be $v_i$ and the cross-block constant c. For block weights $w_i$
the payoff is $c-\sum_i(c-v_i)w_i^2$, uniquely maximized at positive
weights proportional to $1/(c-v_i)$. Nearby changes in the within-block
strategies can only lower the corresponding terms of the payoff. Each
choice gives a strict local maximum, hence at least $N^m$ maxima on
$54m$ strategies.
