# An order-54 game with 3,035,843,831 ESSs (growth rate 1.4982965), and per-n records for 13 to 24 strategies

Problem: [`max-number-of-ess`](https://lefttosolve.com/biology/p/max-number-of-ess). The interval in `claim.json` is for the
order-54 game (main target, lower bound on gamma). The same program also certifies the per-n records listed below.

# Main target: the order-54 game (Part 2 of run.py)

**Result.** An explicit symmetric integer matrix A of order 54 (built exactly by `run.py` from the formula below) has at least
**N = 3,035,843,831** evolutionarily stable strategies (strict local maximisers of p^T A p on the simplex), so
gamma >= N^(1/54) > **1.498296507424**.
Best earlier claim known to us: 3,028,564,896 at n = 54, rate 1.498229902868 (PR 1257). Benchmark: 15120^(1/24) = 1.493303.

## Files

- `run.py` - two exact certificates in one program (Python 3.12, standard library, one core). Part 1 certifies the per-n records
  listed further below. Part 2 builds the order-54 matrix A, checks the hypotheses of the lemma below, decides every class of
  candidate supports and counts them, then tests one support for each of the 125 row trees directly on A. The last line is
  `{"interval": [N, C(54,27)]}` for the order-54 game; the upper end is the trivial Sperner bound. In the official Docker sandbox
  (one CPU) Part 2 alone took 45 s, the whole program about 6 minutes on a slow laptop.
- Cross-checks run outside this folder: a sampler that shares no code with `run.py` drew 800 candidate supports uniformly and tested
  each directly on A with exact fractions (775 pass, consistent with the exact fraction 0.96472); one random support from each of
  1,500 passing classes was tested the same way (1500 of 1500 are ESSs); a separately written count of all candidate supports gives
  the same total, 3,146,862,188.

## Construction

Five rows, W = 18 columns; column c keeps the three rows in its 5-bit mask. A strategy is a kept cell (row i, column c), n = 54.
Masks (one per column): `7 7 11 11 13 14 14 21 21 22 22 25 26 26 26 28 28 28`; quotas q = `2 3 3 3 3`.
Put L = 5*10^11, S = 18 L, T = 10^42. C is the 23 x 54 row/column incidence matrix and b the vector of targets: row i gets
q_i L + 4L/5 + D_i (sum D = 0), each column gets L. Q has the entries -P^c_ij = -(L + p^c_ij) between two cells of one column and
0 elsewhere; f = L u. The small integers p, u, D are in `run.py`. Then

    A = S^2 Q + S (f 1^T + 1 f^T) - T (S C - b 1^T)^T (S C - b 1^T),

so for x = S p on the simplex p^T A p = F(x) = x^T Q x + 2 f^T x - T |C x - b|^2.

**Candidates.** Take a spanning tree on the five rows, put its four edges on four different columns (a "split" column has two active
cells), and give each other column one active cell so that row i receives q_i of them. The support I is a spanning tree of the
bipartite row/column graph with r = W + 4 = 22 cells. It carries exactly one y with Cy = b: a subtree H of rows below a split column
receives L - |H| L/5 + sum_{h in H} D_h through it, and the other cell of that column gets the rest. These are integers, and
`run.py` checks that they are at least 1. Different choices give different supports.

## Lemma (proof along the lines of PR 1257, written out again with our constants; its numerical hypotheses are asserted in `constants()`)

Let pm = max P, um = max |u|, H = L(pm + um), qn = 2 pm, s = ceil(sqrt(r+1)), beta = floor(T/(r(r+1))) - qn. Suppose beta > 0,
sH < beta and s^2 qn H < beta. Let I be a candidate with flow y >= 1. For an inactive cell e let D_e be the alternating cycle vector:
+1 on e, then alternating signs on the tree path that closes the cycle. If the integer g_e = D_e^T (Qy + f) is negative for every
inactive e, then I is the support of an ESS of A.

*Proof.* (1) For v on I, removing the edge a of the tree splits the graph in two parts; the difference between the row sums and
the column sums of C_I v on one part is +-v_a. By Cauchy-Schwarz v_a^2 <= (r+1)|C_I v|^2, hence |v|^2 <= r(r+1)|C_I v|^2.
(2) |Q| <= qn (absolute row sums, three cells per column), so G = T C_I^T C_I - Q_II >= beta > 0 as a quadratic form. F restricted
to I has Hessian -2G, so it is strictly concave there; in particular A is negative definite on the tangent space of the face.
(3) F has a unique stationary point x on {supp in I, sum = S}: Gx = T C_I^T b + f_I - lambda 1. With Cy = b and h = (Qy + f)_I this is
G(x - y) = h - lambda 1. As 1^T(x - y) = 0, beta |x-y|^2 <= (x-y)^T h, so |x-y| <= |h|/beta. The other cells of a column carry at most
L in y, so |h_a| <= H and |x-y| <= sH/beta < 1 <= min y. Hence x > 0 on I.
(4) C D_e = 0, so D_e has sum 0 and the half-derivative of F at x along D_e is D_e^T(Qx + f). All active payoffs are equal and D_e
has the single inactive entry +1, so up to a positive factor this is payoff(e) minus the common active payoff. D_e has at most r+1
entries +-1, so |D_e| <= s, and replacing x by y changes the value by at most s qn sH/beta < 1. The value at y is an integer; if it is
negative it is <= -1, so it stays negative at x. So the inactive payoffs are strictly smaller, and with (2) and (3) x/S is a
strict local maximiser, i.e. an ESS. QED

**Evaluating g_e.** Choose row potentials v so that v + Qy + f is constant on the active cells of each column (solved along the
row tree). For an inactive cell (k,c) next to the active cells of its column, g = v_k + (Qy+f)_kc - (v_i + (Qy+f)_ic) with (i,c) active.
So the test involves only the tree, the types of the four split columns, and for each other column its type and its row.

**Counting.** Columns with identical data have one type. For every one of the 125 row trees and every assignment of types to its
edges, `run.py` computes the potentials, tests the third cell of each split column, and for each type finds the rows in which a
single active cell passes all tests. The number of completions with row counts q is computed by exact dynamic programming over the
labelled columns, and multiplied by the number of ways to choose the labelled split columns. The sum over the passing classes is N.
In total there are 3,146,862,188 candidates in 16,052 classes; N is 96.47% of them. Candidates that fail are simply not counted.
Only the lower bound U(A) >= N is claimed.

## How it was found

At leading order (p = u = D = 0) every candidate is a strict local maximiser, except that some comparisons are exact ties: a two-edge
branch c-i (column b), i-j (column m) where column m also keeps row c. First-order data u, p, D turn each tie into the sign of a linear
form, so one has to choose the data so that the tied candidates lost have the smallest total weight.
1. `ceilk.cpp`: simulated annealing over the multiset of masks for the number of candidate trees; `LIST` output gives the best layouts.
2. `eg.cpp`: for a layout, maximise the exact count over the data by weighted exchange. It keeps a feasible set of strict inequalities,
   inserts a violated one, solves the least-norm problem (Lawson-Hanson NNLS); if infeasible, the Farkas multipliers name a conflicting
   subsystem and a cheap member of it is dropped; accept by simulated annealing. First all columns with the same mask share data
   (few constraints), sometimes with a random split into two groups, then a polishing run gives each column its own data.
3. `mk2.py` rounds to integers and fills in the template `cert2.py`, which gives `run.py`.
The value of the count from the C++ search equals the exact count from `run.py`. `tri.cpp` (a general optimiser with a different
enumeration, by pivoting) reproduced the search's counts on another layout of the family.

## Sources and credit

The five-row construction with three-cell columns is not ours. It comes from earlier pull requests to this problem: PR 993 and 998 (as
credited in PR 1257), 1063, 1104 and 1257, and from the 4x7 grid game of PR 53. PR 1257 also described the tie formula, the perturbation
argument and a "weighted exchange" search. We read these pull requests as text and ran none of their code. New here: a mask layout with more candidate
trees (3,146,862,188 against 3,133,606,384), found by our own layout search, our own parameters found from random starts by our own exchange program
with column grouping, and our own certificate program. The formula for A, the r(r+1) bound and the
perturbation estimate |x-y| <= |h|/beta follow PR 1257, and the exchange idea is also the one it names; we wrote the lemma out again
with our own constants and implemented everything ourselves. (While testing the exchange program we ran it from random starts on the
layout of PR 1257 too, to see how good it is; that run is not part of the result.) No parameters of earlier solutions were used in the search; no shifted
column margin (the new ingredient of PR 1257) is used.
Benchmark 15120 at n = 24: Bomze, Schachinger and Ullrich, the published value named by the problem.

## Established / not established

- Established by exact arithmetic plus the lemma above: U(A) >= N for this matrix, and the rate.
- Not established: the exact value of U(A), optimality of the layout or of the parameters, and any limit rate above N^(1/54).
- The comparison with "best earlier claim" refers to the pull requests we could read on 2026-12-24. We read the proof of PR 1257 but did
  not rerun it and did not rebuild its matrix; our programs reproduce its total number of candidates.
- `run.py` was also run under the contract's Python 3.12 in the official Docker sandbox (tools/biology_run.sh): certified.

# Per-n records (Part 1 of run.py)

For the [partnership game problem](https://lefttosolve.com/biology/p/max-number-of-ess), six explicit symmetric
integer matrices give lower bounds on U_n, the largest number of ESSs of a symmetric n x n game:

| n | certified here | best earlier count we found | source of the earlier count |
| --- | --- | --- | --- |
| 13 | 173 | 167 | #909 |
| 16 | 572 | 570 | #893 |
| 18 | 1308 | 1285 | #879 |
| 21 | 4530 | 4452 | #881 |
| 22 | 6740 | 6720 | open pull requests |
| 24 | 15360 | 15186 | open pull requests (15120 published, Bomze-Schachinger-Ullrich) |

Part 1 of `run.py` certifies these six orders and stops with an error, without printing an interval, if any check fails.

### Scope

These are per-n records only; the growth rate is the order-54 game above. No optimality is claimed for any n. The matrices
may have further ESSs that are not listed. The earlier counts are taken from open pull requests as of 24 December 2026.

### Credit

The matrix for n = 16 comes from a search that started from the published matrix of mrcoven94 in #893, which builds on
woud420's simplex section candidates. The matrices for n = 13, 18, 21, 22 and 24 were found from random
starts (no published matrix as a seed), with a structured search inspired by public candidates: the simplex-section idea
and grids of interchangeable columns plus special cells come from woud420 and from #53 (jaykobdetar), #272 (green87945),
#899, #903 and #907 (mrcoven94), #1132 (0thomas) and #1216 (PengbiaoXuEPFL).

### How the matrices were found

A matrix is written as A = M (R - K G^T G) with K large, so that ESSs correspond to vertices of a section of the simplex
{x >= 0, sum x = 1, G x = 0} that are strict local maxima of the reward R. For n = 13, 18 and 24 the strategies form
several interchangeable columns of equal cells plus single cells (for n = 13: two columns of 4 plus 5 single cells;
n = 18: four columns of 3 plus 6; n = 21: five columns of 3 plus 6; n = 22: five columns of 3 plus 7; n = 24: six columns of 3 plus 6), and G and R are kept invariant under swapping the
columns, which shrinks the search space. A floating-point search annealed the number of section vertices, pushed the
geometry across walls x_i = 0, refitted G and R by BFGS so that all vertices become strict local maxima, and the result
was rounded to integers. The search plays no role in the proof: the final matrices and all supports are embedded in
`run.py`.

### Exact lower bound

All arithmetic uses integers and `fractions.Fraction`; there is no rounding, so the numerical error is zero. For every
listed support I the program checks the three conditions of the contract:

1. Gauss-Jordan elimination on the bordered system A_II x = v 1, sum x = 1 finds a nonzero pivot in every column, so the
   solution is unique, and every coordinate of x is positive.
2. (Ax)_j < v strictly for every j outside I.
3. With b the last index of I, the matrix with entries -(a_ij - a_ib - a_bj + a_bb), for i, j in I without b, represents
   -A_II on {u : sum u = 0} in the basis e_i - e_b. All its elimination pivots are positive, so it is positive definite
   and A_II is negative definite on that hyperplane.

Together these make x a strict local maximizer of x^T A x on the simplex, that is, an ESS. The program also checks that
A is an integer symmetric matrix and that all supports are distinct. Distinct supports give distinct ESSs, so the number
of listed supports is a lower bound on U_n.

### Tools

The search, the program and this text were produced with Claude Code (claude-opus-5-6). The supports were also checked by
separately written exact checkers, including a fraction-free integer one; for n = 13 an exhaustive scan of all 8191
supports finds exactly the 172 listed. The checkers reject deliberately corrupted matrices.

## Tools (both parts)

The searches, both certificates and this text were produced with Claude Code (model claude-opus-5-6).
