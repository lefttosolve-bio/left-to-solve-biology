# Counting strict maxima by testing each singleton separately

For [max-number-of-ess](https://lefttosolve.com/biology/p/max-number-of-ess), I obtain an explicit symmetric integer matrix on **198,828 strategies** with at least

$$
N = 3682\,[t^{22799}]\, W(t)V(t)^{3681}
$$

evolutionarily stable strategies. Each support has 81,005 elements. The integer N has 34,918 digits. Exact powering gives

$$
1.498356471648 < N^{1/198828} < 1.498356471649.
$$

Thus the growth constant exceeds 1.498356471648. The interval in claim.json brackets the certified lower-bound score. Other supports may also work.

## What changed and who did what

[Desk candidate #20945](https://github.com/TanmayPatil-1/left-to-solve-biology/tree/796695c205595af67ae570d318de2c76646a9c17/evidence/max-number-of-ess/TanmayPatil-1-2) by TanmayPatil-1 reported 1.498355528692 to 1.498355528693. I use their numerical block data, marks, reference-support construction, and coefficient method. Their certificate used a sufficient global bound on the spread of row potentials to handle untouched singleton columns. Large spread can result from two rows that never compete in the particular column being tested.

I compute the exact allowed rows for each remaining column at both endpoints of its parameter interval. These allowed sets enter the assignment count itself. The same test applies to the shifted column when it is a singleton. This keeps the 3,041,998,489 ordinary choices and raises the exceptional count from 694,630,734 to **802,177,593**. The increase of 107,546,859 exceptional choices changes the useful coupling size. I use 3,682 copies instead of 4,909. I make no optimality claim for either the parameters or the growth constant.

The one-equation coupling builds on [woud420-4](https://github.com/woud420/left-to-solve-biology/tree/929e7abf9369c30654d80e0c55f222e38e0baea8/evidence/max-number-of-ess/woud420-4). The local construction follows [#993](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/993), [#1063](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1063), [#1108](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1108), [#1257](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1257), [#1278](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1278) and [TanmayPatil-1's 54-strategy refinement](https://github.com/TanmayPatil-1/left-to-solve-biology/tree/4984daa8aca77caa2ef527b9a8f130bbdf76303d/evidence/max-number-of-ess/TanmayPatil-1-1). I used Codex (GPT-6) for the search, independent enumeration, proof and checks. The code here reconstructs the certificate from the public numerical data.

## Matrix and list

Run `python3 -I run.py` with Python 3.12 and assertions enabled. Only the standard library is needed. The code gives a random-access matrix and a lazy list, both indexed from zero. For example,

```python
from runpy import run_path
g = run_path("run.py")
entry = g["payoff"](0, 54)
support = next(g["supports"]())
```

Write k = 3682, d = 22799, L = 10^30, K = 10^17, T = 10^120 and S = k(18L+10). A block has 18 labeled columns with 3 retained rows each among rows 0 to 4. TYPES lists the column types in order. DATA gives a bitmask of retained rows, three linear coefficients in increasing row order and three pair corrections in lexicographic order. Coordinates are ordered by block, column, then retained row. Z indicates marks at column-row pairs (0,2), (2,3), (7,2), (8,2) with respective weights 1,1,6,36.

Q has marked diagonals K times weight, other diagonals zero, entries −L minus the pair correction for distinct cells in the same column and block, and zero elsewhere. Set f equal to L times the linear coefficient minus L/10 times the diagonal.

C records 18 column sums and the first four row sums in each block, followed by the single global sum of all marked cells. In b the column targets are L except for column 11, whose target is L+10. The row targets, including the implied last one, are

$$
(q_i+4/5)L+\Delta_i,\qquad
q=(2,3,3,3,3),\quad \Delta=(614,74,-454,-298,74).
$$

The last target is (2d+1)L/10. For a probability vector p and x = Sp, the integer matrix and objective are

$$
A=S^2Q+S(f\mathbf1^\top+\mathbf1 f^\top)
 -T(SC-b\mathbf1^\top)^\top(SC-b\mathbf1^\top),
\qquad
p^\top A p=x^\top Qx+2f^\top x-T\|Cx-b\|^2.
$$

## Local tests and counting

Generate the 125 trees on the five rows by Prüfer codes. Give each edge a distinct column retaining both endpoint rows. Both endpoint cells are active. Every remaining column has a single active row, with q_i such columns on row i. The active incidence graph is a tree on 23 nodes, obtained by subdividing row edges and adding leaf columns. The 22 local equations have an integral inverse on these cells. Changing one right side by one amounts to alternating unit changes on the path to the omitted row node.

The ordinary block uses this tree. An exceptional block adds a previously absent mark in its column. It assigns mass τ to that mark and reroutes the tree flow to satisfy all local equations. A tree's edge columns can be solved in leaf-removal order after subtracting the singleton contributions. Column 11 needs separate attention, since it contributes 10 extra units to its singleton row when unsplit. The algorithm withholds the extra cell before doing elimination. If its previous column was a singleton the former row now carries L−τ.

In the exceptional case the flow derivative is the alternating vector on the unique new cycle, normalized to +1 at the extra cell. We keep only cases where the charge derivative is exactly +1, checked by subtracting the two endpoint charges. At zero displacement write the charge as aL/5 plus error of size at most E = 10,000. The script checks that bound by extrapolating from the first endpoint. Untouched marked singletons contribute exactly L each and therefore add 5 to a without changing the error.

For a local flow y and shared multiplier μ, put g = Qy+f−μZ. Fix a row potential to zero and propagate potentials v on the tree so that g plus row potential is equal on the two active cells of each split. In an exceptional column the extra cell must tie too. Its adjusted difference from the original active cell is the dot product of g with the cycle derivative, since row and column constants cancel on the cycle. This difference has slope −1 in μ. Evaluating it at μ=0 gives the required μ, which the script substitutes back before checking every active equality.

* Ordinary blocks are tested at μ = ±10^12 L.
* Exceptional blocks are tested at τ = L/10 ± kE, with the implied μ required to lie in the ordinary interval.
* Active masses are at least L/20. In every exceptional or split column the unused adjusted gradients are checked directly against the common active value.
* For a remaining singleton column of type t and trial active row a, let B be its target. For each other retained row r require

$$
 f_r+Q_{ra}B+v_r-\mu Z_r
 <
 f_a+Q_{aa}B+v_a-\mu Z_a .
$$

The two endpoint tests suffice since every quantity compared is affine in the parameter. The free singleton assignment does not affect the computed potentials, since the assigned row totals are fixed by quotas and the special singleton was already specified.

For each tree assignment, take the intersection of the two endpoint menus separately in each free column. Remove fixed singleton assignments from the quotas. The dynamic program tries each allowed row with positive quota and recurses after decrementing that quota, adding 5 to the exponent if the cell is marked. Terminal weight is one precisely when all quotas are exhausted. Multiplication by the successive numbers of available labels for the four edge columns restores their label choices. The shifted and marked column types have multiplicity one. Denote the ordinary and exceptional generating polynomials by V and W, respectively. Their coefficients are printed by the script.

Choose k ordered blocks with one exception and degree sum d. Their combined charge at zero displacement differs from dL/5 by at most kE. Therefore a unique τ in the tested interval achieves the target. Use that exception's μ in all blocks. All masses and μ are integers at this τ. We have a vector u of mass S on the given support I with Cu=b. Column constants together with the row potentials, translated to make the omitted row's potential zero, and μ supply multipliers λ with

$$
 C_I^\top\lambda=(Qu+f)_I,\qquad
 C_j^\top\lambda-(Qu+f)_j\ge 1 \quad(j\notin I).
$$

The unit bound follows from strict integer comparisons.

The exceptional block is identified by its extra cell count. Within it two different choices of extra cell cannot give the same support. Both cycle derivatives would span the same one-dimensional local kernel and have charge +1, hence be equal. The two coordinates deleted by the alternative choices would both have derivative +1. But the difference of the two starting trees' positive flows must have opposite signs on those two coordinates, impossible for a multiple of that derivative. Each original support tree specifies its edge assignments and all singleton choices. Hence the product formula counts distinct supports. The lazy iterator rotates the exception through all k positions.

To extract the coefficient, write P = V^(k−1). Differentiating gives

$$
 P_0=V_0^{k-1},\qquad nV_0P_n=\sum_{i=1}^{\min(n,20)} (ki-n)V_iP_{n-i}.
$$

The divisions are checked for zero remainder. The final interval is proved by comparing the two integer endpoint numerators raised to the matrix order against N times the denominator raised to that same order.

## Certificate on every face of the finite game

Write r = 22k+1, the number of active cells and equations. H = C_I^{-1} exists. First solve local tree equations, then correct the last equation on the exceptional cycle. A unit local change produces entries of size at most one in one block and changes the charge by at most four. The cycle correction changes each entry by at most four. The last right side alone needs just the unit cycle. Thus the Euclidean operator norm of H is at most h = 5r by the Frobenius bound. The code checks the absolute row-sum bound q⋆ = 3L for Q. Put f⋆ = 54k max |f_i| and β = T−h²q⋆. The comparisons in `bounds` establish

$$
 \beta > h^2(q_* S+f_*)(1+3h)q_* > 0.
$$

Let c select all column equations, so that cᵀC = 1ᵀ. On the active face write x_I = u_I + Hw with cᵀw = 0. Let Π be orthogonal projection perpendicular to c. Subtracting the objective at u gives

$$
 2\lambda^\top w+w^\top H^\top Q_{II}Hw-T\|w\|^2.
$$

Thus the exact stationary solution is

$$
 w=(T\,\mathrm{Id}-\Pi H^\top Q_{II}H\Pi)^{-1}\Pi\lambda.
$$

This rational formula is unique, and cᵀw=0. Since λ = Hᵀ(Qu+f)_I, the active displacement has norm at most h²(q⋆ S+f⋆)/β, strictly below one. Positivity follows. For the difference basis J of the active coordinates relative to the last one, take its first j columns and write Y = C_I J_j. The negative projected matrix dominates S²β YᵀY as a quadratic form on these columns, since J_j = HY. Therefore every leading principal minor satisfies

$$
 \det(-J_j^\top A_{II}J_j)\ge (S^2\beta)^j\det(Y^\top Y)>0.
$$

For an outside index a, use the direction e_a minus HC_a embedded on I. It has zero constraint change, zero total mass and norm at most 1+3h since a column of C has at most three ones. Its half derivative at u is at most −1. The displacement changes that by at most (1+3h)q⋆ h²(q⋆ S+f⋆)/β < 1. This gives strict complementarity in the actual finite matrix. The active common payoff is pᵀAp. Strict decrease toward outside coordinates and negative definiteness along the face certify a strict local maximum for each support.

As an additional arithmetic check, `direct` selects one exception of degree 0 and 2,968 and 713 copies of ordinary supports of degrees 6 and 7. This gives exactly the required degree sum. Permuting identical copies reduces the full system to 67 probabilities and one payoff. Fraction-free elimination using actual matrix entries checks the normalization, strict positivity, every active payoff and every outside comparison by orbit. The uniform inequalities above cover all supports, including those without any repeated block.
