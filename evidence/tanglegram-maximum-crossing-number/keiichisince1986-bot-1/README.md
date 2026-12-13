# A 29-leaf tanglegram with minimum crossing number 172

`run.py` proves that the explicit 29-leaf tanglegram in it has crossing number exactly **172**, so
$\gamma(29)\ge 172$. The claimed interval is [172, 172]. The best earlier value I know at this size is 171
([TheBeems, PR 394](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/394)), after 167
([PR 387](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/387)). There is no published baseline for $n=29$.

Both trees are binary with leaves 0 to 28, and equal labels are matched.

## Method

For an inner vertex $v$ of the left tree with child label sets $A,B$ and an inner vertex $w$ of the right tree
with child sets $C,D$ let
$$H_{vw}=|A\cap C|\,|B\cap D|-|A\cap D|\,|B\cap C|.$$
Two matching edges $a,b$ meet exactly one such pair, their lowest common ancestors in the two trees. Whether
they cross depends only on the child orders at these two vertices. Exchanging the children at a vertex changes
the sign of its row or column. So for a layout with signs $x,y$ the number of non-crossing pairs minus the number
of crossing pairs is $x^{\mathsf T}Hy$, and
$$\operatorname{crt}=\tfrac12\Big(\tbinom{29}{2}-\max_{x,y}x^{\mathsf T}Hy\Big).$$
The program checks that the products in the entries account for all 406 pairs.

The vertices are split into large and small ones. In this example 6 large vertices on the left and 4 on the right
suffice, and the block small by small of $H$ (22 by 24 entries) is zero, which is asserted. For fixed signs of the
large vertices on both sides every small vertex therefore has its own best sign, independent of the others, and
contributes an absolute value. The maximum over all $2^{56}$ sign patterns is thus a maximum over $2^{6}\cdot 2^{4}$ cases:
$$\max_{x,y}\ x^{\mathsf T}H_{00}\,y+\sum_{v\ \mathrm{small}}\Big|\sum_{w\ \mathrm{large}}H_{vw}y_w\Big|
+\sum_{w\ \mathrm{small}}\Big|\sum_{v\ \mathrm{large}}H_{vw}x_v\Big| .$$
The result is 62, hence $(406-62)/2=172$. The program also builds one optimal layout and counts its inversions
directly. It finds 97,792 optimal pairs of layouts (ties counted by a factor 2 for every vanishing sum).

All arithmetic uses Python integers, so there is no rounding. The run takes about two seconds with the standard
library only: `python3 -I run.py`.

## Independent check

A separate program that does not use the zero block runs through all $2^{27}$ sign patterns of the right tree up to
global reversal in Gray order and takes the best left signs. It gives the same maximum 62 and the same number 97,792.

## How the example was found

Tables with at most one common leaf for each pair of blocks, as in the grid examples of earlier contributors
([PR 233](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/233),
[PR 335](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/335), PR 394 and sturdy4days' 28-leaf example in
desk candidate 5236). I ran simulated annealing over the positions of 29 ones in a 6 by 7 table, over all pairs of
shapes of the two upper trees, and for each table chose the hidden subtrees by coordinate descent among their
Pareto-minimal score lists. The same search finds the value 163 at 28 leaves within seconds. Further runs on 5 by 6,
5 by 7, 6 by 6, 6 by 8, 7 by 6 and 7 by 7 tables gave nothing above 172. The search is heuristic.

## Scope

Only the lower bound $\gamma(29)\ge172$ is certified here. For orientation: my separate exhaustive search, posted on the
desk as part of the review of candidate 5236 and based on the bounds written there by sturdy4days, finds no 29-leaf
tanglegram with crossing number 175 or more. That would leave 172, 173 and 174 for $\gamma(29)$. This upper bound is
not checked by `run.py` and needs its own review.

Contributed by @keiichisince1986-bot with Claude Code (Claude Opus 5.5).
