# The maximum tangle crossing number on 18 leaves is 62

This certificate addresses the exact-value clause of [the problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number) at $n=18$. It makes no claim about other sizes or the asymptotic deficit.

The example of [chambersmason, PR #95](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/95) gives the lower bound. The new part is the upper bound. We show that every matching of two rooted binary trees on 18 leaves has a layout with at most 62 crossings. The previous interval was $[62,63]$ in [TheBeems, PR #233](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/233).

Run `python3 run.py` with Python 3.12. The program uses only the standard library. The last line gives the exact interval. All counts and comparisons are integers. The program multiplies each expectation by $2^{18}$, enough for every sum of at most 17 independent signs.

## The attaining example

The program prints the two trees in Newick form. Match equal labels from 0 to 17. A bit represents the order of each unordered pair of labels. Swapping the children of a vertex changes precisely the bits whose lowest common ancestor is that vertex. On each side, these sets of bits partition the 153 pairs. The program generates all $2^{17}=131072$ left layouts. For each, it counts disagreements with the initial right order in each right set and takes the smaller of that count and its complement in the set. The right swaps are independent, so the sum is exact. The minimum over the left layouts is 62.

## Turn the upper bound into a sign problem

Give every internal vertex an initial child order. Let $A_{uv}$ count agreements minus disagreements in this order among label pairs whose lowest common ancestors are $u$ on the left and $v$ on the right. A swap reverses the order of exactly those pairs at its vertex. Thus for any fixed matching the maximum signed agreement is

$$G=\max_{x_u,y_v\in\{-1,1\}}\sum_{u,v} A_{uv}x_u y_v
=153-2\,crt(T).$$

We exclude $G\le 27$. Since $G$ is odd, this gives $G\ge 29$ and $crt(T)\le 62$.

A *cherry* is a vertex whose two children are leaves. Each left cherry row has a single entry of magnitude one. Choose the signs of the other left rows independently and uniformly. Optimize the right signs for these rows, then set each left cherry sign to contribute one. This yields a lower bound for $G$ by taking the expected score. Dependence between columns is harmless because we sum expectations. The same argument applies with left and right exchanged.

For a right split, color the leaves under its first child red and those under its second child blue. Transfer the colors to the left by the matching. Leave the other leaves uncolored. For any left split whose children have red and blue counts $(r_1,b_1)$ and $(r_2,b_2)$, the column entry is the determinant $r_1 b_2-r_2 b_1$. This counts the two ways a red-blue pair can straddle the split with opposite signs. Let $z$ be the number of red-blue left cherries. These are exactly the left cherry rows optimized at this column. Let $c$ list the nonzero magnitudes from all other left rows. The column contribution to our bound is

$$z+F_c(0),\qquad F_c(t)=\mathbb E\left|t+\sum_k c_k\epsilon_k\right|,$$

with independent fair signs. A right cherry always contributes one. If its leaves form a left cherry too, this one comes from $z$. Otherwise it comes from a single remaining unit entry. This counts common cherries exactly once.

## First screen over all shapes

For each right subtree, store a lower bound for its sum of column contributions, indexed by the number of left cherries entirely contained there. A leaf has cost zero at index zero. A cherry has cost one at either index zero or one.

Suppose the children of a larger split have sizes $a,b$ and contain $i,j$ whole left cherries respectively. A further $z$ left cherries can cross the split, where $0\le z\le\min(a-2i,b-2j)$. Contract all left cherries for this column. Delete uncolored parts and suppress vertices with only one colored child, which have determinant zero. The remaining leaves of this projected tree have the following count vectors.

| Count vector | Multiplicity |
|---|---:|
| $(1,0)$ | $a-2i-z$ |
| $(2,0)$ | $i$ |
| $(0,1)$ | $b-2j-z$ |
| $(0,2)$ | $j$ |
| $(1,1)$ | $z$ |

A cherry with just one colored leaf becomes a single unit vector. A contracted cherry's count vector preserves its contribution at every ancestor. In particular, each same-color pair counted in a child stays together above that child.

`free_profiles` allows *all* binary trees on this multiset. Each split partitions the five multiplicities into two nonempty submultisets. One order suffices because we take absolute determinants. Combine the two child lists and append the nonzero magnitude of the determinant of the two vector sums. A single vector or a monochromatic subtree has an empty list. Minimize $z+F_c(0)$ over these lists, add the two child costs and minimize at index $i+j+z$. Every matching supplies one of the allowed choices at each step. Different splits may attain their minima at inconsistent matchings. This can only decrease the bound.

The program generates all 56,011 unordered rooted full binary shapes by child sizes, using unordered pairs with repetition for equal sizes. Child swaps cover all orders, and the argument allows arbitrary matchings. Group each right shape by its cherry count and each possible left cherry count with root cost at most 27. Pair groups with reversed counts, allowing equal shapes. Both directions must pass. This leaves 51 unordered shape pairs.

## Second screen with a fixed opposite shape

Repeat the same subtree calculation for each pair, now using the actual left shape to price each column. `fixed_profiles` splits the red and blue counts over the two left children in all ways that fit. At a left cherry, record one of the counts $i,j,z$ if both leaves are colored and omit its determinant. At every higher vertex add the children's three counts and append the nonzero absolute determinant. The resulting $i,j,z$ have exactly the meanings in the first screen. Price a column only with lists for its required counts. The test at a right cherry stays the same. Again take both orientations. The smallest rejecting bound among the 50 exclusions is $435/16>27$.

**Safe list deletion in both screens.** A coefficient list needs to survive only if it may lower the minimum. Within the same state, the program can drop list $d$ in favor of list $c$ if $F_c(t)\le F_d(t)$ at every integer shift. In any later merge, condition on the signs of the coefficients outside this list. Their sum supplies just such a shift, and ancestor determinants depend only on the color totals. The program counts signed sums by adding and subtracting each coefficient. Both curves are even. It checks shifts from zero through $\sum c_k$ when $\sum c_k\le\sum d_k$. Above this range $F_c(t)=t\le F_d(t)$ by symmetry and convexity. The fixed-shape test keeps separate lists for the Boolean condition used below.

## The last shape pair

Both shapes are $(B,(B,B))$ with $B=(T,T)$ and $T$ the three-leaf tree. Call each copy of $B$ a block and each copy of $T$ a triple. At the right split $(B,B)$, flag a coloring if **any** left triple has red and blue counts different from $(1,1)$. The fixed-shape recursion computes this flag by logical OR. Require the flag at this one split and leave all other splits unrestricted. The lower bound becomes $109/4>27$. Hence if $G\le27$, each left triple must meet each of the three right blocks once. The remaining uncolored leaf of the triple goes to the third block. By symmetry each right triple also meets each left block once.

1. There are no common cherries. Each side has six cherries. Their twelve units can be taken independently after all other signs are set, since no cherry row meets a cherry column in a nonzero entry.
2. The remaining vertices on each side are six triple roots, three block roots, and two vertices above the blocks. Each triple root compares a singleton with the two leaves of a cherry. Its two comparisons go only to vertices above the opposite blocks. If both comparisons go to the same vertex, their signs agree because the other two leaves are on the same side of that split. The nonzero magnitudes are therefore $(2)$ or $(1,1)$. Each has mean absolute signed sum at least one. Randomize the two opposite signs and optimize the six triple signs to get at least six. Exchanging sides gives another six on disjoint signs.
3. A left block and a right block intersect in two leaves, one from each triple on both sides. They give a single coefficient of magnitude one between those block roots. Every triple meets each opposite block once, so a block root has zero determinant against either opposite vertex above the blocks. Each block meets each opposite block twice, so the determinants between vertices above blocks also vanish. This accounts for all remaining entries.
4. The block roots thus form an independent $3\times3$ sign matrix. Random signs on one side and optimized signs on the other give mean $3\cdot(3/2)=9/2$.

The three sets of signs are disjoint, so the bounds add. We obtain $G\ge12+6+6+9/2=57/2>27$, the required contradiction.

## Credit

The signed agreement, cherry and column methods build on [t-choudhury, #128](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/128), [#129](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/129), [#130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130) and [TheBeems, #233](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/233). PR #233 used the child counts $i,j$ to limit how many pairs could cross the split. Here we also use $i,j$ when minimizing the column contribution for each $z$. We minimize over projected trees, compare shifted absolute means and force the triple distribution for the last shape pair. We use the [PR #95 witness](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/95) unchanged. Developed with OpenAI Codex. Attribution and adaptations under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
