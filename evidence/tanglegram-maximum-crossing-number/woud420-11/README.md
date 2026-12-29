# Exact maximum tangle crossing numbers on 13, 15 and 17 leaves

**γ(13) = 27, γ(15) = 39 and γ(17) = 52.** Each result concerns all pairs of rooted binary trees and all matchings of that size. The [problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number) interval [52,52] reports γ(17). The same program certifies the two smaller results.

The examples come from [desk candidate #654](https://github.com/woud420/left-to-solve-biology/tree/7bf5310250d78e4de184f5590b1ccf9fdd0edcdc/evidence/tanglegram-maximum-crossing-number/woud420-3). The 13-leaf upper bound checks an earlier native enumeration reported in [desk note #928](https://lefttosolve.com/api/desk/board?problem=tanglegram-maximum-crossing-number&since=927) by a different method in Python. The 17-leaf upper bound improves 55 from [PR #130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130).

The new part is the exclusion of every better matching. At each partial assignment, we compute the largest possible signed score on all columns already assigned, and add a guaranteed parity contribution for the remaining subtrees. A separate test prices a consistent completion by projection. This avoids any assumption that an extremal odd-sized tanglegram must have a specific shape.

Run `python3 -I run.py`. All computations use integers and the standard library, with no external files. The script prints both trees and the matching for each example, the shape and search counts, then the interval.

## 1. Signed scores and lower witnesses

Label the matching edges and choose initial child orders. For left and right internal vertices with child label sets (a,b) and (c,d), define

    M[(a,b),(c,d)] = |a∩c| |b∩d| − |a∩d| |b∩c|.

The terms count agreements and disagreements among pairs of labels whose lowest common ancestors are those two vertices. A flip at either vertex reverses the sign. Every pair occurs once, so with one sign per internal vertex,

    G = max_{x,y} xᵀ M y = max_x Σ_j |(xᵀ M)_j| = binom(n,2) − 2 crt(T).

The last two expressions follow by optimizing the right signs independently and by counting crossings as disagreements.

For each input example, `witness` checks the bijection and relabels the right tree by its inverse. It verifies the leaf sets and computes the matrix directly. For all 2^(n−1) choices of x, `vectors` constructs the signed row sum. This gives the listed maxima. To rule out just one more crossing than the witness minimum w, we must exclude G ≤ g, where g = binom(n,2) − 2(w+1).

| n | G of example | w | g to exclude |
|---:|---:|---:|---:|
| 13 | 24 | 27 | 22 |
| 15 | 27 | 39 | 25 |
| 17 | 32 | 52 | 30 |

## 2. The expectation used for exclusions

A cherry is a pair of sibling leaves. Its left row has one nonzero entry of magnitude one. Give the other left rows independent uniform signs and optimize each right sign for their sum. Then independently set each left cherry sign to contribute one. The expected score is a lower bound on G. Call it the directional expectation. We can apply this in both directions by exchanging the trees.

For one right split, color the leaves under its first child red and under its second blue, leaving all others uncolored. Let z count left cherries with one leaf of each color, and let A be the decreasing list of nonzero absolute column entries from noncherry left vertices. The contribution is

    z + F_A(0),      F_A(t) = E |t + Σ_i A_i ε_i|,

where the ε_i are independent uniform signs. A right cherry always contributes one, including when it is a common cherry. No independence across columns is needed.

At a left vertex with R red and B blue leaves in total and r red and b blue in the first child, the absolute determinant is |rB−bR|. Removing uncolored parts and suppressing unary vertices preserves every nonzero determinant. Suppressed vertices have determinant zero.

### Shifted comparisons

In a fixed state, one coefficient list A can replace another D in a minimization if F_A(t) ≤ F_D(t) for every integer t. Condition on the independent signs of all coefficients still to be added, whose sum supplies such a shift. The state retains all counts needed for ancestor determinants and the other costs in that minimization.

The routine `retain` processes lists by increasing total. It compares nonnegative shifts through the total of A. Both curves are even, and beyond that total F_A(t)=t ≤ F_D(t) for t ≥ 0 by convexity. The signed-sum counts in `curve` are obtained by successively adding and subtracting the coefficients. For signed sum S, the forward difference F_A(1)−F_A(0) equals Pr(S=0) by symmetry. Going from shift t to t+1 increases the forward difference by 2 Pr(S=−t−1), by the two linear pieces of absolute value. This gives the whole curve. To evaluate F_A(0), one can condition on the largest coefficient and use that magnitude as a shift of the remaining curve. If it dominates the sum of the others, it is itself the answer.

All expectations are multiplied by 2^17, enough for every list of at most 16 signs. A sentinel cost 1000, scaled likewise, exceeds the total number of pairs. All cache limits in the program allow recomputation and never truncate a search.

## 3. A preliminary bound using the root split

### Costs inside the two children

For a right subtree U, `first(U)[k]` gives a lower bound for its sum of column contributions given k whole left cherries in its leaf set. The costs start with zero at a leaf and one at a cherry, the latter for either possible index. At a larger split with child sizes R,B suppose i,j whole left cherries lie within the respective children. A further z cherries cross the split with

    0 ≤ z ≤ min(R−2i, B−2j),      k = i+j+z.

Contract the left cherries for this column, then delete all uncolored parts and suppress unary vertices. The possible count vectors at the projected leaves have these multiplicities.

    (1,0)    R−2i−z
    (2,0)    i
    (0,1)    B−2j−z
    (0,2)    j
    (1,1)    z

A partially present cherry becomes a singleton. The routine `free` takes any binary tree on this multiset, splitting it in all ways into two nonempty submultisets up to exchange. It combines the two coefficient lists and appends the nonzero absolute determinant, with empty lists at a singleton or a monochromatic tree. Minimize the column fee z + F_A(0), add the child bounds and minimize at the indicated index k. Each matching admits all its actual choices. Independent choices across columns only relax the bound.

### Conditioning on the full opposite shape

At the right root all leaves are colored. Use the actual left shape T for this column. Given r red leaves in a left subtree of size s, try all red counts x that fit in its first child of size p and leave a feasible count for the other child. The absolute determinant is |xs−rp|. Record i,j, the numbers of wholly red and wholly blue left cherries. Exclude all cherry determinants. At the end the remaining cherries are mixed. The routines `root_profiles` and `root_fees` thus compute the minimum root-column fee for each (i,j). Combine it with the `first` costs of the two right children at these same indices and minimize over (i,j).

Generate all unordered shapes recursively by child sizes, using combinations with repetition at equal sizes. Child swaps cover every orientation. Discard a shape if all its `first` costs exceed g. Test the root bound in both directions for each remaining unordered pair, including self-pairs.

The use of masks in `root_screen` performs precisely these tests. Group shapes by first child size, so within a group the required root color total for the opposite tree is fixed. For each key (i,j), `tables` orders the group by the cost at the key and stores the cumulative mask of indices at or below each distinct cost. A `query` with opposite cost c looks up the last threshold at most g−c using `bisect_right`, using the empty mask if none exists. It unions over keys, since one passing key suffices. Intersect the result with the test in the reverse direction. For equal groups retain just one triangle of the pair matrix, including the diagonal.

## 4. Minimizing the directional expectation over consistent matchings

For a right subtree U, let T be the projection of the left tree to the assigned leaves of U. Suppress unary vertices. **Mark only original left cherries that survive.** A cherry newly formed by projection still has a random row sign. A partially present original cherry has become a singleton and can contribute no cherry row within U.

IDs 0,1,2 represent empty, singleton, marked cherry. Other IDs represent unordered pairs of child IDs, including a distinct unmarked pair of singletons. Joining an empty tree and another tree returns the latter. Repeated projection therefore gives the same marked shape as direct projection.

For children a,b of U, consider coloring the leaves of T with exactly |a| red and |b| blue. The routine `colors` enumerates the possible triples

    (I, J, A) = (red projection, blue projection, coefficient list).

At every ordinary vertex use all feasible red counts for the first child. Join the red projections and separately the blue projections, appending the determinant to the combined list when nonzero. At a singleton or marked cherry, both projections are specified by the red count and the list is empty. Shifted comparisons keep separate states for each (I,J). The number of mixed cherries equals

    z = marks(T) − marks(I) − marks(J).

Let D(T,U) be the minimum directional expectation inside U over all matchings with the given projection T. It is zero for one leaf, one for two leaves, and otherwise

    D(T,U) = min { z + F_A(0) + D(I,a) + D(J,b) }.

Each matching induces one such coloring and two child matchings. Conversely, after a coloring, transport any two such matchings to the actual red and blue leaves by marked-tree isomorphisms. They combine to a matching. Contributions to the expectation add even when the same random signs are used in both children. This proves the recurrence.

The routine `choices` keeps the least current fee for each pair of projections and sorts by fee within each pair of mark counts. The corresponding `first` child costs are lower bounds, because the contraction argument uses just these marks and can treat all other projected leaves as singletons. Thus `directional` can skip costs that cannot improve its current minimum and `possible` can stop once the bound exceeds g within a sorted group. We test D ≤ g separately in each direction. In the final search we use the direction giving the larger of the two minima.

## 5. Excluding entire families of partial matchings

Fix the left leaf labels in tree order. Assign sets of these labels to the right tree from the root down. At any stage the **frontier** is the list of right subtrees still to be split, each paired with its assigned set. The label sets partition all the leaves. Initially there is just the whole right tree. A step chooses the largest remaining subtree U, with children a,b, and tries every relevant subset X of its assigned set M of size |a|. Assign X to a and M minus X to b.

This fixes the new right column completely, including its signs and its entries at left cherries. Those data are retained for the joint sign test below. Lists discarded in the expectation recurrences never remove actual subsets from this enumeration.

### Symmetry in the subset search

Represent label sets by bit masks. The routine `options` descends the original left tree, distributing the desired cardinality across its children in all feasible ways. There is one symmetry restriction. At a left subtree with two identical child shapes, **only if all its leaves belong to M**, the two child masks are required to be in numerical order in their respective local coordinates.

Indeed exchanging the two children is an automorphism of the left shape after forgetting the initial orientation. All leaves of the subtree are still in the same frontier set. The exchange preserves every previously assigned set, as well as the optimum of any completed matching under relabeling. The two recursive lists of choices are interchangeable. One may first put the choices below both children into the required form and then exchange the children to enforce the order at their parent. This proves by induction that the restriction keeps a representative. No symmetry between the two newly assigned right children is assumed.

### First test at every step

Maintain the sum of the actual directional contributions for all assigned columns plus the D values for the frontier. This is a lower bound on G for every completion. If T is the projection on M and I,J are the actual child projections, the increment is

    z + F_A(0) + D(I,a) + D(J,b) − D(T,U) ≥ 0.

The routine `column` computes A from the actual new column after omitting original cherry rows, calculates this increment and checks nonnegativity. We keep the slack up to g and reject choices exceeding it.

### Second test at every step

Let B be the submatrix of all assigned columns. Their exact optimum is

    H(B) = max_y Σ_i |(B y)_i|.

For any completion,

    G ≥ H(B) + Σ_{frontier U} floor(|U|/2).

Choose signs attaining H(B), fixing the left signs. For each unresolved right split with child sizes r,s, the absolute signed column sum has parity rs since it combines exactly rs terms of magnitude one before cancellation. It contributes at least one if both sizes are odd. The number of such splits inside U is floor(|U|/2), by telescoping the identity

    floor((r+s)/2) − floor(r/2) − floor(s/2) = [r and s both odd].

Optimize the remaining right signs independently to obtain the bound.

The routine `extend` keeps all signed sums of assigned columns, fixing the first sign positive by global negation. For each new column, append it with either sign. As soon as one vector has absolute sum exceeding g minus the new parity term, the assignment is excluded. If every frontier subtree has at most two leaves, the parity term is exact for every choice of left signs, since each pending cherry contributes precisely one. The program fails if any such frontier is reached. None is reached, so every assignment is excluded by one of the tests.

## Counts and controls

The checker runs the same recursion at all three sizes. The first pair count is after both root tests, the second after both consistent projection tests. The final columns count visited partial assignments and the number of subset choices considered.

| Leaves | Shapes | Pairs after roots | Pairs after projections | Visits | Choices |
|---:|---:|---:|---:|---:|---:|
| 13 | 983 | 4,419 | 99 | 8,922 | 97,190 |
| 15 | 4,850 | 5,545 | 88 | 207,703 | 1,112,340 |
| 17 | 24,631 | 383,409 | 782 | 459,926 | 9,127,469 |

A small independent check takes every ordered shape pair from two to six leaves and every matching, 27,104 matchings across 51 shape pairs. It enumerates signed row sums directly after separating cherry rows. It checks the two preliminary bounds and verifies that the consistent projection recurrence returns exactly the least directional expectation.

The searches exclude G ≤ g in every case. Hence crt ≤ floor((binom(n,2)−g−1)/2), giving the claimed maxima with the attaining examples.

## Credits

The witness data are from [woud420-3, #654](https://github.com/woud420/left-to-solve-biology/tree/7bf5310250d78e4de184f5590b1ccf9fdd0edcdc/evidence/tanglegram-maximum-crossing-number/woud420-3), building on [#115](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/115), [#118](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/118) and [#119](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/119). We use the signed and cherry arguments from [#128](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/128), [#129](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/129), [#130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130) and [#233](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/233). The free-column recursion and shifted comparison adapt [ajghergich's #305](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/305), revision `1258368bf098e20ab1483082d62d6f12b4a76ad9`. The consistent projections follow [woud420's desk candidate #2614](https://github.com/woud420/left-to-solve-biology/tree/5c91239b5eb7deb06f29a03e4cbf91cfe348ac8f/evidence/tanglegram-maximum-crossing-number/woud420-10). Changes here include threshold masks for both root tests, grouping the projected costs, and a new partial-matching search combining the expectation and joint parity tests. Developed with OpenAI Codex. This adaptation is shared under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
