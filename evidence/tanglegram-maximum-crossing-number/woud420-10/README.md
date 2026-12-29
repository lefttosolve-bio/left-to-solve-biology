# The exact maximum tangle crossing number on twenty leaves

**γ(20) = 78.** The interval [78,78] is for the unrestricted maximum in the [problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number). The attaining example is [jaykobdetar's PR #52](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/52). The new result is a universal upper bound, improving 80 from [t-choudhury's PR #130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130).

The key step is to keep **both projected trees** when assigning a split. This lets us optimize a lower bound on signed agreement over consistent matchings at every level. Only four pairs of shapes survive. The same method with a condition on subtree sizes forces the first two matchings into complete 4 by 5 grids and the other two into four permutations of five labels each. These small structured cases admit stronger layout arguments.

Run `python3 -I run.py`. The certificate uses integer arithmetic and the Python standard library. It prints the witness in Newick form with matching by equal labels, the principal counts and the interval.

## 1. Signed agreement and the attaining example

Fix initial orders at the internal vertices. Given a left split with child sets a,b and a right split with child sets c,d, use the common matching labels to set

    M[(a,b),(c,d)] = |a∩c| |b∩d| − |a∩d| |b∩c|.

The two terms count agreements and disagreements for pairs of labels whose lowest common ancestors are these vertices. A flip at either vertex negates their contribution. Every pair occurs once, so the largest signed score is

    G = max_{x,y} xᵀ M y = max_x Σ_j |(xᵀ M)_j| = 190 − 2 crt(T),

with one sign per internal vertex. To establish the upper bound on crossings it suffices to exclude G ≤ 32.

For the PR #52 witness, `splits` and `matrix` check the labels and compute M. The routine `vectors` enumerates all signed row sums, with + before − for each sign. We use it separately on the first nine and last ten rows and add each pair of resulting vectors. The first half of the first list fixes the first sign positive, by simultaneous negation symmetry. This evaluates all 2^18 relevant choices and gives G = 34. The minimum number of crossings is thus 78.

## 2. A directional expectation

A cherry has two leaf children. Its left row contains one nonzero entry of magnitude one, since it controls just one pair of labels. Assign independent uniform signs to the other left rows and optimize each right sign, ignoring the cherry rows for now. Set each left cherry sign last to contribute one. The expected total gives a lower bound on G called the directional expectation. It also applies in the opposite direction, with the two trees exchanged.

Color the leaves below the first child of a right split red, and those below the second blue. Ignore the other leaves. A mixed left cherry has one red and one blue leaf. Write z for their number and A for the list of nonzero absolute entries at the other left vertices, excluding all left cherries. The contribution of this right column to the expectation is

    z + F_A(0),      F_A(t) = E|t + Σ_i A_i ε_i|,

for independent uniform signs ε. This counts a common cherry only once. A right cherry contributes one whether or not it is common. No independence between different columns is needed.

If a left vertex has R red and B blue leaves, with r red and b blue under its first child, its absolute determinant is |rB−bR|. Deleting uncolored parts and suppressing unary vertices leaves all nonzero determinants unchanged. A suppressed vertex has zero determinant. This observation will let us project the left tree separately for each right subtree.

### Safe reductions of coefficient lists

Lists are stored in decreasing order. Within the same state, `retain` may discard a list D in favor of A if F_A(t) ≤ F_D(t) at every integer t. In any later merge of the lists, condition on the independent signs outside this list. Their sum supplies an integer shift. The state retains the data for the ancestor determinants and all other costs used in that recurrence. Thus the smaller curve cannot worsen a minimization.

We process lists by increasing total magnitude. By symmetry both curves are even, and above the sum of A the first curve equals t for t ≥ 0, while the other is at least t by convexity. It suffices to compare through the sum of A. Starting with one count at zero, `curve` adds and subtracts each coefficient to get exact signed-sum counts. If S is this signed sum, the first forward difference of F_A at zero is Pr(S=0) by symmetry. Moving from shift t to t+1 increases the forward difference by 2 Pr(S=−t−1), by the two linear pieces of absolute value. This computes the whole curve with integers scaled by 2^20, sufficient for at most 19 signs. For F_A(0), when the largest coefficient is at least the sum of the others it gives the answer directly by averaging over its two signs.

## 3. Two preliminary exclusions

Generate all unordered rooted binary tree shapes by increasing leaf count. Pair smaller shapes of complementary sizes, taking unordered pairs with repetition at equal sizes. Child swaps cover all plane orientations. There are 293,547 shapes at size 20.

**Free columns.** For each right subtree U, `first(U)[k]` bounds its total column contribution from below given k whole left cherries among its leaves. A leaf costs zero. A right cherry costs one for either possible k. For a larger node let the two children have R,B leaves, containing i,j whole left cherries. A further z cherries can cross the child split, with

    0 ≤ z ≤ min(R−2i, B−2j),      k = i+j+z.

Contract all left cherries for this column and project onto the colored leaves. Single colored leaves of partly present cherries are singletons. The projected leaves have the following (red,blue) counts with multiplicities.

    (1,0)     R−2i−z
    (2,0)     i
    (0,1)     B−2j−z
    (0,2)     j
    (1,1)     z

Contracting cherries preserves counts at their ancestors. The contribution from the removed cherry rows is z. The routine `free` takes every binary tree on this multiset by splitting it in every way into two nonempty submultisets, keeping just one order. It merges the two coefficient lists and adds the nonzero absolute determinant. Singletons and monochromatic subtrees give empty lists. Add the least possible column contribution to the two child bounds and minimize at index k. Different columns may use inconsistent trees, which can only lower the minimum.

Group each shape U by its number of cherries and by each possible k with bound at most 32. Pair groups with reversed counts, using unordered pairs with repetition for the equal-count groups. Every shape pair with G ≤ 32 must pass in both directions. There are 443,149 pairs left.

**Conditioning on the root split.** For the right root all leaves are colored. Use the actual opposite shape T for this column, while retaining the earlier bounds on both right children. On a left subtree of size s with r red leaves, try all feasible red counts x for its first child of size p. Its determinant magnitude is |xs−rp|. Record the counts of wholly red and wholly blue left cherries, omitting their determinants and those of mixed cherries. At the end the remaining cherries are mixed. The routine `root_profiles` implements this recursion and `root_bound` combines the resulting fees with the child bounds at exactly the corresponding indices i,j. Testing both directions leaves 296 shape pairs.

## 4. Consistent projections

For a right subtree U keep the left tree projected onto its matched leaves, suppressing unary vertices. **Mark only its surviving original left cherries.** A new cherry formed by projection still has a random row sign and must be distinguished. A partial original cherry has been reduced to a singleton. It cannot contribute a cherry row inside U.

The IDs 0,1,2 denote the empty tree, a singleton and a marked cherry. Other IDs represent unordered pairs of child IDs, including the separate ID for an unmarked cherry. Joining an empty subtree to another subtree returns the latter. In particular repeated projection works by the same rules as projecting directly.

For a projected tree T and a right split with r leaves under its first child, `colors(T,r)` enumerates the possibilities for

* the projection I onto those r red leaves,
* the projection J onto the remaining blue leaves,
* the coefficient list A for the current column, excluding the marked cherries.

At an ordinary internal vertex distribute the red count among its children in every way that fits. Merge the coefficient lists using |xs−rp| as before, joining the two red projections and separately the two blue projections. At a singleton or marked cherry return the projections specified by the red count, with empty list. The number of mixed cherries is exactly

    z = marks(T) − marks(I) − marks(J).

For children U₁,U₂ of U the recursion in `directional` now computes

    D(T,U) = min { z + F_A(0) + D(I,U₁) + D(J,U₂) },

starting with zero at a leaf. The minimum uses all the above colorings. Each matching supplies one of them. Conversely, after a coloring, any matchings inside the two children combine to a matching of the original subtree. One can transport each matching to the actual colored leaves by the corresponding marked-tree isomorphism. Since the expectation is additive across columns, the random signs shared between levels do not introduce another condition. The list reductions keep separate states for every pair of projections. Thus D is the exact minimum directional expectation over the possible matchings. Minimizing in the opposite direction separately still gives a necessary test for G ≤ 32.

### The four remaining pairs

Let A₄ be the balanced four-leaf shape and C₄,C₅ the corresponding size-four and size-five caterpillars. Write P for the five-leaf shape splitting into a cherry and a triple, Q for a leaf paired with A₄. Write X[Y] for replacing every leaf of X with a copy of Y and write H for a cherry. Set p=P[H] and q=Q[H].

Only the following unordered pairs survive both directional tests. The program compares canonical unordered shapes, including multiplicities.

| Left | Right |
|---|---|
| C₄[C₅] | C₅[C₄] |
| A₄[P] | P[A₄] |
| (q,p) | (p,p) |
| (p,p) | (p,p) |

### Testing a necessary distribution of colors

The optional parameters k,h of `colors` set a flag if **any** subtree of the current projected tree with k leaves has a red count different from h. The flag is combined by logical OR and retained separately when pruning lists. The routine `violation` minimizes the directional expectation subject to at least one failed test. When the current split fails, both children use the ordinary D. When it passes, require a violation in one of the two children and use ordinary D for the other. For a root-only test, a pass gives no candidate. An impossible state has cost 1000 before scaling, safely above 190, the number of pairs bounding any actual score or sum of column expectations.

## 5. The two grids

Consider the first two rows, written X[Y] and Y[X]. The four copies of Y on the first side are rows and the five copies of X on the second side are columns. Project the second tree to follow splits of the first tree above the rows. At a subtree covering k rows, with h of them in its first child, test that every size-k subtree of the projection has h red leaves. Stop at a single row.

Initially k=4 and the size-four subtrees are exactly the five columns. Whenever the test passes, both child projections preserve every column, now with h or k−h leaves respectively. All vertices strictly above the columns cover at least two of them, and all proper subtrees of a column are smaller. Thus the size test continues to identify the columns correctly. Passing every test means each row meets each column exactly once. The least directional expectations allowing a failure are 2171/64 and 271/8 respectively. Both exceed 32. It remains to bound the crossings of complete grids.

For each two rows and two columns, the two diagonal pairs of matches contribute exactly one crossing between them. This accounts for all pairs differing in both coordinates and gives 60 crossings. The other two costs are independent. For pairs in a common column, choose the outer order of the four rows on the first side, optimizing each of the five attached four-leaf trees separately on the other side. Pairs in a common row use just the other outer order and the four five-leaf attachments.

For each shape the function `side` tests every permutation of labels of one attachment. With the outer shape fixed, for each outer sign vector it optimizes all attachment signs by absolute column sums. Maximizing the sum of the minimum crossing counts over the label permutations gives the following values, summed over the 8 or 16 outer orders.

| Outer and attachment shape | Maximum sum |
|---|---:|
| C₄ | 10 |
| C₅ | 40 |
| A₄ | 12 |
| P | 44 |

Averaging over the common outer order for each direction and rounding down separately, even the larger bounds give at most

    60 + floor(5·12/8) + floor(4·44/16) = 78.

## 6. Two halves with five cherries each

For each of the last two pairs, test the root split in both directions, with k=2, h=1. The minimum directional expectations allowing a failure are 71/2 and 281/8 for the third pair, and 139/4 in both directions for the fourth. Thus if G ≤ 32, every cherry on either side is split by the opposite root.

Each cherry row or column now has its sole unit entry at the opposite root. The two roots have zero determinant against every other noncherry vertex, since each child of that vertex is a union of cherries and hence perfectly balanced across the root. We may realize the twenty cherry units independently of the remaining signs.

Place the tree (p,p) on the left. The remaining eight vertices per side are the internal vertices of the two five-leaf shapes above their cherries, excluding the overall root. In each intersection of a left half with a right half there is exactly one label per cherry in either half. The matching there is therefore a permutation of five labels. The corresponding 4 by 4 block of the remaining signed matrix is exactly the determinant matrix of those two five-leaf shapes under that permutation. Every entry counts only labels within that intersection.

Fix one right half of shape P or Q above its cherries. Try both permutations connecting it to the two left halves, independently, giving (5!)² possibilities. For each choice record its optimized contribution at each vector of the eight left signs, fixing the first sign positive by global negation. There are 128 coordinates. At each coordinate add the two signed row-sum vectors, then sum the absolute values over the four columns. The signs of the four right columns are shared by both blocks, so the addition precedes taking absolute values.

Removing repeated profiles leaves 2,548 possibilities for P and 1,584 for Q. The two right halves have disjoint column signs. Thus G ≤ 32 would require a pair of profiles whose sum at **every** coordinate is at most 12, after the twenty cherry units. The routine `compatible` stores a bit mask per coordinate and threshold, with one bit per second profile at or below the threshold. For each first profile it intersects these masks using threshold 12 minus its coordinate value. No profile pair survives, either for P,Q or for P,P.

This excludes G ≤ 32 in both remaining cases. Together with the two grids and the attaining example this proves γ(20)=78.

## Cross-check and credits

As an independent small check, the program takes all ordered shape pairs from two through six leaves and every matching on each. It averages optimized column scores by direct signed row-sum enumeration after separating cherry rows. It verifies that the first two screens are lower bounds and that the consistent projection recurrence returns the exact minimum of these expectations.

The free-column calculation, shifted comparison and preliminary shape screen adapt [ajghergich's PR #305](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/305), revision `1258368bf098e20ab1483082d62d6f12b4a76ad9`, to twenty leaves. Changes include the difference recurrence for the curves and separate conditioning on the fully colored root. The two-child projection recurrence, tests at successive projection sizes and final permutation exclusion are new here. The signed agreement and cherry bounds build on [#128](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/128), [#129](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/129), [#130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130) by t-choudhury and [#233](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/233) by TheBeems. The PR #52 example is transcribed into nested tuples without changing the matching. Related grid methods appear in [#184](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/184), [#256](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/256) and desk notes #2546 and #2591. Developed with OpenAI Codex. This adaptation is shared under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
