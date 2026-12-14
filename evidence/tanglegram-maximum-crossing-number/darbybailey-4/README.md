# Three ternary tanglegrams with exact layout minima

Darby Bailey (@darbybailey), with OpenAI Codex. CETRISx2, 14 December 2026.

The [question](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number) asks for the maximum γ(n) of the minimum number of crossings over all layouts. Each row below gives an explicit witness, hence a **lower bound** for γ(n). The primary interval is the exact two-sided minimum for the 49,152-leaf pair. The three unrestricted maxima remain open.

| Leaves | Maximum signed agreement | Minimum crossings | Comparison |
|---:|---:|---:|---|
| 12,288 | 32,784 | 37,729,272 | 12 more than [woud420, PR 301](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/301) |
| 24,576 | 67,104 | 150,955,248 | Intermediate construction |
| 49,152 | 137,048 | 603,898,964 | 276 more than Qwert-ly, desk #7278, reviewed in #8292 |

The 49,152 example changes the 3+11 binary depths of #7278 to 6+8 and tiles a coupled ternary layer. The smaller example replaces the 16 × 384 block of PR 301 with three translates of a new character table, lowering its maximum from 1236 to 1224 in each orientation. We searched over eight additional points in seven binary dimensions. For each table we precomputed its optimized score on 256 representatives and tested sums of three translates. Only the final points and shifts enter the proof.

## Reproduction

Run `python3 -I run.py > out` with NumPy and assertions enabled. The first three lines list sizes, block maxima, sums and minima. Decode the penultimate line as follows. Both trees use zero-based Newick labels. Entry x in matching names the right partner of left leaf x.

```python
import base64, json, lzma, pathlib
payload = pathlib.Path('out').read_bytes().splitlines()[-2]
records = json.loads(lzma.decompress(base64.b64decode(payload)))
for record in records:
    pathlib.Path(str(record['n'])+'.json').write_text(json.dumps(record))
```

## Why the optimum separates

Write A = 64, B = 64, 128 or 256 and n = 3AB. The left tree has a perfect binary top on A groups. Each group splits as (0,(1,2)), with each of the three bundles containing a perfect tree of B leaves. Exchange A and B on the right. In group pair (i,j) use a permutation of the three bundles. Each bundle contains exactly one leaf for each opposite group.

At two internal vertices the table of child intersections has counts a,b,c,d in row order. The difference between agreements and crossings for pairs separated at precisely these lowest common ancestors is ad−bc. Swapping children negates the score at that vertex. Summing the resulting bilinear form counts every pair exactly once, as in [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309) and [PR 256](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/256). The minimum is half the difference between the pair count and the maximum signed score.

Top versus top and top versus middle determinants vanish by uniform counts. A bottom node lies in a single bundle and has at most one leaf matched to a given opposite group, so its determinants against middle or bottom nodes vanish. The remaining blocks are middle versus middle and each top versus the opposite bottom.

For a top with h bits the opposite bundle receives the h-bit group label in reverse bit order. At bottom depth l we XOR the next bit with an entry depending only on the bundle, the previous l bottom bits and the first k = h−1−l top bits. Given complementary prefixes totalling h, recover the missing top bits from the last specified bottom bit backwards. The code checks each such partition. Thus at depth sum h−1 a box has two matches in opposite child corners, with determinant the prescribed sign. Below this sum all four counts agree and above it the box has at most one match. Each top flip occurs in exactly one matrix and each bottom flip in exactly one matrix. These matrices and the middle block use disjoint flip sets, so all maxima can be realized simultaneously.

## Binary matrices

A bit in a column mask denotes a minus sign. For r rows, row mask x gives best score Σ_c |r−2 popcount(x XOR c)| by independent column choices. A repeated column list multiplies the maximum by its multiplicity.

* Through eight rows we use all columns modulo negation uniformly and check all row signs.
* For 16 rows at the two smaller orders the columns have bit i equal to the parity of P[i] AND j for j from 0 through 127, XORed with the corresponding bit of 0, 106 × 256 or 143 × 256. For 32 rows we retain the Walsh shifts of PR 301. At the largest order we use the 16- and 32-row point sets of [sturdy4days, PR 543](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/543) three times each.
* To exhaust row masks close the base columns under negation and check distinctness. An XOR translation preserving this set preserves the optimized sum. Gaussian elimination of such translations allows clearing pivot bits from high to low. All assignments on the remaining coordinates are tested. Completeness of the translation subgroup is unnecessary. Each signed partial sum has absolute value at most 32 and each unrepeated score is at most 8192. The signed 8-bit and 16-bit arrays respectively are exact. Scalar mask scores are recomputed with Python integers.
* For r = 64 or 128 use the 64-square Walsh matrix repeated vertically r/64 times. Walsh orthogonality and Cauchy–Schwarz bound the absolute sum for one square by 64 times 8. The triangle inequality gives 8r for the stack. The row sign from the parity of the products of bit pairs (0,1), (2,3), (4,5) attains this value, checked directly.

## Coupled ternary block

Use the 64-letter design WORD from PR 301, with index i XOR (j mod 64). The middle matrix consists of B/64 horizontal copies of a single 128-square matrix H. Its (i,j) block has size two and equals M(i XOR j), formed by the three pair comparisons between bundles. Each M is symmetric. For every six-bit h the program computes the Walsh sum W of M with signs (−1) raised to the bit dot product with h. With P₀ = diag(20,12), both P₀ + W and P₀ − W are positive semidefinite by their diagonal entries and determinants. The Walsh characters form an orthogonal basis, and substitution of j = i XOR t diagonalizes this block convolution. Hence D ± H are positive semidefinite for D the 64-fold block diagonal of P₀.

Apply D−H to x+y and D+H to x−y, then add. This gives 2 xᵀHy ≤ xᵀDx + yᵀDy = 4096 for sign vectors. The zero-frequency check certifies equality with every flip positive. These same signs attain equality for every copy sharing its left rows, giving 2048 B/64. Finally the checker builds actual orders from all optimizing flips, checks the leaf bijections and counts inversions with a Fenwick tree independently of the score sums. No floating-point estimates enter the certificate.

The construction also follows the complementary-prefix work of NickPlaysCrypto (desk #384), green87945 ([PR 260](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260)) and woud420 ([PR 294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294)). Desk candidates and prior PRs are credited for their reported results irrespective of review status.
