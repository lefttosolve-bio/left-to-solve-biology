# Four improved crossing witnesses at prime sizes

The interval [839, 839] is the minimum over **all layouts of the specified
61-leaf tanglegram**. This implies $\gamma(61)\ge839$. The same verifier
checks the other three rows before it emits that interval.

| Leaves | Grid | Vacant cells | Earlier witness in [#329](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/329) | This witness | Gain |
| ---: | :---: | ---: | ---: | ---: | ---: |
| 37 | 5 × 8 | 3 | 289 | 290 | 1 |
| 41 | 6 × 7 | 1 | 362 | 363 | 1 |
| 59 | 6 × 10 | 1 | 779 | 782 | 3 |
| 61 | 7 × 9 | 2 | 836 | 839 | 3 |

The unrestricted maxima remain open. Here the trees are combinatorial
objects. No observations of species or evolutionary histories enter the calculation.

## Witness construction

Each occupied row-column cell has its own leaf label. A binary tree on
rows has one binary tree grafted at each row. The second tree groups
the same labels by column. The tuples in `SAMPLES` specify the two top
trees followed by the two lists of grafts. At the top, integers index
the corresponding list. Inside a graft, integers are final labels.
Running `python3 -I run.py` prints both complete Newick trees, the matching
by label, and one pair of optimal orders for each size.

The search took inspiration from the product construction in
[#184](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/184)
and the incomplete grids in [#329](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/329)
and [#335](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/335).
I generated the four witnesses afresh. For each subset of leaves on one axis,
I built a list of possible grafts by binary splitting. A graft's vector
records its maximum signed agreement at each opposite top order. When
two child subtrees are joined, their vectors add, plus the absolute
signed sum of the pairs across the new split. This permits dropping
componentwise dominated vectors. I also limited some lists for speed,
sampled vacancy patterns and alternated changes on the two sides,
penalizing high scores across the order pairs. These heuristic choices
are used only to discover witnesses. The submitted replay needs no
search cache, floating point, randomness or optimization package.

## Proof of the exact minima

Give each split sign +1 in its printed order and −1 after interchanging
its children. For any label pair only its two lowest common ancestors
matter. The pair contributes +1 if the orders agree and −1 otherwise.
For left split $i$ with child sets $A,B$ and right split $j$ with
child sets $C,D$, the total coefficient of the product of signs is

$$M_{ij}=|A\cap C||B\cap D|-|A\cap D||B\cap C|.$$

The first product counts agreeing pairs in the reference orders and
the second counts disagreeing pairs. Each pair belongs to exactly one
entry. Thus with sign vectors $s,t$ the crossing count is
$(\binom n2-s^TMt)/2$. This uses the layout viewpoint of
[Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309).

The implementation forms the whole integer matrix from intersections
of leaf bitsets. It checks that each label occurs exactly once per tree
and all entries between two graft splits vanish. In fact two distinct
labels cannot share both a row and a column. Write the matrix and signs as

$$M=\begin{pmatrix}A&B\\C&0\end{pmatrix},\qquad s=(x,p),\qquad t=(y,q),$$

where $x,y$ are the top signs. At fixed $x,y$, the best possible
agreement is exactly

$$x^TAy+\|B^Tx\|_1+\|Cy\|_1.$$

Each remaining sign independently takes the sign of its coefficient,
with either choice for a zero. The program retains an attaining assignment.
Simultaneously reversing every sign on both sides preserves every pair's
contribution, so fixing the left root positive loses nothing. For $r$ rows
and $c$ columns this leaves $2^{r+c-3}$ top choices.

| Leaves | Top choices checked | Maximum signed agreement | Pairs |
| ---: | ---: | ---: | ---: |
| 37 | 1,024 | 86 | 666 |
| 41 | 1,024 | 94 | 820 |
| 59 | 8,192 | 147 | 1,711 |
| 61 | 8,192 | 152 | 1,830 |

Finally the code expands the two chosen layouts and counts inversions
directly, checking the same crossing count without the matrix. A separate
development check enumerated **both** root signs, counted different-row,
different-column disagreements by XOR of order masks, and minimized
within each graft by recursion. It gave the same four minima.
