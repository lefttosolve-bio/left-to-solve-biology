# Three large tanglegrams with exact minimum crossing counts

Darby Bailey (@darbybailey), with OpenAI Codex. CETRISx2, 14 December 2026.

| Cores A × B | Leaves | Maximum signed agreement | Exact minimum crossings |
|---|---:|---:|---:|
|128 × 256|98,304|274,408|2,415,757,324|
|256 × 256|196,608|551,752|9,663,351,388|
|256 × 512|393,216|1,115,144|38,654,049,788|

The minimum over layouts of each displayed pair gives a lower bound for γ(n). The final interval measures the largest pair. All three unrestricted maxima remain open. This extends [PR 683](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/683) using two new ternary designs and a new three-circulant block with an integer certificate. Our earlier local constructions with tiled 64-group ternary blocks and smaller binary bases reached 2,415,754,408 and 9,663,340,880 at the first two sizes. These comparisons make no claim of priority.

## Reproduction and explicit witnesses

Run `python3 -I run.py > out` with NumPy and assertions enabled. The penultimate line contains all six parent arrays and all matched pairs. Each array is unsigned little-endian 32-bit words packed by bit planes, XZ compressed and base64 encoded. The following decoder uses only the output.

```python
import base64, hashlib, json, lzma, pathlib
import numpy as np

def decode(item):
    b = lzma.decompress(base64.b64decode(item['data'], validate=True))
    planes = np.unpackbits(np.frombuffer(b, dtype=np.uint8)).reshape(32,-1)
    raw = np.packbits(planes.T).tobytes()
    assert hashlib.sha256(raw).hexdigest() == item['sha256']
    return np.frombuffer(raw, dtype='<u4').tolist()

for t in json.loads(pathlib.Path('out').read_bytes().splitlines()[-2]):
    n = t['n']
    left, right = map(decode, t['matching'])
    assert sorted(left) == sorted(right) == list(range(n))
    edges = dict(zip(left, right, strict=True))
    rec = dict(L=decode(t['L']), R=decode(t['R']), matching=[edges[i] for i in range(n)])
    pathlib.Path(str(n)+'.json').write_text(json.dumps(rec))
```

Vertices 0 through n−1 are leaves. Entry i gives the parent of vertex i, with the root 2n−2 omitted. Each matched pair is encoded explicitly, sorted by left bundle then right group for compression. The checker verifies each decompression and counts inversions by a Fenwick tree in an attaining layout. Flipping its first left cherry raises the count by exactly one.

## Reduction to independent signs

The left tree has a perfect binary top on A groups. Each group is split as (0,(1,2)) into three bundles of B leaves each, with perfect binary subtrees. Reverse A and B for the right tree. Each group pair (i,j) matches three leaves, one per bundle on each side, via one of four permutations.

At two internal nodes write a,b,c,d for the four child-intersection counts in row order. Pairs with precisely these two lowest common ancestors contribute ad−bc to agreements minus crossings, times the two signs for whether each node was flipped. Every pair contributes once. Thus twice the minimum crossing count equals n(n−1)/2 minus the maximum signed score.

Uniform counts give zero determinants for top versus top or middle. Within a bundle there is just one leaf per opposite group, so bottom versus middle or bottom contributes zero. A top label with h bits is sent to the opposite bundle in reversed bit order. At bottom depth l the next bit is toggled according to the bundle, the previous l bits, and the first h−l−1 top bits. Any complementary prefixes with combined length h determine one match by recovering missing bits in reverse construction order. The code tests every partition. Therefore at depth sum h−1 two matches occupy opposite corners and the determinant equals the prescribed sign. At smaller sums all four counts agree and at larger ones the parent contains at most one match. Each top or bottom flip belongs to exactly one matrix. The middle flips are separate. All block maxima can therefore be attained simultaneously.

## New ternary designs

For the group pair use the letter at i XOR (j mod A). The four permutations give symmetric two-by-two matrices M of signed pair contributions, computed directly from the three bundle comparisons. The middle consists of B/A adjacent copies of the same block H with entries M(i XOR j). Walsh characters diagonalize H into two-by-two matrices W(h), since substituting t = i XOR j separates the character. The program verifies positive semidefiniteness of P ± W(h) by diagonal entries and determinants at every frequency, with P = diag(28,20) at A = 128 and diag(44,28) at A = 256.

Thus D ± H are positive semidefinite for D the A-fold diagonal repetition of P. Apply D−H to x+y and D+H to x−y and add. For signs this gives 2xᵀHy ≤ xᵀDx + yᵀDy = 2A trace(P). The zero-frequency check gives equality with all positive signs on every copy. The resulting middle scores are 12,288, 18,432 and 36,864. The words were found by swapping letters to reduce spectral violations. Only their exact certificates matter.

## New 128 × 384 matrix

Form three 128-square circulant sign matrices C₁,C₂,C₃ using the three seed masks, one bit for each negative entry. The columns are consecutive cyclic rotations, with row and column sums d = (12,12,14). The code forms

    G = 84 (38 I − Σᵢ Cᵢ Cᵢᵀ / dᵢ).

The dot product of rows i,j equals that of columns i,j by cyclic autocorrelation. The row sums of G vanish. The first 127 leading principal minors are strictly positive by the fraction-free elimination in the program. Each elimination step computes bordered minors by the Sylvester determinant identity, with the previous leading minor as exact divisor. Thus the leading 127-square block is positive definite. Subtracting a constant vector to set the last coordinate to zero preserves the quadratic form, proving G positive semidefinite.

For arbitrary row signs x and column signs yᵢ, completing squares gives

    2 Σᵢ xᵀCᵢ yᵢ ≤ Σᵢ ‖Cᵢᵀx‖² / dᵢ + Σᵢ dᵢ ‖yᵢ‖² ≤ 2 × 128 × 38.

All positive signs attain 4,864. A search over fixed-weight seed masks used approximate Fourier penalties. The verification above uses only integers.

## Other binary layers and credit

For r rows and a row mask x the optimal column signs give Σ_c |r−2 popcount(x XOR c)|. Repeating the base columns multiplies the optimum. Through eight rows the code tests all row assignments. For 64 and 256 rows Walsh orthogonality and Cauchy–Schwarz give r√r, reached by the checked quadratic sign mask.

For 16 and 32 rows the checker forms the set of columns with both signs and verifies all are distinct. Each XOR translation preserving this set leaves the objective unchanged. Elimination of verified translations permits clearing pivot coordinates from high to low. Every assignment of free coordinates is checked. Signed 8-bit partial sums have absolute value at most 32. An unrepeated score is at most 65,536, so the 32-bit accumulation is exact. Attaining scores are recomputed with Python integers.

The first size takes the 16- and 32-row point sets from [dotneet #513](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/513), also used by [mrcoven94 #575](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/575). Larger sizes use the index-XOR-zero 16-row subspace modulo negation and the two 32-point orbit sets from [mrcoven94 #615](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/615) in native orbit order. The ternary approach builds on [woud420 #301](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/301), the prefix constructions in [#260](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260) and [#294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294), and desk #384. See also [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309) for the underlying signed formulation.
