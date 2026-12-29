# A 1023-leaf tanglegram with minimum 259655 crossings

This is an explicit new non-power-of-two witness for the problem
[largest crossing number of a size-n tanglegram](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).
It proves gamma(1023) >= 259655, not an exact value of the unrestricted maximum.
The interval refers to the minimum of the particular witness, as specified
by the contract. The program prints two Newicks, a matching, attaining
orders, and the exact interval. The known general upper bound in the problem
statement gives gamma(1023) <= floor(C(1023,2)/2 - 1023/4) = 261120.

## Construction and credit

The two starting trees are perfect binary trees of height 10, with 1024
leaves. The matching is the explicit mathematical permutation from
[PengbiaoXuEPFL, PR #1215](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1215),
building on NickPlaysCrypto's digital prefix construction and woud420's
Walsh boards. We retain its permutation as mathematical data, not its
implementation or claimed proof. Delete the left leaf labelled zero and
the matching right leaf labelled zero. Suppress the resulting unary
parents. Renumber the remaining leaves by subtracting one. This deletion
produces a different size, and the exact check below is for the new
witness, not the existing 1024-leaf one. Searches of open and closed PR
bodies for 1023 and 1,023 in the problem returned no result; the problem
explicitly permits a first verified baseline for non-power-of-two sizes.

## Exact certificate

Let n=1024 denote the original number of leaves. Use heap indices for
internal vertices, with root 1, and leaf x at n+x. For each unordered
pair x<y of retained left leaves, add +1 or -1 to A[u,v] according to
whether their right partners are in increasing or decreasing reference
order, where u and v are the LCAs of the two left and the two right
leaves, respectively. An ordered pair's crossing status is changed
by flipping precisely its LCA on one side. Consequently, for flip
signs X[u],Y[v] in {-1,+1}, the signed count of agreement minus disagreement
is X^T A Y. The desired minimum is (binom(1023,2)-max X^T A Y)/2.
Keeping a dummy sign at the suppressed parent does not change this
quantity: no remaining pair has it as LCA.

The signed matrix is regenerated from the literal matching, not assumed
from the original construction. The verification checks that outside
complementary-depth blocks, entries vanish except possibly for pairs
of ancestors of deleted leaves. In this instance these ancestors are
vertices 1,2,4,...,512 on each side. Every vertex at depth i belongs
to exactly one complementary-depth block, with opposing depth 9-i.
Each such block is a sign matrix except for a single zero at the
exceptional ancestor pair (the first row, first column).

Fix the signs of the two exceptional nodes of one block. All its
other nodes occur nowhere else. By simultaneously negating every
sign of the block, the only two distinct conditional optimization
problems are X[0]=1,Y[0]=1 and X[0]=1,Y[0]=-1. Their maxima p and q
are computed exhaustively: enumerate all signs on the smaller side
of the block, with the prescribed first sign; for every unprescribed
sign on the other side use the sign of its integer linear field.
All blocks have a smaller side of size at most 16. The sign matrix
columns are represented as bit masks to evaluate these linear fields
exactly by signed Hamming dot products; the zero entry is corrected
by subtracting its temporarily restored +1 contribution. The
conditional maxima have the same parity (each sum has the parity of
the total absolute coefficient weight). For any prescribed exceptional
signs x,y the resulting block maximum is therefore
(p+q)/2 + ((p-q)/2)xy.

Substitute each of those exact expressions into the original objective.
The remaining problem is the sum of constants plus a 10-by-10
integer bilinear form on the exceptional ancestor signs. This is also
maximized exhaustively: enumerate all left signs (the first can be
fixed by simultaneous reversal), then independently maximize each
right coordinate. Because each complementary block's other variables
are disjoint, all its conditional optima can be attained simultaneously.
The verifier reconstructs all signs and checks their signed sum against
the resulting exact maximum. It also generates the actual orders and
independently recounts crossing pairs as inversions of the matched
sequence, obtaining the same minimum.

## Reproduction

From this directory run `python3.12 -I run.py` with assertions enabled.
Only the Python standard library is used; all certificate decisions,
including pair counts, are exact integers. The checker has no need
to import or trust any external solver, the source matching's claimed
minimum, or the original implementation.
