# A size-172 obstruction for quaternary edit codes

The claim is **120 ≤ E₄(6,3) ≤ 171**. The upper bound also holds for
Hamming distance three. A second result explains a limitation of the
ordinary Schrijver relaxation for the actual edit graph. Its integer
part is exactly 179.

This builds on PR #459 by mrcoven94-1, which proved the upper bound
172 using sign characters and integer projections. We also credit
PR #237 by evnsnclr for earlier work on this problem. The new step
is to split the proof according to whether the full-support energy
vanishes. The two cases use different arithmetic restrictions.

Run `python3 -I run.py` with Python 3.12. The verifier uses standard
library integers throughout. Its last line is the sole interval claim.
All checks raise exceptions on failure, including under `-O`.

## Why 172 words are impossible

Substituting the differing letters gives an edit script of length
equal to the Hamming distance. It therefore suffices to rule out a
Hamming code C of size M = 172. Any larger code contains such a subset.

Identify the alphabet with two-bit vectors. A character is a product
of signs $(-1)^{u_i\cdot x_i}$, with the dot product modulo two.
Its support consists of indices with $u_i\ne0$. Let $B_A$ be the sum,
over all characters of support A, of the squared sums of their values
on C. Write $B_j$ for the sum over all j-element supports, $e_i=B_{\{i\}}$
and $T=\sum_i e_i$. In particular $B_0=M^2$.

Each character gives a positive semidefinite outer product. Adding
those of weight j gives the kernel

$$K_j(h)=[z^j](1+3z)^{n-h}(1-z)^h,$$

since the three nonconstant signs give a sum of products equal to 3
on equal letters and −1 otherwise. For n = 6 the kernel
$P=6K_1+3K_2+K_3+K_6$ has $P(0)=1782$ and $P(h)=-10$ for $h\ge3$.
Summing over ordered pairs gives the exact budget

$$6T+3B_2+B_3+B_6=M(1792-10M)=12384.$$

For a triple S let $a_S,b_S,c_S$ denote the contributions of supports
of sizes 1, 2, 3 contained in S. Put

$$V_S=a_S+b_S+c_S,\qquad
H_S=3a_S/5+3b_S/4+c_S.$$

Each singleton occurs in ten triples and each pair in four. Thus
$\sum H_S=12384-B_6$ and $\sum a_S=10T$.

For projected counts $m_z$ on S, character orthogonality gives

$$V_S=64\sum_z m_z^2-M^2=880+128E_S,\qquad
E_S=\sum_z (m_z-2)(m_z-3)/2\ge0.$$

Write $E=\sum_S E_S$. The same projection formula on k positions has
factor $4^k$. For integers of sum m distributed over L cells the minimum
of $L\sum m_z^2-m^2$ is $r(L-r)$ for $r=m\bmod L$. Moving one unit
between entries differing by at least two proves this even for signed
counts.

Two inequalities used below follow directly from the three coefficients
of $H_S$.

$$H_S\ge3V_S/5,\qquad H_S\ge3V_S/4-3a_S/20.$$

Summing the second gives

$$T\ge544+64E+2B_6/3.\tag{1}$$

### Case 1. Positive full-support energy

We first show $B_6\ge1296$. Index the full sign sums Q by a grid with
three choices of nonzero frequency per position. All sums are even.

If some sum is 2 modulo 4, the parity of $Q/2$ is the dot product of
the frequency tuple with the coordinatewise XOR of C. Indeed $M/2=86$
is even and each negative sign changes the half sum by one. For k
nonzero XOR coordinates, one frequency gives bit zero and two give bit
one at each such coordinate. Exactly
$(729-(-1)^k3^{6-k})/2$ sums are 2 modulo 4. Their squared contribution
is at least 1296.

Otherwise take the largest r such that every Q is divisible by $2^r$.
Here $2\le r\le7$ since some Q is nonzero and its magnitude is at most
172. A mixed difference in s distinct coordinates of a sign product
is divisible by $2^s$, since each differenced factor is even. Hence
$Q/2^r$ modulo two has vanishing mixed differences of order greater
than r. Take a nonzero mixed difference of maximal order $s\le r$,
allowing order zero. It stays nonzero as the other coordinates vary,
by maximality. Each of the $3^{6-s}$ disjoint sections has a nonzero
entry. This gives at least $4^r3^{\max(0,6-r)}\ge1296$ energy.

Now (1) gives $T\ge1408$. Fix a position i with four letter counts
$m_a$. For each unordered letter pair let $d=m_a-m_b$ and
$r=d\bmod16$. Put $f_i=\sum_{a<b}r(16-r)$, while
$e_i=\sum_{a<b}d^2$ by orthogonality.

For each S containing i, write $m_{az}$ for counts by letter and
the other two letters. Subtracting the projection energy on the other
two positions from $V_S$ gives

$$\sum_{i\in A\subseteq S} B_A
=16\sum_{a<b}\sum_z(m_{az}-m_{bz})^2\ge e_i+f_i.$$

The inequality balances the 16 differences with sum d. Consequently
$b_S+c_S\ge f_i$. Define $D_S=H_S-3(880)/4+3a_S/20$.
All $D_S$ are nonnegative and their sum is at most
$3(T-1408)/2$. On triples containing i they are at least
$3(a_S+f_i-880)/4$. Summing just these ten gives

$$3(6e_i+4T+10f_i-8800)/4\le3(T-1408)/2.$$

Using $T\ge1408$ yields $3e_i+5f_i\le5(880)-2(1408)$.
Every letter count is at most 64 because after fixing one letter,
puncturing two more leaves distinct triples. Enumerating all sorted
quadruples with sum 172 and this cap gives $e_i\le192$.
Hence $T\le1152$, a contradiction.

### Case 2. Zero full-support energy

Fix position i and split C into four length-five codes according to
that letter. For each full sign on the remaining five positions the
four slice sums are equal. Indeed their three nonconstant Fourier
coefficients vanish by $B_6=0$. Thus the full-support energy R of
a slice is common to all four.

For a slice of size m denote its weight-one and weight-two energies
by U and W. At length five the kernel $6K_0+3K_1+K_2+K_5$ takes
values $(384,0,64,0,0,0)$. Accordingly

$$R=6m(64-m)-(3U+W).$$

The ten pair projections within this slice have total energy $4U+W$.
Write $r=m\bmod16$ and $w=r(16-r)$. Each projection has energy at least w. The
excess over w is at most 32 times the sum of $(m_z-2)(m_z-3)/2$
over its 16 cells. To see this, subtract the same expression for the
balanced counts. Their corresponding sum of products is nonnegative,
and the linear and constant terms cancel.

Let $E_{ia}$ sum these ten cell penalties for slice a. Then
$\sum_a E_{ia}=\sum_{S\ni i}E_S=E_i$ and $\sum_i E_i=3E$.
We have

$$15w/2\le3U+W\le10w+32E_{ia}.$$

For each count quadruple the program bounds R above by the smallest
$6m(64-m)-15w/2$ among the four slices. Substituting this upper bound
in the opposite inequality gives a lower bound on each $E_{ia}$,
rounded up and clipped at zero. Let N be their sum. Thus $E_i\ge N$.

The tests $6e_i\le12384$ and $3(20\cdot880+128N)\le5\cdot12384$
are necessary by the budget and $H_S\ge3V_S/5$. On all 25 count
quadruples passing them, the program checks $3e_i\le64N$.
Adding gives $3T\le64\sum_i E_i=192E$, contradicting (1).

## The ordinary Schrijver relaxation

Let the edges join distinct words at edit distance below three. For a
PSD matrix X with nonnegative entries, positive trace and zeros on
edges, the primal value is $\sum X_{ij}/\operatorname{tr} X$. A
code indicator outer product gives its size. The dual matrix $P/10$
above is PSD, has diagonal $896/5-1$ and equals −1 on every nonedge
off the diagonal. The trace product of two PSD matrices is nonnegative.
Taking its product with X therefore bounds the primal value by $896/5$.

The embedded integer matrix attains $11377113296/63557672>179$.
Thus the ordinary relaxation has floor 179. The proof of 171 uses the
extra integer restrictions above. No equality at the real optimum is
assumed.

### Checking the matrix

The verifier expands an entry per unordered pair orbit under simultaneous
alphabet permutations and reversal. It chooses the least first word and
then the least remaining partner. It computes edit distance on these
representatives and sets edge entries to zero. The other entries use
a Hamming-distance predictor plus a signed residual. The seven low bits
of each residual are packed first, followed by the high bytes biased
by 128. The payload is compressed with zlib and encoded in base64.
All entries are checked for nonnegativity. Invariance follows from
filling every orbit, since each group operation preserves edit distance.

For completeness, suppose a negative eigenspace exists. It is invariant
under the group. Split by reversal sign and then by the four characters
of the translations $a\mapsto a\mathbin{\mathrm{xor}} b$ of the alphabet.
These commuting involutions have simultaneous eigenvectors.

* The three nontrivial translation characters are conjugate under
  relabeling. Choose $(-1)^{\lfloor b/2\rfloor}$. Its stabilizer is
  the order-eight group generated by translations and the swap (01).
  Split its eigenspace by the swap sign. The character in each case is the sign of
  the translation part times the chosen swap sign for an odd permutation.
  All translations are even permutations.
* On the translation-fixed space first split off the full alphabet
  invariants. In their orthogonal complement, a vector antisymmetric
  under every transposition transforms by the sign character. Otherwise
  symmetrizing by some transposition gives a nonzero fixed vector.
  Conjugate that transposition to (01). This gives a vector fixed by
  the order-eight subgroup and orthogonal to the full invariants.

This covers any possible negative eigenspace. For each character,
signed orbit sums form a basis because a stabilizer with negative sign
forces a zero coefficient, and otherwise one coefficient determines
the entire orbit. To remove the full invariants the verifier takes
weighted differences of subgroup sums within each full orbit, matching
their signs. Suborbits without a full signed sum are already orthogonal.
The resulting ten Gram matrices have orders 107, 75, 272, 240, 181,
80, 80, 256, 256 and 160.

Each Gram matrix is multiplied by $2^{48}$. At a positive pivot the
verifier subtracts the floor of each Schur update and subtracts the
trailing dimension from each remaining diagonal. The exact Schur
complement minus this computed matrix is PSD by diagonal dominance,
since each floor error is less than one in magnitude. Positive pivots
therefore prove positive definiteness by backward induction. The
calculation uses only integers.

## Witnesses and search

The first list is a construction from the tabu search. The 30 words
in REPS all begin with A. Applying the four powers of the alphabet
cycle A to C to G to T to A gives 120 words. The verifier checks
every pair and confirms that the list is disjoint from the published
120-word list in the given labeling. The two lists are separate codes.
This construction matches the lower endpoint.

The [120-word](https://abrahamyeung.com/edit-codes/codes/edit4_n6_d3_size120.txt),
[30-word](https://abrahamyeung.com/edit-codes/codes/edit4_n6_d4_size30.txt)
and [364-word](https://abrahamyeung.com/edit-codes/codes/edit4_n7_d3_size364.txt)
codes are Abraham Yeung's published constructions, relabeled ACGT.
For each list the verifier checks size, distinctness, alphabet and length,
then evaluates every pair by the unit-cost Levenshtein prefix recurrence.
Only the first list supplies the lower endpoint in claim.json.

For discovery, a Hamming-symmetric relaxation was solved with CVXPY and
Clarabel. The full edit graphs used a blockwise Douglas-Rachford iteration
with the 48 group actions, followed by integer rounding and diagonal
adjustment. The numerical solve is outside the proof. Ten-thread C++
tabu searches with perturbations, symmetry restrictions and restarts
did not improve the three lower endpoints.
