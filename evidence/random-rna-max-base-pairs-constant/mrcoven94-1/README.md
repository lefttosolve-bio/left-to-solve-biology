# A lower bound of 35147/100000 for the random RNA matching constant

The claimed interval is **[35147/100000, 1/2]**. The lower endpoint is 0.35147. The upper endpoint follows from disjointness. This contribution builds on the variable split and gap ideas in PR #243 (dr-jun-1). It uses a new implementation with a symmetry quotient, four splits at the decision stage, recursive stem closure across a removed block, and adaptive stopping through length 15.

Use Python 3.12 with NumPy 2.2.6 and run `python -I run.py`. The sole stdout line is the exact interval. Diagnostics go to stderr.

## Model and invariant

A legal arc uses one of AU, UA, CG, GC, GU, UG. Its endpoints have index difference at least four. Arcs must be disjoint in endpoints and cannot interlace. Write $N(x)$ for the largest size of such a family and $f(n)$ for its expectation on $n$ independent uniform letters. Juxtaposition gives $f(n+m)\ge f(n)+f(m)$. For any fixed $k$, writing $n=qk+r$ gives $f(n)\ge q f(k)$, so the limit of $f(n)/n$ exists and equals its supremum. Also $N(x)\le\lfloor |x|/2\rfloor$, proving the upper bound.

Keep a list of live positions in their original order. On this list the known letters form the two ends, $L$ and $R$, each read from the outside toward the middle. All indices in words below start at zero. Between the ends is a single unrevealed interval. The list can have holes in original coordinates. The invariant is that **every** legal continuation on the live list, using distances in that list, lifts to a legal continuation in the original string. This is important when part of a stem stays live.

Here are the geometric facts used to maintain the invariant.

* Skipping a position removes it without a pair. Distances can only increase on lifting.
* Pairing the two extreme positions encloses every future arc. We do it only on compatible letters, with at least 14 live positions.
* Remove a contiguous block of the list, matching only within that block. Every arc on the shorter list is disjoint from the block or surrounds it. The same statement holds for a block right behind a saved prefix. This permits resuming on the concatenation of the prefix and the remaining tail. All deletions are within the two end regions, never in the unseen middle. The local operation with a saved prefix is an end operation that can return some of the exposed letters to the live list.
* Within that operation we can temporarily remember the gap. If a block of $m\ge5$ was removed behind a prefix $X$, the last position of $X$ and the first position just past the gap are at distance at least $m+1$ before contraction. We may close a compatible arc between the last of $X$ and the $j$th following live position, $j\ge1$, skipping the $j-1$ intervening live positions. This arc contains the entire removed block. After removal it leaves another gap in the same place, with at least the same separation. Skipping the last of $X$ likewise enlarges the gap. Successive closings thus have strictly decreasing opener indices and strictly increasing closer indices in the chosen orientation. They are nested, use distinct endpoints and surround every earlier closure at this gap. Any later arc on the contracted list either misses the whole gap or surrounds it. Once we forget the gap we only use distances in the shorter list.

These arguments apply equally from either end. In particular, no pair relies on an assumed distance across a forgotten hole.

Conditional on the complete history, the never-read interval has independent uniform letters. Initially we read the two ends of an independent word. At each reveal the chosen end is determined by the previous history. Conditioning on that one new letter leaves the remaining product law unchanged. All comparisons, stopping decisions and deletions use only letters already read. Every read letter stays in a known end or is consumed, including unused lookahead after a closure. Induction on individual reveals proves the assertion also at the adaptive stopping times below. We never condition a decision on a hypothetical reveal and then put that letter back as unknown.

## States and symmetries

At the start of each turn the stored shapes are $(7,6),(8,5),(9,4)$ up to exchange. Reversal of the entire live list interchanges $L,R$ without reversing either inward word. It preserves distances, compatibility, the product law and nesting. We orient the longer end first and define the potential on the reverse shape by transposition.

Encode A,C,G,U by 0,1,2,3. The simultaneous map $d\mapsto d\mathbin{\mathrm{xor}}1$ exchanges AU with CG, UA with GC, and GU with UG. Being a bijection, it preserves the complement of the allowed set too. It is measure preserving and maps a matching to one of the same size on the same positions. A word of length $k$ is a base-four integer, outermost digit most significant. The XOR mask on the entire word is $(4^k-1)/3$. We keep the rows with first digit 0 or 2, in that order. For an odd first digit we flip **both** words. The symmetry is free on these nonempty words, so there are $4^{13}/2=33,554,432$ representatives per shape. The choice of most significant digit only changes storage order.

This defines an integer potential $H$ everywhere from arbitrary stored entries. Applying a symmetry to any available decision gives an available decision of identical value at the transformed state. In particular, flipping permutes the four equally weighted possibilities for each next letter. The floor of the average is unchanged. The complete decision rules below respect exchange as well, with symmetric rules when both lengths are seven. Thus checking representatives suffices. No symmetry of a floating point approximation needs to be assumed.

## Integer decision rules

Use $D=100000000$ and $M=35147000$, written as `D` and `mu` in the exact pass. A move creating $p$ pairs and consuming $d$ positions earns $Dp-Md$. Reveals cost nothing. Every table value below is a lower bound on expected earnings plus terminal potential, except that a local block table counts just the block earnings. Write $E_z$ for the floor of the sum over the four possible new letters $z$ divided by four. Repeated applications stay conservative, including for negative numbers. Maxima represent choices using the information available at that point.

### Refill after a move

For two known end words of total length 13 set $U(L,R)=H(L,R)$ on the allowed shapes. For shorter lengths use

$$
U(L,R)=\max\{E_z U(Lz,R),\ E_z U(L,Rz)\},
$$

omitting unavailable shapes. Each end can have length at most nine. The available shorter shapes are precisely those that can be extended to a stored shape. This rule chooses a reveal side before seeing its letter and may choose again after each reveal. In `refill`, the first reduction averages each stored shape on either last digit. At equal lengths both orientations compete. The rest follows by decreasing total length. Each use of `drop` groups the last digit of the specified end, which runs through four consecutive word codes.

### Exact local folding and stopping

For a word $s$ of length $k$ let $B(s)$ be its optimal pair count. It is zero through length four. Otherwise take the maximum of skipping the first letter, giving $B(s[1:])$, and all terms

$$
1+B(s[1:i])+B(s[i+1:]),\qquad 4\le i<k
$$

with $s_0,s_i$ compatible. Slices exclude their upper endpoint. If paired, the first letter separates the rest into exactly those two independent matching problems because crossings are forbidden. Conversely, their union with this arc is legal. This proves the recurrence and supplies a witness by traceback. In particular, folding a prefix of length five includes the shortest hairpin.

`scores` computes this recurrence for every word through length 14. To avoid storing length 15, `stopping` uses the same argument at the **last** letter. For $s$ of length 14 and appended $z$, it starts with $B(s)$ and considers $1+B(s[:j])+B(s[j+1:])$ whenever $0\le j\le10$ and $s_j,z$ pair. The code visits all length-14 codes in aligned strips of $4^{11}$. For $m=4^{13-j}$, a group of $4m$ codes consists of a fixed prefix, the four choices for digit $j$ and all suffixes. A strip either contains whole groups or falls within one fixed digit, so the two indexing branches implement the same formula.

For $3\le k\le15$ on a block already known through length $k$, define $J_k(s)$ by backward induction. At 15 the sole choice is $DB(s)-15M$. Below 15 we may extend, worth $E_z J_{k+1}(sz)$, or, when $k\ge5$, stop for $DB(s)-kM$. The length-15 average is computed by summing the four pair counts, multiplying by $D$, dividing by four and subtracting $15M$. This equals averaging the terminal earnings. The length-14 decision is made before averaging down to 13. The rest follows the same recurrence. Thus a block always has length 5 through 15. At a stop the next unseen letters are still fresh, so continuation independent of the stopped block can be added to $J$.

### Recursive closure at a gap

Describe the action on an end of length $a$ opposite a word $R$ of length $b$, with $a+b=14$. Save the first $c$ letters $X$ with $0\le c\le\min(4,a-3)$. The remainder of this end starts the adaptive block. After that block has been folded, let $Y$ be the known letters immediately past the gap, in inward order. Initially $Y$ is empty.

For fixed $b$, let $F_c(X,Y,R)$ denote the continuation. For $c=0$ it is $U(Y,R)$. For $c>0$ put $r_c=\min(4,a-2-c)$. If $|Y|<r_c$, append a fresh letter to $Y$ and average recursively. At $|Y|=r_c$ write $X=X'x$ and maximize the following values.

* Keep all remaining positions and forget the gap, for $U(XY,R)$.
* Discard $x$ for $-M+F_{c-1}(X',Y,R)$.
* For each $1\le j\le r_c$ compatible with $x$ at $Y_{j-1}$, take $D-(j+1)M+F_{c-1}(X',Y[j:],R)$.

The third choice consumes the opener and exactly $j$ letters on the other side of the gap. It allows stacks, one-sided bulges and, in combination with discarding an opener between closures, internal loops. The geometry was proved above. The recursion is finite because each decision either ends it or reduces $c$. The next layer supports every surviving tail since $r_{c-1}\ge r_c$ when $c>1$. Also $c+r_c+b\le12$, so refill is defined. The array `layers[t]` holds the preceding layer with $t$ known letters past the gap. The six axes of `view` separate $X'$, $x$, the skipped letters, the closer, the remaining tail and $R$. Averaging the last digit of $Y$ repeatedly gives $G_{c,b}(X,R)=F_c(X,\varnothing,R)$.

### The turn operator

Before consuming anything, choose one more letter to reveal. The decision shapes are $(7,7),(8,6),(9,5),(10,4)$. Write $V(L,R)$ for the maximum after this reveal, with lengths $a,b$ in the displayed orientation.

* Skip the first left letter for $-M+H(L[1:],R)$. Also allow the right skip when $a\le9$, for $-M+H(L,R[1:])$.
* Pair compatible first letters for $D-2M+U(L[1:],R[1:])$.
* For $5\le k<a$, fold the known left prefix for $DB(L[:k])-kM+U(L[k:],R)$.
* For each permitted $c$, take $J_{a-c}(L[c:])+G_{c,b}(L[:c],R)$. This includes the whole-end adaptive block at $c=0$.
* Include the reflected local actions when $a\le9$. At $(10,4)$ the long end must shrink, so we omit the right skip and right local actions.

For stored lengths $a,b$ the actual operator is

$$
(TH)(L,R)=\max\{ E_z V(Lz,R),\ E_z V(L,Rz)\}.
$$

At $(7,6)$ the second choice yields $(7,7)$. At $(9,4)$ the first yields the restricted $(10,4)$ decision. The order of maximum and average matters. The reveal side is chosen before seeing $z$, the action after seeing it. Each skip returns straight to width 13. Other moves use the appropriate refill, which may itself choose the split adaptively.

`iterate` visits all four decision shapes in ascending $a$. For fixed first digits $x\in\{0,2\}$ and $y\in\{0,1,2,3\}$, it enumerates every pair of tails. The left skip reorients at equal lengths and canonicalizes the new first digit in `skip_left`. The right skip already has canonical first digit $x$. A prefix and suffix of lengths $k,a-k$ are the quotient and residue of the left code modulo $4^{a-k}$. The aligned power-of-four row chunks contain whole suffix groups or part of a single group. On the right, each row contains all tails for the fixed first digit. The two local calculations therefore index exactly the words in the formulas.

The right-digit average writes the whole output for $(a,b-1)$ when $a\le9$. For $a>b$ the left-digit average competes with the already written output for $(a-1,b)$. Rows start on multiples of four and no average straddles a chunk boundary. Thus all $3\cdot4^{13}/2=100,663,296$ inequalities are checked without materializing a width-14 table.

## Why the checked inequality proves the bound

For $n\ge64$ reveal the initial $(7,6)$ ends and run the maximizing rule while at least 64 positions remain live. This guard is more than enough. One turn consumes at most 15 block positions and at most four rounds each consuming at most five positions in the gap rule, hence at most 35 in total. At any point the extra letters read beyond the original 13 are bounded by one initial reveal, at most 12 block extensions, at most four batches of four gap reveals and at most 13 refill letters. Even their sum plus 13 is only 55. Thus no reveal overlaps the opposite end. The guard also suffices for the extreme pair. Each turn removes at least one position. Leave all remaining positions unmatched at termination.

Let $P_t$ count emitted pairs and $C_t$ count consumed positions. The conditional expectation of the increment of

$$
Z_t=DP_t-MC_t+H(S_t)
$$

is at least $(TH)(S_t)-H(S_t)$. Indeed each maximum in the finite rule can be achieved by a deterministic tie choice and each floored average is a lower bound on its conditional expectation. All rewards count actual removed positions, even when a saved prefix survives. The program verifies $TH\ge H$ everywhere. After termination keep the variables fixed. Summing the expectation inequalities for $n$ turns covers the whole run, since there can be at most $n$ turns. Consequently

$$
D f(n)\ge D\mathbb E P_n\ge M(n-63)-(\max H-\min H).
$$

The first inequality uses the geometric invariant. Dividing by $Dn$ and taking the limit proves $\beta\ge M/D$. No stationary distribution, floating point convergence estimate or assumption about the distribution of visited states is needed.

## Arithmetic and implementation checks

The stopping calculation uses integers from the outset. The proposal runs 26 float32 sweeps from zero at stored width 11, duplicates each entry over one extra innermost digit on each side and runs 26 more at width 13. At width 13, after sweeps 19, 23 and 25, it adds 1.55 times the latest change to the new proposal to accelerate convergence. The quantizer rounds scaled entries and checks finiteness and range before conversion. These arbitrary integers are the only input from the proposal to the proof. The exact pass recomputes refill, gap and turn values from them with integer constants. No floating point residual is used. Assertions are required and the program refuses to run with them disabled.

* The local count arrays use signed bytes. Counts through length 15 are at most seven and even adding two such counts and one fits. Word codes, group sizes and offsets use Python integers or 64-bit indices. The largest word space enumerated has $4^{15}=2^{30}$ elements and is processed in strips.
* The program checks $|H|\le5D$. Thus $|U|\le5D$ by induction, since averaging with floor stays between the integer extremes. All $|J|\le15D$ from the stopping payoffs. Each of at most four gap decisions adds an amount of absolute value at most $5D$, giving $|F|\le25D$. Hence $40D$ bounds the absolute value of any complete candidate. Even $256\cdot100D<2^{63}$, well above any sum, scaled count, difference or intermediate product here. The length-15 count sum is at most 28 before multiplication.
* In the exact pass the scale and price are NumPy signed 64-bit scalars. Scaled scores, candidate arithmetic and sums for means use signed 64-bit integers. Maxima of stored entries can be taken directly before promotion. Every nontrivial division uses integer floor, including on negative sums. The compact storage helper checks the range $[-2000000000,2000000000]$ before narrowing to signed 32 bits. The final subtraction promotes to signed 64 bits first. All assertions precede the success output.
* The deterministic self-test checks the six literal pairs, the XOR map and local scores against independent last-letter traceback. It builds 3,310 examples in original coordinates, exercising skips, extreme pairs, known prefixes, adaptive block lengths, retained gaps, stacks, bulges, internal loops and subsequent pairs in both orientations. It checks compatibility, disjointness, separation and absence of crossings on the complete emitted families. These tests supplement the exhaustive inequalities.

## Reproduction in the repository sandbox

From the OMA workspace run `tools/oma.sh check random-rna-max-base-pairs-constant`. On this Mac, Colima could mount the workspace and the designated scratch directory but could not see the default macOS temporary directory. For the check, GNU coreutils was first on PATH and TMPDIR pointed to the shared scratch directory. The repository scripts and sandbox image were unchanged. The runner used Python 3.12, NumPy 2.2.6, one CPU, a 2 GiB memory limit, a read-only root filesystem and no network. The time in whole seconds comes from the repository wrapper. Peak RSS is the Python process high-water mark from Linux `getrusage(RUSAGE_SELF)` in KiB, recorded on stderr.

The exact price is $35,147,000$ units per consumed letter. The stopping tables have maximum absolute value 527,205,000. The integer potential has maximum absolute value 374,587,083.

| Stored shape | Representatives | Minimum of $TH-H$ in integer units |
| --- | ---: | ---: |
| (7,6) | 33,554,432 | +6,585 |
| (8,5) | 33,554,432 | +6,365 |
| (9,4) | 33,554,432 | +6,210 |

The overall minimum of +6,210 is strictly positive. The figures concern this particular generated potential. A different proposal only counts if it passes the same exhaustive integer check.

The final `tools/oma.sh check` reported **exit 0 after 482 s** in Docker (measured under heavy host CPU load). The last internal timing was 481.280 s and peak RSS was **1,302,520 KiB** (1,333,780,480 bytes), well within the 600 s and 2 GiB sandbox limits. The format check passed and the wrapper certified exact containment. Feeding the same container stdout to `biology_claim.py` with the problem JSON as its third argument also returned 0 and established $35147/100000>3/10$.
