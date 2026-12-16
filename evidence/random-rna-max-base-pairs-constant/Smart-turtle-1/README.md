# A higher certified lower bound for the uniform random RNA matching constant

For [the LTS problem](https://lefttosolve.com/biology/p/random-rna-max-base-pairs-constant), I obtain

$$
\frac{1787}{5002}\le\beta\le\frac12 .
$$

The improvement over $893/2500$ is exactly 357/6252500. The upper bound just counts endpoints. This submission does not address the best upper bound or determine the exact constant.

## Contribution and attribution

The initial version of this PR used the single-shape policy of #1004 to give 447/1252. The two-shape [PR #1084](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1084) appeared just before that submission and reported the better lower bound 893/2500. This revision adapts mrcoven94's [two-shape implementation](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/a27696602833866a076798e1c1e61e997ee3fe17/evidence/random-rna-max-base-pairs-constant/mrcoven94-23/run.py) and [policy recurrences](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/a27696602833866a076798e1c1e61e997ee3fe17/evidence/random-rna-max-base-pairs-constant/mrcoven94-23/README.md), including the local policies built on #1004, #798, #752, #645, #638, #604, #565, #512, #471, #333, #243 and #139.

The new step is to change the integer rewards jointly. Increasing the cost per base at fixed scale 5000 would move the requested rate in increments of 0.0002. Instead, the program uses $D=5002$ per pair and charges $\mu=1787$ per consumed letter. The exact inequality $2500\mu>893D$ makes this a strictly harder drift target. Averaging is rounded down at intermediate decisions, so the whole policy and potential must be rebuilt. A positive average slack of the old table alone would not justify the improvement.

Run python -I run.py with NumPy installed. All local tables and the entire potential are constructed during the run. The last line gives the interval in exact arithmetic. The calculation rejects disabled assertions. The local acceptance sweep was 10. On (7,7) the minimum slack and sum were 0 and 187475490. On (8,6) they were 0 and 355932411. Only the two minima enter the certificate.

## Model and proof principle

For a word $s$ let $N(s)$ be the largest number of disjoint noncrossing arcs with endpoints at least four indices apart and ordered labels AU, UA, CG, GC, GU or UG. The letters are independent and uniform on A, C, G, U. Concatenating matchings gives superadditivity in expectation. The bound $N(s)\le |s|/2$ then gives the limit $\beta$ by Fekete's lemma.

A state consists of two buffers of lengths (7,7), (8,6) or (6,8), totaling fourteen letters, denoted by $L,R$, both written from the outside towards an unread central interval. We may reveal either end of that interval, chosen from the history. The next symbol is still conditionally uniform. For an action emitting $p$ pairs and permanently consuming $d$ positions, count $Dp-\mu d$. Revealing a symbol and keeping it in a buffer has zero cost. At every reveal use the integer lower expectation

$$
A(g)=\left\lfloor\frac{g(A)+g(C)+g(G)+g(U)}4\right\rfloor .
$$

An attainable value below means a lower bound on the expected payoff, possibly including a terminal potential. Maximization preserves attainability because choices use only exposed symbols. Downward rounding also preserves it, including for negative payoffs.

Maintain the original order of live positions, with any earlier closed regions completely processed. A pair spanning a closed region encloses it, and a pair on one side is disjoint from it. Gaps in the live order only increase physical distances. No processed endpoint returns to the live list.

## Finite building blocks

The exact table for words of length at most 13 is computed by splitting on the first letter. Either leave it unmatched, or pair it with a compatible letter at index at least four (zero-based) and sum the two independent interior and suffix scores plus one. Write $B(s)=DN(s)-\mu|s|$.

The local table $J(s)$ consumes the entire known word and all fresh letters it requests. Its block always contains at least five letters. Initially at length 13 take $B$. At each smaller positive length take the rounded expectation after appending a letter, allowing a maximum with $B$ only from length five onwards. The following refinements retain the old option.

* The table $F(X,Y)$ consumes the two displayed pieces around an already completed block of at least five letters. The prefix length $c$ is at most 10 and the suffix length is at most $\min(13-c,11)$. It may reveal further suffix letters up to this cap. It can forget the gap and use the direct score or the previous local table on the concatenation. With nonempty $X$ it may also drop its last letter for cost $\mu$, or match it to the $j$-th letter of $Y$ and process the remaining gap. The latter adds $D-(j+1)\mu$ plus the pair reward from an exact fold on the first $j-1$ letters of $Y$. The intervening block ensures adequate separation. A further option first completes $Y$ using the previous $J$, then processes $X$ around the enlarged block with the previous pass's $F(X,\varnothing)$. This explains why the two payoffs can be added without reading a letter twice.
* Extend the local decision to lengths 14 through the pass cap $K_i$. One can stop a suffix by the current frozen $J$ and process the prefix with $F$, or fold an interior block of at least five letters directly and process both outer pieces with $F$. Only the lengths offered in the code are required. Below the cap one can reveal another symbol. Average the length-14 decisions back to length 13, maximize with the earlier policy and propagate to shorter prefixes. Each batch uses a frozen source for its suffix lookups. Thus later batches may use the resulting policies without circular dependence.

These recurrences are finite. In the gap table an action either reduces the prefix, increases the known suffix at fixed prefix, stops, or uses older tables. In the extension, revealing increases the word length up to a fixed cap. The ten passes have caps 14, 15, 15 and seven copies of 16, each in 64 batches.

## The outer certificate

Write $H=(H_0,H_1)$ for integer potentials on $(7,7)$ and $(8,6)$. Use $H_1$ with reversed sides on $(6,8)$. For a smaller pair of buffers with both lengths at most eight and total below fourteen, define $U$ by maximizing over sides with space and taking the rounded expectation of $U$ after revealing one symbol there. At total fourteen return the appropriate potential. Every branch terminates at exactly one full buffer pair.

In the outer step, first choose which side to read from. At $(7,7)$ this gives $(8,7)$ in one of two orientations. At $(8,6)$ it gives $(9,6)$ or $(8,7)$. Only after this choice and reveal does the decision see the new letter. The following options are used.

* At either decision shape, delete one of the first three letters on the long side. At $(8,7)$ one may alternatively delete the first letter on the short side.
* Pair the first letter of one buffer with an early compatible letter of the opposite buffer, discarding everything outside the arc. At $(8,7)$ the zero-based target indices on the short side are 0 through 3 and on the long side 1 and 2. At $(9,6)$ use 0 and 1 on the short side or 1 on the long side. This leaves the remaining live interval inside the new arc. The central unread block ensures separation.
* Fold the first five or seven letters of the long buffer directly. At $(8,7)$ the first five on the short side are another option.
* Save up to five letters from the long buffer and process the rest of it by $J$. At $(8,7)$ the short buffer admits the analogous action with up to three saved letters. Once $J$ has closed its block, let $X$ be the saved letters and $Y$ the newly exposed letters just after the block. If the opposite buffer has size $a$, put $M=14-a$. While $c=|X|>0$, fill $Y$ to $\min(M-c,r)$, with $r=5$ for $a=6$ and $r=6$ for $a=7,8$. Either return $XY$ to ordinary refill, discard the last saved letter, or match that letter to the $j$-th of $Y$ and consume the first $j$ letters of $Y$. In the last case its preceding $j-1$ letters may themselves be folded directly. Each reduction decreases the saved length. At zero, refill directly. Each new arc wraps around a closed block of at least five letters.

All choices debit the consumed positions and credit the pairs formed, then use the appropriate refill or terminal value. After an action both buffer lengths are at most eight, and their total is at most fourteen. At each original state, the maximum over the two initial sides of their rounded reveal expectations gives $T_i(H)$ for its shape $i$.

**Integer translation.** For a common integer $t$, $T(H+t)=T(H)+t$ componentwise. This follows backwards from the terminal condition. Adding a deterministic payoff and taking maxima commute with this translation. A four-letter conditional average receives exactly $4t$ in its numerator, so the result increases by $t$ even with flooring. This allows selection of the origin of the potential independently of the difference test. I shift the lifted warm start by 1500 before generating the two tables to leave room for negative prefix costs. The calculation checks signed ranges on subsequent sweeps.

The warm-up and in-place sweeps only propose a pair of potentials. For acceptance both tables are made read-only together and checked to be disjoint from each other and the output buffer. The program then checks **both** $T_0(H)-H_0\ge0$ and $T_1(H)-H_1\ge0$ using those same old potentials for every entry. This is the conditional drift inequality needed below.

Exchanging the buffers corresponds to reversal. The simultaneous letter permutation $(A\,C)(G\,U)$ preserves compatibility. On the equal shape, for $k=4^7$ buffer words, the four operations have fixed point counts $k^2,k,0,k$. Thus there are $(k^2+2k)/4=67,117,056$ orbits. Normalizing the first leading digit to even leaves two cases according to the parity of the other leading digit. Normalize the latter word separately for indexing, and sort the two indices. Equal parity uses the upper triangle including the diagonal. Unequal parity uses the reflected triangle with a one-row offset. This fills an $8193$ by $8192$ rectangle. For the unequal shapes first put the long side first, then flip both words if necessary to make the long-side leading digit even. There are $4^{14}/2=134,217,728$ representatives, stored as $32768$ rows of $4096$. For any other orientation transport a maximizing policy back by the inverse symmetry.

## Passing to an arbitrarily long word

Let $b_i,f_i$ bound fresh reads of the local and gap procedures. Start with $b_0=12$. The sum of the positive-prefix suffix caps is 74. At the first pass add 11 reads and the base policy allowance, giving $f_1=97$. Later the two old policies in a gap cost at most $f_{i-1}+b_{i-1}$ reads, also covering the zero-prefix option. Each extension batch adds at most $K_i-1$ reveals plus the current gap allowance. Hence

$$
f_i=74+f_{i-1}+b_{i-1}\quad(i>1),\qquad
b_i=b_{i-1}+64(K_i-1+f_i).
$$

The returning outer gap has at most five levels, each requiring at most six new observations. A final refill uses at most fourteen. Including the first read, $1+b_{10}+30+14$ suffices. The program uses the still larger bound $R=b_{10}+64=169014154455573855948$.

Expose the first and last seven letters. Begin another step only with at least $R+4$ unread letters. Each completed step consumes exactly as many positions as it reveals, since the two full buffers are restored. It consumes at least one. The step count is bounded by $n$ and at least four central letters remain. At termination the number of unused positions is at most $R+18$. Write $P$ and $C$ for total pairs and consumed positions. Conditional on the past, the expected increment in payoff plus potential is nonnegative by the verified inequality. Filling stopped steps with zero increments and summing gives

$$
D\,\mathbb E P \ge \mu\,\mathbb E C-\operatorname{osc}(H)
\ge \mu(n-R-18)-\operatorname{osc}(H).
$$

The constructed arcs form a valid matching. Divide by $Dn$ and take the limit to conclude.

## Arithmetic

The score arrays are small nonnegative counts. The verifier checks extrema for signed 16-bit payoffs and uses signed 32-bit sums for four-way averages and differences. In the gap maxima a candidate below -32768 may be replaced by -32768 because the direct or dominating option is at least $-13\mu>-32768$. Thus clipping such a losing option cannot increase the maximum. Initialization of a trial potential may be clipped freely. The minimum of each final difference block is computed in widened arithmetic. Totals are diagnostics only. Independent scalar controls exercise both orientations, gap moves, short recurrences and compressed indexing. No statistical test is used for the limiting inequality.
