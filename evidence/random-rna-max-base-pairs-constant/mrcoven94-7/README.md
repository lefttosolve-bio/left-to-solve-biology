# Longer stopped folds for the random RNA constant

For independent uniform letters in A,C,G,U the certified enclosure is
$[71/200,1/2]$. The lower endpoint is 0.355, up by 0.0014 from #604.
The upper bound uses only disjointness of pair endpoints. Neither part
requires a previous numeric certificate.

## What changed

A decision to save some letters and fold the rest can depend on several
more observations. This is useful because a short suffix that looks
unpromising can become a good inner stem after a few more draws.
The local policy compares these choices on words up to length 16.
It retains only tables through length 12 between passes. Each new pass
can use the previous policy twice, once inside a saved prefix and once
after a gap. Streaming the longer words in tiles and moving the final
two digits to the front make this practical.

The outer calculation uses just one stored shape up to symmetry. It
also permits skipping one opposite base and immediately pairing the
new extreme bases at the asymmetric decision. Packed signed integers
and chunked gap calculations reduce memory.

## Credits

This derives from #604 (mrcoven94-5), including the two-ended Bellman
operator, gap restart, Nussinov scores, code, tests and proof.
#565 (mrcoven94-3) developed the recursive stopped blocks and
#333 (mrcoven94-1) the adaptive inward words, symmetry and returning stacks.
#512 (147as001) used a single width-13 shape up to exchange.
The approach also builds on #243 (dr-jun) and #139 (kernl).
The upper-bound work in #628 (mrcoven94-6), #580 (mrcoven94-4) and
#471 (mrcoven94-2) is independent and is not invoked here.

## Matching and observation rules

Let $M(s)$ count the pairs in a maximum legal matching of $s$.
Allowed ordered types are AU, UA, CG, GC, GU and UG. Positions $i<j$
must satisfy $j-i\ge4$. No two arcs share an endpoint or have
interlacing endpoints. Nesting is allowed. Concatenation makes
$f(n)=\mathbb E M(s)$ superadditive. For fixed $k$ and $n=qk+r$,
$f(n)\ge qf(k)$. This proves that $f(n)/n$ tends to its supremum,
denoted by $\beta$.

Keep unused live positions in original order. Known words on opposite
sides are both written from the outside towards the unread middle.
A reveal at either end of that middle has the uniform law conditional
on all previous observations, even when the side and stopping time
depend on the history. This follows by conditioning one letter at a
time. Every observation is retained as known or consumed.

The following invariants also apply in reverse orientation.

* Discarding live positions shortens distances or leaves them unchanged.
  Pairing the two extremes encloses every continuation. A length guard
  below guarantees their spacing.
* Folding and removing a contiguous live block leaves no live position
  inside its arcs. Any later arc either surrounds the whole removed
  block or misses it. Checking distances on the shortened list suffices
  for the original positions.
* When a whole interval of at least five positions has been consumed
  between saved prefix $X$ and trailing word $Y$, the last letter of
  $X$ can pair with the $j$th letter of $Y$ for any $j\ge1$ if compatible.
  Their distance is at least $5+j$. This pop removes the opener and
  the first $j$ letters of $Y$, discarding the skipped positions. It
  surrounds the intervening folds. A pop or discarding just the opener
  increases the separating gap. The gap can be forgotten at any time
  by testing subsequent distances after concatenating the survivors.
* Each inner call acts beyond its saved prefix and consumes all the
  letters passed to it and all its subsequent reads. The contiguous
  consumed interval can therefore serve as the gap just described.
  Induction on calls and pops shows that every emitted arc either has
  no live position inside it or surrounds all remaining live positions.
  The induction also gives disjoint endpoints and no crossings.

## Integer payoffs

Use $D=5000$ and $m=1775$. The payoff is $Dp-md$ for emitting $p$
pairs and consuming $d$ positions. Reading alone costs nothing.
Write $E_z$ for the sum over the four possible fresh letters divided
by four and rounded down. Each use of $E_z$ underestimates or equals
the conditional expectation, including on negative inputs. Each maximum
is over available actions, with any fixed tie rule.

For lengths through 12, `scores` gives $N(s)=M(s)$. At lengths below
five this is zero. Otherwise maximize $N(s[1:])$ and
$1+N(s[1:i])+N(s[i+1:])$ for each compatible partner $i\ge4$ of
position zero, using zero-based indexing. A pair at zero separates its
inside from its suffix, proving the recurrence. Put $B(s)=DN(s)-m|s|$.

## Local policies

A table $J(s)$, for $3\le |s|\le12$, lower bounds the expected payoff
of a stopped fold of at least five positions. It consumes all of $s$
and any new observations. The initial table uses $B(s)$ at length 12.
At shorter lengths take $E_z J(sz)$, also allowing $B(s)$ for
$|s|\ge5$. Subsequent passes have capacities 13 five times, 14 four
times, 15 fifteen times and 16 three times. In each pass write $J$ for
the previous table.

### Finishing a gap

In `closed_gap`, $F(X,Y)$ consumes the whole saved prefix and trailing
word, separated by an already consumed gap. Write $c=|X|\le9$,
$t=|Y|\le r_c=\min(5,11-c)$. Always allow $B(XY)$ and, if defined,
$J(XY)$ by forgetting the gap. These are the only actions for $c=0$.
For $X=X'x$ also allow

* $-m+F(X',Y)$,
* $D-(j+1)m+F(X',Y[j:])$ if $1\le j\le t$ and $x,Y[j-1]$ are compatible,
* $E_z F(X,Yz)$ if $t<r_c$.

Increasing $c$ and decreasing $t$ within each layer gives this table.
Removing an opener never reduces the allowed lookahead. Once the next
layer is built, only entries through $t=2$ are needed in the old layer.

### Comparing the longer words

At capacity $K$, compute $W(s)$ in decreasing lengths $k=K,\ldots,13$.
Maximize the following quantities.

* $F(X,\varnothing)+J(V)$ for $s=XV$ with $k-12\le |X|\le9$.
  Run the fold on $V$ first. Its stopping length is immaterial since
  its unobserved continuation is fresh. The shortest possible $V$ has
  length four and the inner fold consumes at least five.
* $F(X,Y)+B(V)$ for $s=XVY$, $1\le |X|\le9$, $|Y|=1,2$,
  $5\le |V|\le11$ and either $k=13$ or $|V|$ odd. Excise $V$ first.
* $E_z W(sz)$ for $k<K$.

At length 12 take the better of $J(s)$ and $E_z W(sz)$.
For lengths 11 down to three take the better of $J(s)$ and the
rounded average of the new table at the next length. These are all
valid stopped folds by induction. In particular, decisions that
depend on a new letter cannot subsequently treat it as unread.

### Streaming and symmetry

A,C,G,U have codes 0,1,2,3. The first letter is the most significant
base-four digit. XOR with 1 on each digit interchanges A with C and G
with U. This preserves the six legal ordered pairs and the distribution.
All the local rules are invariant under this simultaneous change of
letters, by induction starting from $N$. Thus at each pass it suffices
to process prefixes with even first letter, then copy the result to the
reflected prefix with all remaining digits reflected too. The XOR mask
on $h$ digits is $(4^h-1)/3$.

For $b=K-10$, fix a prefix code $q$ of length $b$. In `extend` each
tile at length $k$ has its last two digits first, then digits from
offset $b$ through $k-3$ in order. It has at most $4^{10}$ entries.
For a split with lengths $c,w,t$ of $X,V,Y$ set $d=\max(0,b-c)$
and $M=4^{\max(0,c-b)}$. Four axes enumerate

1. the final $2-t$ digits of $V$,
2. the $t$ digits of $Y$,
3. the $M$ possible completions of $X$,
4. the remaining free digits of $V$ in their natural order.

The first two axes are exactly the last two digits of the whole word.
The first code for $X$ is $\lfloor q/4^d\rfloor M$. The fixed initial
part of $V$ has code $q\bmod 4^d$. The cached transposition of $J(w)$
or $B(w)$ moves its final $2-t$ digits to the front, so broadcasting
the two tables gives precisely the indicated sum. For every tile the
first split writes all entries before further maxima.

Averaging over the last digit leaves the preceding digit first.
For use one length down, the last digit of the remaining contiguous
axis must move before that first digit. This gives the permutation
$(2,0,1)$ after splitting off that digit. After the reduction to
length 12, transposition returns the code to ordinary order.
No average is indexed as if the averaged letter were still available.

## Outer inequality

The state is a pair of known inward words of lengths $(7,6)$ up to
exchange. Let $H$ be an integer function on these states. For shorter
words of lengths at most seven, define $U$ by using $H$ on the stored
shapes and otherwise maximizing $E_z U(Lz,R)$ and $E_z U(L,Rz)$ over
available additions. This is a refill by fresh reads. The arrays in
`refill` implement backward induction on total length. At equal
lengths both orientations compete, and asymmetric results can be
used in reverse order by transposition.

### Returning from a local fold

Suppose the acting side at a decision has length $a$, opposite $R$
of length $b=14-a$. If $c$ outside letters $X$ are saved before a
stopped fold, use $Q(X,Y,R)$ to resume, with $Y$ the known tail past
the resulting gap. With no opener take $U(Y,R)$. For $c>0$ set
$r_c=\min(4,a-2-c)$. For $|Y|<r_c$ take $E_z Q(X,Yz,R)$.
At $|Y|=r_c$, with $X=X'x$, maximize

* $U(XY,R)$, forgetting the gap,
* $-m+Q(X',Y,R)$,
* $D-(j+1)m+Q(X',Y[j:],R)$ for $1\le j\le r_c$ with $x,Y[j-1]$
  compatible.

The shorter stack can always hold the surviving tail. The acting
side in the refill has length at most $a-2\le6$ and the total is at
most 12. Write $G(X,R)=Q(X,\varnothing,R)$. In `gaps` the opposite
word is indexed in chunks. The pop axes are shorter prefix, opener,
skipped letters, closer, remaining tail, and opposite word. The local
finishing-gap table uses the same indexing without the opposite word.

### A turn

Choose which side to extend by one fresh letter. After this observation
orient the longer side first. At $(7,7)$ either orientation may act.
At $(8,6)$ the long side acts. Write $V(L,R)$ for the maximum of

* $-m+H(L[1:],R)$,
* $D-2m+U(L[1:],R[1:])$ when the extreme letters are compatible,
* $B(L[:k])+U(L[k:],R)$ for odd $5\le k<a$,
* $J(L[c:])+G(L[:c],R)$ for $0\le c\le3$ using the last local pass,
* at $(8,6)$ only, $D-3m+U(L[1:],R[2:])$ when $L[0],R[1]$ are
  compatible. Discard $R[0]$ first.

The checked operator is
$$
(TH)(L,R)=\max\{E_z V(Lz,R), E_z V(L,Rz)\}.
$$
The maximum outside the averages chooses the end before seeing the
letter. Inner maxima use observations already made. A deterministic
policy is obtained by following the maximizing actions.

### Coverage of the check

Reversing the whole live list exchanges inward words and preserves
legality, so the stored orientation has the longer word first. Reflect
both words by XOR when its first digit is odd. Both symmetries preserve
$T$ because the equal-length rules allow both orientations. The table
has $4^{13}/2=33,554,432$ representatives.

With first digits $x,y$ fixed, the rows and columns are the remaining
tails. After a left skip at equality the right word becomes longer,
so $y$ selects the rows and the reflection, followed by a transpose.
At $(8,6)$ the next left digit selects the reflection instead.
A right skip at equality preserves the even first left digit.
A prefix code and its suffix are obtained by quotient and remainder
by the size of the suffix space. Aligned row chunks either contain
whole suffix groups or fit within one. At $(8,6)$ the four equal
column groups select the second digit on the right for the extra move.

Averaging the $(7,7)$ decisions over the last right digit writes
the right-reveal option on $(7,6)$. The blocks with first digits
$(2,0),(2,1)$ are filled by averaging over the left digit in
$(0,2),(0,3)$ respectively, then transposing. For the latter block
also reflect both tails since swapping gives $(3,0)$ before reflection.
Finally averaging $(8,6)$ over the last left digit competes for every
entry already written. Both averages group complete sets of four.
Thus the code checks all representatives even though some decision
blocks are evaluated only once.

## From the finite check to the limit

A bound on fresh reads in the initial local policy is $b_0=12$.
For each later pass take $b_i=16+2b_{i-1}+45$. The two previous-pass
calls can occur inside the saved prefix's gap and upon finishing it.
At most nine opener stages need at most five new letters each.
The previous policy retained at shorter lengths is covered by the
same bound. With 27 passes this gives a finite guard $C=b_{27}+100$.
The extra room covers the 13 known letters, one decision read,
up to three batches of four returning-gap reads and up to 13 refill
reads, and keeps extreme pairs far enough apart.

For $n\ge C$ expose the initial seven and six letters from the ends
of a uniform word. Continue while at least $C$ live positions remain.
Then leave all remaining positions unused. Each turn uses at least
one position. Freeze the state and set rewards and consumption to
zero after stopping. For state $S_i$ and turn counts $p_i,d_i$,
backward induction over the actions and the checked minimum give,
on every active turn,
$$
\mathbb E[Dp_i-md_i+H(S_{i+1})\mid\text{history}]
\ge (TH)(S_i)\ge H(S_i).
$$
The first-to-last inequality also holds after freezing. Telescoping
for $n$ turns yields
$$
Df(n)\ge D\mathbb E\sum_i p_i
\ge m(n-C+1)-(\max H-\min H).
$$
Division by $Dn$ and passage to the limit prove the lower endpoint.
The guard and the range of $H$ are constants independent of $n$.
No mixing assumption or convergence of the search is required.

## Computation and checks

The search starts with zeros on $(6,5)$, applies 23 width-11
sweeps and retains the decisions before averaging in two growth
sweeps. The intermediate shapes are $(6,6),(7,5)$ and the resulting
proposal has shape $(7,6)$. After a failed test the next proposal is
$TH$. The only acceptance condition is a full width-13 test with
nonnegative minimum slack, with up to 22 attempts. All checks are
performed in the script. It reads no tables or other input files.

* Counts through length 12 are at most six and fit in signed bytes,
  including intermediate additions. The scaled short scores and
  length prices individually fit signed 16 bits, as do their
  differences since the two terms are nonnegative and at most 30000.
* Finishing gaps use signed 32 bits. Each base or restart fits signed
  16 bits, and each of at most nine opener moves adds less than
  11000 in magnitude. Four-way sums therefore fit signed 32 bits.
  A range test precedes packing. In the longer comparisons each
  pair of summand arrays is checked by its extrema before addition
  in signed 16 bits. Every packed average widens the first term to
  signed 32 bits before addition. Arithmetic right shift by two
  rounds down.
* The sweep checks input potentials in $[-20000,18000]$. Refills
  stay in that range. Returning gaps are computed in signed 32 bits
  with at most three opener moves, then checked before packing.
  The code checks the extrema for each addition of a local policy
  to a returning gap. The skip and pair adjustments have magnitude
  at most 1775. Immediate prefix folds of length five or seven have
  payoff between $-12425$ and zero. Thus all those candidates also
  fit signed 16 bits. The final subtraction widens before taking
  the minimum. Index arithmetic uses Python integers and native
  64-bit indices.
* The short-score sums at lengths 11 and 12 are checked against
  10143452 and 46654976. A separate traceback splits at the last
  letter. Tests cover all ordered types, spacing three versus four,
  explicit nested gap examples in both orientations and 100 random
  paths on 600-letter words. They reconstruct arcs in original
  coordinates and check endpoint uniqueness, pair type, distance,
  cardinality and every possible crossing.
* On each local pass a literal string recurrence compares 16 input
  words with the tiled extension, enumerating their continuations.
  A scalar outer calculation independently checks the vectorized
  sweep on every seven-letter input in both orientations with a
  nonconstant test potential. These diagnostics supplement the
  all-state inequality and the legality arguments.

## Offline replay

From the directory containing the three files, the isolated replay is

```sh
docker run --rm --network none --cpus 1 --memory 2g --memory-swap 2g \
  --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL \
  --security-opt no-new-privileges -v "$PWD/run.py:/work/run.py:ro" \
  -w /work lts-biology-run:ba0c7bb96b07 timeout -k 5 600 python -I run.py
```

The staged verifier succeeded on sweep 15. The minimum integer slack
was zero over 33,554,432 entries. Zero suffices for the non-strict
inequality. The verifier clock recorded 134449 ms and the Linux peak
resident set was 301008 KiB. These measurements depend on host load.
Both optimized invocations, adding `-O` or `-OO` after `-I`, exited
with status 1. The ordinary run exited with status 0. Its sole stdout
line matched `claim.json`.
