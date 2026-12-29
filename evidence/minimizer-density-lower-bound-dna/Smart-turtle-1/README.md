# The necklace bound is strict for every length divisible by 19 at widths at least half the length

Let $q\ge 2$, $t\ge1$, $n=19t$, $\lceil n/2\rceil\le w<n$, and $k=n-w$.
Every forward sampling scheme over $q$ letters incurs at least

$$
B_q(n,w)+\binom q2 q^{t-1}
$$

charges among the $q^n$ contexts. Here $B_q(n,w)$ is the necklace lower
bound in counts. In particular, $(w,k)=(19t-1,1)$ gives infinitely many
counterexamples to the attainability conjecture in Section 5.1 of
[Kille et al.](https://doi.org/10.1093/bioinformatics/btae736).
The necklace bound itself remains valid.

For the [LTS problem](https://lefttosolve.com/biology/p/minimizer-density-lower-bound-dna)
the machine claim concerns the minimum over **all** four-letter forward
rules at $(18,1)$. Every such rule charges at least **28,934,516,530**
contexts. The necklace bound gives 28,934,516,524. An explicit rule
included in the program charges **28,934,619,224**. Hence the minimum
density belongs to

$$
\left[\frac{14467258265}{137438953472},\frac{3616827403}{34359738368}\right].
$$

The remaining gap in counts is 102,694. The exact optimum is open.

An earlier [width-16 counterexample by bjquinn](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/518)
already disproved universal attainability. [PR 594](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/594)
gives a spacing argument at multiples of 17. The enlarged range needed
at the largest widths is treated for 17 in [bjquinn's draft](https://github.com/bjquinn/left-to-solve-biology/blob/5844d4738cd9e0905bc86d82d96616606e94a27e/main.tex).
Here I prove the enlarged-range lemma at 19 by a different finite
system using shared windows, absolute target sites and constraints at
the two endpoint offsets. This extends my [earlier candidate](https://github.com/Smart-turtle/left-to-solve-biology/commit/497f12ac3f17b88d94d01ccbbab61e48e2dac8ea)
from $w\le18t$ to all the stated widths. The explicit upper rule is unchanged.

## 1. The finite obstruction

On binary words $U$ of length 18, allow a function $F(U)$ with any
integer value from **0 to 18 inclusive**. Around any binary circle of
length 19 hide position $h$ and read the 18 other symbols from $h+1$ in
cyclic order to obtain $U_h$. Require

$$
J_h=1+F(U_{h+1})-F(U_h)\ge0.
$$

**Lemma.** On some nonconstant binary circle there are at least three
positive $J_h$.

Sections 2 and 3 give a finite proof. Assume for contradiction that
each nonconstant circle has at most two positive steps. The selected
absolute site at hole $h$ is $h+1+F(U_h)\pmod{19}$. A zero step does
not change this site. With at most two positive steps around the
circle there are at most two distinct sites. With only one positive
step its size is 19 and the site is constant. Crucially, offset 18
selects the hidden site, so it is invalid to require a different site
whenever a selected site is hidden.

Record only 4,566 nonconstant circles from the embedded bitmap. Of
their windows, retain the 21,302 distinct words that occur at two
holes across this collection. A word has at most two occurrences
because only the hidden bit is missing. Each pointed circle occurs
once, as the circles use distinct least rotations and 19 is prime.
The same word always receives the same offset. We only need
necessary conditions on these shared words, with no converse
assumed.

## 2. Necessary Boolean inequalities

The first symbol is the least significant bit. Set $N=2^{18}$,
$S=2N$, $H=18N$. Write $x$ for the 19-bit word beginning at the
hidden bit, $u=x\mathbin{\gg}1$ and $x_i$ for $x$ rotated to start
$i$ positions later. A pointed word uniquely identifies the circle
and the site where it starts. Put $R=H+3S+1$ and $A=H+6S+1$.

A positive literal stands for a zero-one variable and a negative
literal for its complement. Each row states that the sum of its
literals is at least one. The following rules generate the rows.

* $Z(u,j)$, numbered $18u+j$ for $1\le j\le18$, means $F(u)\ge j$.
  Impose $Z(u,j)\Rightarrow Z(u,j-1)$ for $j\ge2$. Use true and
  false constants at $j=0,19$ respectively.
* If $u,v$ are consecutive retained windows at cyclic distance $d$ on
  a circle with at least two retained holes, add
  $Z(u,d+j)\Rightarrow Z(v,j)$ for $1\le j\le18-d$.
  This follows by summing the $d$ forward inequalities between them.
* On circles with at least three retained holes, let $r_i$ be the
  indicator of site $i$ relative to the current hole being selected
  at some retained hole. Its number is $R+x_i$. For $0\le j\le18$,
  $Z(u,j)\land\neg Z(u,j+1)$ implies $r_{j+1}$, with subscripts
  reduced modulo 19.
* On each such circle order the sites cyclically from the first
  retained hole in the least rotation. There are at most two true
  indicators. For an indicator numbered $z$ the variables numbered
  $z+S,z+2S$ stand for prefix counts of at least one and at least
  two through its site. The function `at_most_two` propagates each
  reached count, starts count one on a true indicator, and starts
  count two on a true indicator following a nonempty prefix. A true
  indicator following a prefix of count two is forbidden. Flags
  unnecessary at the ends are omitted. The actual prefix counts
  satisfy these rows.

Two additional implications exploit the extreme offsets. Let $L$ and
$T$ have numbers $A+x$ and $A+S+x$. They flag, respectively, that
the hidden site is used but the current offset is not 18, or that
the following site is used but the current offset is not 0. Impose

$$
r_0\land\neg Z(u,18)\Rightarrow L,\qquad
r_1\land Z(u,1)\Rightarrow T.
$$

For $0\le j<18$, if both $r_0$ and $r_{j+1}$ hold, the current
offset is one of $18,j$ and therefore at least $j$. If $L$ and
$r_{j+1}$ hold it must be $j$, hence at most $j$. Likewise, for
$1\le j\le18$, if $r_1$ and $r_{j+1}$ hold the offset is one of
$0,j$, hence at most $j$. If $T$ and $r_{j+1}$ hold it must be $j$,
hence at least $j$. These assertions use only two available sites and
remain valid when just one is used. Tautological range bounds are
omitted.

## 3. Replaying the contradiction

Run `python -I -B run.py` with standard Python 3.12. The program
generates 5,293,976 necessary inequalities. It keeps 263,765 according
to a bitmap. Removing the other constraints can only relax the system.
The certificate then derives 14,115 further clauses including the
empty one.

To check a derived row the program temporarily falsifies its literals
and propagates unit consequences of the retained rows and previously
proved rows. A clause with a single remaining literal forces it. If a
clause is entirely false or two opposite values are forced, this proves
the new row by reverse unit propagation (RUP). Binary clauses use their
two implications. A longer clause watches two literals. When one
becomes false it is replaced by another nonfalse literal if possible.
Otherwise all literals except the other watch are false, which justifies
a force or a conflict. Changes of watch positions merely permute rows.
All temporary assignments are cleared before the new row is added.
The last contradiction uses no temporary assumptions. This proves the
lemma by induction over the derivation.

For reproducibility, the five compressed streams contain the orbit
bitmap, the base-row bitmap, a table of variable numbers, a list of
clauses and the explicit upper rule. In the two variable-length streams,
integers use seven data bits per byte, least significant group first,
with the high bit set for continuation. Variable numbers are stored by
positive differences. Within a clause, sort the variables by number
and take differences of their one-based ranks starting from zero.
Double each difference and add one for a negative literal. Zero ends a
clause. Hashes check transcription. Soundness depends on the checks
after decoding. No external solver is needed.

## 4. Spacing, period and counting

On a circle with least period $p$ there are $p$ distinct rotations.
The advances telescope to $p$ over those steps, each between 0 and
$w$. Thus the circle charges at least $\lceil p/w\rceil$ times. Sum
this over rotation classes to get $B_q(n,w)$.

Fix a pair of letters and a string $D$ of length $t-1$. Expand binary
symbols into blocks $x_iD$, using the two letters in fixed order.
At a hole on $x_i$, the visible word is
$D x_{i+1}D\cdots x_{i+18}D$, determined by the 18 visible symbols.
Write $a_i$ for the original offset there and set $F(U_i)=\lfloor
a_i/t\rfloor$. This is a single binary rule taking values in $0,\ldots,18$
since $a_i\le w-1\le19t-2$.

The $t$ advances to the next variable site sum to $t+a_{i+1}-a_i\ge0$,
so $F(U_{i+1})\ge F(U_i)-1$. A zero sum implies $a_{i+1}=a_i-t$
and a zero binary step. Consequently each positive binary step
requires a charge in its own disjoint block of $t$ steps. The finite
lemma supplies a nonconstant circle with at least three such charges.

There is exactly one nonconstant residue class modulo $t$. A period
preserves that class and hence is a multiple of $t$. The varying
symbols have least period 19 by primality, so the full period is
$19t$. Its ordinary bound is two. The varying residue class recovers
the unordered pair, and the symbols immediately after any variable
site recover $D$. Distinct choices therefore give disjoint excesses,
proving the theorem. For $q=4,t=1,w=18$ the count is at least
$4+2(4^{19}-4)/19+6$.

## 5. An explicit upper rule

Mark all occurrences of the smallest letter in each 18-letter
window, using $A<C<G<T$. Read the mask with bit zero first and use
the byte at that index in `OFFSETS`. There is no requirement to
select a marked position. The SHA-256 digest of the decoded table is
`3bac89e5d7f077901442af3f93e5a1cefd2dfb20ae14986047846c29fd6bd341`.

For a full length-19 context mark all occurrences of its global
minimum. A mask of weight $r>0$ represents exactly
$\sum_{b=0}^3 b^{19-r}$ contexts, with $0^0=1$. Indeed there is
one choice of least letter for each possible number $b$ of larger
letters, and each unmarked site independently takes a larger letter.
If both window restrictions are nonempty, they give the exact two
indices used by the selector. If only the first site is marked, the
prefix selects offset zero and any suffix choice gives a positive
advance. If only the last site is marked, the suffix selects offset
17 and any prefix choice gives a positive advance. The program checks
these entries. No other mask can lose its minimum.

Thus the loop over the $2^{19}-1$ nonempty masks checks forwardness
and the charge indicator for every one of the $4^{19}$ strings. It
also checks their total multiplicity. This proves the upper endpoint
directly, including cases where the two window minima differ.

## Discovery and credit

I used Glucose through [PySAT](https://github.com/pysathq/pysat) to
discover contradictions, then traced reasons backwards and shortened
the derived rows. The input family consists of the circles used by
the earlier proof and their reversals and binary complements. The
certificate supplied here verifies that family from scratch. I used
CaDiCaL for an initial mask table and then minimized charges by local
updates, including dynamic programming on neighboring rotation classes.
The minimum-mask technique is related to [PR 477](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/477)
and [PR 886](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/886).
Prepared for Smart-turtle with OpenAI Codex (GPT-6). Independent
review is requested.
