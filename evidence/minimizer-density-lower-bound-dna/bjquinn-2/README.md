# A counterexample to exact necklace-bound attainment for forward sampling

**Parameters**  $\sigma=4,\ w=16,\ k=1$.  
**Status**  Local computer-assisted proof, 13 December 2026. Independent review pending.

## Result

For **every** forward sampling rule $f:\Sigma^{16}\to\{0,\ldots,15\}$,
on uniform DNA, the number of charged length-17 contexts is at least

$$ 2,021,161,090 > 2,021,161,084. $$

The smaller integer is exactly the necklace lower bound multiplied by
$4^{17}=17,179,869,184$. Consequently

$$d(f)\ \ge\ \frac{1,010,580,545}{8,589,934,592}
\ >\ g_4(16,1)=\frac{505,290,271}{4,294,967,296}.$$

Since $1\equiv1\pmod{16}$ this contradicts
[Conjecture 1 of Kille et al., Section 5.1](https://doi.org/10.1093/bioinformatics/btae736)
for the [DNA problem](https://lefttosolve.com/biology/p/minimizer-density-lower-bound-dna).
The underlying lower bound remains valid. We do not claim the exact
minimum at these parameters. There is no assumption on how letters
are ordered, on ties, on what happens at isolated letters, or on how
the rule is computed.

## Reproduce

Run `python -I run.py` with Python 3.10 or later. Only the standard
library is needed. The script rebuilds the inequalities, retains a
sufficient subset and checks a proof of infeasibility. Neither search
nor third-party solver code runs during verification.

The quantity enclosed in [claim.json](claim.json) is the minimum
density over all forward rules for these parameters. The important
endpoint is the strict improvement over the conjectured value.
The upper endpoint 1 is valid since the constant rule returning zero
is forward and changes every step. The program prints its diagnostics
and then the certified rational interval.

The embedded data consists of two base64-encoded XZ streams with
SHA-256 checksums. One expands to 8,781,704 bytes with a 1 at each of
156,360 retained base inequalities in the order of `base_rows()`.
Every such inequality is necessary. Omitting the others can only
relax the integer program. The second stream is 5,042 lines of
integer literals for the proof. Both streams are untrusted data.
The checksum is for reproducibility. The mathematical check uses only
the actual regenerated inequalities and their implications.

The full problem was searched with python-sat and the Glucose solver.
An initial proof of 16,407 rows was shortened by following the reasons
for propagated literals backwards from the final contradiction.
The shorter proof is verified afresh. Correctness does not depend on
the search or the shortening procedure.

## 1. Reduction to two symbols

For a length-17 circular word $X$, let $h$ denote the hidden position.
The visible word $U_h$ consists of the next 16 symbols starting at
$h+1$ in circular order. The rule selects position

$$s_h=h+1+f(U_h)\pmod{17}, \qquad s_h\ne h.$$

As the hole moves by one, the advance is
$J_h=1+f(U_{h+1})-f(U_h)$. Forwardness means $J_h\ge0$ and the
range of $f$ gives $J_h\le16$. A step is charged exactly when $J_h>0$.
These steps are exactly the prefix-to-suffix comparisons on the
17 rotations of $X$, since the length-17 word starting at $h+1$
has prefix $U_h$ and suffix $U_{h+1}$.

Each nonconstant circle has least period 17 by primality. Over its
17 rotations $\sum_h J_h=17$, so at least two steps are charged.
If exactly two are charged, $s_h$ changes exactly twice, since a
nonzero advance is smaller than 17. Thus **only two distinct absolute
positions are ever selected** on that circle. Whenever the hole hides
one of them, the other must be selected. This is the key necessary
condition behind the certificate.

Suppose for the moment that on two symbols some forward rule charged
exactly twice on every nonconstant circle. Section 2 turns that rule
into a feasible assignment to a finite system of binary linear
inequalities. Section 3 verifies an infeasibility certificate. So
every binary forward rule has some nonconstant class charging at least
three times.

Restrict an arbitrary DNA rule to each of the six unordered pairs of
letters. Each restriction is a binary forward rule. Its offending class
uses both letters, so classes from distinct pairs are disjoint.
All other nonconstant classes still cost at least two. Each constant
word costs one. Thus the number of charged contexts is at least

$$ 4+2\,\frac{4^{17}-4}{17}+\binom42=2,021,161,090. $$

More generally the same argument gives at least
$q+2(q^{17}-q)/17+\binom q2$ charges on every alphabet of size
$q\ge2$. A binary counterexample therefore suffices for DNA without
any projection assumption about the DNA rule.

## 2. The exact 0–1 integer program

Read binary strings as unsigned integers with the first bit most
significant. All variables are integers in $[0,1]$. A row of signed
variable numbers $L$ means the linear inequality

$$ \sum_{i\in L,\ i>0}x_i+\sum_{i\in L,\ i<0}(1-x_{-i})\ \ge\ 1.$$

Equivalently it is a clause, with negative numbers denoting negation.
The empty row is the impossible inequality $0\ge1$.

**Variables.** For every binary window $U$ of length 16 and
$1\le j\le15$, use $Z(U,j)$, variable $15\,\operatorname{int}(U)+j$,
to represent $f(U)\ge j$. Use constants $Z(U,0)=1$ and $Z(U,16)=0$.
For each nonconstant circle let $R_p$ mean that absolute position $p$
is selected somewhere on the circle. Its variable number is
$15\cdot2^{16}+\operatorname{int}(X_p)$, where $X_p$ is the rotation
starting at $p$. The 17 rotations are distinct. Different circles
have disjoint sets of rotations. Thus the indexing imposes no
extra constraint on any rule.

**Base inequalities.** Express each implication below by replacing
$A\Rightarrow B$ by $\neg A\lor B$ and splitting a conjunctive conclusion.
Omit rows already true by the boundary constants.

1. On every window $Z(U,j+1)\Rightarrow Z(U,j)$ for $1\le j<15$.
2. At each hole $h$ on a nonconstant circle, let $U=U_h$, $V=U_{h+1}$.
   For $2\le j\le15$ impose $Z(U,j)\Rightarrow Z(V,j-1)$. This
   is forwardness.
3. For each $p\ne h$ let $i=(p-h-1)\bmod17$, in $0,\ldots,15$.
   Impose $Z(U,i)\land\neg Z(U,i+1)\Rightarrow R_p$.
4. For the same $p,h,i$, impose
   $R_h\land R_p\Rightarrow Z(U,i)\land\neg Z(U,i+1)$.
   This is the two-position condition from Section 1.

There are $14\cdot2^{16}$ rows of type 1. Each nonconstant rotation
has 14 rows of type 2, 16 of type 3 and 30 of type 4. This gives
$14\cdot65,536+60\cdot131,070=8,781,704$ inequalities. In particular
there is no solver-specific auxiliary variable in the proof.

All four types hold for any putative optimum. Only this direction
is needed. Conversely, thresholds in a satisfying assignment would
define a forward rule, and three distinct true $R$ variables on a
circle would force two different choices at the same hole by type 4.
One selected position alone is impossible since it is hidden once.
Forward moves alternating between two positions have total displacement
17 for each round trip, so exactly one round trip can occur. Thus the
integer program is also sufficient.

## 3. Checking infeasibility

The proof is a list of additional inequalities in the same signed
notation, one per line with a terminating zero. Each must follow by
**reverse unit propagation**. To verify a row, temporarily set each
of its literals false. In any earlier inequality whose other literals
are false, the remaining literal must equal one. Propagate such forced
values until an inequality has all literals false or opposite values
are required for one variable. The contradiction validates the proposed
row. Discard the temporary assignments and retain that row for later
deductions. The empty row proves infeasibility.

The checker uses two watched literals per nonunit row. It moves a
watch when the watched literal becomes false, replacing it with a
literal that has not become false. When no replacement exists, only
the other watch can satisfy the row, which gives exactly the forcing
or contradiction just described. Assignments forced without temporary
assumptions may be kept between checks. The optimization never makes a
decision on an unassigned variable. It reports failure on any required
row for which propagation does not reach a contradiction.

## Scope and attribution

This addresses the stated uniform-density conjecture. The gap certified
here is at least $6/4^{17}$ in density. It does not imply a measurable
change to a genome index or a clinical outcome. It also leaves open
the possibility of exact constructions over other parameter ranges,
including $k>1$. The lower bound and question are due to
[Kille, Groot Koerkamp, McAdams, Liu and Treangen](https://doi.org/10.1093/bioinformatics/btae736).
The certificate should be reviewed independently before the conclusion
is treated as established by the community.
