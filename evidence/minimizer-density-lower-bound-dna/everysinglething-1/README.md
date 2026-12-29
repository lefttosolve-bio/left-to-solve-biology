# A length-23 obstruction for forward sampling

For the [forward sampling problem](https://lefttosolve.com/biology/p/minimizer-density-lower-bound-dna),
take $(w,k)=(22,1)$ over four ordered symbols. I obtain

$$
  6\,119\,021\,232\,850 \ \le\ 4^{23}\min_f d(f)\ \le\ 6\,119\,135\,365\,414.
$$

The necklace count is $4+2(4^{23}-4)/23=6\,119\,021\,232\,844$.
The strict lower endpoint gives a counterexample to [Conjecture 1 of
Kille et al.](https://doi.org/10.1093/bioinformatics/btae736) at this pair.
The upper endpoint is attained by the specific rule below. The interval
in claim.json encloses the optimum. It does not assert exact optimality.
Earlier work already gives counterexamples at other lengths, including
[17](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/518)
and [19](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1154).

## Lower endpoint

Index a circular word of length 23 by residues $i$. Hide site $i$ and
let $y_i$ be the scheme on the next 22 letters, in cyclic order.
The advance $1+y_{i+1}-y_i$ lies in $[0,22]$ and is positive precisely
on a charged context. The advances sum to 23. On a nonconstant necklace
all rotations are distinct since 23 is prime. Consequently there are at
least two charges. Each constant necklace contributes one.

Suppose a binary scheme had only two charges on every nonconstant
necklace. On each such circle, the selected site
$s_i=(i+1+y_i)\bmod 23$ changes just twice, hence takes at most two
distinct values. It always differs from $i$. These facts lead to an
infeasible system of binary inequalities. The program proves this
using a subset of circles, without any symmetry assumption on the scheme.

### Reconstructing the inequalities

The first bit is the least significant. NECKLACES marks 19,138
representatives. Each is checked to be nonconstant and minimal among
its rotations. Rotation by $i$ moves the hidden site to bit zero.
Dropping that bit gives the visible word $u$. Retain only windows that
occur more than once among all these rotations. This leaves 101,622
window variables shared across circles. A Boolean clause here is the
linear inequality that the sum of its literal indicators is at least one,
with a negative literal represented by one minus its variable.

* $Z(u,j)$, $1\le j\le21$, means $f(u)\ge j$. Add monotonicity
  implications. Constants $Z(u,0)$ and $Z(u,22)$ are true and false.
* For consecutive retained holes at cyclic distance $d$, with windows
  $u,v$, impose $Z(u,d+a)\Rightarrow Z(v,a)$ for $1\le a\le21-d$.
  This follows by adding the $d$ forward inequalities, even across
  omitted holes.
* On circles with at least three retained holes introduce $R_j$ for
  membership of $j$ in the set of sites selected anywhere on the circle.
  For hole $i$, each possible value $a$ forces $R_{i+1+a}$ (indices
  modulo 23). Conversely, $R_i$ and $R_{i+1+a}$ together force
  $f(u)=a$, since the hidden site cannot be chosen and at most two
  sites are used. Equality with $a$ means $Z(u,a)$ and $\neg Z(u,a+1)$.
* For each prefix of sites through $i<22$ maintain flags for at least
  one and at least two memberships. Set the first on a membership,
  the second on a membership after a nonempty prefix, and carry both
  flags forward. Forbid a membership after a prefix with two. The
  unavailable second flag at site zero is never needed. In the code
  $R_i$ has number x and these flags have numbers x+23 and x+46.

All these clauses hold under our hypothesis by taking the actual
thresholds, selected sites and prefix flags. SUPPORT retains 165,174 of
20,877,496 generated clauses. Dropping any clauses can only weaken the
conditions. It suffices to refute what remains.

### Checking the contradiction

No solver is needed for replay. The four embedded strings are base85
and XZ compressed data. The first two decode to byte masks for circles
and axioms. PROOF uses unsigned little-endian base-128 integers, with
the high bit indicating continuation. First come positive differences
of variable numbers and zero. In each row a nonzero integer encodes
twice a positive difference of one-based indices in that dictionary,
plus one for negation. Zero ends a row. The last row is empty.

The checker uses reverse unit propagation. To justify a row, assume
every literal in it false. Apply a binary implication when its premise
is true. For a longer clause, when a watched literal becomes false, seek
a replacement among unwatched literals. If none is available, all but
the other watch are false. The other watch is forced, or the clause is
already contradicted. Thus every assignment is either an assumption
or a necessary consequence. A conflict proves the row. Retract only
temporary assignments. Units proved this way and their consequences
are permanent, so satisfied rows may be ignored and permanently false
literals removed. A conflict among permanent assignments proves
infeasibility immediately. The file still checks the syntax of all
8,318 rows and requires this unconditional conflict. It cannot succeed
on a mere list of solver verdicts.

Every binary scheme therefore has a nonconstant necklace with at least
three charges. Restrict a four-symbol scheme to each unordered pair of
symbols. The six exceptional necklaces are distinct because each uses
exactly its defining pair. This adds six to the baseline.

## A family obtained by spacing

For any alphabet size $q\ge2$, length $N=23t$ and
$\lceil N/2\rceil\le w\le22t$, the same argument gives at least
$\binom q2 q^{t-1}$ excess charges over the necklace bound. Fix a
pair and an arbitrary filler word $D$ of length $t-1$. Replace binary
symbols by blocks $x_iD$. At holes on $x_i$, the input depends only
on the other 22 symbols and $D$. Divide the chosen offset by $t$
and round down. This defines a binary scheme with offsets in $[0,21]$.
Over the next $t$ shifts an offset $a$ becomes $b\ge a-t$, so the
projected scheme is forward. If none of those shifts is charged then
$b=a-t$ and the projected step is also uncharged. Its exceptional
circle therefore has at least three charges in the original scheme,
since the blocks of shifts are disjoint.

The unique nonconstant residue class modulo $t$ forces any period
to be divisible by $t$. The nonconstant binary circle has period 23,
so the lifted circle has period $23t$ and its quota is two. The varying
class recovers the pair, and the following $t-1$ symbols recover $D$.
Different choices yield distinct necklaces. Other necklaces meet their
individual quotas by summing advances over their least periods. This
uses the spacing idea of [PR 594](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/594).
Only pairs obeying the congruence in the conjecture are relevant to
that conjecture.

## Upper endpoint and reproduction

On a window of 22 letters, mark all occurrences of the smallest letter
in that window. Use this mask as the index into TABLE, a byte array
specifying the offset. This defines the entire scheme. The table was
made by ranking marked positions by their gap to the next mark or
the end at 22. Break ties by up to five previous gap lengths, nearest
first, stopping before a gap at least as long as the initial gap. Pad
with zeros, maximize lexicographically and take the leftmost remaining
tie. Only the decoded table is used in the proof.

For a full context let $m$ mark the minimum over all 23 letters. Both
windows see that minimum unless it occurs only at the departing or the
entering position. In the first case the prefix selects offset zero,
in the second the suffix selects 21. Either case is forward and charged
regardless of the other offset, so the in-range dummy TABLE[0] is safe.
For any given nonempty mask with $r$ marks there are exactly
$\sum_{b=0}^3 b^{23-r}$ contexts, by the number of letters larger than
the minimum (including $0^0=1$). The program checks every mask and
its multiplicity, including total mass $4^{23}$. All calculations
are integer or rational. There is no sampling or rounding error.

Run `python3 -I run.py` using the standard library. A local run took
about 22 seconds and 160 MB. The proof search used PySAT, Glucose,
DRAT-trim and custom dependency pruning offline. I searched circles
with few constant triples and small perturbations of two-run circles
in step-two and step-three order. The shared-window reduction and
certificate format draw on Smart-turtle's PR 1154. The mask construction
builds on [PR 886](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/886)
and [bjquinn's visible spacing method](https://github.com/bjquinn/left-to-solve-biology/blob/5844d4738cd9e0905bc86d82d96616606e94a27e/main.tex).
Prepared for PythonProgrammer77 using Codex, model gpt-6.3-astra.
