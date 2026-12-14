# Two-sided refinement of the uniform random RNA maximum-pairing constant

For the model of iid uniform A,C,G,U letters, compatible pairs AU,UA,CG,GC,GU,UG, noncrossing matchings and separation j-i>=4, the proposed exact enclosure is:

**348307/1000000 <= beta <= 50927/125000**, or **0.348307 <= beta <= 0.407416**.

The width is 0.059109. Both endpoints improve the open PR243 claim [0.3483,0.40746]; the source policy and canonical-counting framework remain credited to their authors. This does not determine beta and no cash prize is announced for this problem. Upstream acceptance or human peer review is not claimed.

**Status checked immediately before submission:** open [PR303](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/303), created 12 December 2026, now claims the stronger upper bound 0.40682. Its new cross-level/dinucleotide construction was not independently verified here. Our 0.407416 upper certificate is therefore an independently checked, simpler alternative, not a claim to the best current upper endpoint. The lower endpoint 0.348307 remains a strict improvement over the 0.3483 lower claim found in the searched submissions. We do not combine our lower endpoint with PR303's upper endpoint in this verifier, since it does not check that construction.

## Credit and changes

The original positive-system construction, canonical matching rules, unpaired-run
recurrence and initial 161-state sibling DAG are from dr-jun's PR243, commit
**73d1adea2d6cc62447efd40669d3ec25a7cbacbc**. That contribution builds on TheBeems
(PR197), darbybailey (PR215), and kernl (PR64/139). These methods and their earlier
improvements are credited to their authors.

This refinement, developed by Codex for GitHub account **GuillaumeCailhe**, adds:

1. E1 exclusions against the **whole** interior of a leaf, not just its first
   three unpaired interior bases;
2. propagation of every right-sibling leaf's interior letter mask to **all**
   farther-left gaps of the same loop, giving a 255-state sibling DAG;
3. optimized rational certificate parameters and an exact rational logarithm
   comparison for the Chernoff inequality.

Floating-point optimization selected parameter proposals. All decisive checks
in the verifier are exact rational or integer checks.

## 1. Canonical maximum matchings

For each word choose any matching minimizing the lexicographic key

`(-|M|, sum_(i,j in M)(i+j), -sum_(i,j in M)(j-i))`.

The key may have ties; uniqueness is not needed. Every selected matching obeys
the following necessary rules.

**M1, within-gap saturation.** Two unpaired positions in one contiguous gap at
distance at least four cannot have compatible letters: otherwise add that pair.

**M2, across-gap saturation.** Two unpaired positions in distinct gaps of the
same loop cannot pair. The intervening child arc ensures sufficient separation;
the new arc can enclose whole children without crossing any existing arc.

**P1+, parent opener.** A parent opener cannot pair with an unpaired position
in a gap after at least one child of that parent. Replacing the parent closer
by this position preserves the pair count, remains noncrossing and decreases
the endpoint sum. The preceding child ensures separation at least four.

**E1, endpoint sum.** An unpaired position u before a child (a,b) cannot pair
with b, with a if a-u>=4, or with either endpoint of any farther-right child.
Remove the relevant child arc and insert the compatible arc from u. Intervening
children become nested or external, never crossed, and the endpoint sum falls.

If the child is a **leaf**, u also cannot pair with any interior position v
of that leaf whenever v-u>=4. The same replacement removes (a,b), inserts (u,v),
and preserves all other arcs. A leaf has no interior arcs that could cross the
replacement. This applies both to the gap immediately before the leaf and to
all gaps before farther-left children in the same loop.

**MaxSpan, sibling exchange.** For siblings (a1,b1),(a2,b2), a1<b1<a2<b2,
if a2-b1>=4, the two nested arcs (a1,b2),(b1,a2) cannot both be compatible.
They would preserve pair count and endpoint sum but strictly increase total
span. Their separation and noncrossingness meet all requirements.

These exchange arguments are the all-length justification. The verifier's
finite canonical-matching checks are implementation regressions, not proofs
of these general implications.

## 2. Weighted counting

Set

`w_A=w_C=z*r/4`, `w_G=w_U=z/4`.

Each arc carries an additional factor t. The coefficient of z^n in the exterior
series therefore sums `4^-n*r^(number of A/C letters)*t^(number of pairs)` over
compatible `(word,structure)` pairs that meet the encoded rules. Every word has
at least one counted canonical maximum structure.

We deliberately encode only proved necessary restrictions. Omitting any further
canonical restriction can only increase this weighted count, which is safe for
an upper bound.

### Unpaired runs

`solve_tail_dp_exact` tracks a mask of letters at distance at least four behind
the next position and a window of at most three recent letters. Appending a
letter avoids partners of the older mask, exactly encoding M1. The older mask
only increases. Recent letters already in that mask are normalized to a sentinel.
After normalization the only remaining self-loop repeats letters already in
the older mask with an all-sentinel window; it is summed by `1/(1-L_in)`.
The verifier checks `L_in<1`. All other dependencies are resolved by mask and
window order. The output also records the union mask of all run letters.

### Leaf interiors and exact mask inversion

A leaf has an unpaired interior of length at least three. Fix its first three
letters a,b,c, measured **left to right from its opener**. Later letters must
avoid partners of the opener by E1 endpoint-sum minimality. Let mt be that
allowed tail alphabet.

For each alphabet subset S, the recurrence with allowed tail mask `mt & S`
computes C(S), the weight of tails using only letters from S. This restriction
does not apply to the fixed a,b,c. Boolean-lattice Mobius inversion gives the
weight H(S) of tails whose letter mask is exactly S. These weights are exact,
nonnegative and sum to the original unrestricted leaf weight; the verifier
checks these facts at its certificate point.

For the gap immediately before this leaf, positions are read **right to left**
starting from its opener. Its nearest gap letter is too close to pair with a,b
but must avoid partners of c; the second must avoid b,c, and the third a,b,c.
All farther gap letters also avoid partners of the opener. This is represented
by `gap_split(m1,m2,m3,mt)`.

Every leaf tail position is at least opener+4, hence at least five positions
from every preceding gap position. Its partner mask is therefore added to
**all four** gap masks. The child's full leaf mask is the union of a,b,c and
the tail mask. This exact mask identifies the leaf type for propagation.

### Sibling DAG and the two unknowns

Loops are processed **right to left**. A state `(E,F,cp)` carries:

* E: all endpoints of processed right siblings, plus all interior letters of
  processed leaf siblings; earlier gap letters avoid partners of E by E1;
* F: pair types ruled out by sufficiently distant processed siblings via MaxSpan;
* cp: the nearest right sibling's type while its preceding gap is shorter than
  three positions, so its MaxSpan restriction is not yet active for the next child.

When another child is inserted to the left, the older nearest sibling becomes
sufficiently distant for all still farther-left children. A gap of length at
least three also makes the current child sufficiently distant for the next one.
These are the two successor transitions per child. Leaf types carry their full
interior mask; nonleaf types add only their endpoints to E. Distinct types with
the same successor contribute their masses separately and are then summed.

The reachable sibling graph has 255 states. The verifier constructs it from
these transitions and checks acyclicity by a topological sort. E constrains
**unpaired gap letters only**; no unproved exclusion is imposed on arc endpoints.

Leaf interiors are evaluated directly. The only unknowns X_AC and X_GU are
bounds for **nonleaf interiors**, which contain at least one child. Their two
classes use the symmetry A<->C,G<->U, preserving both compatibility and weights.
A child with endpoint letters i,j has weight `t*w_i*w_j` times the appropriate
leaf or nonleaf interior weight.

Inside a parent, the terminal leftmost gap is allowed to omit P1+, because it
precedes all children. Gaps after a preceding child and the closing gap enforce
the parent-opener restriction. The exterior loop has no parent-opener restriction.
The code explicitly evaluates its finite generating function S_ext.

The resulting maps F_AC(X),F_GU(X) have nonnegative coefficients. Checking
`0<F_AC(X)<X_AC` and `0<F_GU(X)<X_GU` bounds all finite nesting depths by induction,
and hence bounds their monotone limit. No singularity calculation in floating
point is used to establish convergence.

## 3. Exact certificate and asymptotic implication

The selected rational parameters are:

`r=2.990707`, `z=0.09083753`, `t=93.98119`,
`X_AC=0.09817348`, `X_GU=0.09062866`, `q=50927/125000`.

All numbers are represented as exact `Fraction` values. The run checks the
supersolution inequalities, a finite positive exterior sum, and

`q*log(t)+log(z)+log(r)/2 > 0`

using exact rational lower bounds for the logarithms.

For the logarithm enclosure, write x=2^k*v with 1<=v<=2, and y=(v-1)/(v+1).
Then 0<=y<=1/3 and

`log(v)=2*sum_(j>=0) y^(2j+1)/(2j+1)`.

After 64 terms the omitted nonnegative tail is at most
`2*y^129/(129*(1-y*y))`. The same enclosure for log2, multiplied by k with the
correct sign, gives exact rational bounds for logx. The lower bound of the
entire Chernoff logarithm is strictly positive.

To obtain beta<=q, let A_n be the number of A/C letters. It is Binomial(n,1/2).
The coefficient W_n of the counted exterior series satisfies
`W_n <= S_ext*z^-n`. On the event `N_n>=q*n` and
`A_n>=(1/2-epsilon)*n`, the canonical structure contributes at least
`4^-n*t^(q*n)*r^((1/2-epsilon)*n)` per word. Summing over words gives

`P(event) <= S_ext / (z*t^q*r^(1/2-epsilon))^n`.

The exact strict logarithm inequality makes the denominator base greater than
one for some epsilon>0. The atypical A_n event has exponentially small
probability by Hoeffding. Thus `P(N_n/n>=q)` tends to zero. Since
`0<=N_n/n<=1/2`, `limsup E[N_n]/n<=q`. Existence of the limit follows from
concatenation superadditivity and boundedness, proving the claim.


## 4. Fixed-potential refinement of the lower bound

## Claim and provenance

The source online folding policy, Nussinov tables, float proposal generator and
integer Bellman evaluator are from dr-jun's PR243, commit
`73d1adea2d6cc62447efd40669d3ec25a7cbacbc`. That contribution claims lower
`3483/10000=0.3483` and builds on mnewlin, darbybailey, TheBeems and kernl.

This refinement keeps the **same policy action set** and generates potentials
at the **same old proposal parameter 0.3483**, then verifies the stronger exact
reward rate **mu=348307/1000000=0.348307**. There is no change of combinatorial
model and no new claim of discovering the source policy. The exact checker
recomputes every mu-dependent auxiliary table at the new target.

## State and valid actions

The policy exposes bases from both ends of the remaining word. Its top frontier
shapes are (6,6), (7,5), (8,4), together with symmetric transposes. The total
revealed frontier length is12. Quantized potentials H66,H75,H84 are stored on
all `3*4^12=50,331,648` states. The involution A<->C,G<->U preserves compatibility,
and swapping left/right preserves the available action set. Symmetries are used
to propose tables efficiently; final inequalities cover all full state tables.

Actions include skipping one exterior base, pairing the two exterior frontier
bases across the unrevealed middle when compatible, closing a local hairpin,
folding and excising a local prefix block, and revealing additional independent
bases before choosing one of those actions. `compute_nussinov` gives exact
maximum matching counts for all local words through length12 with minimum
separation4. Its recurrence trims an endpoint, closes compatible endpoints,
or splits into disjoint subintervals. Splits with a shorter-than5 component
cannot add pairs and are covered by trimming. A separate scalar recurrence
cross-checks sampled local words.

Adaptive local tables J may inspect up to12 bases and choose a stopping prefix
to fold. Gap actions retain one or two exterior frontier bases, excise an
independently folded local block of length at least5 immediately after them,
then expose three or four fresh bases beyond that block. They may close a
single or double stacked stem over the excised block, or retain all exposed
bases. Every new stem encloses the entire excised block; nothing crosses it.
Unconsumed frontier positions retain their order. Previously folded blocks
occupy gaps between them, so subsequent pairs in this compressed order are
either outside or around each entire folded block, preserving noncrossingness.
Removing a gap can only shorten pair distances, so every separation check made
in compressed frontier coordinates remains valid in the original word.

Each complete action consumes at least one base and a bounded number of bases.
The compound adaptive block/stem action may consume up to18 bases (12 plus6),
so the source README's informal maximum16 should not be used as a sensitivity
bound. The actual exact evaluator, rather than an extrapolation from a reported
slack, is used for the new target.

## Exact Bellman inequality

For any proposed finite potentials, an action's value is

`number_of_new_pairs - mu*number_of_consumed_bases + E[H(next_state)]/D`,

where `D=100000000`. The target cost is the exact integer
`M=mu*D=34830700`. Fresh bases are uniform and independent of the revealed
frontier. Every expectation over four,64 or256 choices is accumulated in
int64 and conservatively rounded **down** by integer floor division. Revelation
and adaptive stopping tables are built from the same target M. Maxima select
valid actions; conservative rounding only lowers their estimated values.

The final checker verifies at **every** full state that its conservative
Bellman maximum is at least H(state). Therefore a maximizing valid policy
satisfies the genuine conditional-expectation inequality. Quantized potentials
and every relevant intermediate accumulation are protected by explicit range
checks; no float result is used to establish the inequality. Float32 iteration
is only an untrusted way to propose H.

Let P_t be the accumulated pairs and L_t the consumed bases. Then

`P_t-mu*L_t+H(state_t)/D`

is a submartingale under a maximizing policy. For a finite input word stop
before the two ends can collide, leaving a sufficiently large fixed constant
of positions to supply all frontier reveals and the bounded compound action.
All constants are independent of n. Since each action consumes at least one
base, this stopping time is bounded by n. At stopping, `L_t>=n-O(1)`, and H is
bounded on the finite state set. Optional stopping gives

`E[P_t]>=mu*n-O(1)`.

The constructed pairs form a valid partial secondary structure of the original
word, so `N_n>=P_t`. Dividing by n and using the known limit yields `beta>=mu`.

## Measured refinement and failed target

All targets below used exactly the same H arrays proposed at0.3483.

| Exact target | H66 minimum slack | H75 minimum slack | H84 minimum slack | Verdict |
|---|---:|---:|---:|---|
|0.348304|11726|9660|6361|Passed all50,331,648 inequalities|
|0.34833|-20192|-21251|-24340|Failed; rejected|
|0.348307|10413|8964|5761|Passed all50,331,648 inequalities|

The higher failed target is not hidden or counted as progress. A scalar slack
at one target cannot be linearly extrapolated: the worst state and maximizing
policy may change. Only the exact passing target0.348307 is claimed.

The initial proposal took25 W=12 iterations after its W=10 warm start. The first
full lower research run took309.11s, with24.0s in the exact phase. Reusing saved
research potentials for the final target took31.44s, of which30.1s was the exact
phase. These files are excluded from the self-contained verifier: it regenerates
potentials at0.3483 and checks them at the new target, without reading arrays
or writing files.

The production bundle has now passed a full regeneration and two-sided verification, separately from the fixed-H research reruns above. Measured results are given below. No official Linux/Docker sandbox result is asserted.

## 5. Reproduction and verification status

The matching verifier is combined_candidate.py (rename to run.py for packaging) and claim-combined.json. Run python -I run.py with NumPy available. The script has no network access, file reads, saved potential dependencies or file writes. It sets OPENBLAS_NUM_THREADS, OMP_NUM_THREADS and MKL_NUM_THREADS to1 before importing NumPy. Upper arithmetic is exact Fraction; lower float proposals are untrusted and all final Bellman inequalities use exact checked integers.

The complete self-contained two-sided verifier passed in 420.19 seconds on one processor with Python3.12.0, NumPy2.2.6 and mpmath1.3.0. Actual-interpreter peak working set was 1092.7 MiB and peak private commit 1086.6 MiB, both below2GiB. Final integer slacks: [10413, 8964, 5761]. The pinned Windows run is not the official Linux/Docker sandbox.

## 6. Literature screening

[Clote, Kranakis, Krizanc and Stacho2007](https://people.scs.carleton.ca/~kranakis/Papers/journals/DAM6519.pdf)
establish general limit results and develop quantitative bounds mainly for the
binary alphabet. Work on random saturated or homopolymer structures, such as
[Clote et al.2009](https://arxiv.org/abs/0908.4003) and
[Clote et al.2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3818986/), concerns a
different probability distribution from maximizing the pairing count for an
iid four-letter word. No stronger bound for this precise model was found in
the searches performed here; this is a best-effort check, not an exhaustive
novelty guarantee.

The closer four-letter matching result of
[Gadgil and Krishnapur2023](https://arxiv.org/abs/2007.12109) was also screened.
It uses only Watson-Crick inverse-letter bonds and does not impose the same
minimum hairpin constraint. Its unmatched-letter bounds therefore do not
directly establish a stronger upper bound for the present wobble-pair model.
Likewise, the independent-contact Bernoulli model of
[Lokhov et al.2013](https://publications.hse.ru/pubs/share/folder/27lhig3q04/114761244.pdf)
is not the letter-induced contact model used here.
