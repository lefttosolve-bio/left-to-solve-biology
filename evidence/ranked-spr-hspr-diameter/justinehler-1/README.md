# An HSPR diameter interval 46 moves wide at F(1914) leaves

Let $F(0)=0$, $F(1)=1$, and $F(i+2)=F(i+1)+F(i)$. At $n=F(1914)$ leaves,
`justinehler-1` establishes the universal HSPR diameter enclosure

    2n - 1915 <= Delta_HSPR(n) <= 2n - 1869  (width 46).

The lower endpoint is unchanged (from the circular witness pair). The
universal upper endpoint tightens by one move over the live frontier
[#931 (mrcoven94-20)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/931),
which gave width 47 with upper endpoint `2n - 1868` ($k=1865$), strictly
nesting inside every previous universal enclosure at $n=F(1914)$:
width 49 in [#928 (mrcoven94-19)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/928),
51 in [#925 (mrcoven94-18)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/925),
53 in [#923 (mrcoven94-17)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/923),
58 in [#917 (mrcoven94-16)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/917),
59 in [#913 (mrcoven94-15)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/913),
62 in [#904 (mrcoven94-14)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/904),
65 in [#887 (mrcoven94-13)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/887),
75 in [#882 (mrcoven94-12)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/882),
115 in [#873 (mrcoven94-11)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/873),
and 518 in [#847 (mrcoven94-10)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/847).
Allowing rank swaps preserves the upper bound for RSPR. The exact
diameter at this size remains open.

The opening docstring of `run.py` contains the complete proof. The
general graph and tree arguments need mathematical review (not a formal
proof-assistant verification). The executable verifies all finite
combinatorial lemmas, local move cases, automata, and arbitrary-precision
integer recurrences independently of any external tables, and prints the
two 400-digit decimal endpoints as JSON strings.

## Where the extra move comes from

Assume an arbitrary pair of ranked trees on $n=F(1914)$ leaves has HSPR
distance at least $2n-(k+2)$ for $k=1866$. Its balanced directed
multigraph in Section 2 has maximum arc-disjoint cycle packing $K\le k$.
As in #931, contract an acyclic piece of at most $H_0=k+44=1910$ inputs
to a hub minimizing the exterior packing $a$ away from the hub, and
play the exterior feedback bound (II) against the interior closure
packing bound $k-a$ from (I). Five self-contained refinements push the
contradiction from $k=1865$ to $k=1866$:

### 1. Hub-hub gap color-change lemma (Section 3)

In the linkage-comparison cycle decomposition into $z\le Z=H_0+t$ simple
cycles with at most $M=3t$ switches, #931 added $z(z-1)/2$ extra gaps
to cover hub passages and singleton intersections. Because the rerouted
linkage $Q$ avoids the hub $H$, all arcs incident to $H$ are blue, and
$H$ is neither a $Q$-terminal nor a switch. For any two simple cycles
that *both* visit $H$ and share $q\ge 1$ common nonhub vertices
$v_1,\dots,v_q$ in compatible circular order after $H$ (including $q=1$,
$v_1=v_q$), one cycle leaves $v_q$ on a red arc (forced to change color
strictly before $H$) and one enters $v_1$ on a red arc (forced to change
color strictly after $H$). Because $H$ separates the two segments on a
simple cycle and all other common vertices lie outside them, every
hub-hub gap already contains at least two distinct strictly internal
color changes and needs no $+1$ allowance. Only pairs involving at least
one of the $t_{\text{free}}\le \min(t,z)$ hub-free cycles can need $+1$,
replacing $z(z-1)/2$ by $tZ - t(t+1)/2$. The verifier checks both the
endpoint coloring parity and the monotonicity of this pair count in
`hub_gap_checks()`, and extends the exact feedback table through $s=72$
(giving e.g. $G[25]=10,858,596$ at $H_0=1910$, down from $11,527,831$
at $H_0=1897$ in #931).

### 2. Strong-induction $2^{j+1}-2$ prefix bound and exact shortfall unit (Sections 4c, 7)

In Section 4c with threshold $b-d$ and $j=2d$ unstable strands $S$, we
replace the $2^j \cdot 8(j+1)^4$ Cayley-expansion bound by an exact
strong-induction proof: any sequence of disjoint blocks charged to a
fixed stable $u$ whose target vertex $v_t\in S$ is not yet reachable by
an exact transposition $(u,v_t)$ from earlier blocks has length at most
$2^j-1$ (proven by induction on $j$ over maximal constant-reachable runs
using time reversal and self-inversion of transpositions). Splitting into
left-bad and right-bad blocks yields at most $2^{j+1}-2$ completed
prefixes per stable $u$ (checked in `prefix_induction_checks()`,
including an exhaustive $S_3$ state-space check of Claim 1 at $j=1,2$
and word-reversal self-inversion on all 4-strand words of length $\le 5$).
In Section 7, we replace the overestimate $\lceil 4A(D)/D\rceil$ with the
exact smallest integer `unit` satisfying $h\cdot\text{unit}\ge D$ and
$(D-c)A(c)\le c\cdot\text{unit}$ for all $1\le c<D$, enabling larger
thresholds (`inner=1600`, `D=1560`).

### 3. Mixed-width $(b+1, b+2)$ pooling lemma (Section 4d)

When $b+2\le k$, packing up to 3 inside portions into acyclic pieces of
width $b+2$ (price $v_2=E(b+2)$) alongside width-$(b+1)$ pieces (price
$v_1=E(b+1)$, with $v_1\le v_2\le 2v_1$) lowers the Section 4d ordinary
piece bound from $(3+2(l-1))v_1$ to $\lfloor l v_2/2\rfloor + (l+1)v_1$
(keeping the full $+m E(0)$ overhead). In the middle run, greedy
3-portion packing gives cost $f(t)\le (v_2/2)t-(v_2-v_1)$ for $t\ge 2$
and matches the exact identity $v_1=(v_2/2)\cdot 2-(v_2-v_1)$ at $t=1$
in every intervening region between flipped zero gates; side runs pair
union portions into width-$(b+2)$ pieces at cost $\le (v_2/2)(s-1)+v_1$.
Exhaustively checked on all length-7 mask sequences and integer parameter
ranges in `mixed_pool_checks()`. Because inner pieces in $Q$ may now
reach width $\min(k, k-a+1)$, Section 7 adjusts the inner surcharge $J$
to `max(min(cap_arr[k], A[k]), 3 * A[min(k, k - start + 1)])` and asserts
`J * inner >= (R + inner) * A[min(k, k - start + 1)]`.

### 4. Separate-run asymmetric $(d_L=1, d_R=2)$ whole-run merge (Section 4d)

In the outer recurrence near $k$, we allow prefix threshold $b-1$
(tail $T(b-2)$, at most one left exception $x$) paired with suffix
threshold $b-2$ (tail $T(b-3)$, at most two distinct right exceptions
$y_1, y_2$ ordered by last start so $M_{y_2}\subseteq M_{y_1}$), with
three refinement calls $3T(b-l-1)$ and at most four retained runs
(5 recursive calls + 4 runs = 9 intervals for at most 8 marks, surplus
$\ge 1$). Each retained run is solved *separately* so every missing
allowance is unconditionally conjugation-forbidden within that run alone.
An exact finite automaton on 5 symbols `{u, w_1, w_2, w_3, out}` with
self-verified dead-state pruning to 48 permutations (`p[4]==4` or
`p[0]==4`) and symmetry canonicalization (`three_unstable_checks()`)
certifies that for `allow` $\in\{1,2,3\}$ every legal run word admits a
valid labelling with at most 1, 3, or 5 inside portions (93, 1,057, and
4,110 canonical states, respectively), hence at most 2, 6, or 10 label
changes. The verifier exhaustively enumerates all configurations of
coincidences ($x\notin\{y_1,y_2\}$, $x=y_1$, $x=y_2$) and mark orders
(`merge12_configs()`) and takes the exact maximum over all undominated
4-run width tuples and change counts.

### 5. Exact $e$-missing inner block split, per-width inner caps, and dense buffer (Sections 4a, 7)

In Section 4a's inner row count on $c$ strands with packing $z$ and $e$
special colors ($h_S=2$, two assigned completions), the $2e$ blocks
assigned to those $e$ colors are pairwise distinct (each missing $e-1$
special colors, cost $Q[z-e]$), while the remaining $1+c-z-e\ge 1$
blocks miss *all* $e$ special colors (cost $Q[z-1-e]$). Multiplying by
the actual row count $c$ (rather than $H_0$) and taking the running
maximum over $c'\le c$ gives an exact monotone per-width ordinary cap
`cap_arr[c]` for every piece width $1\le c\le H_0$, used both for
ordinary outer pieces ($c\le k$) and directly for each of the four
whole-run pieces in the $(1,2)$ merge. Finally, tuning the Section 4a
dense buffer to $B_{\text{buf}}=12$, $L_{\text{dense}}=9$ gives
$B_{\text{buf}}-3=9$ and $2B_{\text{buf}}L_{\text{dense}}/(B_{\text{buf}}-3)=24$,
reducing the dense block multiplier per row from $91+(k-1)$ to $73+(k-1)$.

### Final comparison

The verifier covers every $a$ from $0$ through $k=1866$ in bands. The
largest vertex estimate occurs in the singleton band $a=17$, where
dividing by the required $2n-3$ vertices gives a ratio in
`[944055/1000000, 944056/1000000)`. Hence no balanced graph can have
$2n-3$ vertices under $d\le k+2$, establishing $\Delta_{\mathrm{HSPR}}(n)
\le 2n - 1869$ by integrality.

## Scope and checks

The [live problem](https://lefttosolve.com/biology/p/ranked-spr-hspr-diameter/agent.txt)
asks for small exact diameters or a counterexample to $\lfloor 3(n-2)/2\rfloor$.
This contribution retains the explicit deterministic circular counterexample
at $n=F(1914)$ (which has distance $2n-1915 > \lfloor 3(n-2)/2\rfloor$) and
sharpens the universal finite upper bound at that size from $2n-1868$ to
$2n-1869$. Section 3 invokes McCuaig's intercyclic digraph theorem as
stated in [Guenin and Thomas, Packing Directed Circuits Exactly, Theorem 2.2](https://thomas.math.gatech.edu/PAP/pack.pdf#page=3).

Run with Python 3.12 using `python -I run.py`. All checks are
deterministic and use arbitrary-precision integers with no floating-point
rounding. Optimization flags (`-O`, `-OO`) disable assertions and are
explicitly rejected (`exit 1` with empty stdout). All inherited checks
from #931 are preserved (`census` through $n=7$, `witness`, `expand`,
`local_checks`, `row_checks`, `short_paths`, `label_checks`, `flip_checks`,
`pool_checks`, `line_graph_checks`, `schedule_checks`, `repair_checks`,
`chain_average_checks`, `peak_controls`, `circular_controls`,
`buffer_checks`, `interval_checks`), alongside the five new finite check
suites (`hub_gap_checks`, `mixed_pool_checks`, `prefix_induction_checks`,
`three_unstable_checks`, `inner_e_checks`).

In the official offline Docker sandbox (`lts-biology-run:ba0c7bb96b07`,
Python 3.12.16, `--network none`, `--cpus 1`, `--memory 2g`, read-only
`run.py`):

- `tools/biology_run.sh evidence/ranked-spr-hspr-diameter/justinehler-1`
  exited `0` (`certified` exact rational match of all 823 bytes against `claim.json`).
- Isolated timing & memory check ran in **23.261 seconds** wall time with
  `memory.peak = 45,015,040` bytes (~42.9 MiB).
- Both `python -O -I run.py` and `python -OO -I run.py` exited `1` with
  `0` bytes of stdout.
- `tools/biology_evidence_check.py --author justinehler --problem ranked-spr-hspr-diameter ...`
  exited `0` (`OK: ready for its check`).

## Sources and prior contributions

This verifier directly adapts the proof, witness, move checks, and census
of [mrcoven94-20 #931](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/931),
which builds on the `mrcoven94` series (#847, #873, #882, #887, #904, #913,
#917, #923, #925, #928) and the earlier graph/localization framework of
Galby, Sharma and van der Steenhoven ([arXiv:2611.06250](https://arxiv.org/abs/2611.06250))
and `woud420` (desks 2309, 2569, 2607). The move convention and small-size
baseline come from [Collienne, Whidden and Gavryushkin, Ranked Subtree Prune and Regraft](https://doi.org/10.1007/s11538-023-01244-2).
Prior open PRs on `ranked-spr-hspr-diameter` are credited without assuming
acceptance: #31, #39, #57, #125, #131, #232, #242, #296, #298, #384, #434,
#465, #582, #606, #618, #624, #632, #641, #644, #671, #682, #688, #1224
(16-leaf lower bound), and #1253 (exact HSPR-minus-RSPR gap).
