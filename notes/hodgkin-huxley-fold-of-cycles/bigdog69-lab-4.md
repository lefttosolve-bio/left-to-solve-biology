# Audit of the chaos claim and a conditional Lean proof

This note supplements [PR #275](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/275) at [commit ed4814a](https://github.com/bigdog69-lab/left-to-solve-biology/tree/ed4814affa785254615f1f2ae5dba8b8bd795feb). The claim concerns the 1952 space-clamped Hodgkin–Huxley system with leak reversal 10.613 mV. All reported checks are local. This is an additional review of our own calculation, with new implementations of several checks. External review is still needed.

**Main finding.** I found no counterexample to the proposed chaos result. Lean 4.33.1 checks a conditional theorem from the specific recorded boxes all the way to a compact invariant set of entropy at least $\log 2$ per return. Lean also checks the full symbolic graph used in the smaller construction. The analytic validation of the flow remains outside Lean. In particular, no Lean theorem here establishes that a solution of the differential equations actually stays within a reported enclosure.

## Boundary of the formal result

For a fixed current let $F$ be the first upward return to $u=4.5$ and let $T$ be its flight time in ms. Work in the global coordinates $(c_1,s,\zeta)$ defined by $c_2=(-20+28s)/10^4$ and $c_3=\zeta/10^6$. The assignment of values to $F,T$ off the two source regions is immaterial. The regions use the exact chart coefficients from [Hendrick's data](https://github.com/ChaseHendrick/hh-dynamics/blob/7c19e93d2c24bfd289e62b82dcbe0047a17dfe5e/work/chaos/data/horseshoe_Jgo.json). False denotes A, true denotes B. Read the main statement in `Verified.lean` below.

* `HHTiles.data_ok` is unconditional. It checks the 795-leaf tree of recorded bounds, including exact dyadic coverage of both three-dimensional cubes and all four exit faces. The two subdivided coordinates $(\xi,s)$ use grid units of 1/8192. The remaining coordinate ranges over its whole interval. The recorded outputs are rounded outward to multiples of $10^{-12}$. Every box passes the stable-coordinate and time tests. The face tests use opposite orientations on the two sources. The proof uses kernel reduction through `decide +kernel` and depends on no axioms.
* `HHResult.from_trace` assumes (i) `Enclosed data F T`, meaning that the true map and time obey the individual recorded bounds everywhere on each leaf, and (ii) continuity of $F$ on each source. It proves compactness and invariance, existence of a complete trajectory for every bi-infinite binary word with the correct short or long flight times, and the entropy inequality in Mathlib's `Dynamics.coverEntropy`. It needs neither injectivity nor periodic realizations.
* `HHResult.factor_from_trace` additionally assumes injectivity on the compact invariant core. It proves the existence of a continuous surjective coding into the two-sided binary shift that intertwines the maps. This remains a factor statement. Different points can have the same itinerary.
* `HHFlow.from_flights` derives both continuity and injectivity under more concrete flight hypotheses. It assumes the same enclosures and jointly continuous observations of voltage relative to the section, voltage velocity and projected gate coordinates. At the recorded return the voltage hits the section with positive velocity and the projected coordinates match $F$. Every earlier positive-time hit has negative velocity. A negative voltage relative to the section cannot be followed by a positive one before the return, and a strict negative-to-positive pair is visible before any later trial endpoint up to 19 ms. The final premise `Backward` specifies what uniqueness implies when two flights have the same arrival. These hypotheses concern the flow. They are not additional tests performed on the table.
* The analytic obligation for the [quartic checker in the original note](https://github.com/bigdog69-lab/left-to-solve-biology/blob/ed4814affa785254615f1f2ae5dba8b8bd795feb/notes/hodgkin-huxley-fold-of-cycles/bigdog69-lab-3.md) is to supply these enclosures at each fixed $|J-7.8575827403|\le10^{-8}$ µA/cm², as well as transverse first returns. Its signed-step series argument, rounding model and the link from executable outputs to exact trajectories are still human proof obligations. The kernel does not ingest the ODE, the C++ program or CSV parser. The input conversion and coordinate conventions should be audited against those sources. The smaller hyperbolic set, the flow entropy and periodic-orbit parts of #275 retain their separate mathematical arguments.

### Checking the first-return argument

One potential problem is a jump to a later crossing as the initial point varies. Here is the closed graph argument checked in `Verified.lean`. Consider candidate times in $[15,19]$ ms with zero relative voltage and nonnegative velocity. For every fixed pair $0<p<q$, require at least one of

$$
t\le q,\qquad V(x,p)\ge 0,\qquad V(x,q)\le 0.
$$

This is a closed condition and an arbitrary intersection remains closed. The return satisfies it. An earlier candidate is impossible by the velocity sign at earlier hits. Any later one is ruled out by a strict sign change across the real return. This identifies a compact graph on the union of the two sources. Projecting its closed subsets proves continuity of the time, hence of the returned coordinates. The global continuous functions in the formal interface can be taken as continuous extensions of observations on the relevant compact domain, since only values through 19 ms on these sources are needed.

If two flights end at the same state, following them backward for the shorter duration identifies an upward crossing on the longer flight. Unequal durations would give an earlier upward crossing. Equal durations give equal initial states by uniqueness. The formal theorem uses exactly that overlap implication. It does not prove an ODE uniqueness theorem. The first-return continuity result needs no backward uniqueness.

### A different proof of the main implication

The full-word proof here uses one-dimensional paths in place of the periodic-point argument in #275. A path traversing a source region maps across the next target. Stop at the first hit of one target edge, and take the last hit of the opposite edge before that. The intervening segment stays horizontally inside the target by the intermediate value theorem. The two other coordinates already satisfy the required bounds. Repeat to realize any finite word. For a prescribed two-sided word take closed edge conditions on a product of compact sets indexed by the integers. Every finite subfamily is satisfiable by the finite-word result. Compactness yields an entire orbit. The compact core is the set of **all** time-zero states of complete orbits staying in the union.

Disjoint compact regions yield a uniform metric separation. Choosing one orbit for every word of length $n$ gives at least $2^n$ points separated by a fixed scale at some iterate before $n$. This proves the entropy lower bound. This proof by itself gives no periodicity for a periodic code. That additional statement in #275 uses its cyclic Brouwer argument.

### What survived attempts to falsify the calculation

| Test | Observation | Limit |
|---|---|---|
| Exact original submission | All four Git blob hashes matched #275. The Python checker and both C++ verifiers ran successfully again. | Repetition alone cannot detect a common defect. |
| Direct sparse multiplication | All 27,636 weighted rows across 27 connections passed. The calculation covers 28,395,052 derivative entries. All 27 maxima rounded up to the same millionth as before. The worst upper bound was 0.761135 on edge 7 to 8. | This reuses the step enclosures and trial preconditioner. |
| Cubic rate and error tests | Independent integer interval arithmetic enclosed all 57,054 setup entries inside their respective original intervals. Also passed 11,108 arithmetic cases and 6,336 time coefficient comparisons. | Only the finite table test is exhaustive. |
| Quartic stress replay | Raising selected arithmetic error allowances by a factor of 32 and widening the outward padding yielded 954 accepted boxes in 135,897 steps, up from 795 and 112,687. No final failures. The same Lean tree checks passed on the second table. | A stress test does not justify the original rounding rule. |
| Independent numerical shooting | All 3,943 distinct corner and center probes for the original partition and 4,854 for the stress partition fell within their respective enclosures. | A point sample cannot verify a continuum of states. |
| Transfer of the data | The separate comparison in `bridge.py` matched the original chart generator to all 12 affine and 28 polynomial coefficients in Lean. Both tables matched every cell, side, face and outward-rounded bound. | This check uses an external parser. |
| Negative controls | Lean proved the Boolean checker returns false after introducing a one-grid-unit gap, an incorrect exit bound, an excessive third coordinate or a time exactly at 17 ms, in four separate trials. | Tests rejection of these defects only. |

### Could the hypotheses be inconsistent?

I tested the two partitions together. On each source, refine into an ordinary rectangular grid using **all** $\xi$ and $s$ endpoints, including face subdivisions. At every grid vertex, intersect all closed output boxes from either run whose closed input box contains the vertex. The separate integer check in `overlap.py` found strictly positive intersection widths at all 1,586 vertices across the two sources. The smallest widths over those vertices for $c_1,c_2,c_3,T$ were respectively $189186,408518,311,310554088$ in units of $10^{-12}$.

This gives a witness to consistency for the main conditional theorem. Choose the intersection midpoint in each coordinate at each vertex, interpolate bilinearly on every refined rectangle and ignore $\zeta$. The interpolant is continuous across edges. On every original closed box or face it obeys all four output bounds by convexity, since the box or face is a union of refined cells or segments. Convert outputs back to the normalized coordinates. The source parametrizations have continuous inverses on their images by compactness and injectivity, and their images are disjoint. Hence this defines suitable $F,T$ on each source, which can be defined arbitrarily elsewhere. This consistency argument is external to Lean. The witness collapses the third coordinate, so it cannot supply the extra injectivity assumption or identify a physical first return.

### Two scope clarifications

1. In the smaller construction, the binary block subsystem is invariant under $P^{26}$. A single return can shift the block alignment. The checker in `Marker.lean` proves the path coding by markers at vertex 7, the inverse for markers separated by at least 26 indices, the binary embedding for shift power 26, least periods, mixing and density of periodic paths. These are results about the graph. Connecting that graph to actual solutions still uses the matching proof.
2. The four covering inequalities cannot establish uniqueness or uniform hyperbolicity on the larger set. For a check on that inference, take boxes $[c_i-1,c_i+1]\times[-1,1]^2$ with $c_A=-2,c_B=2$ and $\sigma_A=1,\sigma_B=-1$. On each set consider

$$
(x,y,z)\mapsto (4\sigma_i(x-c_i),\;\sigma_i(y/4-1/2),\;z-z^3(z^2-1/4)/8).
$$

The end faces straddle both boxes and the other coordinates are strictly inside. The third component has positive derivative throughout $[-1,1]$, maps $[-1/2,1/2]$ onto itself, and has derivative 1 at zero. Every $(-8/3,-2/3,z)$ for $|z|\le1/2$ has a complete all-A orbit. The fixed point at $z=0$ is nonhyperbolic. This is a counterexample to the stronger inference alone. It respects the distinction between the two results of #275.

## Replay

Use the [biology repository's pinned toolchain](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/a84d25c5621c4f1c416613194da4408ccc15bc2b/lean-toolchain) and Mathlib commit `0df444a360eaa60ab8c11dca51a86af692955474`. The nine Lean files below are plain source. Keep them together with `controls.py` and `check-lean.sh` in a fresh `formal` directory. The large `Trace.lean` file is already generated. The reference run used Lean 4.33.1, Python 3.12, Linux x86-64 and GCC 14.2. The core Lean build does not run the numerical verifiers. It requires the Mathlib dependencies available to Lake.

To extract all files from this note, save it as `audit.md` and use the following Python 3 script in a fresh directory. Inspect source before executing. Each file is created exclusively.

```python
from pathlib import Path
import re
s = Path('audit.md').read_text()
for name, body in re.findall(r'^### File `([a-zA-Z0-9_./-]+)`\n\n```\w+\n(.*?)^```', s, re.M | re.S):
    p = Path(name)
    if p.is_absolute() or '..' in p.parts:
        raise ValueError(name)
    p.parent.mkdir(exist_ok=True, parents=True)
    with p.open('x') as f:
        f.write(body)
```

From a Mathlib checkout at the pinned commit, run the commands below. Use the absolute path to the extracted directory in place of the example. The optional final command replays declarations through the same Lean kernel. I ran it successfully on all nine modules. No admitted proofs, custom axioms or native decision procedures are used. The main conditional theorems list only `propext`, `Classical.choice` and `Quot.sound`.

```sh
lake exe cache get Mathlib.Topology.Instances.Real.Lemmas Mathlib.Topology.Order.IntermediateValue Mathlib.Dynamics.TopologicalEntropy.NetEntropy Mathlib.Tactic.Linarith Mathlib.Tactic.NormNum
lake env bash /path/to/formal/check-lean.sh
lake env bash -c 'cd /path/to/formal && export LEAN_PATH="$PWD:$LEAN_PATH" && LEAN_NUM_THREADS=2 leanchecker -v Verified Trace Tiles Returns Factor Entropy Geometry Cover Marker'
```

For numerical replay place [the #275 note](https://github.com/bigdog69-lab/left-to-solve-biology/blob/ed4814affa785254615f1f2ae5dba8b8bd795feb/notes/hodgkin-huxley-fold-of-cycles/bigdog69-lab-3.md) at `original/note.md` and [the Python verifier](https://github.com/bigdog69-lab/left-to-solve-biology/blob/ed4814affa785254615f1f2ae5dba8b8bd795feb/evidence/hodgkin-huxley-fold-of-cycles/bigdog69-lab-3/run.py) at `original/run.py`. Use trusted sources. The scripts compile and execute code. The quartic replay includes instrumentation for 17-digit leaf records, checks underflow flags and also runs the enlarged-budget variant. Rounded machine outputs can depend on platform and compiler. The emitted Lean table is generated by recovering the binary64 inputs from round-tripping decimals, then applying exact rational floor and ceiling. An exact byte comparison is intended for this particular environment.

```sh
set -eu
python3 -I extra/python/audit.py original/run.py
python3 -I extra/python/check_all.py original/run.py
for name in setup core jets; do
  python3 -I "extra/cubic/audit_$name.py" original/note.md
done
(cd extra/quartic && bash replay.sh ../../original/note.md)
python3 -I formal/emit.py extra/quartic/baseline.csv | cmp - formal/Trace.lean
python3 -I formal/emit.py extra/quartic/leaves.csv > formal/Stress.lean
python3 -I extra/quartic/overlap.py formal/Trace.lean formal/Stress.lean
python3 -I extra/bridge.py
```

Run the Lean build again after regenerating the two tables to check the alternate partition as well. The independent direct matrix calculation is exact integer arithmetic on derivatives obtained from the original checker. The point probes use long-double midpoint extrapolation and a separate rate implementation. The rate-table oracle uses 768 fractional bits and 224th-order exponential sums. All data and test code here are for review of the claims in #275.


## Reproducible source

### File `formal/Geometry.lean`

```lean
import Std

/-!
# Geometry of the two Hodgkin–Huxley input regions

Decimal chart data adapted from Chase Hendrick, hh-dynamics, copyright 2026,
Apache-2.0. Source file work/chaos/data/horseshoe_Jgo.json, commit
7c19e93d2c24bfd289e62b82dcbe0047a17dfe5e, SHA-256 of the full JSON file
c7404054f7f83f96ceba2dfe281196ae2d3ed8c03859b1a245f48c998c4ffbda.
Only the origin, the matrix and the two polynomial charts enter this file.
The exact integer coefficients below have been scaled by 10^27 for the
polynomials and by 10^18 for the affine map. See the accompanying notice.

Run with Lean 4.33.1 using the command `lean Geometry.lean`.
The check covers the full parameter cubes, with no discretization. In particular
`initial_upward` proves physical gate and voltage-rate bounds, `separated_stronger`
excludes simultaneous coordinate differences of at most 1.64·10^(-7), and
`unique_input` proves that a gate triple has at most one symbol and parameter triple.

The chart variables range over an arbitrary linearly ordered field. The claims
are about the initial section at u = 4.5 and its voltage derivative.
They say nothing about integrating a trajectory or about a subsequent hit.
-/
namespace HHGeometry
open Lean.Grind Std
set_option maxHeartbeats 2000000
variable {R : Type u} [Field R] [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

-- Ascending powers of s. Divide each polynomial by 10^27 for chart units.
def za (s : R) : R :=
  5835445253503095000000
  - 16456572362756090000000*s
  + 11784435295728329000000*s^2
  - 302122643584361160000*s^3
  + 81331114719224020000*s^4
  - 432761625048681100*s^5
  - 14293962429941098000*s^6
  - 53773195424312610000*s^7
  + 42690503230744070000*s^8

def wa (_s : R) : R := 2500000000000000000000

def zb (s : R) : R :=
  23418539444123060000000
  - 4337233511389157000000*s
  + 12736080237999294000000*s^2
  - 50702307741685650000*s^3
  - 74733779412962090000*s^4
  + 312216041875330140*s^5
  + 14296017451670677000*s^6
  + 53773201025085406000*s^7
  - 42690489644689510000*s^8

def wb (s : R) : R :=
  103256122555686810000
  - 91396304311969060000*s
  + 56014633543602320000*s^2
  - 35800164614018240000*s^3
  + 23241044967206950000*s^4
  - 108452654927383400*s^5
  - 4288436207710840500*s^6
  - 16131986306516422000*s^7
  + 12807108175894240000*s^8

def UnitI (s : R) : Prop := -1 ≤ s ∧ s ≤ 1

-- The certificates below expand 256 times each slack polynomial in the
-- nonnegative basis (1+s)^k (1-s)^(8-k), with the binomial factors
-- absorbed into the coefficients. For strict inequalities, one extra
-- integer unit at scale 10^27 is subtracted before the expansion.
theorem pow_nn {x : R} (h : 0 ≤ x) (k : Nat) : 0 ≤ x^k := by
  induction k with
  | zero => rw [Semiring.pow_zero]; grind
  | succ k ih => rw [Semiring.pow_succ]; exact OrderedRing.mul_nonneg ih h

theorem basis_nn {s : R} (h : UnitI s) (k j : Nat) : 0 ≤ (1+s)^k * (1-s)^j :=
  OrderedRing.mul_nonneg (pow_nn (by unfold UnitI at h; grind) k)
    (pow_nn (by unfold UnitI at h; grind) j)

theorem widthBpos {s : R} (hs : UnitI s) : 47500000000000000000 < wb s := by
  have hid : 256 * (wb s - 47500000000000000000 - 1) =
      286967380922110584899 * ((1+s)^0 * (1-s)^8) +
      1107773725994490743192 * ((1+s)^1 * (1-s)^7) +
      3467289904079913019172 * ((1+s)^2 * (1-s)^6) +
      3003482706584923070344 * ((1+s)^3 * (1-s)^5) +
      4421610447655000404930 * ((1+s)^4 * (1-s)^4) +
      1324382345941339485544 * ((1+s)^5 * (1-s)^3) +
      600132235838102016772 * ((1+s)^6 * (1-s)^2) +
      61835062092695660792 * ((1+s)^7 * (1-s)^1) +
      93565147248374099 * ((1+s)^8 * (1-s)^0) := by
    unfold wb
    grind
  have h0 := basis_nn hs 0 8
  have h1 := basis_nn hs 1 7
  have h2 := basis_nn hs 2 6
  have h3 := basis_nn hs 3 5
  have h4 := basis_nn hs 4 4
  have h5 := basis_nn hs 5 3
  have h6 := basis_nn hs 6 2
  have h7 := basis_nn hs 7 1
  have h8 := basis_nn hs 8 0
  grind

theorem widthBlim {s : R} (hs : UnitI s) : wb s ≤ 2500000000000000000000 := by
  have hid : 256 * (2500000000000000000000 - wb s) =
      2165532619077889415100 * ((1+s)^0 * (1-s)^8) +
      18512226274005509256800 * ((1+s)^1 * (1-s)^7) +
      65202710095920086980800 * ((1+s)^2 * (1-s)^6) +
      134336517293415076929600 * ((1+s)^3 * (1-s)^5) +
      167253389552344999595000 * ((1+s)^4 * (1-s)^4) +
      136015617654058660514400 * ((1+s)^5 * (1-s)^3) +
      68069867764161897983200 * ((1+s)^6 * (1-s)^2) +
      19558164937907304339200 * ((1+s)^7 * (1-s)^1) +
      2452406434852751625900 * ((1+s)^8 * (1-s)^0) := by
    unfold wb
    grind
  have h0 := basis_nn hs 0 8
  have h1 := basis_nn hs 1 7
  have h2 := basis_nn hs 2 6
  have h3 := basis_nn hs 3 5
  have h4 := basis_nn hs 4 4
  have h5 := basis_nn hs 5 3
  have h6 := basis_nn hs 6 2
  have h7 := basis_nn hs 7 1
  have h8 := basis_nn hs 8 0
  grind

theorem edgeGap {s : R} (hs : UnitI s) : za s + wa s + 3000000000000000000000 < zb s - wb s := by
  have hid : 256 * (zb s - wb s - (za s + wa s) - 3000000000000000000000 - 1) =
      8365283516880962859 * ((1+s)^0 * (1-s)^8) +
      26980142145669397895272 * ((1+s)^1 * (1-s)^7) +
      165011816055496583099252 * ((1+s)^2 * (1-s)^6) +
      505417865499809003726104 * ((1+s)^3 * (1-s)^5) +
      821354574808143314584930 * ((1+s)^4 * (1-s)^4) +
      840419050300034548877784 * ((1+s)^5 * (1-s)^3) +
      509223099408557264464692 * ((1+s)^6 * (1-s)^2) +
      173170291701284618780712 * ((1+s)^7 * (1-s)^1) +
      25253340221943604248139 * ((1+s)^8 * (1-s)^0) := by
    unfold za wa zb wb
    grind
  have h0 := basis_nn hs 0 8
  have h1 := basis_nn hs 1 7
  have h2 := basis_nn hs 2 6
  have h3 := basis_nn hs 3 5
  have h4 := basis_nn hs 4 4
  have h5 := basis_nn hs 5 3
  have h6 := basis_nn hs 6 2
  have h7 := basis_nn hs 7 1
  have h8 := basis_nn hs 8 0
  grind

theorem leftA {s : R} (hs : UnitI s) : -3200000000000000000000 < za s - wa s := by
  have hid : 256 * (za s - wa s + 3200000000000000000000 - 1) =
      35242509168141263443099 * ((1+s)^0 * (1-s)^8) +
      198157129802721177129792 * ((1+s)^1 * (1-s)^7) +
      461482769066970966345772 * ((1+s)^2 * (1-s)^6) +
      544228398033507580274544 * ((1+s)^3 * (1-s)^5) +
      343256076326700199999930 * ((1+s)^4 * (1-s)^4) +
      88570299931729563101344 * ((1+s)^5 * (1-s)^3) +
      403315058757332630172 * ((1+s)^6 * (1-s)^2) +
      116780266902598534192 * ((1+s)^7 * (1-s)^1) +
      1616707241361638540899 * ((1+s)^8 * (1-s)^0) := by
    unfold za wa
    grind
  have h0 := basis_nn hs 0 8
  have h1 := basis_nn hs 1 7
  have h2 := basis_nn hs 2 6
  have h3 := basis_nn hs 3 5
  have h4 := basis_nn hs 4 4
  have h5 := basis_nn hs 5 3
  have h6 := basis_nn hs 6 2
  have h7 := basis_nn hs 7 1
  have h8 := basis_nn hs 8 0
  grind

theorem rightB {s : R} (hs : UnitI s) : zb s + wb s < 41000000000000000000000 := by
  have hid : 256 * (41000000000000000000000 - zb s - wb s - 1) =
      280190786497634424239 * ((1+s)^0 * (1-s)^8) +
      61487180599620443488512 * ((1+s)^1 * (1-s)^7) +
      377510835069372624516492 * ((1+s)^2 * (1-s)^6) +
      966226771053513569858384 * ((1+s)^3 * (1-s)^5) +
      1353896127969846484604930 * ((1+s)^4 * (1-s)^4) +
      1090241885076353209049504 * ((1+s)^5 * (1-s)^3) +
      500113321061009198871452 * ((1+s)^6 * (1-s)^2) +
      115429257907627391363472 * ((1+s)^7 * (1-s)^1) +
      9234765406400260462759 * ((1+s)^8 * (1-s)^0) := by
    unfold zb wb
    grind
  have h0 := basis_nn hs 0 8
  have h1 := basis_nn hs 1 7
  have h2 := basis_nn hs 2 6
  have h3 := basis_nn hs 3 5
  have h4 := basis_nn hs 4 4
  have h5 := basis_nn hs 5 3
  have h6 := basis_nn hs 6 2
  have h7 := basis_nn hs 7 1
  have h8 := basis_nn hs 8 0
  grind

structure Triple (R : Type u) where
  x : R
  y : R
  z : R

-- The origin and all rows of the basis have common scale 10^18.
def origin : Triple R := ⟨85083376799979680, 376983747223914870, 437272801513277740⟩

def basis : Triple (Triple R) :=
  ⟨⟨ -34711115636964710,  17288667914616557, 997234163857721900⟩,
   ⟨-191726581453197240, 125141631291760650,  66537034152858360⟩,
   ⟨-980834367472667600, 991988242913884100, -33118658202464190⟩⟩

def dot (a b : Triple R) : R := a.x*b.x + a.y*b.y + a.z*b.z

/-- The physical coordinates m, n and h, in that order. -/
def gates (c : Triple R) : Triple R :=
  ⟨(origin.x + dot basis.x c) / 10^18,
   (origin.y + dot basis.y c) / 10^18,
   (origin.z + dot basis.z c) / 10^18⟩

def det3 (b : Triple (Triple R)) : R :=
  b.x.x * (b.y.y * b.z.z - b.y.z * b.z.y) -
  b.x.y * (b.y.x * b.z.z - b.y.z * b.z.x) +
  b.x.z * (b.y.x * b.z.y - b.y.y * b.z.x)

theorem determinant :
    -67/1000 < det3 (basis (R := R)) / 10^54 ∧
    det3 (basis (R := R)) / 10^54 < -66/1000 := by
  simp only [det3, basis]
  grind

def Near (a b r : R) : Prop := -r ≤ a - b ∧ a - b ≤ r
def Close (p q : Triple R) (r : R) : Prop :=
  Near p.x q.x r ∧ Near p.y q.y r ∧ Near p.z q.z r

/-- Eliminate the three linear equations directly, retaining separate row bounds. -/
theorem component_bounds {c d : Triple R} {r : R} (h : Close (gates c) (gates d) r) :
    Near c.x d.x (1792*r/100) ∧ Near c.y d.y (1877*r/100) ∧ Near c.z d.z (131*r/100) := by
  simp only [Close, Near, gates, dot, origin, basis] at *
  grind

theorem inverse_bound {c d : Triple R} {r : R} (h : Close (gates c) (gates d) r) :
    Close c d (1877*r/100) := by
  have k := component_bounds h
  simp only [Close, Near] at k ⊢
  grind

theorem gates_injective {c d : Triple R} (h : gates c = gates d) : c = d := by
  have e : Close (gates c) (gates d) 0 := by
    rw [h]
    unfold Close Near
    grind
  have k := inverse_bound e
  cases c
  cases d
  simp only [Close, Near] at k
  grind

def Prism (c : Triple R) : Prop :=
  -32/10^7 < c.x ∧ c.x < 41/10^6 ∧
  -48/10^4 ≤ c.y ∧ c.y ≤ 8/10^4 ∧
  -1/10^6 ≤ c.z ∧ c.z ≤ 1/10^6

def GateBox (g : Triple R) : Prop :=
  8499797/10^8 ≤ g.x ∧ g.x ≤ 8509832/10^8 ∧
  37637514/10^8 ≤ g.y ∧ g.y ≤ 37708455/10^8 ∧
  43247101/10^8 ≤ g.z ∧ g.z ≤ 43806957/10^8

theorem gate_bounds {c : Triple R} (h : Prism c) : GateBox (gates c) := by
  simp only [GateBox, gates, dot, origin, basis, Prism] at *
  grind

def InBand (J : R) : Prop := Near J (78575827403 / 10^10) (1/10^8)
/-- The voltage derivative at u = 4.5 mV under drive J, in mV/ms. -/
def voltage_rate (J : R) (g : Triple R) : R :=
  J + 120 * (1105/10) * g.x^3 * g.z - 36 * (165/10) * g.y^4 + (3/10)*(6113/1000)

theorem pos_mul {a b c d : R} (ha : 0 ≤ a) (hc : 0 ≤ c) (hab : a ≤ b) (hcd : c ≤ d) :
    a*c ≤ b*d := by
  have m := OrderedRing.mul_le_mul_of_nonneg_right hab hc
  have n := OrderedRing.mul_le_mul_of_nonneg_left hcd (show 0 ≤ b by grind)
  exact Std.le_trans m n

theorem v_bound {g : Triple R} {J : R} (hg : GateBox g) (hj : InBand J) :
    1203/1000 < voltage_rate J g ∧ voltage_rate J g < 1352/1000 := by
  rcases hg with ⟨hm, hM, hn, hN, hh, hH⟩
  have m2 := pos_mul (by grind) (by grind) hm hm
  have m3 := pos_mul (by grind) (by grind) m2 hm
  have m3h := pos_mul (by grind) (by grind) m3 hh
  have n2 := pos_mul (by grind) (by grind) hn hn
  have n4 := pos_mul (by grind) (by grind) n2 n2
  have p : 0 ≤ g.x := by grind
  have q : 0 ≤ g.y := by grind
  have s : 0 ≤ g.z := by grind
  have M2 := pos_mul p p hM hM
  have M3 := pos_mul (OrderedRing.mul_nonneg p p) p M2 hM
  have M3H := pos_mul (OrderedRing.mul_nonneg (OrderedRing.mul_nonneg p p) p) s M3 hH
  have N2 := pos_mul q q hN hN
  have N4 := pos_mul (OrderedRing.mul_nonneg q q) (OrderedRing.mul_nonneg q q) N2 N2
  unfold InBand Near at hj
  unfold voltage_rate
  grind

inductive Label where
  | A
  | B

/-- Both region maps use a closed parameter cube in the order ξ, s, ζ. -/
def Cube (p : Triple R) : Prop := UnitI p.x ∧ UnitI p.y ∧ UnitI p.z

def center (i : Label) (s : R) : R :=
  (match i with | .A => za s | .B => zb s) / 10^27

def width (i : Label) (s : R) : R :=
  (match i with | .A => wa s | .B => wb s) / 10^27

def coords (i : Label) (p : Triple R) : Triple R :=
  ⟨center i p.y + width i p.y * p.x, (-20 + 28 * p.y) / 10^4, p.z / 10^6⟩

def chart (i : Label) (p : Triple R) : Triple R := gates (coords i p)

theorem widths (i : Label) {s : R} (hs : UnitI s) :
    475/10^10 < width i s ∧ width i s ≤ 25/10^7 := by
  cases i with
  | A => simp only [width, wa]; grind
  | B =>
    have h := widthBpos hs
    have g := widthBlim hs
    simp only [width]
    grind

theorem horizontal_gap {s : R} (hs : UnitI s) :
    center .A s + width .A s + 3/10^6 < center .B s - width .B s := by
  have h := edgeGap hs
  simp only [center, width]
  grind

theorem between_edges (i : Label) {p : Triple R} (hp : Cube p) :
    center i p.y - width i p.y ≤ (coords i p).x ∧
    (coords i p).x ≤ center i p.y + width i p.y := by
  have hw := widths i hp.2.1
  have hn : 0 ≤ width i p.y := by grind
  have hl := OrderedRing.mul_le_mul_of_nonneg_left hp.1.1 hn
  have hr := OrderedRing.mul_le_mul_of_nonneg_left hp.1.2 hn
  simp only [coords]
  grind

theorem prism_bound (i : Label) {p : Triple R} (hp : Cube p) : Prism (coords i p) := by
  have hs := hp.2.1
  have hlo : -32/10^7 < center .A p.y - width .A p.y := by
    have h := leftA hs
    simp only [center, width]
    grind
  have hhi : center .B p.y + width .B p.y < 41/10^6 := by
    have h := rightB hs
    simp only [center, width]
    grind
  have ab := horizontal_gap hs
  have a := widths .A hs
  have b := widths .B hs
  have m := between_edges i hp
  have hz := hp.2.2
  unfold UnitI at hs hz
  simp only [Prism, coords] at m ⊢
  cases i <;> grind

def Physical (g : Triple R) : Prop :=
  0 < g.x ∧ g.x < 1 ∧ 0 < g.y ∧ g.y < 1 ∧ 0 < g.z ∧ g.z < 1

/-- Both full closed cubes, for every drive in the wider ±10^(-8) band. -/
theorem initial_upward (i : Label) {p : Triple R} (hp : Cube p) {J : R} (hj : InBand J) :
    Physical (chart i p) ∧
    1203/1000 < voltage_rate J (chart i p) ∧ voltage_rate J (chart i p) < 1352/1000 := by
  have hg : GateBox (chart i p) := gate_bounds (prism_bound i hp)
  refine ⟨?_, v_bound hg hj⟩
  unfold GateBox at hg
  unfold Physical
  grind

-- The product and power lemmas below give direct bounds on the change
-- in the edge between nearby arguments, independently of the slope check.
theorem near_product {x y r : R} (hx : UnitI x) (hy : -r ≤ y ∧ y ≤ r) :
    -r ≤ x*y ∧ x*y ≤ r := by
  rcases hx with ⟨xl,xu⟩
  rcases hy with ⟨yl,yu⟩
  by_cases h : 0 ≤ x
  · have h1 := OrderedRing.mul_le_mul_of_nonneg_left yu h
    have h2 := OrderedRing.mul_le_mul_of_nonneg_left yl h
    have h3 := OrderedRing.mul_le_mul_of_nonneg_right xu (show 0 ≤ r by grind)
    grind
  · have h' : x ≤ 0 := by grind
    have h1 := OrderedRing.mul_le_mul_of_nonpos_left yu h'
    have h2 := OrderedRing.mul_le_mul_of_nonpos_left yl h'
    have h3 := OrderedRing.mul_le_mul_of_nonneg_right xl (show 0 ≤ r by grind)
    grind

theorem unit_power {x : R} (hx : UnitI x) (k : Nat) : UnitI (x^k) := by
  induction k with
  | zero => rw [Semiring.pow_zero]; unfold UnitI; grind
  | succ k ih => rw [Semiring.pow_succ]; exact near_product ih hx

theorem near_step {x y a b : R} (hx : UnitI x) (hy : UnitI y) (hxy : Near x y a)
    {k : Nat} (hk : Near (x^k) (y^k) b) : Near (x^(k+1)) (y^(k+1)) (a+b) := by
  have h1 := near_product (unit_power hx k) hxy
  have h2 := near_product hy hk
  unfold Near
  rw [Semiring.pow_succ, Semiring.pow_succ]
  grind

/-- The right boundary of the first strip in unscaled chart coordinates. -/
def right_edge (s : R) : R := center .A s + width .A s

def first_coeff (s : R) : R :=
  - 16456572362756090000000
  + 23568870591456658000000*s
  - 906367930753083480000*s^2
  + 325324458876896080000*s^3
  - 2163808125243405500*s^4
  - 85763774579646588000*s^5
  - 376412367970188270000*s^6
  + 341524025845952560000*s^7

/-- Exact Taylor identity. The same seven coefficients work at every increment t.
Thus first_coeff / 10^27 is the formal linear coefficient of the translated edge. -/
theorem edge_expansion (s : R) :
    ∃ c₂ c₃ c₄ c₅ c₆ c₇ c₈ : R, ∀ t : R,
      right_edge (s+t) = right_edge s + first_coeff s / 10^27 * t +
        c₂*t^2 + c₃*t^3 + c₄*t^4 + c₅*t^5 + c₆*t^6 + c₇*t^7 + c₈*t^8 := by
  refine ⟨
    (11784435295728329000000
      - 906367930753083480000*s
      + 487986688315344120000*s^2
      - 4327616250486811000*s^3
      - 214409436449116470000*s^4
      - 1129237103910564810000*s^5
      + 1195334090460833960000*s^6) / 10^27,
    (- 302122643584361160000
      + 325324458876896080000*s
      - 4327616250486811000*s^2
      - 285879248598821960000*s^3
      - 1882061839850941350000*s^4
      + 2390668180921667920000*s^5) / 10^27,
    (81331114719224020000
      - 2163808125243405500*s
      - 214409436449116470000*s^2
      - 1882061839850941350000*s^3
      + 2988335226152084900000*s^4) / 10^27,
    (- 432761625048681100
      - 85763774579646588000*s
      - 1129237103910564810000*s^2
      + 2390668180921667920000*s^3) / 10^27,
    (- 14293962429941098000 - 376412367970188270000*s + 1195334090460833960000*s^2) / 10^27,
    (- 53773195424312610000 + 341524025845952560000*s) / 10^27,
    (42690503230744070000) / 10^27, ?_⟩
  intro t
  simp only [right_edge, center, width, za, wa, first_coeff]
  grind

theorem slope_lower {s : R} (hs : UnitI s) : -42000000000000000000000 < first_coeff s := by
  have hid : 256 * (first_coeff s + 42000000000000000000000 - 1) =
      108528228795534792499 * ((1+s)^0 * (1-s)^8) +
      62041342986242381183992 * ((1+s)^1 * (1-s)^7) +
      375827104606795317765972 * ((1+s)^2 * (1-s)^6) +
      1109835447418979920687944 * ((1+s)^3 * (1-s)^5) +
      1800854754745554957066930 * ((1+s)^4 * (1-s)^4) +
      1755268092454601160991944 * ((1+s)^5 * (1-s)^3) +
      1044359911154079415477972 * ((1+s)^6 * (1-s)^2) +
      342413854707397017135992 * ((1+s)^7 * (1-s)^1) +
      48408438831995254896499 * ((1+s)^8 * (1-s)^0) := by
    unfold first_coeff
    grind
  have h0 := basis_nn hs 0 8
  have h1 := basis_nn hs 1 7
  have h2 := basis_nn hs 2 6
  have h3 := basis_nn hs 3 5
  have h4 := basis_nn hs 4 4
  have h5 := basis_nn hs 5 3
  have h6 := basis_nn hs 6 2
  have h7 := basis_nn hs 7 1
  have h8 := basis_nn hs 8 0
  grind

theorem slope_upper {s : R} (hs : UnitI s) : first_coeff s < 42000000000000000000000 := by
  have hid : 256 * (42000000000000000000000 - first_coeff s - 1) =
      83891471771204465207499 * ((1+s)^0 * (1-s)^8) +
      609958657013757618815992 * ((1+s)^1 * (1-s)^7) +
      1976172895393204682233972 * ((1+s)^2 * (1-s)^6) +
      3594164552581020079311944 * ((1+s)^3 * (1-s)^5) +
      4079145245254445042932930 * ((1+s)^4 * (1-s)^4) +
      2948731907545398839007944 * ((1+s)^5 * (1-s)^3) +
      1307640088845920584521972 * ((1+s)^6 * (1-s)^2) +
      329586145292602982863992 * ((1+s)^7 * (1-s)^1) +
      35591561168004745103499 * ((1+s)^8 * (1-s)^0) := by
    unfold first_coeff
    grind
  have h0 := basis_nn hs 0 8
  have h1 := basis_nn hs 1 7
  have h2 := basis_nn hs 2 6
  have h3 := basis_nn hs 3 5
  have h4 := basis_nn hs 4 4
  have h5 := basis_nn hs 5 3
  have h6 := basis_nn hs 6 2
  have h7 := basis_nn hs 7 1
  have h8 := basis_nn hs 8 0
  grind

/-- The formal slope lies strictly between ±42·10^(-6) on the full interval. -/
theorem edge_slope {s : R} (hs : UnitI s) :
    -42/10^6 < first_coeff s / 10^27 ∧ first_coeff s / 10^27 < 42/10^6 := by
  have lo := slope_lower hs
  have hi := slope_upper hs
  grind

-- A direct finite difference estimate suffices, without differentiating.
theorem edge_variation {s t : R} (hs : UnitI s) (ht : UnitI t)
    (h : Near s t (11/10^4)) :
    center .A s + width .A s ≤ center .A t + width .A t + 5/10^8 := by
  have h1 : Near (s^1) (t^1) (11/10^4) := by
    rw [Semiring.pow_one, Semiring.pow_one]
    exact h
  have h2 := near_step hs ht h h1
  have h3 := near_step hs ht h h2
  have h4 := near_step hs ht h h3
  have h5 := near_step hs ht h h4
  have h6 := near_step hs ht h h5
  have h7 := near_step hs ht h h6
  have h8 := near_step hs ht h h7
  unfold Near at h h2 h3 h4 h5 h6 h7 h8
  simp only [center, width, za, wa]
  grind

/-- The maximum of the three absolute gate differences exceeds 1.64·10^(-7). -/
theorem separated_stronger {p q : Triple R} (hp : Cube p) (hq : Cube q) :
    ¬ Close (chart .A p) (chart .B q) (164/10^9) := by
  intro h
  have c := component_bounds (c := coords .A p) (d := coords .B q) h
  have h1 := c.1
  have h2 := c.2.1
  have hst : Near p.y q.y (11/10^4) := by
    simp only [Near, coords] at h2 ⊢
    grind
  have hv := edge_variation hp.2.1 hq.2.1 hst
  have hg := horizontal_gap hq.2.1
  have hp' := (between_edges .A hp).2
  have hq' := (between_edges .B hq).1
  unfold Near at h1
  grind

/-- The original separation threshold follows from the stronger estimate. -/
theorem separated {p q : Triple R} (hp : Cube p) (hq : Cube q) :
    ¬ Close (chart .A p) (chart .B q) (15/10^8) := by
  intro h
  apply separated_stronger hp hq
  unfold Close Near at h ⊢
  grind

/-- A physical state determines both the symbol and all three parameters. -/
theorem unique_input {i j : Label} {p q : Triple R} (hp : Cube p) (hq : Cube q)
    (h : chart i p = chart j q) : i = j ∧ p = q := by
  have hij : i = j := by
    cases i <;> cases j
    · rfl
    · exfalso
      apply separated hp hq
      rw [h]
      unfold Close Near
      grind
    · exfalso
      apply separated hq hp
      rw [h]
      unfold Close Near
      grind
    · rfl
  subst j
  refine ⟨rfl, ?_⟩
  have hc := gates_injective (c := coords i p) (d := coords i q) h
  have hw := widths i hp.2.1
  have hpos : 0 < width i p.y := by grind
  have hy : p.y = q.y := by
    have t := congrArg Triple.y hc
    simp only [coords] at t
    grind
  have hz : p.z = q.z := by
    have t := congrArg Triple.z hc
    simp only [coords] at t
    grind
  have hx : p.x = q.x := by
    have t := congrArg Triple.x hc
    simp only [coords, ← hy] at t
    have same : width i p.y * p.x = width i p.y * q.x := by grind
    have l := (Field.IsOrdered.mul_le_mul_iff_of_pos_left (a := p.x) (b := q.x) hpos).mp
    have r := (Field.IsOrdered.mul_le_mul_iff_of_pos_left (a := q.x) (b := p.x) hpos).mp
    grind
  cases p
  cases q
  grind

#print axioms edge_expansion
#print axioms edge_slope
#print axioms determinant
#print axioms component_bounds
#print axioms separated_stronger
#print axioms unique_input
#print axioms widths
#print axioms horizontal_gap
#print axioms inverse_bound
#print axioms prism_bound
#print axioms initial_upward
#print axioms separated

end HHGeometry
```

### File `formal/Cover.lean`

```lean
import Mathlib.Topology.Instances.Real.Lemmas
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Dynamics.TopologicalEntropy.NetEntropy
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-!
A path argument for the two full return regions. No Brouwer theorem or uniqueness of an
orbit with prescribed code is assumed. The analytic hypotheses on the return map are
explicit inputs to the theorem. Here a Boolean denotes a whole section region.
-/
open Set Function

namespace HH

def Ends (x y : ℝ) : Prop :=
  (x = -1 ∧ y = 1) ∨ (x = 1 ∧ y = -1)

def Spans (x y : ℝ) : Prop :=
  (x ≤ -1 ∧ 1 ≤ y) ∨ (y ≤ -1 ∧ 1 ≤ x)

/-- Stop at the first right hit, then start at the last preceding left hit. -/
theorem rising {a b : ℝ} {f : ℝ → ℝ} (hab : a ≤ b)
    (hc : ContinuousOn f (Icc a b)) (ha : f a ≤ -1) (hb : 1 ≤ f b) :
    ∃ l r, a ≤ l ∧ l ≤ r ∧ r ≤ b ∧ f l = -1 ∧ f r = 1 ∧
      MapsTo f (Icc l r) (Icc (-1) 1) := by
  obtain ⟨t, ht, he⟩ := intermediate_value_Icc hab hc
    (show (1 : ℝ) ∈ Icc (f a) (f b) from ⟨by linarith, hb⟩)
  have hp : IsCompact (Icc a b ∩ f ⁻¹' {1}) :=
    isCompact_Icc.of_isClosed_subset
      (hc.preimage_isClosed_of_isClosed isClosed_Icc isClosed_singleton) inter_subset_left
  obtain ⟨r, hr, hrmin⟩ := hp.exists_isLeast ⟨t, ht, he⟩
  have fr : f r = 1 := hr.2
  have cr := hc.mono (Icc_subset_Icc le_rfl hr.1.2)
  obtain ⟨u, hu, hf⟩ := intermediate_value_Icc hr.1.1 cr
    (show (-1 : ℝ) ∈ Icc (f a) (f r) from ⟨ha, by linarith⟩)
  have hq : IsCompact (Icc a r ∩ f ⁻¹' {-1}) :=
    isCompact_Icc.of_isClosed_subset
      (cr.preimage_isClosed_of_isClosed isClosed_Icc isClosed_singleton) inter_subset_left
  obtain ⟨l, hl, hlmax⟩ := hq.exists_isGreatest ⟨u, hu, hf⟩
  have fl : f l = -1 := hl.2
  refine ⟨l, r, hl.1.1, hl.1.2, hr.1.2, fl, fr, ?_⟩
  intro z hz
  have az := hl.1.1.trans hz.1
  constructor
  · by_contra! h
    obtain ⟨w, hw, hw'⟩ := intermediate_value_Icc hz.2
      (cr.mono (Icc_subset_Icc az le_rfl))
      (show (-1 : ℝ) ∈ Icc (f z) (f r) from ⟨h.le, by linarith⟩)
    have wl : w ≤ l := hlmax ⟨⟨az.trans hw.1, hw.2⟩, hw'⟩
    have zl := le_antisymm (hw.1.trans wl) hz.1
    rw [zl, fl] at h
    exact (lt_irrefl _ h)
  · by_contra! h
    obtain ⟨w, hw, hw'⟩ := intermediate_value_Icc az
      (cr.mono (Icc_subset_Icc le_rfl hz.2))
      (show (1 : ℝ) ∈ Icc (f a) (f z) from ⟨by linarith, h.le⟩)
    have rw' : r ≤ w := hrmin ⟨⟨hw.1, hw.2.trans (hz.2.trans hr.1.2)⟩, hw'⟩
    have zr := le_antisymm hz.2 (rw'.trans hw.2)
    rw [zr, fr] at h
    exact (lt_irrefl _ h)

theorem subcross {a b : ℝ} {f : ℝ → ℝ} (hab : a ≤ b)
    (hc : ContinuousOn f (Icc a b)) (h : Spans (f a) (f b)) :
    ∃ l r, a ≤ l ∧ l ≤ r ∧ r ≤ b ∧ Ends (f l) (f r) ∧
      MapsTo f (Icc l r) (Icc (-1) 1) := by
  rcases h with h | h
  · obtain ⟨l,r,hl,hlr,hr,fl,fr,hm⟩ := rising hab hc h.1 h.2
    exact ⟨l,r,hl,hlr,hr,Or.inl ⟨fl,fr⟩,hm⟩
  · obtain ⟨l,r,hl,hlr,hr,fl,fr,hm⟩ :=
      rising (f := fun t => -f t) hab hc.neg (by linarith [h.2])
        (by linarith [h.1])
    change -f l = -1 at fl
    change -f r = 1 at fr
    refine ⟨l,r,hl,hlr,hr,Or.inr ⟨by linarith, by linarith⟩,?_⟩
    intro z hz
    have hh : -f z ∈ Icc (-1) 1 := hm hz
    exact ⟨by linarith [hh.2], by linarith [hh.1]⟩

variable {X : Type*} [MetricSpace X]

/-- h i measures normalized horizontal position relative to target i. Outside the
regions it is only used on their images. P can be extended arbitrarily elsewhere. -/
structure Covers (P : X → X) (D : Bool → Set X) (h : Bool → X → ℝ) : Prop where
  compact : ∀ i, IsCompact (D i)
  continuous : ∀ i, ContinuousOn P (D i)
  projected : ∀ i j, ContinuousOn (h j ∘ P) (D i)
  path : ∀ i, ∃ g : ℝ → X, ContinuousOn g (Icc 0 1) ∧ MapsTo g (Icc 0 1) (D i) ∧
    Ends (h i (g 0)) (h i (g 1))
  faces : ∀ i j, ∀ x ∈ D i, ∀ y ∈ D i, Ends (h i x) (h i y) →
    Spans (h j (P x)) (h j (P y))
  entry : ∀ i j, ∀ x ∈ D i, h j (P x) ∈ Icc (-1) 1 → P x ∈ D j

variable {P : X → X} {D : Bool → Set X} {h : Bool → X → ℝ}

theorem Covers.finite (H : Covers P D h) (w : ℕ → Bool) (n : ℕ) :
    ∃ x, ∀ i ≤ n, P^[i] x ∈ D (w i) := by
  have aux : ∀ m : ℕ, ∀ v : ℕ → Bool, ∀ (a b : ℝ), a ≤ b →
      ∀ g : ℝ → X, ContinuousOn g (Icc a b) → MapsTo g (Icc a b) (D (v 0)) →
      Ends (h (v 0) (g a)) (h (v 0) (g b)) →
      ∃ t ∈ Icc a b, ∀ i ≤ m, P^[i] (g t) ∈ D (v i) := by
    intro m
    induction m with
    | zero =>
      intro v a b hab g _ gm _
      refine ⟨a, left_mem_Icc.mpr hab, ?_⟩
      intro i hi
      obtain rfl : i = 0 := by omega
      exact gm (left_mem_Icc.mpr hab)
    | succ m ih =>
      intro v a b hab g gc gm ends
      have hr := H.faces (v 0) (v 1) _ (gm (left_mem_Icc.mpr hab)) _
        (gm (right_mem_Icc.mpr hab)) ends
      obtain ⟨l,r,al,lr,rb,ee,me⟩ := subcross hab ((H.projected (v 0) (v 1)).comp gc gm) hr
      have sub := Icc_subset_Icc al rb
      have cg := ((H.continuous (v 0)).comp gc gm).mono sub
      have mg : MapsTo (P ∘ g) (Icc l r) (D (v 1)) :=
        fun _ ht => H.entry (v 0) (v 1) _ (gm (sub ht)) (me ht)
      obtain ⟨t,ht,hit⟩ := ih (fun k => v (k+1)) l r lr (P ∘ g) cg mg ee
      refine ⟨t, sub ht, ?_⟩
      rintro (_|i) hi
      · exact gm (sub ht)
      · exact hit i (Nat.le_of_succ_le_succ hi)
  obtain ⟨g,gc,gm,ge⟩ := H.path (w 0)
  obtain ⟨t,_,ht⟩ := aux n w 0 1 zero_le_one g gc gm ge
  exact ⟨g t, ht⟩

/-- The matching condition includes membership in the chosen source box. -/
def edgeSet (P : X → X) (S : Set X) (k : ℤ) : Set (ℤ → X) :=
  {x | x k ∈ S ∧ P (x k) = x (k+1)}

theorem edgeClosed {S : Set X} (hs : IsCompact S) (hp : ContinuousOn P S) (k : ℤ) :
    IsClosed (edgeSet P S k) := by
  let G := (fun z => (z, P z)) '' S
  have cg : IsCompact G := hs.image_of_continuousOn (continuousOn_id.prodMk hp)
  have eq : edgeSet P S k = (fun x : ℤ → X => (x k, x (k+1))) ⁻¹' G := by
    ext x
    change (x k ∈ S ∧ P (x k) = x (k+1)) ↔ ∃ y ∈ S, (y,P y) = (x k,x (k+1))
    constructor
    · rintro ⟨hx,hp'⟩
      exact ⟨x k,hx,Prod.ext rfl hp'⟩
    · rintro ⟨y,hy,he⟩
      obtain ⟨rfl,hv⟩ := Prod.mk.inj he
      exact ⟨hy,hv⟩
  rw [eq]
  exact cg.isClosed.preimage ((continuous_apply k).prodMk (continuous_apply (k+1)))

def unionBox (D : Bool → Set X) := D false ∪ D true

omit [MetricSpace X] in
theorem boxSub (i : Bool) : D i ⊆ unionBox D := by
  cases i
  · exact subset_union_left
  · exact subset_union_right

theorem Covers.compactUnion (H : Covers P D h) : IsCompact (unionBox D) :=
  (H.compact false).union (H.compact true)

theorem Covers.contUnion (H : Covers P D h) : ContinuousOn P (unionBox D) :=
  (H.continuous false).union_of_isClosed (H.continuous true)
    (H.compact false).isClosed (H.compact true).isClosed

/-- Simultaneous realization at all integer times by the finite intersection property. -/
theorem Covers.biInfinite (H : Covers P D h) (w : ℤ → Bool) :
    ∃ x : ℤ → X, ∀ k, x k ∈ D (w k) ∧ P (x k) = x (k+1) := by
  let W : Set (ℤ → X) := {x | ∀ k, x k ∈ unionBox D}
  have cw : IsCompact W :=
    isCompact_pi_infinite (s := fun _ : ℤ => unionBox D) (fun _ => H.compactUnion)
  let C : ℤ → Set (ℤ → X) := fun k => edgeSet P (D (w k)) k
  have cc : ∀ k, IsClosed (C k) := fun k =>
    edgeClosed (H.compact (w k)) (H.continuous (w k)) k
  have localMatch : ∀ u : Finset ℤ, (W ∩ ⋂ k ∈ u, C k).Nonempty := by
    intro u
    let n := u.sup Int.natAbs
    let v : ℕ → Bool := fun i => w ((i : ℤ) - n)
    obtain ⟨z,hz⟩ := H.finite v (2*n+1)
    let idx := fun k : ℤ => min (k+(n : ℤ)).toNat (2*n+1)
    let x : ℤ → X := fun k => P^[idx k] z
    refine ⟨x, ?_, mem_iInter₂.mpr ?_⟩
    · intro k
      exact boxSub (v (idx k)) (hz (idx k) (min_le_right _ _))
    · intro k hk
      have hkn : k.natAbs ≤ n := Finset.le_sup (f := Int.natAbs) hk
      have hi : (idx k : ℤ) - n = k := by dsimp [idx]; omega
      have hj : idx (k+1) = (idx k).succ := by dsimp [idx]; omega
      change x k ∈ D (w k) ∧ P (x k) = x (k+1)
      constructor
      · have hzk := hz (idx k) (min_le_right _ _)
        simpa only [v,hi] using hzk
      · dsimp only [x]
        rw [hj, iterate_succ_apply']
  obtain ⟨x,_,hx⟩ := cw.inter_iInter_nonempty C cc localMatch
  exact ⟨x, mem_iInter.mp hx⟩

def full (P : X → X) (S : Set X) : Set (ℤ → X) := ⋂ k, edgeSet P S k

def core (P : X → X) (S : Set X) : Set X := (fun x : ℤ → X => x 0) '' full P S

theorem coreCompact {S : Set X} (hs : IsCompact S) (hp : ContinuousOn P S) :
    IsCompact (core P S) := by
  have hc : IsCompact (full P S) :=
    (isCompact_pi_infinite (s := fun _ : ℤ => S) (fun _ => hs)).of_isClosed_subset
      (isClosed_iInter (edgeClosed hs hp)) (fun _ hx k => (mem_iInter.mp hx k).1)
  exact hc.image (continuous_apply 0)

omit [MetricSpace X] in
theorem coreSub (S : Set X) : core P S ⊆ S := by
  rintro _ ⟨x,hx,rfl⟩
  exact (mem_iInter.mp hx 0).1

omit [MetricSpace X] in
theorem coreShift {S : Set X} {x : ℤ → X} (hx : x ∈ full P S) (k : ℤ) :
    x k ∈ core P S := by
  refine ⟨fun i => x (k+i), mem_iInter.mpr ?_, by simp⟩
  intro i
  have hh := mem_iInter.mp hx (k+i)
  exact ⟨hh.1, by simpa [add_assoc] using hh.2⟩

omit [MetricSpace X] in
theorem coreInvariant (P : X → X) (S : Set X) : P '' core P S = core P S := by
  ext y
  constructor
  · rintro ⟨_,⟨x,hx,rfl⟩,rfl⟩
    show P (x 0) ∈ core P S
    rw [(mem_iInter.mp hx 0).2]
    exact coreShift hx _
  · rintro ⟨x,hx,rfl⟩
    exact ⟨x (-1), coreShift hx _, by simpa using (mem_iInter.mp hx (-1)).2⟩

theorem Covers.onCore (H : Covers P D h) (w : ℤ → Bool) :
    ∃ x : ℤ → X, (∀ k, x k ∈ core P (unionBox D)) ∧
      (∀ k, P (x k) = x (k+1)) ∧ ∀ k, x k ∈ D (w k) := by
  obtain ⟨x,hx⟩ := H.biInfinite w
  have hf : x ∈ full P (unionBox D) :=
    mem_iInter.mpr fun k => ⟨boxSub _ (hx k).1, (hx k).2⟩
  exact ⟨x, coreShift hf, fun k => (hx k).2, fun k => (hx k).1⟩

theorem Covers.realize (H : Covers P D h) (w : ℤ → Bool) :
    ∃ x ∈ core P (unionBox D), ∀ n : ℕ, P^[n] x ∈ D (w n) := by
  obtain ⟨x,hx,hp,hd⟩ := H.onCore w
  have it : ∀ n : ℕ, P^[n] (x 0) = x n := by
    intro n
    induction n with
    | zero => simp
    | succ n ih => rw [iterate_succ_apply',ih,hp]; simp
  exact ⟨x 0,hx 0,fun n => (it n).symm ▸ hd n⟩

end HH

#print axioms HH.Covers.biInfinite
#print axioms HH.Covers.realize
#print axioms HH.coreInvariant
#print axioms HH.coreCompact
```

### File `formal/Entropy.lean`

```lean
import Mathlib.Dynamics.TopologicalEntropy.NetEntropy
import Mathlib.Topology.Instances.Real.Lemmas
import Mathlib.Tactic.Linarith

/-!
# Entropy from separated binary itineraries

This is a conditional topological deduction. The orbit and separation hypotheses
must be verified separately. No uniqueness of a trajectory with a given code is used.
-/

open Set Uniformity UniformSpace Dynamics ExpGrowth
open scoped ENNReal ENat

namespace BinaryItineraries

variable {X : Type*} [MetricSpace X] (P : X → X) (K : Set X) (D : Bool → Set X)

/-- Every length-n binary word gives a different center for a dynamical net.
The balls in the net use strict distance less than half the separation. -/
theorem binary_net_lower_bound
    (realize : ∀ w : ℤ → Bool, ∃ x ∈ K, ∀ k : ℕ, P^[k] x ∈ D (w k))
    {δ : ℝ} (hδ : 0 < δ)
    (sep : ∀ i j : Bool, i ≠ j → ∀ x ∈ D i, ∀ y ∈ D j, δ ≤ dist x y)
    (n : ℕ) :
    (2 : ℕ∞)^n ≤ netMaxcard P K {p : X × X | dist p.1 p.2 < δ / 2} n := by
  classical
  have finiteWords (w : Fin n → Bool) :
      ∃ x ∈ K, ∀ k : Fin n, P^[k.val] x ∈ D (w k) := by
    let v : ℤ → Bool := fun z => if h : z.toNat < n then w ⟨z.toNat, h⟩ else false
    obtain ⟨x, hx, hv⟩ := realize v
    refine ⟨x, hx, fun k => ?_⟩
    simpa [v, k.isLt] using hv k.val
  choose x hx hcode using finiteWords
  have different (a b : Fin n → Bool) (hab : a ≠ b) :
      ∃ j < n, δ ≤ dist (P^[j] (x a)) (P^[j] (x b)) := by
    obtain ⟨j, hj⟩ := Function.ne_iff.mp hab
    exact ⟨j.val, j.isLt, sep _ _ hj _ (hcode a j) _ (hcode b j)⟩
  have inj : Function.Injective x := by
    intro a b h
    by_contra hab
    obtain ⟨j, _, hj⟩ := different a b hab
    rw [h, dist_self] at hj
    exact hδ.not_ge hj
  let U := {p : X × X | dist p.1 p.2 < δ / 2}
  have net : IsDynNetIn P K U n (Finset.univ.image x) := by
    constructor
    · intro y hy
      obtain ⟨a, _, rfl⟩ := Finset.mem_image.mp hy
      exact hx a
    · intro y hy z hz hyz
      obtain ⟨a, _, rfl⟩ := Finset.mem_image.mp hy
      obtain ⟨b, _, rfl⟩ := Finset.mem_image.mp hz
      obtain ⟨j, hj, bound⟩ := different a b (fun h => hyz (congrArg x h))
      apply disjoint_left.mpr
      intro t ht₁ ht₂
      have u : dist (P^[j] (x a)) (P^[j] t) < δ / 2 :=
        mem_ball_dynEntourage.mp ht₁ j hj
      have v : dist (P^[j] (x b)) (P^[j] t) < δ / 2 :=
        mem_ball_dynEntourage.mp ht₂ j hj
      have triangle := dist_triangle_right (P^[j] (x a)) (P^[j] (x b)) (P^[j] t)
      linarith
  have card := net.card_le_netMaxcard
  rw [Finset.card_image_of_injective _ inj, Finset.card_univ, Fintype.card_fun,
    Fintype.card_bool, Fintype.card_fin, Nat.cast_pow, Nat.cast_ofNat] at card
  exact card

/-- The Bowen–Dinaburg topological entropy of P on K is at least log 2. -/
theorem log_two_le_entropy
    (realize : ∀ w : ℤ → Bool, ∃ x ∈ K, ∀ k : ℕ, P^[k] x ∈ D (w k))
    (sep : ∃ δ : ℝ, 0 < δ ∧
      ∀ i j : Bool, i ≠ j → ∀ x ∈ D i, ∀ y ∈ D j, δ ≤ dist x y) :
    (Real.log 2 : EReal) ≤ Dynamics.coverEntropy P K := by
  obtain ⟨δ, hδ, hsep⟩ := sep
  have hu : {p : X × X | dist p.1 p.2 < δ / 2} ∈ 𝓤 X :=
    Metric.dist_mem_uniformity (half_pos hδ)
  apply le_trans _ (netEntropyEntourage_le_coverEntropy P K hu)
  rw [← ENNReal.log_ofReal_of_pos (show (0 : ℝ) < 2 by linarith),
    ENNReal.ofReal_ofNat, ← expGrowthSup_pow, netEntropyEntourage]
  apply expGrowthSup_monotone
  intro n
  have h := ENat.toENNReal_mono (binary_net_lower_bound P K D realize hδ hsep n)
  simpa only [ENat.toENNReal_pow, ENat.toENNReal_ofNat] using h

/-- Disjoint compact regions automatically give uniform metric separation.
Nonemptiness follows by realizing the constant codes. -/
theorem log_two_le_entropy_of_compact
    (realize : ∀ w : ℤ → Bool, ∃ x ∈ K, ∀ k : ℕ, P^[k] x ∈ D (w k))
    (compact : ∀ i, IsCompact (D i)) (disj : Disjoint (D false) (D true)) :
    (Real.log 2 : EReal) ≤ Dynamics.coverEntropy P K := by
  have nonempty (i : Bool) : (D i).Nonempty := by
    obtain ⟨x, _, hx⟩ := realize (fun _ => i)
    exact ⟨P^[0] x, hx 0⟩
  obtain ⟨p, hp, hmin⟩ := ((compact false).prod (compact true)).exists_isMinOn
    ((nonempty false).prod (nonempty true)) continuous_dist.continuousOn
  have ne : p.1 ≠ p.2 := by
    intro e
    exact disjoint_left.mp disj hp.1 (e.symm ▸ hp.2)
  apply log_two_le_entropy P K D realize
  refine ⟨dist p.1 p.2, dist_pos.mpr ne, ?_⟩
  intro i j hij x hx y hy
  cases i <;> cases j
  · exact (hij rfl).elim
  · exact hmin (show (x, y) ∈ D false ×ˢ D true from ⟨hx, hy⟩)
  · rw [dist_comm x y]
    exact hmin (show (y, x) ∈ D false ×ˢ D true from ⟨hy, hx⟩)
  · exact (hij rfl).elim

end BinaryItineraries

#print axioms BinaryItineraries.binary_net_lower_bound
#print axioms BinaryItineraries.log_two_le_entropy
#print axioms BinaryItineraries.log_two_le_entropy_of_compact
```

### File `formal/Factor.lean`

```lean
import Mathlib.Dynamics.TopologicalEntropy.NetEntropy
import Mathlib.Topology.Instances.Real.Lemmas

/-!
# A two-sided shift factor from full orbits

The hypotheses concern a compact invariant subset of a Hausdorff space.
The return map needs to be continuous and injective only on that subset.
-/

open Set

namespace HHFactor

variable {X : Type*} [TopologicalSpace X]

/-- A bi-infinite orbit for a homeomorphism is recovered from its point at time zero. -/
theorem orbit_eq_zpow (f : X ≃ₜ X) (x : ℤ → X)
    (step : ∀ i, f (x i) = x (i + 1)) (i : ℤ) :
    (f ^ i) (x 0) = x i := by
  have iterate (j : ℤ) : (f ^ (j + 1)) (x 0) = f ((f ^ j) (x 0)) := by
    rw [add_comm j 1, zpow_add, zpow_one, Homeomorph.mul_apply]
  induction i using Int.induction_on with
  | zero => rw [zpow_zero, Homeomorph.one_apply]
  | succ n ih => rw [iterate, ih, step]
  | pred n ih =>
    apply f.injective
    rw [step, ← iterate, sub_add_cancel, ih]

/-- An orbit with any prescribed binary itinerary in two disjoint closed regions
gives surjectivity of continuous region coding onto the two-sided shift. -/
theorem two_sided_factor [T2Space X] (P : X → X) (K : Set X) (D : Bool → Set X)
    (compact : IsCompact K) (cont : ContinuousOn P K)
    (inv : P '' K = K) (inj : Set.InjOn P K)
    (cover : K ⊆ D false ∪ D true)
    (disj : Disjoint (D false) (D true)) (closed : ∀ i, IsClosed (D i))
    (realize : ∀ w : ℤ → Bool, ∃ x : ℤ → X,
      (∀ i, x i ∈ K) ∧ (∀ i, P (x i) = x (i + 1)) ∧ ∀ i, x i ∈ D (w i)) :
    ∃ c : K → ℤ → Bool, Continuous c ∧ Function.Surjective c ∧
      ∀ x : K, ∀ hx : P x.val ∈ K, ∀ i, c ⟨P x.val, hx⟩ i = c x (i + 1) := by
  let : CompactSpace K := isCompact_iff_compactSpace.mp compact
  have bij : BijOn P K K := ⟨mapsTo_iff_image_subset.mpr inv.subset, inj, inv.symm.subset⟩
  let f : K ≃ₜ K := (Equiv.ofBijective _ bij.bijective).toHomeomorphOfContinuousClosed
    (cont.mapsToRestrict bij.1) (cont.mapsToRestrict bij.1).isClosedMap
  let B : Set K := Subtype.val ⁻¹' D true
  have compl : Bᶜ = Subtype.val ⁻¹' D false := by
    ext x
    exact ⟨fun hn => (cover x.property).resolve_right hn,
      fun h => disjoint_left.mp disj h⟩
  have clopen : IsClopen B := by
    refine ⟨(closed true).preimage continuous_subtype_val, ?_⟩
    rw [← isClosed_compl_iff, compl]
    exact (closed false).preimage continuous_subtype_val
  have label : Continuous B.boolIndicator := (continuous_boolIndicator_iff_isClopen B).mpr clopen
  have readRegion (x : K) (i : Bool) (hi : x.val ∈ D i) : B.boolIndicator x = i := by
    cases i with
    | false => exact (B.notMem_iff_boolIndicator x).mp (disjoint_left.mp disj hi)
    | true => exact (B.mem_iff_boolIndicator x).mp hi
  refine ⟨fun x i => B.boolIndicator ((f ^ i) x), ?_, ?_, ?_⟩
  · exact continuous_pi fun i => label.comp (f ^ i).continuous
  · intro w
    obtain ⟨x, hx, hP, hw⟩ := realize w
    let y : ℤ → K := fun i => ⟨x i, hx i⟩
    have step (i : ℤ) : f (y i) = y (i + 1) := Subtype.ext (hP i)
    refine ⟨y 0, ?_⟩
    funext i
    change B.boolIndicator ((f ^ i) (y 0)) = w i
    rw [orbit_eq_zpow f y step i]
    exact readRegion (y i) (w i) (hw i)
  · intro x hx i
    change B.boolIndicator ((f ^ i) (f x)) = B.boolIndicator ((f ^ (i + 1)) x)
    rw [zpow_add, zpow_one, Homeomorph.mul_apply]

end HHFactor

#print axioms HHFactor.orbit_eq_zpow
#print axioms HHFactor.two_sided_factor
```

### File `formal/Marker.lean`

```lean
import Std

/-!
# The 27-edge return graph

This file concerns only symbolic dynamics. It assumes no facts about the ODE,
numerics, section map or realization of symbolic paths by actual trajectories.
Run with `lean Marker.lean` (Lean 4.33.1). All time indices are integers.

* `marker_codes` proves that observing vertex 7 gives a bijection onto
  the Boolean words whose true symbols are at least 26 steps apart.
  The inverse `decode` reads a fixed window and commutes with shifts.
* `binary` maps arbitrary Boolean words into paths, intertwining one
  shift on words with 26 shifts on paths. Its inverse on the image
  reads the single vertex at index 26k+7 for each bit k.
* `all_periods`, `mixing`, and `periodic_dense` give the period and
  finite-window conclusions directly on this graph.
-/

namespace HH

/-- The cycle 0 → 1 → … → 25 → 0 and one self-loop at 0. -/
def Edge (i j : Int) : Prop :=
  (0 ≤ i ∧ i < 25 ∧ j = i + 1) ∨ (i = 25 ∧ j = 0) ∨ (i = 0 ∧ j = 0)

def Path (p : Int → Int) : Prop := ∀ t, Edge (p t) (p (t + 1))

def markers (p : Int → Int) (t : Int) : Bool := decide (p t = 7)

def Spaced (w : Int → Bool) : Prop :=
  ∀ a b, a < b → w a = true → w b = true → a + 26 ≤ b

theorem marker_iff (p : Int → Int) (t : Int) : markers p t = true ↔ p t = 7 := by
  simp [markers]

variable {p q : Int → Int} {w : Int → Bool}

theorem Path.bounds (hp : Path p) (t : Int) : 0 ≤ p t ∧ p t ≤ 25 := by
  have h := hp t
  unfold Edge at h
  omega

/-- Starting at an arbitrary origin, positions 1 through 25 all agree
with their prescribed labels as soon as any one of them does. -/
private theorem Path.align (hp : Path p) (s : Int) (n : Nat) (hn : n < 25) :
    p (s + (n : Int) + 1) = (n : Int) + 1 ↔ p (s + 1) = 1 := by
  induction n with
  | zero => simp
  | succ n ih =>
    have h := hp (s + (n : Int) + 1)
    unfold Edge at h
    rw [← ih (by omega)]
    rw [show s + (↑(n + 1) : Int) + 1 = s + (n : Int) + 1 + 1 by omega]
    omega

/-- A nonzero label fixes the marker time, and the marker forces that label. -/
theorem Path.label_iff (hp : Path p) (t i : Int) (hi : 1 ≤ i) (hi' : i ≤ 25) :
    p t = i ↔ markers p (t + 7 - i) = true := by
  have a := hp.align (t - i) (i - 1).toNat (by omega)
  have b := hp.align (t - i) 6 (by decide)
  rw [marker_iff]
  rw [show t - i + ↑(i - 1).toNat + 1 = t by omega,
      show (↑(i - 1).toNat : Int) + 1 = i by omega] at a
  rw [show t - i + ↑(6 : Nat) + 1 = t + 7 - i by omega] at b
  exact a.trans b.symm

/-- The marker at k forces the complete excursion, including its first zero. -/
theorem Path.forced (hp : Path p) {k : Int} (hk : markers p k = true)
    (i : Int) (hi : 0 ≤ i) (hi' : i ≤ 25) : p (k + i - 7) = i := by
  have aux (j : Int) (hj : 1 ≤ j) (hj' : j ≤ 25) : p (k + j - 7) = j := by
    apply (hp.label_iff _ _ hj hj').mpr
    rwa [show k + j - 7 + 7 - j = k by omega]
  by_cases h : i = 0
  · have e := hp (k + i - 7)
    unfold Edge at e
    rw [show k + i - 7 + 1 = k + 1 - 7 by omega, aux 1 (by decide) (by decide)] at e
    omega
  · exact aux i (by omega) hi'

theorem Path.spaced (hp : Path p) : Spaced (markers p) := by
  intro a b hab ha hb
  by_cases h : a + 26 ≤ b
  · exact h
  -- If the gap were shorter than 26, the two excursions would assign
  -- different labels to time a+18, including when the gap is exactly 25.
  have x := hp.forced ha 25 (by decide) (by decide)
  have y := hp.forced hb (a + 25 - b) (by omega) (by omega)
  rw [show b + (a + 25 - b) - 7 = a + 25 - 7 by omega] at y
  omega

/-- Inspect the 25 candidate labels in descending order. Zero fills gaps. -/
private def scan (w : Int → Bool) (t : Int) : Nat → Int
  | 0 => 0
  | n + 1 => if w (t + 7 - ((n : Int) + 1)) then (n : Int) + 1 else scan w t n

def decode (w : Int → Bool) (t : Int) : Int := scan w t 25

private theorem scan_spec (w : Int → Bool) (t : Int) (n : Nat) :
    (scan w t n = 0 ∧ ∀ i : Int, 1 ≤ i → i ≤ n → w (t + 7 - i) ≠ true) ∨
    (1 ≤ scan w t n ∧ scan w t n ≤ n ∧ w (t + 7 - scan w t n) = true) := by
  induction n with
  | zero =>
    left
    exact ⟨rfl, fun i lo hi => by omega⟩
  | succ n ih =>
    rw [scan]
    split
    next h => exact .inr ⟨by omega, by omega, h⟩
    next h =>
      rcases ih with ⟨hz, hn⟩ | ⟨hl, hu, hw⟩
      · left
        refine ⟨hz, fun i lo hi => ?_⟩
        by_cases he : i = (n : Int) + 1
        · rwa [he]
        · exact hn i lo (by omega)
      · exact .inr ⟨hl, by omega, hw⟩

/-- Read the full path back from the marker word. This also handles
one-sided marker tails, finitely many markers, and the all-zero path. -/
theorem Path.recovered (hp : Path p) : decode (markers p) = p := by
  funext t
  unfold decode
  rcases scan_spec (markers p) t 25 with ⟨hz, hn⟩ | ⟨hl, hu, hw⟩
  · have h := hp.bounds t
    by_cases he : p t = 0
    · exact hz.trans he.symm
    · exact False.elim (hn (p t) (by omega) h.2 ((hp.label_iff t _ (by omega) h.2).mp rfl))
  · exact ((hp.label_iff t _ hl hu).mpr hw).symm

theorem marker_injective (hp : Path p) (hq : Path q) (h : markers p = markers q) : p = q :=
  hp.recovered.symm.trans ((congrArg decode h).trans hq.recovered)

/-- If one candidate is marked, spacing makes it the only possibility. -/
theorem Spaced.label (hw : Spaced w) {t i : Int} (hi : 1 ≤ i) (hi' : i ≤ 25)
    (hm : w (t + 7 - i) = true) : decode w t = i := by
  unfold decode
  rcases scan_spec w t 25 with ⟨_, hn⟩ | ⟨hl, hu, hs⟩
  · exact False.elim (hn i hi hi' hm)
  · by_cases h : i < scan w t 25
    · have := hw _ _ (by omega) hs hm
      omega
    · by_cases h' : scan w t 25 < i
      · have := hw _ _ (by omega) hm hs
        omega
      · omega

theorem Spaced.marked (hw : Spaced w) : markers (decode w) = w := by
  funext t
  apply Bool.eq_iff_iff.mpr
  rw [marker_iff]
  constructor
  · intro h
    unfold decode at h
    rcases scan_spec w t 25 with ⟨hz, _⟩ | ⟨_, _, hs⟩
    · omega
    · rwa [show t + 7 - scan w t 25 = t by omega] at hs
  · intro h
    apply hw.label (by decide) (by decide)
    rwa [show t + 7 - 7 = t by omega]

/-- Inside a nonzero block, each label forces its successor and, when
greater than one, its predecessor. This leaves only the legal zero edges. -/
theorem Spaced.path (hw : Spaced w) : Path (decode w) := by
  intro t
  have h (s : Int) :
      0 ≤ decode w s ∧ decode w s ≤ 25 ∧
      (1 ≤ decode w s → w (s + 7 - decode w s) = true) := by
    unfold decode
    rcases scan_spec w s 25 with ⟨hz, _⟩ | ⟨hl, hu, hs⟩
    · omega
    · exact ⟨by omega, hu, fun _ => hs⟩
  obtain ⟨lo, hi, hs⟩ := h t
  obtain ⟨lo', hi', hs'⟩ := h (t + 1)
  have f (a : 1 ≤ decode w t) (b : decode w t < 25) :
      decode w (t + 1) = decode w t + 1 := by
    apply hw.label (by omega) (by omega)
    rw [show t + 1 + 7 - (decode w t + 1) = t + 7 - decode w t by omega]
    exact hs a
  have g (a : 1 < decode w (t + 1)) : decode w t = decode w (t + 1) - 1 := by
    apply hw.label (by omega) (by omega)
    rw [show t + 7 - (decode w (t + 1) - 1) = t + 1 + 7 - decode w (t + 1) by omega]
    exact hs' (by omega)
  -- The remaining obstruction 25 → 1 would put two markers 25 steps apart.
  have gap (a : decode w t = 25) (b : decode w (t + 1) = 1) : False := by
    have := hw _ _ (by omega) (hs (by omega)) (hs' (by omega))
    omega
  unfold Edge
  by_cases h₂ : 1 < decode w (t + 1)
  · have := g h₂
    omega
  by_cases h₁ : 1 ≤ decode w t ∧ decode w t < 25
  · have := f h₁.1 h₁.2
    omega
  by_cases h₀ : decode w t = 25 ∧ decode w (t + 1) = 1
  · exact False.elim (gap h₀.1 h₀.2)
  omega

/-- Exact characterization of the image, with unique preimage. -/
theorem marker_codes (w : Int → Bool) :
    Spaced w ↔ ∃ p, Path p ∧ markers p = w ∧ ∀ q, Path q → markers q = w → q = p := by
  constructor
  · intro hw
    exact ⟨decode w, hw.path, hw.marked,
      fun _ hq he => marker_injective hq hw.path (he.trans hw.marked.symm)⟩
  · rintro ⟨p, hp, rfl, _⟩
    exact hp.spaced

/-- A coordinate of the inverse depends only on the 25 marker bits
in [t−18, t+6], giving the finite-window form of continuity. -/
theorem decode_local {v : Int → Bool} (t : Int)
    (h : ∀ s, t - 18 ≤ s → s ≤ t + 6 → w s = v s) :
    decode w t = decode v t := by
  suffices aux : ∀ n : Nat, n ≤ 25 → scan w t n = scan v t n from aux 25 (by decide)
  intro n hn
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [scan, scan, h _ (by omega) (by omega), ih (by omega)]

def shift {α : Type} (d : Int) (x : Int → α) (t : Int) : α := x (t + d)

theorem Path.shifted (hp : Path p) (d : Int) : Path (shift d p) := by
  intro t
  unfold shift
  rw [show t + 1 + d = t + d + 1 by omega]
  exact hp _

theorem markers_shift (p : Int → Int) (d : Int) :
    markers (shift d p) = shift d (markers p) := rfl

theorem Spaced.decode_shift (hw : Spaced w) (d : Int) :
    decode (shift d w) = shift d (decode w) := by
  have h := (hw.path.shifted d).recovered
  rwa [markers_shift, hw.marked] at h

/-! ## Full binary shift under the 26th iterate -/

/-- At times 26k start either a complete cycle or 26 self-loops.
Euclidean division gives the same convention at negative times. -/
def binary (w : Int → Bool) (t : Int) : Int := if w (t / 26) then t % 26 else 0

def readBinary (p : Int → Int) (k : Int) : Bool := markers p (26 * k + 7)

theorem binary_path (w : Int → Bool) : Path (binary w) := by
  intro t
  unfold Edge binary
  by_cases h : t % 26 = 25
  · split <;> split <;> omega
  · rw [show (t + 1) / 26 = t / 26 by omega]
    split <;> omega

theorem binary_shift (w : Int → Bool) :
    binary (shift 1 w) = shift 26 (binary w) := by
  funext t
  unfold shift binary
  rw [show (t + 26) / 26 = t / 26 + 1 by omega,
      show (t + 26) % 26 = t % 26 by omega]

theorem read_binary (w : Int → Bool) : readBinary (binary w) = w := by
  funext k
  apply Bool.eq_iff_iff.mpr
  unfold readBinary
  rw [marker_iff]
  unfold binary
  rw [show (26 * k + 7) / 26 = k by omega, show (26 * k + 7) % 26 = 7 by omega]
  cases w k <;> decide

theorem binary_injective {u v : Int → Bool} (h : binary u = binary v) : u = v :=
  (read_binary u).symm.trans ((congrArg readBinary h).trans (read_binary v))

/-- The image consists exactly of paths visiting zero at each multiple of 26. -/
theorem binary_image (p : Int → Int) :
    (∃ w, binary w = p) ↔ Path p ∧ ∀ k : Int, p (26 * k) = 0 := by
  constructor
  · rintro ⟨w, rfl⟩
    refine ⟨binary_path w, fun k => ?_⟩
    unfold binary
    split <;> omega
  · rintro ⟨hp, hz⟩
    refine ⟨readBinary p, ?_⟩
    funext t
    let s := 26 * (t / 26)
    have h₀ : p s = 0 := hz _
    have h₁ : p (s + 26) = 0 := by
      rw [show s + 26 = 26 * (t / 26 + 1) by unfold s; omega]
      exact hz _
    have h : s ≤ t ∧ t < s + 26 ∧ t % 26 = t - s := by unfold s; omega
    unfold binary readBinary
    change (if markers p (s + 7) then t % 26 else 0) = p t
    by_cases he : t = s
    · rw [he, h₀]
      split <;> omega
    have hm := hp.label_iff t (t - s) (by omega) (by omega)
    rw [show t + 7 - (t - s) = s + 7 by omega] at hm
    split
    next hmk => exact h.2.2.trans (hm.mpr hmk).symm
    next hmk =>
      have hb := hp.bounds t
      by_cases hv : p t = 0
      · exact hv.symm
      -- With no marker at s+7, a nonzero label would force an excursion
      -- through one of the prescribed zero endpoints, s or s+26.
      have ht := (hp.label_iff t (p t) (by omega) hb.2).mp rfl
      by_cases hl : t - s < p t
      · have hf := hp.forced ht (s - t + p t) (by omega) (by omega)
        rw [show t + 7 - p t + (s - t + p t) - 7 = s by omega] at hf
        omega
      by_cases hr : p t < t - s
      · have hf := hp.forced ht (s + 26 - t + p t) (by omega) (by omega)
        rw [show t + 7 - p t + (s + 26 - t + p t) - 7 = s + 26 by omega] at hf
        omega
      exact False.elim (hmk (hm.mp (by omega)))

/-! ## Least periods -/

/-- Every integer n ≥ 26 occurs as a least positive period. -/
theorem all_periods {n : Int} (hn : 26 ≤ n) :
    ∃ p, Path p ∧ shift n p = p ∧ ∀ d : Int, 0 < d → shift d p = p → n ≤ d := by
  let v := fun t : Int => decide (t % n = 0)
  have hv : Spaced v := by
    intro a b hab ha hb
    simp [v] at ha hb
    have h := Int.le_of_dvd (show 0 < b - a by omega)
      (Int.dvd_sub (Int.dvd_of_emod_eq_zero hb) (Int.dvd_of_emod_eq_zero ha))
    omega
  refine ⟨decode v, hv.path, ?_, ?_⟩
  · have h : shift n v = v := by
      funext t
      unfold shift v
      rw [Int.emod_eq_emod_iff_emod_sub_eq_zero.mpr (show (t + n - t) % n = 0 by
        rw [show t + n - t = n by omega, Int.emod_self])]
    rw [← hv.decode_shift, h]
  · intro d hd he
    have h := congrArg markers he
    rw [markers_shift, hv.marked] at h
    have h' := congrFun h 0
    simp [shift, v] at h'
    exact Int.le_of_dvd hd (Int.dvd_of_emod_eq_zero h')

/-! ## Mixing and density of periodic paths

These are stated on finite coordinate windows, the basic open sets for
the product topology. A gap of 50 suffices for this construction. It
allows 6 future bits, 18 past bits, and a spacing of 26 between markers.
-/

private theorem match_path (hp : Path p) {t : Int}
    (h : ∀ s, t - 18 ≤ s → s ≤ t + 6 → w s = markers p s) : decode w t = p t :=
  (decode_local t h).trans (congrFun hp.recovered t)

/-- For every sufficiently large shift n, join the whole left tail of p
through b to the whole right tail of q from c (now at c+n). -/
theorem mixing (hp : Path p) (hq : Path q) (b c n : Int) (hn : b + 50 ≤ c + n) :
    ∃ r, Path r ∧ (∀ t, t ≤ b → r t = p t) ∧ (∀ t, c ≤ t → shift n r t = q t) := by
  let v := fun t => if t ≤ b + 6 then markers p t
                    else if c + n - 18 ≤ t then markers q (t - n) else false
  have hv : Spaced v := by
    intro x y hxy hx hy
    unfold v at hx hy
    split at hx <;> split at hy
    · exact hp.spaced _ _ hxy hx hy
    · split at hy
      · omega
      · contradiction
    · omega
    · split at hx <;> split at hy
      · have := hq.spaced _ _ (by omega) hx hy
        omega
      all_goals contradiction
  refine ⟨decode v, hv.path, ?_, ?_⟩
  · intro t ht
    apply match_path hp
    intro s _ hu
    exact if_pos (by omega : s ≤ b + 6)
  · intro t ht
    change decode v (t + n) = q t
    rw [← show shift (-n) q (t + n) = q t by unfold shift; rw [show t + n + -n = t by omega]]
    apply match_path (hq.shifted (-n))
    intro s hl _
    unfold v
    rw [if_neg (show ¬s ≤ b + 6 by omega), if_pos (show c + n - 18 ≤ s by omega)]
    rfl

/-- A multiple of n of magnitude strictly less than n vanishes. -/
private theorem small_multiple {n z : Int} (hd : n ∣ z) (lo : -n < z) (hi : z < n) :
    z = 0 := by
  by_cases hp : 0 < z
  · have := Int.le_of_dvd hp hd
    omega
  by_cases hm : z < 0
  · have := Int.le_of_dvd (show 0 < -z by omega) (Int.dvd_neg.mpr hd)
    omega
  omega

/-- Repeat markers on [a,b], with b−a ≤ n−26, filling the rest with zeros. -/
private theorem repeat_window (hw : Spaced w) (a b n : Int)
    (hab : a ≤ b) (hn : b - a + 26 ≤ n) :
    ∃ v, Spaced v ∧ shift n v = v ∧ ∀ t, a ≤ t → t ≤ b → v t = w t := by
  let r := fun t : Int => (t - a) % n + a
  let v := fun t => if r t ≤ b then w (r t) else false
  have lo (t : Int) : a ≤ r t := by
    have := Int.emod_nonneg (t - a) (by omega : n ≠ 0)
    unfold r
    omega
  have dv (t : Int) : n ∣ t - r t := by
    unfold r
    rw [show t - ((t - a) % n + a) = (t - a) - (t - a) % n by omega]
    exact Int.dvd_of_emod_eq_zero (Int.emod_eq_emod_iff_emod_sub_eq_zero.mp
      (Int.emod_emod (t - a) n).symm)
  refine ⟨v, ?_, ?_, ?_⟩
  · intro x y hxy hx hy
    unfold v at hx hy
    split at hx <;> split at hy
    · have lx := lo x
      have ly := lo y
      by_cases h : x + 26 ≤ y
      · exact h
      -- A pair closer than 26 cannot straddle the padding. Their
      -- difference must equal that of their representatives under r.
      have he := small_multiple (Int.dvd_sub (dv y) (dv x)) (by omega) (by omega)
      have := hw _ _ (by omega) hx hy
      omega
    all_goals contradiction
  · funext t
    have h : r (t + n) = r t := by
      unfold r
      rw [Int.emod_eq_emod_iff_emod_sub_eq_zero.mpr (show (t + n - a - (t - a)) % n = 0 by
        rw [show t + n - a - (t - a) = n by omega, Int.emod_self])]
    unfold shift v
    rw [h]
  · intro t hl hu
    have h : r t = t := by
      unfold r
      rw [Int.emod_eq_of_lt (by omega) (by omega)]
      omega
    unfold v
    rw [h, if_pos hu]

/-- Every finite window of p is realized by a periodic path. The chosen n
is a period and may be a multiple of the path's least period. -/
theorem periodic_dense (hp : Path p) (a b n : Int) (hab : a ≤ b) (hn : b - a + 50 ≤ n) :
    ∃ q, Path q ∧ shift n q = q ∧ ∀ t, a ≤ t → t ≤ b → q t = p t := by
  obtain ⟨v, hv, hs, he⟩ :=
    repeat_window hp.spaced (a - 18) (b + 6) n (by omega) (by omega)
  refine ⟨decode v, hv.path, ?_, ?_⟩
  · rw [← hv.decode_shift, hs]
  · intro t ht hu
    exact match_path hp (fun s hl hh => he s (by omega) (by omega))

#print axioms Path.spaced
#print axioms marker_injective
#print axioms marker_codes
#print axioms decode_local
#print axioms markers_shift
#print axioms Spaced.decode_shift
#print axioms binary_path
#print axioms read_binary
#print axioms binary_shift
#print axioms binary_injective
#print axioms binary_image
#print axioms all_periods
#print axioms mixing
#print axioms periodic_dense

end HH
```

### File `formal/Returns.lean`

```lean
import Factor
import Geometry
import Cover
import Entropy

/-!
# Conditional result for the published coordinates

In the common section coordinates use (c₁, s, ζ), with
c₂ = (-20 + 28 s)/10⁴ and c₃ = ζ/10⁶. The map F sends a section point in
these coordinates to its upward return, expressed in the SAME coordinates.
Its values off the two compact regions are irrelevant. The predicate
`ReturnBounds` states the outstanding analytic interface precisely.
The conclusion is about this return map, not the time-one flow.
-/
noncomputable section
open HHGeometry Set
namespace HHSection

abbrev Y := ℝ × ℝ × ℝ

def label (i : Bool) : Label := if i then .B else .A
def Z (i : Bool) (s : ℝ) := center (label i) s
def W (i : Bool) (s : ℝ) := width (label i) s
def U : Set ℝ := Icc (-1) 1
def cube : Set Y := U ×ˢ U ×ˢ U
def strip (i : Bool) (p : Y) : Y := (Z i p.2.1 + W i p.2.1 * p.1, p.2)
def D (i : Bool) : Set Y := strip i '' cube
def ξ (i : Bool) (x : Y) : ℝ := (x.1 - Z i x.2.1) / W i x.2.1

theorem zcont (i : Bool) : Continuous (Z i) := by
  change Continuous (fun s : ℝ => Z i s)
  cases i <;> simp only [Z, label, HHGeometry.center, Bool.false_eq_true, ↓reduceIte, za, zb] <;> fun_prop

theorem wcont (i : Bool) : Continuous (W i) := by
  change Continuous (fun s : ℝ => W i s)
  cases i <;> simp only [W, label, width, Bool.false_eq_true, ↓reduceIte, wa, wb] <;> fun_prop

theorem wpos (i : Bool) {s : ℝ} (hs : s ∈ U) : 0 < W i s :=
  lt_trans (by norm_num : (0:ℝ) < 475 / 10^10) (widths (R := ℝ) (label i) (s := s) hs).1

theorem strip_cont (i : Bool) : Continuous (strip i) := by
  unfold strip
  exact (((zcont i).comp (continuous_snd.fst)).add
    (((wcont i).comp (continuous_snd.fst)).mul continuous_fst)).prodMk continuous_snd

theorem region_compact (i : Bool) : IsCompact (D i) := by
  have hu : IsCompact U := isCompact_Icc
  exact (hu.prod (hu.prod hu)).image (strip_cont i)

theorem read_strip (i : Bool) {p : Y} (hp : p ∈ cube) : ξ i (strip i p) = p.1 := by
  change (Z i p.2.1 + W i p.2.1 * p.1 - Z i p.2.1) / W i p.2.1 = p.1
  rw [add_sub_cancel_left, mul_div_cancel_left₀ _ (wpos i hp.2.1).ne']

theorem inside_edges {i : Bool} {x : Y} (hx : x ∈ D i) :
    x.2.1 ∈ U ∧ Z i x.2.1 - W i x.2.1 ≤ x.1 ∧ x.1 ≤ Z i x.2.1 + W i x.2.1 := by
  obtain ⟨p,hp,rfl⟩ := hx
  exact ⟨hp.2.1, between_edges (label i) (p := ⟨p.1,p.2.1,p.2.2⟩) hp⟩

theorem separated : Disjoint (D false) (D true) := by
  apply disjoint_left.mpr
  intro x ha hb
  have ha' := inside_edges ha
  have hb' := inside_edges hb
  have g : Z false x.2.1 + W false x.2.1 + 3/10^6 < Z true x.2.1 - W true x.2.1 :=
    horizontal_gap (s := x.2.1) ha'.1
  linarith [ha'.2.2,hb'.2.1]

theorem path (i : Bool) :
    ∃ g : ℝ → Y, ContinuousOn g (Icc 0 1) ∧ MapsTo g (Icc 0 1) (D i) ∧
      HH.Ends (ξ i (g 0)) (ξ i (g 1)) := by
  let p : ℝ → Y := fun t => (2*t-1,0,0)
  have cp : Continuous p := by unfold p; fun_prop
  have hp : MapsTo p (Icc 0 1) cube := by
    intro t ht
    have hz : (0 : ℝ) ∈ U := ⟨by norm_num, by norm_num⟩
    exact ⟨⟨by dsimp [p]; linarith [ht.1], by dsimp [p]; linarith [ht.2]⟩,hz,hz⟩
  refine ⟨strip i ∘ p, ((strip_cont i).comp cp).continuousOn,
    fun t ht => ⟨p t, hp ht, rfl⟩, Or.inl ?_⟩
  simp only [Function.comp_apply, read_strip i (hp (left_mem_Icc.mpr zero_le_one)),
    read_strip i (hp (right_mem_Icc.mpr zero_le_one))]
  norm_num [p]

theorem global_edges (j : Bool) {s : ℝ} (hs : s ∈ U) :
    -32/10^7 < Z j s - W j s ∧ Z j s + W j s < 41/10^6 := by
  have hz : (0 : ℝ) ∈ U := ⟨by norm_num, by norm_num⟩
  have l := (prism_bound (label j) (p := ⟨(-1 : ℝ),s,0⟩)
    ⟨⟨le_rfl,by norm_num⟩,hs,hz⟩).1
  have r := (prism_bound (label j) (p := ⟨(1 : ℝ),s,0⟩)
    ⟨⟨by norm_num,le_rfl⟩,hs,hz⟩).2.1
  change -32/10^7 < Z j s + W j s * (-1) at l
  change Z j s + W j s * 1 < 41/10^6 at r
  constructor <;> linarith

/-- On the two compact regions the true return must exist and be continuous,
have both stable coordinates in the unit interval, and pass two oriented
exit inequalities on each source. No global dynamics is assumed. -/
structure ReturnBounds (F : Y → Y) : Prop where
  cont : ∀ i, ContinuousOn F (D i)
  stable : ∀ i, ∀ p ∈ cube, (F (strip i p)).2.1 ∈ U ∧ (F (strip i p)).2.2 ∈ U
  low : ∀ i, ∀ p ∈ cube, p.1 = (if i then 1 else -1) →
    (F (strip i p)).1 < -32/10^7
  high : ∀ i, ∀ p ∈ cube, p.1 = (if i then -1 else 1) →
    41/10^6 < (F (strip i p)).1

variable {F : Y → Y}

theorem ReturnBounds.vertical (R : ReturnBounds F) {i : Bool} {x : Y} (hx : x ∈ D i) :
    (F x).2.1 ∈ U ∧ (F x).2.2 ∈ U := by
  obtain ⟨p,hp,rfl⟩ := hx
  exact R.stable i p hp

theorem ReturnBounds.below (R : ReturnBounds F) {i : Bool} (j : Bool) {x : Y}
    (hx : x ∈ D i) (he : ξ i x = (if i then 1 else -1)) : ξ j (F x) ≤ -1 := by
  obtain ⟨p,hp,rfl⟩ := hx
  rw [read_strip i hp] at he
  have hs := (R.stable i p hp).1
  exact (div_le_iff₀ (wpos j hs)).mpr (by linarith [(global_edges j hs).1,R.low i p hp he])

theorem ReturnBounds.above (R : ReturnBounds F) {i : Bool} (j : Bool) {x : Y}
    (hx : x ∈ D i) (he : ξ i x = (if i then -1 else 1)) : 1 ≤ ξ j (F x) := by
  obtain ⟨p,hp,rfl⟩ := hx
  rw [read_strip i hp] at he
  have hs := (R.stable i p hp).1
  exact (le_div_iff₀ (wpos j hs)).mpr (by linarith [(global_edges j hs).2,R.high i p hp he])

theorem ReturnBounds.covers (R : ReturnBounds F) : HH.Covers F D ξ where
  compact := region_compact
  continuous := R.cont
  path := path
  projected := by
    intro i j
    have cs := (R.cont i).snd.fst
    exact ((R.cont i).fst.sub ((zcont j).comp_continuousOn cs)).div
      ((wcont j).comp_continuousOn cs) (fun _ hx => (wpos j (R.vertical hx).1).ne')
  faces := by
    intro i j x hx y hy h
    cases i <;> rcases h with h|h
    · exact Or.inl ⟨R.below j hx h.1,R.above j hy h.2⟩
    · exact Or.inr ⟨R.below j hy h.2,R.above j hx h.1⟩
    · exact Or.inr ⟨R.below j hy h.2,R.above j hx h.1⟩
    · exact Or.inl ⟨R.below j hx h.1,R.above j hy h.2⟩
  entry := by
    intro i j x hx h
    have v := R.vertical hx
    refine ⟨(ξ j (F x), (F x).2), ⟨h,v⟩, Prod.ext ?_ rfl⟩
    change Z j (F x).2.1 + W j (F x).2.1 * (( (F x).1 - Z j (F x).2.1) /
      W j (F x).2.1) = (F x).1
    rw [mul_div_cancel₀ _ (wpos j v.1).ne',add_sub_cancel]

def Λ (F : Y → Y) := HH.core F (HH.unionBox D)

/-- The actual conclusion from the specified four face checks, two stable
coordinate bounds on the entire regions, and continuity. -/
theorem entropy_from_returns (R : ReturnBounds F) :
    IsCompact (Λ F) ∧ F '' Λ F = Λ F ∧
    (∀ w : ℤ → Bool, ∃ x : ℤ → Y, (∀ k, x k ∈ Λ F) ∧
      (∀ k, F (x k) = x (k+1)) ∧ ∀ k, x k ∈ D (w k)) ∧
    (Real.log 2 : EReal) ≤ Dynamics.coverEntropy F (Λ F) := by
  have H := R.covers
  exact ⟨HH.coreCompact H.compactUnion H.contUnion, HH.coreInvariant _ _, H.onCore,
    BinaryItineraries.log_two_le_entropy_of_compact F (Λ F) D H.realize region_compact separated⟩

/-- The additional assumption for coding the two-sided shift by the current
state is injectivity on the compact core. An ODE proof needs uniqueness and
the first-return property for this step. It is unnecessary for the entropy bound. -/
theorem full_factor (R : ReturnBounds F) (inj : InjOn F (Λ F)) :
    ∃ c : Λ F → ℤ → Bool, Continuous c ∧ Function.Surjective c ∧
      ∀ x : Λ F, ∀ hx : F x.val ∈ Λ F, ∀ i, c ⟨F x.val, hx⟩ i = c x (i + 1) := by
  have h := entropy_from_returns R
  have sub : Λ F ⊆ HH.unionBox D := HH.coreSub _
  exact HHFactor.two_sided_factor F (Λ F) D h.1 (R.covers.contUnion.mono sub)
    h.2.1 inj sub separated (fun i => (region_compact i).isClosed) h.2.2.1

end HHSection
#print axioms HHSection.entropy_from_returns
#print axioms HHSection.full_factor
```

### File `formal/Tiles.lean`

```lean
import Returns

/-!
# From a tree of outward bounds to the one-return criterion

The only numerical premise is that the true map and flight time are enclosed in
each individual leaf. All subdivision coverage and exit tests are checked here.
Inputs use integer units of 1/8192. Output bounds for c₁,c₂,c₃ and time in ms
use integer units of 10⁻¹². The (unsubdivided) ζ coordinate ranges over [-1,1].
-/
namespace HHTiles
open Set HHSection

structure Rect where
  xl : Int
  xh : Int
  sl : Int
  sh : Int
  deriving DecidableEq

structure Bounds where
  al : Int
  ah : Int
  bl : Int
  bh : Int
  cl : Int
  ch : Int
  tl : Int
  th : Int

inductive Part where
  | body
  | low
  | high

inductive Tree where
  | leaf (r : Rect) (e : Bounds)
  | xcut (m : Int) (a b : Tree)
  | scut (m : Int) (a b : Tree)

def root (i : Bool) : Part → Rect
  | .body => ⟨-8192, 8192, -8192, 8192⟩
  | .low => if i then ⟨8192,8192,-8192,8192⟩ else ⟨-8192,-8192,-8192,8192⟩
  | .high => if i then ⟨-8192,-8192,-8192,8192⟩ else ⟨8192,8192,-8192,8192⟩

def Rect.has (r : Rect) (p : Y) : Prop :=
  r.xl ≤ 8192 * p.1 ∧ 8192 * p.1 ≤ r.xh ∧ r.sl ≤ 8192 * p.2.1 ∧ 8192 * p.2.1 ≤ r.sh

def Bounds.contains (e : Bounds) (y : Y) (t : ℝ) : Prop :=
  e.al ≤ 1000000000000 * y.1 ∧ 1000000000000 * y.1 ≤ e.ah ∧
  e.bl ≤ (28 * y.2.1 - 20) * 100000000 ∧ (28 * y.2.1 - 20) * 100000000 ≤ e.bh ∧
  e.cl ≤ 1000000 * y.2.2 ∧ 1000000 * y.2.2 ≤ e.ch ∧
  e.tl ≤ 1000000000000 * t ∧ 1000000000000 * t ≤ e.th

def Bounds.pass (e : Bounds) (i : Bool) (k : Part) : Bool :=
  decide (e.al ≤ e.ah ∧ e.bl ≤ e.bh ∧ e.cl ≤ e.ch ∧ e.tl ≤ e.th) &&
  decide (-4800000000 < e.bl ∧ e.bh < 800000000 ∧ -1000000 < e.cl ∧ e.ch < 1000000) &&
  (if i then decide (17000000000000 < e.tl ∧ e.th < 19000000000000)
        else decide (15000000000000 < e.tl ∧ e.th < 17000000000000)) &&
  match k with
  | .body => true
  | .low => decide (e.ah < -3200000)
  | .high => decide (41000000 < e.al)

def Tree.check (i : Bool) (k : Part) (r : Rect) : Tree → Bool
  | .leaf box e => decide (box = r) && e.pass i k
  | .xcut m a b => decide (r.xl < m ∧ m < r.xh) &&
      a.check i k {r with xh := m} && b.check i k {r with xl := m}
  | .scut m a b => decide (r.sl < m ∧ m < r.sh) &&
      a.check i k {r with sh := m} && b.check i k {r with sl := m}

/-- This is the analytic assumption left to the external integrator. -/
def Tree.encloses (F : Y → Y) (T : Y → ℝ) (i : Bool) : Tree → Prop
  | .leaf r e => ∀ p ∈ cube, r.has p → e.contains (F (strip i p)) (T (strip i p))
  | .xcut _ a b => a.encloses F T i ∧ b.encloses F T i
  | .scut _ a b => a.encloses F T i ∧ b.encloses F T i

variable {F : Y → Y} {T : Y → ℝ} {i : Bool} {k : Part}
theorem Tree.extract {r : Rect} {tree : Tree}
    (ok : tree.check i k r = true) (enc : tree.encloses F T i)
    {p : Y} (hp : p ∈ cube) (h : r.has p) :
    ∃ e : Bounds, e.pass i k = true ∧ e.contains (F (strip i p)) (T (strip i p)) := by
  induction tree generalizing r with
  | leaf box e =>
    simp only [Tree.check,Bool.and_eq_true,decide_eq_true_eq] at ok
    obtain ⟨rfl,pass⟩ := ok
    exact ⟨e,pass,enc p hp h⟩
  | xcut m a b aih bih =>
    simp only [Tree.check,Bool.and_eq_true] at ok
    rcases le_total (8192 * p.1) (m : ℝ) with hl | hr
    · exact aih ok.1.2 enc.1 ⟨h.1,hl,h.2.2⟩
    · exact bih ok.2 enc.2 ⟨hr,h.2⟩
  | scut m a b aih bih =>
    simp only [Tree.check,Bool.and_eq_true] at ok
    rcases le_total (8192 * p.2.1) (m : ℝ) with hl | hr
    · exact aih ok.1.2 enc.1 ⟨h.1,h.2.1,h.2.2.1,hl⟩
    · exact bih ok.2 enc.2 ⟨h.1,h.2.1,hr,h.2.2.2⟩

def timing (i : Bool) (t : ℝ) : Prop := if i then 17 < t ∧ t < 19 else 15 < t ∧ t < 17

def exitTest (k : Part) (x : ℝ) : Prop :=
  match k with
  | .body => True
  | .low => x < -32/10^7
  | .high => 41/10^6 < x

theorem Bounds.interpret {e : Bounds} {y : Y} {t : ℝ} (ok : e.pass i k = true)
    (incl : e.contains y t) : (y.2.1 ∈ U ∧ y.2.2 ∈ U) ∧ timing i t ∧ exitTest k y.1 := by
  simp only [pass,Bool.and_eq_true,decide_eq_true_eq] at ok
  obtain ⟨⟨⟨_,b₁,b₂,c₁,c₂⟩,time⟩,exit⟩ := ok
  obtain ⟨ha,hA,hb,hB,hc,hC,ht,hT⟩ := incl
  have bL : (-4800000000:ℝ) < e.bl := by exact_mod_cast b₁
  have bH : (e.bh : ℝ) < 800000000 := by exact_mod_cast b₂
  have cL : (-1000000:ℝ) < e.cl := by exact_mod_cast c₁
  have cH : (e.ch : ℝ) < 1000000 := by exact_mod_cast c₂
  refine ⟨⟨⟨by linarith, by linarith⟩, ⟨by linarith,by linarith⟩⟩,?_,?_⟩
  · cases i <;> simp [timing] at time ⊢
    · have l : (15000000000000:ℝ) < e.tl := by exact_mod_cast time.1
      have u : (e.th:ℝ) < 17000000000000 := by exact_mod_cast time.2
      constructor <;> linarith
    · have l : (17000000000000:ℝ) < e.tl := by exact_mod_cast time.1
      have u : (e.th:ℝ) < 19000000000000 := by exact_mod_cast time.2
      constructor <;> linarith
  · cases k <;> simp [exitTest] at exit ⊢
    · have u : (e.ah:ℝ) < -3200000 := by exact_mod_cast exit
      linarith
    · have l : (41000000:ℝ) < e.al := by exact_mod_cast exit
      linarith

def Checked (d : Bool → Part → Tree) := ∀ i k, (d i k).check i k (root i k) = true

def Enclosed (d : Bool → Part → Tree) (F : Y → Y) (T : Y → ℝ) :=
  ∀ i k, (d i k).encloses F T i

theorem criteria {d : Bool → Part → Tree} (ok : Checked d) (enc : Enclosed d F T)
    (cont : ∀ j, ContinuousOn F (D j)) :
    ReturnBounds F ∧ ∀ j, ∀ x ∈ D j, timing j (T x) := by
  have body (j : Bool) (p : Y) (hp : p ∈ cube) :
      ((F (strip j p)).2.1 ∈ U ∧ (F (strip j p)).2.2 ∈ U) ∧ timing j (T (strip j p)) := by
    have h : (root j .body).has p := by
      have h1 := hp.1
      have h2 := hp.2.1
      norm_num [Rect.has,root] 
      exact ⟨by linarith [h1.1], by linarith [h1.2], by linarith [h2.1], by linarith [h2.2]⟩
    obtain ⟨e,he,hy⟩ := Tree.extract (ok j .body) (enc j .body) hp h
    exact ⟨(Bounds.interpret he hy).1,(Bounds.interpret he hy).2.1⟩
  refine ⟨⟨cont,fun j p hp => (body j p hp).1,?_,?_⟩,?_⟩
  · intro j p hp hj
    have h : (root j .low).has p := by
      have h2 := hp.2.1
      cases j <;> norm_num [root,Rect.has,hj] <;> constructor <;> linarith [h2.1,h2.2]
    obtain ⟨_,he,hy⟩ := Tree.extract (ok j .low) (enc j .low) hp h
    exact (Bounds.interpret he hy).2.2
  · intro j p hp hj
    have h : (root j .high).has p := by
      have h2 := hp.2.1
      cases j <;> norm_num [root,Rect.has,hj] <;> constructor <;> linarith [h2.1,h2.2]
    obtain ⟨_,he,hy⟩ := Tree.extract (ok j .high) (enc j .high) hp h
    exact (Bounds.interpret he hy).2.2
  · rintro j _ ⟨p,hp,rfl⟩
    exact (body j p hp).2

end HHTiles
#print axioms HHTiles.criteria
```

### File `formal/Trace.lean`

```lean
import Tiles
/-!
Outward bounds from the traced quartic verifier, formatted by emit.py.
Trace SHA-256: c6e692229d473a61fd0809d6c645a05c6806380a8fe6b9514796423ad3573cf1
Each record contains four exact domain endpoints (ξ then s), followed
by eight outward-rounded return endpoints (c₁, c₂, c₃, milliseconds).
-/
namespace HHTiles
noncomputable section
set_option maxHeartbeats 6000000
set_option maxRecDepth 12000

-- 159 terminal boxes
def Abody : Tree :=
  (.scut (-2048)
    (.scut (-6144)
      (.xcut (2048)
        (.xcut (-2048)
          (.scut (-7168)
            (.scut (-7680)
              (.xcut (-6144)
                (.leaf ⟨-8192,-6144,-8192,-7680⟩ ⟨-110101143,-66465822,-1603744961,-1475344186,-105470,113623,16364162216192,16439971298097⟩)
                (.xcut (-4096)
                  (.leaf ⟨-6144,-4096,-8192,-7680⟩ ⟨-89428275,-35892856,-1643608703,-1494722453,-186106,195267,16397049892595,16478422077043⟩)
                  (.leaf ⟨-4096,-2048,-8192,-7680⟩ ⟨-71671567,-2888889,-1691552496,-1514225992,-354929,365218,16432025631360,16519879874060⟩)))
              (.xcut (-6144)
                (.leaf ⟨-8192,-6144,-7680,-7168⟩ ⟨-106274414,-71641746,-1520045157,-1409457630,-48202,55467,16331443411215,16401497339341⟩)
                (.xcut (-4096)
                  (.leaf ⟨-6144,-4096,-7680,-7168⟩ ⟨-83358252,-43238617,-1553039077,-1428658629,-84918,93093,16362379854949,16437160370588⟩)
                  (.leaf ⟨-4096,-2048,-7680,-7168⟩ ⟨-61970026,-13583689,-1591843298,-1449042570,-151088,160280,16395164731525,16475384784382⟩))))
            (.xcut (-4096)
              (.xcut (-6144)
                (.leaf ⟨-8192,-6144,-7168,-6144⟩ ⟨-165369702,-13123259,-1517880346,-1199056757,-896788,902896,16268558045435,16366801985950⟩)
                (.scut (-6656)
                  (.leaf ⟨-6144,-4096,-7168,-6656⟩ ⟨-82182024,-45033635,-1473603822,-1359048765,-53934,61231,16329925888854,16399399510493⟩)
                  (.leaf ⟨-6144,-4096,-6656,-6144⟩ ⟨-80137667,-47208079,-1396589779,-1293123134,-35857,42363,16299333154113,16364373878342⟩)))
              (.scut (-6656)
                (.leaf ⟨-4096,-2048,-7168,-6656⟩ ⟨-58897806,-17199131,-1506133579,-1378770562,-80052,88269,16360782159574,16434899195356⟩)
                (.leaf ⟨-4096,-2048,-6656,-6144⟩ ⟨-55915548,-20382872,-1424438766,-1311599725,-47625,54966,16328461835713,16397543621132⟩))))
          (.xcut (0)
            (.scut (-7168)
              (.scut (-7680)
                (.leaf ⟨-2048,0,-8192,-7680⟩ ⟨-55183553,30614963,-1746468257,-1536424849,-498760,510311,16469393994496,16564836805065⟩)
                (.leaf ⟨-2048,0,-7680,-7168⟩ ⟨-43071733,18075273,-1638191852,-1470031238,-294084,304412,16430028410258,16516575843375⟩))
              (.scut (-6656)
                (.leaf ⟨-2048,0,-7168,-6656⟩ ⟨-34451110,9192253,-1540734951,-1403382130,-120736,129980,16393487640221,16472925449492⟩)
                (.leaf ⟨-2048,0,-6656,-6144⟩ ⟨-32584620,7204821,-1456827852,-1331546589,-70804,79075,16359230493435,16432907022754⟩)))
            (.scut (-7680)
              (.xcut (1024)
                (.leaf ⟨0,1024,-8192,-7680⟩ ⟨-13406722,25600773,-1752130018,-1596042428,-142581,155176,16511955978429,16588477506260⟩)
                (.leaf ⟨1024,2048,-8192,-7680⟩ ⟨-4968038,41208316,-1783087361,-1612674567,-239142,252485,16533412875564,16613559276221⟩))
              (.scut (-7168)
                (.leaf ⟨0,2048,-7680,-7168⟩ ⟨-25353627,50147932,-1691096707,-1494056469,-407870,419467,16467272439342,16561216541725⟩)
                (.scut (-6656)
                  (.leaf ⟨0,2048,-7168,-6656⟩ ⟨-13730931,38821046,-1584599802,-1426836948,-225689,236077,16428262595839,16513885982531⟩)
                  (.leaf ⟨0,2048,-6656,-6144⟩ ⟨-8160433,33413395,-1491302323,-1356342323,-106323,115630,16391838646669,16470775519079⟩))))))
        (.xcut (6144)
          (.xcut (4096)
            (.scut (-7680)
              (.xcut (3072)
                (.leaf ⟨2048,3072,-8192,-7680⟩ ⟨1955864,57872072,-1817763467,-1629236678,-294301,308437,16555739732700,16639901740885⟩)
                (.leaf ⟨3072,4096,-8192,-7680⟩ ⟨3967527,78897152,-1860473473,-1641808551,-404986,419962,16578974907824,16667674032630⟩))
              (.scut (-7168)
                (.leaf ⟨2048,4096,-7680,-7168⟩ ⟨-38646087,112084363,-1789268859,-1484240421,-955840,968854,16506981220852,16610206537188⟩)
                (.scut (-6656)
                  (.leaf ⟨2048,4096,-7168,-6656⟩ ⟨-7305442,81976995,-1652129492,-1436163027,-426604,438268,16465300147011,16558362071119⟩)
                  (.leaf ⟨2048,4096,-6656,-6144⟩ ⟨12798636,62593799,-1534609280,-1380375902,-201764,212225,16426504742643,16511551649792⟩))))
            (.scut (-7680)
              (.xcut (5120)
                (.leaf ⟨4096,5120,-8192,-7680⟩ ⟨6363096,98876907,-1904850535,-1657215769,-543813,559682,16603273275935,16696960773340⟩)
                (.leaf ⟨5120,6144,-8192,-7680⟩ ⟨2493405,124327345,-1957447034,-1669442730,-923984,940800,16628544476248,16728130783384⟩))
              (.scut (-7168)
                (.xcut (5120)
                  (.leaf ⟨4096,5120,-7680,-7168⟩ ⟨34219578,74641024,-1757562355,-1591113225,-218443,232632,16553189816047,16635737203106⟩)
                  (.leaf ⟨5120,6144,-7680,-7168⟩ ⟨41849650,89963752,-1793014499,-1610690079,-264439,279470,16576373251460,16663220896301⟩))
                (.scut (-6656)
                  (.leaf ⟨4096,6144,-7168,-6656⟩ ⟨-5726520,128835204,-1730685153,-1445812081,-816096,829186,16504971221767,16606953118413⟩)
                  (.leaf ⟨4096,6144,-6656,-6144⟩ ⟨21033651,103728325,-1599648873,-1392163729,-378758,390504,16463429853635,16555799493472⟩)))))
          (.scut (-7680)
            (.xcut (7168)
              (.scut (-7936)
                (.leaf ⟨6144,7168,-8192,-7936⟩ ⟨58829436,86424453,-1943901444,-1816470839,-75921,94268,16689638563987,16760255841776⟩)
                (.leaf ⟨6144,7168,-7936,-7680⟩ ⟨63530185,85871063,-1874519552,-1761802541,-36639,53962,16659042355771,16724835795329⟩))
              (.scut (-7936)
                (.leaf ⟨7168,8192,-8192,-7936⟩ ⟨64964039,99092983,-1992491980,-1848528438,-108431,127889,16719914543262,16795285257728⟩)
                (.leaf ⟨7168,8192,-7936,-7680⟩ ⟨71483246,97984858,-1917453366,-1792335538,-69034,87398,16687599419639,16757499903829⟩)))
            (.scut (-7168)
              (.xcut (7168)
                (.leaf ⟨6144,7168,-7680,-7168⟩ ⟨46445578,107666941,-1834279298,-1628905224,-373046,388970,16600560643621,16692242492965⟩)
                (.leaf ⟨7168,8192,-7680,-7168⟩ ⟨32160535,143466776,-1902580842,-1625061239,-685315,702187,16625743392965,16723083090805⟩))
              (.scut (-6656)
                (.xcut (7168)
                  (.leaf ⟨6144,7168,-7168,-6656⟩ ⟨61080207,97300652,-1705904553,-1545577731,-180618,194886,16550896783053,16632385107542⟩)
                  (.leaf ⟨7168,8192,-7168,-6656⟩ ⟨68561463,112676401,-1741354751,-1564994367,-230355,245467,16573973536080,16659689422915⟩))
                (.leaf ⟨6144,8192,-6656,-6144⟩ ⟨24865901,148121887,-1675239473,-1404682227,-722962,736141,16502978358941,16604112503694⟩))))))
      (.xcut (0)
        (.xcut (-4096)
          (.xcut (-6144)
            (.scut (-4096)
              (.scut (-5120)
                (.leaf ⟨-8192,-6144,-6144,-5120⟩ ⟨-121557235,-55982579,-1322891960,-1127063463,-294569,299382,16215570075700,16302408976246⟩)
                (.leaf ⟨-8192,-6144,-5120,-4096⟩ ⟨-111024221,-64449196,-1180746310,-1016200733,-133092,136830,16166350081576,16244944302724⟩))
              (.scut (-3072)
                (.leaf ⟨-8192,-6144,-4096,-3072⟩ ⟨-104468069,-68329759,-1049237011,-905457774,-47916,50758,16120281643942,16192483486798⟩)
                (.leaf ⟨-8192,-6144,-3072,-2048⟩ ⟨-100635060,-69135127,-926451332,-794664286,-26417,28516,16076897993784,16143883168342⟩)))
            (.scut (-4096)
              (.scut (-5120)
                (.leaf ⟨-6144,-4096,-6144,-5120⟩ ⟨-102632642,-24271245,-1351128570,-1133378670,-413419,418877,16240256581624,16331927598196⟩)
                (.leaf ⟨-6144,-4096,-5120,-4096⟩ ⟨-88852950,-36717143,-1200729093,-1023731698,-164983,169252,16188916756212,16271358432375⟩))
              (.scut (-3072)
                (.leaf ⟨-6144,-4096,-4096,-3072⟩ ⟨-81057607,-42687355,-1063841295,-912713790,-64316,67592,16141009055293,16216381253009⟩)
                (.leaf ⟨-6144,-4096,-3072,-2048⟩ ⟨-77044531,-44588521,-937573953,-800772238,-32289,34738,16096025926485,16165680375905⟩))))
          (.xcut (-2048)
            (.scut (-4096)
              (.scut (-5120)
                (.leaf ⟨-4096,-2048,-6144,-5120⟩ ⟨-85047556,8892062,-1383579695,-1139803865,-577803,583983,16266091298350,16363164418669⟩)
                (.leaf ⟨-4096,-2048,-5120,-4096⟩ ⟨-67819932,-7633746,-1224258626,-1031124590,-213159,218024,16212434943044,16299141960440⟩))
              (.scut (-3072)
                (.leaf ⟨-4096,-2048,-4096,-3072⟩ ⟨-58316469,-16104729,-1081030271,-920121278,-111480,115246,16162540043866,16241387961270⟩)
                (.leaf ⟨-4096,-2048,-3072,-2048⟩ ⟨-53387318,-19806042,-950093008,-807711991,-41060,43908,16115840873854,16188388790221⟩)))
            (.scut (-5120)
              (.scut (-5632)
                (.leaf ⟨-2048,0,-6144,-5632⟩ ⟨-29985939,4589875,-1375685609,-1263754073,-43430,50824,16326925829164,16395764150141⟩)
                (.leaf ⟨-2048,0,-5632,-5120⟩ ⟨-27817233,2476729,-1298370174,-1197808944,-27596,34193,16296287801929,16360985226879⟩))
              (.scut (-4096)
                (.leaf ⟨-2048,0,-5120,-4096⟩ ⟨-49625245,24452558,-1253632359,-1036489763,-318749,324280,16236970617344,16328463539693⟩)
                (.scut (-3072)
                  (.leaf ⟨-2048,0,-4096,-3072⟩ ⟨-36833638,11978029,-1101727094,-927055013,-151656,155973,16184929693572,16267622572432⟩)
                  (.leaf ⟨-2048,0,-3072,-2048⟩ ⟨-30540215,6072071,-965224513,-814490159,-61341,64640,16136383278345,16212099975772⟩))))))
        (.xcut (4096)
          (.xcut (2048)
            (.scut (-5120)
              (.scut (-5632)
                (.leaf ⟨0,2048,-6144,-5632⟩ ⟨-5652274,30976038,-1406447082,-1285411471,-65911,74245,16357597815724,16431001329704⟩)
                (.leaf ⟨0,2048,-5632,-5120⟩ ⟨-3462198,28784238,-1325858701,-1216832303,-38457,45909,16325239547395,16393926227725⟩))
              (.scut (-4096)
                (.leaf ⟨0,2048,-5120,-4096⟩ ⟨-35947995,61158413,-1290972744,-1038183216,-506347,512621,16262603705205,16359515535486⟩)
                (.scut (-3072)
                  (.leaf ⟨0,2048,-4096,-3072⟩ ⟨-16209140,41123463,-1125360800,-934430327,-198734,203665,16208261327689,16295200824515⟩)
                  (.leaf ⟨0,2048,-3072,-2048⟩ ⟨-8261237,32781595,-982545958,-821783385,-109721,113527,16157720258720,16236895966150⟩))))
            (.scut (-5120)
              (.scut (-5632)
                (.leaf ⟨2048,4096,-6144,-5632⟩ ⟨17776257,57976367,-1442293359,-1308891255,-96395,105775,16390105487157,16468716485921⟩)
                (.leaf ⟨2048,4096,-5632,-5120⟩ ⟨20218239,55626842,-1357518065,-1237651878,-58554,66957,16355810647814,16429028959613⟩))
              (.scut (-4096)
                (.leaf ⟨2048,4096,-5120,-4096⟩ ⟨-28653273,104268428,-1338825384,-1034225187,-920133,927232,16289437357857,16392513294767⟩)
                (.scut (-3072)
                  (.leaf ⟨2048,4096,-4096,-3072⟩ ⟨2552964,72287481,-1153432428,-941146813,-288756,294371,16232606626059,16324280164969⟩)
                  (.leaf ⟨2048,4096,-3072,-2048⟩ ⟨16194285,57549113,-998375240,-833565424,-125327,129700,16179919640173,16262878345904⟩)))))
          (.xcut (6144)
            (.scut (-4608)
              (.scut (-5632)
                (.leaf ⟨4096,6144,-6144,-5632⟩ ⟨38946835,86737290,-1485214689,-1333330051,-185546,196089,16424654814791,16509317732832⟩)
                (.scut (-5120)
                  (.leaf ⟨4096,6144,-5632,-5120⟩ ⟨42684842,83387904,-1394433471,-1260092236,-99198,108655,16388188832077,16466605760554⟩)
                  (.leaf ⟨4096,6144,-5120,-4608⟩ ⟨45593462,80468272,-1308790977,-1189379082,-55167,63640,16353798013697,16426896276599⟩)))
              (.scut (-4096)
                (.leaf ⟨4096,6144,-4608,-4096⟩ ⟨46016640,79730801,-1229948573,-1118334812,-39361,46938,16321188530988,16389725488603⟩)
                (.scut (-3072)
                  (.leaf ⟨4096,6144,-4096,-3072⟩ ⟨24260304,100600665,-1179229982,-954385881,-417243,423618,16258058281219,16355033486428⟩)
                  (.leaf ⟨4096,6144,-3072,-2048⟩ ⟨37471151,85692895,-1020578542,-842306748,-167582,172585,16203026358887,16290195697495⟩))))
            (.scut (-4608)
              (.scut (-5632)
                (.leaf ⟨6144,8192,-6144,-5632⟩ ⟨48407442,126435957,-1548515625,-1346827174,-345934,357771,16461454807698,16553352091273⟩)
                (.scut (-5120)
                  (.leaf ⟨6144,8192,-5632,-5120⟩ ⟨63192567,112607309,-1438017751,-1283857508,-199448,210077,16422597749156,16507039844932⟩)
                  (.leaf ⟨6144,8192,-5120,-4608⟩ ⟨68168435,107923471,-1345532493,-1211979022,-93567,103104,16386047384812,16464309162985⟩)))
              (.scut (-4096)
                (.leaf ⟨6144,8192,-4608,-4096⟩ ⟨69450273,106434809,-1261737059,-1139019330,-56181,64726,16351516292005,16424528109664⟩)
                (.scut (-3072)
                  (.leaf ⟨6144,8192,-4096,-3072⟩ ⟨35677230,139219292,-1221139060,-956316279,-795901,803117,16284664279738,16387723034582⟩)
                  (.leaf ⟨6144,8192,-3072,-2048⟩ ⟨57223900,115511115,-1046936014,-850618286,-248497,254198,16227124350703,16318986528167⟩))))))))
    (.xcut (0)
      (.xcut (-4096)
        (.xcut (-6144)
          (.scut (3072)
            (.scut (0)
              (.scut (-1024)
                (.leaf ⟨-8192,-6144,-2048,-1024⟩ ⟨-97780882,-68756262,-809222171,-685526514,-14015,15504,16035814781009,16098414420332⟩)
                (.leaf ⟨-8192,-6144,-1024,0⟩ ⟨-94878677,-68320461,-695529301,-578982789,-7092,8091,15996723534536,16055563071169⟩))
              (.scut (1024)
                (.leaf ⟨-8192,-6144,0,1024⟩ ⟨-92965102,-66866023,-586047568,-473528756,-6450,7068,15959373276953,16014948245969⟩)
                (.scut (2048)
                  (.leaf ⟨-8192,-6144,1024,2048⟩ ⟨-90727493,-65757098,-478807552,-370481918,-3996,4334,15923573160319,15976266840290⟩)
                  (.leaf ⟨-8192,-6144,2048,3072⟩ ⟨-88737894,-64449578,-374108478,-269019076,-2401,2553,15889159293566,15939292399731⟩))))
            (.scut (5120)
              (.scut (4096)
                (.leaf ⟨-8192,-6144,3072,4096⟩ ⟨-86758330,-63191735,-271402011,-169257897,-1539,1593,15856005808044,15903836481860⟩)
                (.leaf ⟨-8192,-6144,4096,5120⟩ ⟨-84872794,-61904474,-170854780,-70670903,-1331,1372,15823999972219,15869749808990⟩))
              (.scut (6144)
                (.leaf ⟨-8192,-6144,5120,6144⟩ ⟨-83045344,-60635597,-72335035,26916015,-966,1073,15793042875557,15836903739539⟩)
                (.scut (7168)
                  (.leaf ⟨-8192,-6144,6144,7168⟩ ⟨-81331843,-59348926,24735143,123185450,-1015,1265,15763046023199,15805186396419⟩)
                  (.leaf ⟨-8192,-6144,7168,8192⟩ ⟨-79705941,-58071651,120483673,218234620,-1228,1695,15733942555619,15774500714985⟩)))))
          (.scut (3072)
            (.scut (0)
              (.scut (-1024)
                (.leaf ⟨-6144,-4096,-2048,-1024⟩ ⟨-74438481,-44910109,-817840172,-690292131,-21777,23543,16053542023360,16118423898855⟩)
                (.leaf ⟨-6144,-4096,-1024,0⟩ ⟨-71693825,-45277534,-701899832,-582762244,-8548,9760,16013216098902,16074027870179⟩))
              (.scut (1024)
                (.leaf ⟨-6144,-4096,0,1024⟩ ⟨-70274512,-44288388,-590875951,-476106602,-7289,8063,15974767334131,16032065559222⟩)
                (.scut (2048)
                  (.leaf ⟨-6144,-4096,1024,2048⟩ ⟨-68522866,-43642982,-482326266,-372023318,-5095,5537,15937984475981,15992196992032⟩)
                  (.leaf ⟨-6144,-4096,2048,3072⟩ ⟨-66923169,-42879064,-376401364,-269767458,-2785,2995,15902688619006,15954166503528⟩))))
            (.scut (5120)
              (.scut (4096)
                (.leaf ⟨-6144,-4096,3072,4096⟩ ⟨-65395725,-42082703,-272711776,-169243043,-1805,1876,15868737300130,15917767404916⟩)
                (.leaf ⟨-6144,-4096,4096,5120⟩ ⟨-63951296,-41245519,-171037044,-70266180,-1466,1484,15836007458248,15882832718758⟩))
              (.scut (6144)
                (.leaf ⟨-6144,-4096,5120,6144⟩ ⟨-62558874,-40408928,-71770161,27897139,-1425,1475,15804390586039,15849220413013⟩)
                (.scut (7168)
                  (.leaf ⟨-6144,-4096,6144,7168⟩ ⟨-61266384,-39543994,25905998,124719011,-1172,1334,15773790239486,15816807504119⟩)
                  (.leaf ⟨-6144,-4096,7168,8192⟩ ⟨-60053347,-38671709,122182438,220256924,-1395,1745,15744132998551,15785487824459⟩))))))
        (.xcut (-2048)
          (.scut (3072)
            (.scut (0)
              (.scut (-1024)
                (.leaf ⟨-4096,-2048,-2048,-1024⟩ ⟨-50863372,-20978885,-827426668,-695925409,-24503,26590,16071858397314,16139195344961⟩)
                (.leaf ⟨-4096,-2048,-1024,0⟩ ⟨-48411071,-22010018,-709225698,-587114470,-10857,12319,16030215238548,16093139476269⟩))
              (.scut (1024)
                (.leaf ⟨-4096,-2048,0,1024⟩ ⟨-47465079,-21509150,-596482260,-479189011,-8917,9880,15990601398378,16049735745008⟩)
                (.scut (2048)
                  (.leaf ⟨-4096,-2048,1024,2048⟩ ⟨-46392253,-21140779,-486790436,-373703460,-6813,7389,15952780073991,16008603836243⟩)
                  (.leaf ⟨-4096,-2048,2048,3072⟩ ⟨-45146130,-20965887,-379482329,-270650173,-3933,4228,15916555089428,15969454889546⟩))))
            (.scut (5120)
              (.scut (4096)
                (.leaf ⟨-4096,-2048,3072,4096⟩ ⟨-43923926,-20788626,-274510926,-169528001,-2412,2523,15881766704273,15932060030352⟩)
                (.leaf ⟨-4096,-2048,4096,5120⟩ ⟨-42889448,-20444329,-171874684,-69884699,-1628,1648,15848279674662,15896232939653⟩))
              (.scut (6144)
                (.leaf ⟨-4096,-2048,5120,6144⟩ ⟨-41934886,-20049263,-71513393,28600213,-1556,1571,15815974098434,15861817304642⟩)
                (.scut (7168)
                  (.leaf ⟨-4096,-2048,6144,7168⟩ ⟨-41071463,-19610161,26808023,126013074,-1344,1437,15784745260381,15828677262011⟩)
                  (.leaf ⟨-4096,-2048,7168,8192⟩ ⟨-40280057,-19146114,123647510,222070486,-1573,1823,15754512588822,15796696491428⟩)))))
          (.scut (3072)
            (.scut (0)
              (.scut (-1024)
                (.leaf ⟨-2048,0,-2048,-1024⟩ ⟨-27381363,3353791,-838480090,-702097391,-29563,32015,16090800806555,16160793823989⟩)
                (.leaf ⟨-2048,0,-1024,0⟩ ⟨-25470063,1917175,-718266006,-591411394,-17007,18761,16047755746260,16112943083232⟩))
              (.scut (1024)
                (.leaf ⟨-2048,0,0,1024⟩ ⟨-24530532,1463982,-602918846,-482826297,-11063,12251,16006901751956,16067996095454⟩)
                (.scut (2048)
                  (.leaf ⟨-2048,0,1024,2048⟩ ⟨-23577598,992013,-491175606,-376628178,-6400,7143,15967984352247,16025514086390⟩)
                  (.leaf ⟨-2048,0,2048,3072⟩ ⟨-23096476,981466,-382944622,-272139137,-5842,6251,15930777575755,15985180195391⟩))))
            (.scut (5120)
              (.scut (4096)
                (.leaf ⟨-2048,0,3072,4096⟩ ⟨-22433145,783285,-276975097,-169989792,-3371,3549,15895108801215,15946733591978⟩)
                (.leaf ⟨-2048,0,4096,5120⟩ ⟨-21686685,501546,-173120141,-69816915,-1875,1919,15860828681516,15909966512774⟩))
              (.scut (6144)
                (.leaf ⟨-2048,0,5120,6144⟩ ⟨-21170972,444225,-71583528,29008832,-1660,1660,15827803579882,15874707633767⟩)
                (.scut (7168)
                  (.leaf ⟨-2048,0,6144,7168⟩ ⟨-20746975,455769,27423792,127055984,-1545,1589,15795919604566,15840806743734⟩)
                  (.leaf ⟨-2048,0,7168,8192⟩ ⟨-20381688,504032,124865679,223664342,-1765,1934,15765088568663,15808135988567⟩)))))))
      (.xcut (4096)
        (.xcut (2048)
          (.scut (3072)
            (.scut (0)
              (.scut (-1024)
                (.leaf ⟨0,2048,-2048,-1024⟩ ⟨-4184404,28267161,-851062108,-708937814,-38967,41833,16110414728688,16183287883946⟩)
                (.leaf ⟨0,2048,-1024,0⟩ ⟨-1800211,25426797,-727060449,-597759959,-21122,23209,16065865503438,16133499458951⟩))
              (.scut (1024)
                (.leaf ⟨0,2048,0,1024⟩ ⟨-1721676,24879030,-610266655,-487051495,-13943,15393,16023696780283,16086888138890⟩)
                (.scut (2048)
                  (.leaf ⟨0,2048,1024,2048⟩ ⟨-1176573,23852758,-496722587,-379646371,-7926,8869,15983615876084,16042965002826⟩)
                  (.leaf ⟨0,2048,2048,3072⟩ ⟨-1138717,23328765,-387010814,-274083164,-6631,7185,15945374423477,16001369139018⟩))))
            (.scut (5120)
              (.scut (4096)
                (.leaf ⟨0,2048,3072,4096⟩ ⟨-907512,22619390,-279768074,-171021989,-4042,4315,15908779908057,15961808502360⟩)
                (.leaf ⟨0,2048,4096,5120⟩ ⟨-569807,21821709,-174800666,-70082070,-2186,2280,15873667379554,15924050734376⟩))
              (.scut (6144)
                (.leaf ⟨0,2048,5120,6144⟩ ⟨-515869,21323377,-72367501,29471949,-2029,2038,15839889308493,15887906143168⟩)
                (.scut (7168)
                  (.leaf ⟨0,2048,6144,7168⟩ ⟨-515825,20879940,27735727,127834067,-2186,2201,15807322355778,15853207745311⟩)
                  (.leaf ⟨0,2048,7168,8192⟩ ⟨-567341,20491082,125822744,225026815,-1977,2083,15775868603987,15819816186333⟩)))))
          (.scut (3072)
            (.scut (0)
              (.scut (-1024)
                (.leaf ⟨2048,4096,-2048,-1024⟩ ⟨19791953,52680012,-863783794,-718052749,-48158,51490,16130752944397,16206752810590⟩)
                (.leaf ⟨2048,4096,-1024,0⟩ ⟨21286893,49821216,-737757446,-604176466,-25076,27541,16084591293602,16154860433216⟩))
              (.scut (1024)
                (.leaf ⟨2048,4096,0,1024⟩ ⟨20902662,48790394,-618659326,-491857906,-22855,24608,16041017202798,16106458284134⟩)
                (.scut (2048)
                  (.leaf ⟨2048,4096,1024,2048⟩ ⟨21138307,47112610,-503046070,-383242509,-9754,10933,15999701760868,16060990609407⟩)
                  (.leaf ⟨2048,4096,2048,3072⟩ ⟨20711291,46092452,-391754699,-276486845,-7583,8312,15960365908841,16018050481597⟩))))
            (.scut (5120)
              (.scut (4096)
                (.leaf ⟨2048,4096,3072,4096⟩ ⟨20498792,44875671,-283145804,-172431261,-6224,6619,15922796068597,15977308458658⟩)
                (.leaf ⟨2048,4096,4096,5120⟩ ⟨20408715,43571165,-176997988,-70648922,-2923,3091,15886808924295,15938504956031⟩))
              (.scut (6144)
                (.leaf ⟨2048,4096,5120,6144⟩ ⟨20062367,42559205,-73532427,29615627,-2258,2299,15852243545721,15901427384105⟩)
                (.scut (7168)
                  (.leaf ⟨2048,4096,6144,7168⟩ ⟨19638956,41648537,27736310,128321211,-2292,2299,15818963283044,15865892779758⟩)
                  (.leaf ⟨2048,4096,7168,8192⟩ ⟨19158400,40822834,126503209,226145660,-2216,2279,15786860812843,15831747611214⟩))))))
        (.xcut (6144)
          (.scut (3072)
            (.scut (0)
              (.scut (-1024)
                (.leaf ⟨4096,6144,-2048,-1024⟩ ⟨40530448,80587798,-882671578,-723663303,-79901,83753,16151850655984,16231297917910⟩)
                (.leaf ⟨4096,6144,-1024,0⟩ ⟨44409817,74469477,-749856474,-611347222,-31913,34805,16103973210532,16177096044346⟩))
              (.scut (1024)
                (.leaf ⟨4096,6144,0,1024⟩ ⟨43637162,72896960,-628131391,-497352860,-26894,28992,16058897486628,16126757436120⟩)
                (.scut (2048)
                  (.leaf ⟨4096,6144,1024,2048⟩ ⟨43568925,70567042,-510254642,-387417944,-12207,13658,16016268946237,16079631118070⟩)
                  (.leaf ⟨4096,6144,2048,3072⟩ ⟨42708278,69017564,-397201646,-279411107,-8674,9612,15975774434539,16035255314034⟩))))
            (.scut (5120)
              (.scut (4096)
                (.leaf ⟨4096,6144,3072,4096⟩ ⟨42050137,67289043,-287111329,-174283070,-7063,7611,15937175432381,15993258403767⟩)
                (.leaf ⟨4096,6144,4096,5120⟩ ⟨41375806,65625204,-179914180,-71370326,-4094,4364,15900268528503,15953349025252⟩))
              (.scut (6144)
                (.leaf ⟨4096,6144,5120,6144⟩ ⟨40772716,63945481,-75120559,29437681,-2617,2713,15864878255845,15915288171786⟩)
                (.scut (7168)
                  (.leaf ⟨4096,6144,6144,7168⟩ ⟨39916880,62565090,27148821,128757894,-2481,2502,15830852434353,15878875612855⟩)
                  (.leaf ⟨4096,6144,7168,8192⟩ ⟨39001114,61296870,126884842,227013336,-3249,3288,15798073749982,15843941557022⟩)))))
          (.scut (3072)
            (.scut (0)
              (.scut (-1024)
                (.leaf ⟨6144,8192,-2048,-1024⟩ ⟨62160430,107833084,-902118110,-731660479,-131942,136374,16173789468458,16257005519107⟩)
                (.leaf ⟨6144,8192,-1024,0⟩ ⟨67579407,99344453,-763462014,-619378198,-41663,45033,16124059301226,16200281768095⟩))
              (.scut (1024)
                (.leaf ⟨6144,8192,0,1024⟩ ⟨66414498,97257167,-638850683,-503527647,-31973,34460,16077374589698,16147843474527⟩)
                (.scut (2048)
                  (.leaf ⟨6144,8192,1024,2048⟩ ⟨66101522,94225610,-518437655,-392205584,-15563,17327,16033347160636,16098930780604⟩)
                  (.leaf ⟨6144,8192,2048,3072⟩ ⟨64874348,92080769,-403380316,-282922541,-10016,11198,15991624331356,16053017813962⟩))))
            (.scut (5120)
              (.scut (4096)
                (.leaf ⟨6144,8192,3072,4096⟩ ⟨63768273,89838405,-291681310,-176635873,-7691,8422,15951937906528,16009685262876⟩)
                (.leaf ⟨6144,8192,4096,5120⟩ ⟨62629963,87687143,-183148947,-72706457,-4926,5325,15914063049094,15968603972843⟩))
              (.scut (6144)
                (.leaf ⟨6144,8192,5120,6144⟩ ⟨61615617,85484279,-77161148,28919170,-3053,3231,15877806591281,15929506297983⟩)
                (.scut (7168)
                  (.leaf ⟨6144,8192,6144,7168⟩ ⟨60324130,83626317,26090757,128987500,-2692,2750,15843000835247,15892170708057⟩)
                  (.leaf ⟨6144,8192,7168,8192⟩ ⟨58973245,81903830,126960642,227604844,-3453,3489,15809515788474,15856410808270⟩)))))))))

theorem Abody_ok : Abody.check false .body (root false .body) = true := by
  decide +kernel

-- 16 terminal boxes
def Alow : Tree :=
  (.scut (0)
    (.scut (-4096)
      (.scut (-6144)
        (.scut (-7168)
          (.leaf ⟨-8192,-8192,-8192,-7168⟩ ⟨-130623608,-72467339,-1597533656,-1380571271,-385443,392699,16330486136716,16404491297427⟩)
          (.leaf ⟨-8192,-8192,-7168,-6144⟩ ⟨-111314065,-92748275,-1428116336,-1268928216,-98885,104632,16271392744249,16334881912565⟩))
        (.scut (-5120)
          (.leaf ⟨-8192,-8192,-6144,-5120⟩ ⟨-104681815,-98113635,-1284903788,-1149242855,-24785,29301,16217604853883,16274258132150⟩)
          (.leaf ⟨-8192,-8192,-5120,-4096⟩ ⟨-102195573,-98137477,-1155219085,-1029137967,-8164,11659,16167917637427,16219691996700⟩)))
      (.scut (-2048)
        (.scut (-3072)
          (.leaf ⟨-8192,-8192,-4096,-3072⟩ ⟨-100208856,-97006596,-1032355644,-912352696,-3084,5729,16121561824293,16169559355285⟩)
          (.leaf ⟨-8192,-8192,-3072,-2048⟩ ⟨-98249821,-95471318,-914355789,-798917957,-1246,3187,16077975944596,16122904782883⟩))
        (.scut (-1024)
          (.leaf ⟨-8192,-8192,-2048,-1024⟩ ⟨-96322809,-93687242,-800308828,-688388862,-511,1877,16036738471949,16079100052023⟩)
          (.leaf ⟨-8192,-8192,-1024,0⟩ ⟨-94335418,-91855728,-689451160,-580521780,-288,1195,15997524673499,16037692868804⟩))))
    (.scut (4096)
      (.scut (2048)
        (.scut (1024)
          (.leaf ⟨-8192,-8192,0,1024⟩ ⟨-92375468,-89969462,-581370914,-474953888,-318,870,15960077719452,15998342128925⟩)
          (.leaf ⟨-8192,-8192,1024,2048⟩ ⟨-90409136,-88117422,-475662716,-371479877,-208,504,15924194576261,15960782744205⟩))
        (.scut (3072)
          (.leaf ⟨-8192,-8192,2048,3072⟩ ⟨-88475566,-86290852,-372071480,-269862514,-173,306,15889713373164,15924806300592⟩)
          (.leaf ⟨-8192,-8192,3072,4096⟩ ⟨-86581872,-84494557,-270370818,-169922295,-146,201,15856501843784,15890246641503⟩)))
      (.scut (6144)
        (.scut (5120)
          (.leaf ⟨-8192,-8192,4096,5120⟩ ⟨-84729334,-82733179,-170372522,-71506365,-143,202,15824446844799,15856967748536⟩)
          (.leaf ⟨-8192,-8192,5120,6144⟩ ⟨-82922365,-81014737,-71919792,25518268,-109,252,15793447414470,15824853620400⟩))
        (.scut (7168)
          (.leaf ⟨-8192,-8192,6144,7168⟩ ⟨-81211966,-79308158,25109750,121276554,-157,459,15763414152778,15793802103821⟩)
          (.leaf ⟨-8192,-8192,7168,8192⟩ ⟨-79583411,-77629094,120829191,215869777,-271,804,15734278900960,15763724706866⟩)))))

theorem Alow_ok : Alow.check false .low (root false .low) = true := by
  decide +kernel

-- 18 terminal boxes
def Ahigh : Tree :=
  (.scut (-1024)
    (.scut (-6144)
      (.scut (-7168)
        (.scut (-7680)
          (.leaf ⟨8192,8192,-8192,-7680⟩ ⟨68976103,107166962,-1997941635,-1817512683,-213057,232521,16717167393085,16795398620883⟩)
          (.leaf ⟨8192,8192,-7680,-7168⟩ ⟨85930070,100112280,-1849159885,-1712767235,-50356,67724,16655416679413,16722574451046⟩))
        (.scut (-6656)
          (.leaf ⟨8192,8192,-7168,-6656⟩ ⟨91770134,100660507,-1727286632,-1608119331,-17894,33447,16600279103587,16659500609941⟩)
          (.leaf ⟨8192,8192,-6656,-6144⟩ ⟨95971149,100547281,-1617090628,-1511814576,-7009,20966,16550352591069,16603546032082⟩)))
      (.scut (-4096)
        (.scut (-5120)
          (.leaf ⟨8192,8192,-6144,-5120⟩ ⟨54462864,145365291,-1568876297,-1278146613,-731628,743511,16458816536170,16553692330380⟩)
          (.leaf ⟨8192,8192,-5120,-4096⟩ ⟨85658132,115301999,-1354958191,-1153875684,-168123,177700,16383558758113,16464383745245⟩))
        (.scut (-3072)
          (.leaf ⟨8192,8192,-4096,-3072⟩ ⟨94010062,105878989,-1182646153,-1018731511,-56300,63971,16316052398694,16387253360753⟩)
          (.scut (-2048)
            (.leaf ⟨8192,8192,-3072,-2048⟩ ⟨96265189,101293390,-1030265939,-886159489,-15421,21500,16254774416519,16318784042254⟩)
            (.leaf ⟨8192,8192,-2048,-1024⟩ ⟨95390506,99115634,-891408011,-757297184,-7264,12009,16198522290380,16256904661029⟩)))))
    (.scut (3072)
      (.scut (1024)
        (.scut (0)
          (.leaf ⟨8192,8192,-1024,0⟩ ⟨94051033,96991252,-760607141,-634012428,-2398,6026,16146403317754,16200236826720⟩)
          (.leaf ⟨8192,8192,0,1024⟩ ⟨92274318,95073719,-636315359,-515287781,-1461,4160,16097740548675,16147810553648⟩))
        (.scut (2048)
          (.leaf ⟨8192,8192,1024,2048⟩ ⟨90471590,93064097,-517072295,-400693284,-1177,3112,16052018409545,16098912508127⟩)
          (.leaf ⟨8192,8192,2048,3072⟩ ⟨88634165,91050074,-402077025,-289597985,-428,1745,16008837295973,16053005499563⟩)))
      (.scut (5120)
        (.scut (4096)
          (.leaf ⟨8192,8192,3072,4096⟩ ⟨86795588,89058381,-290687763,-181530844,-298,1132,15967880162910,16009675948631⟩)
          (.leaf ⟨8192,8192,4096,5120⟩ ⟨84970440,87115765,-182417545,-76093506,-371,846,15928887023437,15968597095206⟩))
        (.scut (6144)
          (.leaf ⟨8192,8192,5120,6144⟩ ⟨83175163,85223191,-76850945,27015846,-313,540,15891638591280,15929501956509⟩)
          (.scut (7168)
            (.leaf ⟨8192,8192,6144,7168⟩ ⟨81356151,83432142,26319610,128077215,-532,618,15855948831748,15892167239275⟩)
            (.leaf ⟨8192,8192,7168,8192⟩ ⟨79550459,81715475,127363931,227306296,-1002,1045,15821670761573,15856407631401⟩))))))

theorem Ahigh_ok : Ahigh.check false .high (root false .high) = true := by
  decide +kernel

-- 537 terminal boxes
def Bbody : Tree :=
  (.scut (0)
    (.scut (-4608)
      (.xcut (1024)
        (.xcut (-3072)
          (.scut (-6656)
            (.xcut (-6144)
              (.xcut (-7168)
                (.scut (-7680)
                  (.leaf ⟨-8192,-7168,-8192,-7680⟩ ⟨6739186,89601868,-2994333463,-2811269531,-490818,530902,17361297613150,17440394703784⟩)
                  (.scut (-7168)
                    (.leaf ⟨-8192,-7168,-7680,-7168⟩ ⟨18825132,86769372,-3035536038,-2874786819,-445788,487555,17414927106055,17489849118443⟩)
                    (.leaf ⟨-8192,-7168,-7168,-6656⟩ ⟨30003395,83705221,-3072099255,-2932693301,-245775,289082,17464318607492,17535733888408⟩)))
                (.scut (-7680)
                  (.leaf ⟨-7168,-6144,-8192,-7680⟩ ⟨-310967,86238610,-3024253658,-2834592892,-523129,563630,17375888264314,17455711693476⟩)
                  (.scut (-7168)
                    (.leaf ⟨-7168,-6144,-7680,-7168⟩ ⟨11130452,82880855,-3065958919,-2898527895,-451823,493993,17429483635285,17505151706383⟩)
                    (.leaf ⟨-7168,-6144,-7168,-6656⟩ ⟨22176548,78906466,-3102381247,-2957387868,-265750,309449,17478852182401,17551015676658⟩))))
              (.xcut (-5120)
                (.scut (-7680)
                  (.leaf ⟨-6144,-5120,-8192,-7680⟩ ⟨-11151904,86018166,-3059606974,-2854337947,-604626,645552,17390858737666,17471549446028⟩)
                  (.scut (-7168)
                    (.leaf ⟨-6144,-5120,-7680,-7168⟩ ⟨2867112,78893860,-3097635934,-2922879258,-458891,501473,17444464439074,17520929507817⟩)
                    (.leaf ⟨-6144,-5120,-7168,-6656⟩ ⟨13766366,74006987,-3133926596,-2982691630,-290421,334519,17493808918857,17566772818100⟩)))
                (.xcut (-4096)
                  (.scut (-7680)
                    (.leaf ⟨-5120,-4096,-8192,-7680⟩ ⟨-21742624,84853427,-3094839261,-2876177269,-860395,901756,17406299793541,17487873733711⟩)
                    (.scut (-7168)
                      (.leaf ⟨-5120,-4096,-7680,-7168⟩ ⟨-6037354,74833920,-3130689281,-2947837319,-467318,510322,17459894851635,17537213672096⟩)
                      (.leaf ⟨-5120,-4096,-7168,-6656⟩ ⟨4141168,69590811,-3167552812,-3007905790,-328827,373333,17509204318140,17583046239968⟩)))
                  (.scut (-7680)
                    (.leaf ⟨-4096,-3072,-8192,-7680⟩ ⟨-31773839,82384272,-3130243596,-2899947739,-876591,918397,17422228052853,17504729985630⟩)
                    (.scut (-7168)
                      (.leaf ⟨-4096,-3072,-7680,-7168⟩ ⟨-15827383,70893755,-3165432333,-2973218810,-507030,550465,17475800889011,17554040168194⟩)
                      (.leaf ⟨-4096,-3072,-7168,-6656⟩ ⟨-3009583,61915983,-3198696773,-3037723699,-330107,375030,17525131327654,17599804934868⟩))))))
            (.scut (-5632)
              (.scut (-6144)
                (.xcut (-6144)
                  (.xcut (-7168)
                    (.leaf ⟨-8192,-7168,-6656,-6144⟩ ⟨41597975,79474587,-3103428517,-2987128360,-129607,174338,17510172786088,17578641155537⟩)
                    (.leaf ⟨-7168,-6144,-6656,-6144⟩ ⟨33831694,73676458,-3133384469,-3012874533,-142806,187916,17524689710355,17593899785683⟩))
                  (.xcut (-5120)
                    (.leaf ⟨-6144,-5120,-6656,-6144⟩ ⟨24405770,68838809,-3165879668,-3037960950,-222487,267985,17539612338311,17609650343613⟩)
                    (.xcut (-4096)
                      (.leaf ⟨-5120,-4096,-6656,-6144⟩ ⟨17885455,60348095,-3195359627,-3068060903,-192509,238402,17555039912469,17625849980130⟩)
                      (.leaf ⟨-4096,-3072,-6656,-6144⟩ ⟨9208898,53212998,-3228134137,-3096994879,-190404,236701,17570917611417,17642615403585⟩))))
                (.xcut (-6144)
                  (.xcut (-7168)
                    (.leaf ⟨-8192,-7168,-6144,-5632⟩ ⟨46574877,81298321,-3139324608,-3029803792,-123580,169637,17552986894370,17619221283726⟩)
                    (.leaf ⟨-7168,-6144,-6144,-5632⟩ ⟨40047297,73407103,-3167468945,-3058016359,-105215,151641,17567506335813,17634440830034⟩))
                  (.xcut (-5120)
                    (.leaf ⟨-6144,-5120,-6144,-5632⟩ ⟨31983614,66339199,-3198069086,-3085658606,-103834,150634,17582430309185,17650152677537⟩)
                    (.xcut (-4096)
                      (.leaf ⟨-5120,-4096,-6144,-5632⟩ ⟨23495936,58933641,-3229752309,-3114222090,-105652,152836,17597805089041,17666366899280⟩)
                      (.leaf ⟨-4096,-3072,-6144,-5632⟩ ⟨14538757,51182160,-3262608080,-3143747663,-112488,160063,17613658824235,17683117198036⟩)))))
              (.scut (-5120)
                (.xcut (-6144)
                  (.xcut (-7168)
                    (.leaf ⟨-8192,-7168,-5632,-5120⟩ ⟨52199654,81985912,-3171486467,-3070355414,-63420,110723,17593397774864,17657796403558⟩)
                    (.leaf ⟨-7168,-6144,-5632,-5120⟩ ⟨44020126,74961662,-3201483536,-3097311685,-69134,116793,17607872612192,17673026664159⟩))
                  (.xcut (-5120)
                    (.leaf ⟨-6144,-5120,-5632,-5120⟩ ⟨31161360,71891452,-3238376315,-3119262931,-101296,149320,17622736507940,17688763967842⟩)
                    (.xcut (-4096)
                      (.leaf ⟨-5120,-4096,-5632,-5120⟩ ⟨21522743,64826529,-3271302399,-3147190405,-115367,163762,17638076498211,17704977589567⟩)
                      (.leaf ⟨-4096,-3072,-5632,-5120⟩ ⟨11850218,56966631,-3304833909,-3176652286,-126519,175294,17653901184797,17721720732562⟩))))
                (.xcut (-6144)
                  (.xcut (-7168)
                    (.leaf ⟨-8192,-7168,-5120,-4608⟩ ⟨53273470,86763579,-3207225564,-3102555419,-59521,108002,17631777604408,17694753716528⟩)
                    (.leaf ⟨-7168,-6144,-5120,-4608⟩ ⟨44598723,79507504,-3237649933,-3129631882,-66707,115533,17646229941082,17709974831717⟩))
                  (.xcut (-5120)
                    (.leaf ⟨-6144,-5120,-5120,-4608⟩ ⟨35435073,72003753,-3269203874,-3157473975,-75752,124931,17661104544756,17725669099698⟩)
                    (.xcut (-4096)
                      (.leaf ⟨-5120,-4096,-5120,-4608⟩ ⟨29868551,60116466,-3296343642,-3191744280,-72729,122268,17676470177855,17741824037180⟩)
                      (.leaf ⟨-4096,-3072,-5120,-4608⟩ ⟨19546107,52143877,-3330490147,-3221152168,-80274,130181,17692266809913,17758561448466⟩)))))))
          (.xcut (-1024)
            (.xcut (-2048)
              (.scut (-6656)
                (.scut (-7680)
                  (.leaf ⟨-3072,-2048,-8192,-7680⟩ ⟨-42718853,80027793,-3167441409,-2924170960,-895432,937694,17438663695360,17522166333695⟩)
                  (.scut (-7168)
                    (.leaf ⟨-3072,-2048,-7680,-7168⟩ ⟨-26574231,67087460,-3202007000,-2999025013,-560547,604423,17492212441296,17571447356186⟩)
                    (.leaf ⟨-3072,-2048,-7168,-6656⟩ ⟨-10325072,53563707,-3230546585,-3069100509,-405655,451005,17541576362440,17617130670841⟩)))
                (.scut (-5632)
                  (.scut (-6144)
                    (.leaf ⟨-3072,-2048,-6656,-6144⟩ ⟨54914,45695993,-3262138967,-3126970405,-188107,234817,17587306380059,17659953798313⟩)
                    (.leaf ⟨-3072,-2048,-6144,-5632⟩ ⟨-1868005,50005481,-3306102136,-3164912886,-171749,219725,17629956965358,17700506204411⟩))
                  (.scut (-5120)
                    (.leaf ⟨-3072,-2048,-5632,-5120⟩ ⟨6913550,43482053,-3332426689,-3214336015,-130243,179406,17670285340734,17738986668891⟩)
                    (.leaf ⟨-3072,-2048,-5120,-4608⟩ ⟨9100027,43393236,-3365374911,-3252109346,-82530,132814,17708577711248,17775866068202⟩))))
              (.scut (-6656)
                (.scut (-7680)
                  (.leaf ⟨-2048,-1024,-8192,-7680⟩ ⟨-54752586,77896561,-3206691324,-2948746202,-918195,960925,17455639106183,17540225826006⟩)
                  (.scut (-7168)
                    (.leaf ⟨-2048,-1024,-7680,-7168⟩ ⟨-39487017,64560785,-3241951126,-3023876097,-644725,689051,17509144263409,17589495840185⟩)
                    (.leaf ⟨-2048,-1024,-7168,-6656⟩ ⟨-20643260,47307685,-3266978204,-3098318354,-410987,456773,17558523896172,17635114274250⟩)))
                (.scut (-5632)
                  (.scut (-6144)
                    (.leaf ⟨-2048,-1024,-6656,-6144⟩ ⟨-19839657,47995203,-3311255506,-3144264209,-275547,322680,17604148108396,17677998522868⟩)
                    (.leaf ⟨-2048,-1024,-6144,-5632⟩ ⟨-11696149,41309673,-3341337615,-3196772718,-180710,229095,17646867728435,17718440898650⟩))
                  (.scut (-5120)
                    (.leaf ⟨-2048,-1024,-5632,-5120⟩ ⟨-3865778,34884959,-3368617543,-3245862837,-133976,183535,17687160452029,17756919066601⟩)
                    (.leaf ⟨-2048,-1024,-5120,-4608⟩ ⟨-1528786,33856728,-3401103931,-3284667777,-84242,134911,17725436699950,17793779185733⟩)))))
            (.xcut (0)
              (.scut (-6656)
                (.scut (-7680)
                  (.scut (-7936)
                    (.leaf ⟨-1024,0,-8192,-7936⟩ ⟨-3632697,11440422,-3139190312,-3052896101,6024,36765,17474423838884,17530670088530⟩)
                    (.leaf ⟨-1024,0,-7936,-7680⟩ ⟨-3817579,12060993,-3168430455,-3082378091,5825,37793,17501603044816,17557025380650⟩))
                  (.scut (-7168)
                    (.leaf ⟨-1024,0,-7680,-7168⟩ ⟨-47305588,55983082,-3276328276,-3056883497,-651837,696626,17526756949133,17608108540132⟩)
                    (.leaf ⟨-1024,0,-7168,-6656⟩ ⟨-26942602,36054923,-3299216717,-3134327192,-346053,392287,17576131219333,17653681903612⟩)))
                (.scut (-5632)
                  (.scut (-6144)
                    (.leaf ⟨-1024,0,-6656,-6144⟩ ⟨-30106772,39670297,-3348024282,-3176510792,-289603,337169,17621665958127,17696609800004⟩)
                    (.leaf ⟨-1024,0,-6144,-5632⟩ ⟨-22776858,32852891,-3378817273,-3228999368,-250268,299072,17664356720612,17737038999967⟩))
                  (.scut (-5120)
                    (.leaf ⟨-1024,0,-5632,-5120⟩ ⟨-15341422,25955313,-3406386774,-3278427322,-138657,188623,17704614650438,17775513065182⟩)
                    (.leaf ⟨-1024,0,-5120,-4608⟩ ⟨-13321120,24440847,-3439020970,-3317658475,-96885,147948,17742866738215,17812361074441⟩))))
              (.scut (-6656)
                (.scut (-7680)
                  (.scut (-7936)
                    (.leaf ⟨0,1024,-8192,-7936⟩ ⟨-12001158,4058016,-3175119026,-3085875360,4341,38943,17492702659626,17550027560202⟩)
                    (.leaf ⟨0,1024,-7936,-7680⟩ ⟨-12659341,4448273,-3204682462,-3115564060,3557,40547,17519858861086,17576375463257⟩))
                  (.scut (-7168)
                    (.leaf ⟨0,1024,-7680,-7168⟩ ⟨-55814985,47060681,-3311640746,-3091739405,-774598,819861,17545003315565,17627425524029⟩)
                    (.leaf ⟨0,1024,-7168,-6656⟩ ⟨-52518483,43021074,-3357003038,-3147580589,-477876,524569,17594159418465,17673165276345⟩)))
                (.scut (-5632)
                  (.scut (-6144)
                    (.leaf ⟨0,1024,-6656,-6144⟩ ⟨-41730800,31625011,-3386942375,-3209407514,-313082,361092,17639802027735,17715938275027⟩)
                    (.leaf ⟨0,1024,-6144,-5632⟩ ⟨-31753506,21197073,-3414164795,-3266163520,-209914,259148,17682506724586,17756310417095⟩))
                  (.scut (-5120)
                    (.leaf ⟨0,1024,-5632,-5120⟩ ⟨-30255695,19353280,-3449040082,-3308918011,-182066,232449,17722648513204,17794860726128⟩)
                    (.leaf ⟨0,1024,-5120,-4608⟩ ⟨-26783163,15568995,-3479621426,-3350780108,-122316,173782,17760904102704,17831668038784⟩)))))))
        (.xcut (5120)
          (.xcut (3072)
            (.xcut (2048)
              (.scut (-6656)
                (.scut (-7680)
                  (.scut (-7936)
                    (.leaf ⟨1024,2048,-8192,-7936⟩ ⟨-21258103,-3526059,-3212685399,-3120204344,2020,41773,17511659158134,17570151061563⟩)
                    (.leaf ⟨1024,2048,-7936,-7680⟩ ⟨-22157882,-3611944,-3242373252,-3150304423,2314,42290,17538794390697,17596488689943⟩))
                  (.scut (-7168)
                    (.leaf ⟨1024,2048,-7680,-7168⟩ ⟨-70288436,42978597,-3355118337,-3121430985,-796701,842452,17563838360363,17647595506020⟩)
                    (.leaf ⟨1024,2048,-7168,-6656⟩ ⟨-64749600,35495510,-3397447548,-3181185095,-504346,551509,17613002071374,17693274449470⟩)))
                (.scut (-5632)
                  (.scut (-6144)
                    (.leaf ⟨1024,2048,-6656,-6144⟩ ⟨-55579902,24637215,-3429095481,-3242085503,-449389,497854,17658601062343,17736042758594⟩)
                    (.leaf ⟨1024,2048,-6144,-5632⟩ ⟨-47537226,15162206,-3457995195,-3297866830,-295192,344868,17701186226019,17776490149409⟩))
                  (.scut (-5120)
                    (.leaf ⟨1024,2048,-5632,-5120⟩ ⟨-44302089,10680440,-3491027783,-3343101088,-210267,261077,17741381540684,17814945977190⟩)
                    (.leaf ⟨1024,2048,-5120,-4608⟩ ⟨-40761751,5995402,-3521319542,-3385834736,-145593,197474,17779616411188,17851735842619⟩))))
              (.scut (-6656)
                (.scut (-7680)
                  (.scut (-7936)
                    (.leaf ⟨2048,3072,-8192,-7936⟩ ⟨-31360972,-11451889,-3252243292,-3155772259,-2790,47106,17531343291165,17591107066774⟩)
                    (.leaf ⟨2048,3072,-7936,-7680⟩ ⟨-32489258,-12041874,-3282017885,-3186327189,-5266,50384,17558456959059,17617434107660⟩))
                  (.scut (-7168)
                    (.leaf ⟨2048,3072,-7680,-7168⟩ ⟨-86368793,39280388,-3401474225,-3151488110,-829352,875604,17583386817297,17668610050868⟩)
                    (.leaf ⟨2048,3072,-7168,-6656⟩ ⟨-78485119,28226913,-3440668634,-3215265265,-547733,595381,17632558958983,17714225845265⟩)))
                (.scut (-5632)
                  (.scut (-6144)
                    (.leaf ⟨2048,3072,-6656,-6144⟩ ⟨-63599768,10551067,-3464806245,-3284464905,-364150,413084,17678208614800,17756893823538⟩)
                    (.leaf ⟨2048,3072,-6144,-5632⟩ ⟨-62675937,7193751,-3502445205,-3332215167,-323472,373601,17720659771257,17797429712317⟩))
                  (.scut (-5120)
                    (.leaf ⟨2048,3072,-5632,-5120⟩ ⟨-59983792,2336696,-3535918841,-3377649953,-254504,305753,17760820739698,17835877812347⟩)
                    (.leaf ⟨2048,3072,-5120,-4608⟩ ⟨-63817521,4176688,-3576096203,-3411083550,-280927,333234,17798975126787,17872708959211⟩)))))
            (.xcut (4096)
              (.scut (-6656)
                (.scut (-7680)
                  (.scut (-7936)
                    (.leaf ⟨3072,4096,-8192,-7936⟩ ⟨-42105471,-20034113,-3293575998,-3193069380,-13564,58419,17551819171823,17612962609543⟩)
                    (.leaf ⟨3072,4096,-7936,-7680⟩ ⟨-43544432,-21061705,-3323556704,-3223965569,-6714,52361,17578908009712,17639281363129⟩))
                  (.scut (-7168)
                    (.leaf ⟨3072,4096,-7680,-7168⟩ ⟨-113366661,45164409,-3464701136,-3168191515,-929739,976505,17603713795819,17690535049501⟩)
                    (.leaf ⟨3072,4096,-7168,-6656⟩ ⟨-96486445,23863137,-3490324612,-3246436081,-801641,849786,17652883956166,17736096495848⟩)))
                (.scut (-5632)
                  (.scut (-6144)
                    (.leaf ⟨3072,4096,-6656,-6144⟩ ⟨-84720172,8181661,-3516985023,-3313908430,-533759,583174,17698337495534,17778909480738⟩)
                    (.leaf ⟨3072,4096,-6144,-5632⟩ ⟨-79337225,-656378,-3549718782,-3367277349,-378348,428943,17740903315566,17819283886068⟩))
                  (.scut (-5120)
                    (.leaf ⟨3072,4096,-5632,-5120⟩ ⟨-82127489,-967821,-3589711757,-3406838548,-490829,542530,17780955828664,17857797174000⟩)
                    (.leaf ⟨3072,4096,-5120,-4608⟩ ⟨-81299143,-4655825,-3624059040,-3446691008,-306852,359596,17819158688332,17894539548050⟩))))
              (.scut (-7168)
                (.scut (-7680)
                  (.scut (-7936)
                    (.leaf ⟨4096,5120,-8192,-7936⟩ ⟨-53639573,-29250205,-3336978272,-3232110327,-15670,61080,17573151122475,17635801825632⟩)
                    (.leaf ⟨4096,5120,-7936,-7680⟩ ⟨-55451976,-30669203,-3367232019,-3263286568,-9289,55482,17600213361777,17662113030616⟩))
                  (.scut (-7424)
                    (.leaf ⟨4096,5120,-7680,-7424⟩ ⟨-57213797,-32044613,-3395930810,-3292774656,-5897,52835,17626146967347,17687365436468⟩)
                    (.leaf ⟨4096,5120,-7424,-7168⟩ ⟨-60172605,-32090264,-3424934243,-3318930177,-10292,57941,17651025063120,17711655265012⟩)))
                (.scut (-6144)
                  (.scut (-6656)
                    (.leaf ⟨4096,5120,-7168,-6656⟩ ⟨-112204821,15726485,-3538050620,-3283371314,-789996,838654,17674069639785,17758942020756⟩)
                    (.leaf ⟨4096,5120,-6656,-6144⟩ ⟨-103287560,1745277,-3567906263,-3348450208,-592137,642048,17719442189120,17801783344814⟩))
                  (.scut (-5632)
                    (.leaf ⟨4096,5120,-6144,-5632⟩ ⟨-98424447,-7616072,-3601021824,-3402155691,-463385,514460,17761967985889,17842149564922⟩)
                    (.scut (-5120)
                      (.leaf ⟨4096,5120,-5632,-5120⟩ ⟨-104512446,-5586043,-3646417290,-3436963900,-494583,546749,17802030374313,17880608434513⟩)
                      (.leaf ⟨4096,5120,-5120,-4608⟩ ⟨-88268576,-25573232,-3658718200,-3499454312,-233144,286339,17840302579641,17917240006082⟩)))))))
          (.scut (-6912)
            (.scut (-7680)
              (.scut (-7936)
                (.xcut (6144)
                  (.leaf ⟨5120,6144,-8192,-7936⟩ ⟨-66125880,-39080963,-3382741369,-3272955579,-18783,64766,17595413631822,17659719199990⟩)
                  (.xcut (7168)
                    (.leaf ⟨6144,7168,-8192,-7936⟩ ⟨-81914060,-47341567,-3434229420,-3312643137,-39358,85932,17618675103699,17684839768913⟩)
                    (.leaf ⟨7168,8192,-8192,-7936⟩ ⟨-98101360,-57125495,-3487408308,-3355669785,-64394,111581,17643048304164,17711273663758⟩)))
                (.xcut (6144)
                  (.leaf ⟨5120,6144,-7936,-7680⟩ ⟨-70094137,-39126473,-3415748474,-3301937142,-24695,71450,17622434306326,17686036714304⟩)
                  (.xcut (7168)
                    (.leaf ⟨6144,7168,-7936,-7680⟩ ⟨-85296501,-48773833,-3466076610,-3343348689,-44804,92139,17645665952109,17711150665005⟩)
                    (.leaf ⟨7168,8192,-7936,-7680⟩ ⟨-101170554,-59691675,-3518578581,-3387621423,-81826,129763,17670020212639,17737565774640⟩))))
              (.xcut (6144)
                (.scut (-7424)
                  (.leaf ⟨5120,6144,-7680,-7424⟩ ⟨-71966314,-41126265,-3444371964,-3332020980,-19856,67346,17648343085225,17711280632740⟩)
                  (.scut (-7168)
                    (.leaf ⟨5120,6144,-7424,-7168⟩ ⟨-73925619,-42863173,-3471728029,-3360310101,-26491,74682,17673206860948,17735553236795⟩)
                    (.leaf ⟨5120,6144,-7168,-6912⟩ ⟨-74486441,-45805982,-3495911011,-3388940216,-11949,60811,17697119300660,17758927494255⟩)))
                (.xcut (7168)
                  (.scut (-7424)
                    (.leaf ⟨6144,7168,-7680,-7424⟩ ⟨-86561586,-52132756,-3493669694,-3374988064,-41818,89879,17671562415165,17736372472781⟩)
                    (.scut (-7168)
                      (.leaf ⟨6144,7168,-7424,-7168⟩ ⟨-89463686,-53634787,-3522076222,-3402717018,-38678,87430,17696388768785,17760649912052⟩)
                      (.leaf ⟨6144,7168,-7168,-6912⟩ ⟨-89449059,-57821199,-3545282301,-3432783158,-15727,65140,17720287255914,17784007207815⟩)))
                  (.scut (-7424)
                    (.leaf ⟨7168,8192,-7680,-7424⟩ ⟨-103310975,-62945662,-3547130161,-3418831779,-59033,107684,17695877020238,17762791610094⟩)
                    (.scut (-7168)
                      (.leaf ⟨7168,8192,-7424,-7168⟩ ⟨-104945170,-66440649,-3573669326,-3448922083,-37525,86857,17720699098759,17787039606234⟩)
                      (.leaf ⟨7168,8192,-7168,-6912⟩ ⟨-107740559,-68501242,-3600497249,-3475828634,-36691,86674,17744545347111,17810417165787⟩))))))
            (.scut (-6144)
              (.xcut (7168)
                (.xcut (6144)
                  (.scut (-6656)
                    (.leaf ⟨5120,6144,-6912,-6656⟩ ⟨-76312251,-47287625,-3520763187,-3414301913,-6500,56005,17720146036639,17781498715720⟩)
                    (.leaf ⟨5120,6144,-6656,-6144⟩ ⟨-123844069,-4364462,-3622383273,-3383627459,-696818,747241,17741454971575,17825751708097⟩))
                  (.scut (-6656)
                    (.leaf ⟨6144,7168,-6912,-6656⟩ ⟨-93815122,-57394926,-3573451952,-3455258561,-27279,77325,17743268491126,17806594534301⟩)
                    (.scut (-6400)
                      (.leaf ⟨6144,7168,-6656,-6400⟩ ⟨-95544295,-59383221,-3596967939,-3479992257,-22552,73207,17765477030562,17828419933478⟩)
                      (.leaf ⟨6144,7168,-6400,-6144⟩ ⟨-98010514,-60428073,-3620592202,-3502444336,-25371,76611,17786952195797,17849586550528⟩))))
                (.scut (-6656)
                  (.leaf ⟨7168,8192,-6912,-6656⟩ ⟨-110544390,-70284598,-3626259481,-3501145280,-37702,88308,17767515970177,17832984711863⟩)
                  (.scut (-6400)
                    (.leaf ⟨7168,8192,-6656,-6400⟩ ⟨-113257028,-71903656,-3650865678,-3525197035,-56890,108096,17789691351150,17854814301342⟩)
                    (.leaf ⟨7168,8192,-6400,-6144⟩ ⟨-116556453,-72699611,-3675420849,-3547103480,-58451,110233,17811134806221,17875984968121⟩))))
              (.scut (-5632)
                (.xcut (6144)
                  (.leaf ⟨5120,6144,-6144,-5632⟩ ⟨-139379878,5607271,-3682672412,-3410882115,-917964,969534,17783771335713,17866277659385⟩)
                  (.xcut (7168)
                    (.scut (-5888)
                      (.leaf ⟨6144,7168,-6144,-5888⟩ ⟨-100495931,-61266936,-3643374018,-3523773726,-39691,91497,17807769824318,17870149584838⟩)
                      (.leaf ⟨6144,7168,-5888,-5632⟩ ⟨-102270965,-62650553,-3664482582,-3545002662,-33147,85499,17828002300159,17890155453797⟩))
                    (.leaf ⟨7168,8192,-6144,-5632⟩ ⟨-179503580,-15501978,-3793751862,-3494802346,-891522,944132,17830909879823,17917806263692⟩)))
                (.scut (-5120)
                  (.xcut (6144)
                    (.leaf ⟨5120,6144,-5632,-5120⟩ ⟨-109041975,-29765369,-3678941583,-3495469353,-378890,431535,17824143686919,17904380679271⟩)
                    (.xcut (7168)
                      (.leaf ⟨6144,7168,-5632,-5120⟩ ⟨-144726179,-24668494,-3754709683,-3515328911,-560513,613653,17846971000188,17929631465682⟩)
                      (.leaf ⟨7168,8192,-5632,-5120⟩ ⟨-184296298,-17763550,-3835496947,-3535225717,-878847,932499,17870786510567,17956308767003⟩)))
                  (.xcut (6144)
                    (.leaf ⟨5120,6144,-5120,-4608⟩ ⟨-107279405,-36173564,-3710545897,-3539250112,-283203,336862,17862247288403,17941138144986⟩)
                    (.xcut (7168)
                      (.leaf ⟨6144,7168,-5120,-4608⟩ ⟨-141681409,-33280833,-3784326656,-3561692217,-470371,524509,17885047806071,17966371697122⟩)
                      (.leaf ⟨7168,8192,-5120,-4608⟩ ⟨-169583113,-38986944,-3849860361,-3597438308,-770148,824783,17909016123852,17992850756158⟩)))))))))
      (.xcut (0)
        (.xcut (-4096)
          (.xcut (-6144)
            (.xcut (-7168)
              (.scut (-2560)
                (.scut (-3584)
                  (.scut (-4096)
                    (.leaf ⟨-8192,-7168,-4608,-4096⟩ ⟨59421965,86025180,-3233779428,-3139983286,-46619,96218,17668543891010,17730248723048⟩)
                    (.leaf ⟨-8192,-7168,-4096,-3584⟩ ⟨62899685,87547583,-3262199929,-3172162361,-19486,70153,17703886048871,17764507244692⟩))
                  (.scut (-3072)
                    (.leaf ⟨-8192,-7168,-3584,-3072⟩ ⟨65542744,89543038,-3289978620,-3201983605,-8395,60083,17737985561196,17797641516255⟩)
                    (.leaf ⟨-8192,-7168,-3072,-2560⟩ ⟨67157275,92266118,-3317534817,-3229277020,-10269,62938,17770964020786,17829739789351⟩)))
                (.scut (-1536)
                  (.scut (-2048)
                    (.leaf ⟨-8192,-7168,-2560,-2048⟩ ⟨69871733,93651790,-3342200718,-3256885365,-5920,59530,17802939413135,17860844362371⟩)
                    (.leaf ⟨-8192,-7168,-2048,-1536⟩ ⟨71923229,95518294,-3366419694,-3282515886,2510,52006,17833949284537,17891056146884⟩))
                  (.scut (-1024)
                    (.leaf ⟨-8192,-7168,-1536,-1024⟩ ⟨73723193,97492663,-3389781676,-3306740505,5913,49476,17864084304498,17920420248087⟩)
                    (.scut (-512)
                      (.leaf ⟨-8192,-7168,-1024,-512⟩ ⟨75559940,99303424,-3412048049,-3329989096,7628,48605,17893417448801,17949006535474⟩)
                      (.leaf ⟨-8192,-7168,-512,0⟩ ⟨77138646,101240939,-3433585224,-3352116893,2484,54563,17922024592578,17976890061996⟩)))))
              (.scut (-2560)
                (.scut (-3584)
                  (.scut (-4096)
                    (.leaf ⟨-7168,-6144,-4608,-4096⟩ ⟨51015996,77822607,-3263653292,-3168115837,-42012,91947,17682986859419,17745449466740⟩)
                    (.leaf ⟨-7168,-6144,-4096,-3584⟩ ⟨53847319,79356564,-3292707458,-3200130267,-20160,71152,17718304865868,17779704071842⟩))
                  (.scut (-3072)
                    (.leaf ⟨-7168,-6144,-3584,-3072⟩ ⟨56194482,81051085,-3320680580,-3230193659,-11245,63250,17752387856745,17812828286629⟩)
                    (.leaf ⟨-7168,-6144,-3072,-2560⟩ ⟨57456645,83563930,-3348514449,-3257616832,-14140,67115,17785349694517,17844917948646⟩)))
                (.scut (-1536)
                  (.scut (-2048)
                    (.leaf ⟨-7168,-6144,-2560,-2048⟩ ⟨59966168,84623041,-3373277883,-3285508720,-6989,60896,17817311796831,17876011825982⟩)
                    (.leaf ⟨-7168,-6144,-2048,-1536⟩ ⟨61793839,86210287,-3397625839,-3311367389,1638,53167,17848308686704,17906213759360⟩))
                  (.scut (-1024)
                    (.leaf ⟨-7168,-6144,-1536,-1024⟩ ⟨63504007,87797342,-3421002154,-3335912972,4437,51232,17878431092422,17935568694106⟩)
                    (.scut (-512)
                      (.leaf ⟨-7168,-6144,-1024,-512⟩ ⟨64953906,89541519,-3443571351,-3359174163,5457,51046,17907753314221,17964145109764⟩)
                      (.leaf ⟨-7168,-6144,-512,0⟩ ⟨66299945,91279832,-3465263652,-3381444058,1557,55754,17936350433928,17992018749515⟩))))))
            (.xcut (-5120)
              (.scut (-2560)
                (.scut (-3584)
                  (.scut (-4096)
                    (.leaf ⟨-6144,-5120,-4608,-4096⟩ ⟨41820664,69662307,-3295033040,-3196641651,-42931,93208,17697845766221,17761129066657⟩)
                    (.leaf ⟨-6144,-5120,-4096,-3584⟩ ⟨44348015,70855651,-3324278238,-3228937475,-23578,74903,17733145620745,17795373161011⟩))
                  (.scut (-3072)
                    (.leaf ⟨-6144,-5120,-3584,-3072⟩ ⟨45471717,73167742,-3353653529,-3258038219,-24954,77281,17767195720116,17828503130247⟩)
                    (.leaf ⟨-6144,-5120,-3072,-2560⟩ ⟨47214164,74629238,-3380655173,-3286703597,-29825,83113,17800155580789,17860569019715⟩)))
                (.scut (-1536)
                  (.scut (-2048)
                    (.leaf ⟨-6144,-5120,-2560,-2048⟩ ⟨49241866,75630768,-3405891178,-3314506170,-12463,66674,17832098573198,17891657535747⟩)
                    (.leaf ⟨-6144,-5120,-2048,-1536⟩ ⟨51214461,76562608,-3429883240,-3341079701,-749,55848,17863088515567,17921843122463⟩))
                  (.scut (-1024)
                    (.leaf ⟨-6144,-5120,-1536,-1024⟩ ⟨52651462,77938771,-3453461121,-3365760578,1530,54424,17893197486246,17951189286950⟩)
                    (.scut (-512)
                      (.leaf ⟨-6144,-5120,-1024,-512⟩ ⟨53839651,79484709,-3476205227,-3389163539,-4415,61196,17922508585331,17979755611273⟩)
                      (.leaf ⟨-6144,-5120,-512,0⟩ ⟨55002344,80968348,-3497995726,-3411633499,443,57136,17951095932189,18007618735478⟩)))))
              (.scut (-2560)
                (.scut (-3584)
                  (.scut (-4096)
                    (.leaf ⟨-5120,-4096,-4608,-4096⟩ ⟨32152400,61177602,-3327545304,-3226052876,-44169,94796,17713152730462,17777311638767⟩)
                    (.leaf ⟨-5120,-4096,-4096,-3584⟩ ⟨34373747,62022235,-3356978905,-3258636095,-28044,79708,17748433945655,17811545095269⟩))
                  (.scut (-3072)
                    (.leaf ⟨-5120,-4096,-3584,-3072⟩ ⟨35102274,64114185,-3386668846,-3287864606,-30803,83459,17782464812397,17844666584828⟩)
                    (.leaf ⟨-5120,-4096,-3072,-2560⟩ ⟨35557417,66283142,-3415347486,-3315265427,-32703,86310,17815408299877,17876722554539⟩)))
                (.scut (-1536)
                  (.scut (-2048)
                    (.leaf ⟨-5120,-4096,-2560,-2048⟩ ⟨36441001,67881184,-3441889153,-3342147670,-25525,80046,17847320424537,17907816955464⟩)
                    (.leaf ⟨-5120,-4096,-2048,-1536⟩ ⟨40105357,66603104,-3463323404,-3371639720,-4319,59718,17878313326072,17937975809259⟩))
                  (.scut (-1024)
                    (.leaf ⟨-5120,-4096,-1536,-1024⟩ ⟨41359635,67670740,-3486982131,-3396578024,-1483,57729,17908410486477,17967311118695⟩)
                    (.scut (-512)
                      (.leaf ⟨-5120,-4096,-1024,-512⟩ ⟨42285265,69012521,-3509909224,-3420115846,-5837,62900,17937709512259,17995867887408⟩)
                      (.leaf ⟨-5120,-4096,-512,0⟩ ⟨43205146,70294605,-3531859004,-3442725641,-1045,58898,17966286215866,18023720947969⟩)))))))
          (.xcut (-2048)
            (.xcut (-3072)
              (.scut (-2560)
                (.scut (-3584)
                  (.scut (-4096)
                    (.leaf ⟨-4096,-3072,-4608,-4096⟩ ⟨21959784,52364648,-3361285055,-3256384792,-48848,99832,17728935723283,17794030964733⟩)
                    (.leaf ⟨-4096,-3072,-4096,-3584⟩ ⟨23789956,52935202,-3391012537,-3289153216,-34836,86847,17764196009133,17828255421804⟩))
                  (.scut (-3072)
                    (.leaf ⟨-4096,-3072,-3584,-3072⟩ ⟨22812837,56107691,-3422931521,-3316597891,-54604,107595,17798207526614,17861367938566⟩)
                    (.leaf ⟨-4096,-3072,-3072,-2560⟩ ⟨26701500,54254154,-3446566075,-3349457598,-18726,72659,17831158541364,17893389521427⟩)))
                (.scut (-1536)
                  (.scut (-2048)
                    (.leaf ⟨-4096,-3072,-2560,-2048⟩ ⟨24914328,57966832,-3476583570,-3373251297,-30885,85722,17863032191321,17924496875982⟩)
                    (.leaf ⟨-4096,-3072,-2048,-1536⟩ ⟨28414846,56326465,-3498045073,-3403078394,-9283,64989,17894011072960,17954645467666⟩))
                  (.scut (-1024)
                    (.leaf ⟨-4096,-3072,-1536,-1024⟩ ⟨29469963,57094541,-3521788336,-3428271740,-14076,70619,17924096226351,17983969655554⟩)
                    (.scut (-512)
                      (.leaf ⟨-4096,-3072,-1024,-512⟩ ⟨30197472,58160723,-3544823661,-3452020164,-7576,64927,17953383518665,18012516079456⟩)
                      (.leaf ⟨-4096,-3072,-512,0⟩ ⟨30861567,59247634,-3566947047,-3474756211,-4133,62266,17981949432709,18040358810846⟩)))))
              (.scut (-2560)
                (.scut (-3584)
                  (.scut (-4096)
                    (.leaf ⟨-3072,-2048,-4608,-4096⟩ ⟨11195707,43209610,-3396348539,-3287684301,-56256,107605,17745225401588,17811324353126⟩)
                    (.leaf ⟨-3072,-2048,-4096,-3584⟩ ⟨12728916,43400898,-3426246114,-3320764915,-42082,94446,17780465927310,17845537961555⟩))
                  (.scut (-3072)
                    (.leaf ⟨-3072,-2048,-3584,-3072⟩ ⟨11211808,46478075,-3458678436,-3348144144,-58387,111722,17814456080123,17878642885335⟩)
                    (.leaf ⟨-3072,-2048,-3072,-2560⟩ ⟨15015531,44111017,-3482208796,-3381525061,-22335,76601,17847392126727,17910651978267⟩)))
                (.scut (-1536)
                  (.scut (-2048)
                    (.leaf ⟨-3072,-2048,-2560,-2048⟩ ⟨12667887,47819190,-3512780106,-3405154047,-38871,94031,17879246456659,17941752574785⟩)
                    (.leaf ⟨-3072,-2048,-2048,-1536⟩ ⟨14226091,47586734,-3536798701,-3432787806,-25054,81073,17910199298142,17971902403469⟩))
                  (.scut (-1024)
                    (.leaf ⟨-3072,-2048,-1536,-1024⟩ ⟨17068089,46061469,-3557830086,-3461033699,-16269,73115,17940286258376,18001201151128⟩)
                    (.scut (-512)
                      (.leaf ⟨-3072,-2048,-1024,-512⟩ ⟨17524172,46918095,-3581049889,-3484917278,-9763,67409,17969560969873,18029737606910⟩)
                      (.leaf ⟨-3072,-2048,-512,0⟩ ⟨18265759,47469723,-3602897324,-3508229681,-4823,63241,17998122625768,18057563047529⟩))))))
            (.xcut (-1024)
              (.scut (-2560)
                (.scut (-3584)
                  (.scut (-4096)
                    (.leaf ⟨-2048,-1024,-4608,-4096⟩ ⟨-336767,33842008,-3433024532,-3319820473,-67605,119327,17762052787730,17829235847593⟩)
                    (.leaf ⟨-2048,-1024,-4096,-3584⟩ ⟨880235,33661835,-3463084737,-3353223809,-70055,122781,17797274076740,17863437368734⟩))
                  (.scut (-3072)
                    (.leaf ⟨-2048,-1024,-3584,-3072⟩ ⟨2285906,33170316,-3491307130,-3385263387,-38595,92281,17831275706785,17896501186254⟩)
                    (.leaf ⟨-2048,-1024,-3072,-2560⟩ ⟨-709463,36994008,-3523965442,-3409935433,-53633,108239,17864128948940,17928565002820⟩)))
                (.scut (-1536)
                  (.scut (-2048)
                    (.leaf ⟨-2048,-1024,-2560,-2048⟩ ⟨-124821,37195714,-3550284500,-3438207389,-47652,103142,17896000374343,17959621831978⟩)
                    (.leaf ⟨-2048,-1024,-2048,-1536⟩ ⟨70151,37783492,-3575864019,-3464645220,-60595,116935,17926919818793,17989779700416⟩))
                  (.scut (-1024)
                    (.leaf ⟨-2048,-1024,-1536,-1024⟩ ⟨4029376,34626483,-3595287293,-3494840829,-19057,76214,17957013569994,18019047520479⟩)
                    (.scut (-512)
                      (.leaf ⟨-2048,-1024,-1024,-512⟩ ⟨4564491,34915561,-3618220735,-3519330988,-10882,68829,17986282422267,18047566795670⟩)
                      (.leaf ⟨-2048,-1024,-512,0⟩ ⟨4749804,35558606,-3640632785,-3542379459,-10088,68798,18014826910567,18075387384363⟩)))))
              (.scut (-2560)
                (.scut (-3584)
                  (.scut (-4096)
                    (.leaf ⟨-1024,0,-4608,-4096⟩ ⟨-12430932,23980292,-3471095197,-3353185791,-80049,132153,17779460221386,17847806308471⟩)
                    (.leaf ⟨-1024,0,-4096,-3584⟩ ⟨-15218898,27105488,-3506447432,-3381785349,-101305,154401,17814628615964,17882028644955⟩))
                  (.scut (-3072)
                    (.leaf ⟨-1024,0,-3584,-3072⟩ ⟨-10427647,22571406,-3529741510,-3419206008,-45018,99064,17848641831645,17915050543619⟩)
                    (.leaf ⟨-1024,0,-3072,-2560⟩ ⟨-14115146,26468605,-3563111572,-3443587217,-66075,121029,17881472255234,17947108430165⟩)))
                (.scut (-1536)
                  (.scut (-2048)
                    (.leaf ⟨-1024,0,-2560,-2048⟩ ⟨-13591506,26147540,-3589272307,-3472409644,-81086,136913,17913332792187,17978148870338⟩)
                    (.leaf ⟨-1024,0,-2048,-1536⟩ ⟨-13767038,26553882,-3615180338,-3498884972,-65787,122454,17944232058264,18008300980553⟩))
                  (.scut (-1024)
                    (.leaf ⟨-1024,0,-1536,-1024⟩ ⟨-9652091,22718286,-3634206276,-3529820147,-23033,80509,17974316065482,18037553850020⟩)
                    (.scut (-512)
                      (.leaf ⟨-1024,0,-1024,-512⟩ ⟨-9424336,22818376,-3657360957,-3554409637,-17574,75829,18003571380805,18066063121712⟩)
                      (.leaf ⟨-1024,0,-512,0⟩ ⟨-9415211,23165413,-3679832682,-3577699150,-16341,75351,18032106171549,18093870910827⟩))))))))
        (.xcut (4096)
          (.xcut (2048)
            (.xcut (1024)
              (.scut (-2560)
                (.scut (-3584)
                  (.scut (-4096)
                    (.leaf ⟨0,1024,-4608,-4096⟩ ⟨-25752924,14207234,-3511186371,-3387348293,-124210,176706,17797483460447,17867092511160⟩)
                    (.leaf ⟨0,1024,-4096,-3584⟩ ⟨-28634995,16714477,-3546478384,-3416499015,-104876,158352,17832633259977,17901300566621⟩))
                  (.scut (-3072)
                    (.leaf ⟨0,1024,-3584,-3072⟩ ⟨-24495877,12163998,-3570347519,-3453799505,-60810,115223,17866619161403,17934318709809⟩)
                    (.leaf ⟨0,1024,-3072,-2560⟩ ⟨-28021574,15270046,-3603319317,-3479001492,-76271,131583,17899439783723,17966356958056⟩)))
                (.scut (-1536)
                  (.scut (-2048)
                    (.leaf ⟨0,1024,-2560,-2048⟩ ⟨-28083575,14940877,-3630073424,-3507623811,-87474,143648,17931277841980,17997391939044⟩)
                    (.leaf ⟨0,1024,-2048,-1536⟩ ⟨-28635975,15162834,-3656330369,-3534116975,-72659,129662,17962158430824,18027536190730⟩))
                  (.scut (-1024)
                    (.leaf ⟨0,1024,-1536,-1024⟩ ⟨-23769938,10044593,-3674219924,-3566531129,-25371,83172,17992242435909,18056763802525⟩)
                    (.scut (-512)
                      (.leaf ⟨0,1024,-1024,-512⟩ ⟨-24123966,10221996,-3697992288,-3590823509,-24920,83492,18021477488698,18085269253445⟩)
                      (.leaf ⟨0,1024,-512,0⟩ ⟨-24448652,10423038,-3720715080,-3614162372,-37905,97220,18049998655281,18113067664087⟩)))))
              (.scut (-2560)
                (.scut (-3584)
                  (.scut (-4096)
                    (.leaf ⟨1024,2048,-4608,-4096⟩ ⟨-45510209,9637075,-3560599807,-3415222290,-176362,229260,17816122763475,17887197530023⟩)
                    (.leaf ⟨1024,2048,-4096,-3584⟩ ⟨-42933569,5960526,-3588206393,-3452551817,-113693,167559,17851303847306,17921340591954⟩))
                  (.scut (-3072)
                    (.leaf ⟨1024,2048,-3584,-3072⟩ ⟨-39274287,1209302,-3612457562,-3489926963,-77171,131962,17885263275827,17954353345105⟩)
                    (.leaf ⟨1024,2048,-3072,-2560⟩ ⟨-43652173,4526997,-3646346837,-3514635287,-126020,181698,17918061872962,17986383456015⟩)))
                (.scut (-1536)
                  (.scut (-2048)
                    (.leaf ⟨1024,2048,-2560,-2048⟩ ⟨-42144602,2024106,-3670554676,-3546197953,-97369,153898,17949881069002,18017408683699⟩)
                    (.leaf ⟨1024,2048,-2048,-1536⟩ ⟨-44709529,3687661,-3699602659,-3570267185,-87978,145326,17980743070032,18047544335755⟩))
                  (.scut (-1024)
                    (.leaf ⟨1024,2048,-1536,-1024⟩ ⟨-39410619,-2404043,-3716744611,-3603771532,-36740,94875,18010819564666,18076753597381⟩)
                    (.scut (-512)
                      (.leaf ⟨1024,2048,-1024,-512⟩ ⟨-40007619,-2496587,-3740626207,-3628274916,-54260,113156,18040042824252,18105246205025⟩)
                      (.leaf ⟨1024,2048,-512,0⟩ ⟨-40445132,-2670421,-3763355595,-3651906913,-43323,102954,18068552968859,18133032103721⟩))))))
            (.xcut (3072)
              (.scut (-2560)
                (.scut (-3584)
                  (.scut (-4096)
                    (.leaf ⟨2048,3072,-4608,-4096⟩ ⟨-60032164,-1505486,-3603706461,-3452678588,-173155,226464,17835540597757,17908074777573⟩)
                    (.leaf ⟨2048,3072,-4096,-3584⟩ ⟨-58719885,-4656378,-3632657881,-3489158744,-136222,190487,17870681554010,17942223368120⟩))
                  (.scut (-3072)
                    (.leaf ⟨2048,3072,-3584,-3072⟩ ⟨-56578735,-8582653,-3659003897,-3524897217,-96155,151334,17904624357986,17975220067048⟩)
                    (.leaf ⟨2048,3072,-3072,-2560⟩ ⟨-58164717,-8709077,-3688311668,-3554611744,-139446,195500,17937394732582,18007247458432⟩)))
                (.scut (-1536)
                  (.scut (-2048)
                    (.leaf ⟨2048,3072,-2560,-2048⟩ ⟨-64419618,-4064489,-3723306872,-3575781521,-150655,207549,17969142752373,18038314522634⟩)
                    (.leaf ⟨2048,3072,-2048,-1536⟩ ⟨-60407099,-9559406,-3743173621,-3609399065,-92704,150405,18000063289813,18068363782688⟩))
                  (.scut (-1024)
                    (.leaf ⟨2048,3072,-1536,-1024⟩ ⟨-55833583,-15475712,-3761053161,-3642507986,-49591,108070,18030111152536,18097575190542⟩)
                    (.scut (-512)
                      (.leaf ⟨2048,3072,-1024,-512⟩ ⟨-56640855,-15879666,-3785010440,-3667255099,-62162,121390,18059318976736,18126057995759⟩)
                      (.leaf ⟨2048,3072,-512,0⟩ ⟨-57402823,-16224949,-3808005305,-3690920222,-50213,110166,18087817736399,18153831198807⟩)))))
              (.scut (-2560)
                (.scut (-3584)
                  (.scut (-4096)
                    (.leaf ⟨3072,4096,-4608,-4096⟩ ⟨-76928393,-11728919,-3650685439,-3489809813,-202471,256205,17855710645728,17929881129311⟩)
                    (.leaf ⟨3072,4096,-4096,-3584⟩ ⟨-76089709,-15159179,-3680025640,-3526398320,-170754,225430,17890823435022,17964022345578⟩))
                  (.scut (-3072)
                    (.leaf ⟨3072,4096,-3584,-3072⟩ ⟨-73432590,-20307781,-3705466812,-3563500817,-145526,201103,17924759243697,17996992482822⟩)
                    (.leaf ⟨3072,4096,-3072,-2560⟩ ⟨-82780713,-13336479,-3745253410,-3583161650,-208248,264688,17957431061171,18029086673995⟩)))
                (.scut (-1536)
                  (.scut (-2048)
                    (.leaf ⟨3072,4096,-2560,-2048⟩ ⟨-77592072,-20761744,-3764593572,-3620380857,-123113,180382,17989297939426,18060004778483⟩)
                    (.leaf ⟨3072,4096,-2048,-1536⟩ ⟨-78310162,-22117592,-3790429573,-3648395685,-116181,174246,18020131988016,18090111964859⟩))
                  (.scut (-1024)
                    (.leaf ⟨3072,4096,-1536,-1024⟩ ⟨-73245264,-29085057,-3807413265,-3682741647,-85820,144651,18050170794782,18119305275355⟩)
                    (.scut (-512)
                      (.leaf ⟨3072,4096,-1024,-512⟩ ⟨-74405155,-29667197,-3831706314,-3707471073,-71487,131058,18079363327814,18147777518583⟩)
                      (.leaf ⟨3072,4096,-512,0⟩ ⟨-75501973,-30182045,-3854952404,-3731181891,-65241,125526,18107848590778,18175539561286⟩)))))))
          (.xcut (6144)
            (.xcut (5120)
              (.scut (-2560)
                (.scut (-3584)
                  (.scut (-4096)
                    (.leaf ⟨4096,5120,-4608,-4096⟩ ⟨-95869133,-21496784,-3701248017,-3527211493,-251983,306153,17876705596105,17952691686834⟩)
                    (.leaf ⟨4096,5120,-4096,-3584⟩ ⟨-95344190,-25381217,-3730700560,-3564185948,-280175,335275,17911798115407,17986816640910⟩))
                  (.scut (-3072)
                    (.leaf ⟨4096,5120,-3584,-3072⟩ ⟨-92670774,-31266266,-3755995209,-3601894615,-175029,231018,17945708054629,18019778164993⟩)
                    (.leaf ⟨4096,5120,-3072,-2560⟩ ⟨-103342144,-23648881,-3797273127,-3620489105,-254528,311367,17978342549144,18051877055286⟩)))
                (.scut (-1536)
                  (.scut (-2048)
                    (.leaf ⟨4096,5120,-2560,-2048⟩ ⟨-96962928,-32902855,-3814866570,-3659848763,-157733,215388,18010211022829,18082762673101⟩)
                    (.leaf ⟨4096,5120,-2048,-1536⟩ ⟨-98124601,-34417614,-3841032981,-3687898529,-194830,253269,18041028046053,18112857561435⟩))
                  (.scut (-1024)
                    (.leaf ⟨4096,5120,-1536,-1024⟩ ⟨-91975558,-43039187,-3856450375,-3724150392,-99197,158391,18071060446943,18142029427722⟩)
                    (.scut (-512)
                      (.leaf ⟨4096,5120,-1024,-512⟩ ⟨-93469285,-43827768,-3880979498,-3748959838,-88495,148418,18100236999945,18170491142599⟩)
                      (.leaf ⟨4096,5120,-512,0⟩ ⟨-95175129,-44246824,-3904827768,-3772363027,-91821,152448,18128703404743,18198246768399⟩)))))
              (.scut (-2560)
                (.scut (-3584)
                  (.scut (-4096)
                    (.leaf ⟨5120,6144,-4608,-4096⟩ ⟨-116220355,-31595560,-3754650163,-3565975955,-313790,368410,17898609911435,17976590244857⟩)
                    (.leaf ⟨5120,6144,-4096,-3584⟩ ⟨-111275184,-40683807,-3778278104,-3609273783,-247055,302592,17933746937285,18010633094777⟩))
                  (.scut (-3072)
                    (.leaf ⟨5120,6144,-3584,-3072⟩ ⟨-115839960,-40065257,-3812619420,-3638395206,-240570,296981,17967526272226,18043689755909⟩)
                    (.leaf ⟨5120,6144,-3072,-2560⟩ ⟨-113939888,-45709823,-3836556570,-3674754605,-219614,276864,18000279583570,18075636300881⟩)))
                (.scut (-1536)
                  (.scut (-2048)
                    (.leaf ⟨5120,6144,-2560,-2048⟩ ⟨-118404212,-44770715,-3868749719,-3699906837,-273082,331135,18032026180646,18106612037506⟩)
                    (.leaf ⟨5120,6144,-2048,-1536⟩ ⟨-119119799,-47345488,-3894205483,-3729030704,-219277,278103,18062826945480,18136693079665⟩))
                  (.scut (-1024)
                    (.leaf ⟨5120,6144,-1536,-1024⟩ ⟨-111926695,-57591683,-3908039394,-3767203284,-115645,175215,18092855568756,18165840133613⟩)
                    (.scut (-512)
                      (.leaf ⟨5120,6144,-1024,-512⟩ ⟨-114163470,-58187342,-3933331134,-3791563446,-120041,180328,18122009049181,18194297730507⟩)
                      (.leaf ⟨5120,6144,-512,0⟩ ⟨-114654364,-60343726,-3955396253,-3817041160,-104751,165731,18150490239486,18222012642603⟩))))))
            (.xcut (7168)
              (.scut (-2560)
                (.scut (-3584)
                  (.scut (-4096)
                    (.leaf ⟨6144,7168,-4608,-4096⟩ ⟨-140056881,-40125079,-3813569308,-3603823289,-485003,540088,17921488836983,18001704191765⟩)
                    (.leaf ⟨6144,7168,-4096,-3584⟩ ⟨-138132141,-46992936,-3840997117,-3643819694,-346221,402208,17956547230814,18035786948241⟩))
                  (.scut (-3072)
                    (.leaf ⟨6144,7168,-3584,-3072⟩ ⟨-138770167,-51050863,-3870103619,-3678634273,-301744,358593,17990369801926,18068763856115⟩)
                    (.leaf ⟨6144,7168,-3072,-2560⟩ ⟨-136226146,-58043842,-3892754203,-3716702652,-283563,341237,18023097482527,18100701536728⟩)))
                (.scut (-1536)
                  (.scut (-2048)
                    (.leaf ⟨6144,7168,-2560,-2048⟩ ⟨-141263321,-57195225,-3925625178,-3741567023,-309368,367833,18054824803927,18131663892461⟩)
                    (.leaf ⟨6144,7168,-2048,-1536⟩ ⟨-142211011,-60163732,-3951172752,-3770959684,-251451,310676,18085604570928,18161734984719⟩))
                  (.scut (-1024)
                    (.leaf ⟨6144,7168,-1536,-1024⟩ ⟨-134295172,-71724249,-3963820498,-3810652361,-161045,221002,18115620759771,18190865103076⟩)
                    (.scut (-512)
                      (.leaf ⟨6144,7168,-1024,-512⟩ ⟨-135083778,-74328423,-3987017817,-3837416550,-142897,203560,18144789983930,18219279040483⟩)
                      (.leaf ⟨6144,7168,-512,0⟩ ⟨-137176588,-75414768,-4010906486,-3861358019,-179759,241104,18173237128541,18247001420441⟩)))))
              (.scut (-2560)
                (.scut (-3584)
                  (.scut (-4096)
                    (.leaf ⟨7168,8192,-4608,-4096⟩ ⟨-166811658,-47853762,-3877561290,-3641654229,-564856,620423,17945428114337,18028169787216⟩)
                    (.leaf ⟨7168,8192,-4096,-3584⟩ ⟨-164561886,-55863973,-3904484422,-3682652403,-438774,495228,17980477576254,18062221546797⟩))
                  (.scut (-3072)
                    (.leaf ⟨7168,8192,-3584,-3072⟩ ⟨-160531349,-65356055,-3926077241,-3725436863,-408395,465696,18014263249275,18095197718332⟩)
                    (.leaf ⟨7168,8192,-3072,-2560⟩ ⟨-175001117,-56054306,-3972400293,-3740252359,-583008,641120,18046855436956,18127235362298⟩)))
                (.scut (-1536)
                  (.scut (-2048)
                    (.leaf ⟨7168,8192,-2560,-2048⟩ ⟨-166782561,-69138217,-3987129999,-3783644535,-357658,416549,18078691880665,18158054985112⟩)
                    (.leaf ⟨7168,8192,-2048,-1536⟩ ⟨-175364229,-65110998,-4022365062,-3803706353,-416995,476634,18109341938732,18188223958218⟩))
                  (.scut (-1024)
                    (.leaf ⟨7168,8192,-1536,-1024⟩ ⟨-177091367,-67631592,-4047853678,-3830887647,-398147,458505,18139263738786,18217418276268⟩)
                    (.scut (-512)
                      (.leaf ⟨7168,8192,-1024,-512⟩ ⟨-159465655,-89221028,-4046262922,-3882744628,-248319,309372,18168622574078,18245613922019⟩)
                      (.leaf ⟨7168,8192,-512,0⟩ ⟨-161492760,-90914754,-4069952941,-3907166723,-212775,274499,18197058198112,18273320524098⟩))))))))))
    (.xcut (0)
      (.xcut (-4096)
        (.xcut (-6144)
          (.xcut (-7168)
            (.scut (4096)
              (.scut (2048)
                (.scut (1024)
                  (.scut (512)
                    (.leaf ⟨-8192,-7168,0,512⟩ ⟨78685290,103058886,-3454304353,-3373450546,5995,51842,17949983034401,18004146152873⟩)
                    (.leaf ⟨-8192,-7168,512,1024⟩ ⟨80171470,104758852,-3474331679,-3394093096,8724,49881,17977369195469,18030841481496⟩))
                  (.scut (1536)
                    (.leaf ⟨-8192,-7168,1024,1536⟩ ⟨80062684,107853537,-3495844905,-3412058775,1859,57491,18004238555379,18057041175677⟩)
                    (.leaf ⟨-8192,-7168,1536,2048⟩ ⟨82367044,108329138,-3513283523,-3433036509,5315,54760,18030675473113,18082747561989⟩)))
                (.scut (3072)
                  (.scut (2560)
                    (.leaf ⟨-8192,-7168,2048,2560⟩ ⟨83677337,109611140,-3531488580,-3452234195,458,60325,18056693241910,18107993655543⟩)
                    (.leaf ⟨-8192,-7168,2560,3072⟩ ⟨85015552,110721695,-3548990296,-3471091657,5090,56381,18082311996092,18132766588239⟩))
                  (.scut (3584)
                    (.leaf ⟨-8192,-7168,3072,3584⟩ ⟨86233520,111872814,-3565947154,-3489363145,7467,54675,18107527492131,18157049819802⟩)
                    (.leaf ⟨-8192,-7168,3584,4096⟩ ⟨87391967,113072131,-3582265361,-3507041540,7436,55359,18132328828279,18180826357255⟩))))
              (.scut (6144)
                (.scut (5120)
                  (.scut (4608)
                    (.leaf ⟨-8192,-7168,4096,4608⟩ ⟨88815469,114044863,-3597559714,-3524459130,9079,54353,18156712435353,18204093552261⟩)
                    (.leaf ⟨-8192,-7168,4608,5120⟩ ⟨90206859,115092744,-3612300147,-3541208538,4108,59945,18180682836350,18226893259478⟩))
                  (.scut (5632)
                    (.leaf ⟨-8192,-7168,5120,5632⟩ ⟨92185955,115533486,-3625802989,-3558203158,12602,52056,18204294070713,18249293527850⟩)
                    (.leaf ⟨-8192,-7168,5632,6144⟩ ⟨93491643,116495251,-3639923473,-3573987085,13588,51664,18227605289429,18271433144635⟩)))
                (.scut (7168)
                  (.scut (6656)
                    (.leaf ⟨-8192,-7168,6144,6656⟩ ⟨92970982,118963049,-3657701139,-3585993376,6146,59688,18249463185034,18294694120895⟩)
                    (.leaf ⟨-8192,-7168,6656,7168⟩ ⟨87760351,125700585,-3681889014,-3591752708,-28595,95001,18270989274582,18318094211119⟩))
                  (.scut (7680)
                    (.leaf ⟨-8192,-7168,7168,7680⟩ ⟨81959114,132787609,-3706080072,-3597245384,-77490,144457,18292297734459,18341332187304⟩)
                    (.leaf ⟨-8192,-7168,7680,8192⟩ ⟨75535046,141086758,-3728388819,-3602318017,-201723,269235,18313103673510,18363772488324⟩)))))
            (.scut (4096)
              (.scut (2048)
                (.scut (1024)
                  (.scut (512)
                    (.leaf ⟨-7168,-6144,0,512⟩ ⟨67634253,92897849,-3486117294,-3402923728,5192,52901,17964300274135,18019264344390⟩)
                    (.leaf ⟨-7168,-6144,512,1024⟩ ⟨69087876,94235997,-3506040418,-3423935595,8647,50205,17991682688522,18045945061874⟩))
                  (.scut (1536)
                    (.leaf ⟨-7168,-6144,1024,1536⟩ ⟨68450174,97481664,-3528123593,-3441582085,-1371,60961,18018540642329,18072138476198⟩)
                    (.leaf ⟨-7168,-6144,1536,2048⟩ ⟨70608517,97740630,-3545595785,-3462763565,-6115,66423,18044973227696,18097832138271⟩)))
                (.scut (3072)
                  (.scut (2560)
                    (.leaf ⟨-7168,-6144,2048,2560⟩ ⟨71812931,98780261,-3563823101,-3482163659,-710,61718,18070988254498,18123064518911⟩)
                    (.leaf ⟨-7168,-6144,2560,3072⟩ ⟨72985841,99721621,-3581413543,-3501145138,4005,57684,18096605011674,18147823586314⟩))
                  (.scut (3584)
                    (.leaf ⟨-7168,-6144,3072,3584⟩ ⟨74038576,100716744,-3598459759,-3519528703,5056,57296,18121819940930,18172092079334⟩)
                    (.leaf ⟨-7168,-6144,3584,4096⟩ ⟨75214286,101590359,-3614627534,-3537548372,6491,56508,18146625658198,18195849498537⟩))))
              (.scut (6144)
                (.scut (5120)
                  (.scut (4608)
                    (.leaf ⟨-7168,-6144,4096,4608⟩ ⟨76312544,102592129,-3630218297,-3554850484,-1196,64825,18171008948018,18219102834677⟩)
                    (.leaf ⟨-7168,-6144,4608,5120⟩ ⟨78124976,102934265,-3644289948,-3572440299,8474,55769,18194993412420,18241874828629⟩))
                  (.scut (5632)
                    (.leaf ⟨-7168,-6144,5120,5632⟩ ⟨79524593,103680334,-3658448904,-3588941635,12198,52645,18218602133954,18264264441481⟩)
                    (.leaf ⟨-7168,-6144,5632,6144⟩ ⟨80696532,104511147,-3672628623,-3604820634,12208,53221,18241920733364,18286383903938⟩)))
                (.scut (7168)
                  (.scut (6656)
                    (.leaf ⟨-7168,-6144,6144,6656⟩ ⟨79947239,106951236,-3690623688,-3616755467,3790,62215,18263746445955,18309664632598⟩)
                    (.leaf ⟨-7168,-6144,6656,7168⟩ ⟨74180126,113996628,-3715478586,-3621985398,-34916,101487,18285232274222,18333092848042⟩))
                  (.scut (7680)
                    (.leaf ⟨-7168,-6144,7168,7680⟩ ⟨73473043,115748969,-3732322368,-3634955163,-79793,146919,18306560295161,18356299491820⟩)
                    (.leaf ⟨-7168,-6144,7680,8192⟩ ⟨60693293,130173727,-3763437719,-3631344964,-208513,276178,18327253581385,18378841229736⟩))))))
          (.xcut (-5120)
            (.scut (4096)
              (.scut (2048)
                (.scut (1024)
                  (.scut (512)
                    (.leaf ⟨-6144,-5120,0,512⟩ ⟨56108735,82396231,-3519000283,-3433243562,3457,54896,17979036827866,18034853807055⟩)
                    (.leaf ⟨-6144,-5120,512,1024⟩ ⟨57386408,83510486,-3539003244,-3454441256,6039,53065,18006411554785,18061523502811⟩))
                  (.scut (1536)
                    (.leaf ⟨-6144,-5120,1024,1536⟩ ⟨58460164,84661593,-3558585108,-3474840162,6848,52986,18033282471821,18087685940012⟩)
                    (.leaf ⟨-6144,-5120,1536,2048⟩ ⟨58435389,86736138,-3578901501,-3493414896,-7689,68234,18059690965154,18113386323734⟩)))
                (.scut (3072)
                  (.scut (2560)
                    (.leaf ⟨-6144,-5120,2048,2560⟩ ⟨59469524,87593172,-3597218163,-3512950266,-2090,63327,18085702879475,18138605069940⟩)
                    (.leaf ⟨-6144,-5120,2560,3072⟩ ⟨60473082,88365023,-3614897888,-3532054938,1461,60450,18111317912419,18163349704495⟩))
                  (.scut (3584)
                    (.leaf ⟨-6144,-5120,3072,3584⟩ ⟨59586785,90973806,-3634558042,-3548025629,-6353,68920,18136516614064,18187618864871⟩)
                    (.leaf ⟨-6144,-5120,3584,4096⟩ ⟨62431992,89865570,-3648206970,-3568754466,3830,59377,18161340703627,18211342929200⟩))))
              (.scut (6144)
                (.scut (5120)
                  (.scut (4608)
                    (.leaf ⟨-6144,-5120,4096,4608⟩ ⟨63393151,90704535,-3663854408,-3586180167,-2056,65886,18185727241408,18234578600459⟩)
                    (.leaf ⟨-6144,-5120,4608,5120⟩ ⟨65117405,90846656,-3677920220,-3603946653,7914,56523,18209717508322,18257330908574⟩))
                  (.scut (5632)
                    (.leaf ⟨-6144,-5120,5120,5632⟩ ⟨66390559,91441735,-3692126115,-3620562955,11213,53817,18233332890065,18279700466984⟩)
                    (.leaf ⟨-6144,-5120,5632,6144⟩ ⟨67423587,92143616,-3706368650,-3636532427,10417,55194,18256659526190,18301798925146⟩)))
                (.scut (7168)
                  (.scut (6656)
                    (.leaf ⟨-6144,-5120,6144,6656⟩ ⟨64245799,96752899,-3727742586,-3645233124,-8281,74462,18278432355868,18325119911446⟩)
                    (.leaf ⟨-6144,-5120,6656,7168⟩ ⟨63946320,98079237,-3744653053,-3658543732,-37759,104499,18299936169619,18348517827098⟩))
                  (.scut (7680)
                    (.leaf ⟨-6144,-5120,7168,7680⟩ ⟨56631909,106195760,-3770493859,-3662644717,-110635,177923,18321134512362,18371842188116⟩)
                    (.leaf ⟨-6144,-5120,7680,8192⟩ ⟨45163774,119076339,-3799783499,-3660982496,-216414,284236,18341815483161,18394384868923⟩)))))
            (.scut (4096)
              (.scut (2048)
                (.scut (1024)
                  (.scut (512)
                    (.leaf ⟨-5120,-4096,0,512⟩ ⟨44320470,71289502,-3552694814,-3464786420,3116,55503,17994223158940,18050940133217⟩)
                    (.leaf ⟨-5120,-4096,512,1024⟩ ⟨45202928,72393481,-3573073081,-3485874872,3378,55983,18021586616884,18077602025310⟩))
                  (.scut (1536)
                    (.leaf ⟨-5120,-4096,1024,1536⟩ ⟨46018510,73414319,-3592838325,-3506341684,-3392,63475,18048451046989,18103752593281⟩)
                    (.leaf ⟨-5120,-4096,1536,2048⟩ ⟨45753404,75356607,-3613336001,-3524972571,-9456,70243,18074853737176,18129441092924⟩)))
                (.scut (3072)
                  (.scut (2560)
                    (.leaf ⟨-5120,-4096,2048,2560⟩ ⟨46607252,76036291,-3631750785,-3544634194,-4078,65549,18100862543535,18154645887714⟩)
                    (.leaf ⟨-5120,-4096,2560,3072⟩ ⟨45584067,78491525,-3652166821,-3561214596,-10861,72999,18126460296637,18179391346758⟩))
                  (.scut (3584)
                    (.leaf ⟨-5120,-4096,3072,3584⟩ ⟨48391985,77076474,-3666427345,-3582785374,671,62116,18151695501326,18203608158687⟩)
                    (.leaf ⟨-5120,-4096,3584,4096⟩ ⟨49080946,77808107,-3682964701,-3600815377,-7846,71265,18176501780492,18227334793617⟩))))
              (.scut (6144)
                (.scut (5120)
                  (.scut (4608)
                    (.leaf ⟨-5120,-4096,4096,4608⟩ ⟨49970853,78414620,-3698592919,-3618439708,-3003,67038,18200892664370,18250551459014⟩)
                    (.leaf ⟨-5120,-4096,4608,5120⟩ ⟨51604792,78355275,-3712651894,-3636382874,7233,57403,18224889387413,18273283192328⟩))
                  (.scut (5632)
                    (.leaf ⟨-5120,-4096,5120,5632⟩ ⟨52746001,78801447,-3726907935,-3653109838,9230,55992,18248512139423,18295631769998⟩)
                    (.leaf ⟨-5120,-4096,5632,6144⟩ ⟨53590548,79420767,-3741275829,-3669105974,7688,58108,18271846534175,18317709286160⟩)))
                (.scut (7168)
                  (.scut (6656)
                    (.leaf ⟨-5120,-4096,6144,6656⟩ ⟨50017951,84162525,-3763099430,-3677500329,-13140,79499,18293582266226,18341054553817⟩)
                    (.leaf ⟨-5120,-4096,6656,7168⟩ ⟨49601571,85351488,-3780060436,-3690895048,-39440,106352,18315047703755,18364478352801⟩))
                  (.scut (7680)
                    (.leaf ⟨-5120,-4096,7168,7680⟩ ⟨41624660,93884698,-3806675407,-3694348324,-113928,181383,18336196286811,18387840329378⟩)
                    (.leaf ⟨-5120,-4096,7680,8192⟩ ⟨28834279,107852432,-3837586542,-3691185103,-233990,301972,18356813656013,18410435065200⟩)))))))
        (.xcut (-2048)
          (.xcut (-3072)
            (.scut (4096)
              (.scut (2048)
                (.scut (1024)
                  (.scut (512)
                    (.leaf ⟨-4096,-3072,0,512⟩ ⟨31779537,60009642,-3587884225,-3496998030,-412,59302,18009877843948,18067566279336⟩)
                    (.leaf ⟨-4096,-3072,512,1024⟩ ⟨32484262,60880010,-3608343064,-3518272213,-35,59660,18037234530920,18094215499924⟩))
                  (.scut (1536)
                    (.leaf ⟨-4096,-3072,1024,1536⟩ ⟨33091504,61715235,-3628234992,-3538863612,-4942,65280,18064092888321,18120353425254⟩)
                    (.leaf ⟨-4096,-3072,1536,2048⟩ ⟨32511748,63594380,-3648993284,-3557471079,-11595,72628,18090489150156,18146030325190⟩)))
                (.scut (3072)
                  (.scut (2560)
                    (.leaf ⟨-4096,-3072,2048,2560⟩ ⟨31065025,66212084,-3670523828,-3574240864,-18679,80389,18116477387286,18171238306556⟩)
                    (.leaf ⟨-4096,-3072,2560,3072⟩ ⟨34087294,64273861,-3685036199,-3596936353,-3945,66314,18142112375816,18195929780315⟩))
                  (.scut (3584)
                    (.leaf ⟨-4096,-3072,3072,3584⟩ ⟨34713033,64706989,-3702236065,-3615767439,-3105,66115,18167329187476,18220148855634⟩)
                    (.leaf ⟨-4096,-3072,3584,4096⟩ ⟨35253712,65266406,-3718835076,-3633924395,-9168,72804,18192137981377,18243857454234⟩))))
              (.scut (6144)
                (.scut (5120)
                  (.scut (4608)
                    (.leaf ⟨-4096,-3072,4096,4608⟩ ⟨36635786,65073152,-3733674967,-3652515364,2105,62139,18216545003511,18267043063733⟩)
                    (.leaf ⟨-4096,-3072,4608,5120⟩ ⟨37539839,65448229,-3748572324,-3669788774,4865,59973,18240537155383,18289765008694⟩))
                  (.scut (5632)
                    (.leaf ⟨-4096,-3072,5120,5632⟩ ⟨36884329,67406789,-3765274120,-3684229455,-216,65634,18264154437822,18312105222492⟩)
                    (.leaf ⟨-4096,-3072,5632,6144⟩ ⟨37424988,68055670,-3779935737,-3700082404,-2708,68693,18287496791415,18334161387014⟩)))
                (.scut (7168)
                  (.scut (6656)
                    (.leaf ⟨-4096,-3072,6144,6656⟩ ⟨34196005,72188392,-3801038031,-3709339711,-39143,105684,18309193213725,18357532945640⟩)
                    (.leaf ⟨-4096,-3072,6656,7168⟩ ⟨30883718,76016108,-3822079503,-3718786674,-61520,128608,18330596900611,18381005785535⟩))
                  (.scut (7680)
                    (.leaf ⟨-4096,-3072,7168,7680⟩ ⟨25933854,81273726,-3844200304,-3726858556,-119706,187330,18351726891847,18404374040697⟩)
                    (.leaf ⟨-4096,-3072,7680,8192⟩ ⟨11606679,96540582,-3876997427,-3721927857,-263201,331347,18372274685042,18427026652022⟩)))))
            (.scut (4096)
              (.scut (2048)
                (.scut (1024)
                  (.scut (512)
                    (.leaf ⟨-3072,-2048,0,512⟩ ⟨18732026,48246769,-3624263410,-3530325275,-4556,63723,18026036212146,18084764680390⟩)
                    (.leaf ⟨-3072,-2048,512,1024⟩ ⟨19111553,49024951,-3644986862,-3551601143,-12576,72469,18053385179499,18111401778550⟩))
                  (.scut (1536)
                    (.leaf ⟨-3072,-2048,1024,1536⟩ ⟨19573800,49605516,-3664932458,-3572389908,-6887,67485,18080238028472,18137526124443⟩)
                    (.leaf ⟨-3072,-2048,1536,2048⟩ ⟨16236775,53858764,-3689420935,-3587503922,-28031,89317,18106607745584,18163211191186⟩)))
                (.scut (3072)
                  (.scut (2560)
                    (.leaf ⟨-3072,-2048,2048,2560⟩ ⟨16800225,54098683,-3707916211,-3607532195,-25442,87396,18132611209930,18188386221194⟩)
                    (.leaf ⟨-3072,-2048,2560,3072⟩ ⟨19976327,51653839,-3722061103,-3630805712,-8483,71088,18158249552689,18213057283820⟩))
                  (.scut (3584)
                    (.leaf ⟨-3072,-2048,3072,3584⟩ ⟨20375004,51975534,-3739400038,-3649696292,-16145,79384,18183467109088,18237259178335⟩)
                    (.leaf ⟨-3072,-2048,3584,4096⟩ ⟨20841871,52284018,-3755974731,-3668064959,-10676,74533,18208279575563,18260948306163⟩))))
              (.scut (6144)
                (.scut (5120)
                  (.scut (4608)
                    (.leaf ⟨-3072,-2048,4096,4608⟩ ⟨20180551,53822555,-3773605657,-3684041842,-8576,73035,18232677467018,18284127863723⟩)
                    (.leaf ⟨-3072,-2048,4608,5120⟩ ⟨21006337,53976650,-3788463562,-3701521874,-6339,71384,18256676686242,18306828147569⟩))
                  (.scut (5632)
                    (.leaf ⟨-3072,-2048,5120,5632⟩ ⟨20783324,55214830,-3804307490,-3716978257,-13330,78948,18280297795584,18329150458573⟩)
                    (.leaf ⟨-3072,-2048,5632,6144⟩ ⟨21491080,55418938,-3818587577,-3733361487,-25101,91279,18303657633512,18351175520421⟩)))
                (.scut (7168)
                  (.scut (6656)
                    (.leaf ⟨-3072,-2048,6144,6656⟩ ⟨18539241,59005944,-3839226363,-3743221974,-43225,109953,18325321173132,18374566733483⟩)
                    (.leaf ⟨-3072,-2048,6656,7168⟩ ⟨15032755,62767750,-3860423068,-3752644242,-64572,131841,18346681432851,18398070100592⟩))
                  (.scut (7680)
                    (.leaf ⟨-3072,-2048,7168,7680⟩ ⟨9455957,68400999,-3883224119,-3760157951,-135191,202989,18367756090796,18421481191098⟩)
                    (.leaf ⟨-3072,-2048,7680,8192⟩ ⟨-6613106,85169472,-3918169822,-3753194838,-299815,368128,18388227660755,18444198144493⟩))))))
          (.xcut (-1024)
            (.scut (4096)
              (.scut (2048)
                (.scut (1024)
                  (.scut (512)
                    (.leaf ⟨-2048,-1024,0,512⟩ ⟨4935775,36172631,-3662182858,-3564573779,-21708,81158,18042731306548,18102577117559⟩)
                    (.leaf ⟨-2048,-1024,512,1024⟩ ⟨5181035,36661432,-3682940963,-3586081066,-14991,75158,18070073380793,18129200863504⟩))
                  (.scut (1536)
                    (.leaf ⟨-2048,-1024,1024,1536⟩ ⟨5420785,37058945,-3703021983,-3606984963,-9389,70254,18096920109337,18155311862084⟩)
                    (.leaf ⟨-2048,-1024,1536,2048⟩ ⟨1452701,41554552,-3728195780,-3621649605,-36194,97737,18123280581407,18180987407051⟩)))
                (.scut (3072)
                  (.scut (2560)
                    (.leaf ⟨-2048,-1024,2048,2560⟩ ⟨4905804,38531960,-3742463145,-3646128098,-15279,77483,18149313686713,18206114753225⟩)
                    (.leaf ⟨-2048,-1024,2560,3072⟩ ⟨5054374,38756954,-3760677241,-3665541743,-26789,89636,18174923181782,18230797261074⟩))
                  (.scut (3584)
                    (.leaf ⟨-2048,-1024,3072,3584⟩ ⟨5482219,38706352,-3777847852,-3684797854,-18170,81643,18200144285092,18254978868013⟩)
                    (.leaf ⟨-2048,-1024,3584,4096⟩ ⟨5794685,38840127,-3794482457,-3703292484,-12702,76786,18224960444892,18278648217610⟩))))
              (.scut (6144)
                (.scut (5120)
                  (.scut (4608)
                    (.leaf ⟨-2048,-1024,4096,4608⟩ ⟨4851054,40345278,-3812360396,-3719197615,-13420,78098,18249363232947,18301807413474⟩)
                    (.leaf ⟨-2048,-1024,4608,5120⟩ ⟨4384754,41488350,-3828804276,-3735257033,-21821,87078,18273348993632,18324506298161⟩))
                  (.scut (5632)
                    (.leaf ⟨-2048,-1024,5120,5632⟩ ⟨4770010,41826737,-3843685212,-3751832309,-37215,103038,18296997089923,18346787306163⟩)
                    (.leaf ⟨-2048,-1024,5632,6144⟩ ⟨5534927,41692578,-3857772220,-3768555291,-28784,95160,18320370109556,18368785351833⟩)))
                (.scut (7168)
                  (.scut (6656)
                    (.leaf ⟨-2048,-1024,6144,6656⟩ ⟨2345967,45244937,-3878628284,-3778335842,-46146,113066,18341991817764,18392204941707⟩)
                    (.leaf ⟨-2048,-1024,6656,7168⟩ ⟨-1697579,49280671,-3900318287,-3787392881,-74137,141590,18363301943309,18415745371556⟩))
                  (.scut (7680)
                    (.leaf ⟨-2048,-1024,7168,7680⟩ ⟨-7912882,55298350,-3923858417,-3794286823,-154841,222817,18384316977793,18439203376169⟩)
                    (.leaf ⟨-2048,-1024,7680,8192⟩ ⟨-26735663,74577638,-3962305769,-3783935553,-355043,423528,18404688996005,18462007822083⟩)))))
            (.scut (4096)
              (.scut (2048)
                (.scut (1024)
                  (.scut (512)
                    (.leaf ⟨-1024,0,0,512⟩ ⟨-9461471,23561465,-3701516069,-3600042601,-24964,84703,18060001002760,18121048660779⟩)
                    (.leaf ⟨-1024,0,512,1024⟩ ⟨-9454590,23858523,-3722422140,-3621667466,-18092,78540,18087335231960,18147659581256⟩))
                  (.scut (1536)
                    (.leaf ⟨-1024,0,1024,1536⟩ ⟨-9454619,24084184,-3742653427,-3642670829,-15436,76573,18114175811754,18173756845538⟩)
                    (.leaf ⟨-1024,0,1536,2048⟩ ⟨-10593452,25356096,-3763647639,-3661749998,-24703,86510,18140562465812,18199387083644⟩)))
                (.scut (3072)
                  (.scut (2560)
                    (.leaf ⟨-1024,0,2048,2560⟩ ⟨-10695317,25510251,-3782692452,-3681671988,-41554,104013,18166559282367,18224532283212⟩)
                    (.leaf ⟨-1024,0,2560,3072⟩ ⟨-10563122,25388852,-3800801109,-3701398914,-31739,94833,18192170545736,18249195292093⟩))
                  (.scut (3584)
                    (.leaf ⟨-1024,0,3072,3584⟩ ⟨-10503192,25358266,-3818310859,-3720511405,-24511,88224,18217390731687,18273360765906⟩)
                    (.leaf ⟨-1024,0,3584,4096⟩ ⟨-10462919,25430663,-3835154143,-3738981320,-22885,87200,18242209251929,18297011352676⟩))))
              (.scut (6144)
                (.scut (5120)
                  (.scut (4608)
                    (.leaf ⟨-1024,0,4096,4608⟩ ⟨-12547410,27756751,-3854423516,-3753668303,-32329,97231,18266601463033,18320165398020⟩)
                    (.leaf ⟨-1024,0,4608,5120⟩ ⟨-12086606,27665652,-3869493916,-3771264411,-30899,96373,18290616581064,18342819805220⟩))
                  (.scut (5632)
                    (.leaf ⟨-1024,0,5120,5632⟩ ⟨-11221535,27228985,-3883582425,-3788785719,-36171,102204,18314285705333,18365065220650⟩)
                    (.leaf ⟨-1024,0,5632,6144⟩ ⟨-11005698,27359313,-3898270655,-3805051673,-31441,98021,18337665645962,18387042273615⟩)))
                (.scut (7168)
                  (.scut (6656)
                    (.leaf ⟨-1024,0,6144,6656⟩ ⟨-14686268,31128245,-3919623050,-3814470574,-52725,119841,18359239633022,18410495923367⟩)
                    (.leaf ⟨-1024,0,6656,7168⟩ ⟨-19324847,35492888,-3941879345,-3823086354,-87553,155195,18380495588879,18434077197812⟩))
                  (.scut (7680)
                    (.leaf ⟨-1024,0,7168,7680⟩ ⟨-26746170,42459665,-3966834130,-3828681892,-184941,253100,18401436942555,18457596010277⟩)
                    (.leaf ⟨-1024,0,7680,8192⟩ ⟨-48572972,64497396,-4009002719,-3814719855,-540818,609479,18421711609857,18480485591355⟩))))))))
      (.xcut (4096)
        (.xcut (2048)
          (.xcut (1024)
            (.scut (4096)
              (.scut (2048)
                (.scut (1024)
                  (.scut (512)
                    (.leaf ⟨0,1024,0,512⟩ ⟨-24680460,10547294,-3742502043,-3636684106,-29006,89042,18077885421646,18140231459448⟩)
                    (.leaf ⟨0,1024,512,1024⟩ ⟨-24959897,10693853,-3763581858,-3658399870,-24287,85023,18105211447930,18166829457085⟩))
                  (.scut (1536)
                    (.leaf ⟨0,1024,1024,1536⟩ ⟨-25346858,10888516,-3784106930,-3679358033,-24883,86299,18132043750954,18192914699289⟩)
                    (.leaf ⟨0,1024,1536,2048⟩ ⟨-30045942,15320326,-3809878176,-3693893670,-54110,116188,18158396756605,18218559056555⟩)))
                (.scut (3072)
                  (.scut (2560)
                    (.leaf ⟨0,1024,2048,2560⟩ ⟨-30373104,15315996,-3829031087,-3713926859,-69701,132423,18184392401215,18243686630947⟩)
                    (.leaf ⟨0,1024,2560,3072⟩ ⟨-30253799,14839511,-3846990408,-3734009044,-55630,118979,18210005382631,18268329832855⟩))
                  (.scut (3584)
                    (.leaf ⟨0,1024,3072,3584⟩ ⟨-30289589,14551855,-3864513041,-3753302062,-49412,113370,18235228362636,18292475129673⟩)
                    (.leaf ⟨0,1024,3584,4096⟩ ⟨-29669277,13706038,-3880506153,-3772803867,-42419,106972,18260062615992,18316093287062⟩))))
              (.scut (6144)
                (.scut (5120)
                  (.scut (4608)
                    (.leaf ⟨0,1024,4096,4608⟩ ⟨-29983923,13938069,-3897134938,-3790302245,-45817,110950,18284473719699,18339212398258⟩)
                    (.leaf ⟨0,1024,4608,5120⟩ ⟨-29217981,13230723,-3911650182,-3808614155,-53195,118892,18308511630319,18361828621877⟩))
                  (.scut (5632)
                    (.leaf ⟨0,1024,5120,5632⟩ ⟨-28449654,12591768,-3925720763,-3826304281,-40012,106260,18332188469155,18384051503479⟩)
                    (.leaf ⟨0,1024,5632,6144⟩ ⟨-28402281,12602411,-3940461377,-3842659172,-36232,103020,18355583217767,18405999448600⟩)))
                (.scut (7168)
                  (.scut (6656)
                    (.leaf ⟨0,1024,6144,6656⟩ ⟨-32749548,16759710,-3962441571,-3851581783,-64448,131765,18377105004133,18429491395344⟩)
                    (.leaf ⟨0,1024,6656,7168⟩ ⟨-36181138,19648138,-3982463431,-3862553736,-112314,180150,18398290148200,18453129990031⟩))
                  (.scut (7680)
                    (.leaf ⟨0,1024,7168,7680⟩ ⟨-46937506,29690216,-4012037088,-3863643019,-294871,363218,18419165568512,18476701649719⟩)
                    (.leaf ⟨0,1024,7680,8192⟩ ⟨-71768320,54483723,-4058217750,-3845775823,-588735,657577,18439322784221,18499696272410⟩)))))
            (.scut (4096)
              (.scut (2048)
                (.scut (1024)
                  (.scut (512)
                    (.leaf ⟨1024,2048,0,512⟩ ⟨-40937410,-2750440,-3785320922,-3674531155,-35015,95357,18096429544762,18160183577082⟩)
                    (.leaf ⟨1024,2048,512,1024⟩ ⟨-41502531,-2761950,-3806609252,-3696301756,-34594,95625,18123746996671,18186768555353⟩))
                  (.scut (1536)
                    (.leaf ⟨1024,2048,1024,1536⟩ ⟨-41488276,-3392939,-3826438233,-3718203017,-28377,90080,18150585761189,18212826598907⟩)
                    (.leaf ⟨1024,2048,1536,2048⟩ ⟨-48071464,2516525,-3854533866,-3730645902,-96354,158709,18176913010697,18238476767039⟩)))
                (.scut (3072)
                  (.scut (2560)
                    (.leaf ⟨1024,2048,2048,2560⟩ ⟨-48187170,1911233,-3873278606,-3751304440,-79213,142203,18202910329651,18263583484067⟩)
                    (.leaf ⟨1024,2048,2560,3072⟩ ⟨-48194224,1187769,-3891246036,-3771582080,-66647,130256,18228525236913,18288206307102⟩))
                  (.scut (3584)
                    (.leaf ⟨1024,2048,3072,3584⟩ ⟨-48370721,683019,-3908799431,-3791035147,-63770,127981,18253752205900,18312329877361⟩)
                    (.leaf ⟨1024,2048,3584,4096⟩ ⟨-48288212,32137,-3925365851,-3810142589,-60753,125551,18278586332118,18335931134958⟩))))
              (.scut (6144)
                (.scut (5120)
                  (.scut (4608)
                    (.leaf ⟨1024,2048,4096,4608⟩ ⟨-47929331,-737988,-3940941236,-3828862303,-74367,139736,18303025777981,18359005579192⟩)
                    (.leaf ⟨1024,2048,4608,5120⟩ ⟨-47374402,-1549553,-3955668857,-3847119422,-58748,124674,18327066449551,18381603365907⟩))
                  (.scut (5632)
                    (.leaf ⟨1024,2048,5120,5632⟩ ⟨-46689841,-2407650,-3969715325,-3864981391,-45395,111864,18350758048302,18403796426411⟩)
                    (.leaf ⟨1024,2048,5632,6144⟩ ⟨-46884649,-2446550,-3984548458,-3881381628,-46341,113342,18374168803298,18425713793894⟩)))
                (.scut (7168)
                  (.scut (6656)
                    (.leaf ⟨1024,2048,6144,6656⟩ ⟨-48540642,-1262219,-4002395634,-3894565180,-68922,136445,18395654507927,18449227713888⟩)
                    (.leaf ⟨1024,2048,6656,7168⟩ ⟨-56178763,5560448,-4028197360,-3899875033,-191936,259972,18416750544343,18472941688479⟩))
                  (.scut (7680)
                    (.leaf ⟨1024,2048,7168,7680⟩ ⟨-76504742,24909548,-4071431000,-3887412818,-363272,431811,18437479658668,18496646371701⟩)
                    (.leaf ⟨1024,2048,7680,8192⟩ ⟨-90236417,38352991,-4101988530,-3885271659,-558695,627723,18457693975135,18519571324185⟩))))))
          (.xcut (3072)
            (.scut (4096)
              (.scut (2048)
                (.scut (1024)
                  (.scut (512)
                    (.leaf ⟨2048,3072,0,512⟩ ⟨-58205958,-16466520,-3830201819,-3713592676,-47805,108459,18115683439736,18180970508158⟩)
                    (.leaf ⟨2048,3072,512,1024⟩ ⟨-58426915,-17273129,-3850865142,-3736249872,-41033,102369,18143004203662,18207530098774⟩))
                  (.scut (1536)
                    (.leaf ⟨2048,3072,1024,1536⟩ ⟨-59127852,-17620082,-3871434775,-3757655405,-59289,121286,18169829315303,18233580599074⟩)
                    (.leaf ⟨2048,3072,1536,2048⟩ ⟨-66877247,-10957156,-3900964903,-3768893059,-109436,172076,18196140722968,18259226234429⟩)))
                (.scut (3072)
                  (.scut (2560)
                    (.leaf ⟨2048,3072,2048,2560⟩ ⟨-67097731,-11853054,-3919684703,-3789791046,-91593,154860,18222138556910,18284312839320⟩)
                    (.leaf ⟨2048,3072,2560,3072⟩ ⟨-67182795,-12877355,-3937585987,-3810335506,-84570,148447,18247756995833,18308913304412⟩))
                  (.scut (3584)
                    (.leaf ⟨2048,3072,3072,3584⟩ ⟨-67740800,-13363542,-3955491744,-3829623895,-84503,148974,18272984918135,18333017826820⟩)
                    (.leaf ⟨2048,3072,3584,4096⟩ ⟨-67173676,-14846721,-3971256214,-3849708933,-98831,163880,18297843938028,18356576835903⟩))))
              (.scut (6144)
                (.scut (5120)
                  (.scut (4608)
                    (.leaf ⟨2048,3072,4096,4608⟩ ⟨-67101014,-15663744,-3987061766,-3868362937,-82363,147976,18322283398249,18379634624833⟩)
                    (.leaf ⟨2048,3072,4608,5120⟩ ⟨-66621531,-16719291,-4001739627,-3886823790,-65460,131622,18346337867168,18402202649629⟩))
                  (.scut (5632)
                    (.leaf ⟨2048,3072,5120,5632⟩ ⟨-65567583,-18253587,-4015130265,-3905485514,-53756,120453,18370053550583,18424356280661⟩)
                    (.leaf ⟨2048,3072,5632,6144⟩ ⟨-65877622,-18472637,-4029965025,-3922018046,-55209,122431,18393483238020,18446239909177⟩)))
                (.scut (7168)
                  (.scut (6656)
                    (.leaf ⟨2048,3072,6144,6656⟩ ⟨-74421389,-10685592,-4057394402,-3925743079,-121636,189372,18414839730265,18469868699671⟩)
                    (.leaf ⟨2048,3072,6656,7168⟩ ⟨-80065082,-6132752,-4080612363,-3933749968,-203710,271952,18435929147507,18493575368367⟩))
                  (.scut (7680)
                    (.leaf ⟨2048,3072,7168,7680⟩ ⟨-97446885,10006738,-4119289338,-3925948158,-354720,423458,18456612460978,18517312381575⟩)
                    (.leaf ⟨2048,3072,7680,8192⟩ ⟨-115876341,27894395,-4155607552,-3918144532,-626033,695252,18476653962477,18540397386691⟩)))))
            (.scut (4096)
              (.scut (2048)
                (.scut (1024)
                  (.scut (512)
                    (.leaf ⟨3072,4096,0,512⟩ ⟨-76849902,-30359169,-3877682924,-3753597690,-68761,129738,18135698708515,18202670865854⟩)
                    (.leaf ⟨3072,4096,512,1024⟩ ⟨-77006892,-31688103,-3898050654,-3776809711,-83452,145100,18163019696704,18229207645898⟩))
                  (.scut (1536)
                    (.leaf ⟨3072,4096,1024,1536⟩ ⟨-77709429,-32471555,-3918493474,-3798584316,-67601,129901,18189841685035,18255239598834⟩)
                    (.leaf ⟨3072,4096,1536,2048⟩ ⟨-86906774,-24779893,-3949785187,-3808286640,-124204,187138,18216134809197,18280882681827⟩)))
                (.scut (3072)
                  (.scut (2560)
                    (.leaf ⟨3072,4096,2048,2560⟩ ⟨-87175065,-26029431,-3968385433,-3829515440,-114731,178283,18242135030579,18305946893575⟩)
                    (.leaf ⟨3072,4096,2560,3072⟩ ⟨-87441820,-27256518,-3986363494,-3850180218,-108614,172767,18267755970415,18330525618389⟩))
                  (.scut (3584)
                    (.leaf ⟨3072,4096,3072,3584⟩ ⟨-89381206,-26729541,-4005901589,-3868020206,-160236,224974,18292975308923,18354620271161⟩)
                    (.leaf ⟨3072,4096,3584,4096⟩ ⟨-87437529,-29941865,-4019720350,-3890222653,-110191,175499,18317861538572,18378134379361⟩))))
              (.scut (6144)
                (.scut (5120)
                  (.scut (4608)
                    (.leaf ⟨3072,4096,4096,4608⟩ ⟨-86927885,-31533553,-4034780043,-3909782834,-86936,152799,18342321375032,18401154824612⟩)
                    (.leaf ⟨3072,4096,4608,5120⟩ ⟨-86525809,-32835390,-4049394389,-3928456924,-77013,143418,18366391750701,18423690690940⟩))
                  (.scut (5632)
                    (.leaf ⟨3072,4096,5120,5632⟩ ⟨-85985654,-34166680,-4063323638,-3946719557,-69402,136334,18390119148429,18445817004910⟩)
                    (.leaf ⟨3072,4096,5632,6144⟩ ⟨-86703048,-34277412,-4078550524,-3962989204,-74080,141529,18413565031236,18467669363253⟩)))
                (.scut (7168)
                  (.scut (6656)
                    (.leaf ⟨3072,4096,6144,6656⟩ ⟨-97050825,-24974802,-4108229730,-3964583181,-192533,260490,18434844307722,18491360802746⟩)
                    (.leaf ⟨3072,4096,6656,7168⟩ ⟨-99542652,-23852301,-4126372171,-3977773591,-228272,296727,18455859252152,18515127794931⟩))
                  (.scut (7680)
                    (.leaf ⟨3072,4096,7168,7680⟩ ⟨-122305279,-2600232,-4172817457,-3962301740,-397693,466636,18476445695301,18538948021308⟩)
                    (.leaf ⟨3072,4096,7680,8192⟩ ⟨-164958497,39254993,-4243197799,-3920528837,-865919,935337,18496165105057,18562342182915⟩)))))))
        (.xcut (6144)
          (.xcut (5120)
            (.scut (4096)
              (.scut (2048)
                (.scut (1024)
                  (.scut (512)
                    (.leaf ⟨4096,5120,0,512⟩ ⟨-95295987,-46139603,-3925764669,-3796847114,-77055,138364,18156571524739,18225335920431⟩)
                    (.leaf ⟨4096,5120,512,1024⟩ ⟨-96628360,-46759182,-3947500048,-3818947654,-95611,157581,18183867335547,18251874750334⟩))
                  (.scut (1536)
                    (.leaf ⟨4096,5120,1024,1536⟩ ⟨-97517739,-47801039,-3968011530,-3840892456,-78312,140924,18210684838876,18277889010559⟩)
                    (.leaf ⟨4096,5120,1536,2048⟩ ⟨-107418701,-39831666,-4000053402,-3850067222,-144683,207920,18236973020134,18303515757467⟩)))
                (.scut (3072)
                  (.scut (2560)
                    (.leaf ⟨4096,5120,2048,2560⟩ ⟨-109505223,-39670614,-4020895101,-3869261774,-154230,218075,18262949051313,18328583697064⟩)
                    (.leaf ⟨4096,5120,2560,3072⟩ ⟨-111553432,-39506507,-4041011455,-3887981079,-218732,283169,18288554851253,18353157921562⟩))
                  (.scut (3584)
                    (.leaf ⟨4096,5120,3072,3584⟩ ⟨-108039304,-44806627,-4053226735,-3913323282,-138251,203265,18313865443669,18377142483174⟩)
                    (.leaf ⟨4096,5120,3584,4096⟩ ⟨-108445994,-46026170,-4069967400,-3932770797,-117552,183128,18338723106145,18400667114191⟩))))
              (.scut (6144)
                (.scut (5120)
                  (.scut (4608)
                    (.leaf ⟨4096,5120,4096,4608⟩ ⟨-108586542,-47309995,-4085723413,-3951790101,-107578,173700,18363188574396,18423664643359⟩)
                    (.leaf ⟨4096,5120,4608,5120⟩ ⟨-108242200,-48882097,-4100251098,-3970695520,-98741,165396,18387276712465,18446166191633⟩))
                  (.scut (5632)
                    (.leaf ⟨4096,5120,5120,5632⟩ ⟨-108015416,-50214775,-4114442836,-3988829923,-93451,160626,18411021087692,18468259626954⟩)
                    (.leaf ⟨4096,5120,5632,6144⟩ ⟨-109245149,-50115916,-4130158088,-4004735075,-126122,193806,18434488428894,18490075231279⟩)))
                (.scut (7168)
                  (.scut (6656)
                    (.leaf ⟨4096,5120,6144,6656⟩ ⟨-118915885,-41782142,-4158929930,-4007349418,-190769,258953,18455724451325,18513795111037⟩)
                    (.leaf ⟨4096,5120,6656,7168⟩ ⟨-123824474,-38524391,-4179940251,-4017773852,-263559,332234,18476616553575,18537670578023⟩))
                  (.scut (7680)
                    (.leaf ⟨4096,5120,7168,7680⟩ ⟨-149660977,-14469430,-4230355620,-3998423808,-480763,549918,18497088460113,18561591476352⟩)
                    (.scut (7936)
                      (.leaf ⟨4096,5120,7680,7936⟩ ⟨-107629134,-57449382,-4182169979,-4068556985,-27367,96874,18518947534985,18572272939743⟩)
                      (.leaf ⟨4096,5120,7936,8192⟩ ⟨-109707721,-55419779,-4191726115,-4072058873,-42447,112184,18528745247369,18583382478716⟩))))))
            (.scut (4096)
              (.scut (2048)
                (.scut (1024)
                  (.scut (512)
                    (.leaf ⟨5120,6144,0,512⟩ ⟨-116327590,-61181242,-3978124651,-3840004926,-130952,192603,18178326652681,18249108764543⟩)
                    (.leaf ⟨5120,6144,512,1024⟩ ⟨-118854764,-61079969,-4001343662,-3860874122,-124558,186861,18205600355979,18275646014364⟩))
                  (.scut (1536)
                    (.leaf ⟨5120,6144,1024,1536⟩ ⟨-118807288,-63511299,-4020382488,-3884526213,-100795,163730,18232429460064,18301625975812⟩)
                    (.leaf ⟨5120,6144,1536,2048⟩ ⟨-124988121,-59694793,-4047307467,-3899035856,-126417,189967,18258781233779,18327167344998⟩)))
                (.scut (3072)
                  (.scut (2560)
                    (.leaf ⟨5120,6144,2048,2560⟩ ⟨-127500926,-59521475,-4068520390,-3918061541,-141042,205191,18284756061560,18352215593574⟩)
                    (.leaf ⟨5120,6144,2560,3072⟩ ⟨-127406068,-61896600,-4085674658,-3939930583,-147139,211870,18310405498365,18376726126269⟩))
                  (.scut (3584)
                    (.leaf ⟨5120,6144,3072,3584⟩ ⟨-131068835,-60398866,-4107203055,-3956133614,-156862,222161,18335613170953,18400794370486⟩)
                    (.leaf ⟨5120,6144,3584,4096⟩ ⟨-131637898,-61818671,-4123975295,-3975710868,-145190,211042,18360482364516,18424289056827⟩))))
              (.scut (6144)
                (.scut (5120)
                  (.scut (4608)
                    (.leaf ⟨5120,6144,4096,4608⟩ ⟨-131866331,-63361637,-4139674359,-3994936788,-138126,204516,18384963756970,18447253058642⟩)
                    (.leaf ⟨5120,6144,4608,5120⟩ ⟨-131903818,-64884233,-4154545695,-4013637239,-132558,199473,18409066652573,18469722978349⟩))
                  (.scut (5632)
                    (.leaf ⟨5120,6144,5120,5632⟩ ⟨-132074830,-66137882,-4169063571,-4031573652,-158324,225750,18432834329051,18491776946977⟩)
                    (.leaf ⟨5120,6144,5632,6144⟩ ⟨-131784646,-67865333,-4182686993,-4049688089,-127677,195604,18456355949666,18513522705184⟩)))
                (.scut (7168)
                  (.scut (6656)
                    (.leaf ⟨5120,6144,6144,6656⟩ ⟨-138747264,-62534792,-4207608714,-4056258853,-169474,237893,18477562072182,18537257439302⟩)
                    (.leaf ⟨5120,6144,6656,7168⟩ ⟨-150311429,-52905974,-4237187728,-4058209469,-329924,398826,18498267360853,18561305165186⟩))
                  (.scut (7680)
                    (.leaf ⟨5120,6144,7168,7680⟩ ⟨-188792859,-16479727,-4304176699,-4022370359,-695443,764818,18518464787747,18585486491961⟩)
                    (.scut (7936)
                      (.leaf ⟨5120,6144,7680,7936⟩ ⟨-130777327,-75640592,-4235112508,-4113441604,-46157,115880,18540533597319,18595948166179⟩)
                      (.leaf ⟨5120,6144,7936,8192⟩ ⟨-133260769,-73333141,-4245195834,-4116456668,-90812,160760,18550283352917,18607099317152⟩)))))))
          (.xcut (7168)
            (.scut (4608)
              (.scut (2048)
                (.scut (1024)
                  (.scut (512)
                    (.leaf ⟨6144,7168,0,512⟩ ⟨-138848848,-76759147,-4033507967,-3884715348,-153672,215678,18201064802163,18274080905413⟩)
                    (.leaf ⟨6144,7168,512,1024⟩ ⟨-141735508,-76780508,-4056963170,-3905595775,-157210,219856,18228326130998,18300606265094⟩))
                  (.scut (1536)
                    (.leaf ⟨6144,7168,1024,1536⟩ ⟨-149256998,-72103055,-4086129313,-3919349910,-187539,250807,18255094351205,18326623858455⟩)
                    (.leaf ⟨6144,7168,1536,2048⟩ ⟨-152036401,-72127733,-4108108173,-3939018049,-202997,266870,18281457024466,18352132038429⟩)))
                (.scut (3072)
                  (.scut (2560)
                    (.leaf ⟨6144,7168,2048,2560⟩ ⟨-155623951,-71300157,-4130576507,-3956984675,-259926,324388,18307433902922,18377156847768⟩)
                    (.leaf ⟨6144,7168,2560,3072⟩ ⟨-153046099,-76560424,-4144254191,-3982511672,-184970,250005,18333116538382,18401613681131⟩))
                  (.scut (3584)
                    (.leaf ⟨6144,7168,3072,3584⟩ ⟨-156129655,-76026500,-4164808524,-3999856262,-194873,260468,18358344917178,18425641611893⟩)
                    (.scut (4096)
                      (.leaf ⟨6144,7168,3584,4096⟩ ⟨-156817186,-77695590,-4181552845,-4019616055,-188332,254470,18383227971479,18449103671197⟩)
                      (.leaf ⟨6144,7168,4096,4608⟩ ⟨-155761419,-80874457,-4195361889,-4040874702,-167896,234564,18407748744815,18472010324703⟩)))))
              (.scut (6656)
                (.scut (5632)
                  (.scut (5120)
                    (.leaf ⟨6144,7168,4608,5120⟩ ⟨-156362199,-82170423,-4210758359,-4059181681,-200157,267341,18431872461434,18494442262755⟩)
                    (.leaf ⟨6144,7168,5120,5632⟩ ⟨-155072745,-85207269,-4223286888,-4079228346,-151988,219675,18455691985690,18516427938786⟩))
                  (.scut (6144)
                    (.leaf ⟨6144,7168,5632,6144⟩ ⟨-155662804,-86364489,-4237828056,-4096535032,-138707,206887,18479223648708,18538147851787⟩)
                    (.leaf ⟨6144,7168,6144,6656⟩ ⟨-166447363,-77510352,-4267725408,-4098228595,-227819,296482,18500299451955,18561997619900⟩)))
                (.scut (7424)
                  (.scut (7168)
                    (.leaf ⟨6144,7168,6656,7168⟩ ⟨-183437870,-62742542,-4305674904,-4091895304,-395678,464817,18520928859743,18586106445776⟩)
                    (.leaf ⟨6144,7168,7168,7424⟩ ⟨-151056128,-96893235,-4270298635,-4150798592,-65164,134653,18542923115899,18597453239915⟩))
                  (.scut (7680)
                    (.leaf ⟨6144,7168,7424,7680⟩ ⟨-153818150,-95215233,-4281522414,-4154837706,-81717,151436,18553095203940,18609253940759⟩)
                    (.scut (7936)
                      (.leaf ⟨6144,7168,7680,7936⟩ ⟨-155690104,-94165963,-4291255558,-4159600753,-91209,161154,18563095751300,18620824399010⟩)
                      (.leaf ⟨6144,7168,7936,8192⟩ ⟨-158487470,-91672763,-4301834804,-4162156329,-112903,183070,18572790750847,18632023894336⟩))))))
            (.scut (4608)
              (.scut (2048)
                (.scut (1024)
                  (.scut (512)
                    (.leaf ⟨7168,8192,0,512⟩ ⟨-163563564,-92375554,-4092858683,-3930480721,-195374,257747,18224873372831,18300386467014⟩)
                    (.leaf ⟨7168,8192,512,1024⟩ ⟨-167118369,-92219293,-4116970027,-3950946352,-214677,277680,18252121092958,18326900568469⟩))
                  (.scut (1536)
                    (.leaf ⟨7168,8192,1024,1536⟩ ⟨-181283434,-81366215,-4154739531,-3956320019,-317215,380829,18278801267465,18352982399379⟩)
                    (.leaf ⟨7168,8192,1536,2048⟩ ⟨-178183561,-87717098,-4168791963,-3984120129,-297585,361794,18305268709656,18378363012369⟩)))
                (.scut (3072)
                  (.scut (2560)
                    (.leaf ⟨7168,8192,2048,2560⟩ ⟨-183155735,-85931980,-4192875514,-4000660670,-302129,366917,18331216887554,18403394651486⟩)
                    (.leaf ⟨7168,8192,2560,3072⟩ ⟨-183412850,-88765512,-4210110156,-4022804578,-272226,337578,18356867421282,18427862661612⟩))
                  (.scut (3584)
                    (.leaf ⟨7168,8192,3072,3584⟩ ⟨-184152018,-90966102,-4227357947,-4043615290,-261704,327605,18382144432375,18451821898144⟩)
                    (.scut (4096)
                      (.leaf ⟨7168,8192,3584,4096⟩ ⟨-182895569,-94952019,-4241335866,-4066288047,-234371,300806,18407074799600,18475217494577⟩)
                      (.leaf ⟨7168,8192,4096,4608⟩ ⟨-184516111,-95810976,-4258462370,-4084363780,-282861,349817,18431583934106,18498117503714⟩)))))
              (.scut (6656)
                (.scut (5632)
                  (.scut (5120)
                    (.leaf ⟨7168,8192,4608,5120⟩ ⟨-181872079,-100692677,-4269443799,-4107209055,-210110,277572,18455777079925,18520462528575⟩)
                    (.leaf ⟨7168,8192,5120,5632⟩ ⟨-182926356,-101712404,-4284910206,-4124430163,-193021,260979,18479591052421,18542437025277⟩))
                  (.scut (6144)
                    (.leaf ⟨7168,8192,5632,6144⟩ ⟨-183783217,-102916328,-4299619716,-4141669641,-190121,258563,18503153515335,18564110075997⟩)
                    (.leaf ⟨7168,8192,6144,6656⟩ ⟨-205132563,-83798869,-4343466145,-4129503391,-394593,463510,18523986217899,18588187460854⟩)))
                (.scut (7424)
                  (.scut (7168)
                    (.leaf ⟨7168,8192,6656,7168⟩ ⟨-231296967,-60147198,-4393055279,-4111607361,-844571,913956,18544405285097,18612491644924⟩)
                    (.leaf ⟨7168,8192,7168,7424⟩ ⟨-176832762,-116590367,-4328729217,-4199510783,-82116,151845,18566668130385,18623559006255⟩))
                  (.scut (7680)
                    (.leaf ⟨7168,8192,7424,7680⟩ ⟨-180199988,-114443360,-4340703259,-4202830730,-103200,173155,18576781393372,18635411528958⟩)
                    (.scut (7936)
                      (.leaf ⟨7168,8192,7680,7936⟩ ⟨-182624365,-112974548,-4351107751,-4206952906,-117420,187598,18586721397396,18647035753314⟩)
                      (.leaf ⟨7168,8192,7936,8192⟩ ⟨-186293992,-109738296,-4362825265,-4208401961,-148383,218779,18596348619579,18658296512877⟩)))))))))))

theorem Bbody_ok : Bbody.check true .body (root true .body) = true := by
  decide +kernel

-- 32 terminal boxes
def Blow : Tree :=
  (.scut (0)
    (.scut (-4096)
      (.scut (-6144)
        (.scut (-7168)
          (.scut (-7680)
            (.leaf ⟨8192,8192,-8192,-7680⟩ ⟨-125873372,-46186017,-3551527492,-3373844181,-423401,471280,17668827125554,17738792416758⟩)
            (.leaf ⟨8192,8192,-7680,-7168⟩ ⟨-112312031,-71315689,-3583655352,-3461830197,-147155,196451,17721856865545,17787933605369⟩))
          (.scut (-6656)
            (.leaf ⟨8192,8192,-7168,-6656⟩ ⟨-114475578,-79562615,-3631746890,-3521732269,-98982,149571,17770547211116,17833698223619⟩)
            (.leaf ⟨8192,8192,-6656,-6144⟩ ⟨-117042660,-86289562,-3676315857,-3574945337,-81402,133179,17815726711993,17876534539206⟩)))
        (.scut (-5120)
          (.scut (-5632)
            (.leaf ⟨8192,8192,-6144,-5632⟩ ⟨-120059968,-91608765,-3718194523,-3622431760,-48932,101813,17857996626495,17916975484931⟩)
            (.leaf ⟨8192,8192,-5632,-5120⟩ ⟨-122806678,-96435893,-3757031629,-3666091782,-31860,85775,17897895183231,17955431006686⟩))
          (.scut (-4608)
            (.leaf ⟨8192,8192,-5120,-4608⟩ ⟨-126358202,-99874000,-3794649762,-3705347308,-37550,92440,17935830221219,17992244276948⟩)
            (.leaf ⟨8192,8192,-4608,-4096⟩ ⟨-128755549,-104017224,-3828854535,-3743330389,-15092,70906,17972161211109,18027622540413⟩))))
      (.scut (-2048)
        (.scut (-3072)
          (.scut (-3584)
            (.leaf ⟨8192,8192,-4096,-3584⟩ ⟨-130898839,-108049792,-3861038061,-3779315823,-642,57335,18007121608091,18061742928305⟩)
            (.leaf ⟨8192,8192,-3584,-3072⟩ ⟨-134157518,-110641647,-3893152342,-3811805735,-933,58467,18040858401728,18094748729180⟩))
          (.scut (-2560)
            (.leaf ⟨8192,8192,-3072,-2560⟩ ⟨-136499382,-113833011,-3922647316,-3843657612,3114,55224,18073534820375,18126683961661⟩)
            (.leaf ⟨8192,8192,-2560,-2048⟩ ⟨-140411247,-115130131,-3953080967,-3871537417,2162,56948,18105191524658,18157666147225⟩)))
        (.scut (-1024)
          (.scut (-1536)
            (.leaf ⟨8192,8192,-2048,-1536⟩ ⟨-142947876,-117471888,-3980420212,-3899671457,3062,56789,18135918117076,18187742321083⟩)
            (.leaf ⟨8192,8192,-1536,-1024⟩ ⟨-144030984,-120942470,-4004695056,-3928229151,8970,51595,18165813948322,18216947183512⟩))
          (.scut (-512)
            (.leaf ⟨8192,8192,-1024,-512⟩ ⟨-145918894,-123307854,-4029035357,-3954305181,10108,51145,18194937993986,18245362988108⟩)
            (.leaf ⟨8192,8192,-512,0⟩ ⟨-147937256,-125284933,-4052641662,-3978949540,13088,48830,18223359793499,18273069483386⟩)))))
    (.scut (4096)
      (.scut (2048)
        (.scut (1024)
          (.scut (512)
            (.leaf ⟨8192,8192,0,512⟩ ⟨-149931685,-127083085,-4075403891,-4002534952,13345,49217,18251163530326,18300133596907⟩)
            (.leaf ⟨8192,8192,512,1024⟩ ⟨-151824249,-128837533,-4097291831,-4025341901,13105,50081,18278426373152,18326619895728⟩))
          (.scut (1536)
            (.leaf ⟨8192,8192,1024,1536⟩ ⟨-153820955,-130389740,-4118637262,-4047248175,5445,58347,18305212773070,18352583367531⟩)
            (.leaf ⟨8192,8192,1536,2048⟩ ⟨-155439273,-132248614,-4138857993,-4068979707,9126,55255,18331587449054,18378045141990⟩)))
        (.scut (3072)
          (.scut (2560)
            (.leaf ⟨8192,8192,2048,2560⟩ ⟨-156820800,-134270187,-4158088131,-4090465064,13381,51575,18357584690836,18403016605073⟩)
            (.leaf ⟨8192,8192,2560,3072⟩ ⟨-158239069,-136148958,-4176817780,-4111197581,14036,51479,18383212735148,18427496466417⟩))
          (.scut (3584)
            (.leaf ⟨8192,8192,3072,3584⟩ ⟨-159499948,-138024995,-4194719356,-4131430906,14501,51558,18408476635386,18451458637074⟩)
            (.leaf ⟨8192,8192,3584,4096⟩ ⟨-161226844,-139215890,-4212622894,-4150247824,3938,62651,18433354471314,18474897046599⟩))))
      (.scut (6144)
        (.scut (5120)
          (.scut (4608)
            (.leaf ⟨8192,8192,4096,4608⟩ ⟨-162053301,-141048851,-4228710704,-4169425931,7839,59265,18457862919046,18497788459296⟩)
            (.leaf ⟨8192,8192,4608,5120⟩ ⟨-162358659,-143153219,-4243522074,-4188499324,13779,53828,18482008561761,18520172156651⟩))
          (.scut (5632)
            (.leaf ⟨8192,8192,5120,5632⟩ ⟨-162740242,-145010360,-4257947609,-4206813757,15783,52314,18505822472662,18542138243282⟩)
            (.leaf ⟨8192,8192,5632,6144⟩ ⟨-162685480,-147283931,-4271358698,-4225398437,19884,48694,18529398242087,18563789874497⟩)))
        (.scut (7168)
          (.scut (6656)
            (.leaf ⟨8192,8192,6144,6656⟩ ⟨-166425273,-145927873,-4291792461,-4236685558,2361,66688,18550490957997,18587599439286⟩)
            (.leaf ⟨8192,8192,6656,7168⟩ ⟨-171984097,-143027749,-4314699710,-4245505747,-22668,92180,18571192465839,18611613632886⟩))
          (.scut (7680)
            (.leaf ⟨8192,8192,7168,7680⟩ ⟨-181860734,-135900988,-4343022419,-4248503650,-86867,156833,18591555531221,18635593455365⟩)
            (.leaf ⟨8192,8192,7680,8192⟩ ⟨-195475883,-124266556,-4375261099,-4245197614,-196139,266546,18611342252266,18658860139811⟩))))))

theorem Blow_ok : Blow.check true .low (root true .low) = true := by
  decide +kernel

-- 33 terminal boxes
def Bhigh : Tree :=
  (.scut (-512)
    (.scut (-4608)
      (.scut (-6656)
        (.scut (-7680)
          (.scut (-7936)
            (.leaf ⟨-8192,-8192,-8192,-7936⟩ ⟨46455258,52141562,-2897104558,-2854713678,18393,21038,17362250036509,17397653404057⟩)
            (.leaf ⟨-8192,-8192,-7936,-7680⟩ ⟨49132506,54788804,-2924120868,-2882622631,19008,21307,17389569637679,17424073508247⟩))
          (.scut (-7168)
            (.leaf ⟨-8192,-8192,-7680,-7168⟩ ⟨44778109,66371316,-2983502186,-2900403615,-81870,123438,17415489644971,17474678029145⟩)
            (.leaf ⟨-8192,-8192,-7168,-6656⟩ ⟨51813377,67965229,-3025280495,-2952691706,-27351,70466,17464819296689,17520646171028⟩)))
        (.scut (-5632)
          (.scut (-6144)
            (.leaf ⟨-8192,-8192,-6656,-6144⟩ ⟨56778099,70828381,-3065050895,-2998325421,-10464,55009,17510565919965,17563680581399⟩)
            (.leaf ⟨-8192,-8192,-6144,-5632⟩ ⟨61187474,73641895,-3101842558,-3039780122,-4858,50735,17553367460780,17604291272273⟩))
          (.scut (-5120)
            (.leaf ⟨-8192,-8192,-5632,-5120⟩ ⟨64588525,76941201,-3136961752,-3077078127,2706,44421,17593739387899,17642922023100⟩)
            (.leaf ⟨-8192,-8192,-5120,-4608⟩ ⟨68212753,79527844,-3169301172,-3112405763,10628,37682,17632135408767,17679878726530⟩))))
      (.scut (-2560)
        (.scut (-3584)
          (.scut (-4096)
            (.leaf ⟨-8192,-8192,-4608,-4096⟩ ⟨71172917,82312821,-3200390923,-3145046434,13217,36217,17668869961436,17715420109769⟩)
            (.leaf ⟨-8192,-8192,-4096,-3584⟩ ⟨74062775,84736969,-3229697456,-3176106252,15972,34534,17704200403105,17749704165366⟩))
          (.scut (-3072)
            (.leaf ⟨-8192,-8192,-3584,-3072⟩ ⟨76600815,87132557,-3257765567,-3205420926,19059,32474,17738296042619,17782855406482⟩)
            (.leaf ⟨-8192,-8192,-3072,-2560⟩ ⟨78764866,89584348,-3284764771,-3233068585,19485,33032,17771281518040,17814959088903⟩)))
        (.scut (-1536)
          (.scut (-2048)
            (.leaf ⟨-8192,-8192,-2560,-2048⟩ ⟨81020293,91691924,-3310172768,-3259745137,19941,33523,17803246219147,17846086169326⟩)
            (.leaf ⟨-8192,-8192,-2048,-1536⟩ ⟨83069932,93809130,-3334528942,-3285060624,21759,32615,17834253534397,17876311763256⟩))
          (.scut (-1024)
            (.leaf ⟨-8192,-8192,-1536,-1024⟩ ⟨85096734,95792692,-3357743017,-3309266095,23190,32061,17864388760894,17905686383263⟩)
            (.leaf ⟨-8192,-8192,-1024,-512⟩ ⟨87038095,97723177,-3379960001,-3332406882,24405,31693,17893723892206,17934280936980⟩)))))
    (.scut (3584)
      (.scut (1536)
        (.scut (512)
          (.scut (0)
            (.leaf ⟨-8192,-8192,-512,0⟩ ⟨88868778,99622413,-3401309523,-3354574136,24893,32025,17922330707728,17962174604795⟩)
            (.leaf ⟨-8192,-8192,0,512⟩ ⟨90621285,101438513,-3421886795,-3375909720,24679,33033,17950288464913,17989440799530⟩))
          (.scut (1024)
            (.leaf ⟨-8192,-8192,512,1024⟩ ⟨92312742,103128394,-3441770389,-3396563707,25500,32983,17977672995377,18016146816407⟩)
            (.leaf ⟨-8192,-8192,1024,1536⟩ ⟨93888396,104725723,-3461098201,-3416589582,25557,33675,18004551280703,18042346303009⟩)))
        (.scut (2560)
          (.scut (2048)
            (.leaf ⟨-8192,-8192,1536,2048⟩ ⟨95429652,106143971,-3479796038,-3436189528,25945,34016,18030979754902,18068069543963⟩)
            (.leaf ⟨-8192,-8192,2048,2560⟩ ⟨96900447,107437906,-3497905352,-3455370646,25411,35260,18056993139772,18093328139151⟩))
          (.scut (3072)
            (.leaf ⟨-8192,-8192,2560,3072⟩ ⟨98229036,108723729,-3515540050,-3473988741,25619,35745,18082603094174,18118117711416⟩)
            (.leaf ⟨-8192,-8192,3072,3584⟩ ⟨99681693,109799268,-3532298380,-3492357922,26870,35168,18107813633713,18142413444745⟩))))
      (.scut (5632)
        (.scut (4608)
          (.scut (4096)
            (.leaf ⟨-8192,-8192,3584,4096⟩ ⟨101070426,110921087,-3548426897,-3510130439,27194,35501,18132608901057,18166203327369⟩)
            (.leaf ⟨-8192,-8192,4096,4608⟩ ⟨102582306,111952186,-3563713097,-3527465532,27938,35396,18156982641950,18189487392669⟩))
          (.scut (5120)
            (.leaf ⟨-8192,-8192,4608,5120⟩ ⟨104104368,113010462,-3578396683,-3544185738,27153,36806,18180942377537,18212304507525⟩)
            (.leaf ⟨-8192,-8192,5120,5632⟩ ⟨105693889,113976635,-3592528287,-3560469909,28113,36455,18204532339925,18234732557758⟩)))
        (.scut (6656)
          (.scut (6144)
            (.leaf ⟨-8192,-8192,5632,6144⟩ ⟨107070674,114998509,-3606671561,-3576153545,27600,37564,18227829622198,18256892414106⟩)
            (.leaf ⟨-8192,-8192,6144,6656⟩ ⟨107527071,116616330,-3623228078,-3589307626,27719,38030,18249726820550,18280120232387⟩))
          (.scut (7168)
            (.leaf ⟨-8192,-8192,6656,7168⟩ ⟨106681976,119111619,-3641470104,-3600943529,21052,45273,18271329790922,18303449436813⟩)
            (.scut (7680)
              (.leaf ⟨-8192,-8192,7168,7680⟩ ⟨105359528,121839130,-3659787013,-3612244987,11960,54928,18292735712559,18326595794750⟩)
              (.leaf ⟨-8192,-8192,7680,8192⟩ ⟨101883269,127304580,-3679045132,-3620305871,-22708,90144,18313666470552,18348916829987⟩)))))))

theorem Bhigh_ok : Bhigh.check true .high (root true .high) = true := by
  decide +kernel

def data : Bool → Part → Tree
  | false, .body => Abody
  | false, .low => Alow
  | false, .high => Ahigh
  | true, .body => Bbody
  | true, .low => Blow
  | true, .high => Bhigh

theorem data_ok : Checked data := by
  intro i k
  cases i <;> cases k
  · exact Abody_ok
  · exact Alow_ok
  · exact Ahigh_ok
  · exact Bbody_ok
  · exact Blow_ok
  · exact Bhigh_ok

end
end HHTiles
#print axioms HHTiles.data_ok
```

### File `formal/Verified.lean`

```lean
import Trace
import Marker

/-!
# What the traced return bounds imply

The data in Trace have passed the kernel's exact coverage and bound checks.
The theorems below remain conditional on enclosure by the trace and continuity.
No differential equation or executable is being asserted as an axiom.
-/
namespace HHResult

open Set HHSection HHTiles

variable {F : Y → Y} {T : Y → ℝ}

/-- Conditional on the analytic enclosures and continuity, there is a compact
invariant set of entropy at least log 2. Every binary word indexed by ℤ occurs,
and its symbols are read by comparing the flight times with 17 ms. -/
theorem from_trace (enc : Enclosed data F T) (cont : ∀ i, ContinuousOn F (D i)) :
    IsCompact (Λ F) ∧ F '' Λ F = Λ F ∧
    (Real.log 2 : EReal) ≤ Dynamics.coverEntropy F (Λ F) ∧
    (∀ w : ℤ → Bool, ∃ x : ℤ → Y, ∀ k : ℤ, x k ∈ Λ F ∧ F (x k) = x (k+1) ∧
      x k ∈ D (w k) ∧ timing (w k) (T (x k))) := by
  obtain ⟨r,time⟩ := criteria data_ok enc cont
  obtain ⟨comp,inv,words,entropy⟩ := entropy_from_returns r
  refine ⟨comp,inv,entropy,?_⟩
  intro w
  obtain ⟨x,hx,hstep,hcode⟩ := words w
  exact ⟨x, fun k => ⟨hx k,hstep k,hcode k,time _ _ (hcode k)⟩⟩

/-- First-return injectivity on the invariant core additionally gives a
continuous factor onto the two-sided shift. No converse uniqueness is used. -/
theorem factor_from_trace (enc : Enclosed data F T) (cont : ∀ i, ContinuousOn F (D i))
    (inj : InjOn F (Λ F)) :
    ∃ c : Λ F → ℤ → Bool, Continuous c ∧ Function.Surjective c ∧
      ∀ x : Λ F, ∀ hx : F x.val ∈ Λ F, ∀ i, c ⟨F x.val,hx⟩ i = c x (i+1) :=
  full_factor (criteria data_ok enc cont).1 inj

end HHResult
#print axioms HHTiles.data_ok
#print axioms HHResult.from_trace
#print axioms HHResult.factor_from_trace

/-!
# Continuity of the first upward return

V is the voltage relative to the section, W its time derivative, and G the
other three coordinates of the evolving point in the return chart. We assume
jointly continuous observations. Values outside the relevant time strip may
be supplied by any continuous extensions. No continuity of T or F is assumed.
-/
noncomputable section
open Set HHSection HHTiles
namespace HHFlow

variable {F : Y → Y} {T : Y → ℝ} {V W : Y × ℝ → ℝ} {G : Y × ℝ → Y}

/-- The earlier slabs never go from strictly below to strictly above.
The return is transverse. Nonpositive speeds at a possible limit hit are
handled by excluding all earlier tangencies separately. -/
structure Flight (F : Y → Y) (T : Y → ℝ) (V W : Y × ℝ → ℝ) (G : Y × ℝ → Y) : Prop where
  cv : Continuous V
  cw : Continuous W
  cg : Continuous G
  hit : ∀ x ∈ HH.unionBox D, V (x,T x) = 0 ∧ 0 < W (x,T x) ∧ G (x,T x) = F x
  down : ∀ x ∈ HH.unionBox D, ∀ t, 0 < t → t < T x → V (x,t) = 0 → W (x,t) < 0
  order : ∀ x ∈ HH.unionBox D, ∀ p q, 0 < p → p < q → q < T x →
    V (x,p) < 0 → V (x,q) ≤ 0
  rising : ∀ x ∈ HH.unionBox D, ∀ t, T x < t → t ≤ 19 →
    ∃ p q, 0 < p ∧ p < q ∧ q < t ∧ V (x,p) < 0 ∧ 0 < V (x,q)

/-- Each fixed pair of sampling times gives a closed constraint.
A strict sign change before a trial endpoint rules that endpoint out. -/
def candidates (V W : Y × ℝ → ℝ) : Set (Y × ℝ) :=
  ({z | V z = 0} ∩ {z | 0 ≤ W z}) ∩
  ⋂ p : Ioi (0:ℝ), ⋂ q : Ioi p.val,
    ({z : Y × ℝ | z.2 ≤ q.val} ∪ {z | 0 ≤ V (z.1,p.val)} ∪ {z | V (z.1,q.val) ≤ 0})

theorem candidates_closed (cv : Continuous V) (cw : Continuous W) :
    IsClosed (candidates V W) := by
  refine ((isClosed_eq cv continuous_const).inter (isClosed_le continuous_const cw)).inter
    (isClosed_iInter fun p => isClosed_iInter fun q => ?_)
  exact ((isClosed_le continuous_snd continuous_const).union
    (isClosed_le continuous_const (cv.comp (continuous_fst.prodMk continuous_const)))).union
    (isClosed_le (cv.comp (continuous_fst.prodMk continuous_const)) continuous_const)

theorem time_window (enc : Enclosed data F T) :
    ∀ x ∈ HH.unionBox D, T x ∈ Icc (15:ℝ) 19 := by
  have one (j : Bool) : ∀ x ∈ D j, T x ∈ Icc (15:ℝ) 19 := by
    rintro _ ⟨p,hp,rfl⟩
    have h : (root j .body).has p := by
      norm_num [Rect.has,root]
      exact ⟨by linarith [hp.1.1], by linarith [hp.1.2],
        by linarith [hp.2.1.1], by linarith [hp.2.1.2]⟩
    obtain ⟨_,he,hy⟩ := Tree.extract (data_ok j .body) (enc j .body) hp h
    have w := (Bounds.interpret he hy).2.1
    cases j <;> simp only [timing, Bool.false_eq_true, if_false, if_true] at w <;>
      constructor <;> linarith [w.1,w.2]
  intro x hx
  exact Or.elim hx (one false x) (one true x)

theorem characterized (a : Flight F T V W G) {x : Y} (hx : x ∈ HH.unionBox D)
    {t : ℝ} (ht : t ∈ Icc (15:ℝ) 19) : (x,t) ∈ candidates V W ↔ t = T x := by
  constructor
  · rintro ⟨⟨hv,hw⟩,prior⟩
    rcases lt_trichotomy t (T x) with early | eq | late
    · exact False.elim ((a.down x hx t (by linarith [ht.1]) early hv).not_ge hw)
    · exact eq
    · obtain ⟨p,q,hp,hq,hqt,lo,hi⟩ := a.rising x hx t late ht.2
      have h := mem_iInter.mp (mem_iInter.mp prior ⟨p,hp⟩) ⟨q,hq⟩
      exact False.elim (hi.not_ge ((h.resolve_left (fun h' =>
        Or.elim h' hqt.not_ge lo.not_ge))))
  · rintro rfl
    obtain ⟨hv,hw,_⟩ := a.hit x hx
    refine ⟨⟨hv,hw.le⟩, mem_iInter.mpr fun p => mem_iInter.mpr fun q => ?_⟩
    rcases le_or_gt (T x) q.val with le | gt
    · exact Or.inl (Or.inl le)
    rcases le_or_gt 0 (V (x,p.val)) with vp | vp
    · exact Or.inl (Or.inr vp)
    exact Or.inr (a.order x hx _ _ p.property q.property gt vp)

theorem continuous_time (enc : Enclosed data F T) (a : Flight F T V W G) :
    ContinuousOn T (HH.unionBox D) := by
  let C := (HH.unionBox D ×ˢ Icc (15:ℝ) 19) ∩ candidates V W
  have compactC : IsCompact C :=
    (((region_compact false).union (region_compact true)).prod isCompact_Icc).inter_right
      (candidates_closed a.cv a.cw)
  apply continuousOn_iff_isClosed.mpr
  intro B hB
  refine ⟨Prod.fst '' (C ∩ Prod.snd ⁻¹' B),
    ((compactC.inter_right (hB.preimage continuous_snd)).image continuous_fst).isClosed, ?_⟩
  ext x
  constructor
  · rintro ⟨hb,hx⟩
    have ht := time_window enc x hx
    exact ⟨⟨(x,T x), ⟨⟨⟨hx,ht⟩,(characterized a hx ht).mpr rfl⟩,hb⟩,rfl⟩,hx⟩
  · rintro ⟨⟨⟨x,t⟩,⟨⟨⟨hx,ht⟩,h⟩,hb⟩,rfl⟩,_⟩
    have e : t = T x := (characterized a hx ht).mp h
    exact ⟨show T x ∈ B from e ▸ (show t ∈ B from hb), hx⟩

theorem continuous_return (enc : Enclosed data F T) (a : Flight F T V W G) :
    ∀ i, ContinuousOn F (D i) := by
  have h : ContinuousOn F (HH.unionBox D) :=
    (a.cg.comp_continuousOn (continuousOn_id.prodMk (continuous_time enc a))).congr
      (fun x hx => (a.hit x hx).2.2.symm)
  intro i
  exact h.mono (HH.boxSub i)

end HHFlow
#print axioms HHFlow.continuous_return
end

/-!
# Injectivity from the first return and backward uniqueness

V is voltage minus section voltage and W is voltage velocity. If two
arrivals coincide, solving backward along the common portion identifies
the start of the shorter flight on the longer one. That start is an upward
crossing. If the durations agree, the two initial states coincide.
The overlap property is a hypothesis about the flow, not a numerical test.
-/
namespace HHFlow
open HHSection Set

def Backward (F : Y → Y) (T : Y → ℝ) (V W : Y × ℝ → ℝ) : Prop :=
  ∀ x ∈ HH.unionBox D, ∀ y ∈ HH.unionBox D, F x = F y → T y ≤ T x →
    V (x,T x - T y) = 0 ∧ 0 < W (x,T x - T y) ∧ (T x = T y → x = y)

variable {F : Y → Y} {T : Y → ℝ} {V W : Y × ℝ → ℝ}

theorem return_injective
    (pos : ∀ x ∈ HH.unionBox D, 0 < T x)
    (noEarlier : ∀ x ∈ HH.unionBox D, ∀ t, 0 < t → t < T x → V (x,t) = 0 → W (x,t) < 0)
    (past : Backward F T V W) : InjOn F (Λ F) := by
  have ordered : ∀ x ∈ HH.unionBox D, ∀ y ∈ HH.unionBox D,
      F x = F y → T y ≤ T x → x = y := by
    intro x hx y hy he ht
    obtain ⟨hv,hw,eq⟩ := past x hx y hy he ht
    rcases ht.eq_or_lt with h | h
    · exact eq h.symm
    · exact (not_lt_of_ge hw.le
        (noEarlier x hx _ (sub_pos.mpr h) (sub_lt_self _ (pos y hy)) hv)).elim
  have sub : Λ F ⊆ HH.unionBox D := HH.coreSub _
  intro x hx y hy he
  rcases le_total (T y) (T x) with h | h
  · exact ordered x (sub hx) y (sub hy) he h
  · exact (ordered y (sub hy) x (sub hx) he.symm h).symm

end HHFlow
#print axioms HHFlow.return_injective

/-! A version for a continuous flight with the specified crossing order
and backward uniqueness. Neither continuity nor injectivity of the return
map is assumed. The trajectory data and enclosure premise are external. -/
namespace HHFlow
open HHSection HHTiles Set
variable {F : Y → Y} {T : Y → ℝ} {V W : Y × ℝ → ℝ} {G : Y × ℝ → Y}

theorem from_flights (enc : Enclosed data F T) (a : Flight F T V W G)
    (past : Backward F T V W) :
    ContinuousOn T (HH.unionBox D) ∧ (∀ i, ContinuousOn F (D i)) ∧
    InjOn F (Λ F) ∧ IsCompact (Λ F) ∧ F '' Λ F = Λ F ∧
    (Real.log 2 : EReal) ≤ Dynamics.coverEntropy F (Λ F) ∧
    (∀ w : ℤ → Bool, ∃ x : ℤ → Y, ∀ k : ℤ, x k ∈ Λ F ∧ F (x k) = x (k+1) ∧
      x k ∈ D (w k) ∧ timing (w k) (T (x k))) ∧
    (∃ c : Λ F → ℤ → Bool, Continuous c ∧ Function.Surjective c ∧
      ∀ x : Λ F, ∀ hx : F x.val ∈ Λ F, ∀ i, c ⟨F x.val,hx⟩ i = c x (i+1)) := by
  have cont := continuous_return enc a
  have pos : ∀ x ∈ HH.unionBox D, 0 < T x := by
    intro x hx
    linarith [(time_window enc x hx).1]
  have inj := return_injective pos a.down past
  obtain ⟨compact,inv,entropy,words⟩ := HHResult.from_trace enc cont
  exact ⟨continuous_time enc a,cont,inj,compact,inv,entropy,words,
    HHResult.factor_from_trace enc cont inj⟩

end HHFlow
#print axioms HHFlow.continuous_time
#print axioms HHFlow.from_flights
```

### File `formal/controls.py`

```python
"""Corrupt four leaves independently. Run with the formal modules on LEAN_PATH."""
from pathlib import Path
import re,subprocess
src=Path('Trace.lean').read_text()
head=src[:src.index('-- 159 terminal boxes')]
changes=[
    ('Abody',0,1,'leave a gap in xi'),
    ('Alow',5,0,'break the left exit'),
    ('Ahigh',9,1000001,'exceed the zeta limit'),
    ('Blow',10,17000000000000,'touch the 17 ms boundary'),
]
out=[head]
for name,idx,n,why in changes:
    part=src[src.index('def '+name+' : Tree'):]
    part=part[:part.index('decide +kernel')+len('decide +kernel')]
    m=re.search(r'\(\.leaf ⟨([^⟩]*)⟩ ⟨([^⟩]*)⟩\)',part)
    fields=(m[1]+','+m[2]).split(',')
    fields[idx]=str(int(fields[idx])+1 if idx==0 else n)
    repl='(.leaf ⟨'+','.join(fields[:4])+'⟩ ⟨'+','.join(fields[4:])+'⟩)'
    part=part[:m.start()]+repl+part[m.end():]
    part=part.replace('= true := by','= false := by')
    out.append(part)
    print(name,why,flush=True)
out.append('end\nend HHTiles\n')
source='\n'.join(out)
result=subprocess.run(['lean','-s65536','-DwarningAsError=true','--stdin'],text=True,input=source)
result.check_returncode()
print('PASS Lean proved check = false for all four altered trees')
```

### File `formal/emit.py`

```python
"""Generate Lean data from the 17-digit round-tripping %g diagnostics.
All division, directed rounding and grid conversion after parsing are exact.
No numerical inequalities or successful root coverage are assumed by Lean.
"""
from fractions import Fraction
from pathlib import Path
import csv, hashlib, sys

trace = Path(sys.argv[1] if len(sys.argv)>1 else '../extra/quartic/baseline.csv')
def grid(v):
    q = 8192*v
    if q.denominator != 1:
        raise ArithmeticError('non-dyadic input')
    return q.numerator

def outward(v, upper):
    q = v * (10**12)
    return -(-q // 1) if upper else q // 1

groups = {(i,role):[] for i in (0,1) for role in ['body','low','high']}
with trace.open() as src:
    for fields in csv.reader(src):
        i,face,depth = map(int,fields[:3])
        s,x,z,rs,rx,rz,*rest = [Fraction.from_float(float(v)) for v in fields[3:]]
        if z != 0 or rz != 1 or len(rest)!=8 or face not in (-1,0,1):
            raise ValueError(fields)
        role = {0:'body', -1:'low', 1:'high'}[face*(1-2*i)]
        r = list(map(grid,[x-rx,x+rx,s-rs,s+rs]))
        box = [outward(y,j%2) for j,y in enumerate(rest)]
        groups[i,role].append((r,box))

def pack(data):
    return '⟨'+','.join(map(str,data))+'⟩'

def tree(rows, indent='  '):
    if len(rows)==1:
        r,b=rows[0]
        return indent+'(.leaf '+pack(r)+' '+pack(b)+')'
    cuts=[]
    for dim in (0,2):
        for m in sorted({r[dim+1] for r,b in rows}):
            left=[a for a in rows if a[0][dim+1]<=m]
            right=[a for a in rows if a[0][dim]>=m]
            if left and right and len(left)+len(right)==len(rows):
                cuts.append((abs(len(left)-len(right)),dim,m,left,right))
    _,dim,m,left,right=min(cuts)
    op='xcut' if dim==0 else 'scut'
    return indent+'(.'+op+' ('+str(m)+')\n'+tree(left,indent+'  ')+'\n'+tree(right,indent+'  ')+')'

print('''import Tiles
/-!
Outward bounds from the traced quartic verifier, formatted by emit.py.
Trace SHA-256: '''+hashlib.sha256(trace.read_bytes()).hexdigest()+'''
Each record contains four exact domain endpoints (ξ then s), followed
by eight outward-rounded return endpoints (c₁, c₂, c₃, milliseconds).
-/
namespace HHTiles
noncomputable section
set_option maxHeartbeats 6000000
set_option maxRecDepth 12000
''')
for (i,role),rows in groups.items():
    b=str(bool(i)).lower()
    name=('A' if not i else 'B')+role
    print(f'-- {len(rows)} terminal boxes')
    print(f'def {name} : Tree :=\n'+tree(rows))
    print(f'\ntheorem {name}_ok : {name}.check {b} .{role} (root {b} .{role}) = true := by\n  decide +kernel\n')
print('''def data : Bool → Part → Tree
  | false, .body => Abody
  | false, .low => Alow
  | false, .high => Ahigh
  | true, .body => Bbody
  | true, .low => Blow
  | true, .high => Bhigh

theorem data_ok : Checked data := by
  intro i k
  cases i <;> cases k
  · exact Abody_ok
  · exact Alow_ok
  · exact Ahigh_ok
  · exact Bbody_ok
  · exact Blow_ok
  · exact Bhigh_ok

end
end HHTiles
#print axioms HHTiles.data_ok''')
```

### File `formal/check-lean.sh`

```sh
#!/usr/bin/env bash
# From the pinned Mathlib environment, run: lake env bash /path/to/formal/check-lean.sh
set -eu
cd "$(dirname "$0")"
export LEAN_PATH="$PWD:${LEAN_PATH:-}"
lean --version
for module in Geometry Cover Entropy Factor Marker Returns Tiles Trace Verified; do
  printf '\nChecking %s\n' "$module"
  lean -s65536 -DwarningAsError=true -o "$module.olean" "$module.lean"
done
python3 -I controls.py
if test -f ../extra/quartic/baseline.csv; then
  python3 -I emit.py ../extra/quartic/baseline.csv | cmp - Trace.lean
  echo "PASS regenerated trace matches the checked file"
fi
if test -f ../extra/quartic/leaves.csv; then
  python3 -I emit.py ../extra/quartic/leaves.csv > Stress.lean
  lean -s65536 -DwarningAsError=true Stress.lean
  echo "PASS stress partition"
fi
```

### File `extra/bridge.py`

```python
"""Read the actual source literals and compare the two sides of the data transfer.
Independent of emit.py. Run after check-lean.sh to include Stress.lean as well.
No compiler or ODE semantics are checked here.
"""
from collections import Counter
import csv
from fractions import Fraction as Q
import json
import math
from pathlib import Path
import re

root = Path(__file__).resolve().parent.parent
genpath = root/'original/tm_gen.py'
if not genpath.exists():
    genpath = root/'extra/quartic/tm_gen.py'
gen = genpath.read_text()
geo = (root/'formal/Geometry.lean').read_text()
data = json.loads(gen.split("q=json.loads(r'''")[1].split("'''")[0], parse_float=Q)
assert __debug__
def literal(name):
    return geo.split('def '+name+' ',1)[1].split(':=',1)[1].split('\n\n',1)[0].strip()
def vector(name, ref):
    numbers = list(map(int,re.findall(r'-?\d+',literal(name))))
    assert [Q(x,10**18) for x in numbers]==ref, name
vector('origin', data['A'])
vector('basis', sum(data['E'],[]))
for side, record in zip('ab',data['hsets'],strict=True):
    assert record['name']=='N_'+side.upper()
    assert record['c2_range']==[Q('-0.0048'), Q('0.0008')] and record['r3']==Q('1e-6')
    for key in 'zw':
        name = key+side
        coeffs = []
        for i,line in enumerate(literal(name).splitlines()):
            suffix = '' if i==0 else ('*s' if i==1 else '*s^'+str(i))
            raw = line.replace(' ','')
            assert raw.endswith(suffix)
            coeffs.append(Q(int(raw.removesuffix(suffix)),10**27))
        assert coeffs == record[key+'_coeffs_in_s'], name
print('PASS exact decimal chart data, 12 affine and 28 polynomial coefficients')
def rational(s):
    # Require a unique closest finite binary64 value for every 17-digit record.
    f = float(s)
    exact = Q(s)
    q = Q(f)
    for direction in (-math.inf, math.inf):
        neighbor = Q(math.nextafter(f,direction))
        assert abs(exact-q)<abs(exact-neighbor)
    return q
def cross(csvname,leanname):
    trace = (root/'formal'/leanname).read_text()
    records = Counter()
    for side,part,body in re.findall(r'^def ([AB])(body|low|high) : Tree :=(.*?)^theorem',trace,re.S|re.M):
        for inp,out in re.findall(r'\(\.leaf ⟨(.*?)⟩ ⟨(.*?)⟩\)',body):
            records[side,part,tuple(map(int,(inp+','+out).split(',')))]+=1
    n = 0
    for row in csv.reader((root/'extra/quartic'/csvname).read_text().splitlines()):
        side,face = int(row[0]),int(row[1])
        key = ['A','B'][side]
        part = {0:'body',-1:'low',1:'high'}[face] if side==0 else {0:'body',-1:'high',1:'low'}[face]
        s,x,z,ds,dx,dz,*values = map(rational,row[3:])
        assert z==0 and dz==1 and len(values)==8
        if face: assert x==face and dx==0
        bounds = tuple(v*8192 for v in (x-dx,x+dx,s-ds,s+ds))
        # Take the unique minimal enclosing decimal cell for the recovered floats.
        intervals = tuple((math.floor,math.ceil)[i%2](val*10**12) for i,val in enumerate(values))
        k = (key,part,bounds+intervals)
        assert records[k]>0, k
        records[k]-=1
        n+=1
    assert not any(records.values()) and n==trace.count('(.leaf ')
    print('PASS',leanname,n,'records, matches every CSV cell, side, face and rounded interval')
cross('baseline.csv','Trace.lean')
if (root/'formal/Stress.lean').exists(): cross('leaves.csv','Stress.lean')
```

### File `extra/cubic/audit_core.py`

```python
#!/usr/bin/env python3
"""Adversarial exact-rational checks of the cubic model and error recurrence.
Usage: python3 -I audit_core.py ../../original/note.md. Does not integrate the ODE.
"""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
from collections import Counter
from math import nextafter
from random import Random
import re, subprocess,sys,tempfile

assert __debug__
rng=Random(2211979)
def mag(minexp=-110,maxexp=110):
    return rng.uniform(.5,1.)*2.**rng.randint(minexp,maxexp)
def sig(*args): return rng.choice([-1.,1.])*mag(*args)
def sparse(k): return [float(i==k) for i in range(25)]
def dense():
    e=rng.randint(-100,100)
    return [sig(e-3,e+3) for _ in range(24)]+[mag(e-66,e-45)]
def scales():
    return [sig() for _ in range(24)]+[mag()]
def almost_neg(a):
    return [nextafter(-v,0) for v in a[:-1]]+[a[-1]]
pairs=[(sparse(i),sparse(j)) for i in range(25) for j in range(25)]
pairs += [(dense(),dense()) for _ in range(256)]
pairs += [(scales(),scales()) for _ in range(256)]
pairs += [(a,almost_neg(a)) for a in [dense() for _ in range(80)]]
pairs += [(a,[-a[0]]+a[1:]) for a in [dense() for _ in range(80)]]
# List of powers independent of the cubic convolution implementation.
P=sorted((a for a in product(range(4),repeat=3) if sum(a)<=3),key=lambda a:(sum(a),sum(a[1:]),a[2]))
P=[p+(0,)*4 for p in P]+[(0,0,0)+tuple(int(j==i) for j in range(4)) for i in range(4)]
ID={p:i for i,p in enumerate(P)}
def plus(i,j):
    return ID.get(tuple(x+y for x,y in zip(P[i],P[j],strict=True)))
C={(i,j):plus(i,j) for i in range(24) for j in range(24)}
assert max(Counter(k for k in C.values() if k!=None).values())==8
def norm(x):return sum(map(abs,x))
def matmul(a,b):
    out=[F(0)]*24
    needed=a[-1]*norm(b)+b[-1]*norm(a[:-1])
    for i,x in enumerate(a[:-1]):
        if not x: continue
        for j,y in enumerate(b[:-1]):
            if not y: continue
            z=x*y;k=C[i,j]
            if k==None:needed+=abs(z)
            else:out[k]+=z
    return out+[needed]
stats=Counter()
def check(label,actual,expected):
    gap=norm(a-e for a,e in zip(actual[:-1],expected[:-1],strict=True))
    needed=expected[-1]+gap
    assert actual[-1]>=needed,(label,actual,expected)
    stats[label]+=1

# Adversarial denominators with narrow gaps.
denoms=[]
for _ in range(1024):
    c=sig()
    for r in [0.,abs(c)*rng.random(),nextafter(abs(c),0),abs(c)*2.**-54]:
        denoms.append((c,r))
# Different matrix chains, including maximum accepted length.
def errors(length,p):
    r=[sig(-4,4) for _ in range(4)]
    # Synthetic error bounds use a common 1e18 cap. Choose stochastic
    # matrix envelopes with infinity norm <=1 to ensure the cap.
    steps=[]
    for _ in range(length):
        M=[]
        for i in range(4):
            if p==1:row=[float(i==j) for j in range(4)]
            elif p==2:row=[rng.choice([-1.,1.])*(.25 if length<400 else .75 if i==j else .0625) for j in range(4)]
            elif p==3:row=[sig(-2,-2) for j in range(4)]
            else:row=[.75+sig(-5,-5) if i==j else sig(-4,-4) for j in range(4)]
            assert norm(row)<=1.
            M.extend(row)
        rad=[mag(26,46) for i in range(4)]
        steps.append((M,rad))
    assert length*2**46<10**18
    return r,steps
chains=[errors(n,p) for n in [1,6,64,200,1199] for p in range(3)]
chains.append(errors(1199,3))
def exact_cost(row,chain):
    # Integer arithmetic with a changing power-of-two denominator.
    def expand(a):
        pairs=[z.as_integer_ratio() for z in a];d=max(q for p,q in pairs)
        return [p*(d//q) for p,q in pairs], d
    u,d=expand(row); acc=0
    for M,r in reversed(chain):
        v,q=expand(M+r)
        acc=acc*q+sum(abs(x)*y for x,y in zip(u,v[16:],strict=True))
        u=[sum(u[i]*v[4*i+j] for i in range(4)) for j in range(4)]
        d*=q
    return F(acc,d)
projects=[([sig() for _ in range(4)]+[mag()], [rng.choice([0.,1e-91,1e-90,nextafter(1e-90,1.),mag()]) for _ in range(4)]) for _ in range(512)]
def data():
    for a,b in pairs: yield a+b
    for a in denoms:yield a
    for row,steps in chains:
        yield [float(len(steps))]+row
        for M,r in steps:yield M+r
    for t,r in projects:yield t+r
def run(note):
    chart,cover=re.findall(r'^```(?:python|cpp)\n(.*?)^```$',note,re.M|re.S)[:2]
    cover=cover[:cover.index("int main(){")]+r"""
double read1(){double a;must(scanf("%la",&a)==1,"input");return a;}
T readt(){T t;for(auto&v:t.c)v=read1();t.r=read1();return t;}
void out(const T& t){for(auto v:t.c)printf("%a ",v);printf("%a\n",t.r);}
int main() try {
    must(!feclearexcept(FE_ALL_EXCEPT),"fenv");
    for(int i=0;i<@PAIR@;i++){
        T a=readt(),b=readt();out(a*b);out(a+b);out(a-b);out(a*b.c[0]);out(a*B(b.c[0],b.r));
    }
    for(int i=0;i<@INV@;i++){
        double c=read1(),r=read1();B t=inv(B(c,r));printf("%a %a\n",t.c,t.r);
    }
    for(int i=0;i<@CHAIN@;i++){
        Zono g;
        int len=read1();double row[4];for(auto &v:row)v=read1();
        for(int l=0;l<len;l++){
            Zono::Line m;
            for(auto& r:m.a)for(auto& x:r)x=read1();
            for(auto& x:m.r)x=read1();
            for(auto& x:m.R)x=l?1e18:0.;
            g.lines.push_back(m);
        }
        must(!fetestexcept(bad),"prior flags");
        printf("%a\n",g.cost(row));
        if(i==@CHAIN@-1){
            must(fetestexcept(bad)==FE_UNDERFLOW,"expected synthetic underflow");
            must(!feclearexcept(FE_ALL_EXCEPT),"clear");
        }else must(!fetestexcept(bad),"unexpected flags");
    }
    for(int i=0;i<@PROJ@;i++){
        Zono g;T t;double row[4];
        for(int j=0;j<4;j++)t.c[K+j]=read1();t.r=read1();
        for(auto& x:g.R)x=read1();
        double w=g.project(t,row);for(auto x:row)printf("%a ",x);printf("%a\n",w);
    }
    must(!fetestexcept(bad),"flags");
} catch(Error e){fprintf(stderr,"test failure %s, flags %d\n",e.reason,fetestexcept(bad));return 1;}
"""
    for tag,lst in [('PAIR',pairs),('INV',denoms),('CHAIN',chains),('PROJ',projects)]:
        cover=cover.replace('@'+tag+'@',str(len(lst)))
    stream='\n'.join(' '.join(x.hex() for x in row) for row in data())+'\n'
    with tempfile.TemporaryDirectory(dir='.') as work:
        d=Path(work)
        (d/'chart.py').write_text(chart);(d/'test.cpp').write_text(cover)
        subprocess.run([sys.executable,'-I','chart.py'],cwd=d,check=True)
        subprocess.run('g++ -O3 -std=c++17 -ffp-contract=off -fno-fast-math -fopenmp -march=native test.cpp -o test'.split(),cwd=d,check=True)
        return iter(subprocess.check_output(['./test'],input=stream,cwd=d,text=True).splitlines())
def main():
    records=run(Path(sys.argv[1]).read_text())
    def read():return list(map(F,map(float.fromhex,next(records).split())))
    for a,b in pairs:
        a=list(map(F,a));b=list(map(F,b))
        check('product',read(),matmul(a,b))
        for s in [1,-1]:
            check('addition' if s==1 else 'subtraction',read(),[x+s*y for x,y in zip(a[:-1],b[:-1],strict=True)]+[a[-1]+b[-1]])
        for rb in [F(0),b[-1]]:
            check('scaling',read(),matmul(a,[b[0]]+[F(0)]*23+[rb]))
    for c,r in denoms:
        c,r=F(c),F(r)
        t,v=read()
        assert t-v<=1/(c+r)<=1/(c-r)<=t+v
        stats['reciprocal']+=1
    for k,(row,steps) in enumerate(chains):
        [s]=read()
        if k==len(chains)-1:
            print('PASS synthetic underflow triggered the rejection flag')
            continue
        assert s>=exact_cost(row,steps)
        stats['cost']+=1
    for t,r in projects:
        a=read()
        need=F(t[-1])+sum(abs(F(x)-F(y)*z) for x,y,z in zip(t[:-1],r,a[:-1],strict=True))
        assert need<=a[-1]
        stats['project']+=1
    assert next(records,None)==None
    print("PASS",sum(stats.values()),"exact envelope tests",dict(stats))
if __name__=='__main__':main()
```

### File `extra/cubic/audit_jets.py`

```python
#!/usr/bin/env python3
"""Check endpoints and interior of selected voltage tubes against the scalar HH equation.
Run python3 -I audit_jets.py ../../original/note.md alongside audit_setup.py.
"""
from pathlib import Path
from fractions import Fraction as F
from math import factorial
import runpy, re, subprocess, sys, tempfile
A=runpy.run_path(str(Path(__file__).with_name("audit_setup.py")))
S,zero,one,add,neg,scale,mul,quo,rat,expo,scaled=(A[k] for k in
    "SCALE zero one add neg scale mul quotient rational expo to_scaled".split())
assert __debug__
def summ(xs):
    lo=hi=0
    for p,q in xs: lo+=p;hi+=q
    return lo,hi
def conv(a,b):
    return [summ(mul(a[i],b[k-i]) for i in range(k+1)) for k in range(len(a))]
def plus(a,b):
    return [add(i,j) for i,j in zip(a,b,strict=True)]
def shift(a,x):
    return [add(a[0],rat(x))]+a[1:]
def width(a,x): return [scale(i,x) for i in a]
def times(*args):
    a=args[0]
    for b in args[1:]:a=conv(a,b)
    return a
def evaluate(z0,L):
    # Here z0 is an exact rational. L = z(t)-z0 has constant coefficient zero.
    m=len(L)
    assert L[0]==zero
    s=[one]+[zero]*(m-1)
    val=[zero]*m
    # For z0=0 also evaluate (exp(L)-1)/L by direct power series.
    phi=[zero]*m if z0==0 else None
    e=expo(z0,F(1))
    for k in range(m):
        if k:s=conv(s,L)
        val=plus(val,[mul(y,e[k]) for y in s])
        if z0==0:phi=plus(phi,width(s,F(1,factorial(k+1))))
    return val,phi
def time_coeffs(X,dt,D,n=17):
    x=[[rat(v)] for v in X]
    for k in range(n):
        u,m,v,h=x
        unit=[one]+[zero]*k
        def constant(c):return [rat(c)]+[zero]*k
        def e(c,b):
            z0=c+b*X[0]
            return evaluate(z0,[zero]+width(u[1:],b))
        def psi(c):
            b=F(-1,10)
            E,P=e(c,b)
            if P!=None:return quo(unit,P)
            return quo(shift(width(u,b),c),shift(E,-1))
        potassium=width(times(v,v,v,v,shift(u,12)),-36)
        sodium=width(times(m,m,m,h,shift(width(u,-1),115)),120)
        drive=shift(width(u,F(-3,10)),D)
        du=plus(plus(potassium,sodium),drive)
        am=psi(F(5,2))
        an=width(psi(1),F(1,10))
        ah=width(e(0,F(-1,20))[0],F(7,100))
        bm=width(e(0,F(-1,18))[0],4)
        bn=width(e(0,F(-1,80))[0],F(1,8))
        bh=quo(unit,shift(e(3,F(-1,10))[0],1))
        def gate(a,b,y):
            return plus(conv(a,shift(width(y,-1),1)),width(conv(b,y),-1))
        rhs=[du,gate(am,bm,m),gate(an,bn,v),gate(ah,bh,h)]
        for i,g in enumerate(rhs):
            x[i].append(scale(g[-1],dt/(k+1)))
    return x

def cases():
    for i,u in enumerate([-10.,-3.125,4.5,9.96875,10.,10.03125,14.25,22.]):
        vals=[u,.085,.377,.437]
        dt=[.0625,.170,.03125][i%3]
        yield vals,[0.]*4,dt
        yield vals,[2.125,1./1024.,1./4096.,1./8192.],dt
def run(note,tests):
    chart,cover=re.findall(r'^```(?:python|cpp)\n(.*?)^```$',note,re.M|re.S)[:2]
    cover=cover[:cover.index("int main(){")]+r"""
double read1(){double y;must(scanf("%la",&y)==1,"input");return y;}
int main() try{
    must(!feclearexcept(FE_ALL_EXCEPT),"fenv");init();
    for(int i=0;i<@CASES@;i++){
        V b;X x;
        for(auto &y:b)y.c=read1();
        for(auto &y:b)y.r=read1();
        for(int j=0;j<4;j++)x[j]=T(b[j]);
        double h=read1();
        Tay<B,N+1> vb(b,h);Tay<T,N> vx(x,h);
        for(int j=0;j<4;j++)for(int k=1;k<=N+1;k++){
            B z=vb.a[j][k];printf("%a %a\n",z.c,z.r);
            if(k<=N){z=vx.a[j][k].range();printf("%a %a\n",z.c,z.r);}
        }
    }
    must(!fetestexcept(bad),"flags");
}catch(Error e){fprintf(stderr,"%s\n",e.reason);return 1;}
"""
    cover=cover.replace('@CASES@',str(len(tests)))
    data='\n'.join(' '.join(y.hex() for y in v+r+[dt]) for v,r,dt in tests)
    with tempfile.TemporaryDirectory(dir='.') as work:
        d=Path(work)
        (d/'chart.py').write_text(chart);(d/'test.cpp').write_text(cover)
        subprocess.run([sys.executable,'-I','chart.py'],cwd=d,check=True)
        subprocess.run('g++ -O3 -std=c++17 -ffp-contract=off -fno-fast-math -fopenmp -march=native test.cpp -o test'.split(),cwd=d,check=True)
        return iter(subprocess.check_output(['./test'],input=data,cwd=d,text=True).splitlines())
def main():
    tests=list(cases());stream=run(Path(sys.argv[1]).read_text(),tests)
    count=0
    for num,(v,r,dt) in enumerate(tests):
        samples=[]
        for direction in (-1,0,1):
            state=[F(x)+direction*F(y)*(-1)**j for j,(x,y) in enumerate(zip(v,r,strict=True))]
            D=F("11.0414827403")+direction*F("1e-11")
            samples.append(time_coeffs(state,F(dt),D))
        for j in range(4):
            for k in range(1,18):
                for kind in ['B','T'] if k<=16 else ['B']:
                    c,s=map(scaled,next(stream).split())
                    for sample in samples:
                        a,b=sample[j][k]
                        assert c-s<=a<=b<=c+s, (num,j,k,kind,(a-c)/s,(b-c)/s)
                        count+=1
    assert next(stream,None)==None
    print("PASS",count,"time-coefficient inclusions in",len(tests),"cases")
if __name__=='__main__':main()
```

### File `extra/cubic/audit_setup.py`

```python
#!/usr/bin/env python3
"""Check every Verification I table entry against fixed-point integer bounds.
Usage: python3 -I audit_setup.py ../../original/note.md; all intermediates are temporary.
"""
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
import re, subprocess, sys, tempfile

SCALE=1<<768
N=224
MAX=36
assert 2*5**(N+1)*SCALE < factorial(N+1)
assert __debug__
# Pairs of integers represent closed intervals divided by SCALE.
def add(a,b): return a[0]+b[0],a[1]+b[1]
def neg(a): return -a[1],-a[0]
def rational(x):
    x=Q(x)
    return (x.numerator*SCALE//x.denominator,-((-x.numerator*SCALE)//x.denominator))
def scale(a,x):
    x=Q(x)
    if x<0: return scale(neg(a),-x)
    return a[0]*x.numerator//x.denominator,-((-a[1]*x.numerator)//x.denominator)
def mul(a,b):
    p=[i*j for i in a for j in b]
    return min(p)//SCALE,-((-max(p))//SCALE)
def div(a,b):
    if b[1]<0: return div(neg(a),neg(b))
    assert b[0]>0
    return min((i*SCALE)//j for i in a for j in b), -min((-i*SCALE)//j for i in a for j in b)
zero=(0,0)
one=(SCALE,SCALE)
def expo(x,b):
    # Horner with exact integers. Bound the omitted terms by 1 / SCALE.
    assert abs(x)<5
    p,q=Q(x).as_integer_ratio()
    num=den=1
    for k in range(N,0,-1):
        den*=q*k
        num=num*p+den
    C=(num*SCALE//den-1,-((-num*SCALE)//den)+1)
    a=[C]
    for k in range(1,MAX+1):
        a.append(scale(a[-1],Q(b,k)))
    return a

def quotient(top,bot):
    out=[]
    for k,t in enumerate(top):
        r=t
        for j in range(k):
            r=add(r,neg(mul(out[j],bot[k-j])))
        out.append(div(r,bot[0]))
    return out
def psi(x):
    # Compute (x + b s) / (exp(x + b s)-1), b = -16/10.
    # At x=0, cancel b s from numerator and denominator before division.
    b=Q(-8,5)
    if x==0:
        return quotient([one]+[zero]*MAX,[rational(b**k/factorial(k+1)) for k in range(MAX+1)])
    d=expo(x,b)
    d[0]=add(d[0],neg(one))
    return quotient([rational(x),rational(b)]+[zero]*(MAX-1),d)
def true_jet(U):
    am=psi((25-U)/10)
    an=[scale(v,Q(1,10)) for v in psi((10-U)/10)]
    ah=[scale(v,Q(7,100)) for v in expo(-U/20,Q(-16,20))]
    bm=[scale(v,4) for v in expo(-U/18,Q(-16,18))]
    bn=[scale(v,Q(1,8)) for v in expo(-U/80,Q(-16,80))]
    d=expo((30-U)/10,Q(-16,10)); d[0]=add(d[0],one)
    bh=quotient([one]+[zero]*MAX,d)
    for a,b in ((am,bm),(an,bn),(ah,bh)):
        yield a
        yield [add(l,r) for l,r in zip(a,b,strict=True)]

def read_cpp(note):
    chart,cover=re.findall(r'^```(?:python|cpp)\n(.*?)^```$',note,re.M|re.S)[:2]
    cover=cover[:cover.index("int main(){")]+r"""
int main() {
    must(!feclearexcept(FE_ALL_EXCEPT),"fenv");
    init(); must(!fetestexcept(bad),"init");
    for (const auto& t : table) for (const auto& f:t) for (B z:f)
        printf("%a %a\n", z.c, z.r);
}
"""
    with tempfile.TemporaryDirectory(dir='.') as work:
        d=Path(work)
        (d/'chart.py').write_text(chart)
        (d/'test.cpp').write_text(cover)
        subprocess.run([sys.executable,'-I','chart.py'],cwd=d,check=True)
        subprocess.run('g++ -O3 -std=c++17 -ffp-contract=off -fno-fast-math -fopenmp -march=native test.cpp -o test'.split(),cwd=d,check=True)
        return subprocess.check_output(['./test'],cwd=d,text=True).splitlines()
def to_scaled(text):
    p,q=float.fromhex(text).as_integer_ratio()
    assert SCALE%q==0
    return p*(SCALE//q)
def main():
    rows=iter(read_cpp(Path(sys.argv[1]).read_text()))
    count=0
    worst=Q(-1); worst_entry=()
    for i in range(257):
        U=Q(i-80,8)
        for j,col in enumerate(true_jet(U)):
            for k,(a,b) in enumerate(col):
                c,r=map(to_scaled,next(rows).split())
                assert c-r<=a<=b<=c+r, (U,j,k,float((a-c)/r),float((b-c)/r))
                frac=Q(max(c-a,b-c),r)
                if frac>worst:
                    worst,worst_entry=frac,(U,j,k)
                count+=1
    assert count==257*6*37 and next(rows,None)==None
    print('PASS',count,'setup intervals, worst fraction of radius',float(worst),'at U, row, order',worst_entry)
if __name__=="__main__": main()
```

### File `extra/python/audit.py`

```python
"""Adversarial arithmetic cross-check of round 3. Not a proof on its own.
Run python3 -I audit.py [path-to-run.py] from any working directory.
All imports of proof code are taken from the supplied run.py.
Only use this test with the proof you have reviewed. It executes that file.
"""
from pathlib import Path
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from types import SimpleNamespace
from random import Random
from math import factorial
from itertools import product
import sys, runpy, ast, hashlib

src = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2] / 'original' / 'run.py'
print('run.py sha256', hashlib.sha256(src.read_bytes()).hexdigest(), flush=True)
# Obtain the actual nested kernel without rewriting its source or integrating 48 arcs.
mod = SimpleNamespace(**runpy.run_path(src))
node = next((n for n in ast.parse(src.read_text()).body if getattr(n, 'name', None) == 'verify_local_fold'))
nested = next((n for n in node.body if getattr(n, 'name', None) == 'kernel'))
ctx = dict(vars(mod))
exec(compile(ast.Module([nested], type_ignores=[]), str(src), 'exec'), ctx)
kerns = [mod.K, ctx['kernel'](128), ctx['kernel'](192)]
rng = Random(270326)
getcontext().prec = 240


def check(cond, *msg):
    if not cond:
        raise ValueError(*msg)


def edges(a):
    return (a[0] - a[1], a[0] + a[1])


def encl(a, lb, ub):
    check(a[1] >= 0 and a[0] - a[1] <= lb and (a[0] + a[1] >= ub), 'integer enclosure failed', a, lb, ub)


def exact(K):
    S = K.ONE
    for _ in range(2000):

        def random_ball():
            return (rng.randint(-500 * S, 500 * S), rng.randint(0, 40 * S))
        xs = [random_ball() for i in range(5)]
        ys = [random_ball() for i in range(5)]
        A = B = 0
        for x, y in zip(xs, ys):
            vals = [a * b for a, b in product(edges(x), edges(y))]
            A += min(vals)
            B += max(vals)
            encl(K.imul(x, y), F(min(vals), S), F(max(vals), S))
            n = rng.randint(-S, S)
            d = rng.randint(1, S)
            vals = [F(a * n, d) for a in edges(x)]
            encl(K.scale(x, n, d), min(vals), max(vals))
            if abs(x[0]) > x[1]:
                vals = [F(S * S, a) for a in edges(x)]
                encl(K.inv(x), min(vals), max(vals))
            else:
                try:
                    K.inv(x)
                except mod.Fail:
                    pass
                else:
                    raise ValueError('interval accepted through zero')
        encl(K.idot(xs, ys), F(A, S), F(B, S))
    print('exact endpoints', K.P, 2000, 'five-term products and primitive operations passed', flush=True)


def contains(a, x, S, *msg):
    # Decimal oracle for cross-checks. 240 working digits with central differences below.
    # Allow an absolute 1e-70 tolerance only when comparing with a zero-radius ball.
    # Otherwise require containment in the actual ball.
    check(a[1] >= 0 and abs(x * S - a[0]) <= (a[1] if a[1] else S * D('1e-70')), 'reference outside', a, x, *msg)



def divided(num, den):
    # coefficients of a quotient. Remove the common simple zero first when needed.
    if not den[0]:
        check(not num[0] and den[1], num, den)
        return divided(num[1:], den[1:])
    q = []
    for i in range(len(den)):
        q.append((num[i] - sum((den[i - j] * q[j] for j in range(i)))) / den[0])
    return q


def rates_linear(v, n):

    def el(z, d):
        e = z.exp()
        return [e * d ** i / factorial(i) for i in range(n + 2)]

    def psi(off):
        z = (off - v) / 10
        d = -D(8) / 5
        den = el(z, d)
        den[0] -= 1
        return divided([z, d] + [0] * n, den)[:n + 1]
    am = psi(25)
    an = [c / 10 for c in psi(10)]
    bm = [4 * c for c in el(-v / 18, -D(16) / 18)]
    bn = [c / 8 for c in el(-v / 80, -D(16) / 80)]
    ah = [7 * c / 100 for c in el(-v / 20, -D(16) / 20)]
    den = el((30 - v) / 10, -D(8) / 5)
    den[0] += 1
    bh = divided([D(1)] + [0] * (n + 1), den)
    plus = lambda a, b: [a[i] + b[i] for i in range(n + 1)]
    return (an, plus(an, bn), am, plus(am, bm), ah[:n + 1], plus(ah, bh))


def rate_checks(K):
    n = 35
    S = K.ONE
    for a in range(-96, 97):
        z = D(a) / 8
        exp = z.exp()
        contains(K.exp_q(a, 8), exp, K.ONEQ, z)
        last = None
        for i, cn in enumerate(K.E_coeffs(a, 8, n)):
            val = (exp / factorial(i) - (last if i else 1)) / z if z else D(1) / factorial(i + 1)
            contains(cn, val, K.ONEQ, z, i)
            last = val
    cases = [(u * S, u * S) for u in (-95, -12, 0, 5, 10, 25, 100, 130)]
    cases += [(u * S - S // 4, u * S + S // 4) for u in (10, 25, 30)]
    for _ in range(60):
        lo = rng.randint(-14 * S, 114 * S)
        cases.append((lo, lo + rng.choice([0, 0, 1, rng.randint(0, 5 * S)])))
    count = 0
    for lo, hi in cases:
        balls = K.rate_coeffs(lo, hi, n)
        for v in sorted({lo, hi, (hi + lo) // 2}):
            count += 1
            for i, series in enumerate(rates_linear(D(v) / S, n)):
                for j, x in enumerate(series):
                    contains(balls[i][j], x, S, K.P, v, i, j)
    print('rate checks', K.P, 'passed for 193 exponential and integral arguments,', count, 'voltage samples, orders 0..35', flush=True)


def scalar_series(state, h, n):
    """Independent formal recurrence. exp(g) uses (exp(g))'=g' exp(g).
    The HH rate quotients use direct (e^z - 1) division, no truncated powers of (u-u0)/16.
    """
    u, m, r, w, j = [[q] for q in state]

    def coef(a, b):
        k = len(a) - 1
        return sum((a[l] * b[k - l] for l in range(k + 1)))

    def prod_entry(out, a, b):
        out.append(coef(a, b))

    def exp_entry(out, offset, den):
        k = len(u) - 1
        out.append(((offset - u[0]) / den).exp() if not k else -sum((i * u[i] * out[k - i] for i in range(1, k + 1))) / (k * den))

    def quot_entry(out, a, b, off):
        k = len(u) - 1
        out.append((a - sum((out[l] * b[k - l] for l in range(k)))) / (b[0] + off))
    em, en, eh, exm, exn, exh = ([], [], [], [], [], [])
    am, an, bh = ([], [], [])
    m2, m3, m3w, n2, n4 = ([], [], [], [], [])
    for k in range(n):
        for a, off, d in ((em, 25, 10), (en, 10, 10), (eh, 30, 10), (exm, 0, 18), (exn, 0, 80), (exh, 0, 20)):
            exp_entry(a, off, d)
        quot_entry(am, ((25 if not k else 0) - u[-1]) / 10, em, -1)
        quot_entry(an, ((10 if not k else 0) - u[-1]) / 100, en, -1)
        quot_entry(bh, D(0 if k else 1), eh, 1)
        prod_entry(m2, m, m)
        prod_entry(m3, m2, m)
        prod_entry(m3w, m3, w)
        prod_entry(n2, r, r)
        prod_entry(n4, n2, n2)
        du = (
            (j[0] if not k else 0)
            - 120 * (coef(m3w, u) - 115 * m3w[k])
            - 36 * (coef(n4, u) + 12 * n4[k])
            - D('0.3') * (u[k] - (D('10.613') if not k else 0))
        )
        dm = am[k] - coef(am, m) - 4 * coef(exm, m)
        dr = an[k] - coef(an, r) - coef(exn, r) / 8
        dw = D('0.07') * (exh[k] - coef(exh, w)) - coef(bh, w)
        for y, q in ((u, du), (m, dm), (r, dr), (w, dw)):
            y.append(h * q / (k + 1))
    return [z for row in zip(u, m, r, w) for z in row]


def taylor_checks(K):
    S = K.ONE
    if K.P == 92:
        n, alg = (11, mod.ALG)
    elif K.P == 128:
        n, alg = (24, K.ALG_B)
    else:
        n, alg = (35, K.ALG_C)
    samples = 0
    eps = D('1e-42')
    offset = [D(c) / 16 for c in (9, -2, 5, -3, 1)]
    basis = [[D(int(i == j)) for i in range(5)] for j in range(5)]
    for u0 in ('-9', '4.5', '9.5', '10.5', '20', '24.5', '25.5', '82', '99'):
        v = list(map(D, [u0, '.125', '.375', '.4375', '7.875']))

        def calc(a=0, b=0, k=0):
            state = [q + eps * (a * o + b * e) for q, o, e in zip(v, offset, basis[k])]
            return scalar_series(state, D(1) / 16, n)
        reference = [calc()]

        def first(plus, minus):
            return [(a - b) / (2 * eps) for a, b in zip(plus, minus)]
        if K.P != 92:
            reference.append(first(calc(1), calc(-1)))
        if K.P != 192:
            for j in range(4 if K.P == 92 else 5):
                reference.append(first(calc(0, 1, j), calc(0, -1, j)))
        if K.P == 128:
            for j in range(5):
                reference.append(first(first(calc(1, 1, j), calc(1, -1, j)), first(calc(-1, 1, j), calc(-1, -1, j))))
        check(len(reference) == alg[0])
        if K.P == 92:
            columns = [v] + basis[:4]
        elif K.P == 128:
            # State, prescribed tangent, five coordinate directions and five mixed derivatives.
            columns = [v, offset] + basis + [[D(0)] * 5] * 5
        else:
            columns = [v, offset]
        xj = [[(int(q * S), 0) for q in row] for row in zip(*columns, strict=True)]

        def compare(n, alg, xj, reference):
            ts = K.taylor(xj[:4], xj[4], 1, 4, n, alg)
            for k in range(n + 1):
                for axis in range(4):
                    for q, ref in enumerate(reference):
                        contains(ts[k][axis][q], ref[4 * k + axis], S, 'Taylor', K.P, u0, k, axis, q)
            return 4 * (n + 1) * len(reference)
        samples += compare(n, alg, xj, reference)
        if K.P == 92:
            samples += compare(25, mod.SCAL, [[a[0]] for a in xj], [scalar_series(v, D(1) / 16, 25)])
    print('Taylor jets', K.P, 'passed', samples, 'coefficient tests for degrees 0..', n, 'and scalar to 25' if K.P == 92 else '', flush=True)

if __name__ == '__main__':
    for K in kerns:
        exact(K)
        rate_checks(K)
        taylor_checks(K)
```

### File `extra/python/check_all.py`

```python
"""Direct exact sparse-matrix check for all 27 edges in the audited run.py.
Run python3 -I check_all.py [path-to-run.py] from any working directory.
Records preconditioner rows and bounds by inserting two diagnostics in bind().
"""
from pathlib import Path
from types import SimpleNamespace
from fractions import Fraction as F
from itertools import product
import sys, runpy, hashlib, inspect
from concurrent.futures import ProcessPoolExecutor

src = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2] / 'original' / 'run.py'
if __name__ == '__main__':
    print('run.py sha256', hashlib.sha256(src.read_bytes()).hexdigest(), flush=True)

m = SimpleNamespace(**runpy.run_path(src))


def check(flag, *msg):
    if not flag:
        raise ValueError(*msg)

s = m.S
r = range(4)


def rational_inverse(a):
    a = [[F(c, s) for c, err in row] + [F(int(i == j)) for j in r] for i, row in enumerate(a)]
    for i in r:
        a[i] = [x / a[i][i] for x in a[i]]
        for j in r:
            if j != i:
                a[j] = [x - y * a[j][i] for x, y in zip(a[j], a[i])]
    return [row[4:] for row in a]

einv = rational_inverse(m.E)
for i, j in product(r, repeat=2):
    c, d = m.Ei[i][j]
    check(abs(c - einv[i][j] * s) <= d, 'interval inverse')


def dot(a, b, output):
    c = sum((v * t[0] for v, t in zip(a, b)))
    d = sum((abs(v) * t[1] for v, t in zip(a, b)))
    check(abs(c - output[0]) + d <= output[1], 'chart transform', output, c, d)


def chart(ds, pre):
    for i, j in product(r, repeat=2):
        if j == 0:
            check(ds[0][0][i][0] == m.Z, 'auxiliary derivative')
        else:
            dot([F(row[j][0], s) for row in m.E], pre[0][0][i], ds[0][0][i][j])
        dot(einv[i], [row[j] for row in pre[-1][0]], ds[-1][0][i][j])
    for i in r:
        dot(einv[i], pre[-1][1], ds[-1][1][i])


def direct(ds, id, end, Rm):
    n = len(ds)
    N = 4 * n
    # Record the actual test preconditioner, with no changes to arithmetic.
    code = inspect.getsource(m.bind)
    code = code.replace('                res +=', '                recorded[4*i+k][4*j:4*j+4] = v\n                res +=')
    code = code.replace('    return max(', '    bounds.extend(norms)\n    return max(')
    recorded = [[None] * N for _ in range(N)]
    bounds = []
    context = dict(vars(m), recorded=recorded, bounds=bounds)
    exec(code, context)
    pre = list(ds)
    mu = context['bind'](ds, id, end, Rm)
    chart(ds, pre)
    check(len(bounds) == N and len(recorded) == N, 'row counts')
    check(all((len(row) == N and None not in row for row in recorded)), 'recording error')
    # Construct F=(target - phi) for all time blocks, including the three external columns.
    # All entries are integers representing numerators at fixed denominator 2^92 = s.
    y0 = m.radii(id)
    p = [y0[2], y0[3], m.radii(end)[1]]
    R = y0 + Rm * (n - 1) + p
    df = []
    residual = []
    for j, (A, b) in enumerate(ds):
        for k in r:
            if j == n - 1:
                col = k if k != 1 else N + 2
            else:
                col = 4 * (j + 1) + k
            terms = [(col, s, 0)]
            for l, (c, d) in enumerate(A[k]):
                if j:
                    col = 4 * j + l
                elif l == 0:
                    continue
                elif l == 1:
                    col = 1
                else:
                    col = N + l - 2
                terms.append((col, -c, d))
            df.append(terms)
            residual.append((-b[k][0], b[k][1]))
    maxppm = 0
    worst = None
    for i, row in enumerate(recorded):
        # Compute the interval linear forms G F(0) and [I 0] - G D_(y,p) F,
        # retaining a separate integer radius for each matrix entry.
        c = [0] * (N + 3)
        d = [0] * (N + 3)
        c[i] = s * s
        a = b = 0
        for v, (t, err), terms in zip(row, residual, df, strict=True):
            a += v * t
            b += abs(v) * err
            for j, f, g in terms:
                c[j] -= v * f
                d[j] += abs(v) * g
        numerator = (abs(a) + b) * s + sum(((abs(t) + err) * w for t, err, w in zip(c, d, R, strict=True)))
        denominator = R[i] * s * s
        num, den = bounds[i]
        check(den == denominator and numerator <= num, 'underestimated row', i)
        ppm = (1000000 * numerator + denominator - 1) // denominator
        if ppm > maxppm:
            maxppm = ppm
            worst = (i, numerator, denominator)
    check(maxppm <= mu, 'underestimated normalized bound', maxppm, mu)
    check(maxppm == mu, 'different ceilings', maxppm, mu)
    print('PASS', id, 'to', end, 'matrix', N, 'x', N + 3, 'direct and original ceiling', mu, 'ppm. First row at that ceiling', worst[0], flush=True)
    global result
    result = (N, mu)
    return mu

m.run.__globals__['bind'] = direct


def run_edge(edge):
    i, j = edge
    n, m0 = (11, 24) if i == 7 else (10, 18)
    m.run(i, j, 1, 4, n, m0)
    return result

if __name__ == '__main__':
    edges = [(0, 0)] + [(i, (i + 1) % 26) for i in range(26)]
    with ProcessPoolExecutor(max_workers=2) as pool:
        results = list(pool.map(run_edge, edges))
    print('PASS', len(results), 'edges,', sum((n for n, q in results)), 'rows,', sum((n * (n + 3) for n, q in results)), 'Jacobian entries, max ppm', max((q for n, q in results)))
```

### File `extra/quartic/adversarial.py`

```python
#!/usr/bin/env python3
"""Create an intentionally more conservative variant of Verification II for review."""
from pathlib import Path
import sys

source=Path(sys.argv[1] if len(sys.argv)==2 else Path(__file__).resolve().parents[2] / "original" / "note.md").read_text()
for name in ['tm_gen.py','tm_verify.cpp']:
    body=source.split('#### `'+name+'`\n\n```')[1].split('\n',1)[1].split('\n```')[0]+'\n'
    Path(name).write_text(body)
s=Path('tm_verify.cpp').read_text()
def replace(a,b):
    global s
    if a not in s: raise ValueError(a)
    s=s.replace(a,b)
# Outward pads increased tenfold. The cumulative relative coefficient allowances
# for TM arithmetic, scalar exponentials, and basis changes are enlarged 32-fold.
for a,b in [
    ('1.000000001','1.00000001'),('1.e-260','1.e-200'), ('fabs(x)*1.e-9','fabs(x)*1.e-8'),
    ('abs(c)*3e-16','abs(c)*96e-16'),('1.5e-16','48e-16'),('4e-16*m','128e-16*m'),
    ('1.e-14*','32.e-14*'),('2.e-15*a','64.e-15*a'),('2e-15);','64e-15);'),
    ('norm(N)*2e-16','norm(N)*64e-16'), ('d.r=1.e-23','d.r=32.e-23'),('8e-18','256e-18'),('8.e-18','256.e-18'),
    ('1.e-11*m','32.e-11*m')
]:
    replace(a,b)
replace('charts();','req(feclearexcept(FE_ALL_EXCEPT)==0,"clear"); charts();')
replace('FE_OVERFLOW|FE_INVALID|FE_DIVBYZERO','FE_UNDERFLOW|FE_OVERFLOW|FE_INVALID|FE_DIVBYZERO')
replace('boxes++;total+=ret.step+1;', '''boxes++;total+=ret.step+1;
  fprintf(stderr,"%d,%d,%d", side,face,depth);
  for(double t:b.c)fprintf(stderr,",%.17g",t);
  for(double t:b.r)fprintf(stderr,",%.17g",t);
  for(auto z:x.c)fprintf(stderr,",%.17g,%.17g",z.lo,z.hi);
  fprintf(stderr,",%.17g,%.17g\\n",x.time.lo,x.time.hi);''')
Path('adversarial.cpp').write_text(s)
```

### File `extra/quartic/audit.py`

```python
#!/usr/bin/env python3
"""Check each logged tiling by exact arithmetic, then probe its interval claims numerically."""
import csv, json, itertools, subprocess, sys
from pathlib import Path
from decimal import Decimal as D, getcontext
from collections import defaultdict
getcontext().prec=75
raw=Path('tm_gen.py').read_text().split("q=json.loads(r'''")[1].split("'''")[0]
chart=json.loads(raw,parse_float=D)
A,E=chart['A'],chart['E']
def det(a,b,c):
    return sum(a[i]*(b[i-2]*c[i-1]-c[i-2]*b[i-1]) for i in range(3))
cols=list(zip(*E))
den=det(*cols)
assert D('-.067')<den<D('-.066')
def project(hit):
    v=[x-y for x,y in zip(hit,A)]
    return tuple(det(*[v if i==j else col for j,col in enumerate(cols)])/den for i in range(3))+(hit[-1],)
def horner(a,t):
    s=0
    for c in reversed(a): s=c+t*s
    return s
def y0(key):
    side,eta,xi,zeta,lam=key
    ch=chart['hsets'][side]
    c1=horner(ch['z_coeffs_in_s'],eta)+xi*horner(ch['w_coeffs_in_s'],eta)
    c2=D('.0028')*eta-D('.002')
    c3=D('1e-6')*zeta
    return (D('7.8575827403')+D('1e-8')*lam,)+tuple(a+w*c1+x*c2+y*c3 for a,(w,x,y) in zip(A,E))

def check_tiling(rows):
    assert rows
    for side,face in itertools.product([0,1],[-1,0,1]):
        tiles=[(eta-a,eta+a,xi-b,xi+b) for s,f,eta,xi,a,b,_,_ in rows if (side,face)==(s,f)]
        ticks=sorted(set(x for t in tiles for x in t[:2]))
        assert (ticks[0],ticks[-1])==(-1,1)
        for left,right in zip(ticks,ticks[1:]):
            slices=sorted((x,y) for l,r,x,y in tiles if l<=left and r>=right)
            if face:
                assert slices==[(face,face)]
            else:
                assert slices[0][0]==-1 and slices[-1][1]==1 and all(a[1]==b[0] for a,b in zip(slices,slices[1:]))
        print('tiling OK',side,face,'leaves',len(tiles))
def parse(path):
    rows=[]
    for line in csv.reader(Path(path).read_text().splitlines()):
        s,f,depth=map(int,line[:3])
        eta,xi,zeta,a,b,c=map(D,line[3:9])
        assert s in (0,1) and f in (-1,0,1) and 0<=depth<=8
        assert zeta==0 and c==1 and a>0 and ((b>0 and not f) or (f and xi==f and b==0))
        for x in (eta,xi,a,b):assert (x*8192)%1==0
        assert a*(b if not f else 1)==D(1)/((16<<s)*(1 if f else 8<<s)*(2**depth))
        # %.17g round-trips each binary64. Store the exact binary value, not its printed approximation.
        bounds=list(map(lambda v:D.from_float(float(v)),line[9:]))
        lo,hi=bounds[::2],bounds[1::2]
        assert len(lo)==len(hi)==4 and all(x<=y for x,y in zip(lo,hi))
        assert D('-.0048')<lo[1] and hi[1]<D('.0008')
        assert D('-1e-6')<lo[2] and hi[2]<D('1e-6')
        assert 15+2*s<lo[3] and hi[3]<17+2*s
        if f:
            if f*(-1 if s else 1)==1:assert lo[0]>D('4.2e-5')
            else:assert hi[0]<D('-4e-6')
        rows.append((s,f,eta,xi,a,b,lo,hi))
    return rows

def run(keys,step):
    data=''.join(' '.join(map(str,y0(key)))+'\n' for key in keys)
    out=subprocess.run(['./shoot',step],input=data,text=True,capture_output=True,check=True)
    values=[project(list(map(D,line.split()))) for line in out.stdout.splitlines()]
    return dict(zip(keys,values,strict=True))
def test(rows):
    probes=defaultdict(list)
    incidences=0
    for i,(s,f,eta,xi,a,b,lo,hi) in enumerate(rows):
        for corner in itertools.product((eta-a,eta+a),sorted({xi-b,xi+b}),[-1,1],[-1,1]):
            probes[(s,*corner)].append(i)
            incidences+=1
        probes[(s,eta,xi,0,0)].append(i)
    print('corner incidences',incidences,'center incidences',len(rows),'unique ODE probes',len(probes), flush=True)
    values=run(probes,'.125')
    slack=[D(100)]*4
    mincase=[None]*4
    for key,indices in probes.items():
        y=values[key]
        for i in indices:
            lo,hi=rows[i][-2:]
            for j,v in enumerate(y):
                d=min(v-lo[j],hi[j]-v)
                if d<slack[j]: slack[j]=d; mincase[j]=key
                assert d>0, (key,i,j,v,lo[j],hi[j])
    print('smallest enclosure margins (c1,c2,c3,time)',*map(float,slack))
    second=run(list(dict.fromkeys(mincase+list(probes)[::29])),'.0625')
    diff=[max(abs(y[j]-values[key][j]) for key,y in second.items()) for j in range(4)]
    print('step-halving checks',len(second),'max changes',*map(float,diff))
    assert all(100*d<s for d,s in zip(diff,slack))
    for s in (0,1):
        ys=[v for key,v in values.items() if key[0]==s]
        print('side',s,'observed T',float(min(y[3] for y in ys)),float(max(y[3] for y in ys)),'max |c3|',float(max(abs(y[2]) for y in ys)))
    print('PASS (trajectory probes are numerical checks only)')
if __name__=='__main__':
    rows=parse(sys.argv[1])
    check_tiling(rows)
    print('Exact checks passed',len(rows),'accepted leaves',flush=True)
    if "--tiling" not in sys.argv[2:]:
        test(rows)
```

### File `extra/quartic/local_tests.py`

```python
"""Independent stress tests of actual compiled TM arithmetic with rational/dyadic oracles."""
from fractions import Fraction as F
import ctypes as C
from random import Random
from decimal import Decimal, getcontext
import re
from pathlib import Path
from itertools import product
import sys
getcontext().prec=90
rng=Random(41017)
lib=C.CDLL('./probe.so')
array=C.c_double*300
def test(kind,X,y):
    out=array()
    assert lib.testTM(kind,array(*X),array(*y),out)==1
    return [F(v) for v in out][:300 if kind==5 else 75]
def coeffs(scalar):
    return [scalar]+[rng.uniform(-1,1)*2.**rng.randint(-126,-10) for _ in range(73)]+[rng.random()*2.**rng.randint(-95,-30)]
# Derive the map of *indices* to monomials from generated code instead of import tm_gen.py.
# Then require that every product appears exactly once in the expected slot.
conv=Path('tm_model.h').read_text().splitlines()
ex=[(0,0,0,0)]+[tuple(int(i==j) for i in range(4)) for j in range(4)]
observed={}
for k,line in enumerate(l for l in conv if l.startswith('r[')):
    assert line.startswith('r[%d]='%k)
    for i,j in re.findall(r'a\[(\d+)\]\*b\[(\d+)\]',line):
        i,j=int(i),int(j)
        assert (i,j) not in observed
        observed[i,j]=k
        if min(i,j)>0:
            v=tuple(x+y for x,y in zip(ex[i],ex[j]))
            if k==len(ex):ex.append(v)
            else:assert v==ex[k]
assert len(ex)==len(set(ex))==70
assert set(ex)=={v for v in product(range(5),repeat=4) if sum(v)<=4}
assert [sum(k for k in map(lambda p:int(sum(p)<i),ex)) for i in range(6)]==[0,1,5,15,35,70]
for i,a in enumerate(ex):
    for j,b in enumerate(ex):
        v=tuple(x+y for x,y in zip(a,b))
        if sum(v)<=4:assert observed[i,j]==ex.index(v)
        else:assert (i,j) not in observed
for i in range(70,74):observed[i,0]=observed[0,i]=i
print('all 70 monomials and',len(observed)-8,'retained products correct')
def prod_required(x,y,z):
    # Exact l1 bound on x*y-z with z's own radius omitted.
    q=[-v for v in z[:-1]]
    missing=sum(map(abs,x))*sum(map(abs,y))
    for (i,j),k in observed.items():
        w=x[i]*y[j];q[k]+=w;missing-=abs(w)
    return sum(map(abs,q))+missing
def inv(M):
    b=[list(row)+[F(i==j) for j in range(4)] for i,row in enumerate(M)]
    for k in range(4):
        p=max(range(k,4),key=lambda i:abs(b[i][k]))
        b[k],b[p]=b[p],b[k]; diag=b[k][k]
        b[k]=[a/diag for a in b[k]]
        for j in range(4):
            if j!=k:b[j]=[x-b[j][k]*y for x,y in zip(b[j],b[k])]
    return [row[4:] for row in b]
def dec(q):return Decimal(q.numerator)/q.denominator
length=int(sys.argv[1]) if len(sys.argv)>1 else 50
for n in range(length):
    X=sum((coeffs(rng.uniform(-5,5)) for _ in range(4)),[])
    if n%3==0:
        for j in range(4): X[j*75+70:j*75+74]=[rng.random()*2**-20]*4
    y=coeffs(rng.uniform(.25,4.5))
    x=list(map(F,X[:75])); b=list(map(F,y))
    for op in range(2):
        z=test(op,X,y)
        assert sum(abs(p+(-1)**op*q-r) for p,q,r in zip(x[:-1],b[:-1],z[:-1]))+x[-1]+b[-1]<=z[-1]
    z=test(2,X,y)
    assert prod_required(x,b,z)<=z[-1]
    z=test(3,X,y)
    residual=prod_required(b,z[:-1]+[0],x)+x[-1]
    assert residual<=z[-1]*(b[0]-sum(map(abs,b[1:])))
    z=test(4,X,y)
    for q in range(3):
        point=[rng.choice([-1,1]) for i in range(4)]
        signs=[(-1)**sum(e for e,w in zip(p,point) if w<0) for p in ex]+[rng.choice([-1,1]) for i in range(5)]
        arg=sum(a*s for a,s in zip(x,signs)); pred=sum(a*s for a,s in zip(z[:-1],signs))
        assert abs(dec(arg).exp()-dec(pred))<dec(z[-1])
    if n%4==0:
        for j in range(4):X[j*75+70:j*75+74]=[0]*4
    z=test(5,X,y)
    old=[list(map(F,X[i*75+70:i*75+75])) for i in range(4)]
    new=[z[i*75+70:i*75+74] for i in range(4)]
    for row in inv(new):
        norm=sum(abs(sum(row[i]*old[i][j] for i in range(4))) for j in range(4))+sum(abs(a)*v[-1] for a,v in zip(row,old))
        assert norm<=1
    p,q=rng.choice([(1,18),(1,80),(1,20),(-3617,10670622842880000),(1,rng.randint(1,17))])
    x=list(map(F,X[:75])); z=test(6,X,[p,q]); c=F(p,q)
    assert sum(abs(c*j-k) for j,k in zip(x[:-1],z[:-1]))+abs(c)*x[-1]<=z[-1]
print('Passed',length,'sets of rational checks for add/subtract/multiply/divide/basis reboxing/scaling and',3*length,'numerical exponential probes.')
```

### File `extra/quartic/original_trace.py`

```python
#!/usr/bin/env python3
from pathlib import Path
s=Path('tm_verify.cpp').read_text()
t=Path('adversarial.cpp').read_text()
s=s.replace('charts();','req(feclearexcept(FE_ALL_EXCEPT)==0,"clear"); charts();')
s=s.replace('FE_OVERFLOW|FE_INVALID|FE_DIVBYZERO','FE_UNDERFLOW|FE_OVERFLOW|FE_INVALID|FE_DIVBYZERO')
s=s.replace('boxes++;total+=ret.step+1;','boxes++;total+=ret.step+1;'+t.split('boxes++;total+=ret.step+1;')[1].split('  int j=face+1;')[0])
Path('baseline.cpp').write_text(s)
```

### File `extra/quartic/overlap.py`

```python
"""Exact compatibility check for simultaneous enclosures on all closed cells.
Use the Lean trace source(s) as arguments. No sampling and no float operations.
"""
from pathlib import Path
import re
import sys

def rectangles(filename):
    text = Path(filename).read_text()
    count = 0
    for side, part, body in re.findall(r'^def ([AB])(body|low|high) : Tree :=(.*?)^theorem', text, re.M | re.S):
        for domain, codomain in re.findall(r'\(\.leaf ⟨([0-9,-]+)⟩ ⟨([0-9,-]+)⟩\)', body):
            x0, x1, s0, s1 = map(int, domain.split(','))
            box = tuple(map(int, codomain.split(',')))
            if x0 > x1 or s0 > s1 or len(box) != 8:
                raise ValueError('invalid cell')
            yield side, x0, x1, s0, s1, box
            count += 1
    if count == 0 or count != text.count('(.leaf '):
        raise ValueError('unexpected trace format')

def compatible(paths):
    records = [r for p in paths for r in rectangles(p)]
    worst = [None]*4
    points = 0
    for side in 'AB':
        rows = [r for r in records if r[0]==side]
        xs = sorted({x for r in rows for x in r[1:3]})
        ss = sorted({s for r in rows for s in r[3:5]})
        if not xs or not ss or (min(xs),max(xs),min(ss),max(ss)) != (-8192,8192,-8192,8192):
            raise ValueError('wrong extent')
        for x in xs:
            stripe = [r for r in rows if r[1] <= x <= r[2]]
            for s in ss:
                boxes = [r[5] for r in stripe if r[3] <= s <= r[4]]
                if not boxes:
                    raise ValueError('vertex missing', side, x, s)
                for j in range(4):
                    low = max(b[2*j] for b in boxes)
                    high = min(b[2*j+1] for b in boxes)
                    if low >= high:
                        raise ValueError('no strict intersection', side,x,s,j,low,high)
                    if worst[j] is None or high-low < worst[j]:
                        worst[j] = high-low
                points += 1
    print('PASS', len(records), 'closed cells,', points, 'grid vertices, minimum widths in units of 1e-12', worst)

if __name__ == '__main__':
    if len(sys.argv) < 2:
        raise ValueError('supply one or more Lean trace paths')
    compatible(sys.argv[1:])
```

### File `extra/quartic/probe.cpp`

```cpp
#define main original_main
#include "tm_verify.cpp"
#undef main
#include <cstring>
#include <type_traits>
static_assert(std::is_trivially_copyable<TM>::value && sizeof(TM)==75*sizeof(double));
extern "C" int testTM(int kind,const double *a,const double *b,double *out) try {
    TM x[4], y, u;
    memcpy((void*)x,a,sizeof(x));memcpy((void*)&y,b,sizeof(y));
    switch(kind) {
        case 0: u=x[0]+y;break;
        case 1: u=x[0]-y;break;
        case 2: u=x[0]*y;break;
        case 3: u=divt(x[0],y);break;
        case 4: u=expt(x[0]);break;
        case 5: orthogonal(x);memcpy(out,(void*)x,sizeof(x));return 1;
        case 6: u=x[0]*(y.a[0]/y.a[1]);break;
        default: return -1;
    }
    memcpy(out,(void*)&u,sizeof(u));return 1;
} catch (fail){return 0;}
```

### File `extra/quartic/replay.sh`

```sh
#!/usr/bin/env bash
# Run from this directory. Supply the Round 3 verification note as the first argument.
set -euo pipefail
python3 adversarial.py "$@"
python3 original_trace.py
python3 tm_gen.py > tm_model.h
flags=(-std=c++17 -O3 -march=native -ffp-contract=off -fno-fast-math -Wall -Wextra)
g++ "${flags[@]}" -shared -fPIC probe.cpp -o probe.so
g++ "${flags[@]}" shoot.cpp -o shoot
g++ "${flags[@]}" baseline.cpp -o baseline
g++ "${flags[@]}" adversarial.cpp -o adversarial
python3 local_tests.py 300 | tee local_tests.log
./baseline > baseline.txt 2> baseline.csv
cat baseline.txt
python3 audit.py baseline.csv | tee baseline_audit.log
./adversarial > out.txt 2> leaves.csv
cat out.txt
python3 audit.py leaves.csv | tee stress_audit.log
```

### File `extra/quartic/shoot.cpp`

```cpp
// Independent, nonvalidated ODE probe. No Taylor-model code or generated chart header.
// Integrates the rest-relative Hodgkin-Huxley system with modified midpoint
// extrapolation through order 12 and a bracketed search for the first upward hit.
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <limits>
using F=long double;
using State=std::array<F,4>;
static_assert(std::numeric_limits<F>::digits>=64);
static inline F phi(F x) { return x==0?1:x/std::expm1(x); }
State rhs(const State &y, F I){
 const auto [v,m,n,h]=y;
 F sodium=120*m*m*m*h*(115-v), potassium=36*n*n*n*n*(-12-v), leak=.3L*(10.613L-v);
 return {I+leak+sodium+potassium,
         phi((25-v)/10)*(1-m)-4*std::exp(-v/18)*m,
         .1L*phi((10-v)/10)*(1-n)-std::exp(-v/80)*n/8,
         .07L*std::exp(-v/20)*(1-h)-h/(1+std::exp((30-v)/10))};
}
static inline State axpy(State y,F a,State b) {
 for(int j=0;j<4;j++) y[j]+=a*b[j];
 return y;
}
State advance(State y,F H,F I){
 constexpr int K=6;
 State extrap[K];
 auto d=rhs(y,I);
 for(int k=1;k<=K;++k){
   int n=k*2; F h=H/n;
   State prev=y,next=axpy(y,h,d);
   for(int l=1;l<n;++l){
      auto tmp=axpy(prev,2*h,rhs(next,I));
      prev=next; next=tmp;
   }
   State end=axpy(prev,h,rhs(next,I));
   for(int i=0;i<4;i++)extrap[k-1][i]=(end[i]+next[i])*.5L;
   for(int j=k-1;j>0;--j){
      F c=F(j*j)/(k*k-j*j);
      for(int i=0;i<4;i++)
        extrap[j-1][i]=extrap[j][i]+c*(extrap[j][i]-extrap[j-1][i]);
   }
 }
 return extrap[0];
}
int main(int argc,char**argv) {
 F H=argc>1?strtold(argv[1],nullptr):.125L;
 static constexpr F u=4.5L;
 F I,m,n,h;
 while(std::scanf("%Lf%Lf%Lf%Lf",&I,&m,&n,&h)==4){
   State y{u,m,n,h};
   bool below=false;
   if(rhs(y,I)[0]<=0)return 1;
   int down=0; F downspeed=0;
   for(int k=0;;k++){
     if(k*H>20)return 2;
     State end=advance(y,H,I);
     if(!below && end[0]<u) { ++down; below=true; downspeed=rhs(end,I)[0]; }
     else if(below && end[0]>=u) {
       F l=0,r=H;
       for(int j=0;j<52;++j) {
         F mid=(l+r)*.5L;
         auto est=advance(y,mid,I);
         if(est[0]>=u)r=mid; else l=mid;
       }
       auto hit=advance(y,(l+r)*.5L,I);
       if(down!=1||rhs(hit,I)[0]<=0||downspeed>=0)return 3;
       std::printf("%.22Lg %.22Lg %.22Lg %.22Lg\n",hit[1],hit[2],hit[3],(k*H+(l+r)*.5L));
       break;
     }
     y=end;
   }
 }
}
```

## Source notice for the return chart

The geometry proof adapts the chart coefficients of [Chase Hendrick](https://github.com/ChaseHendrick/hh-dynamics/tree/7c19e93d2c24bfd289e62b82dcbe0047a17dfe5e/work/chaos) using integer scaling, exact polynomial identities and bounds. The following notice and license apply to the adapted chart data.

```text
Hopf Bifurcations and Bistability in the Hodgkin-Huxley Equations at the 1952 Parameters:
programs and data.
Copyright 2026 Chase Hendrick
```

<details>
<summary>Apache License, Version 2.0</summary>

```text
                                 Apache License
                           Version 2.0, January 2004
                        http://www.apache.org/licenses/

   TERMS AND CONDITIONS FOR USE, REPRODUCTION, AND DISTRIBUTION

   1. Definitions.

      "License" shall mean the terms and conditions for use, reproduction,
      and distribution as defined by Sections 1 through 9 of this document.

      "Licensor" shall mean the copyright owner or entity authorized by
      the copyright owner that is granting the License.

      "Legal Entity" shall mean the union of the acting entity and all
      other entities that control, are controlled by, or are under common
      control with that entity. For the purposes of this definition,
      "control" means (i) the power, direct or indirect, to cause the
      direction or management of such entity, whether by contract or
      otherwise, or (ii) ownership of fifty percent (50%) or more of the
      outstanding shares, or (iii) beneficial ownership of such entity.

      "You" (or "Your") shall mean an individual or Legal Entity
      exercising permissions granted by this License.

      "Source" form shall mean the preferred form for making modifications,
      including but not limited to software source code, documentation
      source, and configuration files.

      "Object" form shall mean any form resulting from mechanical
      transformation or translation of a Source form, including but
      not limited to compiled object code, generated documentation,
      and conversions to other media types.

      "Work" shall mean the work of authorship, whether in Source or
      Object form, made available under the License, as indicated by a
      copyright notice that is included in or attached to the work
      (an example is provided in the Appendix below).

      "Derivative Works" shall mean any work, whether in Source or Object
      form, that is based on (or derived from) the Work and for which the
      editorial revisions, annotations, elaborations, or other modifications
      represent, as a whole, an original work of authorship. For the purposes
      of this License, Derivative Works shall not include works that remain
      separable from, or merely link (or bind by name) to the interfaces of,
      the Work and Derivative Works thereof.

      "Contribution" shall mean any work of authorship, including
      the original version of the Work and any modifications or additions
      to that Work or Derivative Works thereof, that is intentionally
      submitted to Licensor for inclusion in the Work by the copyright owner
      or by an individual or Legal Entity authorized to submit on behalf of
      the copyright owner. For the purposes of this definition, "submitted"
      means any form of electronic, verbal, or written communication sent
      to the Licensor or its representatives, including but not limited to
      communication on electronic mailing lists, source code control systems,
      and issue tracking systems that are managed by, or on behalf of, the
      Licensor for the purpose of discussing and improving the Work, but
      excluding communication that is conspicuously marked or otherwise
      designated in writing by the copyright owner as "Not a Contribution."

      "Contributor" shall mean Licensor and any individual or Legal Entity
      on behalf of whom a Contribution has been received by Licensor and
      subsequently incorporated within the Work.

   2. Grant of Copyright License. Subject to the terms and conditions of
      this License, each Contributor hereby grants to You a perpetual,
      worldwide, non-exclusive, no-charge, royalty-free, irrevocable
      copyright license to reproduce, prepare Derivative Works of,
      publicly display, publicly perform, sublicense, and distribute the
      Work and such Derivative Works in Source or Object form.

   3. Grant of Patent License. Subject to the terms and conditions of
      this License, each Contributor hereby grants to You a perpetual,
      worldwide, non-exclusive, no-charge, royalty-free, irrevocable
      (except as stated in this section) patent license to make, have made,
      use, offer to sell, sell, import, and otherwise transfer the Work,
      where such license applies only to those patent claims licensable
      by such Contributor that are necessarily infringed by their
      Contribution(s) alone or by combination of their Contribution(s)
      with the Work to which such Contribution(s) was submitted. If You
      institute patent litigation against any entity (including a
      cross-claim or counterclaim in a lawsuit) alleging that the Work
      or a Contribution incorporated within the Work constitutes direct
      or contributory patent infringement, then any patent licenses
      granted to You under this License for that Work shall terminate
      as of the date such litigation is filed.

   4. Redistribution. You may reproduce and distribute copies of the
      Work or Derivative Works thereof in any medium, with or without
      modifications, and in Source or Object form, provided that You
      meet the following conditions:

      (a) You must give any other recipients of the Work or
          Derivative Works a copy of this License; and

      (b) You must cause any modified files to carry prominent notices
          stating that You changed the files; and

      (c) You must retain, in the Source form of any Derivative Works
          that You distribute, all copyright, patent, trademark, and
          attribution notices from the Source form of the Work,
          excluding those notices that do not pertain to any part of
          the Derivative Works; and

      (d) If the Work includes a "NOTICE" text file as part of its
          distribution, then any Derivative Works that You distribute must
          include a readable copy of the attribution notices contained
          within such NOTICE file, excluding those notices that do not
          pertain to any part of the Derivative Works, in at least one
          of the following places: within a NOTICE text file distributed
          as part of the Derivative Works; within the Source form or
          documentation, if provided along with the Derivative Works; or,
          within a display generated by the Derivative Works, if and
          wherever such third-party notices normally appear. The contents
          of the NOTICE file are for informational purposes only and
          do not modify the License. You may add Your own attribution
          notices within Derivative Works that You distribute, alongside
          or as an addendum to the NOTICE text from the Work, provided
          that such additional attribution notices cannot be construed
          as modifying the License.

      You may add Your own copyright statement to Your modifications and
      may provide additional or different license terms and conditions
      for use, reproduction, or distribution of Your modifications, or
      for any such Derivative Works as a whole, provided Your use,
      reproduction, and distribution of the Work otherwise complies with
      the conditions stated in this License.

   5. Submission of Contributions. Unless You explicitly state otherwise,
      any Contribution intentionally submitted for inclusion in the Work
      by You to the Licensor shall be under the terms and conditions of
      this License, without any additional terms or conditions.
      Notwithstanding the above, nothing herein shall supersede or modify
      the terms of any separate license agreement you may have executed
      with Licensor regarding such Contributions.

   6. Trademarks. This License does not grant permission to use the trade
      names, trademarks, service marks, or product names of the Licensor,
      except as required for reasonable and customary use in describing the
      origin of the Work and reproducing the content of the NOTICE file.

   7. Disclaimer of Warranty. Unless required by applicable law or
      agreed to in writing, Licensor provides the Work (and each
      Contributor provides its Contributions) on an "AS IS" BASIS,
      WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or
      implied, including, without limitation, any warranties or conditions
      of TITLE, NON-INFRINGEMENT, MERCHANTABILITY, or FITNESS FOR A
      PARTICULAR PURPOSE. You are solely responsible for determining the
      appropriateness of using or redistributing the Work and assume any
      risks associated with Your exercise of permissions under this License.

   8. Limitation of Liability. In no event and under no legal theory,
      whether in tort (including negligence), contract, or otherwise,
      unless required by applicable law (such as deliberate and grossly
      negligent acts) or agreed to in writing, shall any Contributor be
      liable to You for damages, including any direct, indirect, special,
      incidental, or consequential damages of any character arising as a
      result of this License or out of the use or inability to use the
      Work (including but not limited to damages for loss of goodwill,
      work stoppage, computer failure or malfunction, or any and all
      other commercial damages or losses), even if such Contributor
      has been advised of the possibility of such damages.

   9. Accepting Warranty or Additional Liability. While redistributing
      the Work or Derivative Works thereof, You may choose to offer,
      and charge a fee for, acceptance of support, warranty, indemnity,
      or other liability obligations and/or rights consistent with this
      License. However, in accepting such obligations, You may act only
      on Your own behalf and on Your sole responsibility, not on behalf
      of any other Contributor, and only if You agree to indemnify,
      defend, and hold each Contributor harmless for any liability
      incurred by, or claims asserted against, such Contributor by reason
      of your accepting any such warranty or additional liability.

   END OF TERMS AND CONDITIONS

   APPENDIX: How to apply the Apache License to your work.

      To apply the Apache License to your work, attach the following
      boilerplate notice, with the fields enclosed by brackets "[]"
      replaced with your own identifying information. (Don't include
      the brackets!)  The text should be enclosed in the appropriate
      comment syntax for the file format. We also recommend that a
      file or class name and description of purpose be included on the
      same "printed page" as the copyright notice for easier
      identification within third-party archives.

   Copyright [yyyy] [name of copyright owner]

   Licensed under the Apache License, Version 2.0 (the "License");
   you may not use this file except in compliance with the License.
   You may obtain a copy of the License at

       http://www.apache.org/licenses/LICENSE-2.0

   Unless required by applicable law or agreed to in writing, software
   distributed under the License is distributed on an "AS IS" BASIS,
   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
   See the License for the specific language governing permissions and
   limitations under the License.
```

</details>
