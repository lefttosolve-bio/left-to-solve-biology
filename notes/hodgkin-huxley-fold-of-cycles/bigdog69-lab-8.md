# Request to the biology maintainers · Hodgkin–Huxley chaos stretch goal

The opening description of PR #304 describes Round 8. **Round 12 closes all 27 crossings.** At constant current density 7.8575827403 µA/cm² and throughout a neighborhood of that current, the space-clamped 1952 equations have a compact invariant set with positive topological entropy. The certified fold near 6.26 remains a separate question.

[Proposed Lean statement](https://github.com/bigdog69-lab/left-to-solve-biology/blob/9556239405ec7809c29a41cc9cdbc1c48acaae94/hh-entropy-review/proposed/Statements/hodgkin-huxley-positive-entropy.lean) · [Source package and independent replay instructions](https://github.com/bigdog69-lab/left-to-solve-biology/tree/9556239405ec7809c29a41cc9cdbc1c48acaae94/hh-entropy-review) · [Local axiom reports](https://github.com/bigdog69-lab/left-to-solve-biology/blob/9556239405ec7809c29a41cc9cdbc1c48acaae94/hh-entropy-review/logs/build.log#L2877-L2878)

Could the maintainers please review the following requests?

1. Consider registering the chaos stretch goal under its own Lean contract and reviewing the proposed statement for fidelity. Its definitions are identical to the ones used in `HH12.positive_entropy : HH12.RobustPositiveEntropy`.
2. Advise on a review path for the 1,797 Lean modules. The normal single-file workflow will not load the dependencies. The package supports a full rebuild and kernel replay from source.
3. Invite a verifier who was not involved in the proof to reproduce it and report the outcome on [PR #304](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/304). Please also check whether the GitHub workflow needs approval.

The local build and replay records are provided for inspection. Independent project sign-off is still requested.

---

# Round 12 update · Positive entropy for the Hodgkin–Huxley flow

The ten remaining crossings close the graph in [PR #304](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/304). **All 27 crossings and the entropy theorem are proved in Lean.** This note concerns the chaos stretch goal. The primary fold question remains separate. Results below the Round 11 heading record earlier stages.

[Round 12 proof sources](https://github.com/bigdog69-lab/left-to-solve-biology/blob/5a3e501d642eaee3cc19eae6647b4e0c9ab7016d/notes/hodgkin-huxley-fold-of-cycles/bigdog69-lab-12.md) · [Raw appendix with extractor](https://raw.githubusercontent.com/bigdog69-lab/left-to-solve-biology/5a3e501d642eaee3cc19eae6647b4e0c9ab7016d/notes/hodgkin-huxley-fold-of-cycles/bigdog69-lab-12.md) · SHA-256 `13bd5252111369c2a6ea6496425a768a1fdaf1d5ee126ddecdb19ccb54d6d8e5`

## Getting a local proof tree

The following shell commands download the pinned raw notes into an empty directory. The checksum authenticates the entry file relative to this submission. The extractor checks the seven earlier notes against their own pins. Inspect the short extractor before running it. It only unpacks files.

```sh
set -eu
base=https://raw.githubusercontent.com/bigdog69-lab/left-to-solve-biology
prefix=notes/hodgkin-huxley-fold-of-cycles/bigdog69-lab
i=5
for rev in \
  57fc0f28c803768bbd9a9071d11a893dcdf441b5 \
  1241da58bc56a90627db06f5f3de34b2fa7adf78 \
  1c5af8d6cbe328bd1e90af3365bce68b824b5a3c \
  e96d60d22f869cca08f6cd73df36adb7f13c6837 \
  815b5011fc0095238af4a1c9418e386ee57e9afe \
  b9ae20975269eb81bd3a6f1507e2b0b3016ab977 \
  e21cae0bbf0a6e6faf8ee4079efc0af1238de8c2 \
  5a3e501d642eaee3cc19eae6647b4e0c9ab7016d
do
  curl -fsSL "$base/$rev/$prefix-$i.md" -o "R$i.md"
  i=$((i+1))
done
echo '13bd5252111369c2a6ea6496425a768a1fdaf1d5ee126ddecdb19ccb54d6d8e5  R12.md' | sha256sum -c -
sed -n '/^## Extracting the Round 12 sources$/,$p' R12.md |
  sed -n '/^```python$/,/^```$/p' | sed '1d;$d' > extract12.py
```

In the same directory, run `python3 -I extract12.py R5.md R6.md R7.md R8.md R9.md R10.md R11.md R12.md kit`. Set `KIT` to the absolute path of `kit` and follow the reproduction instructions below.

# Robust positive topological entropy in the space-clamped Hodgkin–Huxley equations

This note addresses the **chaos stretch goal** of [hodgkin-huxley-fold-of-cycles](https://lefttosolve.com/biology/p/hodgkin-huxley-fold-of-cycles). It proves positive topological entropy for the first upward return map and for the **original differential equations in physical time**. The primary problem asks for a nondegenerate fold of periodic orbits near $6.26$ and remains separate.

## Statement

Use the space-clamped 1952 equations at 6.3 °C with constant current density $J$ in µA/cm² and time in ms. Let $u$ be voltage displacement in mV. Write $q(x)=x/(\exp x-1)$ with $q(0)=1$. The state order is $(u,m,n,h)$, the capacitance is 1 µF/cm² and the leak reversal is 10.613 mV. The system is

$$\begin{aligned}
\dot u &= J+120m^3h(115-u)-36n^4(u+12)+0.3(10.613-u),\\
\dot m &= q((25-u)/10)(1-m)-4e^{-u/18}m,\\
\dot n &= q((10-u)/10)(1-n)/10-e^{-u/80}n/8,\\
\dot h &= 0.07e^{-u/20}(1-h)-h/(1+e^{(30-u)/10}).
\end{aligned}$$

Set $J_0=78575827403/10^{10}=7.8575827403$ and $r=1097561494232327/10^{15}=1.097561494232327$. All logarithms below are natural.

**Theorem.** There exists $0<\delta\le 10^{-3}$ such that for every $J$ with $|J-J_0|\le\delta$ the following statements hold.

1. There is a nonempty compact invariant set $K_J\subset(-20,130)\times(0,1)^3$ carrying a jointly continuous flow $\Phi:\mathbb R\times K_J\to K_J$. Each orbit is a complete solution of the displayed system. The vector field is nowhere zero on $K_J$. Any complete solution of the equations with the same initial state agrees with this orbit, even without a prior bound on that solution.
2. There is a finite real rate $H_J$ such that, for **every** $\tau>0$, the time-$\tau$ map of this flow satisfies
   $$h_{\rm top}(\Phi_\tau)=\tau H_J,\qquad H_J\ge\frac{\log r}{16}>0.00581818\ {\rm nats/ms},\qquad \frac{1000 H_J}{\log 2}>8.39386\ {\rm bits/s}.$$
3. The upward section $C_J=\{x\in K_J:u=9/2,\ \dot u>0\}$ is nonempty and compact. The first upward return $P:C_J\to C_J$ is a homeomorphism with a continuous return time strictly between 15 and 19 ms. Any strictly intermediate contact with the section voltage has negative voltage derivative. One has
   $$0<\log r\ \le h_{\rm top}(P)<\infty.$$
   There is a continuous surjection $\pi:C_J\to\{0,1\}^{\mathbb Z}$ with $\pi\circ P^{26}=\sigma\circ\pi$, where $\sigma$ is the full two-sided shift.
4. Every bi-infinite itinerary in the directed graph below occurs along one complete solution, with the specified patch visits at consecutive upward returns. For every point of $K_J$, the proof locates all upward crossings in both time directions.

`StatementTwelve.lean` imports only Mathlib. It defines the equations and the target `HH12.RobustPositiveEntropy`. `HH12.same_equations` identifies the field used in the proof by definitional equality. `HH12.positive_entropy` proves the target without hypotheses, and `HH12.at_center` gives the exact current. `HH12.quantitative` combines the flow, section, coding, finiteness and numerical bounds on a common interval. See `FullDynamics`, `Quantified` and `AllTime` for the component statements. `HH12.section_entropy` and `HH12.binary_factor` specialize to $J_0$. The cover entropy is Mathlib's `Dynamics.coverEntropy`. The result on the invariant set uses the time map on the subtype $K_J$ with the entire subtype as domain.

The interval has no explicit positive numerical lower bound on its radius. In particular this result does **not** assert chaos at precisely $7.86$. It supplies neither a conjugacy nor an attracting-set or typical-initial-condition result. The entropy bound concerns the growth of distinguishable solution histories. It does not measure information transmission or predict a clinical outcome.

## From 17 to 27 crossings

The vertices are the 26 patches numbered 0 through 25. The arrows are $i\to i+1$ for $0\le i<25$, $25\to0$ and $0\to0$. An arrow gives a crossing property. Take **any** continuous path joining the marked opposite faces of the source patch. Some closed subinterval of its parameter has its first upward returns inside the target patch, joining the two marked target faces. The proof bounds the entire closed source strip, although individual launches can miss the target.

`HH11.remaining_iff` reduces this specific graph to the ten missing successor estimates. `HH12.last_ten` supplies those estimates, `HH12.all_edges` concludes `HH26.Tilted`, and `HH12.twenty_seven` checks the cardinality and equality of the list with the directed edge predicate. The name `HH11.pending` in that last statement is the historical list. Every member now has a proof.

The table gives strict bounds at $J_0$. In tilted source coordinates $(\nu,b,c)$ let $(a',b',c')$ be the ordinary inverse target coordinates at the actual first hit. The three thresholds needed are $1/2,1,1$, respectively. The last column bounds deviation from the source's dyadic reference time.

| Edge | $\lvert a'-3\nu/2\rvert$ | $\lvert b'\rvert$ | $\lvert c'\rvert$ | Time error (ps) |
|---|---:|---:|---:|---:|
| 10 → 11 | 0.042640 | 0.297491 | 0.012202 | 1.808 |
| 11 → 12 | 0.042545 | 0.290058 | 0.012198 | 1.755 |
| 12 → 13 | 0.042527 | 0.288030 | 0.012197 | 1.740 |
| 13 → 14 | 0.042523 | 0.287460 | 0.012197 | 1.736 |
| 14 → 15 | 0.042523 | 0.287299 | 0.012197 | 1.735 |
| 15 → 16 | 0.042522 | 0.287253 | 0.012197 | 1.735 |
| 16 → 17 | 0.042521 | 0.287240 | 0.012197 | 1.735 |
| 17 → 18 | 0.042522 | 0.287237 | 0.012197 | 1.735 |
| 18 → 19 | 0.042522 | 0.287236 | 0.012197 | 1.735 |
| 19 → 20 | 0.042521 | 0.287235 | 0.012197 | 1.735 |

`HH9.S10.certificate` through `HH9.S19.certificate` prove the estimates and the first-return assertions for these same launches. The first source takes 254 full steps of $1/16$ ms and a terminal window. Each other source takes 253 such steps and a terminal window. The generator supplies polynomial and matrix data. Lean verifies the enclosures and transmission between windows, including the removable rate singularity at 10 mV, and bounds the signed projections at the actual section time. The narrowest scalar check in the arithmetic audit is for the exponential in the $h$ rate at window 184 of source 11. The rounded-up ratio to its allowance is 0.993130.

## Why the closed graph implies entropy

Strict margins, joint continuity and compactness give one current neighborhood in which **all** arrows persist (`HH9.Stable.interval`). Its size is independent of itinerary length. Repeat the path crossing argument to obtain finite itineraries. Compactness in a product of section patches produces a consistent history indexed by all integers. The invariant section core consists of states having full return histories in the union of patches. This construction allows additional histories. The proof needs only the ones it constructs.

Patch 7 is separated from every other patch by more than $10^{-6}$ in the state metric. Starting at 0, a full tour and 26 self-loops both return to 0 after 26 steps. Only the tour visits 7 at step 7. Testing membership at times $26k+7$ for $k\in\mathbb Z$ gives the continuous, onto binary factor (`HH9.Coding.factor`). This works without disjointness of the other patches.

A stronger entropy bound uses **all** possible marker positions. Any binary word with successive ones at least 26 places apart is realized, extending the word by zeros outside the observation interval. Append a zero to a length-$n$ word, or pad a word of length $\max(n-25,0)$ with zeros and append a one. These give disjoint families at length $n+1$. Since $r^{26}\le r^{25}+1$, induction gives at least $r^n$ distinct length-$n$ words (`HH26.words`). Their trajectories separate at a marked return. The resulting bound on dynamical nets yields $h_{\rm top}(P)\ge\log r$ (`HH9.Stable.entropy_rate`, `HH12.restricted_return`).

## From return indices to physical time

One must compare trajectories at the **same elapsed times** even when their return times differ. The following steps perform that comparison.

* **Complete flow.** Sweep the compact section core along the closed intervals from launch to first return. This compact set is invariant. Existence, uniqueness and the invariant section histories give a jointly continuous time group, with nonvanishing field and exactly the stated upward section (`SweepTwelve`, `AllTimeTwelve`, `PhysicalTwelve`).
* **Matching return numbers.** At least 10 ms into a flight, a point close enough to an upward section state must have less than 1 ms left to its return, and its endpoint must be close to that section state. Otherwise a compactness argument would give an exact earlier upward contact (`gap_dist`). If two previous return times differ by less than 1 ms, the first of the two next returns occurs more than 14 ms into the other flight. Apply the same bound again. Thus uniform closeness during observation keeps corresponding visits synchronized without a growing error (`sync_within`).
* **Time per observed word.** On the graph-coded subsystem a potential $p(i)\in[0,3]$ ms satisfies $T_i+\eta\le 16+p(j)-p(i)$ on every permitted edge $i\to j$. Here $T_i+\eta$ bounds the flight time throughout the common current interval. The offsets cancel in a sum. The $k$th return occurs by $16k+3$ ms, so all observations indexed $0,\ldots,n-1$ fit in $16n$ ms (`Budget.duration`, `fast`). This permits individual flights longer than 16 ms.
* **Fixed sampling.** Uniform continuity on a compact time strip controls each gap between sufficiently close samples. At spacing $\tau>0$, $\lceil16n/\tau\rceil$ samples suffice, including control from the last sample through the endpoint. The separated-set argument and the growth-rate comparison with this ceiling give $h_{\rm top}(\Phi_\tau)\ge(\tau/16)\log r$ (`flow_lower`). Comparing two arbitrary positive sampling intervals in both directions gives the exact linear scaling (`clock_scale`).
* **Finite bounds.** A Lipschitz estimate on a one-millisecond step and a four-dimensional grid bound the exponential growth of separated sets from above (`finite_tick`). The comparison using 19 ms on the entire core then bounds the section entropy from above (`return_finite`). `AllTime.rate` proves both decimal inequalities using explicit bounds on logarithms.

## Reproduction

Use Python 3.12, Lean 4.33.1 (commit `819816b2e0a3bf405af45ae5c7af2491d8f5bee6`) and Mathlib commit `0df444a360eaa60ab8c11dca51a86af692955474`. The Python scripts use the standard library. Build Mathlib first. A partial Mathlib build must include `Mathlib.Dynamics.TopologicalEntropy.Semiconj`. The kit has four directories, `r9`, `round10`, `round11` and `round12`. The standalone source appendix supplies an extractor for rebuilding these inputs from the raw notes. Set `KIT` to their absolute parent path and `WORK` to a fresh absolute directory name. Run from the built Mathlib checkout.

```sh
lake env python3 -I "$KIT/round12/check12.py" "$KIT/r9" "$KIT/round10" "$KIT/round11" "$WORK" --all
python3 -I "$KIT/round12/num/audit12.py" "$KIT/r9" "$WORK/formal"
```

The first command reconstructs the 950 earlier modules, generates 830 new flight modules and copies the 17 new handwritten modules. It checks all 1,797 source hashes, compiles with warnings as errors and replays all modules with `leanchecker`. Omit `--all` to replay only the 847 new modules after compiling everything. Use `--stage-only` for reconstruction and source checks alone. Use `--resume` only with a trusted interrupted build. `JOBS` controls compilation concurrency. Allow space for about 10 GB of compiled proof objects in addition to the Lean and Mathlib installation.

The local verification combined the previously checked modules with fresh compilation and separate kernel replay of the 847 additions. The final axiom reports list only `propext`, `Classical.choice` and `Quot.sound`. The second command independently audits the new arithmetic using 2,541 windows, 2,531 links and 40,656 residuals in each of three families. It rejects 200 targeted mutations and 53,916 smaller positive degree choices under the specified endpoint-preserving truncation rule. These tests check the numerical data and do not enter the logical assumptions of the theorem.

The coordinates derive from [Chase Hendrick's hh-dynamics](https://github.com/ChaseHendrick/hh-dynamics/tree/7c19e93d2c24bfd289e62b82dcbe0047a17dfe5e), copyright 2026 Chase Hendrick, Apache-2.0. See `r9/full/NOTICE.txt`. This work extends [#287](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/287), [#292](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/292), [#297](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/297) and [#304](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/304).

## Lean statement and entry point for Round 12

The source appendix linked above contains the imports or deterministic instructions to regenerate them.

### `StatementTwelve.lean`

```lean
import Mathlib.Dynamics.TopologicalEntropy.CoverEntropy
import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.SpecialFunctions.ExpDeriv

/-!
# Standalone statement of the positive entropy result

This file imports only Mathlib. Coordinates are voltage displacement u in
mV followed by (m,n,h). Time is in ms. The constant current density J is in
µA/cm². The membrane capacitance is 1 µF/cm² and the temperature is 6.3 °C.
The two activation rates have their continuous values at zero argument.
The entropy is Mathlib's topological cover entropy, with natural logs.
-/

noncomputable section
namespace HH12

def quotient (x : ℝ) : ℝ := if x = 0 then 1 else x / (Real.exp x - 1)

def equations (J : ℝ) (z : ℝ × ℝ × ℝ × ℝ) : ℝ × ℝ × ℝ × ℝ :=
  let u := z.1
  let m := z.2.1
  let n := z.2.2.1
  let h := z.2.2.2
  (J + 120*m^3*h*(115-u) - 36*n^4*(u+12) + (3/10)*(10613/1000-u),
   quotient ((25-u)/10)*(1-m) - 4*Real.exp (-u/18)*m,
   quotient ((10-u)/10)/10*(1-n) - Real.exp (-u/80)*n/8,
   (7/100)*Real.exp (-u/20)*(1-h) - h/(1+Real.exp ((30-u)/10)))

/-- A compact nonempty invariant set carrying a complete, regular flow
of the original equations. Entropy is measured on the set itself.
The lower bound is linear in the length of the sampling period. -/
def PositiveEntropy (J : ℝ) : Prop :=
  ∃ K : Set (ℝ × ℝ × ℝ × ℝ), K.Nonempty ∧ IsCompact K ∧
    (∀ z ∈ K, (-20 < z.1 ∧ z.1 < 130) ∧ (0 < z.2.1 ∧ z.2.1 < 1) ∧
      (0 < z.2.2.1 ∧ z.2.2.1 < 1) ∧ (0 < z.2.2.2 ∧ z.2.2.2 < 1)) ∧
    ∃ F : ℝ → K → K, Continuous (Function.uncurry F) ∧
      (∀ x, F 0 x = x) ∧ (∀ s t x, F (s+t) x = F t (F s x)) ∧
      (∀ x t, HasDerivAt (fun u => (F u x).val) (equations J (F t x).val) t ∧
        equations J (F t x).val ≠ 0) ∧
      (∀ x : K, ∀ y : ℝ → ℝ × ℝ × ℝ × ℝ, y 0 = x.val →
        (∀ t, HasDerivAt y (equations J (y t)) t) → ∀ t, y t = (F t x).val) ∧
      ∀ τ : ℝ, 0 < τ →
        0 < ((τ/16 * Real.log (1097561494232327/10^15) : ℝ) : EReal) ∧
        ((τ/16 * Real.log (1097561494232327/10^15) : ℝ) : EReal) ≤
          Dynamics.coverEntropy (F τ) Set.univ ∧
        Dynamics.coverEntropy (F τ) Set.univ = (τ : EReal) * Dynamics.coverEntropy (F 1) Set.univ

def RobustPositiveEntropy : Prop :=
  ∃ δ : ℝ, 0 < δ ∧ δ ≤ 1/1000 ∧
    ∀ J : ℝ, |J - 78575827403/10^10| ≤ δ → PositiveEntropy J

end HH12
```

### `RoundTwelve.lean`

```lean
import AssemblyTwelve
import FlightX10
import FlightX11
import FlightX12
import FlightX13
import FlightX14
import FlightX15
import FlightX16
import FlightX17
import FlightX18
import FlightX19

/-!
# Robust positive topological entropy for the Hodgkin–Huxley equations

StatementTwelve imports only Mathlib and defines the ODE and the target
RobustPositiveEntropy. No crossing or dynamical hypothesis remains.
-/
noncomputable section
namespace HH12
open HHHit HH26 HHSection HH8 HH9 Set Dynamics

theorem last_ten : Ten :=
  ⟨S10.crossing,S11.crossing,S12.crossing,S13.crossing,S14.crossing,
    S15.crossing,S16.crossing,S17.crossing,S18.crossing,S19.crossing⟩

theorem all_edges : HH26.Tilted := last_ten.full

theorem twenty_seven :
    (HH11.covered ∪ HH11.pending).card = 27 ∧
    (∀ i j, (i,j) ∈ HH11.covered ∪ HH11.pending ↔ HH.Edge i j) ∧
    ∀ i j, (i,j) ∈ HH11.covered ∪ HH11.pending → TiltedEdge i j :=
  ⟨HH11.count.2.2,HH11.listed,fun i j e => all_edges i j ((HH11.listed i j).mp e)⟩

theorem positive_entropy : RobustPositiveEntropy := HH12.robust all_edges

theorem at_center : PositiveEntropy (78575827403/10^10) := by
  obtain ⟨δ,pos,_,all⟩ := positive_entropy
  exact all (78575827403/10^10) (by simpa using pos.le)

theorem quantitative :
    ∃ δ : ℝ, 0 < δ ∧ δ ≤ 1/1000 ∧ ∀ J, |J-J0| ≤ δ → Quantified J :=
  every_current all_edges

theorem center : Quantified J0 := by
  obtain ⟨δ,pos,_,all⟩ := quantitative
  exact all J0 (by simpa using pos.le)

theorem section_entropy :
    0 < (Real.log HH26.rate : EReal) ∧
    (Real.log HH26.rate : EReal) ≤ coverEntropy (nextAt J0) (coreAt J0) ∧
    coverEntropy (nextAt J0) (coreAt J0) < ⊤ := by
  obtain ⟨pos,lo⟩ := center.1.returns.2.2.2.2.2.2.2
  exact ⟨pos,lo,center.2.1⟩

theorem binary_factor : HH9.BinaryFactor J0 := HH9.Coding.factor center.1.returns

end HH12

#check HH12.last_ten
#print axioms HH12.last_ten
#check HH12.all_edges
#print axioms HH12.all_edges
#check HH12.twenty_seven
#print axioms HH12.twenty_seven
#check HH12.positive_entropy
#print axioms HH12.positive_entropy
#check HH12.at_center
#print axioms HH12.at_center
#check HH12.quantitative
#print axioms HH12.quantitative
#check HH12.center
#print axioms HH12.center
#check HH12.section_entropy
#print axioms HH12.section_entropy
#check HH12.binary_factor
#print axioms HH12.binary_factor
```

---

# Round 11 update · Seventeen first-return crossings in Lean

This update joins the two passages in [PR #304](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/304). Four new full strips bring the total to **17 of 27 crossings**. The results and counts under the Round 10 heading below describe earlier stages.

[Round 11 proof sources](https://github.com/bigdog69-lab/left-to-solve-biology/blob/e21cae0bbf0a6e6faf8ee4079efc0af1238de8c2/notes/hodgkin-huxley-fold-of-cycles/bigdog69-lab-11.md) · [Raw appendix with extractor](https://raw.githubusercontent.com/bigdog69-lab/left-to-solve-biology/e21cae0bbf0a6e6faf8ee4079efc0af1238de8c2/notes/hodgkin-huxley-fold-of-cycles/bigdog69-lab-11.md) · SHA-256 `5f9edda8c6d4fbf5262f760a54b8e0a119c917094d2b9c1ae04c941eaafef219`

# A connected family of escaping solutions and 17 crossings for the Hodgkin–Huxley return map

This is partial progress on the **chaos stretch goal** of [hodgkin-huxley-fold-of-cycles](https://lefttosolve.com/biology/p/hodgkin-huxley-fold-of-cycles). The four new crossings join the two passages proved in earlier rounds. Together they give a single sequence of sixteen successive first returns. There is also a self-loop. **The positive-entropy conclusion still depends on ten missing crossings.** The primary problem, the nondegenerate fold near 6.26, remains separate.

## A single physical trajectory through both passages

Use the space-clamped 1952 equations at 6.3 °C, leak reversal $E_L=10.613$ mV and constant applied current $J_0=78575827403/10^{10}$ µA/cm². A state is $(u,m,n,h)$ with $u$ in mV of depolarization. The section is $u=9/2$. A first return has positive elapsed time and positive voltage derivative. At every strictly earlier positive-time contact with the section the derivative is negative. Times below are in milliseconds.

The previous passages ended at 3 and began at 7. **`HH11.bridge`** proves the full-strip estimates $3\to4$, $4\to5$, $5\to6$ and $6\to7$. The resulting passage is

$$20\to21\to22\to23\to24\to25\to0\to1\to2\to3\to4\to5\to6\to7\to8\to9\to10.$$

`HH11.four` and `HH11.passage` give the four- and sixteen-return passages. For every continuous path joining the marked faces of the initial patch, there is a closed subinterval whose launches visit all indicated intermediate patches and whose terminal image joins the two marked faces. The flights for each launch concatenate along the same solution. A covering estimate controls every point of its source, including the boundary. Only a subset needs to land in the target patch.

`HH11.exact_paths` permits fixing both transverse coordinates $b,c\in[-1,1]$ at launch and prescribing any first coordinate $r\in[-1,1]$ at the terminal visit. One can start in 3 and end in 7, or start in 20 and end in 10. In the latter case one may choose any number $d\ge0$ of additional returns in patch 0. For $d=0$ the two respective strict bounds at $J_0$ are

$$63.418060602435 < t_{3\to7} < 63.418060616386,$$
$$256.738787681498 < t_{20\to10} < 256.738787745339.$$

The four-return bound also holds within the longer itinerary for every $d$. Relative to the sum of the corresponding reference times $T_i$, the sixteen-plus-$d$ elapsed time has error less than $(31.920+1.845d)$ ps at $J_0$. For a common closed interval $|J-J_0|\le\delta$ of positive radius, the error is less than $(80+5d)$ ps. The interval radius is existential. For two distinct delays, even at different currents on this interval, if the smaller delay is at most $10^9$ the larger one arrives over 5 ms later (`Nearby.ordered`). There is no cap on $d$ for existence.

## A connected set of trajectories with an infinite past

`HH11.dynamics` supplies one positive current radius for all the following statements as well as the earlier periodic-orbit and instability results. Fix any current in this interval.

* **Connected exits.** There exists a compact connected set $K$ in patch 10 whose first chart coordinate covers exactly $[-1,1]$. For each $v\in K$ there is a solution $y_v$ defined for all real times. In the sequence of consecutive upward returns, all visits with integer index at most zero are in patch 0. The next ten visits are in patches 1 through 10, with the last state equal to $v$. Visit 3 is at physical time zero. No itinerary after visit 10 is required.
* **Disjoint complete solutions.** The map $(v,t)\mapsto y_v(t)$ on $K\times\mathbb R$ is jointly continuous and injective. Its restriction to each closed bounded time interval is a closed embedding. Each trajectory is regular, aperiodic and disjoint from every other one even after time shifts. The parameter is the full terminal state. The proof leaves open whether a continuous choice by the first coordinate alone is possible, or whether $K$ is an arc.
* **Uniform approach in backward time.** Let $S_J$ be the compact invariant set formed from the two-sided section histories in patch 0 together with the intervening flights. For each $\varepsilon>0$ there exists a time $T$ such that for every $v\in K$ and $t\le T$, the distance from $y_v(t)$ to $S_J$ is less than $\varepsilon$. At every finite time the trajectory is outside $S_J$. This does not identify an individual limiting periodic orbit.
* **Separation at equal physical times.** On every continuous path between the marked faces of patch 20 there exists a launch whose returns from the sixth onward stay in patch 0. Arbitrarily close to this launch there are whole positive-length parameter intervals that each realize a common, arbitrarily large delay and cover all terminal levels in patch 10. For each launch on such an interval, at its visit to patch 7 it is farther than a common $\sigma>0$ from the trapped trajectory observed at the **same physical time**. These events can all occur after any prescribed deadline. The exact time may depend on the launch. The separate $10^{-6}$ bound in `HH11.separated` compares equal return indices for distinct delays.

For the connectedness argument, let $A_n$ be all possible terminal states at visit 10 satisfying the section links from visit $-n$ onward through 10. These are nested compact sets. Each contains a connected crossing given by the image of a successful parameter interval. The individual crossings need not nest. `HH11.spanning` finds a component in the intersection that meets both faces. `Back.lift` then fixes each terminal state and recovers a consistent past by compactness in the product of the section patches. `Nearby.of_links` supplies the strict physical first-return conditions at every link. The orientation and uniqueness of past returns let `Nearby.bundle` reconstruct the earlier states continuously. `HH11.past` uses compactness and bounded flight times to extend section convergence to all sufficiently negative real times. `HH11.continuum_at_center` specializes the result to $J_0$.

## The four numerical certificates

In the tilted source coordinates $(\nu,b,c)$, write $(a',b',c')$ for the ordinary inverse target coordinates at the actual first hit. The entries below are strict bounds at $J_0$. The first three allowable limits are $1/2,1,1$ respectively. The last column is an error relative to the dyadic reference time for that source.

| Crossing | $\lvert a'-3\nu/2\rvert$ | $\lvert b'\rvert$ | $\lvert c'\rvert$ | Time error (ps) |
|---|---:|---:|---:|---:|
| 3 → 4 | 0.042521 | 0.287235 | 0.012197 | 1.735 |
| 4 → 5 | 0.042522 | 0.287240 | 0.012197 | 1.735 |
| 5 → 6 | 0.042522 | 0.287394 | 0.012197 | 1.736 |
| 6 → 7 | 0.042556 | 0.292670 | 0.012199 | 1.769 |

Each flight has 253 full time steps of $1/16$ ms and a terminal window. The Round 10 proposal code folds discarded high-degree state coefficients into the last retained coefficient, preserving both endpoint values. For each of the 1,016 windows Lean checks the scalar equations, derivative bounds and transport of the full launch strip. In the terminal window, bounding the actual section time and combining signed contributions before taking absolute values gives the three projection bounds. `HH9.S3.certificate` through `HH9.S6.certificate` carry both the sharper estimates and the first-return assertions. The model and analytic proofs are inherited from the prior rounds.

The separate Python audit reads the emitted literals, recomputes the physical polynomial identities, checks 1,012 links, 16,256 residuals in each of three families, 1,016 transports and four terminal projections. It rejects 68 targeted mutations. On the 1,012 nonterminal windows, all 21,561 smaller positive degrees fail under this specific endpoint-preserving truncation and the fixed scalar tolerances. The test makes no optimality claim for other approximations. The audit shares the inputs and some earlier arithmetic routines with the generator. Lean supplies the proof for the continuous differential equations.

## Exactly what is left

`HH11.seventeen` counts and proves all seventeen listed edges, including $0\to0$. `HH11.remaining_iff` equates the full graph hypotheses with the ten successor estimates whose sources are 10 through 19 inclusive. `HH11.conditional` takes those ten estimates as a premise. It would yield a lower bound of $\log(1.097561494232327)>0$ on the topological entropy of the first-return map, and a continuous surjection from a compact invariant return set onto the two-sided binary shift intertwining the 26th iterate and the shift. The single long passage established here cannot yet be repeated at will. The equivalence is specific to this graph argument.

### Feasibility test for the remaining ten

The optional script in `round11/pilot` reads prospective certificates for all ten remaining successors. Their 2,541 windows and 2,531 links pass the separate arithmetic checks, including 40,656 residuals in each family. Source 10 needs a 255th window. Source 11 has the tightest scalar budget, with the exponential term for the $h$ gate at step 184 using at most 99.3130% of its allowance. The smallest margin for the first coordinate is 0.457360. These calculations are outside the count of proved edges. For reproduction from the complete source archive, create an empty `round11/work` directory and run the two commands in the header of `round11/pilot/plan11.py` from `round11`.

## Reproduction

Use Python 3.12, Lean 4.33.1 and Mathlib commit `0df444a360eaa60ab8c11dca51a86af692955474`. The Python scripts use the standard library. The full archive includes `r9`, `round10` and `round11`. The raw standalone note also contains an extractor for recovering those inputs from public notes. Set `KIT` to the absolute directory containing the three subdirectories and `WORK` to a fresh absolute path. From the pinned, built Mathlib checkout, run

```sh
lake env python3 -I "$KIT/round11/check11.py" "$KIT/r9" "$KIT/round10" "$WORK"
python3 -I "$KIT/round11/num/audit11.py" "$KIT/r9" "$WORK/formal"
```

The first command reconstructs the 603 earlier modules and the 332 new flight modules, adds 15 handwritten Lean modules and checks all 950 source hashes. It compiles with warnings as errors and uses `leanchecker` to replay all 347 new modules. Add `--all` to replay earlier modules as well. Use `--stage-only` for reconstruction and hash checks alone, or `--resume` only with a trusted interrupted build. `JOBS` controls parallel compilation. The second command should reproduce `round11/num/audit11.log`. The proof entry point is `round11/formal/RoundEleven.lean`.

The coordinates derive from [Chase Hendrick's hh-dynamics](https://github.com/ChaseHendrick/hh-dynamics/tree/7c19e93d2c24bfd289e62b82dcbe0047a17dfe5e), copyright 2026 Chase Hendrick, Apache-2.0. See `r9/full/NOTICE.txt`. This extends the earlier work in [#287](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/287), [#292](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/292), [#297](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/297) and [#304](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/304).

## Full Lean entry point for Round 11

The source appendix linked above contains the imported modules or the deterministic instructions to regenerate them.

```lean
import RoundTen
import CountEleven
import FlightX3
import FlightX4
import FlightX5
import FlightX6
import WitnessEleven

/-!
# Seventeen verified crossings for the Hodgkin–Huxley first-return map

The four full strips from 3 through 7 join the runs from 20 to 3 and
from 7 to 10. The other available edge is the self-loop at 0.
Only the last implication assumes any unproved crossing.
-/
noncomputable section
namespace HH11
open HH26 HH9

theorem bridge : Bridge :=
  ⟨S3.crossing,S4.crossing,S5.crossing,S6.crossing⟩

theorem verified : Checked := combined bridge HH10.verified

theorem seventeen :
    covered.card = 17 ∧ pending.card = 10 ∧ (covered ∪ pending).card = 27 ∧
    (∀ i j, (i,j) ∈ covered ∪ pending ↔ HH.Edge i j) ∧
    ∀ i j, (i,j) ∈ covered → TiltedEdge i j := by
  refine ⟨count.1,count.2.1,count.2.2,listed,?_⟩
  intro i j h
  obtain ⟨e,a⟩ := (mem_covered i j).mp h
  exact verified i j e a

theorem four : HH9.Joined (fun k => 3 + (k : ℤ)) 4 := bridge_route bridge
theorem passage : HH9.Joined (HH10.delayed 0) 16 := route verified 0
theorem delayed (d : ℕ) : HH9.Joined (HH10.delayed d) (16+d) := route verified d

theorem precise : Clocks :=
  clocks S3.certificate S4.certificate S5.certificate S6.certificate

theorem exact_paths : FourAtCenter ∧ LongAtCenter := witnesses verified precise

theorem dynamics :
    ∃ δ ρ σ : ℝ, 0 < δ ∧ 0 < ρ ∧ 0 < σ ∧ DynamicsOn δ ρ ∧ Instability δ σ :=
  uniform verified

theorem continuum_at_center : Continuum J0 := by
  obtain ⟨δ,_,_,d,_,_,h,_⟩ := dynamics
  exact h.family J0 (by simpa using d.le)

/-- Equivalence for this graph, without asserting necessity for entropy. -/
theorem remaining_iff : HH11.Remaining ↔ Tilted := exact_remainder verified

theorem conditional (h : HH11.Remaining) :
    ∃ δ : ℝ, 0 < δ ∧ δ ≤ 1/1000 ∧
      ∀ J, |J-J0| ≤ δ → ChaosAt J ∧ BinaryFactor J :=
  HH10.conditional (HH10.remaining_iff.mpr (remaining_iff.mp h))

end HH11
#check HH11.bridge
#check HH11.seventeen
#check HH11.four
#check HH11.passage
#check HH11.exact_paths
#check HH11.dynamics
#check HH11.continuum_at_center
#check HH11.remaining_iff
#check HH11.conditional
#print axioms HH11.bridge
#print axioms HH11.verified
#print axioms HH11.seventeen
#print axioms HH11.four
#print axioms HH11.passage
#print axioms HH11.delayed
#print axioms HH11.precise
#print axioms HH11.exact_paths
#print axioms HH11.dynamics
#print axioms HH11.continuum_at_center
#print axioms HH11.remaining_iff
#print axioms HH11.conditional
```

---

# Round 10 update · Thirteen first-return crossings in Lean

This update continues Rounds 8 and 9 in [PR #304](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/304). The chart now has **13 of 27 crossings proved**, with 14 remaining. The earlier counts and plans below describe previous stages.

[Standalone Round 10 review kit](https://github.com/bigdog69-lab/left-to-solve-biology/blob/b9ae20975269eb81bd3a6f1507e2b0b3016ab977/notes/hodgkin-huxley-fold-of-cycles/bigdog69-lab-10.md) · [Raw source](https://raw.githubusercontent.com/bigdog69-lab/left-to-solve-biology/b9ae20975269eb81bd3a6f1507e2b0b3016ab977/notes/hodgkin-huxley-fold-of-cycles/bigdog69-lab-10.md) · SHA-256 `150974e403cdafcd4f5651deab62d1abe585fc4ac09ba587f00140eccc7a81eb`

# A periodic orbit, instability and thirteen crossings for the Hodgkin–Huxley return map in Lean

**Progress on the chaos stretch goal of [hodgkin-huxley-fold-of-cycles](https://lefttosolve.com/biology/p/hodgkin-huxley-fold-of-cycles).** Ten new covering estimates bring the total to **13 of 27** for the graph of [PR #297](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/297). The self-loop yields a periodic solution of the original equations. Delayed departures yield instability of a compact flow-invariant set. **Positive entropy remains open.** This work concerns constant drive near 7.86. The project's primary certificate for a nondegenerate fold near 6.26 remains a separate problem.

## What Lean proves

Fix $J_0=78575827403/10^{10}$ µA/cm² and leak reversal $E_L=10.613$ mV in the space-clamped 1952 model at 6.3 °C. Coordinates are $(u,m,n,h)$, with $u$ measured in mV of depolarization. A return is the first upward crossing of $u=9/2$ mV after launch. Every strictly earlier positive-time contact with this section has negative voltage derivative. Time is measured in milliseconds.

* **Thirteen covering estimates.** `HH10.thirteen` counts the edges and supplies the proof on every listed edge. The new nine-step passage is $20\to21\to22\to23\to24\to25\to0\to1\to2\to3$. The other new edge is $0\to0$. The three previous edges give $7\to8\to9\to10$. For a continuous path between the two marked faces of the source, a subpath makes the indicated passage between marked target faces. All intermediate visits are successive first returns of the same physical trajectory for each launch on that subpath. Some other initial points in the source can miss the target.
* **A periodic orbit.** `HH10.cycles` uses the single self-loop for existence. At $J_0$, `HH10.cycle_at_center` gives the strict least-period bounds
  $$15.850307652787 < p < 15.850307656478\quad\text{ms}.$$
  There is a solution $y:\mathbb R\to\mathbb R^4$ with $y(s+p)=y(s)$ and $y(s+v)\ne y(s)$ whenever $0<v<p$. It satisfies the physical ODE at every real time. The field is nonzero along the orbit, each gate stays strictly between 0 and 1, and restarting the forward flow agrees with the same solution. This proof leaves uniqueness, hyperbolicity and stability of this particular orbit undecided.
* **One interval for all delays.** `HH10.dynamics` provides $\delta,\rho>0$ with $\delta\le 1/1000$. For **every** $|J-J_0|\le\delta$ there exists an entire periodic solution with least period strictly between 15.850307649 and 15.850307660 ms. This statement does not select a continuous branch. Both passages work on that same interval. The constants $\delta$ and $\rho$ are existential.
* **Prescribed terminal level.** For any integer $d\ge0$ one may prescribe $d$ additional first returns in patch 0 between the arrival from 25 and visits to 1, 2 and 3. For any fixed transverse coordinates $b,c\in[-1,1]$ in patch 20 and any prescribed terminal level $r\in[-1,1]$ in patch 3, some starting coordinate $\nu$ realizes this itinerary (`HH10.Nearby.line`). The successful launch sets for different delays are disjoint. At the earlier terminal return index, the slower itinerary has an $h$ value more than $10^{-12}$ higher. This comparison uses equal return counts. Neighboring patches may overlap, so the itinerary specifies visits without requiring first exit at the first label change. `Nearby.trapped` also gives a launch on every such line whose returns from the sixth onward all belong to patch 0.
* **An entire family of nonperiodic solutions.** `HH10.Nearby.escapeFamily` gives one for each terminal level $r\in[-1,1]$. Using integer visit indices, all visits through index 0 are in patch 0. Visits 1, 2 and 3 lie in their respective patches, with level $r$ reached at visit 3. Each earlier flight lasts between 15 and 19 ms and uses the physical first return. The visit times are unbounded into the past. Place visit 3 at real time zero and extend the solution to all real times. The map $(r,t)\mapsto y_r(t)$ is injective, so these trajectories never repeat a state and different levels give disjoint trajectories even after arbitrary time shifts. No continuity in $r$ is needed. There is no prescribed itinerary after visit 3.
* **Instability at equal physical times.** Take the compact section set of points with a two-sided history in patch 0. The return is a homeomorphism on that nonempty set. Include all the intervening flights to obtain $K_J$ (`swept J`), a compact set mapped onto itself by the flow at each nonnegative time. There is a nonempty compact return-invariant subset in the section such that for **each** of its points $x$, arbitrarily small perturbations $y$ in patch 0 can reach patch 3 at arbitrarily late times $t$. The state $\Phi_J(y,t)$ is then farther than the same $\rho$ from **every** point of $K_J$, including $\Phi_J(x,t)$. This proves Lyapunov instability of the set. The perturbations can lie outside it. No sensitive dependence restricted to the set or exponential growth of separated orbit counts follows here.

## How the proofs fit together

The source patches use tilted coordinates $q=(\nu,b,c)\in[-1,1]^3$ and the target uses ordinary chart coordinates $(a',b',c')$ extended beyond the patch. The first three columns of numbers below are strict bounds, with exact rational decimals at $J_0$. The permitted errors are $1/2,1,1$. The last column gives the distance of the first bound below $1/2$.

| Crossing | $\lvert a'-3\nu/2\rvert$ | $\lvert b'\rvert$ | $\lvert c'\rvert$ | First margin |
|---|---:|---:|---:|---:|
| 20 → 21 | 0.469628 | 0.304581 | 0.006570 | 0.030372 |
| 21 → 22 | 0.469289 | 0.304554 | 0.006568 | 0.030711 |
| 22 → 23 | 0.469316 | 0.304556 | 0.006568 | 0.030684 |
| 23 → 24 | 0.469335 | 0.304557 | 0.006568 | 0.030665 |
| 24 → 25 | 0.469340 | 0.304558 | 0.006568 | 0.030660 |
| 25 → 0 | 0.469342 | 0.304558 | 0.006568 | 0.030658 |
| 0 → 1 | 0.469342 | 0.304558 | 0.006568 | 0.030658 |
| 1 → 2 | 0.469342 | 0.304558 | 0.006568 | 0.030658 |
| 2 → 3 | 0.469314 | 0.304555 | 0.006568 | 0.030686 |
| 0 → 0 by translation | 0.493036 | 0.351862 | 0.006569 | 0.006964 |
| 0 → 0 by direct projection | 0.493036 | 0.351861 | 0.006568 | 0.006964 |

1. **Share the flight.** Enlarge the three columns of the patch-21 launch matrix by factors $18.82,91.50,1.01$. `SeedTen` and the nine source modules prove exact identities for the center shifts and linear parts of the maps $p=h_i+L_iq$, and prove that the full input cube maps into the common cube. The two coordinate systems have different jobs. The tube uses $p$ throughout, while the comparison with $3\nu/2$ uses the original $q$.
2. **Transport the physical solution.** `HH10.prefixAll` covers 253 full intervals of $1/16$ ms. There are 254 reference packets including the last one. The scalar and matrix residuals, signed transfer bounds, clock conditions and section tests use kernel arithmetic. The parameters stay correlated through the full chain. Each of the nine terminal calculations has its own phase within the last interval. The velocity and position tests and exclusion of earlier upward hits apply to every launch in each strip, including its boundary.
3. **Project the actual hit.** Combine the reference displacement with the signed launch correction $Vh_i$ before taking absolute values. Use the true section voltage to tighten the clock. `HH10.clockBand` gives $|t-T_i|<1845/10^{12}$ ms for **every** launch in each new source patch, with the dyadic $T_i$ from `Vertices.lean`. On a passage with $k>0$ returns up to visit $9+d$, the cumulative error is less than $1.845k$ ps (`ClockBand.prefix_time`). At $J_0$ the nine returns with no additional wait take strictly between 142.652769057688 and 142.652769090899 ms. The loop comes from translating the estimate to chart 0 and also from directly redoing all three projections there. Both use the same underlying flight and clock. `StressTen` proves that dropping the signed correction leaves a voltage offset more than eight times the budget, and substituting target 2 at source 0 puts the computed first-coordinate cost above $5/4$. These are failures of those estimates.
4. **Match the three return coordinates.** The first output coordinate minus the expanded launch coordinate has opposite signs on the first pair of faces of patch 0. For the other two pairs use launch minus output. `HH10.miranda` proves the three-dimensional Poincaré–Miranda theorem with weak signs. Its grid proof sums the oriented fluxes of the three labels. Internal faces cancel and the boundary sum is one. Some cell therefore sees changes of all three labels. Uniform continuity gives arbitrarily small simultaneous residuals, and compactness gives a common zero. Strict signs in this application place it in the interior. All three gates and the section voltage now agree. An earlier repetition would itself be an upward hit. The flow law and uniqueness extend this to a regular solution on all of $\mathbb R$ with minimality at every phase.
5. **Pass to infinite histories.** Compactness applied to increasingly long finite histories gives both a trapped orbit and a past with a chosen terminal level. Upward crossings in patch 3 are separated from the starting and ending patches of every 0-to-0 flight, and cannot occur inside such a flight. Compactness over the common current interval gives the uniform flow separation. The construction uses the proof of the physical flow from [PR #292](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/292).

## Exactly what remains

`HH10.remaining_iff` proves that the full list of covering hypotheses is now equivalent to the fourteen successors with sources **3, 4, 5, 6 and 10 through 19**. This is an equivalence for the chosen proof strategy. `HH10.conditional` would then give a positive lower bound on topological entropy of the return map, and a continuous surjection onto the two-sided binary shift intertwining its shift with the 26th return on a compact invariant set, for every current in a common neighborhood. No conclusion about a disease or treatment is intended.

The optional `pilot` directory studies those fourteen flights. On 3,557 windows it checks 56,912 scalar and 56,912 Jacobian residuals with shortened polynomial proposals. Folding discarded state tails into the last retained coefficient preserves both state endpoints. The coefficient count falls from 2,105,744 to 1,329,296, a reduction of 36.87% rounded down to two decimal places. These are planning calculations. None is counted as an additional crossing.

## Verification and reproduction

Use Python 3.12, Lean 4.33.1 and Mathlib at `0df444a360eaa60ab8c11dca51a86af692955474`. The Python scripts use only the standard library. In the downloadable archive, `r9` and `round10` already contain their Lean sources. If starting from the source appendix, extract the notes as described below and first regenerate the earlier sources. The same commands work for both cases. Set `KIT` to the absolute path containing both directories, and `WORK` to a new absolute directory. Run from the pinned, built Mathlib checkout.

```sh
python3 -I "$KIT/r9/regenerate.py"
lake env python3 -I "$KIT/round10/check10.py" "$KIT/r9" "$WORK"
python3 -I "$KIT/round10/num/audit10.py" "$KIT/r9" "$WORK/formal"
```

The second command deterministically reconstructs 137 of the 163 new Lean sources, checks every earlier and new source against its manifest, compiles with warnings as errors and replays all new modules with `leanchecker`. Use `--all` to replay the earlier modules as well. The default is two compile jobs. Use `JOBS=1` with limited memory. `--stage-only` regenerates and compares sources without compiling. Reserve `--resume` for interrupted builds in a trusted work directory.

`RoundTen.lean` is the entry point. The separate arithmetic replay reads the emitted literals and checks all 254 windows, 253 links, 4,064 residuals of each of the three kinds, nine embeddings, nine terminal transfers and ten target checks. It rejects 16 deliberate corruptions. Compare with `num/audit10.log`. It shares the proposed data with Lean. Only the formal proof supplies the analytic implications for the continuous equations.

The coordinates are adapted from [Chase Hendrick's hh-dynamics](https://github.com/ChaseHendrick/hh-dynamics/tree/7c19e93d2c24bfd289e62b82dcbe0047a17dfe5e), copyright 2026 Chase Hendrick, Apache-2.0. The kit retains the license and notice in `r9/full/NOTICE.txt`. This round builds on the numerical and formal work in [#287](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/287), [#292](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/292), [#297](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/297) and [#304](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/304).


## Extracting the Round 10 sources

Save [the pinned Round 5 note](https://raw.githubusercontent.com/bigdog69-lab/left-to-solve-biology/57fc0f28c803768bbd9a9071d11a893dcdf441b5/notes/hodgkin-huxley-fold-of-cycles/bigdog69-lab-5.md), [the pinned Round 6 note](https://raw.githubusercontent.com/bigdog69-lab/left-to-solve-biology/1241da58bc56a90627db06f5f3de34b2fa7adf78/notes/hodgkin-huxley-fold-of-cycles/bigdog69-lab-6.md), [the pinned Round 7 note](https://raw.githubusercontent.com/bigdog69-lab/left-to-solve-biology/1c5af8d6cbe328bd1e90af3365bce68b824b5a3c/notes/hodgkin-huxley-fold-of-cycles/bigdog69-lab-7.md), [the pinned Round 8 note](https://raw.githubusercontent.com/bigdog69-lab/left-to-solve-biology/e96d60d22f869cca08f6cd73df36adb7f13c6837/notes/hodgkin-huxley-fold-of-cycles/bigdog69-lab-8.md), [the pinned Round 9 note](https://raw.githubusercontent.com/bigdog69-lab/left-to-solve-biology/815b5011fc0095238af4a1c9418e386ee57e9afe/notes/hodgkin-huxley-fold-of-cycles/bigdog69-lab-9.md) and this raw note as `R5.md` through `R10.md`. Preserve the UTF-8 bytes. Save the extractor below as `extract10.py`. Run `python3 -I extract10.py R5.md R6.md R7.md R8.md R9.md R10.md kit`. It writes `kit/r9` and `kit/round10`. The version in the cumulative pull request works too. Only the R10 blocks in this note are used. Inspect the extracted sources before running the reproduction commands above.

```python
"""Copy the six raw notes to the paths passed below. This runs no extracted code."""
from pathlib import Path
from hashlib import sha256
import re, sys
r5,r6,r7,r8,r9,r10,root = map(Path,sys.argv[1:])
sha = lambda buf: sha256(buf).hexdigest()
pins = ('603d1028b056e4e4e1fabbe281200d9aeb03ec903a79d240c785198239c5d3e5',
        'f46e9924a125bdb25206f5f6f343899bda80c8d855bfae991e3f534f5eb6a554',
        '4a1d31ecc7e0f1dd30f469fc9b807f1acbf435704dc6a983109eb6485a8e81ca',
        '30dac0563819a6f5fd28123cf6ae146b033414b5ddfd7bd7d8046b0e7e8d7644',
        'f879609c2defa0ded77d64315ff805a8b87528e15468bfeccc65d8f1c6f4ff14')
if tuple(sha(p.read_bytes()) for p in (r5,r6,r7,r8,r9)) != pins:
    raise ValueError('check the pinned raw notes')
root.mkdir()
old, new = root/'r9', root/'round10'
safe = rb'(?:[a-z]+/)?[A-Za-z0-9_][A-Za-z0-9_.-]*'
def blocks(path,tag):
    data = path.read_bytes()
    rx = rb'(?m)^<!-- R'+str(tag).encode()+rb' ('+safe+rb') (\d+) ([0-9a-f]{64}) -->\n'
    for m in re.finditer(rx,data):
        buf = data[m.end():m.end()+int(m[2])]
        name = m[1].decode()
        if sha(buf) != m[3].decode():
            raise ValueError(name)
        yield name,buf
def put(folder,name,buf):
    path = folder/name
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('xb') as f:
        f.write(buf)
for src,dest,tag in [(r9,old,9),(r10,new,10)]:
    for name,buf in blocks(src,tag):
        put(dest,name,buf)
wanted = set((old/'prior.txt').read_text().split())
expected = {name:val for val,name in (s.split() for s in (old/'source.sha256').read_text().splitlines())}
for tag,path in enumerate((r5,r6,r7,r8),5):
    for name,buf in blocks(path,tag):
        if name in wanted and sha(buf)==expected[name]:
            put(old,name,buf)
            wanted.remove(name)
if wanted: raise ValueError(wanted)
for folder in (old,new):
    for s in (folder/'source.sha256').read_text().splitlines():
        val,name=s.split()
        if not re.fullmatch(safe,name.encode()) or sha((folder/name).read_bytes())!=val:
            raise ValueError(name)
    print('PASS source checksums',folder)
```

## Round 10 source appendix

### `formal/RoundTen.lean`

````lean
<!-- R10 formal/RoundTen.lean 1927 3abc5c8a61c8c95c6d54acdad6895cc44eddc64f1c26c61e4ea6ccf50f4c92b7 -->
import RoundNine
import GraphTen
import BundleTen
import DynamicsTen
import CountTen

/-!
# Thirteen verified crossings for the Hodgkin–Huxley first-return map

The nine successive crossings from 20 to 3 and the extra self-loop
are proved by the new shared flight. Round Nine supplies the other three.
Everything here through dynamics is unconditional. The last two
statements isolate precisely what this approach still needs for entropy.
-/
noncomputable section
namespace HH10
open HH26

theorem verified : Checked := combined bundle HH9.verified

theorem thirteen :
    covered.card = 13 ∧ pending.card = 14 ∧ (covered ∪ pending).card = 27 ∧
    (∀ i j, (i,j) ∈ covered ∪ pending ↔ HH.Edge i j) ∧
    ∀ i j, (i,j) ∈ covered → TiltedEdge i j := by
  refine ⟨count.1,count.2.1,count.2.2,listed,?_⟩
  intro i j h
  obtain ⟨e,a⟩ := (mem_covered i j).mp h
  exact verified i j e a

/-- A single interval for all delays, both passages and the flow results. -/
theorem dynamics : ∃ δ ρ : ℝ, 0 < δ ∧ 0 < ρ ∧ DynamicsOn δ ρ :=
  consequences verified

/-- An exact equivalence of graph hypotheses, without a necessity claim
about entropy or any other method of proving chaos. -/
theorem remaining_iff : HH10.Remaining ↔ Tilted := exact_remainder verified

theorem conditional (h : HH10.Remaining) :
    ∃ δ : ℝ, 0 < δ ∧ δ ≤ 1/1000 ∧
      ∀ J, |J-J0| ≤ δ → HH9.ChaosAt J ∧ HH9.BinaryFactor J :=
  HH9.conditional (reduction bundle h)

end HH10

#check HH10.verified
#check HH10.thirteen
#check HH10.passage
#check HH10.cycles
#check HH10.cycle_at_center
#check HH10.dynamics
#check HH10.remaining_iff
#check HH10.conditional
#print axioms HH10.verified
#print axioms HH10.thirteen
#print axioms HH10.passage
#print axioms HH10.cycles
#print axioms HH10.cycle_at_center
#print axioms HH10.dynamics
#print axioms HH10.remaining_iff
#print axioms HH10.conditional

````

### `formal/DynamicsTen.lean`

````lean
<!-- R10 formal/DynamicsTen.lean 1525 76a9cd94d6f8f7d8803b7e829654cc4fd3dfe549bc2b4fc0f7f08fe2422634f4 -->
import CycleTen
import HistoryTen
import FlowInstabilityTen

/-!
# A common current interval and a uniform separation for the physical flow

Every individual delay is finite. The same closed current interval also
works for infinite waiting, entire escape orbits and periodic solutions.
The perturbations in Escapes need not themselves belong to the compact
invariant set. The claim concerns instability of that set.
-/
noncomputable section
namespace HH10
open HH26 HHHit HHSection HH9

structure DynamicsOn (δ ρ : ℝ) : Prop where
  nearby : Nearby δ
  short : History HH9.itinerary 3 δ
  long : ∀ d, History (delayed d) (9+d) δ
  periodic : ∀ J, |J-J0| ≤ δ → WholeOrbit J
  core : ∀ J, |J-J0| ≤ δ → LoopCore J
  unstable : ∀ J, |J-J0| ≤ δ → FlowInstability δ J
  uniform : ∀ J, |J-J0| ≤ δ → Escapes δ J ρ
  family : ∀ J, |J-J0| ≤ δ →
    ∃ (X : U → ℤ → State) (Y : U → ℝ → State),
      (∀ a : U, Escape J a (X a) ∧ EscapeSolution J (X a) (Y a) ∧
        ∀ t, field J (Y a t) ≠ 0) ∧
      Function.Injective (fun p : U × ℝ => Y p.1 p.2)

theorem consequences (verified : Checked) :
    ∃ δ ρ : ℝ, 0 < δ ∧ 0 < ρ ∧ DynamicsOn δ ρ := by
  obtain ⟨δ,d,h⟩ := interval verified
  obtain ⟨ρ,p,e⟩ := h.uniform_escape
  exact ⟨δ,ρ,d,p,h,h.short,h.long,fun _ hJ => h.whole miranda hJ,
    fun _ hJ => h.loopCore hJ,fun _ hJ => h.flowInstability hJ,e,
    fun _ hJ => h.escapeFamily hJ⟩

end HH10
#print axioms HH10.consequences

````

### `formal/BundleTen.lean`

````lean
<!-- R10 formal/BundleTen.lean 1232 8107779c9918dc68c612f4d721cce55775fe7c39365107040e92d8020cd98395 -->
import GraphBaseTen
import TimingAllTen
import StressTen

/-!
# Ten new physical crossings
The same actual first hit gives both results from 0. The target shift
changes the output coordinates and leaves the clock untouched.
-/
noncomputable section
namespace HH10
open HH26 HH9

def loopCap : HH26.Gram.V3 := ![493036/10^6,351862/10^6,6569/10^6]

private theorem indexTwo {α : Type} (x y z : α) : ![x,y,z] 2 = z := rfl

theorem loopResult : Result 0 0 loopCap 1845 := by
  have f := S0.precise
  obtain ⟨a,m,n⟩ := shift10
  refine ⟨self_from_margin f.edge f.sharp (by norm_num [S0.cap]) (by norm_num [S0.cap])
    (by norm_num [S0.cap,indexTwo]), sharp_translate f.sharp ?_ ?_ ?_, f.timing⟩
  · norm_num [S0.cap,loopCap]
    linarith only [a]
  · norm_num [S0.cap,loopCap]
    linarith only [m]
  · norm_num [S0.cap,loopCap,indexTwo]
    linarith only [n]

theorem bundle : Bundle :=
  ⟨S20.precise.edge,S21.precise.edge,S22.precise.edge,S23.precise.edge,
    S24.precise.edge,S25.precise.edge,S0.precise.edge,S1.precise.edge,S2.precise.edge,
    loopResult.edge⟩

theorem passage : HH9.Joined itinerary 9 := route bundle

end HH10
#print axioms HH10.loopResult
#print axioms HH10.bundle
#print axioms HH10.passage

````

### `formal/CycleTen.lean`

````lean
<!-- R10 formal/CycleTen.lean 1092 c48bae7a15b843b211b10000ac43afcdcfb43d75eb4242e93226f3cb893fd4d4 -->
import DirectTen
import MirandaTen
import TimingOrbitTen
import TimingAllTen

/-!
# A full periodic solution, using only the loop for existence

The current radius does not depend on a numerical continuation
or any of the other edges. No uniqueness of the periodic orbit or
continuous choice of its initial state is claimed.
-/
noncomputable section
namespace HH10
open HH26 HH8 HHHit HHSection

theorem cycles : ∃ δ : ℝ, 0 < δ ∧ δ ≤ 1/1000 ∧
    ∀ J, |J-J0| ≤ δ → WholeOrbit J := by
  obtain ⟨r,pos,sm,strip⟩ := robust (by norm_num [Valid]) S0.direct.edge
  refine ⟨r/2,half_pos pos,(half_lt_self pos).le.trans sm,?_⟩
  intro J hJ
  have dist := hJ.trans_lt (half_lt_self pos)
  have wide : Wide J := dist.le.trans sm
  exact (periodic_in_strip wide (strip J dist) miranda).whole wide

theorem cycle_at_center : RefinedOrbit := by
  obtain ⟨δ,d,_,h⟩ := cycles
  exact (h J0 (by simpa only [sub_self,abs_zero] using d.le)).refined clockBand

end HH10
#check HH10.cycles
#check HH10.cycle_at_center
#print axioms HH10.cycles
#print axioms HH10.cycle_at_center

````

### `formal/DirectTen.lean`

````lean
<!-- R10 formal/DirectTen.lean 2314 093c67d15816548a1e7d0a0b797ca1d5a5a23469b7188a23c40cf235d40fca2a -->
import TimingTen0

/-!
# A second certificate for the self-loop

Project the shared return at source 0 directly into target 0. Keeping the
new offset signed until after projection saves one millionth in each of
the last two bounds. No comparison of the two target charts is used.
-/
noncomputable section
namespace HH10.S0
open HH8 HH26 HH26.Gram HH9 HH9.Shared HHLink
open scoped Matrix

def directOffset : RV := (fun k => (posN k : ℝ)/10^20) - pack (center 0)
def directCap : V3 := ![493036/10^6,351861/10^6,6568/10^6]

private theorem cons2 {α : Type} {m : ℕ} (x : α) (v : Fin (m+2) → α) :
    Matrix.vecCons x v 2 = v 1 := rfl
private theorem cons3 {α : Type} {m : ℕ} (x : α) (v : Fin (m+3) → α) :
    Matrix.vecCons x v 3 = v 2 := rfl

set_option maxHeartbeats 16000000 in
theorem directRows (k : Fin 3) :
    cost w h L directOffset (Signed.Hrow v k) k < directCap k := by
  have c0 : (0 : Fin 3).castSucc = 0 := rfl
  have c1 : (1 : Fin 3).castSucc = 1 := rfl
  have c2 : (2 : Fin 3).castSucc = 2 := rfl
  simp only [cost, Pi.sub_apply, Pi.smul_apply, smul_eq_mul, Pi.add_apply,
    Matrix.vecMul, Matrix.mul_apply, Matrix.mulVec, dotProduct, Fin.sum_univ_succ,
    liftV, mat, vec, Matrix.of_apply]
  fin_cases k <;>
    norm_num [Signed.Hrow, Signed.extended, allowance, vtol, v, HH9.speed, speedN, h, L,
      directOffset, posN, Pi.sub_apply, pack, center, show (0 : ℤ).toNat = 0 from rfl,
      trial, grid, w, c0, c1, c2, HH8.S, HH8.A, cons2, cons3, params, determinant,
      HH26.cross, HH26.dot, M, N, H, HH26.row, val, HH26.S, B, aim, directCap,
      Pi.single_apply, show (2 : Fin 3) ≠ 0 by decide, abs_of_pos, abs_of_neg]

theorem direct : HH9.Result 0 0 directCap 1845 := by
  have pos0 : ∀ k, |p253.ref (T 0 - HHTrial.time 253) k - pack (center 0) k -
      directOffset k| ≤ 1/10^16 := EndCheck.position arrival_checked 0
  have ok0 (k : Fin 3) : directCap k ≤ limit k := by
    fin_cases k <;> norm_num [directCap, limit, cons2]
  have cert : HH9.Result 0 0 directCap 2000 :=
    HH9.Shared.finish (by norm_num [Valid]) (prefixAll start) au253 an253 bx253 jac253
      control_checked band riseP pos0 speed small up tight directRows ok0
  exact ⟨cert.edge, cert.sharp, precise.timing⟩

end HH10.S0
#print axioms HH10.S0.directRows
#print axioms HH10.S0.direct

````

### `formal/GraphTen.lean`

````lean
<!-- R10 formal/GraphTen.lean 1106 2754ac5590185b3c9513dc8e207544de7a4e7dda6338bf9c7b55a94e2d2cac82 -->
import GraphBaseTen
import Reduction9
import BinaryFactor9

/-! # Reduce the hypotheses of the Round 9 implication to fourteen successors. -/
noncomputable section
namespace HH10

theorem reduction (h : Bundle) (rem : Remaining) : HH9.Remaining := by
  intro i j ed n7 n8 n9
  by_cases new : i ≤ 2 ∨ 20 ≤ i
  · exact h.edge i j ed new
  unfold HH.Edge at ed
  rw [show j = i+1 by omega]
  exact rem i (by unfold Uncovered; omega)

/-- Relative to the checked rows, the full covering hypothesis is
equivalent to these fourteen successors. This is an equivalence of
covering estimates, without a necessity claim for chaos. -/
theorem exact_remainder (h : Checked) : Remaining ↔ HH26.Tilted := by
  constructor
  · intro rem i j ed
    by_cases src : Uncovered i
    · have eq : j = i+1 := by
        unfold Uncovered at src
        unfold HH.Edge at ed
        omega
      rw [eq]
      exact rem i src
    · exact h i j ed src
  · intro full i src
    apply full
    unfold Uncovered at src
    unfold HH.Edge
    omega

end HH10
#print axioms HH10.reduction
#print axioms HH10.exact_remainder

````

### `formal/ArrivalTenCore.lean`

````lean
<!-- R10 formal/ArrivalTenCore.lean 5514 2092bf1b52a94bbcceab26dd1db3a2a45fe46d45d00ca4155231a765d6a7c489 -->
import ArrivalTests9

/-!
# Arrival checks along a shared reference trajectory

At the prescribed return time of each source, the common polynomial
need not be centered at the target. Check the rounded *absolute* position
at the exact phase to one unit of 10⁻²⁰. Subtract the target center from
both sides to recover the signed offset used in the terminal projection.
Check velocity over the entire time bracket, as in ArrivalBounds9.
-/
namespace HH10.EndCheck
open HH8 HHTrial HHHit HHLink HHSection HH26 Set HHPacked
open HH9 (phase phase_clock speedOK speed radiusN)

def rounded (p : Packet) (a : ℤ) (y : IV) (k : Fin 4) : Bool :=
  let b := horner a a HH26.S (p.y.get k)
  decide ((y k - 1)*HHTrial.S*b.scale ≤ 10^20*b.lo ∧
          10^20*b.hi ≤ (y k + 1)*HHTrial.S*b.scale)

def check (i : ℤ) (n : ℕ) (p : Packet) (y d : IV) : Bool :=
  let a := phase i n
  decide (0 ≤ a - 8000*HH26.B ∧ a + 8000*HH26.B ≤ HH26.S ∧
    rising p ∧ ∀ k, rounded p a y k = true ∧ speedOK p a d k = true)

variable {i : ℤ} {n : ℕ} {p : Packet} {y d : IV}

theorem arrival_parts (ok : check i n p y d = true) :
    0 ≤ phase i n - 8000*HH26.B ∧ phase i n + 8000*HH26.B ≤ HH26.S ∧
    rising p ∧ ∀ k, rounded p (phase i n) y k = true ∧ speedOK p (phase i n) d k = true :=
  of_decide_eq_true ok

private theorem hs26 : 0 < (HH26.S:ℝ) := by norm_num [HH26.S]

private theorem rad :
    eta * 16 * (HH26.S:ℝ) = 8000*HH26.B := by norm_num [eta,HH26.val,B,HH26.S]

theorem band (ok : check i n p y d = true) :
    Icc (T i - eta) (T i + eta) ⊆ Icc (time n) (time (n+1)) := by
  obtain ⟨l,u,_⟩ := arrival_parts ok
  have a : (0:ℝ) ≤ phase i n - 8000*(HH26.B:ℝ) := by exact_mod_cast l
  have b : (phase i n:ℝ) + 8000*HH26.B ≤ HH26.S := by exact_mod_cast u
  rw [time_next]
  apply Icc_subset_Icc
  · apply (mul_le_mul_iff_left₀ hs26).mp
    linarith only [phase_clock i n,rad,a]
  · apply (mul_le_mul_iff_left₀ hs26).mp
    linarith only [phase_clock i n,rad,b]

theorem rounded_position (ok : check i n p y d = true) (k : Fin 4) :
    |p.ref (T i-time n) k - (y k:ℝ)/10^20| ≤ 1/10^20 := by
  obtain ⟨l0,_,_,checks⟩ := arrival_parts ok
  have bpos : 0 ≤ HH26.B := by norm_num [B,HH26.S]
  have a : 0 ≤ phase i n := by linarith only [l0,bpos]
  let coeff := p.y.get k
  let b := horner (phase i n) (phase i n) HH26.S coeff
  let z := (T i-time n)*16
  have h : 0 < (b.scale:ℝ) ∧ (b.lo:ℝ) ≤ curve z coeff*b.scale ∧
      curve z coeff*b.scale ≤ (b.hi:ℝ) :=
    horner_sound coeff a (by norm_num [HH26.S]) (phase_clock i n).ge (phase_clock i n).le
  have g : ((y k - 1)*HHTrial.S*b.scale ≤ 10^20*b.lo ∧
      10^20*b.hi ≤ (y k + 1)*HHTrial.S*b.scale) := of_decide_eq_true (checks k).1
  have l : ((y k:ℝ) - 1)*HHTrial.S*b.scale ≤ 10^20*(b.lo:ℝ) :=
    by exact_mod_cast g.1
  have r : 10^20*(b.hi:ℝ) ≤ ((y k:ℝ) + 1)*HHTrial.S*b.scale :=
    by exact_mod_cast g.2
  rw [abs_le]
  change -(1/10^20:ℝ) ≤ curve z coeff / HHTrial.S - (y k:ℝ)/10^20 ∧
    curve z coeff / HHTrial.S - (y k:ℝ)/10^20 ≤ (1:ℝ)/10^20
  have sp := HHTrial.pos
  constructor
  · field_simp
    apply (mul_le_mul_iff_left₀ h.1).mp
    linarith only [l,h.2.1]
  · field_simp
    apply (mul_le_mul_iff_left₀ h.1).mp
    linarith only [r,h.2.2]

theorem position (ok : check i n p y d = true) (j : ℤ) (k : Fin 4) :
    |p.ref (T i-time n) k - pack (center j) k -
      (((fun t => (y t:ℝ)/10^20) : RV) - pack (center j)) k| ≤ 1/10^16 := by
  rw [Pi.sub_apply,sub_sub_sub_cancel_right]
  exact (rounded_position ok k).trans (by norm_num)

theorem speedTrial (ok : check i n p y d = true)
    (k : Fin 4) {s : ℝ} (hs : s ∈ Icc (T i - eta) (T i + eta)) :
    |p.vel (s-time n) k - speed d k| ≤ vtol k := by
  obtain ⟨l0,_,_,checks⟩ := arrival_parts ok
  let coeff := prime (p.y.get k)
  let b := horner (phase i n - 8000*B) (phase i n + 8000*B) HH26.S coeff
  let z := (s-time n)*16
  have ht : ((phase i n - 8000*B:ℤ):ℝ) ≤ z*(HH26.S:ℝ) ∧
      z*(HH26.S:ℝ) ≤ ((phase i n + 8000*B:ℤ):ℝ) := by
    unfold z
    push_cast
    have a := mul_le_mul_of_nonneg_right hs.1 hs26.le
    have u := mul_le_mul_of_nonneg_right hs.2 hs26.le
    constructor <;> linarith only [phase_clock i n,rad,a,u]
  have h : 0 < (b.scale:ℝ) ∧ (b.lo:ℝ) ≤ curve z coeff*b.scale ∧
      curve z coeff*b.scale ≤ (b.hi:ℝ) :=
    horner_sound coeff l0 (by norm_num [HH26.S]) ht.1 ht.2
  have g : ((d k - radiusN k)*HHTrial.S*b.scale ≤ 16*10^10*b.lo ∧
      16*10^10*b.hi ≤ (d k + radiusN k)*HHTrial.S*b.scale) := of_decide_eq_true (checks k).2
  have l : ((d k:ℝ) - radiusN k)*HHTrial.S*b.scale ≤ 16*10^10*(b.lo:ℝ) :=
    by exact_mod_cast g.1
  have r : 16*10^10*(b.hi:ℝ) ≤ ((d k:ℝ) + radiusN k)*HHTrial.S*b.scale :=
    by exact_mod_cast g.2
  have e : vtol k = (radiusN k:ℝ)/10^10 := by fin_cases k <;> norm_num [vtol,radiusN]
  rw [e, abs_le]
  change -((radiusN k:ℝ)/10^10) ≤ curve z coeff * 16 / HHTrial.S - (d k:ℝ)/10^10 ∧
    curve z coeff * 16 / HHTrial.S - (d k:ℝ)/10^10 ≤ (radiusN k:ℝ)/10^10
  have sp := HHTrial.pos
  constructor
  · field_simp
    apply (mul_le_mul_iff_left₀ h.1).mp
    linarith only [l,h.2.1]
  · field_simp
    apply (mul_le_mul_iff_left₀ h.1).mp
    linarith only [r,h.2.2]

end HH10.EndCheck
#print axioms HH10.EndCheck.band
#print axioms HH10.EndCheck.rounded_position
#print axioms HH10.EndCheck.position
#print axioms HH10.EndCheck.speedTrial

````

### `formal/CountTen.lean`

````lean
<!-- R10 formal/CountTen.lean 2768 f4f713fca5f296e41bb95f44d437056306b035d031f0850d7230dc7804e8a5ba -->
import GraphBaseTen

/-!
# Counting the graph obligations

These finite sets record the allocation of estimates to this proof.
The open list describes the missing inputs to the graph argument.
It makes no assertion that those estimates are false.
-/
namespace HH10

def covered : Finset (ℤ × ℤ) :=
  ⟨([(0,0),(0,1),(1,2),(2,3),(7,8),(8,9),(9,10),(20,21),(21,22),(22,23),
   (23,24),(24,25),(25,0)] : List (ℤ × ℤ)), by decide⟩

def pending : Finset (ℤ × ℤ) :=
  ⟨([(3,4),(4,5),(5,6),(6,7),(10,11),(11,12),(12,13),(13,14),(14,15),
   (15,16),(16,17),(17,18),(18,19),(19,20)] : List (ℤ × ℤ)), by decide⟩

set_option maxRecDepth 5000
set_option maxHeartbeats 4000000

theorem mem_covered (i j : ℤ) :
    (i,j) ∈ covered ↔ HH.Edge i j ∧ ¬ Uncovered i := by
  constructor
  · intro mem
    simp only [covered,Finset.mem_mk,Multiset.mem_coe,List.mem_cons,List.not_mem_nil,or_false,Prod.mk.injEq] at mem
    unfold HH.Edge Uncovered
    rcases mem with m|m|m|m|m|m|m|m|m|m|m|m|m <;> omega
  · rintro ⟨ed,src⟩
    unfold HH.Edge at ed
    unfold Uncovered at src
    have choices : i = 0 ∨ i = 1 ∨ i = 2 ∨ i = 7 ∨ i = 8 ∨ i = 9 ∨ i = 20 ∨ i = 21 ∨ i = 22 ∨ i = 23 ∨ i = 24 ∨ i = 25 := by omega
    rcases choices with rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl <;>
      norm_num [covered] <;> omega

theorem mem_pending (i j : ℤ) :
    (i,j) ∈ pending ↔ HH.Edge i j ∧ Uncovered i := by
  constructor
  · intro mem
    simp only [pending,Finset.mem_mk,Multiset.mem_coe,List.mem_cons,List.not_mem_nil,or_false,Prod.mk.injEq] at mem
    unfold HH.Edge Uncovered
    rcases mem with m|m|m|m|m|m|m|m|m|m|m|m|m|m <;> omega
  · rintro ⟨ed,src⟩
    unfold HH.Edge at ed
    unfold Uncovered at src
    have choices : i = 3 ∨ i = 4 ∨ i = 5 ∨ i = 6 ∨ i = 10 ∨ i = 11 ∨ i = 12 ∨ i = 13 ∨ i = 14 ∨ i = 15 ∨ i = 16 ∨ i = 17 ∨ i = 18 ∨ i = 19 := by omega
    rcases choices with rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl <;>
      norm_num [pending] <;> omega

theorem listed (i j : ℤ) : (i,j) ∈ covered ∪ pending ↔ HH.Edge i j := by
  rw [Finset.mem_union,mem_covered,mem_pending]
  by_cases h : Uncovered i <;> simp [h]

theorem count :
    covered.card = 13 ∧ pending.card = 14 ∧ (covered ∪ pending).card = 27 := by
  have hd : Disjoint covered pending := by
    apply Finset.disjoint_left.mpr
    rintro ⟨i,j⟩ l r
    exact (mem_covered i j |>.mp l).2 (mem_pending i j |>.mp r).2
  have hc : covered.card = 13 := rfl
  have hp : pending.card = 14 := rfl
  exact ⟨hc,hp,by rw [Finset.card_union_of_disjoint hd,hc,hp]⟩

end HH10
#print axioms HH10.count
#print axioms HH10.mem_covered
#print axioms HH10.mem_pending
#print axioms HH10.listed

````

### `formal/CubeTen.lean`

````lean
<!-- R10 formal/CubeTen.lean 6241 c359c461816e1a3fd43b9854bf0640252f4419af88632065e2e643c75c3b8034 -->
import Mathlib.Data.Matrix.Basic
import Mathlib.Tactic.Ring

/-!
# A three-dimensional discrete Poincaré–Miranda lemma

On each oriented square take the discrete integral of `G dH` around its
perimeter, weighted by the value of `F` at its lower corner. The signed sum
over the faces of a cell vanishes if any one label is constant on the cell.
Internal faces cancel in the sum over the entire grid. The boundary conditions
make the remaining sum equal to one.
-/
namespace HH10
open Finset

/-- A vertex of this unit cell has a different label from the lower corner. -/
def Changes (F : ℕ → ℕ → ℕ → ℤ) (i j k : ℕ) : Prop :=
  ∃ a ≤ 1, ∃ b ≤ 1, ∃ c ≤ 1, F (i+a) (j+b) (k+c) ≠ F i j k

private def area (G H : ℕ → ℕ → ℤ) (j k : ℕ) : ℤ :=
  (G (j+1) k - G j k) * (H (j+1) (k+1) - H (j+1) k) -
  (G j (k+1) - G j k) * (H (j+1) (k+1) - H j (k+1))

private theorem telescope (A : ℕ → ℕ → ℤ) (n : ℕ) :
    (∑ j ∈ range n, ∑ k ∈ range n, (A (j+1) k - A j k)) =
    ∑ k ∈ range n, (A n k - A 0 k) := by
  rw [sum_comm]
  apply sum_congr rfl
  intro k _
  exact sum_range_sub (fun j => A j k) n

private theorem area_total (G H : ℕ → ℕ → ℤ) (n : ℕ)
    (g0 : ∀ k, G 0 k = 0) (g1 : ∀ k, G n k = 1)
    (h0 : ∀ j, H j 0 = 0) (h1 : ∀ j, H j n = 1) :
    (∑ j ∈ range n, ∑ k ∈ range n, area G H j k) = 1 := by
  let A := fun j k => G j k * (H j (k+1) - H j k)
  let B := fun j k => G j k * (H (j+1) k - H j k)
  have boundary (j k : ℕ) :
      area G H j k = (A (j+1) k - A j k) - (B j (k+1) - B j k) := by
    dsimp [area, A, B]
    ring
  calc
    _ = (∑ j ∈ range n, ∑ k ∈ range n, (A (j+1) k - A j k)) -
        (∑ j ∈ range n, ∑ k ∈ range n, (B j (k+1) - B j k)) := by
      simp only [boundary, sum_sub_distrib]
    _ = (∑ k ∈ range n, (A n k - A 0 k)) -
        (∑ j ∈ range n, (B j n - B j 0)) := by
      rw [telescope A n]
      congr 1
      apply sum_congr rfl
      intro j _
      exact sum_range_sub (B j) n
    _ = 1 := by simp [A, B, g0, g1, h0, h1, sum_range_sub (H n)]

private def faceX (F G H : ℕ → ℕ → ℕ → ℤ) (i j k : ℕ) : ℤ :=
  F i j k * area (G i) (H i) j k

private def faceY (F G H : ℕ → ℕ → ℕ → ℤ) (i j k : ℕ) : ℤ :=
  F i j k * area (fun z x => G x j z) (fun z x => H x j z) k i

private def faceZ (F G H : ℕ → ℕ → ℕ → ℤ) (i j k : ℕ) : ℤ :=
  F i j k * area (fun x y => G x y k) (fun x y => H x y k) i j

private def flux (F G H : ℕ → ℕ → ℕ → ℤ) (i j k : ℕ) : ℤ :=
  (faceX F G H (i+1) j k - faceX F G H i j k) +
  (faceY F G H i (j+1) k - faceY F G H i j k) +
  (faceZ F G H i j (k+1) - faceZ F G H i j k)

private theorem flux_total (F G H : ℕ → ℕ → ℕ → ℤ) (n : ℕ)
    (f0 : ∀ j k, F 0 j k = 0) (f1 : ∀ j k, F n j k = 1)
    (g0 : ∀ i k, G i 0 k = 0) (g1 : ∀ i k, G i n k = 1)
    (h0 : ∀ i j, H i j 0 = 0) (h1 : ∀ i j, H i j n = 1) :
    (∑ i ∈ range n, ∑ j ∈ range n, ∑ k ∈ range n, flux F G H i j k) = 1 := by
  have fx : (∑ i ∈ range n, ∑ j ∈ range n, ∑ k ∈ range n,
      (faceX F G H (i+1) j k - faceX F G H i j k)) = 1 := by
    rw [sum_comm]
    refine Eq.trans ?_ (area_total (G n) (H n) n (g0 n) (g1 n) (h0 n) (h1 n))
    apply sum_congr rfl
    intro j _
    rw [telescope (fun i k => faceX F G H i j k) n]
    simp [faceX, f0, f1]
  have fy (i : ℕ) : (∑ j ∈ range n, ∑ k ∈ range n,
      (faceY F G H i (j+1) k - faceY F G H i j k)) = 0 := by
    rw [telescope (faceY F G H i) n]
    simp [faceY, area, g0, g1]
  have fz (i j : ℕ) : (∑ k ∈ range n, (faceZ F G H i j (k+1) - faceZ F G H i j k)) = 0 := by
    rw [sum_range_sub (faceZ F G H i j) n]
    simp [faceZ, area, h0, h1]
  simp only [flux, sum_add_distrib, fx, fy, fz, add_zero]

private theorem corners {F : ℕ → ℕ → ℕ → ℤ} {i j k : ℕ} (h : ¬ Changes F i j k) :
    F (i+1) j k = F i j k ∧ F i (j+1) k = F i j k ∧ F i j (k+1) = F i j k ∧
    F (i+1) (j+1) k = F i j k ∧ F (i+1) j (k+1) = F i j k ∧ F i (j+1) (k+1) = F i j k ∧
    F (i+1) (j+1) (k+1) = F i j k := by
  have same (a b c : ℕ) (ha : a ≤ 1) (hb : b ≤ 1) (hc : c ≤ 1) :
      F (i+a) (j+b) (k+c) = F i j k := by
    by_contra ne
    exact h ⟨a, ha, b, hb, c, hc, ne⟩
  have z : 0 ≤ (1 : ℕ) := Nat.zero_le _
  exact ⟨same 1 0 0 le_rfl z z, same 0 1 0 z le_rfl z, same 0 0 1 z z le_rfl,
    same 1 1 0 le_rfl le_rfl z, same 1 0 1 le_rfl z le_rfl, same 0 1 1 z le_rfl le_rfl,
    same 1 1 1 le_rfl le_rfl le_rfl⟩

set_option maxHeartbeats 1000000 in
private theorem flux_changes (F G H : ℕ → ℕ → ℕ → ℤ) (i j k : ℕ)
    (nz : flux F G H i j k ≠ 0) :
    Changes F i j k ∧ Changes G i j k ∧ Changes H i j k := by
  refine ⟨?_, ?_, ?_⟩
  · by_contra h
    apply nz
    obtain ⟨a, b, c, _⟩ := corners h
    simp only [flux, faceX, faceY, faceZ, area, a, b, c]
    ring
  · by_contra h
    apply nz
    obtain ⟨a, b, c, d, e, f, _⟩ := corners h
    simp [flux, faceX, faceY, faceZ, area, a, b, c, d, e, f]
  · by_contra h
    apply nz
    obtain ⟨a, b, c, d, e, f, g⟩ := corners h
    simp [flux, faceX, faceY, faceZ, area, a, b, c, d, e, f, g]

/-- With opposite integer labels 0 and 1 on each pair of faces, some cell
contains a change in all three labels. Interior labels can be arbitrary. -/
theorem discrete_miranda (F G H : ℕ → ℕ → ℕ → ℤ) (n : ℕ) (_hn : 0 < n)
    (f0 : ∀ j k, F 0 j k = 0) (f1 : ∀ j k, F n j k = 1)
    (g0 : ∀ i k, G i 0 k = 0) (g1 : ∀ i k, G i n k = 1)
    (h0 : ∀ i j, H i j 0 = 0) (h1 : ∀ i j, H i j n = 1) :
    ∃ i < n, ∃ j < n, ∃ k < n, Changes F i j k ∧ Changes G i j k ∧ Changes H i j k := by
  by_contra none
  have zero : (∑ i ∈ range n, ∑ j ∈ range n, ∑ k ∈ range n, flux F G H i j k) = 0 := by
    apply sum_eq_zero
    intro i hi
    apply sum_eq_zero
    intro j hj
    apply sum_eq_zero
    intro k hk
    by_contra nz
    exact none ⟨i, mem_range.mp hi, j, mem_range.mp hj, k, mem_range.mp hk,
      flux_changes F G H i j k nz⟩
  rw [flux_total F G H n f0 f1 g0 g1 h0 h1] at zero
  exact one_ne_zero zero

end HH10
#print axioms HH10.discrete_miranda

````

### `formal/EscapeTen.lean`

````lean
<!-- R10 formal/EscapeTen.lean 7007 f672fb9ba043cbfa51b0145535914fe72269a6fe340291259f308aaf0074f94d -->
import LoopTen

/-!
# An infinite past leading to a prescribed exit

Put the last visit to strip 0 at integer time zero, independently of
the length of the delay. The closed constraints in the product of
patches impose the last transverse coordinate and every return up to
visit 3. There is no return requirement after that visit.
-/
noncomputable section
namespace HH10
open HHHit HH26 HHSection HH8 HH9 Set

/-- Only indices through 3 describe the orbit. -/
structure Escape (J r : ℝ) (x : ℤ → State) : Prop where
  past : ∀ k ≤ 0, x k ∈ patch 0
  one : x 1 ∈ patch 1
  two : x 2 ∈ patch 2
  three : x 3 ∈ patch 3
  level : ν 3 (x 3) = r
  step : ∀ k < 3, nextAt J (x k) = x (k+1)
  physical : ∀ k < 3, Joint.StartsAt (J,x k) ∧ FirstAt J (x k) (waitAt J (x k)) ∧
    |waitAt J (x k) - T (max 0 k)| < eta ∧ 15 < waitAt J (x k) ∧
    waitAt J (x k) < 19 ∧ flow J (x k,waitAt J (x k)) = x (k+1)

variable {δ J r : ℝ} {x : ℤ → State}

private def labelAt (k : ℤ) : ℤ := min 3 (max 0 k)

private theorem outgoing (h : Nearby δ) (hJ : |J-J0| ≤ δ) (k : ℤ) (hk : k < 3) :
    Valid (labelAt k) ∧ StripAt J (labelAt k) (labelAt (k+1)) := by
  refine ⟨by unfold Valid labelAt; omega,h.all J hJ _ _ ?_ ?_⟩
  · unfold HH.Edge labelAt
    omega
  · unfold Uncovered labelAt
    omega

/-- The start of the finite flight is moved farther into the past as
more matching conditions are imposed. The level constraint never moves. -/
private theorem aligned (h : Nearby δ) (hJ : |J-J0| ≤ δ) (hr : r ∈ U) (u : Finset ℤ) :
    ∃ x : ℤ → State, (∀ k, x k ∈ patch (labelAt k)) ∧ ν 3 (x 3) = r ∧
      ∀ k ∈ u, k < 3 → nextAt J (x k) = x (k+1) := by
  let d := u.sup Int.natAbs
  obtain ⟨s,_,live,out⟩ := h.line d J hJ r r r hr hr hr
  let z : Aug := (J,tilt 20 (s,r,r))
  let atTime : ℤ → ℕ := fun k => min (9+d) (6+(k+d).toNat)
  refine ⟨fun k => visit (atTime k) z,?_,?_,?_⟩
  · intro k
    have hit := live.2 (atTime k) (min_le_left _ _)
    have e : delayed d (atTime k) = labelAt k := by
      unfold delayed atTime labelAt
      split_ifs <;> omega
    rw [e] at hit
    exact hit
  · dsimp only
    rw [show atTime 3 = 9+d by unfold atTime; omega]
    exact out
  · intro k hu hk
    have le : k.natAbs ≤ d := Finset.le_sup (f := Int.natAbs) hu
    have e : atTime (k+1) = (atTime k).succ := by unfold atTime; omega
    dsimp only
    rw [e,visit]

set_option maxHeartbeats 1000000 in
theorem Nearby.escape (h : Nearby δ) (hJ : |J-J0| ≤ δ) (r : ℝ) (hr : r ∈ U) :
    ∃ x, Escape J r x := by
  have wide : Wide J := hJ.trans h.small
  let W : Set (ℤ → State) := {x | ∀ k, x k ∈ patch (labelAt k)}
  have cw : IsCompact W := isCompact_pi_infinite (s := fun k => patch (labelAt k))
    (fun _ => patch_compact _)
  let L : Set (ℤ → State) := {x | ν 3 (x 3) = r}
  have cl : IsClosed L := isClosed_eq ((nu_cont 3).comp (continuous_apply 3)) continuous_const
  let C : ℤ → Set (ℤ → State) := fun k =>
    if k < 3 then HH.edgeSet (nextAt J) (patch (labelAt k)) k else univ
  have cc : ∀ k, IsClosed (C k) := by
    intro k
    unfold C
    split
    · rename_i hk
      obtain ⟨v,s⟩ := outgoing h hJ k hk
      exact HH.edgeClosed (patch_compact _) (Joint.next_cont v wide s) _
    · exact isClosed_univ
  have finite : ∀ u : Finset ℤ, ((W ∩ L) ∩ ⋂ k ∈ u, C k).Nonempty := by
    intro u
    obtain ⟨y,mem,level,step⟩ := aligned h hJ hr u
    refine ⟨y,⟨mem,level⟩,mem_iInter₂.mpr ?_⟩
    intro k hk
    unfold C
    split
    · rename_i lt
      exact ⟨mem k,step k hk lt⟩
    · exact mem_univ _
  obtain ⟨y,⟨mem,level⟩,matchAll⟩ := (cw.inter_right cl).inter_iInter_nonempty C cc finite
  have step (k : ℤ) (hk : k < 3) : nextAt J (y k) = y (k+1) := by
    have link := mem_iInter.mp matchAll k
    rw [show C k = _ from if_pos hk] at link
    exact link.2
  refine ⟨y,?_,mem 1,mem 2,mem 3,level,step,?_⟩
  · intro k hk
    have p := mem k
    rw [show labelAt k = 0 by unfold labelAt; omega] at p
    exact p
  intro k hk
  obtain ⟨v,s⟩ := outgoing h hJ k hk
  refine ⟨Joint.starts v wide s (mem k),?_⟩
  have witness : ∃ t, FirstAt J (y k) t ∧ |t - T (labelAt k)| < eta := by
    obtain ⟨q,hq,eq⟩ := mem k
    obtain ⟨_,t,hit,err,_⟩ := s q hq
    rw [← eq]
    exact ⟨t,hit,err⟩
  obtain ⟨t,hit,err⟩ := witness
  obtain ⟨_,_,_,lo,hi⟩ := center_box v
  obtain ⟨a,b⟩ := abs_lt.mp err
  rw [waitAt,Joint.duration hit,← show labelAt k = max 0 k by unfold labelAt; omega]
  refine ⟨hit,err,?_,?_,(Joint.returned hit).symm.trans (step k hk)⟩ <;>
    linarith only [a,b,lo,hi,eta_pos.2]

/-- Every finite portion is one physical flow segment. Its duration grows
at least linearly with the number of visits, including into the past. -/
theorem Escape.segment (e : Escape J r x) (i : ℤ) (n : ℕ) (hi : i+n ≤ 3) :
    visit n (J,x i) = x (i+n) ∧
    15 * (n:ℝ) ≤ totalTime n (J,x i) ∧ totalTime n (J,x i) ≤ 19 * (n:ℝ) ∧
    flow J (x i,totalTime n (J,x i)) = x (i+n) := by
  have wide : Wide J := (e.physical 0 (by decide)).1.1
  have comp := flow_complete wide
  induction n with
  | zero => simp [visit,totalTime,comp.start]
  | succ n ih =>
    obtain ⟨atN,lo,up,eq⟩ := ih (by omega)
    have lt : i+n < 3 := by omega
    obtain ⟨_,f,_,a,b,arr⟩ := e.physical _ lt
    have safe : Safe (x i) := (e.physical i (by omega)).1.2.1
    have nonneg := (mul_nonneg (by norm_num : (0:ℝ) ≤ 15) (Nat.cast_nonneg n)).trans lo
    have clock : intervalTime n (J,x i) = waitAt J (x (i+n)) := by
      rw [intervalTime,recordAt,atN]
      rfl
    rw [Nat.cast_succ,← add_assoc,visit,atN,totalTime,clock,Nat.cast_succ]
    refine ⟨e.step _ lt,?_,?_,?_⟩
    · linarith only [lo,a]
    · linarith only [up,b]
    · rw [comp.add safe nonneg f.pos.le,eq,arr]

/-- A repeated return would reproduce the terminal state too early. -/
theorem Escape.distinct (e : Escape J r x) : InjOn x (Iic 3) := by
  have noRepeat (i j : ℤ) (lt : i < j) (bound : j ≤ 3) (eq : x i = x j) : False := by
    let n := (3-j).toNat
    have last : j+n = 3 := by unfold n; omega
    have early : i+n < 3 := by omega
    have same : x (i+n) = x 3 := by
      rw [← (e.segment i n early.le).1,eq,(e.segment j n last.le).1,last]
    have mem : x (i+n) ∈ patch (max 0 (i+n)) := by
      rcases (show i+n ≤ 0 ∨ i+n = 1 ∨ i+n = 2 by omega) with h|h|h
      · rw [max_eq_left h]
        exact e.past _ h
      · rw [h]
        exact e.one
      · rw [h]
        exact e.two
    have bad := gap (by omega : 0 ≤ max 0 (i+n) ∧ max 0 (i+n) ≤ 2) mem e.three
    rw [same,sub_self] at bad
    norm_num at bad
  intro i hi j hj eq
  rcases lt_trichotomy i j with lt|same|gt
  · exact (noRepeat i j lt hj eq).elim
  · exact same
  · exact (noRepeat j i gt hi eq.symm).elim

end HH10

#print axioms HH10.Nearby.escape
#print axioms HH10.Escape.segment
#print axioms HH10.Escape.distinct

````

### `formal/FlowInstabilityTen.lean`

````lean
<!-- R10 formal/FlowInstabilityTen.lean 11140 b056e92bdee7ca596b248dbec028fd32fa0866c1259fd9f674e004789419841c -->
import InstabilityTen

/-!
# Instability at physical times

Sweep out the flights of the invariant kernel. The resulting compact
set is invariant under every nonnegative flow time. Every point in
patch 3 has positive upward speed and therefore misses the interiors
of these first-return flights. It also misses the endpoints in patch 0.
Taking all one-step flights from 0 to 0 on the closed current interval
makes the positive separation uniform in the current. Finally the
perturbations from InstabilityTen reach patch 3 at arbitrarily late
physical times, separated even from every phase of the invariant set.
-/
noncomputable section
namespace HH10
open HHHit HH26 HHSection HH8 HH9 Set

def sweepOf {X : Type} (A : Set X) (T : X → ℝ) (F : X × ℝ → State) : Set State :=
  {y | ∃ x ∈ A, ∃ s ∈ Icc 0 (T x), F (x,s) = y}

def swept (J : ℝ) := sweepOf (kernelAt J) (waitAt J) (flow J)

def Escapes (δ J ρ : ℝ) : Prop :=
  ∀ x ∈ sensitive δ J, ∀ ε : ℝ, 0 < ε → ∀ L : ℝ,
    ∃ y ∈ patch 0, dist x y < ε ∧ ∃ t : ℝ, 0 ≤ t ∧ L < t ∧
      flow J (y,t) ∈ patch 3 ∧ (∀ w ∈ swept J, ρ < dist w (flow J (y,t))) ∧
      ρ < dist (flow J (x,t)) (flow J (y,t))

structure FlowInstability (δ J : ℝ) : Prop where
  sectionResult : Instability δ J
  sub : kernelAt J ⊆ swept J
  safe : swept J ⊆ {x | Safe x}
  compact : IsCompact (swept J)
  invariant : ∀ t : ℝ, 0 ≤ t → (fun x => flow J (x,t)) '' swept J = swept J
  escapes : ∃ ρ > 0, Escapes δ J ρ

private theorem sweep_compact {X : Type} [TopologicalSpace X] [T2Space X]
    {A : Set X} {T : X → ℝ} {F : X × ℝ → State}
    (ca : IsCompact A) (ct : ContinuousOn T A) (cf : Continuous F) :
    IsCompact (sweepOf A T F) := by
  obtain ⟨B,hb⟩ := ca.exists_bound_of_continuousOn ct
  let R := A ×ˢ Icc (0:ℝ) B
  let D := {p ∈ R | p.2 ≤ T p.1}
  have cr : IsCompact R := ca.prod isCompact_Icc
  have cd : IsCompact D := cr.of_isClosed_subset
    (cr.isClosed.isClosed_le continuous_snd.continuousOn
      (ct.comp continuous_fst.continuousOn (fun _ hp => hp.1))) (fun _ hp => hp.1)
  have eq : sweepOf A T F = F '' D := by
    ext y
    constructor
    · rintro ⟨x,hx,s,hs,rfl⟩
      have le : T x ≤ B := (le_abs_self _).trans (by simpa using hb x hx)
      exact ⟨(x,s),⟨⟨hx,hs.1,hs.2.trans le⟩,hs.2⟩,rfl⟩
    · rintro ⟨⟨x,s⟩,hp,rfl⟩
      exact ⟨x,hp.1.1,s,⟨hp.1.2.1,hp.2⟩,rfl⟩
  rw [eq]
  exact cd.image cf

variable {δ J : ℝ} {x : State}

private theorem duration {t : ℝ} {i : ℤ} (hi : Valid i)
    (b : |t - T i| < eta) : 15 < t := by
  obtain ⟨_,_,_,a,_⟩ := center_box hi
  linarith only [a,(abs_lt.mp b).1,eta_pos.2]

theorem LoopCore.in_swept (k : LoopCore J) : kernelAt J ⊆ swept J := by
  intro x hx
  obtain ⟨st,hit,_⟩ := k.physical x hx
  exact ⟨x,hx,0,⟨le_rfl,hit.pos.le⟩,(flow_complete st.1).start _⟩

theorem LoopCore.swept_safe (k : LoopCore J) : swept J ⊆ {x | Safe x} := by
  rintro _ ⟨x,hx,s,hs,rfl⟩
  have st := (k.physical x hx).1
  exact (flow_complete st.1).safe x st.2.1 s hs.1

private theorem short_step (k : LoopCore J) (wide : Wide J) {t : ℝ}
    (ht : 0 ≤ t) (small : t ≤ 15) : (fun x => flow J (x,t)) '' swept J = swept J := by
  have c := flow_complete wide
  have bound (v : State) (hv : v ∈ kernelAt J) : t ≤ waitAt J v :=
    small.trans (duration (by unfold Valid; omega : Valid 0) (k.physical v hv).2.2.1).le
  apply Subset.antisymm
  · rintro _ ⟨_,⟨x,hx,s,hs,rfl⟩,rfl⟩
    obtain ⟨st,_,_,endpt⟩ := k.physical x hx
    change flow J (flow J (x,s),t) ∈ swept J
    rw [← c.add st.2.1 hs.1 ht]
    rcases le_or_gt (s+t) (waitAt J x) with le|gt
    · exact ⟨x,hx,s+t,⟨add_nonneg hs.1 ht,le⟩,rfl⟩
    have hy : nextAt J x ∈ kernelAt J := k.invariant.subset ⟨x,hx,rfl⟩
    have pos := sub_nonneg.mpr gt.le
    refine ⟨nextAt J x,hy,s+t-waitAt J x,⟨pos,?_⟩,?_⟩
    · exact le_trans (by linarith only [hs.2]) (bound _ hy)
    · rw [← endpt,← c.add st.2.1 (k.physical x hx).2.1.pos.le pos,add_sub_cancel]
  · rintro _ ⟨x,hx,s,hs,rfl⟩
    rcases le_or_gt t s with le|gt
    · refine ⟨flow J (x,s-t),⟨x,hx,s-t,⟨sub_nonneg.mpr le,
        (sub_le_self _ ht).trans hs.2⟩,rfl⟩,?_⟩
      change flow J (flow J (x,s-t),t) = _
      rw [← c.add (k.physical x hx).1.2.1 (sub_nonneg.mpr le) ht,sub_add_cancel]
    obtain ⟨y,hy,e⟩ := k.invariant.symm.subset hx
    have pos : 0 ≤ waitAt J y + s - t := by linarith only [bound _ hy,hs.1]
    refine ⟨flow J (y,waitAt J y+s-t),⟨y,hy,_,⟨pos,by linarith only [gt]⟩,rfl⟩,?_⟩
    obtain ⟨st,hit,_,endpt⟩ := k.physical y hy
    change flow J (flow J (y,waitAt J y+s-t),t) = _
    rw [← c.add st.2.1 pos ht,sub_add_cancel,c.add st.2.1 hit.pos.le hs.1,endpt,e]

theorem LoopCore.swept_invariant (k : LoopCore J) (wide : Wide J) (t : ℝ) (ht : 0 ≤ t) :
    (fun x => flow J (x,t)) '' swept J = swept J := by
  suffices ∀ n : ℕ, ∀ s : ℝ, 0 ≤ s → s ≤ 15*n →
      (fun x => flow J (x,s)) '' swept J = swept J by
    obtain ⟨n,hn⟩ := exists_nat_gt t
    exact this n t ht (by linarith only [ht,hn])
  intro n
  induction n with
  | zero =>
    intro s hs le
    exact short_step k wide hs (by norm_num at le; linarith only [le])
  | succ n ih =>
    intro s hs le
    by_cases sm : s ≤ 15
    · exact short_step k wide hs sm
    have pos : 0 ≤ s-15 := by linarith only [sm]
    have lim : s-15 ≤ 15*n := by rw [Nat.cast_succ] at le; linarith only [le]
    calc
      _ = (fun x => flow J (x,15)) '' ((fun x => flow J (x,s-15)) '' swept J) := by
        rw [image_image]
        apply image_congr
        intro x hx
        rw [← (flow_complete wide).add (k.swept_safe hx) pos (by norm_num),sub_add_cancel]
      _ = _ := by rw [ih _ pos lim,short_step k wide (by norm_num : (0:ℝ) ≤ 15) le_rfl]

private theorem terminal_up (wide : Wide J) (hx : x ∈ patch 3) :
    x.1 = 9/2 ∧ 0 < (field J x).1 := by
  have v : Valid 3 := by unfold Valid; omega
  obtain ⟨_,volts,up,_⟩ := launch v (patch_sub v hx)
  have eq : (field J x).1 = (field J0 x).1 + (J-J0) := by
    simp only [field,drive]
    ring
  have low := (abs_le.mp (show |J-J0| ≤ 1/1000 from wide)).1
  exact ⟨volts,by linarith only [up,eq,low]⟩

private theorem outside (hx : x ∈ patch 0) : x ∉ patch 3 := by
  intro hx'
  have g := gap (by decide : (0:ℤ) ≤ 0 ∧ (0:ℤ) ≤ 2) hx hx'
  rw [sub_self] at g
  norm_num at g

private def window (δ : ℝ) := stays (departure 1) 1 δ

private theorem one_step (h : Nearby δ) : History (departure 1) 1 δ := by
  refine history ⟨?_,h.small,?_⟩
  · intro k hk
    unfold Valid departure
    split <;> omega
  · intro k hk K hK
    rw [show k = 0 by omega]
    exact h.zero_strip hK

private theorem inside_window (h : Nearby δ) (hJ : |J-J0| ≤ δ) :
    swept J ⊆ sweepOf (window δ) elapsed family := by
  rintro _ ⟨x,hx,s,hs,rfl⟩
  have k := h.loopCore hJ
  refine ⟨(J,x),⟨hJ,?_⟩,s,hs,rfl⟩
  intro i hi
  rcases (show i = 0 ∨ i = 1 by omega) with rfl|rfl
  · exact k.sub hx
  · exact k.sub (k.invariant.subset ⟨x,hx,rfl⟩)

private theorem avoids_three (h : Nearby δ) :
    Disjoint (sweepOf (window δ) elapsed family) (patch 3) := by
  apply Set.disjoint_left.mpr
  rintro _ ⟨⟨K,x⟩,live,s,hs,rfl⟩ hit
  change flow K (x,s) ∈ patch 3 at hit
  have wide : Wide K := live.1.trans h.small
  have first : FirstAt K x (elapsed (K,x)) :=
    ((one_step h).first 0 (by decide) _ live).1
  rcases eq_or_lt_of_le hs.1 with eq|pos
  · rw [← eq,(flow_complete wide).start] at hit
    exact outside (live.2 0 (by decide)) hit
  rcases eq_or_lt_of_le hs.2 with eq|lt
  · rw [eq] at hit
    exact outside (live.2 1 le_rfl) hit
  obtain ⟨volts,up⟩ := terminal_up wide hit
  exact up.not_ge (first.earlier s pos lt volts).le

/-- A single radius separates the flights at all admissible currents. -/
theorem Nearby.flow_gap (h : Nearby δ) : ∃ ρ : ℝ, 0 < ρ ∧
    ∀ K, |K-J0| ≤ δ → ∀ w ∈ swept K, ∀ y ∈ patch 3, ρ < dist w y := by
  let A := sweepOf (window δ) elapsed family
  have c : IsCompact A := sweep_compact (one_step h).compact
    ((one_step h).elapsed 0 (by decide)) family_cont
  by_cases ne : (A ×ˢ patch 3).Nonempty
  · obtain ⟨p,hp,low⟩ := (c.prod (patch_compact 3)).exists_isMinOn ne continuous_dist.continuousOn
    have diff : p.1 ≠ p.2 := fun e =>
      disjoint_left.mp (avoids_three h) hp.1 (e.symm ▸ hp.2)
    have pos := dist_pos.mpr diff
    refine ⟨dist p.1 p.2/2,half_pos pos,?_⟩
    intro K hK w hw y hy
    exact (half_lt_self pos).trans_le (low (show (w,y) ∈ A ×ˢ patch 3 from
      ⟨inside_window h hK hw,hy⟩))
  · exact ⟨1,by norm_num,fun _ hK w hw y hy =>
      (ne ⟨(w,y),inside_window h hK hw,hy⟩).elim⟩

private theorem late_time (h : Nearby δ) {d : ℕ} {z : Aug}
    (live : z ∈ stays (departure d) (d+3) δ) :
    15 * ((d+3:ℕ):ℝ) ≤ totalTime (d+3) z := by
  suffices ∀ i ≤ d+3, 15 * (i:ℝ) ≤ totalTime i z from this _ le_rfl
  intro i
  induction i with
  | zero => intro _; simp [totalTime]
  | succ i ih =>
    intro hi
    have v : Valid (departure d i) := by unfold Valid departure; split <;> omega
    have b := duration v (((h.departures d).first i hi z live).2)
    rw [totalTime,Nat.cast_succ,mul_add,mul_one]
    exact add_le_add (ih (Nat.le_of_succ_le hi)) b.le

theorem Nearby.uniform_escape (h : Nearby δ) :
    ∃ ρ : ℝ, 0 < ρ ∧ ∀ K, |K-J0| ≤ δ → Escapes δ K ρ := by
  obtain ⟨ρ,pos,gap⟩ := h.flow_gap
  refine ⟨ρ,pos,?_⟩
  intro K hK x hx ε he L
  obtain ⟨N,hN⟩ := exists_nat_gt L
  obtain ⟨y,hy,close,d,le,live,_⟩ := (h.instability hK).leaves x hx ε he N
  let z : Aug := (K,y)
  have time : L < totalTime (d+3) z := by
    have bound : (N:ℝ) ≤ d := by exact_mod_cast le
    apply lt_of_lt_of_le _ (late_time h live)
    push_cast
    linarith only [hN,bound,Nat.cast_nonneg (α := ℝ) d]
  obtain ⟨nonneg,eq⟩ := (h.departures d).physical _ le_rfl z live
  have hit : flow K (y,totalTime (d+3) z) ∈ patch 3 := by
    have endpt := live.2 (d+3) le_rfl
    rw [show departure d (d+3) = 3 by unfold departure; split <;> omega] at endpt
    exact eq.symm ▸ endpt
  have k := h.loopCore hK
  have inSet : flow K (x,totalTime (d+3) z) ∈ swept K :=
    (k.swept_invariant (hK.trans h.small) _ nonneg).subset
      ⟨x,k.in_swept (sensitive_sub _ _ hx),rfl⟩
  exact ⟨y,hy,close,_,nonneg,time,hit,fun w hw => gap K hK w hw _ hit,gap K hK _ inSet _ hit⟩

theorem Nearby.flowInstability (h : Nearby δ) (hJ : |J-J0| ≤ δ) :
    FlowInstability δ J := by
  obtain ⟨ρ,pos,esc⟩ := h.uniform_escape
  have k := h.loopCore hJ
  have wide : Wide J := hJ.trans h.small
  exact ⟨h.instability hJ,k.in_swept,k.swept_safe,
    sweep_compact k.compact k.clock (flow_complete wide).joint,
    k.swept_invariant wide,ρ,pos,esc J hJ⟩

end HH10

#print axioms HH10.LoopCore.swept_invariant
#print axioms HH10.Nearby.flow_gap
#print axioms HH10.Nearby.uniform_escape
#print axioms HH10.Nearby.flowInstability

````

### `formal/GapTen.lean`

````lean
<!-- R10 formal/GapTen.lean 2210 ff8a674a5de940fcfa9f404706c083b8e5a59e25740babc1d3e1b4a6ae47a3a5 -->
import TiltChart

/-!
# Distinguishing exits from delayed exits

The enclosing untilted boxes alone give a poor bound on the h-gate.
Accounting for the expansion used by these four patches gives a gap
of more than 10⁻¹² between patch 3 and all three preceding patches.
-/
noncomputable section
namespace HH10
open HHHit HHSection HH26 Set

private theorem weighted {u : ℝ} (hu : u ∈ U) (a : ℝ) : |a*u| ≤ |a| := by
  rw [abs_mul]
  exact mul_le_of_le_one_right (abs_nonneg _) (abs_le.mpr hu)

private theorem narrow {i : ℤ} (hi : 0 ≤ i ∧ i ≤ 3) {q : Y} (hq : q ∈ cube) :
    |(expand i q).1| ≤ 1/20 := by
  have small : |α i| + |β i| + |γ i| ≤ 1/20 := by
    rcases (show i = 0 ∨ i = 1 ∨ i = 2 ∨ i = 3 by omega) with rfl|rfl|rfl|rfl <;>
      norm_num [α, β, γ, tilts, show (2:ℤ).toNat = 2 by rfl, show (3:ℤ).toNat = 3 by rfl]
  change |α i*q.1 + β i*q.2.1 + γ i*q.2.2| ≤ 1/20
  exact (abs_add_le _ _).trans ((add_le_add ((abs_add_le _ _).trans
    (add_le_add (weighted hq.1 _) (weighted hq.2.1 _))) (weighted hq.2.2 _)).trans small)

private theorem gate {i : ℤ} (hi : 0 ≤ i ∧ i ≤ 3) {x : State} (hx : x ∈ patch i) :
    |x.2.2.2 - (center i).2.2.2| ≤ 1/10^11 := by
  obtain ⟨q,hq,rfl⟩ := hx
  have a := abs_le.mp (narrow hi hq)
  have b : (expand i q).2.1 ∈ U := hq.2.1
  have c : (expand i q).2.2 ∈ U := hq.2.2
  change |(center i).2.2.2 + dot H (expand i q) - (center i).2.2.2| ≤ 1/10^11
  rw [add_sub_cancel_left]
  norm_num [dot,H,row,val,B,S]
  exact abs_le.mpr ⟨by linarith only [a.2,b.1,c.2],by linarith only [a.1,b.2,c.1]⟩

theorem gap {i : ℤ} (hi : 0 ≤ i ∧ i ≤ 2) {x y : State}
    (hx : x ∈ patch i) (hy : y ∈ patch 3) : 1/10^12 < x.2.2.2 - y.2.2.2 := by
  have a := (abs_le.mp (gate (by omega : 0 ≤ i ∧ i ≤ 3) hx)).1
  have b := (abs_le.mp (gate (by decide : (0:ℤ) ≤ 3 ∧ (3:ℤ) ≤ 3) hy)).2
  have g : 21/10^12 < (center i).2.2.2 - (center 3).2.2.2 := by
    rcases (show i = 0 ∨ i = 1 ∨ i = 2 by omega) with rfl|rfl|rfl <;>
      norm_num [HH26.center, trial, grid, val, S, show (2:ℤ).toNat = 2 by rfl, show (3:ℤ).toNat = 3 by rfl]
  linarith only [a,b,g]

end HH10
#print axioms HH10.gap

````

### `formal/GraphBaseTen.lean`

````lean
<!-- R10 formal/GraphBaseTen.lean 2941 0bec4f0d8a84c41ae50310c3eac9d481d448720914227607d162c9e2e6c79beb -->
import Translate9
import BinaryFactor9

/-!
# Thirteen crossings and the exact complement

Nine new successor flights check the consecutive run from 20 through
25 and 0 to 3. The estimate at 0 also gives the self-loop. Together
with the earlier route from 7 to 10 these cover every graph edge
except the fourteen ordinary successors listed in Uncovered.
-/
noncomputable section
namespace HH10
open HH26

structure Bundle : Prop where
  e20 : TiltedEdge 20 21
  e21 : TiltedEdge 21 22
  e22 : TiltedEdge 22 23
  e23 : TiltedEdge 23 24
  e24 : TiltedEdge 24 25
  e25 : TiltedEdge 25 0
  e0 : TiltedEdge 0 1
  e1 : TiltedEdge 1 2
  e2 : TiltedEdge 2 3
  loop : TiltedEdge 0 0

def Uncovered (i : ℤ) : Prop := (3 ≤ i ∧ i ≤ 6) ∨ (10 ≤ i ∧ i ≤ 19)
def Remaining : Prop := ∀ i, Uncovered i → TiltedEdge i (i+1)

theorem Bundle.edge (h : Bundle) (i j : ℤ) (ed : HH.Edge i j)
    (src : i ≤ 2 ∨ 20 ≤ i) : TiltedEdge i j := by
  unfold HH.Edge at ed
  have cases : i = 20 ∨ i = 21 ∨ i = 22 ∨ i = 23 ∨ i = 24 ∨
      i = 25 ∨ i = 0 ∨ i = 1 ∨ i = 2 := by omega
  rcases cases with rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl
  · rw [show j = 21 by omega]
    exact h.e20
  · rw [show j = 22 by omega]
    exact h.e21
  · rw [show j = 23 by omega]
    exact h.e22
  · rw [show j = 24 by omega]
    exact h.e23
  · rw [show j = 25 by omega]
    exact h.e24
  · rw [show j = 0 by omega]
    exact h.e25
  · rcases (show j = 0 ∨ j = 1 by omega) with rfl|rfl
    · exact h.loop
    · exact h.e0
  · rw [show j = 2 by omega]
    exact h.e1
  · rw [show j = 3 by omega]
    exact h.e2

def Checked : Prop := ∀ i j, HH.Edge i j → ¬Uncovered i → TiltedEdge i j

theorem combined (h : Bundle)
    (old : TiltedEdge 7 8 ∧ TiltedEdge 8 9 ∧ TiltedEdge 9 10) : Checked := by
  intro i j ed src
  unfold Uncovered at src
  by_cases new : i ≤ 2 ∨ 20 ≤ i
  · exact h.edge i j ed new
  unfold HH.Edge at ed
  rcases (show i = 7 ∨ i = 8 ∨ i = 9 by omega) with rfl|rfl|rfl
  · rw [show j = 8 by omega]
    exact old.1
  · rw [show j = 9 by omega]
    exact old.2.1
  · rw [show j = 10 by omega]
    exact old.2.2

/-- Wait for d extra returns in patch 0 before exiting towards 1. -/
def delayed (d k : ℕ) : ℤ :=
  if k < 6 then 20 + (k : ℤ) else if k ≤ 6+d then 0 else (k : ℤ) - 6 - d

theorem delayed_valid (d k : ℕ) (hk : k ≤ 9+d) : Valid (delayed d k) := by
  unfold Valid delayed
  split_ifs <;> omega

theorem delayed_edge (d k : ℕ) (hk : k < 9+d) :
    HH.Edge (delayed d k) (delayed d (k+1)) ∧
      (delayed d k ≤ 2 ∨ 20 ≤ delayed d k) := by
  unfold HH.Edge delayed
  split_ifs <;> omega

abbrev itinerary := delayed 0

theorem route (h : Bundle) : HH9.Joined itinerary 9 := by
  apply HH9.join _ _ (delayed_valid 0)
  intro k hk
  obtain ⟨ed,src⟩ := delayed_edge 0 k hk
  exact h.edge _ _ ed src

end HH10

#print axioms HH10.combined
#print axioms HH10.route

````

### `formal/HistoryTen.lean`

````lean
<!-- R10 formal/HistoryTen.lean 9633 20d5c71fcd16e1bed6ea62af1afd063d9b86a10485d2cac6edc342881d0a6529 -->
import EscapeTen

/-!
# A physical solution through the infinite past of an exit

Time zero is the visit to patch 3. For a given real time choose a visit
strictly earlier, then run the physical flow forward from that visit.
All such choices agree by the forward flow law. The choice works on an
open interval around the given time, including at every return.
-/
noncomputable section
namespace HH10
open HHHit HH26 HH8 HH9 HHSection Set Filter Topology

/-- Milliseconds before the terminal visit. -/
def pastClock (J : ℝ) (x : ℤ → State) : ℕ → ℝ
  | 0 => 0
  | n+1 => waitAt J (x (2-n)) + pastClock J x n

structure EscapeSolution (J : ℝ) (x : ℤ → State) (y : ℝ → State) : Prop where
  terminal : y 0 = x 3
  visits : ∀ n : ℕ, y (-pastClock J x n) = x (3-n)
  safe : ∀ t, Safe (y t)
  ode : ∀ t, HasDerivAt y (field J (y t)) t
  restart : ∀ t u, 0 ≤ u → flow J (y t,u) = y (t+u)

variable {J r : ℝ} {x : ℤ → State} {y : ℝ → State}

private theorem backStep (e : Escape J r x) (n : ℕ) :
    Safe (x (2-n)) ∧ FirstAt J (x (2-n)) (waitAt J (x (2-n))) ∧
    15 < waitAt J (x (2-n)) ∧ waitAt J (x (2-n)) < 19 ∧
    flow J (x (2-n),waitAt J (x (2-n))) = x (3-n) := by
  obtain ⟨st,f,_,a,b,g⟩ := e.physical (2-n) (by omega)
  rw [show (2:ℤ)-n+1 = 3-n by omega] at g
  exact ⟨st.2.1,f,a,b,g⟩

theorem Escape.clockBounds (e : Escape J r x) (n : ℕ) :
    15 * (n:ℝ) ≤ pastClock J x n ∧ pastClock J x n ≤ 19 * (n:ℝ) := by
  induction n with
  | zero => simp [pastClock]
  | succ n ih =>
    obtain ⟨_,_,lo,hi,_⟩ := backStep e n
    rw [pastClock,Nat.cast_succ]
    constructor <;> linarith only [lo,hi,ih.1,ih.2]

private def fromVisit (J : ℝ) (x : ℤ → State) (t : ℝ) (n : ℕ) : State :=
  flow J (x (3-n),t+pastClock J x n)

private theorem agreeLater (e : Escape J r x) (t : ℝ) (n m : ℕ)
    (hn : 0 ≤ t+pastClock J x n) (le : n ≤ m) :
    0 ≤ t+pastClock J x m ∧ fromVisit J x t m = fromVisit J x t n := by
  induction m, le using Nat.le_induction with
  | base => exact ⟨hn,rfl⟩
  | succ m _ ih =>
    obtain ⟨safe,f,_,_,step⟩ := backStep e m
    have eq : t + pastClock J x (m+1) = waitAt J (x (2-m)) + (t+pastClock J x m) := by
      rw [pastClock,add_left_comm]
    refine ⟨eq.symm ▸ add_nonneg f.pos.le ih.1,Eq.trans ?_ ih.2⟩
    have comp := flow_complete (show Wide J from (e.physical 0 (by decide)).1.1)
    unfold fromVisit
    rw [eq,show (3:ℤ)-↑(m+1) = 2-m by omega,comp.add safe f.pos.le ih.1,step]

set_option maxHeartbeats 700000 in
theorem Escape.entire (e : Escape J r x) : ∃ y, EscapeSolution J x y := by
  have comp := flow_complete (show Wide J from (e.physical 0 (by decide)).1.1)
  have safe (n : ℕ) : Safe (x (3-n)) := by
    obtain ⟨a,f,_,_,step⟩ := backStep e n
    rw [← step]
    exact comp.safe _ a _ f.pos.le
  have past (t : ℝ) : ∃ n : ℕ, 0 < t+pastClock J x n := by
    obtain ⟨n,hn⟩ := exists_nat_gt (-t/15)
    exact ⟨n,by linarith only [hn,(e.clockBounds n).1]⟩
  choose N pos using past
  let z : ℝ → State := fun t => fromVisit J x t (N t)
  have readAt (t : ℝ) (n : ℕ) (hn : 0 ≤ t+pastClock J x n) :
      z t = flow J (x (3-n),t+pastClock J x n) := by
    rcases le_total (N t) n with le|ge
    · exact (agreeLater e t (N t) n (pos t).le le).2.symm
    · exact (agreeLater e t n (N t) hn ge).2
  have hits (n : ℕ) : z (-pastClock J x n) = x (3-n) := by
    rw [readAt _ n (by simp),neg_add_cancel,comp.start]
  refine ⟨z,by simpa only [pastClock,neg_zero,Nat.cast_zero,sub_zero] using hits 0,hits,?_,?_,?_⟩
  · intro t
    exact comp.safe _ (safe (N t)) _ (pos t).le
  · intro t
    let n := N t
    have h := (comp.solves _ (safe n) _ (pos t).le).comp_add_const t (pastClock J x n)
    have near : ∀ᶠ u : ℝ in 𝓝 t, 0 < u+pastClock J x n :=
      (continuous_id'.add continuous_const).continuousAt.eventually (lt_mem_nhds (pos t))
    exact h.congr_of_eventuallyEq (near.mono fun u hu => readAt u n hu.le)
  · intro t u hu
    have valid : 0 ≤ t+u+pastClock J x (N t) := by linarith only [hu,pos t]
    rw [readAt t _ (pos t).le,readAt _ (N t) valid,← comp.add (safe (N t)) (pos t).le hu,
      add_right_comm t]

variable {q : ℝ} {w : ℤ → State} {z : ℝ → State}

/-- No terminal state from any such escape can occur earlier. At a
recorded visit use the gap in the h gate. Between visits use the sign
of every intervening hit. -/
theorem EscapeSolution.beforeExit (o : EscapeSolution J x y) (e : Escape J r x)
    (f : Escape J q w) (p : ℝ) (hp : 0 < p) : y (-p) ≠ w 3 := by
  have locate (n : ℕ) (hn : p ≤ pastClock J x n) :
      ∃ k : ℕ, pastClock J x k < p ∧ p ≤ pastClock J x (k+1) := by
    induction n with
    | zero => exact (hp.not_ge hn).elim
    | succ n ih =>
      rcases lt_or_ge (pastClock J x n) p with lt|ge
      · exact ⟨n,lt,hn⟩
      · exact ih ge
  obtain ⟨n,hn⟩ := exists_nat_gt (p/15)
  obtain ⟨k,lo,hi⟩ := locate n (by linarith only [hn,(e.clockBounds n).1])
  intro eq
  have start : y (-pastClock J x (k+1)) = x (2-k) := by
    rw [o.visits,show (3:ℤ)-↑(k+1) = 2-k by omega]
  rcases hi.eq_or_lt with endpt|inside
  · rw [endpt,start] at eq
    have prior : x (2-k) ∈ patch (max 0 (2-k)) := by
      rcases (show (2:ℤ)-k ≤ 0 ∨ (2:ℤ)-k = 1 ∨ (2:ℤ)-k = 2 by omega) with h|h|h
      · rw [max_eq_left h]
        exact e.past _ h
      · rw [h]
        exact e.one
      · rw [h]
        exact e.two
    have bad := gap (by omega : 0 ≤ max 0 ((2:ℤ)-k) ∧ max 0 ((2:ℤ)-k) ≤ 2) prior f.three
    rw [eq,sub_self] at bad
    norm_num at bad
  let u := pastClock J x (k+1) - p
  have pos : 0 < u := sub_pos.mpr inside
  have early : u < waitAt J (x (2-k)) := by
    unfold u
    rw [pastClock]
    linarith only [lo]
  have land : flow J (x (2-k),u) = w 3 := by
    rw [← start,o.restart _ _ pos.le,show -pastClock J x (k+1)+u = -p by unfold u; ring,eq]
  obtain ⟨_,hit,_,_,last⟩ := backStep f 0
  simp only [Nat.cast_zero,sub_zero] at last hit
  have voltage : (w 3).1 = 9/2 := by rw [← last]; exact hit.hit
  have up : 0 < (field J (w 3)).1 := by rw [← last]; exact hit.up
  have earlier := (backStep e k).2.1.earlier u pos early (by rw [land]; exact voltage)
  rw [land] at earlier
  exact up.not_ge earlier.le

theorem EscapeSolution.noEarlier (o : EscapeSolution J x y) (e : Escape J r x)
    (p : ℝ) (hp : 0 < p) : y (-p) ≠ y 0 := by
  rw [o.terminal]
  exact o.beforeExit e e p hp

private theorem shiftHit (a : EscapeSolution J x y) (e : Escape J r x)
    (b : EscapeSolution J w z) {s t : ℝ} (eq : y s = z t) : y (-(t-s)) = w 3 := by
  have comp := flow_complete (show Wide J from (e.physical 0 (by decide)).1.1)
  rw [← b.terminal]
  rcases le_total 0 t with ht|ht
  · apply comp.injOn ht (a.safe _) (b.safe _)
    change flow J (y (-(t-s)),t) = flow J (z 0,t)
    rw [a.restart _ _ ht,b.restart _ _ ht,zero_add,show -(t-s)+t=s by ring,eq]
  · have h := congrArg (fun v => flow J (v,-t)) eq
    rw [a.restart _ _ (neg_nonneg.mpr ht),b.restart _ _ (neg_nonneg.mpr ht),
      add_neg_cancel,show s + -t = -(t-s) by ring] at h
    exact h

/-- Distinct terminal levels distinguish entire orbits, even if the
two solutions are compared at different real times. -/
theorem EscapeSolution.separate (a : EscapeSolution J x y) (e : Escape J r x)
    (b : EscapeSolution J w z) (f : Escape J q w) {s t : ℝ} (eq : y s = z t) :
    r = q ∧ s = t := by
  rcases lt_trichotomy s t with lt|same|gt
  · exact (a.beforeExit e f (t-s) (sub_pos.mpr lt) (shiftHit a e b eq)).elim
  · have h := shiftHit a e b eq
    rw [same,sub_self,neg_zero,a.terminal] at h
    exact ⟨e.level.symm.trans ((congrArg (ν 3) h).trans f.level),same⟩
  · exact (b.beforeExit f e (s-t) (sub_pos.mpr gt) (shiftHit b f a eq.symm)).elim

theorem EscapeSolution.injective (o : EscapeSolution J x y) (e : Escape J r x) :
    Function.Injective y := fun _ _ eq => (o.separate e o e eq).2

theorem EscapeSolution.regular (o : EscapeSolution J x y) (e : Escape J r x) (t : ℝ) :
    field J (y t) ≠ 0 := by
  intro rest
  have comp := flow_complete (show Wide J from (e.physical 0 (by decide)).1.1)
  have eq : flow J (y t,1) = y t := by
    apply comp.agree (o.safe t) (f := fun _ => y t) rfl zero_le_one
    intro u _
    rw [rest]
    exact hasDerivAt_const _ _
  rw [o.restart _ _ zero_le_one] at eq
  have bad := o.injective e eq
  linarith only [bad]

/-- One entire solution for each level of the closed interval. Every
pair of level and time gives a different physical state. No continuity
of the choice in the level is asserted. -/
theorem Nearby.escapeFamily {δ : ℝ} (h : Nearby δ) (hJ : |J-J0| ≤ δ) :
    ∃ (X : U → ℤ → State) (Y : U → ℝ → State),
      (∀ a : U, Escape J a (X a) ∧ EscapeSolution J (X a) (Y a) ∧
        ∀ t, field J (Y a t) ≠ 0) ∧
      Function.Injective (fun p : U × ℝ => Y p.1 p.2) := by
  choose X ex using fun a : U => h.escape hJ a a.property
  choose Y sol using fun a : U => (ex a).entire
  refine ⟨X,Y,fun a => ⟨ex a,sol a,(sol a).regular (ex a)⟩,?_⟩
  rintro ⟨a,s⟩ ⟨b,t⟩ eq
  obtain ⟨level,time⟩ := (sol a).separate (ex a) (sol b) (ex b) (s := s) (t := t) eq
  exact Prod.ext (Subtype.ext level) time

end HH10

#print axioms HH10.Escape.clockBounds
#print axioms HH10.Escape.entire
#print axioms HH10.EscapeSolution.beforeExit
#print axioms HH10.EscapeSolution.noEarlier
#print axioms HH10.EscapeSolution.separate
#print axioms HH10.EscapeSolution.injective
#print axioms HH10.EscapeSolution.regular
#print axioms HH10.Nearby.escapeFamily

````

### `formal/InstabilityTen.lean`

````lean
<!-- R10 formal/InstabilityTen.lean 7345 0973090e3a7a581be10b5c9a376246992595aa3c367d112c145624c4253d2548 -->
import LoopTen

/-!
# Return-map instability of the invariant kernel in patch 0

A launch can wait for arbitrarily many returns before reaching patch 3.
Center longer such histories far from both ends. Compactness in the
two-sided trajectory space produces a full orbit all of whose points
are limits of arbitrarily late departures. Taking the invariant core
of that closed condition gives a nonempty compact invariant subset.
Every neighborhood of any point in that subset contains a launch whose
first returns eventually separate from the *entire* patch-0 kernel.
This concerns return counts, without synchronizing the two flight clocks.
-/
noncomputable section
namespace HH10
open HHHit HH26 HHSection HH8 HH9 Set Function

/-- Start in 0, take d extra loops and then make the three returns to 3. -/
def departure (d k : ℕ) : ℤ := if k ≤ d then 0 else (k : ℤ) - d

def late (δ J : ℝ) (N : ℕ) : Set State :=
  {x | ∃ d : ℕ, N ≤ d ∧ (J,x) ∈ stays (departure d) (d+3) δ}

def limitSet (δ J : ℝ) : Set State := patch 0 ∩ ⋂ N, closure (late δ J N)

def sensitive (δ J : ℝ) := HH.core (nextAt J) (limitSet δ J)

structure Instability (δ J : ℝ) : Prop where
  inhabited : (sensitive δ J).Nonempty
  sub : sensitive δ J ⊆ kernelAt J
  compact : IsCompact (sensitive δ J)
  invariant : nextAt J '' sensitive δ J = sensitive δ J
  history : ∀ d, History (departure d) (d+3) δ
  leaves : ∀ x ∈ sensitive δ J, ∀ ε : ℝ, 0 < ε → ∀ N : ℕ,
    ∃ y ∈ patch 0, dist x y < ε ∧ ∃ d : ℕ, N ≤ d ∧
      (J,y) ∈ stays (departure d) (d+3) δ ∧
      ∀ w ∈ kernelAt J, 1/10^12 < dist w ((nextAt J)^[d+3] y)

variable {δ J : ℝ}

theorem Nearby.departures (h : Nearby δ) (d : ℕ) : History (departure d) (d+3) δ := by
  refine history ⟨?_,h.small,?_⟩
  · intro k hk
    unfold Valid departure
    split_ifs <;> omega
  · intro k hk K hK
    apply h.all K hK <;> unfold departure
    · unfold HH.Edge
      split_ifs <;> omega
    · unfold Uncovered
      split_ifs <;> omega

private theorem shift_visit (n k : ℕ) (z : Aug) :
    visit k (recordAt n z) = visit (n+k) z := by
  induction k with
  | zero => rfl
  | succ k ih =>
    change nextAt z.1 (visit k (recordAt n z)) = nextAt z.1 (visit (n+k) z)
    rw [ih]

private theorem suffix {x : State} {d i N : ℕ} (hi : i + N ≤ d)
    (live : (J,x) ∈ stays (departure d) (d+3) δ) :
    visit i (J,x) ∈ late δ J N := by
  refine ⟨d-i,by omega,live.1,?_⟩
  intro k hk
  change visit k (recordAt i (J,x)) ∈ patch (departure (d-i) k)
  have idx : departure (d-i) k = departure d (i+k) := by
    unfold departure
    split_ifs <;> omega
  rw [shift_visit,idx]
  exact live.2 _ (by omega)

private theorem lim_compact (δ J : ℝ) : IsCompact (limitSet δ J) :=
  (patch_compact 0).inter_right (isClosed_iInter fun _ => isClosed_closure)

theorem sensitive_sub (δ J : ℝ) : sensitive δ J ⊆ kernelAt J := by
  rintro _ ⟨x,hx,rfl⟩
  refine ⟨x,mem_iInter.mpr ?_,rfl⟩
  intro k
  have h := mem_iInter.mp hx k
  exact ⟨h.1.1,h.2⟩

private theorem cont_zero (h : Nearby δ) (hJ : |J-J0| ≤ δ) :
    ContinuousOn (nextAt J) (patch 0) :=
  Joint.next_cont (by unfold Valid; omega) (hJ.trans h.small) (h.zero_strip hJ)

/-- At a finite stage of radius n, start n steps into a wait of length
3n+1. Every observed state still has at least n steps left in patch 0. -/
theorem Nearby.sensitive_nonempty (h : Nearby δ) (hJ : |J-J0| ≤ δ) :
    (sensitive δ J).Nonempty := by
  let W : Set (ℤ → State) := {x | ∀ k, x k ∈ patch 0}
  have cw : IsCompact W := isCompact_pi_infinite (s := fun _ : ℤ => patch 0)
    (fun _ => patch_compact 0)
  let C : ℤ → Set (ℤ → State) := fun k =>
    HH.edgeSet (nextAt J) (patch 0) k ∩
    ⋂ j : ℤ, ⋂ (_ : j.natAbs ≤ k.natAbs), (fun x : ℤ → State => x j) ⁻¹'
      closure (late δ J k.natAbs)
  have cc : ∀ k, IsClosed (C k) := fun k =>
    (HH.edgeClosed (patch_compact 0) (cont_zero h hJ) k).inter
      (isClosed_iInter fun j => isClosed_iInter fun _ =>
        isClosed_closure.preimage (continuous_apply j))
  have localMatch : ∀ u : Finset ℤ, (W ∩ ⋂ k ∈ u, C k).Nonempty := by
    intro u
    let n := u.sup Int.natAbs
    let d := 3*n+1
    have zero : (0:ℝ) ∈ U := ⟨by norm_num,by norm_num⟩
    obtain ⟨s,_,live,_⟩ := (h.departures d).lines J hJ 0 zero 0 zero 0 zero
    let z : Aug := (J,tilt (departure d 0) (s,0,0))
    let idx := fun k : ℤ => min (k+(n:ℤ)).toNat d
    let x : ℤ → State := fun k => visit (idx k) z
    have mem (k : ℤ) : x k ∈ patch 0 := by
      have le : idx k ≤ d := min_le_right _ _
      have hx := live.2 (idx k) (by omega)
      rw [show departure d (idx k) = 0 from if_pos le] at hx
      exact hx
    refine ⟨x,mem,mem_iInter₂.mpr ?_⟩
    intro k hk
    have le : k.natAbs ≤ n := Finset.le_sup (f := Int.natAbs) hk
    refine ⟨⟨mem k,?_⟩,mem_iInter.mpr ?_⟩
    · have eq : idx (k+1) = (idx k).succ := by dsimp [idx,d]; omega
      change nextAt J (visit (idx k) z) = visit (idx (k+1)) z
      rw [eq,visit]
    · intro j
      apply mem_iInter.mpr
      intro hj
      have bound : idx j + k.natAbs ≤ d := by dsimp [idx,d]; omega
      exact subset_closure (suffix bound live)
  obtain ⟨x,wx,hx⟩ := cw.inter_iInter_nonempty C cc localMatch
  have full : x ∈ HH.full (nextAt J) (limitSet δ J) := by
    apply mem_iInter.mpr
    intro j
    refine ⟨⟨wx j,mem_iInter.mpr ?_⟩,(mem_iInter.mp hx j).1.2⟩
    intro N
    let k := ((N+j.natAbs : ℕ) : ℤ)
    have hj : j.natAbs ≤ k.natAbs := by dsimp [k]; omega
    have hk : N ≤ k.natAbs := by dsimp [k]; omega
    have inc : late δ J k.natAbs ⊆ late δ J N := by
      rintro y ⟨d,le,live⟩
      exact ⟨d,hk.trans le,live⟩
    exact closure_mono inc (mem_iInter.mp (mem_iInter.mp (mem_iInter.mp hx k).2 j) hj)
  exact ⟨x 0,x,full,rfl⟩

theorem Nearby.instability (h : Nearby δ) (hJ : |J-J0| ≤ δ) : Instability δ J := by
  have sub : limitSet δ J ⊆ patch 0 := inter_subset_left
  refine ⟨h.sensitive_nonempty hJ,sensitive_sub δ J,
    HH.coreCompact (lim_compact δ J) ((cont_zero h hJ).mono sub),HH.coreInvariant _ _,
    h.departures,?_⟩
  intro x hx ε pos N
  have lim : x ∈ limitSet δ J := HH.coreSub _ hx
  obtain ⟨y,⟨d,le,live⟩,close⟩ :=
    Metric.mem_closure_iff.mp (mem_iInter.mp lim.2 N) ε pos
  have first := live.2 0 (Nat.zero_le _)
  rw [show departure d 0 = 0 from if_pos (Nat.zero_le d)] at first
  refine ⟨y,first,close,d,le,live,?_⟩
  intro w hw
  have terminal := live.2 (d+3) le_rfl
  rw [show departure d (d+3) = 3 by unfold departure; split <;> omega] at terminal
  have inside : w ∈ patch 0 := HH.coreSub _ hw
  have g := gap (by decide : (0:ℤ) ≤ 0 ∧ (0:ℤ) ≤ 2) inside terminal
  have eq (i : ℕ) : (nextAt J)^[i] y = visit i (J,y) := by
    induction i with
    | zero => rfl
    | succ k ih => rw [iterate_succ_apply',ih,visit]
  rw [eq]
  simp only [Prod.dist_eq]
  apply lt_of_lt_of_le _ (le_max_right _ _)
  apply lt_of_lt_of_le _ (le_max_right _ _)
  apply lt_of_lt_of_le _ (le_max_right _ _)
  rw [Real.dist_eq]
  exact g.trans_le (le_abs_self _)

end HH10

#print axioms HH10.Nearby.departures
#print axioms HH10.Nearby.sensitive_nonempty
#print axioms HH10.Nearby.instability

````

### `formal/LoopTen.lean`

````lean
<!-- R10 formal/LoopTen.lean 7782 967b93e1a4290955b47820b6e5b6929d0ed00919bd8e2120f35a27e0a83f6c4a -->
import RouteTen

/-!
# Infinite waiting and the dynamics inside patch zero

Compactness on each line of launches gives one physical trajectory
which never leaves patch 0 after entering it. Shifting longer and
longer segments of such an orbit gives a full two-sided orbit in 0.
The return is a homeomorphism on the resulting nonempty compact core.
Constancy of the patch label does not assert periodicity of the state.
-/
noncomputable section
namespace HH10
open HHHit HH26 HHSection HH8 HH9 Set

def waiting (k : ℕ) : ℤ := if k < 6 then 20 + (k : ℤ) else 0

def trappedSet (δ : ℝ) : Set Aug := ⋂ n, stays waiting n δ

variable {δ J : ℝ}

theorem Nearby.waiting_history (h : Nearby δ) (n : ℕ) : History waiting n δ := by
  refine history ⟨?_,h.small,?_⟩
  · intro k _
    unfold Valid waiting
    split_ifs <;> omega
  · intro k _ K hK
    apply h.all K hK <;> unfold waiting
    · unfold HH.Edge
      split_ifs <;> omega
    · unfold Uncovered
      split_ifs <;> omega

theorem Nearby.trapped_compact (h : Nearby δ) : IsCompact (trappedSet δ) :=
  (h.waiting_history 0).compact.of_isClosed_subset
    (isClosed_iInter fun n => (h.waiting_history n).compact.isClosed)
    (fun _ hz => mem_iInter.mp hz 0)

/-- The same launch parameter works for all future visits. -/
theorem Nearby.trapped (h : Nearby δ) (hJ : |J-J0| ≤ δ)
    (b c : ℝ) (hb : b ∈ U) (hc : c ∈ U) :
    ∃ s ∈ U, (J,tilt 20 (s,b,c)) ∈ trappedSet δ := by
  let g : ℝ → Aug := fun s => (J,tilt 20 (s,b,c))
  have gc : Continuous g := continuous_const.prodMk ((tilt_cont _).comp
    (continuous_id.prodMk (continuous_const.prodMk continuous_const)))
  let C : ℕ → Set ℝ := fun n => g ⁻¹' stays waiting n δ
  have cc : ∀ n, IsClosed (C n) := fun n =>
    (h.waiting_history n).compact.isClosed.preimage gc
  have localMatch : ∀ u : Finset ℕ, (U ∩ ⋂ k ∈ u, C k).Nonempty := by
    intro u
    let n := u.sup id
    obtain ⟨s,hs,hit,_⟩ := (h.waiting_history n).lines J hJ b hb c hc b hb
    refine ⟨s,hs,mem_iInter₂.mpr ?_⟩
    intro k hk
    have le : k ≤ n := Finset.le_sup (f := id) hk
    exact Route.shrink le hit
  obtain ⟨s,hs,hc'⟩ := (show IsCompact U from isCompact_Icc).inter_iInter_nonempty C cc localMatch
  exact ⟨s,hs,mem_iInter.mpr fun n => mem_iInter.mp hc' n⟩

theorem trapped_disjoint (δ : ℝ) (d : ℕ) : Disjoint (trappedSet δ) (exits δ d) := by
  apply Set.disjoint_left.mpr
  intro z hz hy
  have a := (mem_iInter.mp hz (9+d)).2 (9+d) le_rfl
  have b := hy.2 (9+d) le_rfl
  rw [show waiting (9+d) = 0 by unfold waiting; split <;> omega] at a
  rw [last_index] at b
  have bad := gap (by decide : (0:ℤ) ≤ 0 ∧ (0:ℤ) ≤ 2) a b
  rw [sub_self] at bad
  norm_num at bad

/-- The first-return sequence is physical at every step and cannot
accumulate at a finite time. Times are in milliseconds. -/
theorem Nearby.trapped_time (h : Nearby δ) {z : Aug} (hz : z ∈ trappedSet δ) (k : ℕ) :
    visit k z ∈ patch (waiting k) ∧
    FirstAt z.1 (visit k z) (intervalTime k z) ∧
    15 < intervalTime k z ∧ intervalTime k z < 19 ∧
    15 * (k:ℝ) ≤ totalTime k z ∧ flow z.1 (z.2,totalTime k z) = visit k z := by
  have live := mem_iInter.mp hz
  have duration (i : ℕ) : FirstAt z.1 (visit i z) (intervalTime i z) ∧
      15 < intervalTime i z ∧ intervalTime i z < 19 := by
    obtain ⟨f,near⟩ := (h.waiting_history (i+1)).first i (Nat.lt_succ_self _) z (live _)
    have v : Valid (waiting i) := by unfold Valid waiting; split <;> omega
    obtain ⟨_,_,_,c,d⟩ := center_box v
    obtain ⟨a,b⟩ := abs_lt.mp near
    refine ⟨f,?_⟩
    constructor <;> linarith only [a,b,c,d,eta_pos.2]
  refine ⟨(live k).2 k le_rfl,(duration k).1,(duration k).2.1,(duration k).2.2,?_,
    ((h.waiting_history k).physical k le_rfl z (live k)).2⟩
  induction k with
  | zero => simp [totalTime]
  | succ k ih =>
    rw [totalTime,Nat.cast_succ,mul_add,mul_one]
    exact add_le_add ih (duration k).2.1.le

def kernelAt (J : ℝ) := HH.core (nextAt J) (patch 0)

structure LoopCore (J : ℝ) : Prop where
  inhabited : (kernelAt J).Nonempty
  sub : kernelAt J ⊆ patch 0
  compact : IsCompact (kernelAt J)
  invariant : nextAt J '' kernelAt J = kernelAt J
  homeo : ∃ f : kernelAt J ≃ₜ kernelAt J, ∀ x, (f x).val = nextAt J x.val
  clock : ContinuousOn (waitAt J) (kernelAt J)
  physical : ∀ x ∈ kernelAt J, Joint.StartsAt (J,x) ∧ FirstAt J x (waitAt J x) ∧
    |waitAt J x - T 0| < eta ∧ flow J (x,waitAt J x) = nextAt J x

private theorem zero_valid : Valid 0 := by unfold Valid; omega

theorem Nearby.zero_strip (h : Nearby δ) (hJ : |J-J0| ≤ δ) : StripAt J 0 0 :=
  h.all J hJ _ _ (by unfold HH.Edge; omega) (by unfold Uncovered; omega)

theorem Nearby.two_sided (h : Nearby δ) (hJ : |J-J0| ≤ δ) :
    (HH.full (nextAt J) (patch 0)).Nonempty := by
  have zero : (0:ℝ) ∈ U := ⟨by norm_num,by norm_num⟩
  obtain ⟨s,_,hz⟩ := h.trapped hJ 0 0 zero zero
  let z : Aug := (J,tilt 20 (s,0,0))
  have tail (i : ℕ) : visit (6+i) z ∈ patch 0 := by
    have p := (h.trapped_time hz (6+i)).1
    rw [show waiting (6+i) = 0 by unfold waiting; split <;> omega] at p
    exact p
  let W : Set (ℤ → State) := {x | ∀ k, x k ∈ patch 0}
  have cw : IsCompact W := isCompact_pi_infinite (s := fun _ : ℤ => patch 0)
    (fun _ => patch_compact 0)
  let C : ℤ → Set (ℤ → State) := fun k => HH.edgeSet (nextAt J) (patch 0) k
  have cc : ∀ k, IsClosed (C k) := HH.edgeClosed (patch_compact _)
    (Joint.next_cont zero_valid (hJ.trans h.small) (h.zero_strip hJ))
  have localMatch : ∀ u : Finset ℤ, (W ∩ ⋂ k ∈ u, C k).Nonempty := by
    intro u
    let n := u.sup Int.natAbs
    let x : ℤ → State := fun k => visit (6 + (k+n).toNat) z
    refine ⟨x,fun _ => tail _,mem_iInter₂.mpr ?_⟩
    intro k hk
    have le : k.natAbs ≤ n := Finset.le_sup (f := Int.natAbs) hk
    change x k ∈ patch 0 ∧ nextAt J (x k) = x (k+1)
    refine ⟨tail _,?_⟩
    have eq : 6 + (k+1+n).toNat = (6 + (k+n).toNat).succ := by omega
    dsimp only [x]
    rw [eq,visit]
  obtain ⟨x,_,hx⟩ := cw.inter_iInter_nonempty C cc localMatch
  exact ⟨x,hx⟩

theorem Nearby.loopCore (h : Nearby δ) (hJ : |J-J0| ≤ δ) : LoopCore J := by
  obtain ⟨x,hx⟩ := h.two_sided hJ
  have strip := h.zero_strip hJ
  have wide : Wide J := hJ.trans h.small
  have sub : kernelAt J ⊆ patch 0 := HH.coreSub _
  have st (y) (hy : y ∈ kernelAt J) := Joint.starts zero_valid wide strip (sub hy)
  have cont := Joint.next_cont zero_valid wide strip
  have compact : IsCompact (kernelAt J) := HH.coreCompact (patch_compact _) cont
  have inv : nextAt J '' kernelAt J = kernelAt J := HH.coreInvariant _ _
  have inj : InjOn (nextAt J) (kernelAt J) :=
    fun _ hy _ hz => Joint.injective (st _ hy) (st _ hz)
  let : CompactSpace (kernelAt J) := isCompact_iff_compactSpace.mp compact
  have bij : BijOn (nextAt J) (kernelAt J) (kernelAt J) :=
    ⟨mapsTo_iff_image_subset.mpr inv.subset,inj,inv.symm.subset⟩
  have c := (cont.mono sub).mapsToRestrict bij.1
  let f := (Equiv.ofBijective _ bij.bijective).toHomeomorphOfContinuousClosed c c.isClosedMap
  refine ⟨⟨x 0,x,hx,rfl⟩,sub,compact,inv,⟨f,fun _ => rfl⟩,
    Joint.continuous_elapsed.comp (continuous_const.prodMk continuous_id).continuousOn st,?_⟩
  intro y hy
  refine ⟨st y hy,?_⟩
  obtain ⟨q,hq,rfl⟩ := sub hy
  obtain ⟨_,t,hit,err,_⟩ := strip q hq
  rw [waitAt,Joint.duration hit]
  exact ⟨hit,err,(Joint.returned hit).symm⟩

end HH10

#print axioms HH10.Nearby.trapped
#print axioms HH10.Nearby.trapped_compact
#print axioms HH10.trapped_disjoint
#print axioms HH10.Nearby.trapped_time
#print axioms HH10.Nearby.two_sided
#print axioms HH10.Nearby.loopCore

````

### `formal/MeshTen.lean`

````lean
<!-- R10 formal/MeshTen.lean 4187 9deb7b184f514a9b6082f45ce0782865699894773cefa21b686ae60c9df79fae -->
import Returns

/-!
# From changes of sign on a small cell to a common approximate zero
A zero on a face receives the label prescribed for that face. This
permits weak signs in the three-dimensional intermediate value theorem.
-/
noncomputable section
namespace HH10.Mesh
open HHSection

def axis (n i : ℕ) : ℝ := 2*i/(n:ℝ) - 1
def pt (n i j k : ℕ) : Y := (axis n i,axis n j,axis n k)

variable {n i j k : ℕ} {ε δ : ℝ}

theorem bot (n : ℕ) : axis n 0 = -1 := by simp [axis]

theorem top (hn : 0 < n) : axis n n = 1 := by
  have hp : (0:ℝ) < n := by exact_mod_cast hn
  unfold axis
  field_simp
  ring

theorem inside (hn : 0 < n) (hi : i ≤ n) : axis n i ∈ U := by
  have hp : (0:ℝ) < n := by exact_mod_cast hn
  have hi' : (i:ℝ) ≤ n := by exact_mod_cast hi
  have a : 0 ≤ 2*(i:ℝ)/n := by positivity
  have b : 2*(i:ℝ)/n ≤ 2 := (div_le_iff₀ hp).mpr (by linarith)
  unfold axis
  exact ⟨by linarith,by linarith⟩

theorem close (hn : 0 < n) (fine : 2/(n:ℝ) < δ) (i a : ℕ) (ha : a ≤ 1) :
    dist (axis n i) (axis n (i+a)) < δ := by
  rw [Real.dist_eq,abs_sub_comm,show axis n (i+a) - axis n i = 2*(a:ℝ)/n by
    simp only [axis,Nat.cast_add]; ring,abs_of_nonneg (by positivity)]
  have ha' : (a:ℝ) ≤ 1 := by exact_mod_cast ha
  exact lt_of_le_of_lt (div_le_div_of_nonneg_right (by linarith) (by positivity)) fine

def label (n t : ℕ) (x : ℝ) : ℤ := if t = 0 then 0 else if t = n ∨ 0 < x then 1 else 0

theorem signs {n : ℕ} {t : ℕ} {x : ℝ}
    (l : t = 0 → x ≤ 0) (r : t = n → 0 ≤ x) :
    (label n t x = 0 ∧ x ≤ 0) ∨ (label n t x = 1 ∧ 0 ≤ x) := by
  by_cases h : t = 0
  · exact Or.inl ⟨by simp [label,h],l h⟩
  by_cases u : t = n ∨ 0 < x
  · exact Or.inr ⟨by simp [label,h,u],u.elim r le_of_lt⟩
  exact Or.inl ⟨by simp [label,h,u],le_of_not_gt (fun y => u (.inr y))⟩

def ChangesAt (A : ℕ → ℕ → ℕ → ℤ) (i j k : ℕ) : Prop :=
  ∃ a ≤ 1, ∃ b ≤ 1, ∃ c ≤ 1, A (i+a) (j+b) (k+c) ≠ A i j k

theorem approx (hn : 0 < n) (hi : i < n) (hj : j < n) (hk : k < n)
    (fine : 2/(n:ℝ) < δ) (F : Y → ℝ) (A : ℕ → ℕ → ℕ → ℤ)
    (osc : ∀ x ∈ cube, ∀ y ∈ cube, dist x y < δ → dist (F x) (F y) < ε)
    (sg : ∀ a b c, pt n a b c ∈ cube →
      (A a b c = 0 ∧ F (pt n a b c) ≤ 0) ∨ (A a b c = 1 ∧ 0 ≤ F (pt n a b c)))
    (d : ChangesAt A i j k) : |F (pt n i j k)| < ε := by
  obtain ⟨a,ha,b,hb,c,hc,diff⟩ := d
  have p : pt n i j k ∈ cube :=
    ⟨inside hn hi.le,inside hn hj.le,inside hn hk.le⟩
  have q : pt n (i+a) (j+b) (k+c) ∈ cube :=
    ⟨inside hn (by omega),inside hn (by omega),inside hn (by omega)⟩
  have s := osc _ p _ q (by
    rw [Prod.dist_eq,Prod.dist_eq]
    exact max_lt (close hn fine i a ha) (max_lt (close hn fine j b hb) (close hn fine k c hc)))
  rw [Real.dist_eq,abs_lt] at s
  apply abs_lt.mpr
  rcases sg i j k p with ⟨l,hl⟩|⟨l,hl⟩ <;>
    rcases sg _ _ _ q with ⟨r,hr⟩|⟨r,hr⟩
  · exact (diff (r.trans l.symm)).elim
  · constructor <;> linarith only [s,hl,hr]
  · constructor <;> linarith only [s,hl,hr]
  · exact (diff (r.trans l.symm)).elim

theorem compact : IsCompact cube :=
  isCompact_Icc.prod (isCompact_Icc.prod isCompact_Icc)

theorem zero (F G H : Y → ℝ) (f : ContinuousOn F cube) (g : ContinuousOn G cube)
    (h : ContinuousOn H cube)
    (near : ∀ ε : ℝ, 0 < ε → ∃ q ∈ cube, |F q| < ε ∧ |G q| < ε ∧ |H q| < ε) :
    ∃ q ∈ cube, F q = 0 ∧ G q = 0 ∧ H q = 0 := by
  have nonempty : cube.Nonempty := ⟨(0,0,0),by norm_num [cube,U]⟩
  have cont : ContinuousOn (fun x => |F x|+|G x|+|H x|) cube :=
    (f.abs.add g.abs).add h.abs
  obtain ⟨x,hx,m⟩ := compact.exists_isMinOn nonempty cont
  have a := abs_nonneg (F x)
  have b := abs_nonneg (G x)
  have c := abs_nonneg (H x)
  have u : |F x| + |G x| + |H x| ≤ 0 := by
    by_contra! bad
    obtain ⟨y,hy,p,q,r⟩ := near ((|F x|+|G x|+|H x|)/3) (by linarith)
    have w : |F x|+|G x|+|H x| ≤ |F y|+|G y|+|H y| := m hy
    linarith
  exact ⟨x,hx,abs_eq_zero.mp (by linarith),abs_eq_zero.mp (by linarith),
    abs_eq_zero.mp (by linarith)⟩

end HH10.Mesh

````

### `formal/MirandaTen.lean`

````lean
<!-- R10 formal/MirandaTen.lean 2325 7b7ed630816ff636b9723ed2ec48301671bdb796617c4d8913d9b8d347fc3079 -->
import CubeTen
import MeshTen
import PeriodicTen

/-! # The three-dimensional intermediate value theorem from a grid lemma -/
noncomputable section
namespace HH10
open HHSection Mesh

theorem miranda : Miranda := by
  intro F G H f g h x0 x1 y0 y1 z0 z1
  apply Mesh.zero F G H f g h
  intro ε he
  obtain ⟨a,ha,hf⟩ := Metric.uniformContinuousOn_iff.mp
    (Mesh.compact.uniformContinuousOn_of_continuous f) ε he
  obtain ⟨b,hb,hg⟩ := Metric.uniformContinuousOn_iff.mp
    (Mesh.compact.uniformContinuousOn_of_continuous g) ε he
  obtain ⟨c,hc,hh⟩ := Metric.uniformContinuousOn_iff.mp
    (Mesh.compact.uniformContinuousOn_of_continuous h) ε he
  let δ := min a (min b c)
  have hp : 0 < δ := lt_min ha (lt_min hb hc)
  obtain ⟨n,hn⟩ := exists_nat_gt (2/δ)
  have np : (0:ℝ) < n := lt_trans (by positivity) hn
  have pos : 0 < n := by exact_mod_cast np
  have bounds : 2/(n:ℝ) < a ∧ 2/(n:ℝ) < b ∧ 2/(n:ℝ) < c := by
    have e : 2/(n:ℝ) < δ := (div_lt_iff₀ np).mpr
      (by rw [mul_comm]; exact (div_lt_iff₀ hp).mp hn)
    exact ⟨(lt_min_iff.mp e).1,lt_min_iff.mp (lt_min_iff.mp e).2⟩
  let A := fun i j k => Mesh.label n i (F (pt n i j k))
  let B := fun i j k => Mesh.label n j (G (pt n i j k))
  let C := fun i j k => Mesh.label n k (H (pt n i j k))
  obtain ⟨i,hi,j,hj,k,hk,d,e,r⟩ := discrete_miranda A B C n pos
    (by simp [A,Mesh.label]) (by simp [A,Mesh.label,pos.ne'])
    (by simp [B,Mesh.label]) (by simp [B,Mesh.label,pos.ne'])
    (by simp [C,Mesh.label]) (by simp [C,Mesh.label,pos.ne'])
  refine ⟨pt n i j k,⟨inside pos hi.le,inside pos hj.le,inside pos hk.le⟩,
    Mesh.approx pos hi hj hk bounds.1 F A hf ?_ d,
    Mesh.approx pos hi hj hk bounds.2.1 G B hg ?_ e,
    Mesh.approx pos hi hj hk bounds.2.2 H C hh ?_ r⟩
  · intro u v w q
    exact Mesh.signs (fun p => x0 _ q (show axis n u = -1 by rw [p,Mesh.bot]))
      (fun p => x1 _ q (show axis n u = 1 by rw [p,Mesh.top pos]))
  · intro u v w q
    exact Mesh.signs (fun p => y0 _ q (show axis n v = -1 by rw [p,Mesh.bot]))
      (fun p => y1 _ q (show axis n v = 1 by rw [p,Mesh.top pos]))
  · intro u v w q
    exact Mesh.signs (fun p => z0 _ q (show axis n w = -1 by rw [p,Mesh.bot]))
      (fun p => z1 _ q (show axis n w = 1 by rw [p,Mesh.top pos]))

end HH10
#print axioms HH10.miranda

````

### `formal/OrbitTen.lean`

````lean
<!-- R10 formal/OrbitTen.lean 4555 581c047f3947f84edd60d0714b3c2f53302bda831f4dd6995a62a5cb18cf3300 -->
import PeriodicTen
import Mathlib.Algebra.Ring.Periodic

/-!
# Extending the return orbit to every real time

The physical flow laws are forward laws. To solve the physical ODE also
at negative times, translate the argument by enough full periods to
land strictly after time zero. A single translation works locally, even
at multiples of the period. This avoids a derivative claim at a seam.
-/
noncomputable section
namespace HH10
open HHHit HH26 HH8 HH9 Set Filter Topology

/-- An entire, regular periodic solution. The period is minimal at
every phase. Restarting the physical forward flow works at every phase. -/
def WholeOrbit (J : ℝ) : Prop :=
  ∃ (p : ℝ) (y : ℝ → State),
    15850307649/10^9 < p ∧ p < 15850307660/10^9 ∧
    y 0 ∈ kernelAt J ∧ y 0 ∈ patch 0 ∧ FirstAt J (y 0) p ∧ |p - T 0| < eta ∧
    Function.Periodic y p ∧
    (∀ s, Safe (y s) ∧ field J (y s) ≠ 0 ∧ HasDerivAt y (field J (y s)) s) ∧
    (∀ s u, 0 ≤ u → flow J (y s,u) = y (s+u)) ∧
    (∀ s u, 0 < u → u < p → y (s+u) ≠ y s)

variable {δ J : ℝ}

private theorem extension {p : ℝ} {x : State} (hp : 0 < p)
    (per : ∀ u, 0 ≤ u → flow J (x,u+p) = flow J (x,u)) :
    ∃ y : ℝ → State, ∀ (s : ℝ) (n : ℕ), 0 ≤ s + n * p → y s = flow J (x,s+n*p) := by
  have multi (u : ℝ) (hu : 0 ≤ u) (n : ℕ) : flow J (x,u+n*p) = flow J (x,u) := by
    induction n with
    | zero => simp
    | succ n ih =>
      have l : 0 ≤ u + n * p := add_nonneg hu (mul_nonneg (Nat.cast_nonneg _) hp.le)
      rw [Nat.cast_succ,add_mul,one_mul,← add_assoc,per _ l,ih]
  have forward (s : ℝ) : ∃ n : ℕ, 0 < s + n * p := by
    obtain ⟨n,hn⟩ := exists_nat_gt (-s / p)
    exact ⟨n,by linarith only [(div_lt_iff₀ hp).mp hn]⟩
  choose N pos using forward
  refine ⟨fun s => flow J (x,s+N s*p),?_⟩
  intro s n hn
  dsimp only
  rw [← multi _ (pos s).le n,← multi _ hn (N s)]
  rw [add_right_comm s]

theorem PeriodicOrbit.whole (o : PeriodicOrbit J) (wide : Wide J) : WholeOrbit J := by
  obtain ⟨x,kx,hx,_,p,first,err,lo,hi,_,early,per,deriv⟩ := o
  have safe := (launch (by unfold Valid; omega : Valid 0) (patch_sub (by unfold Valid; omega : Valid 0) hx)).1
  have comp := flow_complete wide
  obtain ⟨y,shift⟩ := extension first.pos per
  have init : y 0 = x := by
    simpa only [Nat.cast_zero,zero_mul,zero_add,comp.start] using (shift 0 0 (by simp))
  have forward (s : ℝ) : ∃ n : ℕ, 0 < s + n * p := by
    obtain ⟨n,hn⟩ := exists_nat_gt (-s / p)
    exact ⟨n,by linarith only [(div_lt_iff₀ first.pos).mp hn]⟩
  have safeAt (s : ℝ) : Safe (y s) := by
    obtain ⟨n,hn⟩ := forward s
    rw [shift _ _ hn.le]
    exact comp.safe x safe _ hn.le
  have physical (s u : ℝ) (hu : 0 ≤ u) : flow J (y s,u) = y (s+u) := by
    obtain ⟨n,hn⟩ := forward s
    have npos : 0 ≤ s+u+n*p := by linarith only [hn,hu]
    rw [shift _ _ hn.le,shift _ _ npos,← comp.add safe hn.le hu,add_right_comm s]
  have periodic : Function.Periodic y p := by
    intro s
    obtain ⟨n,hn⟩ := forward s
    have npos : 0 ≤ s+p+n*p := by linarith only [hn,first.pos]
    rw [shift _ _ npos,shift _ _ hn.le,add_right_comm s,per _ hn.le]
  have minimal (s u : ℝ) (pos : 0 < u) (lt : u < p) : y (s+u) ≠ y s := by
    intro eq
    obtain ⟨n,hn⟩ := forward s
    have npos : 0 ≤ s+u+n*p := by linarith only [hn,pos]
    rw [shift _ _ npos,shift _ _ hn.le,add_comm s u,add_assoc,comp.add safe pos.le hn.le] at eq
    exact early u pos lt (comp.injOn hn.le (comp.safe x safe _ pos.le) safe eq)
  have regular (s : ℝ) : field J (y s) ≠ 0 := by
    intro eq
    have h := half_pos first.pos
    apply minimal s _ h (half_lt_self first.pos)
    rw [← physical s _ h.le]
    apply comp.agree (safeAt s) (f := fun _ => y s) rfl h.le
    intro u _
    rw [eq]
    exact hasDerivAt_const _ _
  refine ⟨p,y,lo,hi,by rwa [init],by rwa [init],by rwa [init],err,periodic,?_,physical,minimal⟩
  intro s
  obtain ⟨n,hn⟩ := forward s
  refine ⟨safeAt s,regular s,?_⟩
  rw [shift s n hn.le]
  apply ((deriv _ hn.le).comp_add_const s (n*p)).congr_of_eventuallyEq
  have near : ∀ᶠ u : ℝ in 𝓝 s, 0 < u + n*p :=
    (continuous_id'.add continuous_const).continuousAt.eventually (lt_mem_nhds hn)
  exact near.mono fun u hu => shift u n hu.le

theorem Nearby.whole (h : Nearby δ) (mir : Miranda) (hJ : |J-J0| ≤ δ) : WholeOrbit J :=
  (h.periodic mir hJ).whole (hJ.trans h.small)

end HH10

#print axioms HH10.PeriodicOrbit.whole
#print axioms HH10.Nearby.whole

````

### `formal/PeriodicTen.lean`

````lean
<!-- R10 formal/PeriodicTen.lean 6258 e6ed6f87bb6cda9a4ebc83aed19184c2d4d71bfa91d762631a91f253acf2d097 -->
import LoopTen

/-!
# From the self-crossing to a periodic orbit via Poincaré–Miranda

Match all three section coordinates. Compare the first component in
the output chart with the expanded launch coordinate. The two other
components are compared in the opposite order. The strict inequalities
on the six faces force any matching point into the open launch cube.
-/
noncomputable section
namespace HH10
open HHHit HH26 HHSection HH8 HH9 Set

def Miranda : Prop :=
  ∀ F G H : Y → ℝ, ContinuousOn F cube → ContinuousOn G cube → ContinuousOn H cube →
    (∀ q ∈ cube, q.1 = -1 → F q ≤ 0) → (∀ q ∈ cube, q.1 = 1 → 0 ≤ F q) →
    (∀ q ∈ cube, q.2.1 = -1 → G q ≤ 0) → (∀ q ∈ cube, q.2.1 = 1 → 0 ≤ G q) →
    (∀ q ∈ cube, q.2.2 = -1 → H q ≤ 0) → (∀ q ∈ cube, q.2.2 = 1 → 0 ≤ H q) →
    ∃ q ∈ cube, F q = 0 ∧ G q = 0 ∧ H q = 0

def PeriodicOrbit (J : ℝ) : Prop :=
  ∃ x ∈ kernelAt J, x ∈ patch 0 ∧ nextAt J x = x ∧
    ∃ t : ℝ, FirstAt J x t ∧ |t - T 0| < eta ∧
      15850307649/10^9 < t ∧ t < 15850307660/10^9 ∧
      flow J (x,t) = x ∧ (∀ u, 0 < u → u < t → flow J (x,u) ≠ x) ∧
      (∀ u, 0 ≤ u → flow J (x,u+t) = flow J (x,u)) ∧
      (∀ u, 0 ≤ u → HasDerivAt (fun s => flow J (x,s)) (field J (flow J (x,u))) u)

variable {δ J : ℝ}

private theorem valid_zero : Valid 0 := by unfold Valid; omega

private theorem launch_coord {q : Y} (hq : q ∈ cube) : (expand 0 q).1 ∈ U := by
  obtain ⟨p,hp,e⟩ := patch_sub valid_zero (show tilt 0 q ∈ patch 0 from ⟨q,hq,rfl⟩)
  have eq : p = expand 0 q := point_inj 0 e
  rw [← eq]
  exact hp.1

/-- A solution in the open tilted launch cube, including at nearby currents. -/
theorem fixed_in_strip (wide : Wide J) (strip : StripAt J 0 0) (mir : Miranda) :
    ∃ q ∈ cube, |q.1| < 1 ∧ |q.2.1| < 1 ∧ |q.2.2| < 1 ∧
      nextAt J (tilt 0 q) = tilt 0 q := by
  let P : Y → Y := fun q => HH26.inv 0 (nextAt J (tilt 0 q))
  let F : Y → ℝ := fun q => (P q).1 - (expand 0 q).1
  let G : Y → ℝ := fun q => q.2.1 - (P q).2.1
  let H : Y → ℝ := fun q => q.2.2 - (P q).2.2
  have cp : ContinuousOn P cube := (inv_cont 0).comp_continuousOn
    ((Joint.next_cont valid_zero wide strip).comp
      (tilt_cont 0).continuousOn (fun q hq => ⟨q,hq,rfl⟩))
  have ce : Continuous (expand 0) := by unfold expand; fun_prop
  have cf : ContinuousOn F cube := cp.fst.sub ce.fst.continuousOn
  have cg : ContinuousOn G cube := continuous_snd.fst.continuousOn.sub cp.snd.fst
  have ch : ContinuousOn H cube := continuous_snd.snd.continuousOn.sub cp.snd.snd
  have bounds (q : Y) (hq : q ∈ cube) :
      (nextAt J (tilt 0 q)).1 = 9/2 ∧ |(P q).1 - 3/2*q.1| < 1/2 ∧
      |(P q).2.1| < 1 ∧ |(P q).2.2| < 1 := by
    have b := Joint.output valid_zero strip (show tilt 0 q ∈ patch 0 from ⟨q,hq,rfl⟩)
    rw [read_tilt valid_zero] at b
    exact b
  have left (q : Y) (hq : q ∈ cube) (eq : q.1 = -1) : F q < 0 := by
    unfold F
    linarith only [eq,(abs_lt.mp (bounds q hq).2.1).2,(launch_coord hq).1]
  have right (q : Y) (hq : q ∈ cube) (eq : q.1 = 1) : 0 < F q := by
    unfold F
    linarith only [eq,(abs_lt.mp (bounds q hq).2.1).1,(launch_coord hq).2]
  have match_point : ∃ q ∈ cube, F q = 0 ∧ G q = 0 ∧ H q = 0 := by
    refine mir F G H cf cg ch (fun q hq eq => (left q hq eq).le)
      (fun q hq eq => (right q hq eq).le) ?_ ?_ ?_ ?_
    · intro q hq eq
      unfold G
      linarith only [eq,(abs_lt.mp (bounds q hq).2.2.1).1]
    · intro q hq eq
      unfold G
      linarith only [eq,(abs_lt.mp (bounds q hq).2.2.1).2]
    · intro q hq eq
      unfold H
      linarith only [eq,(abs_lt.mp (bounds q hq).2.2.2).1]
    · intro q hq eq
      unfold H
      linarith only [eq,(abs_lt.mp (bounds q hq).2.2.2).2]
  obtain ⟨q,hq,a,b,c⟩ := match_point
  obtain ⟨volts,_,y,z⟩ := bounds q hq
  have x : |q.1| < 1 := by
    refine abs_lt.mpr ⟨lt_of_le_of_ne hq.1.1 ?_,lt_of_le_of_ne hq.1.2 ?_⟩
    · exact fun eq => (left q hq eq.symm).ne a
    · exact fun eq => (right q hq eq).ne a.symm
  have by' : q.2.1 = (P q).2.1 := sub_eq_zero.mp b
  have cz : q.2.2 = (P q).2.2 := sub_eq_zero.mp c
  have eq : P q = expand 0 q :=
    Prod.ext (sub_eq_zero.mp a) (Prod.ext by'.symm cz.symm)
  refine ⟨q,hq,x,by rwa [by'],by rwa [cz],?_⟩
  exact (point_inv 0 volts).symm.trans (congrArg (point 0) eq)

private theorem period_bounds {t : ℝ} (h : |t - T 0| < eta) :
    15850307649/10^9 < t ∧ t < 15850307660/10^9 := by
  have centerTime : 15850307654/10^9 < T 0 ∧ T 0 < 15850307655/10^9 := by
    rw [show T 0 = val (grid 15850307654632102090508994) by rfl]
    norm_num [val,grid,HH26.S]
  obtain ⟨a,b⟩ := abs_lt.mp h
  constructor <;> linarith only [a,b,centerTime.1,centerTime.2,eta_pos.2]

/-- The first upward return gives the least positive period. -/
theorem periodic_in_strip (wide : Wide J) (strip : StripAt J 0 0) (mir : Miranda) : PeriodicOrbit J := by
  obtain ⟨q,hq,_,_,_,fixed⟩ := fixed_in_strip wide strip mir
  let x := tilt 0 q
  have hx : x ∈ patch 0 := ⟨q,hq,rfl⟩
  have core : x ∈ kernelAt J := ⟨fun _ => x,mem_iInter.mpr fun _ => ⟨hx,fixed⟩,rfl⟩
  have st := Joint.starts valid_zero wide strip hx
  have data : FirstAt J x (waitAt J x) ∧ |waitAt J x - T 0| < eta ∧
      flow J (x,waitAt J x) = nextAt J x := by
    obtain ⟨_,t,hit,err,_⟩ := strip q hq
    unfold x waitAt
    rw [Joint.duration hit]
    exact ⟨hit,err,(Joint.returned hit).symm⟩
  obtain ⟨hit,err,endpt⟩ := data
  have back : flow J (x,waitAt J x) = x := endpt.trans fixed
  obtain ⟨lo,hi⟩ := period_bounds err
  have complete := flow_complete st.1
  refine ⟨x,core,hx,fixed,waitAt J x,hit,err,lo,hi,back,?_,?_,complete.solves x st.2.1⟩
  · intro u low high eq
    have down := hit.earlier u low high (by rw [eq,st.2.2.1])
    rw [eq] at down
    exact st.2.2.2.1.not_ge down.le
  · intro u hu
    rw [add_comm,complete.add st.2.1 hit.pos.le hu,back]

theorem Nearby.periodic (h : Nearby δ) (mir : Miranda) (hJ : |J-J0| ≤ δ) : PeriodicOrbit J :=
  periodic_in_strip (hJ.trans h.small) (h.zero_strip hJ) mir

end HH10

#print axioms HH10.fixed_in_strip
#print axioms HH10.Nearby.periodic

````

### `formal/RouteTen.lean`

````lean
<!-- R10 formal/RouteTen.lean 5163 e6999b8b37771c5baccb4194ae0023531760c402f1617b16cd30e28f9f659136 -->
import GraphBaseTen
import GapTen

/-!
# One current interval for all finite delays

The witnesses at the common current interval are physical trajectories.
Launching from 20, follow 21 through 25 to 0, wait there d more returns,
then leave through 1, 2, 3. The witnesses for different d are separated
at the earlier terminal visit. No bound on d enters the radius.
-/
noncomputable section
namespace HH10
open HHHit HH26 HHSection HH8 HH9 Set Filter Topology

structure Nearby (δ : ℝ) : Prop where
  small : δ ≤ 1/1000
  all : ∀ J, |J-J0| ≤ δ → ∀ i j, HH.Edge i j → ¬Uncovered i → StripAt J i j

/-- Use finiteness of the graph before quantifying over route length. -/
theorem interval (h : Checked) : ∃ δ : ℝ, 0 < δ ∧ Nearby δ := by
  have all : ∀ᶠ J in 𝓝 J0, ∀ i j : Fin 26,
      HH.Edge i.val j.val → ¬Uncovered i.val → StripAt J i.val j.val := by
    apply eventually_all.mpr
    intro i
    apply eventually_all.mpr
    intro j
    by_cases e : HH.Edge i.val j.val ∧ ¬Uncovered i.val
    · have v : Valid i.val := by unfold Valid; omega
      obtain ⟨d,pos,_,good⟩ := robust v (h _ _ e.1 e.2)
      apply Metric.eventually_nhds_iff.mpr
      refine ⟨d,pos,?_⟩
      intro J hJ _ _
      rw [Real.dist_eq] at hJ
      exact good J hJ
    · exact Eventually.of_forall fun _ a b => (e ⟨a,b⟩).elim
  obtain ⟨d,pos,good⟩ := Metric.eventually_nhds_iff.mp all
  refine ⟨min (d/2) (1/1000),lt_min (half_pos pos) (by norm_num),min_le_right _ _,?_⟩
  intro J hJ i j e ok
  have bounds : Valid i ∧ Valid j := by unfold Valid; unfold HH.Edge at e; omega
  obtain ⟨hi,hj⟩ := bounds
  unfold Valid at hi hj
  have sm : dist J J0 < d := by
    rw [Real.dist_eq]
    exact (le_min_iff.mp hJ).1.trans_lt (half_lt_self pos)
  have g := good sm ⟨i.toNat,by omega⟩ ⟨j.toNat,by omega⟩
  simp only [Int.toNat_of_nonneg hi.1,Int.toNat_of_nonneg hj.1] at g
  exact g e ok

variable {δ : ℝ} {d e : ℕ} {z w : Aug}

theorem Nearby.long (h : Nearby δ) (d : ℕ) :
    History (delayed d) (9+d) δ := by
  refine history ⟨delayed_valid d,h.small,?_⟩
  intro k hk J hJ
  obtain ⟨ed,src⟩ := delayed_edge d k hk
  exact h.all J hJ _ _ ed (by unfold Uncovered; omega)

theorem Nearby.short (h : Nearby δ) : History HH9.itinerary 3 δ := by
  refine history ⟨?_,h.small,?_⟩
  · intro k hk
    unfold Valid HH9.itinerary
    omega
  · intro k hk J hJ
    apply h.all J hJ <;> unfold HH9.itinerary
    · unfold HH.Edge
      omega
    · unfold Uncovered
      omega

def exits (δ : ℝ) (d : ℕ) := stays (delayed d) (9+d) δ

theorem last_index (d : ℕ) : delayed d (9+d) = 3 := by
  unfold delayed
  split_ifs <;> omega

/-- On every input line one may prescribe the exit level, at any delay. -/
theorem Nearby.line (h : Nearby δ) (d : ℕ) (J : ℝ) (hJ : |J-J0| ≤ δ)
    (b c r : ℝ) (hb : b ∈ U) (hc : c ∈ U) (hr : r ∈ U) :
    ∃ s ∈ U, (J,tilt 20 (s,b,c)) ∈ exits δ d ∧
      ν 3 (visit (9+d) (J,tilt 20 (s,b,c))) = r := by
  obtain ⟨s,hs,live,out⟩ := (h.long d).lines J hJ b hb c hc r hr
  rw [last_index] at out
  exact ⟨s,hs,live,out⟩

theorem separated (lt : d < e) (hz : z ∈ exits δ d) (hw : w ∈ exits δ e) :
    1/10^12 < (visit (9+d) w).2.2.2 - (visit (9+d) z).2.2.2 := by
  have a := hz.2 (9+d) le_rfl
  rw [last_index] at a
  have b := hw.2 (9+d) (by omega)
  have hi : 0 ≤ delayed e (9+d) ∧ delayed e (9+d) ≤ 2 := by
    unfold delayed
    split_ifs <;> omega
  exact gap hi b a

theorem disjoint_exits (δ : ℝ) (lt : d < e) : Disjoint (exits δ d) (exits δ e) := by
  apply Set.disjoint_left.mpr
  intro x hx hy
  have sep := separated lt hx hy
  rw [sub_self] at sep
  norm_num at sep

set_option maxHeartbeats 1000000 in
/-- Milliseconds for the nine successive upward returns without extra loops. -/
theorem Nearby.elapsed_nine (h : Nearby δ) (hz : z ∈ exits δ 0) :
    142652769029/10^9 < totalTime 9 z ∧ totalTime 9 z < 142652769120/10^9 := by
  have bound : |totalTime 9 z - nominal (delayed 0) 9| < ((9:ℕ):ℝ) * eta :=
    (h.long 0).estimate 9 le_rfl (by decide) z hz
  have lower : 142652769029/10^9 < nominal (delayed 0) 9 - (9:ℕ) * eta ∧
      nominal (delayed 0) 9 + (9:ℕ) * eta < 142652769120/10^9 := by
    rw [show nominal (delayed 0) 9 = 0 + val (grid 15850307775895603729526823) +
        val (grid 15850307688994920293064986) + val (grid 15850307664330742862485366) +
        val (grid 15850307657330549000265897) + val (grid 15850307655343762682191213) +
        val (grid 15850307654780229601113322) + val (grid 15850307654632102090508994) +
        val (grid 15850307654980828392578626) + val (grid 15850307668004433246213228) by rfl]
    norm_num [val,grid,eta,B,HH26.S]
  obtain ⟨l,r⟩ := abs_lt.mp bound
  refine ⟨lower.1.trans ?_,lt_trans ?_ lower.2⟩
  · rw [sub_eq_add_neg,add_comm]
    exact lt_sub_iff_add_lt.mp l
  · rw [add_comm]
    exact sub_lt_iff_lt_add.mp r

end HH10

#print axioms HH10.interval
#print axioms HH10.Nearby.long
#print axioms HH10.Nearby.short
#print axioms HH10.Nearby.line
#print axioms HH10.disjoint_exits
#print axioms HH10.Nearby.elapsed_nine

````

### `formal/StressTen.lean`

````lean
<!-- R10 formal/StressTen.lean 2116 78b74b904277cb565dd53b70cbd8f3bcb62d6162b6da8a9dcc8dd2c0b4f1b0d2 -->
import RowsTen0

/-!
# Negative controls on the common flight

Source 0 needs the signed correction Vh to the nominal reference voltage.
Its raw offset alone exceeds the voltage budget by a factor of eight.

Keeping that correction but replacing target 1 by target 2 spoils the
first signed projection. The inequalities concern certificate costs.
They do not rule out a crossing obtained by a different argument.
-/
noncomputable section
namespace HH10.S0
open HH8 HH26 HH26.Gram HH9 HH9.Shared HHLink
open scoped Matrix

theorem raw_offset : 8 * (49/10^10) < |Δ 0| := by
  norm_num [Δ, posN, Pi.sub_apply, pack, center, abs_of_pos, abs_of_neg]

/-- Reuse the same four position samples and change only the subtracted center. -/
def wrongOffset : RV := (fun k => (posN k : ℝ)/10^20) - pack (center 2)

private theorem cons2 {α : Type} {m : ℕ} (x : α) (v : Fin (m+2) → α) :
    Matrix.vecCons x v 2 = v 1 := rfl
private theorem cons3 {α : Type} {m : ℕ} (x : α) (v : Fin (m+3) → α) :
    Matrix.vecCons x v 3 = v 2 := rfl

set_option maxHeartbeats 8000000 in
theorem wrong_target :
    5/4 < cost w h L wrongOffset (Signed.Hrow v 0) 0 := by
  have c0 : (0 : Fin 3).castSucc = 0 := rfl
  simp only [cost, Pi.sub_apply, Pi.smul_apply, smul_eq_mul, Pi.add_apply,
    Matrix.vecMul, Matrix.mul_apply, Matrix.mulVec, dotProduct, Fin.sum_univ_succ,
    liftV, mat, vec, Matrix.of_apply]
  norm_num [Signed.Hrow, Signed.extended, allowance, vtol, v, HH9.speed, speedN, h, L,
    wrongOffset, posN, Pi.sub_apply, pack, center, show (2 : ℤ).toNat = 2 from rfl,
    trial, grid, w, c0, HH8.S, HH8.A, cons2, cons3, params, determinant, HH26.cross,
    HH26.dot, M, N, H, HH26.row, val, HH26.S, B, aim, Pi.single_apply,
    show (2 : Fin 3) ≠ 0 by decide, abs_of_pos, abs_of_neg]

theorem target_test :
    cost w h L Δ (Signed.Hrow v 0) 0 < limit 0 ∧
    limit 0 < cost w h L wrongOffset (Signed.Hrow v 0) 0 :=
  ⟨(caps 0).trans_le (ok 0), lt_trans (by norm_num [limit]) wrong_target⟩

end HH10.S0
#print axioms HH10.S0.raw_offset
#print axioms HH10.S0.wrong_target
#print axioms HH10.S0.target_test

````

### `formal/TimingAllTen.lean`

````lean
<!-- R10 formal/TimingAllTen.lean 948 f53e3a0b8a0bae69932df9a27e64eb1754f3beba8271d7345809d4b2653fa18c -->
import TimingRouteTen
import TimingTen20
import TimingTen21
import TimingTen22
import TimingTen23
import TimingTen24
import TimingTen25
import TimingTen0
import TimingTen1
import TimingTen2

/-! Uniform timing for all nine launches and all repetitions of the self-loop. -/
namespace HH10
open HH26

theorem clockBand : ClockBand := by
  intro i valid src
  unfold Valid at valid
  rcases (show i = 20 ∨ i = 21 ∨ i = 22 ∨ i = 23 ∨ i = 24 ∨ i = 25 ∨
      i = 0 ∨ i = 1 ∨ i = 2 by omega) with rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl
  · exact elapsed_of_result S20.precise
  · exact elapsed_of_result S21.precise
  · exact elapsed_of_result S22.precise
  · exact elapsed_of_result S23.precise
  · exact elapsed_of_result S24.precise
  · exact elapsed_of_result S25.precise
  · exact elapsed_of_result S0.precise
  · exact elapsed_of_result S1.precise
  · exact elapsed_of_result S2.precise

end HH10
#print axioms HH10.clockBand

````

### `formal/TimingOrbitTen.lean`

````lean
<!-- R10 formal/TimingOrbitTen.lean 1023 623e41c4d80779431110ae98f2d933fdb1c89baf7d4398a4f164434cd8186edc -->
import OrbitTen
import TimingRouteTen

/-! Applying the launch clock to a complete orbit at the distinguished current. -/
noncomputable section
namespace HH10
open HHHit HH26 HH8 HH9

def RefinedOrbit : Prop :=
  ∃ (p : ℝ) (y : ℝ → State),
    15850307652787/10^12 < p ∧ p < 15850307656478/10^12 ∧
    y 0 ∈ kernelAt J0 ∧ y 0 ∈ patch 0 ∧ FirstAt J0 (y 0) p ∧ |p - T 0| < 1845/10^12 ∧
    Function.Periodic y p ∧
    (∀ s, Safe (y s) ∧ field J0 (y s) ≠ 0 ∧ HasDerivAt y (field J0 (y s)) s) ∧
    (∀ s u, 0 ≤ u → flow J0 (y s,u) = y (s+u)) ∧
    (∀ s u, 0 < u → u < p → y (s+u) ≠ y s)

theorem WholeOrbit.refined (h : WholeOrbit J0) (c : ClockBand) : RefinedOrbit := by
  obtain ⟨p,y,_,_,kx,hx,first,_,rest⟩ := h
  have endpoints := c.zero_time hx
  have close := c 0 (by norm_num [Valid]) (by norm_num) _ hx
  rw [Joint.duration first] at endpoints close
  exact ⟨p,y,endpoints.1,endpoints.2,kx,hx,first,close,rest⟩

end HH10
#print axioms HH10.WholeOrbit.refined

````

### `formal/TimingRouteTen.lean`

````lean
<!-- R10 formal/TimingRouteTen.lean 3682 fece5de2796b7bcf0b7a7661dc11b7e12ac417a644878cd4ec7984f30dfcd437 -->
import RouteTen
import Finish9

/-!
# Accumulated timing along the route from 20

At the distinguished current, the error bound applies to every prefix
of every delayed passage, including all extra visits to patch 0.
Times in theorem statements are in milliseconds.
-/
noncomputable section
namespace HH10
open HH8 HH9 HH26 HHHit

def ClockBand : Prop :=
  ∀ i, Valid i → (i ≤ 2 ∨ 20 ≤ i) →
    ∀ x ∈ patch i, |elapsed (J0,x) - T i| < 1845/10^12

theorem elapsed_of_result {i j : ℤ} {b : HH26.Gram.V3} (f : Result i j b 1845)
    (x : State) (hx : x ∈ patch i) :
    |elapsed (J0,x) - T i| < 1845/10^12 := by
  have hit := Single.timing f.edge hx
  have e : FirstAt J0 x (HH26.clock x) := ⟨hit.pos, hit.hit, hit.up, hit.earlier⟩
  rw [Joint.duration e]
  exact (f.timing x hx).trans_eq (by norm_num)

variable {x : State} {δ : ℝ} {k d : ℕ}

theorem ClockBand.prefix_time (h : ClockBand) (hz : (J0,x) ∈ exits δ d)
    (l : k ≤ 9+d) (hk : 0 < k) :
    |totalTime k (J0,x) - nominal (delayed d) k| < k * (1845/10^12) := by
  have step (j : ℕ) (hj : j < 9+d) :
      |intervalTime j (J0,x) - T (delayed d j)| < 1845/10^12 :=
    h _ (delayed_valid d j hj.le) (delayed_edge d j hj).2 _ (hz.2 j hj.le)
  suffices le : ∀ j ≤ 9+d,
      |totalTime j (J0,x) - nominal (delayed d) j| ≤ j * (1845/10^12) by
    cases k with
    | zero => exact (Nat.not_lt_zero _ hk).elim
    | succ j =>
      rw [totalTime, nominal, add_sub_add_comm, Nat.cast_succ, add_mul, one_mul]
      exact (abs_add_le _ _).trans_lt
        (add_lt_add_of_le_of_lt (le j (Nat.le_of_succ_le l)) (step j l))
  intro j lj
  induction j with
  | zero => simp [totalTime, nominal]
  | succ j ih =>
    rw [totalTime, nominal, add_sub_add_comm, Nat.cast_succ, add_mul, one_mul]
    exact (abs_add_le _ _).trans (add_le_add (ih (Nat.le_of_succ_le lj)) (step j lj).le)

set_option maxHeartbeats 1000000 in
theorem ClockBand.nine_time (h : ClockBand) (hz : (J0,x) ∈ exits δ 0) :
    142652769057688/10^12 < totalTime 9 (J0,x) ∧
    totalTime 9 (J0,x) < 142652769090899/10^12 := by
  have bound := h.prefix_time hz (k:=9) le_rfl (by decide)
  have endpoints : 142652769057688/10^12 < nominal (delayed 0) 9 - (9:ℕ) * (1845/10^12) ∧
      nominal (delayed 0) 9 + (9:ℕ) * (1845/10^12) < 142652769090899/10^12 := by
    rw [show nominal (delayed 0) 9 = 0 + val (grid 15850307775895603729526823) +
        val (grid 15850307688994920293064986) + val (grid 15850307664330742862485366) +
        val (grid 15850307657330549000265897) + val (grid 15850307655343762682191213) +
        val (grid 15850307654780229601113322) + val (grid 15850307654632102090508994) +
        val (grid 15850307654980828392578626) + val (grid 15850307668004433246213228) by rfl]
    norm_num [val,grid,HH26.S]
  obtain ⟨l,r⟩ := abs_lt.mp bound
  refine ⟨endpoints.1.trans ?_,lt_trans ?_ endpoints.2⟩
  · rw [sub_eq_add_neg, add_comm]
    exact lt_sub_iff_add_lt.mp l
  · rw [add_comm]
    exact sub_lt_iff_lt_add.mp r

theorem ClockBand.zero_time (h : ClockBand) (hx : x ∈ patch 0) :
    15850307652787/10^12 < elapsed (J0,x) ∧ elapsed (J0,x) < 15850307656478/10^12 := by
  obtain ⟨l,r⟩ := abs_lt.mp (h 0 (by norm_num [Valid]) (by norm_num) x hx)
  have endpoints : 15850307652787/10^12 < T 0 - 1845/10^12 ∧
      T 0 + 1845/10^12 < 15850307656478/10^12 := by
    rw [show T 0 = val (grid 15850307654632102090508994) by rfl]
    norm_num [val,grid,HH26.S]
  constructor <;> linarith only [l,r,endpoints.1,endpoints.2]

end HH10
#print axioms HH10.elapsed_of_result
#print axioms HH10.ClockBand.prefix_time
#print axioms HH10.ClockBand.nine_time
#print axioms HH10.ClockBand.zero_time

````

### `formal/TimingTen.lean`

````lean
<!-- R10 formal/TimingTen.lean 3267 77124907e44fdab94ab4c972e08af3d25f18340fb56d57b8b7358847e1eda11a -->
import SharedEnd9

/-!
# Tightening the clock after the signed correction

Once the first hit lies within 2 ps, the corrected voltage row controls
its time more sharply. The argument uses the same point and signed frame
as the original crossing. The reference rounding allowance is retained
in both estimates.
-/
noncomputable section
namespace HH10
open HH8 HHTrial HHHit HHLink HHSection HH26 Set HH26.Gram HH9.Shared
open scoped Matrix

variable {i j : ℤ} {n : ℕ} {p : Packet} {a w : Frame} {J F : PM}
  {M C Cp : IM} {W E e : IV} {h : V3} {L : Matrix (Fin 3) (Fin 3) ℝ} {v Δ : RV}
  {d : ℝ}

theorem clockCorrection {q : Y} {z : RV} {r : ℝ} (hq : q ∈ cube)
    (fz : w.holds (h + L *ᵥ params q) z) (up : 0 < v 0)
    (budget : nominal w h L Δ + allowance 0 < d * v 0)
    (err : |0 - r * v 0 - z 0 - Δ 0| ≤ allowance 0) : |r| < d := by
  have x := HH9.Shared.voltage hq fz (Δ := Δ) (y := 9/2 + Δ 0)
    (by rw [add_sub_cancel_left, sub_self, abs_zero]; norm_num)
  rw [show z 0 + (9/2 + Δ 0) - 9/2 = z 0 + Δ 0 by ring] at x
  have b := (abs_add_le _ _).trans (add_le_add x err)
  rw [show z 0 + Δ 0 + (0 - r * v 0 - z 0 - Δ 0) = -(r * v 0) by ring,
    abs_neg, abs_mul, abs_of_pos up] at b
  exact (mul_lt_mul_iff_left₀ up).mp (b.trans_lt budget)

theorem refinedTime (live : InTube i h L n p a)
    (base : HH9.audit p = true) (an : anOK p.y.u p.e.an p.r.an p.D = true)
    (bx : HH9.boxOK p = true) (good : jOK p J (nearN p) = true)
    (con : HH9.control i n true a w J F M C Cp W E e = true)
    (band : Icc (T i - eta) (T i + eta) ⊆ Icc (time n) (time (n+1)))
    (riseP : rising p)
    (pos : ∀ k, |p.ref (T i - time n) k - pack (center j) k - Δ k| ≤ 1/10^16)
    (speed : ∀ s ∈ Icc (T i - eta) (T i + eta), ∀ k, |p.vel (s-time n) k - v k| ≤ vtol k)
    (small : nominal w h L Δ ≤ 49/10^10) (up : 0 < v 0)
    (tight : nominal w h L Δ + 2*vtol 0*(5/10^9) < (2/10^9)*v 0)
    (budget : nominal w h L Δ + allowance 0 < d * v 0) :
    ∀ x ∈ patch i, |HH26.clock x - T i| < d := by
  rintro _ ⟨q,hq,rfl⟩
  have whenNear {s : ℝ} (hs : s ∈ Icc (T i - eta) (T i + eta)) :
      s - time n ∈ Icc (0:ℝ) (1/16) := by
    obtain ⟨l,r⟩ := band hs
    rw [time_next] at r
    exact ⟨sub_nonneg.mpr l,by linarith only [r]⟩
  have η : 0 ≤ eta := by norm_num [eta,HH26.val,HH26.B,HH26.S]
  have mem : HH9.stop i n true ∈ Icc (0:ℝ) (1/16) :=
    whenNear (s:=T i) ⟨sub_le_self _ η,le_add_of_nonneg_right η⟩
  obtain ⟨close,f,vel⟩ := HH9.Shared.transport live base an bx good con mem q hq
  simp only [HH8.δ,HH9.stop,ite_true,add_sub_cancel] at f
  obtain ⟨t,hit,_,_,corrected⟩ :=
    HH9.Shared.arrive hq (live q hq).2.1 close band riseP rfl f pos (by
      intro s hs k
      have hv := vel rfl _ (whenNear hs) k
      simp only [δv,add_sub_cancel,Pi.sub_apply] at hv
      rw [two_mul]
      exact (abs_sub_le _ (p.vel (s-time n) k) _).trans (add_le_add hv (speed s hs k)))
      small up tight
  rw [hit.time]
  apply clockCorrection hq f up budget
  have err := corrected 0
  change |(flow J0 (tilt i q,t)).1 - 9/2 - (t-T i)*v 0 - _ - Δ 0| ≤ _ at err
  rw [hit.hit, sub_self] at err
  exact err

end HH10
#print axioms HH10.clockCorrection
#print axioms HH10.refinedTime

````

### `generate10.py`

````python
<!-- R10 generate10.py 6805 9bd8e045698f5673f7cc6115bc9965e81ee71f38392ad84b06ab2a2d2f017cb4 -->
"""Emit one universal prefix and nine terminal specializations.
Pass the root of a reconstructed Round 9 kit as the sole argument.
The generator is outside the Lean trust boundary.
"""
from fractions import Fraction as Q
from math import ceil
from pathlib import Path
import runpy, sys

root = Path(__file__).resolve().parent
out = root/'formal'
out.mkdir(exist_ok=True)
old = Path(sys.argv[1]).resolve()
centers = old/'numeric/centers.py'
source = runpy.run_path(str(centers))
b = runpy.run_path(str(old/'num/bundle9.py'), init_globals={'tr':source['tr']})
g = b['g']
emit = runpy.run_path(str(old/'emit9x.py'))
ls,v,m,p,frame = (emit[k] for k in ['ls','v','m','p','frame'])
ids = [20,21,22,23,24,25,0,1,2]
letters = 'ABCDEFGHIJKLMNOP'
fields = [('J','jj','PM',p),('F','ff','PM',p),('M','mm','IM',m),
          ('C','cc','IM',m),('Cp','cp','IM',m),('W','ww','IV',v),
          ('E','ee','IV',v),('e','ex','IV',v)]
opts = ['set_option maxHeartbeats 0','set_option maxRecDepth 20000']

def put(name,imports,body,ns='HH10',post=()):
    lines = ['import '+x for x in imports]+['','noncomputable section','namespace '+ns]
    path = out/(name+'.lean')
    text = '\n'.join(lines+body+['end '+ns]+list(post)+[''])
    if not path.exists() or path.read_text()!=text:
        path.write_text(text)

def advance(w,O,z,phase=None,D=None):
    last = phase is not None
    M = [[g['final'](f,phase) for f in row] for row in z['F']] if last else z['M']
    W,E,e = g['tube'](w,z['J'],z['F'],last)
    nxt,O,C,Cp = g['propagate'](w,O,M,e,D)
    row = dict(frame=w,J=z['J'],F=z['F'],M=M,C=C,Cp=Cp,W=W,E=E,e=e,next=nxt)
    b['plan']['transfer'](row,last,phase)
    return row,O

def packet(t):
    names = source['names']
    def rec(xs): return '⟨'+','.join(xs)+'⟩'
    def group(keys): return rec([ls(t[k]) for k in keys])
    s = '⟨1,1,1,1⟩'
    return rec([group(names[:4]),group(names[4:10]),group(names[10:]),s,s,'10^38'])

def arrivals(t,w,O,z,maps):
    for i in ids:
        j = (i+1)%26
        pos,vel,inv = b['reference'](t,i)
        D = [[round(x*10**6) for x in row] for row in inv]
        row,_ = advance(w,O,z,b['tick'](i),D)
        last = row['next']
        loss,clock,*_ = b['endpoint'](i,j,last,maps[i],pos,vel,inv)
        caps = [ceil(x*10**6) for x in loss]
        if not all(x<Q(y,10**6)<=z for x,y,z in zip(loss,caps,b['targets'],strict=True)):
            raise ValueError('projection cap')
        print(i,'to',j,'ppm',caps,'time error fs <=',ceil(clock*10**12),flush=True)
        h,L = maps[i]
        s = ['open HH8 HH26.Gram',
             'def h : V3 := '+v(h),
             'def L : Matrix (Fin 3) (Fin 3) ℝ := '+m(L),
             'def speedN : IV := '+v([int(x*10**10) for x in vel]),
             'def v : RV := HH9.speed speedN',
             'def posN : IV := '+v([int(x*10**20) for x in pos]),
             f'def Δ : RV := (fun k => (posN k : ℝ)/10^20) - HHLink.pack (HH26.center {j})',
             'def cap : V3 := '+v([f'{x}/10^6' for x in caps]),
             'def w : Frame := '+frame(last)]
        s += [f'def {k} : {ty} := '+fn(row[key]) for key,k,ty,fn in fields[2:]]
        ns = f'HH10.S{i}'
        put(f'DataTen{i}',['CommonTen','Phase9','GramTilt'],s,ns)
        put(f'FlightTen{i}',['SharedEnd9','PrefixTen',f'RowsTen{i}',f'ArrivalTen{i}',f'SeedTen{i}'],
            opts+[f'theorem control_checked : HH9.control {i} 253 true fr253 w jj253 ff253 mm cc cp ww ee ex = true := by',
                  '  decide +kernel','',
                  f'theorem certificate : HH9.Result {i} {j} cap 2000 :=',
                  '  HH9.Shared.finish (by norm_num [HH26.Valid]) (prefixAll start) au253 an253 bx253 jac253',
                  '    control_checked band riseP pos speed small up tight caps ok'],ns,
            [f'#print axioms {ns}.certificate'])

def blocks(tables,rows):
    for d,a in enumerate(letters):
        lo,hi = 16*d,min(16*d+16,254)
        end = min(hi,253)
        nexts = [letters[d+1]] if hi<254 else []
        put('PacketTen'+a,['Packet'],['open HHTrial']+
            [f'def p{j} : Packet := '+packet(tables[j]) for j in range(lo,hi)])
        raw = ['open HH8']
        au = ['open HHTrial']+opts
        check = ['open HH8']+opts
        chain = opts+[f'theorem part{a} : HH9.Shared.Prefix {lo} p{lo} fr{lo} {end} p{end} fr{end} := by',
                      f'  intro i h L s{lo}']
        for j in range(lo,hi):
            row = rows[j]
            raw += [f'def fr{j} : Frame := '+frame(row['frame'])]
            raw += [f'def {k}{j} : {ty} := '+fn(row[key]) for key,k,ty,fn in fields if key in row]
            au += [f'theorem au{j} : HH9.audit p{j} = true := by decide +kernel',
                   f'theorem an{j} : anOK p{j}.y.u p{j}.e.an p{j}.r.an p{j}.D = true := by decide +kernel']
            check += [f'theorem jac{j} : jOK p{j} jj{j} (nearN p{j}) = true := by decide +kernel',
                      f'theorem bx{j} : HH9.boxOK p{j} = true := by decide +kernel']
            if j<253:
                args = ' '.join(k+str(j) for _,k,_,_ in fields)
                au += [f'theorem ln{j} : HH8.linkOK p{j} p{j+1} = true := by decide +kernel',
                       f'theorem side{j} : HHTransit.valid {j} p{j} = true := by decide +kernel']
                check += [f'theorem ctl{j} : HH9.control 0 {j} false fr{j} fr{j+1} {args} = true := by decide +kernel']
                chain += [f'  have s{j+1} := HH9.Shared.carry s{j} au{j} an{j} bx{j} jac{j} ctl{j} ln{j} side{j}']
        put('FrameTen'+a,['Polys8','Wrap8'],raw)
        put('RunTen'+a,['Audit9','AnTrial','LocalCore8','PacketTen'+a]+['PacketTen'+x for x in nexts],au)
        put('TestTen'+a,['JCode8','Box9','End9','FrameTen'+a,'PacketTen'+a]+['FrameTen'+x for x in nexts],check)
        put('ChainTen'+a,['RunTen'+a,'TestTen'+a,'SharedFlight9'],chain+[f'  exact s{end}'])
    s = ['theorem prefixAll : HH9.Shared.Prefix 0 p0 fr0 253 p253 fr253 := by',
         '  intro i h L q0']
    s += [f'  have q{min(16*d+16,253)} := part{a} q{16*d}' for d,a in enumerate(letters)]
    put('PrefixTen',['ChainTen'+a for a in letters],s+['  exact q253'],post=['#print axioms HH10.prefixAll'])

w,maps,radii = b['bundle'](21,ids)
print('scales in hundredths',radii,flush=True)
X = [[x*Q(y,100) for x,y in zip(row,radii,strict=True)] for row in b['launch'](21)]
put('CommonTen',['Wrap8'],['open HH8','def X : T3 := '+m(X)])
tables = list(source['trajectory'](21))
data,_ = runpy.run_path(str(old/'num/gen9.py'))['produce'](centers,21)
if len(data)!=254 or len(tables)!=254: raise ValueError('length')
O = g['mat'](lambda i,k:int(i==k)*g['G'])
rows = []
for z in data[:-1]:
    row,O = advance(w,O,z)
    rows.append(row)
    w = row['next']
rows.append(dict(frame=w,J=data[-1]['J'],F=data[-1]['F']))
arrivals(tables[-1],w,O,data[-1],maps)
blocks(tables,rows)


````

### `launch10.py`

````python
<!-- R10 launch10.py 2853 c47b7795cddac47212580003ca73d1d31f94079455499a99ccd8f0b8a30a5b48 -->
"""Generate the Lean proofs embedding nine original strips in one launch.

Only the indices are taken as inputs. Lean reads the actual rational matrix
entries, grid centers and frame from the formal problem and data modules.
Run with python3 -I launch10.py.
"""

from pathlib import Path


SOURCES = (20, 21, 22, 23, 24, 25, 0, 1, 2)
COMMON = """import CommonTen
import PacketTenA
import FrameTenA
import SharedFlight9

/-!
# Initial enclosure of the common flight

Check the time-zero packet at center 21, then charge the sum of the
three absolute coefficient errors in each state coordinate to the
initial residual. These two bounds are shared by all nine strips.
-/
namespace HH10
open HH8
set_option maxHeartbeats 6000000

theorem seedOK : HH9.Launch.startOK 21 p0 fr0 = true := by
  decide +kernel

theorem rounded : ∀ k, (∑ j, |(X - liftV fr0.V) k j|) ≤ vec HH8.Ends.three k := by
  intro k
  simp only [Matrix.sub_apply]
  fin_cases k <;>
    norm_num [X, fr0, liftV, vec, HH8.Ends.three, Fin.sum_univ_succ,
      HH8.A, abs_of_pos, abs_of_neg]

end HH10
#print axioms HH10.seedOK
#print axioms HH10.rounded
"""


def strip(i):
    nat = ", ".join(f"show ({k}:ℤ).toNat = {k} from rfl" for k in dict.fromkeys((i, 21)))
    return f"""import SeedTen
import DataTen{i}

/-! The translated and rescaled coordinates of strip {i} in the common flight. -/
namespace HH10.S{i}
open HH26 HH9.Launch HHLink
open scoped Matrix
set_option maxHeartbeats 6000000

private theorem source_shift : pack (center {i}) - pack (center 21) = X *ᵥ h := by
  funext k
  simp only [Matrix.mulVec, dotProduct]
  fin_cases k <;>
    norm_num [pack, center, trial, {nat},
      grid, val, HH26.S, X, h, Fin.sum_univ_succ]

private theorem source_linear : exactMap {i} = X * L := by
  apply Matrix.ext
  intro k j
  simp only [Matrix.mul_apply]
  fin_cases k <;> fin_cases j <;>
    norm_num [exactMap, raw, α, β, γ, show ({i}:ℤ).toNat = {i} from rfl,
      tilts, M, N, H, HH26.row, val, B, HH26.S, X, L, Fin.sum_univ_succ]

private theorem source_domain : ∀ j, |h j| + ∑ k, |L j k| ≤ 1 := by
  intro j
  fin_cases j <;>
    norm_num [h, L, Fin.sum_univ_succ, abs_of_pos, abs_of_neg]

theorem start : HH9.Shared.InTube {i} h L 0 p0 fr0 :=
  HH9.Shared.seed_strip (base := 21) (X := X) (by norm_num [Valid])
    seedOK rounded source_shift source_linear source_domain

end HH10.S{i}
#print axioms HH10.S{i}.start
"""


def generate(folder):
    folder.mkdir(parents=True, exist_ok=True)
    files = {"SeedTen": COMMON, **{f"SeedTen{i}": strip(i) for i in SOURCES}}
    for name, body in files.items():
        path = folder / f"{name}.lean"
        if not path.is_file() or path.read_text(encoding="utf-8") != body:
            path.write_text(body, encoding="utf-8")


if __name__ == "__main__":
    generate(Path(__file__).resolve().parent / "formal")

````

### `arrival10.py`

````python
<!-- R10 arrival10.py 1754 2728710b1f3d9d8940579de5fd39b30edcb287044fd3674bfcf711fcb3876d0f -->
"""Generate the exact terminal checks for nine phases of packet 253.

Run with python3 -I arrival10.py. No numerical inputs are read by this
script. Each theorem checks the corresponding data inside Lean.
"""

from pathlib import Path


SOURCES = (20, 21, 22, 23, 24, 25, 0, 1, 2)


def strip(i):
    j = (i + 1) % 26
    return f"""import ArrivalTenCore
import PacketTenP
import DataTen{i}

/-! Checked time bracket, signed position and velocity for {i} → {j}. -/
namespace HH10.S{i}
open HH8 HHTrial HHHit HHLink HHSection HH26 Set
set_option maxHeartbeats 6000000
set_option maxRecDepth 20000

theorem arrival_checked : EndCheck.check {i} 253 p253 posN speedN = true := by
  decide +kernel

theorem band : Icc (T {i} - eta) (T {i} + eta) ⊆ Icc (time 253) (time (253+1)) :=
  EndCheck.band arrival_checked

theorem riseP : rising p253 := (EndCheck.arrival_parts arrival_checked).2.2.1

theorem pos : ∀ k, |p253.ref (T {i} - time 253) k - pack (center {j}) k - Δ k| ≤ 1/10^16 :=
  EndCheck.position arrival_checked {j}

theorem speed : ∀ s ∈ Icc (T {i} - eta) (T {i} + eta), ∀ k,
    |p253.vel (s-time 253) k - v k| ≤ vtol k :=
  fun _ hs k => EndCheck.speedTrial arrival_checked k hs

end HH10.S{i}
#print axioms HH10.S{i}.arrival_checked
#print axioms HH10.S{i}.band
#print axioms HH10.S{i}.riseP
#print axioms HH10.S{i}.pos
#print axioms HH10.S{i}.speed
"""


def generate(folder):
    folder.mkdir(parents=True, exist_ok=True)
    for i in SOURCES:
        path = folder / f"ArrivalTen{i}.lean"
        body = strip(i)
        if not path.is_file() or path.read_text(encoding="utf-8") != body:
            path.write_text(body, encoding="utf-8")


if __name__ == "__main__":
    generate(Path(__file__).resolve().parent / "formal")

````

### `rows10.py`

````python
<!-- R10 rows10.py 3784 14180bdf4c62d3ed286114266ee0c9e80e092d612b7928ef9ad4c09ed9abc714 -->
"""Generate Lean terminal checks for the nine strips sharing the trial at 21.

All real data are read by Lean from the DataTen modules. The same translated
reference and affine launch appear in both the voltage and projection tests.
Run with python3 -I rows10.py.
"""

from pathlib import Path


SOURCES = (20, 21, 22, 23, 24, 25, 0, 1, 2)


def strip(i):
    return f"""import DataTen{i}
import SharedHit9
import SharedRows9

/-! Nominal voltage, timing and three signed target bounds for {i} → {(i+1)%26}. -/
namespace HH10.S{i}
open HH8 HH26 HH26.Gram HH9 HH9.Shared HHLink
open scoped Matrix

private theorem cons2 {{α : Type}} {{m : ℕ}} (x : α) (v : Fin (m+2) → α) :
    Matrix.vecCons x v 2 = v 1 := rfl
private theorem cons3 {{α : Type}} {{m : ℕ}} (x : α) (v : Fin (m+3) → α) :
    Matrix.vecCons x v 3 = v 2 := rfl

set_option maxHeartbeats 16000000

theorem voltage_bound : nominal w h L Δ ≤ 23341/10^13 := by
  simp only [nominal, Matrix.mul_apply, Matrix.mulVec, dotProduct, Fin.sum_univ_succ,
    liftV, vec, Matrix.of_apply]
  norm_num [h, L, Δ, posN, Pi.sub_apply, pack, center, w, HH8.A, cons2, cons3,
    abs_of_pos, abs_of_neg]

theorem small : nominal w h L Δ ≤ 49/10^10 :=
  voltage_bound.trans (by norm_num)

theorem up : 0 < v 0 := by norm_num [v, HH9.speed, speedN]

theorem tight : nominal w h L Δ + 2*vtol 0*(5/10^9) < (2/10^9)*v 0 := by
  exact (add_le_add_left voltage_bound _).trans_lt (by norm_num [v, HH9.speed, speedN, vtol])

theorem caps (k : Fin 3) :
    cost w h L Δ (Signed.Hrow v k) k < cap k := by
  have c0 : (0 : Fin 3).castSucc = 0 := rfl
  have c1 : (1 : Fin 3).castSucc = 1 := rfl
  have c2 : (2 : Fin 3).castSucc = 2 := rfl
  simp only [cost, Pi.sub_apply, Pi.smul_apply, smul_eq_mul, Pi.add_apply,
    Matrix.vecMul, Matrix.mul_apply, Matrix.mulVec, dotProduct, Fin.sum_univ_succ,
    liftV, mat, vec, Matrix.of_apply]
  fin_cases k <;>
    norm_num [Signed.Hrow, Signed.extended, allowance, vtol, v, HH9.speed, speedN, h, L,
      Δ, posN, Pi.sub_apply, pack, center, show ({(i+1)%26} : ℤ).toNat = {(i+1)%26} from rfl, trial, grid, w,
      c0, c1, c2, HH8.S, HH8.A, cons2, cons3, params, determinant, HH26.cross,
      HH26.dot, M, N, H, HH26.row, val, HH26.S, B, aim, cap, Pi.single_apply,
      show (2 : Fin 3) ≠ 0 by decide, abs_of_pos, abs_of_neg]

theorem ok (k : Fin 3) : cap k ≤ limit k := by
  fin_cases k <;> norm_num [cap, limit, cons2]

end HH10.S{i}
#print axioms HH10.S{i}.small
#print axioms HH10.S{i}.up
#print axioms HH10.S{i}.tight
#print axioms HH10.S{i}.caps
#print axioms HH10.S{i}.ok
"""


def timing(i):
    return f"""import FlightTen{i}
import TimingTen

/-! The actual first-return time in strip {i} is within 1845 fs of T {i}. -/
namespace HH10.S{i}
open HH8 HH26 HH9.Shared

theorem timing : ∀ x ∈ patch {i}, |HH26.clock x - T {i}| < 1845/10^12 := by
  refine refinedTime (prefixAll start) au253 an253 bx253 jac253 control_checked
    band riseP pos speed small up tight ?_
  exact (add_le_add_left voltage_bound _).trans_lt
    (by norm_num [allowance, vtol, v, HH9.speed, speedN])

theorem precise : HH9.Result {i} {(i+1)%26} cap 1845 := by
  refine ⟨certificate.edge, certificate.sharp, ?_⟩
  intro x hx
  exact (timing x hx).trans_eq (by norm_num)

end HH10.S{i}
#print axioms HH10.S{i}.timing
#print axioms HH10.S{i}.precise
"""


def generate(folder):
    folder.mkdir(parents=True, exist_ok=True)
    for i in SOURCES:
        for name, body in (("RowsTen", strip(i)), ("TimingTen", timing(i))):
            path = folder / f"{name}{i}.lean"
            if not path.is_file() or path.read_text(encoding="utf-8") != body:
                path.write_text(body, encoding="utf-8")


if __name__ == "__main__":
    generate(Path(__file__).resolve().parent / "formal")

````

### `check10.py`

````python
<!-- R10 check10.py 3864 5fbb9ce5adb6fcb0560fc2f0d112aa2197411cbf16946e21951cb42a1b1cc1bf -->
"""Recreate, validate, compile and replay a Round 10 source tree.
From the pinned Mathlib directory run
  lake env python3 -I /path/to/round10/check10.py /path/to/r9 /path/to/work
The work directory must be new unless --resume is specified.
Use --stage-only to regenerate and compare without Lean. With --all,
kernel replay includes earlier rounds too. No downloaded oleans needed
except Mathlib, Lean and their dependencies.
"""
import argparse, hashlib, os, re, shutil, subprocess, sys
from pathlib import Path
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument('old',type=Path)
ap.add_argument('work',type=Path)
ap.add_argument('--resume',action='store_true')
ap.add_argument('--stage-only',action='store_true')
ap.add_argument('--all',action='store_true')
args = ap.parse_args()
old = args.old.resolve()
work = args.work.resolve()
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def match(p,expected):
    if sha(p)!=expected: raise ValueError('hash mismatch for '+str(p))
def manifest(p):
    pairs = [line.split() for line in p.read_text().splitlines()]
    names = {}
    for value,name in pairs:
        if not re.fullmatch(r'(?:formal/\w+\.lean|num/\w+\.json)',name) or name in names:
            raise ValueError(name)
        names[name] = value
    return names
def run(script,*args):
    subprocess.run([sys.executable,'-I',script,*args],check=True)

match(old/'proofs.sha256','0ac2eed50671f6163d6aa1190ab89073860112f7f08e155ac53579ff7db73eee')
match(old/'check.py','c5ed4a8def672c0181525e2947cecb88b0548300c4b3a946c0f7ca7f33db7bc0')
previous = manifest(old/'proofs.sha256')
current = manifest(here/'ten.sha256')
if current.keys() & previous.keys(): raise ValueError('duplicate module')
for name,val in previous.items(): match(old/name,val)
work.mkdir(exist_ok=args.resume)
formal = work/'formal'
formal.mkdir(exist_ok=args.resume)
def stage(src,name,value):
    match(src,value)
    dst = work/name
    if not dst.exists(): shutil.copyfile(src,dst)
    match(dst,value)
for name,val in previous.items():
    if name.endswith('.lean'): stage(old/name,name,val)
with TemporaryDirectory() as temp:
    path = Path(temp)
    for script in ('generate10','launch10','arrival10','rows10'):
        fn = script+'.py'
        shutil.copyfile(here/fn,path/fn)
        run(path/fn,*([old] if script=='generate10' else []))
    generated = {str(p.relative_to(path)) for p in (path/'formal').glob('*.lean')}
    if not generated <= current.keys(): raise ValueError('unexpected generated file')
    for name,val in current.items():
        if (here/name).exists(): match(here/name,val)
        stage((path if name in generated else here)/name,name,val)
wanted = {Path(x).stem for x in list(previous)+list(current) if x.endswith('.lean')}
if {p.stem for p in formal.glob('*.lean')}!=wanted: raise ValueError('module set')
print('PASS',len(generated),'regenerated,',len(current),'new,',len(wanted),'total modules',flush=True)
if args.stage_only: sys.exit(0)
shutil.copyfile(old/'check.py',work/'check.py')
run(work/'check.py','--compile-only',*(['--resume'] if args.resume else []))
os.environ['LEAN_PATH'] = os.pathsep.join([str(formal),os.environ['LEAN_PATH']])
os.environ['LEAN_NUM_THREADS'] = '1'
os.environ.setdefault('MIMALLOC_PURGE_DELAY','1')
names = sorted(wanted if args.all else {Path(x).stem for x in current})
for j in range(0,len(names),4):
    group = names[j:j+4]
    r = subprocess.run(['leanchecker','-v',*group],cwd=formal,stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT,text=True,check=True)
    print(r.stdout,end='',flush=True)
    if set(re.findall(r'^replaying (\w+)$',r.stdout,re.M))!=set(group):
        raise ValueError('missing replay '+str(group))
print('PASS kernel replay of',len(names),'modules')

````

### `num/audit10.py`

````python
<!-- R10 num/audit10.py 11880 7c2814c11f9cf6645488b9f490886c7b873367b3aec3cfc91aae00cf95379b03 -->
"""Arithmetic replay from the emitted Lean data, using only the standard library.

Run python3 -I num/audit10.py ../r9 formal inside the Round 10 kit. The first
argument is the reconstructed Round 9 kit. This reuses its independent scalar,
Jacobian and control checkers. It never calls the trajectory or frame generators.
Lean supplies the analytic implications, including existence and first return.
"""
import ast
from fractions import Fraction as Q
from math import ceil
from pathlib import Path
import re
import runpy
import sys

if len(sys.argv) != 3:
    raise SystemExit(__doc__)
old, folder = map(Path, sys.argv[1:])
c = runpy.run_path(str(old/'numeric/centers.py'))
deps = {s: c[s] for s in 'names S norm velocity prime residuals'.split()}
scalar = runpy.run_path(str(old/'num/scalar9.py'), init_globals=deps)['packet']
jac = runpy.run_path(str(old/'num/checkj9.py'))['run']
d = runpy.run_path(str(old/'num/control9.py'))
require, shape, scale, norm, cost, dot, mm, sub, frame, step, at = (
    d[k] for k in 'require shape scale norm cost dot mm sub frame step evalpoly'.split())
I, U = range(4), range(3)
G = 2**118
eta = Q(500*(G//10**11), G)
vtol = d['v']
limit = [Q(1, 2), Q(1), Q(1)]
indices = [20, 21, 22, 23, 24, 25, 0, 1, 2]
tail = 'mm cc cp ww ee ex'.split()


def ppm(xs):
    return [ceil(x*10**6) for x in xs]


def literal(s):
    """Accept nested lists, integers, fractions and powers of ten only."""
    def read(x):
        if isinstance(x, ast.List):
            return [read(a) for a in x.elts]
        if isinstance(x, ast.Constant) and type(x.value) is int:
            return x.value
        if isinstance(x, ast.UnaryOp) and isinstance(x.op, ast.USub):
            return -read(x.operand)
        if isinstance(x, ast.BinOp):
            a, b = read(x.left), read(x.right)
            if isinstance(x.op, ast.Div):
                return Q(a, b)
            if isinstance(x.op, ast.Pow) and a == 10 and type(b) is int and 0 <= b <= 55:
                return 10**b
        raise ValueError('unexpected data syntax')

    s = s.removeprefix('Matrix.of ').replace('!', '').replace('⟨', '[').replace('⟩', ']')
    return read(ast.parse(s.replace('^', '**'), mode='eval').body)


def declarations(name, expected):
    out = {}
    for line in (folder/(name+'.lean')).read_text().splitlines():
        if not line.startswith('def '):
            continue
        key = line.split()[1]
        if key in expected:
            require(key not in out, 'duplicate '+key)
            out[key] = literal(line.split(' := ')[1])
    require(out.keys() == set(expected), 'missing data in '+name)
    return out


def schema(key, x):
    if key[:2] == 'fr':
        dims = ((4, 3), (4, 4), (4,), (4,))
        ok = len(x) == 4 and all(shape(y, s) for y, s in zip(x, dims))
    elif key[:2] in ('ff', 'jj'):
        ok = shape(x, (4, 4, None))
    else:
        ok = shape(x, (4, 4) if key[:2] in tail[:3] else (4,))
    require(ok, 'shape '+key)


def geometry():
    def rows(file):
        s = (old/'formal'/file).read_text()
        data = re.findall(r'\| (\d+) => [⟨(]([-0-9,]+)[⟩)]', s)
        require(len(data) == 26, 'chart count')
        return {int(j): list(map(int, q.split(','))) for j, q in data}
    trial, angles = rows('Vertices.lean'), rows('TiltChart.lean')
    require([trial[i] for i in range(26)] == c['tr'], 'vertex data')
    source = (old/'formal/Vertices.lean').read_text()
    chart = [list(map(int, re.findall(r'-?\d+', row)))
             for row in re.findall(r'^def [MNH] := row (.+)$', source, re.M)]
    require(chart == c['E3'], 'chart coefficients')
    B = G//10**11
    basis = [[Q(0)]*3]+[[Q(x*w//10**16, G) for x, w in zip(row, [B//12, B, B//12], strict=True)]
                        for row in chart]
    require(basis[1:] == d['basis'], 'chart rounding')
    grid = {i: [Q(x*G//10**24, G) for x in row] for i, row in trial.items()}
    center = {i: [Q(9, 2)]+row[:3] for i, row in grid.items()}
    phase = {i: 16*row[3]-253 for i, row in grid.items()}
    tilt = {i: scale(row, 10**12) for i, row in angles.items()}
    return center, phase, tilt, basis


def link(x, y):
    require(all(sum(x[k]) == y[k][0] for k in 'umnh'), 'packet link')


def load():
    raw, tables, scores, crossings = {}, [], [], []
    for n, letter in enumerate('ABCDEFGHIJKLMNOP'):
        span = range(16*n, min(16*n+16, 254))
        packets = declarations('PacketTen'+letter, ['p'+str(i) for i in span])
        keys = [s+str(i) for i in span for s in ['fr', 'jj', 'ff']+(tail if i < 253 else [])]
        raw.update(declarations('FrameTen'+letter, keys))
        for i in span:
            y, rates, exps, a, b, D = packets['p'+str(i)]
            require(shape(y, (4, None)) and shape(rates, (6, None)) and shape(exps, (6, None))
                    and a == b == [1]*4 and type(D) is int, 'packet shape')
            t = dict(zip(c['names'], y+rates+exps, strict=True))
            if i:
                link(tables[-1], t)
            else:
                require(scale([t[k][0] for k in 'umnh'], 2**220) == center[21], 'seed')
            near, score = scalar(t, D, i, i == 253)
            if near:
                crossings.append(i)
            tables.append(t)
            scores.append(score)
    for key, value in raw.items():
        schema(key, value)
    val, name, idx = max(scores)
    print('PASS 254 reference windows, 253 links, 4064 scalar residuals, near steps', crossings)
    print('Peak scalar budget ppm rounded up', ceil(val*10**6), name, 'window', idx)
    jac(21, tables, [{'J': raw['jj'+str(i)]} for i in range(254)])
    return raw, tables


def embed(i, h, L):
    require(all(dot(X[k], h) == center[i][k]-center[21][k] for k in I), 'source shift')
    require(mm(X, L) == mm(basis, [tilt[i], [0, 1, 0], [0, 0, 1]]), 'source matrix')
    width = [abs(h[k])+norm(L[k]) for k in U]
    require(max(width) <= 1, 'parameter cube')
    return max(width)


def reference(p, phase, pos, speed):
    require(Q(49, 10**10) < eta <= Q(5, 10**9), 'clock band')
    require(0 < phase-16*eta < phase+16*eta < 1, 'final phase')
    for i, key in enumerate('umnh'):
        x = scale(p[key], 2**220)
        vel = [16*k*z for k, z in enumerate(x) if k]
        acc = [16*k*z for k, z in enumerate(vel) if k]
        require(abs(at(x, phase)-pos[i]) <= Q(1, 10**20), 'nominal position')
        # Mean-value bound on velocity over the whole band.
        require(abs(at(vel, phase)-speed[i])+eta*norm(acc) <= vtol[i], 'band velocity')
        if i == 0:
            require(speed[0] > 0 and vel[0]-norm(vel[1:]) >= Q(9, 8), 'rising')


def project(data, h, L, pos, speed, j, cap):
    V, D, R, r = frame(data, 254)
    # Invert with the time direction as fourth column. Each of the
    # first three inverse rows annihilates that same time direction.
    P = [basis[k]+[speed[k]] for k in I]
    H = d['inverse'](P)
    require(mm(H, P) == d['unit'], 'inverse')
    Y = mm(V, L)
    shift = [pos[k]-center[j][k]+dot(V[k], h) for k in I]
    voltage = abs(shift[0])+norm(Y[0])+R[0]+Q(1, 10**16)
    require(voltage <= Q(24, 10**10), 'nominal voltage')
    clock = (voltage+2*vtol[0]*Q(5, 10**9))/speed[0]
    require(0 < clock < Q(2, 10**9), 'tight clock')
    allowance = [Q(1, 10**16)+2*w*Q(2, 10**9) for w in vtol]
    rows = mm(H[:3], Y)
    rows[0][0] -= Q(3, 2)
    bounds = []
    for k in U:
        delta = [H[k][l]-10**12*D[k][l] for l in I]
        bounds.append(norm(rows[k])+abs(dot(H[k], shift))+cost(H[k], allowance)
                      + cost(delta, R)+10**12*r[k])
        require(bounds[k] < cap[k] <= limit[k], 'coordinate '+str(k))
    return bounds, clock, H


def self_loop(cap, H):
    gap = [center[1][k]-center[0][k] for k in I]
    shift = [abs(dot(H[k], gap)) for k in U]
    require(all(shift[k] < Q([23694, 47304, 1][k], 10**6) for k in U), 'translation')
    require(all(cap[k] <= Q([470, 950, 999][k], 1000) for k in U), 'translation premise')
    margin = [limit[k]-cap[k]-shift[k] for k in U]
    require(min(margin) > 0, 'self-loop')
    print('0 to 0 translation ppm up', ppm(shift), 'remaining margin ppm down',
          [x*10**6//1 for x in margin])


def reject(reason, fn, *args):
    try:
        fn(*args)
    except ArithmeticError as exc:
        require(str(exc) == reason, 'unexpected failure '+str(exc))
    else:
        raise ArithmeticError('negative control accepted for '+reason)


def negatives(data, tables, h, L, pos, speed, cap):
    bad = tables[1] | {'u': tables[1]['u'][:]}
    bad['u'][0] += 1
    reject('packet link', link, tables[0], bad)
    for n, row, k, delta, reason in [
        (0, data['ff0'][0][0], 1, 10**15, 'matrix ODE'),
        (144, data['fr145'][0][0], 0, 10**21, 'signed propagation'),
        (253, data['mm253'][0], 0, 10**9, 'end tick'),
        (253, data['ww253'], 0, -1, 'trial tube')
    ]:
        row[k] += delta
        try:
            reject(reason, step, data, n, 254, phase[0])
        finally:
            row[k] -= delta
    reject('source shift', embed, 0, [0]*3, L)
    reject('source matrix', embed, 0, h, [[0]*3]+L[1:])
    reject('nominal position', reference, tables[-1], phase[0], center[1], speed)
    reject('band velocity', reference, tables[-1], phase[0], pos, [-v for v in speed])
    reject('nominal voltage', project, data, [0]*3, L, pos, speed, 1, cap)
    reject('coordinate 0', project, data, h, L, pos, speed, 1, [0]+cap[1:])
    reject('coordinate 0', project, data, h, L, pos, speed, 2, limit)
    print('PASS 12 negative controls including dropped shift and wrong target 0 to 2')


def main():
    raw, tables = load()
    V, D, R, r = frame(raw, 0)
    for k, row in enumerate(sub(X, V)):
        eps = Q(3, 10**30)
        require(norm(row) <= eps <= R[k] and norm(D[k])*eps <= r[k], 'launch frame')
    residuals = [step(raw, k, 254, 0) for k in range(253)]
    print('PASS launch rounding and 253 shared transfer steps')
    widths, bounds = [], []
    for i in indices:
        j = (i+1)%26
        file = 'DataTen'+str(i)
        source = (folder/(file+'.lean')).read_text().splitlines()
        require('def v : RV := HH9.speed speedN' in source and
                f'def Δ : RV := (fun k => (posN k : ℝ)/10^20) - HHLink.pack (HH26.center {j})'
                in source, 'speed and target offset')
        z = declarations(file, ['h', 'L', 'speedN', 'posN', 'cap', 'w']+tail)
        h, L, cap = z['h'], z['L'], z['cap']
        require(len(cap) == 3 and shape(z['speedN'], (4,)) and shape(z['posN'], (4,)),
                'endpoint shape')
        widths.append(embed(i, h, L))
        pos, speed = scale(z['posN'], 10**20), scale(z['speedN'], 10**10)
        reference(tables[-1], phase[i], pos, speed)
        extra = {s+'253': z[s] for s in tail} | {'fr254': z['w']}
        for key, value in extra.items():
            schema(key, value)
        data = raw | extra
        residuals.append(step(data, 253, 254, phase[i]))
        loss, clock, H = project(data, h, L, pos, speed, j, cap)
        bounds.append(loss)
        print(i, 'to', j, 'error ppm up', ppm(loss), 'clock fs up', ceil(clock*10**12))
        if i == 0:
            self_loop(cap, H)
            direct, _, _ = project(data, h, L, pos, speed, 0, limit)
            bounds.append(direct)
            print('0 to 0 direct error ppm up', ppm(direct))
            negatives(data, tables, h, L, pos, speed, cap)
    print('PASS 4064 distinct matrix residuals, maximum times 10^36', max(residuals)*10**36)
    print('PASS 9 source embeddings, maximum parameter magnitude ppm up', ceil(max(widths)*10**6))
    print('PASS 9 terminal transfers and 10 target checks, peak error ppm up',
          ppm(map(max, zip(*bounds))))


center, phase, tilt, basis = geometry()
X = declarations('CommonTen', ['X'])['X']
require(len(X) == 4 and all(len(row) == 3 for row in X), 'launch shape')
if __name__ == '__main__':
    main()

````

### `num/audit10.log`

````text
<!-- R10 num/audit10.log 1815 361c6b2c95bc623046d9fe403ffa86dc4a918741a9ed1036f51b134361831cf1 -->
PASS 254 reference windows, 253 links, 4064 scalar residuals, near steps [78, 141]
Peak scalar budget ppm rounded up 292 ebh window 151
source 21 PASS 4064 Jacobian residuals on 254 steps, 39 near the removable point
Reference voltage crosses 10 mV on step(s) [78, 141]
row 0 max digit ratio <= 45683 /10^6 at step 251 max fraction of Jacobian tolerance <= 125 /10^6 at step 125
row 1 max digit ratio <= 632583 /10^6 at step 196 max fraction of Jacobian tolerance <= 124 /10^6 at step 79
row 2 max digit ratio <= 825209 /10^6 at step 71 max fraction of Jacobian tolerance <= 143 /10^6 at step 137
row 3 max digit ratio <= 380596 /10^6 at step 193 max fraction of Jacobian tolerance <= 125 /10^6 at step 193
PASS four signed coefficient mutations rejected
PASS launch rounding and 253 shared transfer steps
20 to 21 error ppm up [469628, 304581, 6570] clock fs up 1845
21 to 22 error ppm up [469289, 304554, 6568] clock fs up 1845
22 to 23 error ppm up [469316, 304556, 6568] clock fs up 1845
23 to 24 error ppm up [469335, 304557, 6568] clock fs up 1845
24 to 25 error ppm up [469340, 304558, 6568] clock fs up 1845
25 to 0 error ppm up [469342, 304558, 6568] clock fs up 1845
0 to 1 error ppm up [469342, 304558, 6568] clock fs up 1845
0 to 0 translation ppm up [23694, 47304, 1] remaining margin ppm down [6964, 648138, 993431]
0 to 0 direct error ppm up [493036, 351861, 6568]
PASS 12 negative controls including dropped shift and wrong target 0 to 2
1 to 2 error ppm up [469342, 304558, 6568] clock fs up 1845
2 to 3 error ppm up [469314, 304555, 6568] clock fs up 1845
PASS 4064 distinct matrix residuals, maximum times 10^36 33181899225234080161541782
PASS 9 source embeddings, maximum parameter magnitude ppm up 999962
PASS 9 terminal transfers and 10 target checks, peak error ppm up [493036, 351861, 6570]

````

### `pilot/README.md`

````markdown
<!-- R10 pilot/README.md 3470 a0cb2eea58951e31841ae91c7429e2ad5f94208c5360496703590e4bda79d2a9 -->
# Optional planning experiment for the fourteen open successors

The Round 10 proof uses the original full packets. The files here test a
smaller witness for future flights. No new crossing is counted here.

Run from the Round 10 kit with a reconstructed Round 9 kit at `../r9`.

```sh
python3 -I pilot/short10.py ../r9 formal
python3 -I pilot/emit10.py ../r9 formal trial-short 3
python3 -I pilot/emit10.py ../r9 formal --baseline trial-full 3
```

The first command reproduces `short10.log`. Source 21 uses the actual Lean
data as a control. For the fourteen open successors the script generates
degree-36 reference polynomials with Round 9's `centers.py` and computes
the Jacobian proposals from these full polynomials. For a proposed degree
$k$ on a nonterminal window it keeps state coefficients through $k-1$
and sums the rest into coefficient $k$. This preserves both state endpoints
exactly. The twelve auxiliary arrays can simply end at $k$. Each accepted
packet passes the Round 9 direct scalar and Jacobian residual tests, including
the near branch. Terminal packets retain degree 36.

The new packet parameter is $D=10^{36}$ on ordinary steps, with $10^{38}$
on the terminal step. In `Box9.lean`, `HH9.boxOK` and `HH9.box_sound` use
the inclusive lower bound $10^{36}$. In `JBound9.lean`, `HH9.resid9` and
`HH9.jac_approx` use this same hypothesis for the existing field and Jacobian
error budgets. `HH9.transport` consumes these results without a fixed degree.
The analytic lemmas therefore need no change. The full-degree Jacobian,
matrix response and transfer data can be retained provided all checks pass
on the new scalar packets.

The log counts coefficients across all sixteen polynomials. The character
count charges decimal digits, signs and one separator per integer. Neither
measure includes the surrounding Lean declarations or the matrix files.
These measurements do not predict wall-clock savings.

The other commands create separate, previously nonexistent directories of
candidate Lean source files. Pass one or more distinct source indices from
3–6 and 10–19. The generator reads `InitialX7.lean` and `Rows7X.lean` from
the Round 9 kit as templates. The shortened variant changes only `SetX*`
relative to the full-degree comparison. Build each directory separately
using the pinned Round 9 environment, with that directory ahead of the
Round 9 modules on the Lean search path. For source 3 the top module is
`FlightX3`, with the statement `HH9.S3.crossing`. The two directories use
the same module names, so keep their build products separate.

Only kernel checking of the generated declarations can establish these
candidate crossings. In particular the Python pilot alone does not check
packed Lean arithmetic, completed transports, terminal projections or
graph composition. Compare `SetX*`, `RunX*` and `TestX*` compile times
with identical flags and concurrency before estimating any speedup.

For a small, reproducible Lean test, run the following from this kit with
the Lean toolchain on PATH, Mathlib in LEAN_PATH and all Round 9 modules
already compiled in the indicated directory.

```sh
python3 -I pilot/compare10.py ../r9 trial-short trial-full
```

It checks the launch and first block of 16 steps of source 3 in each
representation. It also compiles the next block's data for the boundary
link. The reported child CPU times are machine- and load-dependent. This
partial test supplies no estimate for the entire trajectory.

````

### `pilot/short10.py`

````python
<!-- R10 pilot/short10.py 4174 ec81772b2a96a35b5e96c1e6a8c7f625cab9bd2edf49d87125d9ccecb5c4bbef -->
"""Planning only. Can a shorter scalar certificate pass the same arithmetic tests?

Run python3 -I pilot/short10.py ../r9 formal. Uses the Round 10 packets for 21
and separate proposals for each of the remaining fourteen sources. No
Lean inputs are modified. The counts measure emitted coefficients and decimal
text only, with no timing prediction or claim of additional Lean proofs.
"""
from collections import Counter
from pathlib import Path
import runpy
import sys

old, folder = map(Path, sys.argv[1:])
audit = runpy.run_path(str(Path(__file__).resolve().parents[1]/'num/audit10.py'))
c, scalar, link, decl, need = (audit[k] for k in ('c', 'scalar', 'link', 'declarations', 'require'))
jac = runpy.run_path(str(old/'num/checkj9.py'))
gen = runpy.run_path(str(old/'num/gen9.py'))
D, S = 10**36, 2**220
missing = [*range(3, 7), *range(10, 20)]


def packets(i):
    if i == 21:
        for n, letter in enumerate('ABCDEFGHIJKLMNOP'):
            span = range(16*n, min(16*n+16, 254))
            pkts = decl('PacketTen'+letter, ['p'+str(j) for j in span])
            mats = decl('FrameTen'+letter, ['jj'+str(j) for j in span])
            for j in span:
                y, r, e, *_ = pkts['p'+str(j)]
                yield dict(zip(c['names'], y+r+e, strict=True)), mats['jj'+str(j)]
    else:
        for t in c['trajectory'](i):
            yield t, gen['reducej'](gen['jac'](t), gen['Jmax'])


def shorter(t, j, last):
    # Keep the terminal packet intact, including every nominal-time input.
    # Replace the kth state coefficient by the sum from k onward. At phase
    # one this preserves the exact endpoint. Rates and exponentials do not
    # have endpoint constraints and can simply be truncated.
    if last:
        return t, scalar(t, 10**38, j, True)[1]
    for k in range(1, 37):
        # Fast screening. The field defect at k-1 changes by 16*k times
        # the tail added to the state, since the right side uses no terms
        # of order k there. Check the full residuals on every survivor.
        if any(16*k*D*abs(sum(t[s][k+1:])) > 2*S for s in 'umnh'):
            continue
        z = {s: a[:k]+[sum(a[k:])] if s in 'umnh' else a[:k+1] for s, a in t.items()}
        try:
            score = scalar(z, D, j, False)[1]
        except ArithmeticError:
            continue
        return z, score
    raise ArithmeticError(('no order', j))


def cost(t):
    return Counter(terms=sum(map(len, t.values())),
                   chars=sum(len(str(x))+1 for a in t.values() for x in a))


def run(i):
    flight = list(packets(i))
    before, after, hist = Counter(), Counter(), Counter()
    scores, count, prev = [], 0, None
    for j, (t, J) in enumerate(flight):
        last = j == len(flight)-1
        z, score = shorter(t, j, last)
        need(all(z[k][0] == t[k][0] and sum(z[k]) == sum(t[k]) for k in 'umnh'), 'endpoints')
        if prev is not None:
            link(prev, z)
        prev = z
        scores.append(score)
        near = jac['check_box'](z, j)
        count += len(list(jac['probe'](z, {'J': J}, j, near)))
        before += cost(t)
        after += cost(z)
        hist[len(z['u'])-1] += 1
    need(count == len(flight)*16, 'Jacobian count')
    print('source', i, 'windows', len(flight), 'scalar and Jacobian checks each', count)
    print('degree counts', dict(sorted(hist.items())))
    print('peak scalar budget ppm up', audit['ppm']([max(scores)[0]])[0])
    for key in ('terms', 'chars'):
        print(key, before[key], 'to', after[key], 'savings basis points down',
              (before[key]-after[key])*10000//before[key], flush=True)
    return Counter(windows=len(flight), terms_old=before['terms'], terms_new=after['terms'],
                   chars_old=before['chars'], chars_new=after['chars'])


if __name__ == '__main__':
    run(21)
    total = sum((run(i) for i in missing), Counter())
    print('Remaining sources', len(missing), 'windows', total['windows'],
          'scalar and Jacobian checks each', total['windows']*16)
    for key in ('terms', 'chars'):
        b, a = total[key+'_old'], total[key+'_new']
        print('total', key, b, 'to', a, 'savings basis points down', (b-a)*10000//b)

````

### `pilot/short10.log`

````text
<!-- R10 pilot/short10.log 5235 5722ac5472998a7cc3bb9150d3111e76817985922f02f0e58ed48f9027ea0670 -->
source 21 windows 254 scalar and Jacobian checks each 4064
degree counts {18: 36, 19: 45, 20: 32, 21: 28, 22: 20, 23: 14, 24: 15, 25: 10, 26: 8, 27: 8, 28: 7, 29: 5, 30: 9, 31: 8, 32: 8, 36: 1}
peak scalar budget ppm up 986580
terms 150368 to 94912 savings basis points down 3688
chars 5293889 to 4511750 savings basis points down 1477
source 3 windows 254 scalar and Jacobian checks each 4064
degree counts {18: 36, 19: 45, 20: 32, 21: 28, 22: 20, 23: 14, 24: 15, 25: 10, 26: 8, 27: 8, 28: 7, 29: 5, 30: 9, 31: 8, 32: 8, 36: 1}
peak scalar budget ppm up 986578
terms 150368 to 94912 savings basis points down 3688
chars 5293889 to 4511749 savings basis points down 1477
source 4 windows 254 scalar and Jacobian checks each 4064
degree counts {18: 36, 19: 45, 20: 32, 21: 28, 22: 20, 23: 14, 24: 15, 25: 10, 26: 8, 27: 8, 28: 7, 29: 5, 30: 9, 31: 8, 32: 8, 36: 1}
peak scalar budget ppm up 986509
terms 150368 to 94912 savings basis points down 3688
chars 5293887 to 4511747 savings basis points down 1477
source 5 windows 254 scalar and Jacobian checks each 4064
degree counts {18: 36, 19: 45, 20: 32, 21: 28, 22: 20, 23: 14, 24: 15, 25: 10, 26: 8, 27: 8, 28: 7, 29: 5, 30: 9, 31: 8, 32: 8, 36: 1}
peak scalar budget ppm up 984235
terms 150368 to 94912 savings basis points down 3688
chars 5293900 to 4511756 savings basis points down 1477
source 6 windows 254 scalar and Jacobian checks each 4064
degree counts {18: 36, 19: 45, 20: 32, 21: 27, 22: 20, 23: 15, 24: 14, 25: 11, 26: 8, 27: 8, 28: 6, 29: 6, 30: 8, 31: 9, 32: 8, 36: 1}
peak scalar budget ppm up 965742
terms 150368 to 94992 savings basis points down 3682
chars 5294282 to 4514286 savings basis points down 1473
source 10 windows 255 scalar and Jacobian checks each 4080
degree counts {18: 36, 19: 45, 20: 33, 21: 27, 22: 20, 23: 14, 24: 15, 25: 10, 26: 10, 27: 6, 28: 7, 29: 7, 30: 7, 31: 9, 32: 8, 36: 1}
peak scalar budget ppm up 984289
terms 150960 to 95344 savings basis points down 3684
chars 5312614 to 4530628 savings basis points down 1471
source 11 windows 254 scalar and Jacobian checks each 4064
degree counts {18: 36, 19: 45, 20: 32, 21: 28, 22: 20, 23: 14, 24: 15, 25: 10, 26: 8, 27: 8, 28: 6, 29: 6, 30: 9, 31: 8, 32: 8, 36: 1}
peak scalar budget ppm up 993130
terms 150368 to 94928 savings basis points down 3686
chars 5294098 to 4512383 savings basis points down 1476
source 12 windows 254 scalar and Jacobian checks each 4064
degree counts {18: 36, 19: 45, 20: 32, 21: 28, 22: 20, 23: 14, 24: 15, 25: 10, 26: 8, 27: 8, 28: 7, 29: 5, 30: 9, 31: 8, 32: 8, 36: 1}
peak scalar budget ppm up 973006
terms 150368 to 94912 savings basis points down 3688
chars 5293965 to 4511820 savings basis points down 1477
source 13 windows 254 scalar and Jacobian checks each 4064
degree counts {18: 36, 19: 45, 20: 32, 21: 28, 22: 20, 23: 14, 24: 15, 25: 10, 26: 8, 27: 8, 28: 7, 29: 5, 30: 9, 31: 8, 32: 8, 36: 1}
peak scalar budget ppm up 982715
terms 150368 to 94912 savings basis points down 3688
chars 5293906 to 4511765 savings basis points down 1477
source 14 windows 254 scalar and Jacobian checks each 4064
degree counts {18: 36, 19: 45, 20: 32, 21: 28, 22: 20, 23: 14, 24: 15, 25: 10, 26: 8, 27: 8, 28: 7, 29: 5, 30: 9, 31: 8, 32: 8, 36: 1}
peak scalar budget ppm up 985482
terms 150368 to 94912 savings basis points down 3688
chars 5293882 to 4511738 savings basis points down 1477
source 15 windows 254 scalar and Jacobian checks each 4064
degree counts {18: 36, 19: 45, 20: 32, 21: 28, 22: 20, 23: 14, 24: 15, 25: 10, 26: 8, 27: 8, 28: 7, 29: 5, 30: 9, 31: 8, 32: 8, 36: 1}
peak scalar budget ppm up 986269
terms 150368 to 94912 savings basis points down 3688
chars 5293887 to 4511747 savings basis points down 1477
source 16 windows 254 scalar and Jacobian checks each 4064
degree counts {18: 36, 19: 45, 20: 32, 21: 28, 22: 20, 23: 14, 24: 15, 25: 10, 26: 8, 27: 8, 28: 7, 29: 5, 30: 9, 31: 8, 32: 8, 36: 1}
peak scalar budget ppm up 986492
terms 150368 to 94912 savings basis points down 3688
chars 5293888 to 4511746 savings basis points down 1477
source 17 windows 254 scalar and Jacobian checks each 4064
degree counts {18: 36, 19: 45, 20: 32, 21: 28, 22: 20, 23: 14, 24: 15, 25: 10, 26: 8, 27: 8, 28: 7, 29: 5, 30: 9, 31: 8, 32: 8, 36: 1}
peak scalar budget ppm up 986555
terms 150368 to 94912 savings basis points down 3688
chars 5293889 to 4511749 savings basis points down 1477
source 18 windows 254 scalar and Jacobian checks each 4064
degree counts {18: 36, 19: 45, 20: 32, 21: 28, 22: 20, 23: 14, 24: 15, 25: 10, 26: 8, 27: 8, 28: 7, 29: 5, 30: 9, 31: 8, 32: 8, 36: 1}
peak scalar budget ppm up 986573
terms 150368 to 94912 savings basis points down 3688
chars 5293890 to 4511749 savings basis points down 1477
source 19 windows 254 scalar and Jacobian checks each 4064
degree counts {18: 36, 19: 45, 20: 32, 21: 28, 22: 20, 23: 14, 24: 15, 25: 10, 26: 8, 27: 8, 28: 7, 29: 5, 30: 9, 31: 8, 32: 8, 36: 1}
peak scalar budget ppm up 986578
terms 150368 to 94912 savings basis points down 3688
chars 5293889 to 4511749 savings basis points down 1477
Remaining sources 14 windows 3557 scalar and Jacobian checks each 56912
total terms 2105744 to 1329296 savings basis points down 3687
total chars 74133866 to 63186612 savings basis points down 1476

````

### `pilot/emit10.py`

````python
<!-- R10 pilot/emit10.py 8326 d927cea9030b96b5e6cf9d1ca35f611b524041a6e4bd98082ea1dc988d9ec003 -->
"""Propose standalone Round 9 style Lean flights with shorter scalar packets.

    python3 -I pilot/emit10.py ../r9 formal NEW_DIRECTORY 3 4

Use --baseline before NEW_DIRECTORY for the full degree-36 comparison.
Inputs are the two kit directories used by short10.py. The output directory
must be new to keep existing witnesses intact. Check the resulting modules
with the pinned Lean toolchain and the Round 9 libraries. This script does
not run Lean or establish any new crossing.
"""
import argparse
from pathlib import Path
import re
import runpy
import sys

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('r9', type=Path)
parser.add_argument('formal', type=Path)
parser.add_argument('--baseline', action='store_true')
parser.add_argument('directory', type=Path)
parser.add_argument('sources', type=int, nargs='+')
args = parser.parse_args()
sys.argv[1:] = [str(args.r9), str(args.formal)]
pilot = runpy.run_path(str(Path(__file__).with_name('short10.py')))
c, gen, jac, need, audit = (pilot[k] for k in ('c', 'gen', 'jac', 'need', 'audit'))
d = audit['d']
fields = [('jj', 'J', 'PM'), ('ff', 'F', 'PM'), ('mm', 'M', 'IM'),
          ('cc', 'C', 'IM'), ('cp', 'Cp', 'IM'), ('ww', 'W', 'IV'),
          ('ee', 'E', 'IV'), ('ex', 'e', 'IV')]


def br(items):
    return '⟨'+','.join(items)+'⟩'


def vec(items):
    return '!['+','.join(items)+']'


def show(x, depth):
    if depth:
        return vec(show(y, depth-1) for y in x)
    return str(x).replace(' ', '')


def pack(t, exponent):
    rows = [show(t[k], 0) for k in c['names']]
    ones = '⟨1,1,1,1⟩'
    return br([br(rows[:4]), br(rows[4:10]), br(rows[10:]), ones, ones, '10^'+str(exponent)])


def frame(w):
    return [w[k] for k in ('V', 'D', 'R', 'r')]


def show_frame(w):
    return br(show(y, k) for y, k in zip(frame(w), (2, 2, 1, 1), strict=True))


def write(module, lines):
    with (args.directory/(module+'.lean')).open('x', encoding='utf-8') as f:
        f.write('\n'.join(lines)+'\n')


def bookends(i, length, rows, end, letter):
    # Reuse the two algebraic proofs, specialized to the new chart and final
    # frame. Derive strict caps and clock from the unrounded rational costs.
    suffix = str(i)+letter
    initial = (args.r9/'formal/InitialX7.lean').read_text().replace('7', str(i))
    write('InitialX'+str(i), initial.splitlines())
    data = {'fr0': frame(rows[0]['frame']), 'fr'+str(length): frame(rows[-1]['next'])}
    caps, _, clock = d['ends'](data, length, audit['tilt'][i], d['scale'](end['speedN'], 10**10))
    ppm = [x*10**6//1+1 for x in caps]
    radius = clock*10**12//1+1
    need(all(b <= a*10**6 for a, b in zip(audit['limit'], ppm, strict=True)), 'cap')
    proof = (args.r9/'formal/Rows7X.lean').read_text()
    proof = proof.replace('import Speed9', 'import Clock9\nimport SetX'+suffix)
    proof = proof.replace('RawX7S', 'RawX'+suffix).replace('HH9.S7', 'HH9.S'+str(i))
    proof = proof.replace('fr294', 'fr'+str(length))
    header = [f"def speedN : HH8.IV := {show(end['speedN'], 1)}",
              'def cap : V3 := '+vec(f'{x}/10^6' for x in ppm),
              'set_option maxRecDepth 20000', 'set_option maxHeartbeats 0',
              f'theorem arrival_checked : arrivalOK {i} {i+1} {length-1} p{length-1} '
              f'fr{length} speedN = true := by decide +kernel',
              f'theorem clock_checked : clockOK fr{length} speedN {radius} = true := by decide +kernel']
    proof, n = re.subn(r'^def cap : V3 := .+$', '\n'.join(header), proof, flags=re.M)
    need(n == 1, 'Rows7X template')
    write('Rows'+str(i)+'X', proof.splitlines())
    return f'Result {i} {i+1} cap {radius}'


def flight(i):
    # Generate all matrix inputs from the original unshortened tables.
    # No regeneration from a shortened table is needed or intended.
    tables = list(c['trajectory'](i))
    rows, end = gen['generate'](tables, i, c['tr'])
    length = len(rows)
    letters = 'ABCDEFGHIJKLMNOPQRSTUVWXYZ'[:(length+15)//16]
    result = bookends(i, length, rows, end, letters[-1])
    ns, close = f'namespace HH9.S{i}', f'end HH9.S{i}'
    options = ['set_option maxHeartbeats 0', 'set_option maxRecDepth 20000']
    proof = [f'import InitialX{i}']+[f'import ChainX{i}{a}' for a in letters]+[
        '', ns, f'theorem certificate : {result} := by', '  have h0 := initial']
    prev = None
    for n, a in enumerate(letters):
        lo, hi = 16*n, min(16*(n+1), length)
        last = hi == length
        tag = str(i)+a
        packets = ['import Packet', ns, 'open HHTrial']
        raw = ['import Polys8', 'import Wrap8', ns, 'open HH8']
        scalar = ['import Audit9', 'import AnTrial', 'import LocalCore8', 'import SetX'+tag]
        matrix = ['import JCode8', 'import Box9', 'import End9', 'import RawX'+tag, 'import SetX'+tag]
        chain = ['import RunX'+tag, 'import TestX'+tag]
        if last:
            chain += ['import Finish9', f'import Rows{i}X']
            proof.append(f'  exact block{a} h{lo}')
        else:
            scalar.append(f'import SetX{i}{letters[n+1]}')
            matrix.append(f'import RawX{i}{letters[n+1]}')
            chain.append('import Transport9')
            proof.append(f'  have h{hi} := block{a} h{lo}')
        scalar += [ns, 'open HHTrial']+options
        matrix += [ns, 'open HH8']+options
        goal = result if last else f'Active {i} {hi} p{hi} fr{hi}'
        chain += ['', ns, 'set_option maxHeartbeats 2000000', 'set_option maxRecDepth 20000', '',
                  f'theorem block{a} (h{lo} : Active {i} {lo} p{lo} fr{lo}) : {goal} := by']
        for j in range(lo, hi):
            terminal = j+1 == length
            z = tables[j] if args.baseline else pilot['shorter'](tables[j], j, terminal)[0]
            exponent = 38 if terminal or args.baseline else 36
            if prev is not None:
                pilot['link'](prev, z)
            prev = z
            row = rows[j]
            near = jac['check_box'](z, j)
            need(len(list(jac['probe'](z, row, j, near))) == 16, 'Jacobian')
            packets.append(f'def p{j} : Packet := {pack(z, exponent)}')
            raw.append(f"def fr{j} : Frame := {show_frame(row['frame'])}")
            for key, field, tp in fields:
                raw.append(f'def {key}{j} : {tp} := {show(row[field], 1 if tp=="IV" else 2)}')
            check = ' = true := by decide +kernel'
            scalar += [f'theorem au{j} : HH9.audit p{j}'+check,
                       f'theorem an{j} : anOK p{j}.y.u p{j}.e.an p{j}.r.an p{j}.D'+check]
            matrix += [f'theorem jac{j} : jOK p{j} jj{j} (nearN p{j})'+check,
                       f'theorem bx{j} : HH9.boxOK p{j}'+check,
                       f'theorem ctl{j} : HH9.control {i} {j} {str(terminal).lower()} fr{j} fr{j+1} '
                       +' '.join(key+str(j) for key, _, _ in fields)+check]
            terms = f'h{j} au{j} an{j} bx{j} jac{j} ctl{j}'
            if terminal:
                raw.append(f"def fr{length} : Frame := {show_frame(row['next'])}")
                chain.append('  exact HH9.finish (by norm_num [HH26.Valid]) '+terms
                             +' arrival_checked clock_checked terminalOK rows')
            else:
                scalar += [f'theorem ln{j} : HH8.linkOK p{j} p{j+1}'+check,
                           f'theorem side{j} : HHTransit.valid {j} p{j}'+check]
                chain.append(f'  have h{j+1} : Active {i} {j+1} p{j+1} fr{j+1} := '
                             f'HH9.carry {terms} ln{j} side{j}')
        if not last:
            chain.append(f'  exact h{hi}')
        for key, body in [('Set', packets), ('Raw', raw), ('Run', scalar), ('Test', matrix)]:
            write(key+'X'+tag, body+[close])
        write('ChainX'+tag, chain+[close, f'#print axioms HH9.S{i}.block{a}'])
    write('FlightX'+str(i), proof+['', f'theorem crossing : HH26.TiltedEdge {i} {i+1} := certificate.edge',
                                  close, f'#print axioms HH9.S{i}.certificate', f'#print axioms HH9.S{i}.crossing'])
    print('Proposed source', i, 'windows', length, 'goal', result, flush=True)


if __name__ == '__main__':
    need(set(args.sources) <= set(pilot['missing']) and len(set(args.sources)) == len(args.sources),
         'specify distinct remaining sources')
    args.directory.mkdir()
    for i in args.sources:
        flight(i)

````

### `pilot/compare10.py`

````python
<!-- R10 pilot/compare10.py 1333 3c252c694ab4c0bb5f6d877c0364796d5fc87d8bf44d001eee89e171f4488750 -->
"""Smoke-test both representations at the first 16 steps of source 3.
Run with the pinned Lean environment, an already compiled Round 9 kit
and the two *separate* directories generated in pilot/README.md.
"""
from pathlib import Path
import os, resource, subprocess, sys
old,short,full = (Path(p).resolve() for p in sys.argv[1:])
if len({old,short,full})!=3: raise ValueError('directories must be different')
def cpu():
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    return r.ru_utime+r.ru_stime
def record(path,m):
    env = dict(os.environ)
    env.update(LEAN_NUM_THREADS='1',MIMALLOC_PURGE_DELAY='1',
               LEAN_PATH=os.pathsep.join((str(path),str(old/'formal'),env['LEAN_PATH'])))
    t = cpu()
    subprocess.run(['lean','-j1','-s65536','-DElab.async=false','-DwarningAsError=true',
                    '-o',m+'.olean',m+'.lean'],cwd=path,env=env,check=True)
    dt = cpu()-t
    print('short' if path==short else 'full',m,round(dt,3),'CPU seconds',flush=True)
    return dt
totals = {full:0.,short:0.}
for i,m in enumerate(('SetX3A','SetX3B','RawX3A','RawX3B','RunX3A','TestX3A','ChainX3A','InitialX3')):
    for p in ((short,full) if i%2==0 else (full,short)):
        totals[p]+=record(p,m)
print('PASS first 16 windows only, CPU seconds full',round(totals[full],3),
      'short',round(totals[short],3))

````

### `ten.sha256`

````text
<!-- R10 ten.sha256 14381 0233c06e2594752661cfe2d57f11048fb360d3aeb3d298618d9c06a078123f8b -->
ad774f7cbc8e38a3f1d538c64f2a8b0032ab3d4cb2bc757063b5f74c9fa5246a  formal/ArrivalTen0.lean
832509fbf3342e2852cedd98b26a23cedccb0ca64b18d340ab04c272b7ab8c0e  formal/ArrivalTen1.lean
5bde73e51d24ebb35b16a016cb23ae1574a69abe819695e6844719585229e0bd  formal/ArrivalTen2.lean
5fb07462d284109e1e0dab07b311638b7349315bb105c33f65e9cf582568fcd3  formal/ArrivalTen20.lean
f537d75ff7e63612a8c58fbcff349993c102dd036c523cb183c5fbef796db6a3  formal/ArrivalTen21.lean
9c22402b1a856886f9bef424d49050c69f9df8001dd36825fa65cec34ac6ff1f  formal/ArrivalTen22.lean
10945b1250c815333d54084e82a8068322e5848fad4b2a05ce5c3d22bd8a69ab  formal/ArrivalTen23.lean
0d94f502afa3f4b710e83359166f72c20d6c73a2fb0638ecbe7ab228121be4cb  formal/ArrivalTen24.lean
a29bd45ad73777770d6786d5f0986f93199b37eb01fd4fa979da689259ece120  formal/ArrivalTen25.lean
2092bf1b52a94bbcceab26dd1db3a2a45fe46d45d00ca4155231a765d6a7c489  formal/ArrivalTenCore.lean
8107779c9918dc68c612f4d721cce55775fe7c39365107040e92d8020cd98395  formal/BundleTen.lean
a713ab5edf9336e0f8b083c1e0d017a4edce8ac18c1a9aee6ab454b0f184d653  formal/ChainTenA.lean
75ec169fb91689be354722e3a8ecaf4a033ec876fe643cfe5bad2ab55075c149  formal/ChainTenB.lean
a00208571430aaf089fc388488aba99b2fb8a4b89f0f0a69db4e04cc2ab8bac8  formal/ChainTenC.lean
65abf3ee29d2a71f80e9a61774c7a14beac2d703e3765e318b151b48df815ec0  formal/ChainTenD.lean
5812c0ec0c3b1f579660d69c16e6469f9d3889d8af26c375308c563b325e55f5  formal/ChainTenE.lean
32e1d5b647475a03fae883329eaf81008160ba421691b91a613596100b24c701  formal/ChainTenF.lean
db0b0c27c2833d9635f1a47a38f72e053e8af7008345d846040e3b7f30788d7b  formal/ChainTenG.lean
46b35acba86c45ac3501603dd334bf3eb3a3f6ac594d24ab5445789b56b9fe2d  formal/ChainTenH.lean
2d8d3838f2ea252f6dc3a370518ce933efc983fb8f5ec15280b94523f82adb8d  formal/ChainTenI.lean
23b515741a1aebb2fbd9a49f45400f2296219e590d6274585912ccb2d2cf16c0  formal/ChainTenJ.lean
d469358347e759e59d7f2742bfb21ce533c8c11ec1c9448657543165224b721b  formal/ChainTenK.lean
1c2b830e4642206c692be17b0bf62034b2bcd7d4995bb58ac8d0d7f760945d65  formal/ChainTenL.lean
b9134d3dd55973f58b87843a4352e6ef71318b04e35b5c1c4f9e168a5340ea33  formal/ChainTenM.lean
976483adee238ca44a9969f57c697db03c305d7aa41ec201ad63b65152742fa3  formal/ChainTenN.lean
0cd6885726a3eec878da5e56bebf3b374b690f1b44560faed95522e6419e2042  formal/ChainTenO.lean
8256dbf2282ce66256f0534d5c9ebe26bd4fa58be25bee5c90550e57b6521232  formal/ChainTenP.lean
d77f201d9c6ef30518b0efb55d902c10ec65cfa23568052aed61b4fc555246c3  formal/CommonTen.lean
f4f713fca5f296e41bb95f44d437056306b035d031f0850d7230dc7804e8a5ba  formal/CountTen.lean
c359c461816e1a3fd43b9854bf0640252f4419af88632065e2e643c75c3b8034  formal/CubeTen.lean
c48bae7a15b843b211b10000ac43afcdcfb43d75eb4242e93226f3cb893fd4d4  formal/CycleTen.lean
8eede205471887d5783291ca3cb9ce9dcef4bbdf55d59e60c7a352be7eace269  formal/DataTen0.lean
9990699c96dad3d59d8ec31f7f54aee92792f823d602312d2c9292b003d84336  formal/DataTen1.lean
a28b51dd97aa90342f073dbf10012211b065e975068b8f5746c93a02d453077f  formal/DataTen2.lean
0668afa83366598f57e7bfbcf4b0ef1dd965d96b61c2b4663f6f8bd5d8c988ed  formal/DataTen20.lean
e7bb28e28dd36a7ddd4d5417404099737054f817e67421bb31b2a596d318cfd5  formal/DataTen21.lean
7378abab1f48d7d2d88408451ff9e243f1a282b382e8e9d66b2cd59928afe2d9  formal/DataTen22.lean
607cbaf7aec6b0a12374667c603db95faf66c1f8052a807428d2f986bf98b5dd  formal/DataTen23.lean
fb869cbea16fe69d80fe2b085bfc27f04beb3067b1e9aaedc5b082e888dbd331  formal/DataTen24.lean
1d1627aa6c1f7715f0eb10074483b6e607893038149daf451e322665f8d5ac48  formal/DataTen25.lean
093c67d15816548a1e7d0a0b797ca1d5a5a23469b7188a23c40cf235d40fca2a  formal/DirectTen.lean
76a9cd94d6f8f7d8803b7e829654cc4fd3dfe549bc2b4fc0f7f08fe2422634f4  formal/DynamicsTen.lean
f672fb9ba043cbfa51b0145535914fe72269a6fe340291259f308aaf0074f94d  formal/EscapeTen.lean
014198cca8563274cd58bb69a0a9b08bf11755eabd3980c29073375c439a5625  formal/FlightTen0.lean
6f6a48cad5becf4a888517034b6bd2cdd5d3da9dfd4469ae419847c7bfb04391  formal/FlightTen1.lean
42cbfeb461c01a30397f7c98d93b2ff0c6ae12181f9e40ca75b42b52628200a7  formal/FlightTen2.lean
6ba887c8f4efd47e134a9988bc55836743a946eab48a7a499688a903631c00c8  formal/FlightTen20.lean
660aa950200a04977044450658394ae09e8490340ab3513a5c136a70eacd6cc0  formal/FlightTen21.lean
eafe693be733adc4c7b9e61e1d5410b62cf0450c75d49ccd8716dbd523f5313f  formal/FlightTen22.lean
04ee002950ffb199a650bcc84984c87e7057b07b6e50851df3d1fce43f27c27b  formal/FlightTen23.lean
23537d62f53ae1e490492c4f1b6004c421cc45031a0fa6ba460c6704ba590e84  formal/FlightTen24.lean
bd62215442a9c81ffb3c2ea701595e086c906f8d18ef8c87509ab5a5fb6019d1  formal/FlightTen25.lean
b056e92bdee7ca596b248dbec028fd32fa0866c1259fd9f674e004789419841c  formal/FlowInstabilityTen.lean
269679252623b52606b0e41689d24da510e293e31f4bf1fa6c56ee4243e26263  formal/FrameTenA.lean
d53f011041ada98faa0580fe2947887d41d417063bdf610e63f3af481852bb53  formal/FrameTenB.lean
ed6f941f69d4dd6f70666aaab82d89b798830acf8eefc28f4c4390a1d04d392f  formal/FrameTenC.lean
4ef0f6ecac37683854ab38261f406f09bab3e1c2fec5bd5c77c1b8d1c6b765af  formal/FrameTenD.lean
77ce93bbceb8ec00ea22ad2d9513e320aa47ca0623bb1bf38b0f35ff3605e747  formal/FrameTenE.lean
f1efc724881cba178550216fd3c829b8c49ab24320f18ba5a73f1669c83b08ee  formal/FrameTenF.lean
8e8eda9ca6f76a6fbbca0e3989d473797b70abd7c47c56ff042d87f9c9476f09  formal/FrameTenG.lean
f066c597396b541aca9cdf6c5934b8e9ed671bcd6e49367509cc1d48db18a48a  formal/FrameTenH.lean
6847eeabd22b722cab01d605895b2381a3009ad6eaba017ce2bdc1e96a69728a  formal/FrameTenI.lean
7d91fe9e99f67d0708e6a0afc1d316420adf38b83ef94a04c2315bde9df3f8e7  formal/FrameTenJ.lean
6d633d661fe70c9c2a0836d843be05f7301c6d4fbfb79dbf9d9dbf5bfac15a57  formal/FrameTenK.lean
8aad0d33af8c67de68c0b23bac480934d7c9794b3ce4bba27d2ee21b270cca3e  formal/FrameTenL.lean
fc1579c2674b932079d1a8c59bc1d826c7b665dc5f5d7c86c734c809ae70188d  formal/FrameTenM.lean
eb9615d77e545d799a3fb90c750d0e79c72380e51b109ed9b714b4fe4505bf2c  formal/FrameTenN.lean
37feaefd0bff93eebf190c06178c8d2e7f3c8b3cad61bc1e00f669598abff569  formal/FrameTenO.lean
431a02cc66cbada5d2bc42a82b501bf4bbbf4154db44ebc6d5a0a25b998b55f6  formal/FrameTenP.lean
ff8a674a5de940fcfa9f404706c083b8e5a59e25740babc1d3e1b4a6ae47a3a5  formal/GapTen.lean
0bec4f0d8a84c41ae50310c3eac9d481d448720914227607d162c9e2e6c79beb  formal/GraphBaseTen.lean
2754ac5590185b3c9513dc8e207544de7a4e7dda6338bf9c7b55a94e2d2cac82  formal/GraphTen.lean
20d5c71fcd16e1bed6ea62af1afd063d9b86a10485d2cac6edc342881d0a6529  formal/HistoryTen.lean
0973090e3a7a581be10b5c9a376246992595aa3c367d112c145624c4253d2548  formal/InstabilityTen.lean
967b93e1a4290955b47820b6e5b6929d0ed00919bd8e2120f35a27e0a83f6c4a  formal/LoopTen.lean
9deb7b184f514a9b6082f45ce0782865699894773cefa21b686ae60c9df79fae  formal/MeshTen.lean
7b7ed630816ff636b9723ed2ec48301671bdb796617c4d8913d9b8d347fc3079  formal/MirandaTen.lean
581c047f3947f84edd60d0714b3c2f53302bda831f4dd6995a62a5cb18cf3300  formal/OrbitTen.lean
de6ca21f59fb76db3fc239d6331a1e5771ce33396327cb9e7bd9c106a57e9766  formal/PacketTenA.lean
1ef462941434f78999641380bb7e4781eb4ed2953e193b01f8c72df440493fc1  formal/PacketTenB.lean
6cb3a40a0e6188c2c5440b7ecee431281d882c0ca23ec2500a557dd790e42076  formal/PacketTenC.lean
39e4664efee7123449f7141b55053aa22697828c48f33b0f69c706711e005ce6  formal/PacketTenD.lean
08965fc1a65c4822ddead229520243cd9439167e638599fb8f0d592224cc34ab  formal/PacketTenE.lean
d83908f31ac7f39f05c661f38f6688dbdba4c2608665aa491bbb1f38d5ab8099  formal/PacketTenF.lean
9441ac71671dcfae85345f60f4a03491c27f4de7c6c571fc4788e7d5a00d4062  formal/PacketTenG.lean
5ee21e1e9b6b141a5a0df8782e7170a030bd34a5dd5219a2301ed1b9b4e72d55  formal/PacketTenH.lean
f1b4f8e776c2ac2e76e3da1d384cbede29c637e8bfecbf1d7056fde2accf65ef  formal/PacketTenI.lean
7a018a2db311d11c2b595f0e991f22be9d2e6c85a9524b1352038833999993ac  formal/PacketTenJ.lean
27fd2e8319af7c3c5d8c210aeeb3ea2ad5aa7104e0f5a4854899bcd9c419ce8c  formal/PacketTenK.lean
9f6d3731167f07883be4b5398fc26bdec1267de774adc289e3b7d8a1ab8087ed  formal/PacketTenL.lean
1a0ac01f9a554e8026617f2ba0b19b34699fe6ec83cdacd39b9ab49195bd5bf6  formal/PacketTenM.lean
76e20560304856be37f86fa8a988d8bf2de08f9ccd2e8dce93452b3c2d2fe9db  formal/PacketTenN.lean
ebeb8288d20a938bd9a930d8df075e3db0a835426957f6a5336a4f9180302b0f  formal/PacketTenO.lean
552e53402122f25835ca47fb8226f7fc56373d3f839df87024917cc9c6c7914b  formal/PacketTenP.lean
e6ed6f87bb6cda9a4ebc83aed19184c2d4d71bfa91d762631a91f253acf2d097  formal/PeriodicTen.lean
05397d120ffab9796dc0ad86f4953a77d02e0fc54b96395c81353d80a6487af2  formal/PrefixTen.lean
3abc5c8a61c8c95c6d54acdad6895cc44eddc64f1c26c61e4ea6ccf50f4c92b7  formal/RoundTen.lean
e6999b8b37771c5baccb4194ae0023531760c402f1617b16cd30e28f9f659136  formal/RouteTen.lean
fb4e372c5fbca57324bd06b86df7e63d02b903b4ed21b2c08e778ce79a4491aa  formal/RowsTen0.lean
7b5c76f92b761380cd2040ae7c27f71487aa985ad08ac54812c03b610df75031  formal/RowsTen1.lean
5ad2173601f64721a5e59f2d2f79d548ee79aba318a62053b29fbfe2d26689bb  formal/RowsTen2.lean
83a856fe4fdefd2c7107518d458a334e0cc22de680466a0d00ea3efc178ca780  formal/RowsTen20.lean
4d02ff25b1aa6023d4a1592e1f60f6077dd9fc1cc21cc27cc5022cf960d5a21f  formal/RowsTen21.lean
57e33bdd17e28379aafbd528bf0da60a1e76dd29e3c4a1617c0e57d7b828fcf0  formal/RowsTen22.lean
047420f0ae509602d8fef45c049cda9334a3ff861fe50b8ca435fb08af7f79f0  formal/RowsTen23.lean
0893e55ca8586ddb9a50f8d1c03be63e1f474df8f1110af50226e2262314c5a0  formal/RowsTen24.lean
aacf34809677e38b46676b1d7095a58450b2ed6fee7cd99eac1c12201880ab0b  formal/RowsTen25.lean
41b7f90b2f65f32a9a9aaa4c59bdb7d47a6875c2f5242805b0c495d227849f5a  formal/RunTenA.lean
6645fcc6df11693eeeea87a92442480e8a1f92ab3d479691533d092a160013ba  formal/RunTenB.lean
2301258911dbbf25e72f8921bd9e02b60c30198433c0c1995ebb071c62144de8  formal/RunTenC.lean
b9d98be752bf0807923784911ae9a575d65593eb62c783623cee56ff7a340c15  formal/RunTenD.lean
6dd9a7fb226312f6928fd12f03ecf1fc01115341aeadc937883178904190e1e0  formal/RunTenE.lean
00297b66a776b584a1276866dabee2620e4479996b4249ffd615e58b1e0d7f85  formal/RunTenF.lean
1a3b844c3dbf05de4313ed491262d7e9720590548326907dcb16cfd7d72fcdf9  formal/RunTenG.lean
2d7197c8b0984aa0acf93e0e97918c845173d29f7cd0afb8fa27c63a5eaf833a  formal/RunTenH.lean
fd3209cc7a7405d803a2ae008d05546e5eac245fc31d42535c1f9231ed8a558c  formal/RunTenI.lean
1282e1f751e23deb46c135bdc8e9de9aa299cac75348e588751a69b531470cb9  formal/RunTenJ.lean
52ab9bcd6b596247210b584ec4ec6d729eb87f9b6c496370fbb706e3e5cf415d  formal/RunTenK.lean
9acdb660c05fabba3d26dde3f6e08e3476996b61c6de221933d72c86b4bc39ae  formal/RunTenL.lean
c969ae05f23388c524f9dc9377b6121afe2136ac7a4e6a825c7548427c06612e  formal/RunTenM.lean
b81bc4ace2be0a76a1f435882d57099bc767c2ad159bc66f095642fb05e598e2  formal/RunTenN.lean
f42817375d1148e66889c5243adc6ad9f7b9665c25afc40f1bd01fd0e01ca9e3  formal/RunTenO.lean
0b6b2682bc980d67d1abc0a0d612ade8d3a8bd17c8f82820624b060ec707a6d0  formal/RunTenP.lean
f2236644e2190f48a166f591a2054d979642a4812391283f3747226ccc61e26e  formal/SeedTen.lean
970eaf67322ff48bee1b148618fbf8952b4239ce8ed34d8d9c757f0370f1b75f  formal/SeedTen0.lean
3770938cddc9bfd331b49f8659a79aecb0b639a84874c594284b8c0284666b91  formal/SeedTen1.lean
d1025874e6bf0e97d91af8de6d9f71d4fe31a5334bd1a20b69cfde554c9da8af  formal/SeedTen2.lean
38027588d40be09b866fd4f06acb3357461c47f89bc4347ea7fe9532a36ad38b  formal/SeedTen20.lean
a972b7301e351f6cef9e47d65295fb5617b1d9cc1be6c525c6f3b8f96a193730  formal/SeedTen21.lean
a2c3a74321d66cad8b1751e058de3327c193c0813bba03b8d180e25f9a2c5460  formal/SeedTen22.lean
505ef9f9cfd86b71182d8d849737f1ee87ad58b82555717f6661adbb54d22406  formal/SeedTen23.lean
7785861caa6d225372725c5765d0a34a22b0a42f751dd2abfb418ede434e9b80  formal/SeedTen24.lean
a8ea0650ab2d80f62725f6f9e7a8249605acbf169e68a35dc9f35d2c8b176d69  formal/SeedTen25.lean
78b74b904277cb565dd53b70cbd8f3bcb62d6162b6da8a9dcc8dd2c0b4f1b0d2  formal/StressTen.lean
e3b9d6b531920e3845b8a1663ab009d3b6d78aa78da1909fbf5c7b7ad534e674  formal/TestTenA.lean
e3808f3963cbf58da15922fad3b7976a78617d14e7b43f4d09f6a323ea4801f2  formal/TestTenB.lean
8f5e00695dd552a7fc09b22436b199aab495e0ac4d0a4f53a5e28e3b88b96d0a  formal/TestTenC.lean
bb6ebc943359b774b37cb0dcc62c73aa62efe663cdae5f7af7c14a8c6afadcca  formal/TestTenD.lean
9d5b10ae6651c07059138373a73bbedc6d8c326ff2421fe5f6658ec6f2922ecc  formal/TestTenE.lean
c3824d3e0e0c0a485cee044b9ec38c813f2ecdd055e5bba262da8e79ddd00fed  formal/TestTenF.lean
61675967b260c5f3d0c09a02a5e51a0b4799040898322ce67b77d995b7d037c8  formal/TestTenG.lean
8366ad0b021bd5e78d389aeb27fe04c5f5b911c2f7bc43641b14d9099304f25e  formal/TestTenH.lean
ea8002c3cff305a6616692ddcb125b529de2868cfddf9c59b9e1b25fcbe555ad  formal/TestTenI.lean
d958fb973be3819e4f7f72205a7104bc6042a6b70defcc8af7337be7739ef9f2  formal/TestTenJ.lean
1211ff8bc35364b7e8fb905fe3adb5bf70772011bbdae239e3e1e839cf4bf635  formal/TestTenK.lean
ce400727f0473e4735003753974b1d5d98bd315a422d9d9f797971c93bae016a  formal/TestTenL.lean
d29b94a4fbdcfa1c253c4982207dbc23f46fc30dff763c2c3e774993abe03dc5  formal/TestTenM.lean
262617facfb1b25ed54d6f208aac98abe6e6a27236d13a004f22eb558a5c9c4d  formal/TestTenN.lean
1472110ba4ec539b20ba4da3d36240df25bff9daba48a46eee2ff83536ded92c  formal/TestTenO.lean
4fe4ac2ccbdbe2ab553623b83c94f1389b683e461cdfae2e73c2a185f6e70a7e  formal/TestTenP.lean
f53e3a0b8a0bae69932df9a27e64eb1754f3beba8271d7345809d4b2653fa18c  formal/TimingAllTen.lean
623e41c4d80779431110ae98f2d933fdb1c89baf7d4398a4f164434cd8186edc  formal/TimingOrbitTen.lean
fece5de2796b7bcf0b7a7661dc11b7e12ac417a644878cd4ec7984f30dfcd437  formal/TimingRouteTen.lean
77124907e44fdab94ab4c972e08af3d25f18340fb56d57b8b7358847e1eda11a  formal/TimingTen.lean
0049fb6ce4ab771a639d671ff8c63bf80d7aa4ad32e557b53c26391150bd9767  formal/TimingTen0.lean
31fda52751952de84357bd1c10e55698c7f0a9aa71faec289b9b7b150166b0c4  formal/TimingTen1.lean
724991ba7faaf135db8a2ffb2a29ecc19fc04a82a9d37a27fa64a86ea1b0b326  formal/TimingTen2.lean
d596e6ebd469c9d5036507643d00c583bef04a7ff0a8f910bd9f681f18b1eebe  formal/TimingTen20.lean
5e9e66189b6cd48be18d0cdbe25aba1937d6d14e081cebd8431086f2ac4ee6cf  formal/TimingTen21.lean
e1604733b375c439623074125e1dcf75bbbb586b7a000414597a4098db8316a4  formal/TimingTen22.lean
48ef342c81f1597d7b01452eceb12d90d7c80d936a894ea0491212c22fbd505e  formal/TimingTen23.lean
0da8914fa606da1c951241690274ffa5b919882901a05d61ad0c57d56b73d3eb  formal/TimingTen24.lean
ff0b785ca591685d7ef7b0d8a6d91febe28311c5bb2b1207b4ab77c890b715ea  formal/TimingTen25.lean

````

### `source.sha256`

````text
<!-- R10 source.sha256 3360 050136140bbaac15e99388d1a64f53756a8ba346216b76c840d3efc04237cbab -->
2728710b1f3d9d8940579de5fd39b30edcb287044fd3674bfcf711fcb3876d0f  arrival10.py
5fbb9ce5adb6fcb0560fc2f0d112aa2197411cbf16946e21951cb42a1b1cc1bf  check10.py
2092bf1b52a94bbcceab26dd1db3a2a45fe46d45d00ca4155231a765d6a7c489  formal/ArrivalTenCore.lean
8107779c9918dc68c612f4d721cce55775fe7c39365107040e92d8020cd98395  formal/BundleTen.lean
f4f713fca5f296e41bb95f44d437056306b035d031f0850d7230dc7804e8a5ba  formal/CountTen.lean
c359c461816e1a3fd43b9854bf0640252f4419af88632065e2e643c75c3b8034  formal/CubeTen.lean
c48bae7a15b843b211b10000ac43afcdcfb43d75eb4242e93226f3cb893fd4d4  formal/CycleTen.lean
093c67d15816548a1e7d0a0b797ca1d5a5a23469b7188a23c40cf235d40fca2a  formal/DirectTen.lean
76a9cd94d6f8f7d8803b7e829654cc4fd3dfe549bc2b4fc0f7f08fe2422634f4  formal/DynamicsTen.lean
f672fb9ba043cbfa51b0145535914fe72269a6fe340291259f308aaf0074f94d  formal/EscapeTen.lean
b056e92bdee7ca596b248dbec028fd32fa0866c1259fd9f674e004789419841c  formal/FlowInstabilityTen.lean
ff8a674a5de940fcfa9f404706c083b8e5a59e25740babc1d3e1b4a6ae47a3a5  formal/GapTen.lean
0bec4f0d8a84c41ae50310c3eac9d481d448720914227607d162c9e2e6c79beb  formal/GraphBaseTen.lean
2754ac5590185b3c9513dc8e207544de7a4e7dda6338bf9c7b55a94e2d2cac82  formal/GraphTen.lean
20d5c71fcd16e1bed6ea62af1afd063d9b86a10485d2cac6edc342881d0a6529  formal/HistoryTen.lean
0973090e3a7a581be10b5c9a376246992595aa3c367d112c145624c4253d2548  formal/InstabilityTen.lean
967b93e1a4290955b47820b6e5b6929d0ed00919bd8e2120f35a27e0a83f6c4a  formal/LoopTen.lean
9deb7b184f514a9b6082f45ce0782865699894773cefa21b686ae60c9df79fae  formal/MeshTen.lean
7b7ed630816ff636b9723ed2ec48301671bdb796617c4d8913d9b8d347fc3079  formal/MirandaTen.lean
581c047f3947f84edd60d0714b3c2f53302bda831f4dd6995a62a5cb18cf3300  formal/OrbitTen.lean
e6ed6f87bb6cda9a4ebc83aed19184c2d4d71bfa91d762631a91f253acf2d097  formal/PeriodicTen.lean
3abc5c8a61c8c95c6d54acdad6895cc44eddc64f1c26c61e4ea6ccf50f4c92b7  formal/RoundTen.lean
e6999b8b37771c5baccb4194ae0023531760c402f1617b16cd30e28f9f659136  formal/RouteTen.lean
78b74b904277cb565dd53b70cbd8f3bcb62d6162b6da8a9dcc8dd2c0b4f1b0d2  formal/StressTen.lean
f53e3a0b8a0bae69932df9a27e64eb1754f3beba8271d7345809d4b2653fa18c  formal/TimingAllTen.lean
623e41c4d80779431110ae98f2d933fdb1c89baf7d4398a4f164434cd8186edc  formal/TimingOrbitTen.lean
fece5de2796b7bcf0b7a7661dc11b7e12ac417a644878cd4ec7984f30dfcd437  formal/TimingRouteTen.lean
77124907e44fdab94ab4c972e08af3d25f18340fb56d57b8b7358847e1eda11a  formal/TimingTen.lean
9bd8e045698f5673f7cc6115bc9965e81ee71f38392ad84b06ab2a2d2f017cb4  generate10.py
c47b7795cddac47212580003ca73d1d31f94079455499a99ccd8f0b8a30a5b48  launch10.py
361c6b2c95bc623046d9fe403ffa86dc4a918741a9ed1036f51b134361831cf1  num/audit10.log
7c2814c11f9cf6645488b9f490886c7b873367b3aec3cfc91aae00cf95379b03  num/audit10.py
a0cb2eea58951e31841ae91c7429e2ad5f94208c5360496703590e4bda79d2a9  pilot/README.md
3c252c694ab4c0bb5f6d877c0364796d5fc87d8bf44d001eee89e171f4488750  pilot/compare10.py
d927cea9030b96b5e6cf9d1ca35f611b524041a6e4bd98082ea1dc988d9ec003  pilot/emit10.py
5722ac5472998a7cc3bb9150d3111e76817985922f02f0e58ed48f9027ea0670  pilot/short10.log
ec81772b2a96a35b5e96c1e6a8c7f625cab9bd2edf49d87125d9ccecb5c4bbef  pilot/short10.py
14180bdf4c62d3ed286114266ee0c9e80e092d612b7928ef9ad4c09ed9abc714  rows10.py
0233c06e2594752661cfe2d57f11048fb360d3aeb3d298618d9c06a078123f8b  ten.sha256

````


---

# Round 9 update · Three consecutive Hodgkin–Huxley returns in Lean

**Two new crossings verified.** This update continues the original [Round 8 submission](#a-complete-strip-crossing-for-the-hodgkinhuxley-first-return-map-in-lean) below. The current count is **3 of 27**. The remaining-edge count and suggested next steps in the earlier note describe the previous stage.

[Complete Round 9 review kit and source appendix](https://github.com/bigdog69-lab/left-to-solve-biology/blob/815b5011fc0095238af4a1c9418e386ee57e9afe/notes/hodgkin-huxley-fold-of-cycles/bigdog69-lab-9.md) · [Raw Round 9 file](https://raw.githubusercontent.com/bigdog69-lab/left-to-solve-biology/815b5011fc0095238af4a1c9418e386ee57e9afe/notes/hodgkin-huxley-fold-of-cycles/bigdog69-lab-9.md) · [Unmodified Round 8 input](https://raw.githubusercontent.com/bigdog69-lab/left-to-solve-biology/e96d60d22f869cca08f6cd73df36adb7f13c6837/notes/hodgkin-huxley-fold-of-cycles/bigdog69-lab-8.md)

**Chaos stretch goal.** The new calculations prove both $7\to8$ and $8\to9$ in the 26-region graph of [#297](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/297). Together with $9\to10$ from Round 8, they give an actual three-return passage for the 1952 space-clamped equations. The central result, `HH9.physical_passage`, has no missing covering or numerical hypotheses. The graph still needs 24 edges. Positive entropy remains conditional. The main fold-of-cycles question near 6.26 is separate.

## What the passage establishes

Fix $J_0=78575827403/10^{10}$ µA/cm², with leak reversal 10.613 mV. Use the physical flow of [#292](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/292). A return is the first upward crossing of $u=9/2$ mV after launch. At every strictly earlier positive-time section contact the velocity of $u$ is strictly negative. The same trajectory makes all three returns.

1. On any continuous path joining the two marked faces of tilted patch 7, some subpath passes through patches 8 and 9 and crosses patch 10 between its marked faces. The intermediate states are the successive first returns. The three edge proofs alone would not justify taking three unrelated launches. `HH9.join` restricts the original path at each step and tracks the cumulative time on that original orbit.
2. Fix the two transverse input coordinates $b,c$ arbitrarily in $[-1,1]$. An interval of starting coordinates $\nu$ follows the route and reaches **every** prescribed final tilted level in $[-1,1]$. The input interval can depend on $b,c$ and the current. One positive lower bound for its width works for all of them. No uniqueness or surjectivity onto the full three-dimensional box is asserted.
3. These statements hold on a common closed interval $|J-J_0|\le\delta$ with $\delta>0$. The set of successful current and launch pairs is compact. On this set all visit states and elapsed times vary continuously, the cumulative times give the physical flow states, and the map to each pair of current and visit state is a homeomorphism onto its image. The interval width and current radius are existential. Every such three-return passage takes strictly between **50.667958014 and 50.667958045 ms**.
4. At $J_0$, `HH9.exact_route` gives existence for each $b,c$ and terminal level. `HH9.sharp_route` bounds every launch that stays on the route. It must satisfy $|\nu_7|<0.188282$, $|\nu_8|<0.072923$ and $|\nu_9|<0.27$ at the successive source patches. These conditions are necessary. Its total time differs from $T_7+T_8+T_9$ by less than **8.340 ps** in the equations.

## Exact local bounds

See `formal/RoundNine.lean`, `formal/Route9.lean` and `formal/Join9.lean`. The exact centers and gate basis come from `Vertices.lean`. Write $q=(\nu,b,c)\in[-1,1]^3$. A launch in patch $i$ has ordinary chart coordinates $(a,b,c)$, where $10^{12}a$ is the indicated linear expression.

| Patch | $10^{12}a$ | Numerator $d_i$ of the time proposal |
|---|---|---:|
| 7 | $-719280858\nu+58762684960 b+31933383 c$ | 18345191915479643520839039 |
| 8 | $37020919177\nu-138241316759 b+7216807333 c$ | 16342832979398501281422795 |
| 9 | $41987095352\nu-43825190561 b+2330558251 c$ | 15979933134836772223501442 |

Here $T_i=2^{-118}\lfloor 2^{118}d_i/10^{24}\rfloor$ ms. Write $(a',b',c')$ for the extended ordinary coordinates in the target chart at the true hit, and $t$ for the elapsed time. All bounds below are strict and uniform over the **whole closed input cube** at $J_0$. Decimals denote exact rationals. A picosecond is $10^{-9}$ ms.

| Source and target | Windows | Absolute error in $a'-3\nu/2$ | Absolute $b'$ | Absolute $c'$ | Absolute $t-T_i$ in ps |
|---|---:|---:|---:|---:|---:|
| 7 → 8 | 294 | 0.184863 | 0.437284 | 0.012240 | 2.908 |
| 8 → 9 | 262 | 0.044225 | 0.528083 | 0.012261 | 3.410 |
| 9 → 10, previous proof | 256 | 0.353011 | 0.355459 | 0.108519 | 2.022 |

The thresholds in `HH26.TiltedEdge` are $1/2,1,1$ and $\eta=500\cdot2^{-118}\lfloor 2^{118}/10^{11}\rfloor$ ms. Thus the two marked launch faces return beyond opposite ordinary faces. Some launches miss the target patch. The path argument selects the ones that cross.

## Where the new estimates matter

The earlier proof followed one specific flight. `HH9.start`, `HH9.carry` and `HH9.finish` accept arbitrary valid source and target indices and an arbitrary final window index. They preserve a single real launch parameter throughout. Local transfers, error tubes and section tests cover every intermediate time, including the last fractional step. The inputs are proposed integers. Lean checks them by kernel reduction and proves how they bound solutions of the differential equation.

* Each window is $1/16$ ms with reference polynomials of degree at most 36. The analytic estimates now allow $u$ up to 16, $m$ up to 0.26 and $n$ up to 0.51. Seven windows on the longer flight, indices 181 through 187, use a residual allowance $10^{-37}$ in place of $10^{-38}$. The generalized rate bound justifies the changed denominator. The removable singularity at $u=10$ is handled on both passages through it in each flight.
* On $7\to8$, keeping only componentwise residuals in the **last** projection gives a triangle estimate whose residual term alone exceeds 12, 1 and 4 in the three rows (`HH9.S7.box_costs`). These numbers measure the cost of the estimate. They give no lower bounds on physical errors. The proof keeps the signed residual projections as well. It evaluates a projection row using its scaled signed row and charges the exact discrepancy to the physical residuals. The row annihilates the nominal velocity, so the common time displacement cancels before taking absolute values. This is why the first certified bound can be below 0.185 despite the loose estimate exceeding 12.
* At the true return the voltage is exactly $9/2$. Using that row separately bounds the clock. Each of the three local time bounds concerns the very hit used for the chart estimate. Their sum gives the sharper passage bound.

## Generalization and remaining obligations

`HH9.join` works on **any finite itinerary** with a proof for each edge. It gives a current interval and uniform launch width for that itinerary. The argument for arbitrarily long words uses a separate common interval for the finitely many graph edges.

The graph comprises $0\to1\to\cdots\to25\to0$ and $0\to0$. `HH9.conditional` takes exactly the remaining 24 covering estimates. `HH9.from_flights` reduces them to 23 successor flights. A single $0\to1$ proof with bounds at most $(0.47,0.95,0.999)$ also suffices for $0\to0$ by exact translation of the target chart (`HH9.self_from_margin`).

**Conditional consequence.** Given those hypotheses at $J_0$, the return map at every current in one neighborhood has a compact invariant set on which it is a homeomorphism, the return times lie between 15 and 19 ms and return-map entropy is at least $\log(1.097561494232327)$. In addition its 26th iterate admits the full two-sided binary shift as a continuous factor. Read whether the orbit is in patch 7 at returns $26k+7$, $k\in\mathbb Z$. Separation makes the marker continuous on the invariant set. The graph itineraries realize every binary sequence. The coding map need not be injective. See `RobustGraph9.lean` and `BinaryFactor9.lean`.

## Preparatory work for the other flights

The ordinary-integer pilot in `num/plan9.py` reports no flags over 5,843 windows for the other 23 sources. The largest rounded-up proposal bounds are $(0.042640,0.297491,0.012202)$ with clock error at most 1.808 ps. The optional generator `expand9.py` writes candidate Lean modules in a new directory, including a proposed final assembly when all 23 are selected. These numbers and generated candidates **do not discharge** any of the 23 hypotheses.

A second experiment shares the first 253 windows of one enlarged enclosure based on source 21 across sources 20 through 25 and 0 through 2. The nine terminal evaluations differ. Including the loop, the worst rounded-up bounds in this pilot are $(0.493036,0.351861,0.006570)$ for ten proposed edges. This would reduce 5,843 windows to 3,811 distinct windows plus eight extra endpoint evaluations. The small first-coordinate slack makes a full formal check important.

The reusable theorems in `SharedFlight9.lean`, `SharedHit9.lean`, `SharedRows9.lean` and `SharedEnd9.lean` justify the mathematical steps of this alternative under explicit hypotheses. An affine map $h+Lq$ embeds each source in a common parameter cube. Every full step propagates the same parameters. The final estimate combines the reference offset and propagated shift before projection, compares against the original $q$, and uses a sharpened time bound of 2 ps. The pilot's specific embeddings, enclosures and endpoints still require Lean instances. The independent-flight generator is a separate option.

## Credits

The chart is adapted from [Chase Hendrick's hh-dynamics](https://github.com/ChaseHendrick/hh-dynamics/tree/7c19e93d2c24bfd289e62b82dcbe0047a17dfe5e), copyright 2026 Chase Hendrick, Apache-2.0. The kit includes the license and notice in `full/NOTICE.txt`. Numerical and graph work builds on [#287](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/287), [#292](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/292), [#297](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/297) and Round 8.

## Checking Round 9

The [pinned raw file](https://raw.githubusercontent.com/bigdog69-lab/left-to-solve-biology/815b5011fc0095238af4a1c9418e386ee57e9afe/notes/hodgkin-huxley-fold-of-cycles/bigdog69-lab-9.md) contains the extraction script, prior input links, source appendix, manifests, audits and optional experiments. Use it as `R9.md`. Its SHA-256 is `f879609c2defa0ded77d64315ff805a8b87528e15468bfeccc65d8f1c6f4ff14`. Use the [pinned original](https://raw.githubusercontent.com/bigdog69-lab/left-to-solve-biology/e96d60d22f869cca08f6cd73df36adb7f13c6837/notes/hodgkin-huxley-fold-of-cycles/bigdog69-lab-8.md) as `R8.md` for this build. The combined note has a different hash.

After extraction, run `python3 -I "$KIT/regenerate.py"` and `lake env python3 -I "$KIT/check.py"` from a built Mathlib checkout at `0df444a360eaa60ab8c11dca51a86af692955474` with Lean 4.33.1 and Python 3.12. The dependency graph has 440 Lean sources. The 224 new modules passed separate kernel replay, and the 216 inherited modules match the previously replayed sources. The nine final axiom reports list only `propext`, `Classical.choice` and `Quot.sound`. Three separate arithmetic audits each checked 8,896 residuals. Twenty deliberate alterations were rejected.

### Round 9 conclusions in Lean

```lean
import SharedEnd9
import FlightX7
import FlightX8
import Route9
import Stress9
import Reduction9
import BinaryFactor9

/-!
# The physical route from 7 through 8 and 9 to 10

Everything through exact_route below is unconditional. The last two
theorems state explicitly what the remaining covering checks would imply.
-/
noncomputable section
namespace HH9
open HH26 HH8 HHSection HHHit

theorem verified :
    TiltedEdge 7 8 ∧ TiltedEdge 8 9 ∧ TiltedEdge 9 10 :=
  ⟨S7.crossing,S8.crossing,HH8.strip9⟩

theorem full7 : Result 7 8 S7.cap 2908 := S7.certificate
theorem full8 : Result 8 9 S8.cap 3410 := S8.certificate

/-- Every continuous input path crossing 7 has a subpath carried through
all intermediate strips and across 10. All stated intermediate visits
are at the first upward return, at a single shared current. -/
theorem passage : Joined itinerary 3 := join_three verified.1 verified.2.1 verified.2.2

theorem physical_passage :
    ∃ δ : ℝ, 0 < δ ∧ δ ≤ 1/1000 ∧ follows itinerary 3 δ ∧ History itinerary 3 δ ∧
    ∀ z ∈ stays itinerary 3 δ,
      50667958014/10^9 < totalTime 3 z ∧ totalTime 3 z < 50667958045/10^9 := by
  obtain ⟨δ,d,m,f,h⟩ := passage
  exact ⟨δ,d,m,f,h,fun _ hz => elapsed_three h hz⟩

/-- At J0 every actual launch following this route satisfies the sharper
bounds, including the combined time bound in SharpPath. -/
theorem sharp_route {x : State} (h : Follows3 x) : SharpPath x :=
  three_precision full7 full8 h

/-- Fix both transverse input coordinates and prescribe any terminal
level. A single physical orbit makes all three first returns. -/
theorem exact_route (m n r : ℝ) (hm : m ∈ U) (hn : n ∈ U) (hr : r ∈ U) :
    ∃ s ∈ U, let x := tilt 7 (s,m,n)
             Follows3 x ∧ SharpPath x ∧ ν 10 (P (P (P x))) = r :=
  realize_three full7 full8 m n r hm hn hr

/-- Remaining is exactly the 24 graph edges outside this passage. -/
theorem conditional (h : HH9.Remaining) :
    ∃ δ : ℝ, 0 < δ ∧ δ ≤ 1/1000 ∧
      ∀ J, |J-J0| ≤ δ → ChaosAt J ∧ BinaryFactor J :=
  robust_factor (graph verified.1 verified.2.1 h)

/-- Flights asks for 23 successor estimates, with an extra margin
in the estimate from 0 to 1 to also certify its self-loop. -/
theorem from_flights (h : Flights) :
    ∃ δ : ℝ, 0 < δ ∧ δ ≤ 1/1000 ∧
      ∀ J, |J-J0| ≤ δ → ChaosAt J ∧ BinaryFactor J :=
  conditional (flights_suffice h)

end HH9
#check HH9.verified
#check HH9.physical_passage
#check HH9.exact_route
#check HH9.from_flights
#print axioms HH9.verified
#print axioms HH9.full7
#print axioms HH9.full8
#print axioms HH9.passage
#print axioms HH9.physical_passage
#print axioms HH9.sharp_route
#print axioms HH9.exact_route
#print axioms HH9.conditional
#print axioms HH9.from_flights

```

---

The original Round 8 submission follows in full. Its own extraction script also works on this combined file.

# A complete strip crossing for the Hodgkin–Huxley first-return map in Lean

**Progress on the chaos stretch goal.** At $J_0=78575827403/10^{10}$ µA/cm², the theorem `HH8.strip9 : HH26.TiltedEdge 9 10` proves one full covering relation for the 26-region graph in [#297](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/297). Its hypotheses contain no numerical estimates. The earlier `HHTrial.central9` calculation covered only a central subcube of radius $10^{-57}$ in the launch coordinates. Here the result includes both opposite faces and every intermediate point. The other 26 graph edges remain open in this formalization. The main fold question near 6.26 is separate.

## Precise claim

Use the original space-clamped 1952 equations with leak reversal 10.613 mV and the physical flow of [#292](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/292). The state is depolarization $u$ and gates $m,n,h$. The section is $u=9/2$ mV, oriented upwards. Write $P$ for the first upward return and $r$ for its elapsed time in ms. All section centers, gate coordinates and reference times are the exact rationals of `Vertices.lean` and `TiltChart.lean`.

For every $(\nu,b,c)\in[-1,1]^3$, launch in region 9 at chart coordinates $(a,b,c)$ with

$$
a=(41987095352\,\nu-43825190561\,b+2330558251\,c)/10^{12}.
$$

The positive return time exists. Voltage velocity is strictly positive at the hit and strictly negative at **every** earlier positive-time contact with the section. Let $(a',b',c')$ denote the extended region 10 coordinates at this same hit. The following bounds are strict. Finite decimals denote rationals.

| Absolute value | Proved upper bound | Upper bound required by `TiltedEdge` |
|---|---:|---:|
| $a'-3\nu/2$ | 0.353011 | 0.5 |
| $b'$ | 0.355459 | 1 |
| $c'$ | 0.108519 | 1 |
| $r-T_9$ in ms | $2022/10^{12}$ | $\eta$ |

Here $T_9=2^{-118}\lfloor 15979933134836772223501442\cdot2^{118}/10^{24}\rfloor$ ms, about 15.97993313483677 ms, and $\eta=500\cdot2^{-118}\lfloor 2^{118}/10^{11}\rfloor$ ms. The time error is under 2.022 picoseconds in the mathematical model. `HH8.full_strip` states the original test, `HH8.Margin.terminal` and `HH8.quantitative` give the three sharpened coordinate inequalities, and `HH8.clock_margin` gives the sharper time bound. Lean reports only `propext`, `Classical.choice` and `Quot.sound`.

## What crosses

* On the face $\nu=-1$ the return satisfies $a'<-1.146989$. On $\nu=1$ it satisfies $a'>1.146989$. Launches with $|\nu|\le0.43$ land in the ordinary region 10. See `beyond_faces` and `central_region`.
* Every continuous path in the tilted patch joining its two marked faces has a subpath whose returns stay in the next **tilted** patch and join its two faces (`path_crossing`). The path need not be a straight line. The proof restricts first to a crossing of the ordinary box, then to a crossing of its tilted patch.
* For each fixed $b,c$ and every prescribed tilted coordinate in $[-1,1]$ of the target there is a launch with $|\nu|<0.27$ attaining it inside that patch (`narrow_cover`). Indeed every launch in the strip whose return is in the target patch satisfies this restriction (`localization`). Surjectivity onto the full three-dimensional target is not asserted.
* `family_of_crossings` gives one $\delta>0$ such that for **every** $|J-J_0|\le\delta$ the original strip inequalities and path and line crossings hold. The clock and arrival depend jointly continuously on the current and the launch, and at each such current the return is a homeomorphism onto its image. The current radius is existential. The sharper numbers in the table concern $J_0$.

## Verification argument

The proof follows the physical orbit on 256 time windows of length $1/16$ ms. The last window contains the return. The parameter $q=(\nu,b,c)$ remains the same throughout.

1. Reuse the 256 `audit` and `anOK` proofs from Round 7 for the degree-36 reference polynomials, including the removable activation singularity at $u=10$. At each time bound the linearization and the nonlinear remainder of the vector field around the reference. `Psi8` handles small arguments of the activation quotient using integral moments and an explicit Taylor remainder. `Mask8`, `JCode8` and `JBound8` justify packed integer tests for all 16 entries of a polynomial matrix $J$ on each window. Here $J$ denotes a local matrix, distinct from the scalar input current.
2. For a deviation $z$ from the reference, approximate it by $F(s)z(0)$ with $F(0)=I$. Check $F'-JF$ and the scalar residual of the reference. `Field8`, `Tube8` and `Local8` bound the deviation error by excluding the first exit of any component. The tests use exact integer reductions and bounds valid at every intermediate time.
3. At each restart write the deviation as $Vq+e$. Keep both componentwise bounds for $e$ and bounds on four signed projections $De$. To estimate a row of $HM e$ through a local transfer $M$, write $HM=CD+(HM-CD)$. Charge the first term to the signed bounds and the defect to the physical bounds. `Wrap8` proves this estimate with the rounding of every matrix included. No exact orthogonality of the proposed frame is needed.
4. `Transit8` and `Transport8` exclude premature upward or tangent hits. `HitArc8` controls the short segment between the nominal time and the true hit. `HitRows8` extends the inverse gate chart by a voltage column, so the resulting rows annihilate the reference velocity. This cancels the common leading time displacement before bounding the remaining errors. `Quantitative8` uses the voltage component separately to bound the clock.
5. `Strip9` joins the 16 blocks of 16 windows. `Reject8` checks six alterations, including dropping an error allowance, changing a signed direction, skipping a window and reversing the first launch response. The arithmetic audits below reject eight further alterations. The generator proposes integer data. Lean checks those data and the implications for the differential equation.

## Remaining graph work

`HH8.conditional_entropy` assumes `HH8.Remaining`, precisely `TiltedEdge i j` for the graph edges other than $(9,10)$. The graph consists of $0\to1\to\cdots\to25\to0$ and $0\to0$. With those remaining estimates the theorem gives a compact invariant set and return-map entropy at least $\log(1.097561494232327)$. No unconditional positive-entropy claim follows yet. A useful next test is the adjoining $8\to9$ edge, followed by a more demanding test of the final projection for $7\to8$.

## Credits

The numerical chart is adapted from [Chase Hendrick's hh-dynamics](https://github.com/ChaseHendrick/hh-dynamics/tree/7c19e93d2c24bfd289e62b82dcbe0047a17dfe5e), copyright 2026 Chase Hendrick, Apache-2.0. The entries are rounded and rescaled. The kit includes `full/NOTICE.txt`. The graph trials build on [#287](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/287), following [#280](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/280) and [#275](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/275).

## Reproduction

Use Lean 4.33.1, a built Mathlib checkout at `0df444a360eaa60ab8c11dca51a86af692955474`, and Python 3.12 with the standard library. Set `KIT` to the absolute path of the extracted directory. Inspect the scripts before running them. The checks below expect the pinned Mathlib checkout as the working directory.

```sh
python3 -I "$KIT/regenerate.py"
lake env python3 -I "$KIT/check.py"
```

The first command reproduces 32 modules of central trajectory data and checks, 65 new Lean modules, and the file of matrix and propagation witnesses. It checks the SHA-256 hashes of all 216 Lean modules and the witness file. The second command compiles all the sources with warnings treated as errors, then replays their declarations with `leanchecker`. Use a clean directory for verification. The build defaults to two workers, with `JOBS=1` available to reduce memory consumption. `--resume` is intended for interrupted local builds. For the conclusions, read `formal/RoundEight.lean` and `formal/Quantitative8.lean` and inspect the statements and axiom lists. `imports.txt` records the Mathlib imports.

These independent arithmetic checks use the same trial inputs as Lean. They can be run after regeneration with no Mathlib installation.

```sh
cd "$KIT"
python3 -I num/checkj.py numeric/centers.py num/data8.json
python3 -I hit/audit8.py formal formal/Set9P.lean
```

The first uses ordinary integer convolutions in place of the packed Jacobian test. The second parses the Lean frame data and uses exact fractions for the response equation, tube bounds, signed transfers, and terminal projection. See `num/checkj.log` and `hit/audit8.log`. These calculations help detect transcription or implementation errors. The proof uses neither log as an assumption.

## Extracting the review kit

Save [the pinned Round 5 note](https://raw.githubusercontent.com/bigdog69-lab/left-to-solve-biology/57fc0f28c803768bbd9a9071d11a893dcdf441b5/notes/hodgkin-huxley-fold-of-cycles/bigdog69-lab-5.md), [the pinned Round 6 note](https://raw.githubusercontent.com/bigdog69-lab/left-to-solve-biology/1241da58bc56a90627db06f5f3de34b2fa7adf78/notes/hodgkin-huxley-fold-of-cycles/bigdog69-lab-6.md), [the pinned Round 7 note](https://raw.githubusercontent.com/bigdog69-lab/left-to-solve-biology/1c5af8d6cbe328bd1e90af3365bce68b824b5a3c/notes/hodgkin-huxley-fold-of-cycles/bigdog69-lab-7.md) and this raw file as `R5.md`, `R6.md`, `R7.md` and `R8.md`, preserving UTF-8 bytes. Save the following script as `extract.py`. Run `python3 -I extract.py R5.md R6.md R7.md R8.md kit`. It checks the three earlier notes against pinned hashes and extracts the 80 required non-generated Lean sources, the chart notice, and two generator files from them. Inspect the extracted source and use the resulting directory as `KIT` above. Both extraction and regeneration work offline.

```python
"""Extract and checksum the review bundle without running any supplied program."""
from pathlib import Path
from hashlib import sha256
import re, sys
r5,r6,r7,r8,root = map(Path,sys.argv[1:])
sha = lambda buf: sha256(buf).hexdigest()
pins = ('603d1028b056e4e4e1fabbe281200d9aeb03ec903a79d240c785198239c5d3e5',
        'f46e9924a125bdb25206f5f6f343899bda80c8d855bfae991e3f534f5eb6a554',
        '4a1d31ecc7e0f1dd30f469fc9b807f1acbf435704dc6a983109eb6485a8e81ca')
if (sha(r5.read_bytes()),sha(r6.read_bytes()),sha(r7.read_bytes())) != pins:
    raise ValueError('check earlier raw note versions')
root.mkdir()
def read(path,tag):
    data = path.read_bytes()
    rx = rb'(?m)^<!-- R'+tag+rb' ((?:[a-z]+/)?[A-Za-z0-9_][A-Za-z0-9_.-]*) (\d+) ([0-9a-f]{64}) -->\n'
    for m in re.finditer(rx,data):
        buf = data[m.end():m.end()+int(m[2])]
        name = m[1].decode()
        if sha(buf) != m[3].decode():
            raise ValueError(name)
        yield name,buf
def put(name,buf):
    path=root/name
    path.parent.mkdir(exist_ok=True)
    with path.open('xb') as f:
        f.write(buf)
for name,buf in read(r8,b'8'):
    put(name,buf)
wanted=set((root/'prior.txt').read_text().split())
for path,tag in [(r5,b'5'),(r6,b'6'),(r7,b'7')]:
    for name,buf in read(path,tag):
        if name in wanted:
            put(name,buf)
            wanted.remove(name)
if wanted:
    raise ValueError(wanted)
for line in (root/'source.sha256').read_text().splitlines():
    val,name=line.split()
    if not re.fullmatch(r'(?:[a-z]+/)?[A-Za-z0-9_][A-Za-z0-9_.-]*',name):
        raise ValueError(name)
    if sha((root/name).read_bytes())!=val:
        raise ValueError(name)
print('Checksums match. Inspect source, then run regenerate.py inside',root)

```

## Source appendix

### `formal/RoundEight.lean`

````lean
<!-- R8 formal/RoundEight.lean 1840 3d0e29fb176846c86cf4d5952c643bc6817eb083cf83e2f82757c1cb470639a5 -->
import Strip9
import StripMap8
import Reject8

/-!
# Region 9 to region 10, including the two boundary faces
The first three theorems use no covering hypotheses.
The last result is the reduction of the entropy problem to the other edges.
-/
noncomputable section
namespace HH8
open HH26 HHSection HHHit Set

/-- Every launch in the closed cube returns. The same upward hit realizes
all strict bounds, and all previous positive-time contacts point down. -/
theorem full_strip :
    ∀ q ∈ cube, ∃ t, First (tilt 9 q) t ∧ |t-T 9| < eta ∧
      let y := HH26.inv 10 (flow J0 (tilt 9 q,t))
      |y.1 - 3/2*q.1| < 1/2 ∧ |y.2.1| < 1 ∧ |y.2.2| < 1 :=
  strip9

theorem path_crossing : Crossing 9 10 := crosses9 strip9
theorem family_of_crossings : StripMap 9 10 := stripMap9 strip9

/-- The next graph obligation explicitly excludes the verified edge. -/
def Remaining : Prop :=
  ∀ i j, HH.Edge i j → (i,j) ≠ (9,10) → TiltedEdge i j

theorem complete_graph (h : Remaining) : Tilted := by
  intro i j ij
  by_cases done : (i,j) = ((9:ℤ),(10:ℤ))
  · obtain ⟨rfl,rfl⟩ := Prod.mk.inj done
    exact strip9
  exact h i j ij done

theorem conditional_entropy (h : Remaining) :
    IsCompact invariant ∧ P '' invariant = invariant ∧
    InjOn P invariant ∧ ContinuousOn P invariant ∧ ContinuousOn HH26.clock invariant ∧
    (∀ x ∈ invariant, Starts x ∧ 15 < HH26.clock x ∧ HH26.clock x < 19) ∧
    0 < (Real.log rate : EReal) ∧ (Real.log rate : EReal) ≤ Dynamics.coverEntropy P invariant :=
  (complete_graph h).chaos
end HH8

#check HH8.full_strip
#check HH8.path_crossing
#check HH8.family_of_crossings
#check HH8.conditional_entropy
#print axioms HH8.strip9
#print axioms HH8.full_strip
#print axioms HH8.path_crossing
#print axioms HH8.family_of_crossings
#print axioms HH8.conditional_entropy

````

### `chain8.py`

````python
<!-- R8 chain8.py 1564 4b5a9dab3799367d072ce573b972ce7efa142265ecc8f00e51a955d223f131ed -->
from pathlib import Path
out=Path(__file__).resolve().parent/'formal'
letters='ABCDEFGHIJKLMNOP'
def active(k):
    return f'active {k} p{k} fr{k}'
for d,l in enumerate(letters):
    lines=[f'import Jac8{l}',f'import Check8{l}',f'import Run9{l}','import Transport8','import JBound8','','namespace HH8','open HHTrial','set_option maxHeartbeats 2500000','set_option maxRecDepth 20000','']
    first=d*16
    start='' if d==0 else f' (h{first} : {active(first)})'
    end='HH26.TiltedEdge 9 10' if d==15 else active(first+16)
    lines.append(f'theorem block{l}{start} : {end} := by')
    if d==0:lines.append('  have h0 : active 0 p0 fr0 := begin9 (by decide +kernel)')
    for j in range(first,first+16):
        args=f'h{j} audit{j} an{j} bx{j} (j_bound audit{j} an{j} bx{j} jac{j}) ctl{j}'
        if j<255:lines.append(f'  have h{j+1} : {active(j+1)} := carry {args} ln{j} side{j}')
        else:lines.append(f'  exact complete9 {args} (by decide +kernel)')
    if d<15:lines.append(f'  exact h{first+16}')
    (out/f'Chain8{l}.lean').write_text('\n'.join(lines+['end HH8',f'#print axioms HH8.block{l}','']))
lines=[f'import Chain8{l}' for l in letters]
lines+=['','/-! # The complete ninth strip at the specified current -/','namespace HH8','',
    'theorem strip9 : HH26.TiltedEdge 9 10 := by','  have h16 := blockA']
for i,l in enumerate(letters[1:-1],1):
    lines.append(f'  have h{16*i+16} := block{l} h{16*i}')
lines+=['  exact blockP h240','end HH8','','#check HH8.strip9','#print axioms HH8.strip9','']
(out/'Strip9.lean').write_text('\n'.join(lines))


````

### `check.py`

````python
<!-- R8 check.py 2171 32839fdb3b2c2eb3f456b5f6b151582125062bed40184cb403ca80f570e4c130 -->
"""Run with lake env python3 -I /absolute/path/to/check.py from the pinned mathlib checkout."""
import concurrent.futures as cf
import os, re, subprocess as sp, sys
from pathlib import Path
from graphlib import TopologicalSorter

src = Path(__file__).resolve().parent / 'formal'
os.environ['LEAN_PATH'] = os.pathsep.join([str(src), os.environ['LEAN_PATH']])
os.environ['LEAN_NUM_THREADS'] = '1'
def call(args):
    return sp.run(args, cwd=src, text=True, stdout=sp.PIPE, stderr=sp.STDOUT)
def report(r):
    print(r.stdout, end='', flush=True)
    r.check_returncode()
    if 'sorryAx' in r.stdout or 'declaration uses' in r.stdout:
        raise SystemExit('Unresolved proof')
report(call(['lean', '--version']))
mods = {p.stem:p for p in src.glob('*.lean')}
deps = {}
for name, p in sorted(mods.items()):
    deps[name] = set(re.findall(r'^import (\w+)', p.read_text(), flags=re.M)) & mods.keys()
def build(name):
    fn = name + '.olean'
    if '--resume' in sys.argv and (src/fn).is_file():
        t = (src/fn).stat().st_mtime_ns
        if all(p.stat().st_mtime_ns < t for p in [mods[name]] + [src/(d+'.olean') for d in deps[name]]):
            return None
    return call(['lean','-s65536','-DwarningAsError=true','-o',fn,name+'.lean'])
g = TopologicalSorter(deps)
g.prepare()
order, running = [], {}
with cf.ThreadPoolExecutor(max_workers=int(os.environ.get('JOBS','2'))) as pool:
    while g.is_active():
        for name in sorted(g.get_ready()):
            running[pool.submit(build,name)] = name
        for done in cf.wait(running, return_when=cf.FIRST_COMPLETED).done:
            name = running.pop(done)
            result = done.result()
            print(('compiled ' if result else 'cached ') + name, flush=True)
            if result:
                report(result)
            order.append(name)
            g.done(name)
print('PASS',len(order),'modules',flush=True)
if '--compile-only' not in sys.argv:
    # Keep the peak size of the replay process down when loading the packet data.
    for j in range(0,len(order),16):
        report(call(['leanchecker','-v',*order[j:j+16]]))
    print('PASS kernel replay of',len(order),'modules',flush=True)

````

### `controls.py`

````python
<!-- R8 controls.py 975 bfb04c4dfe246031b83c1241451ee2aa73bc99107453064fcf3a490f62e3e33e -->
"""Emit all 256 kernel checked matrix, tube, endpoint and wrapping tests."""
from pathlib import Path
from string import ascii_uppercase

def generate(folder):
    blocks = ascii_uppercase[:16]
    for k,letter in enumerate(blocks):
        lines = ["import Control8","import Raw8"+letter]
        if k+1 < len(blocks):
            lines.append("import Raw8"+blocks[k+1])
        lines += ["","set_option maxHeartbeats 0","set_option maxRecDepth 16000",
                  "namespace HH8",""]
        for i in range(16*k, 16*k+16):
            last = "true" if i == 255 else "false"
            args = " ".join(f"{name}{i}" for name in ("jj","ff","mm","cc","cp","ww","ee","ex"))
            lines.append(f"theorem ctl{i} : control {last} fr{i} fr{i+1} {args} = true := by decide +kernel")
        lines += ["","end HH8",""]
        (folder/f"Check8{letter}.lean").write_text("\n".join(lines))

if __name__ == "__main__":
    generate(Path(__file__).resolve().parent/"formal")

````

### `emit.py`

````python
<!-- R8 emit.py 1169 d258efce18e870b34b3ca4f6e24dbef3f7b0472c91dde3590d5f5f6440eb9c32 -->
from pathlib import Path
import json,sys,string
root=Path(__file__).resolve().parent
letters=string.ascii_uppercase[:16]
def ls(a): return '['+','.join(map(str,a))+']'
def v(a):return '!'+ls(a)
def m(a):return v([v(r) for r in a])
def p(a):return v([v([ls(e) for e in r]) for r in a])
def frame(w):
    return '⟨'+','.join([m(w['V']),m(w['D']),v(w['R']),v(w['r'])])+'⟩'
def data(rows,folder):
    assert len(rows)==256
    for d,l in enumerate(letters):
        s='import Polys8\nimport Wrap8\n\nnamespace HH8\n'
        for j in range(16*d,16*d+16):
            row=rows[j]
            if j:assert row['frame']==rows[j-1]['next']
            s+=f'def fr{j} : Frame := '+frame(row['frame'])+'\n'
            for key,k,ty,t in [('J','jj','PM',p),('F','ff','PM',p),('M','mm','IM',m),('C','cc','IM',m),('Cp','cp','IM',m),('W','ww','IV',v),('E','ee','IV',v),('e','ex','IV',v)]:
                s+=f'def {k}{j} : {ty} := '+t(row[key])+'\n'
        if d==15:s+='def fr256 : Frame := '+frame(rows[-1]['next'])+'\n'
        (folder/f'Raw8{l}.lean').write_text(s+'end HH8\n')
if __name__=='__main__':
    data(json.loads((root/'num/data8.json').read_text()),root/'formal')


````

### `formal/Base8.lean`

````lean
<!-- R8 formal/Base8.lean 494 40bec1dec2b81dc81ea09cfcfe32fe4197226eaa0f6fb3f78dde42fa70f44932 -->
import GramTilt
import Journey
import Certified
namespace HH8
def S : ℤ := 10^18
def A : ℤ := 10^30
abbrev IV := Fin 4 → ℤ
abbrev IM := Fin 4 → IV
abbrev IV3 := Fin 4 → Fin 3 → ℤ
abbrev RV := Fin 4 → ℝ
abbrev RM := Matrix (Fin 4) (Fin 4) ℝ
noncomputable def vec (x : IV) : RV := fun i => (x i : ℝ)/A
noncomputable def mat (x : IM) : RM := Matrix.of fun i j => (x i j:ℝ)/S
theorem hS : (0:ℝ) < S := by norm_num [S]
theorem hA : (0:ℝ) < A := by norm_num [A]
end HH8

````

### `formal/Box8.lean`

````lean
<!-- R8 formal/Box8.lean 4469 b2e2cb69be864f0315b27a37d7bd8065e1098790c1042ace4e3fa99ad7b1b22c -->
import NSlope8

/-!
# Domain of the field expansion and the potassium slope test

The coefficient sum bounds the voltage displacement from each constant
term throughout the full time window. Where the argument of ψ is not
provably separated from zero, require the small-argument expansion.
-/
namespace HH8
open Set HHPacked

def nearN (p : HHTrial.Packet) : Bool :=
  decide (|10*HHTrial.S - p.y.u.headD 0| < HHPacked.mass p.y.u.tail + HHTrial.S)

private def encloses (a : HHTrial.P) (l r : ℤ) : Prop :=
  l*HHTrial.S ≤ 100*(a.headD 0 - mass a.tail) ∧
    100*(a.headD 0 + mass a.tail) ≤ r*HHTrial.S

private instance (a : HHTrial.P) (l r : ℤ) : Decidable (encloses a l r) := by
  unfold encloses; infer_instance

def boxOK (p : HHTrial.Packet) : Bool :=
  decide (encloses p.y.u (-400) 1400 ∧ encloses p.y.m 0 24 ∧
    encloses p.y.n 0 49 ∧ encloses p.y.h 0 49 ∧
    10^38 ≤ p.D ∧ (nearN p = true →
      2*(|10*HHTrial.S - p.y.u.headD 0| + mass p.y.u.tail) ≤ 5*HHTrial.S))

variable {p : HHTrial.Packet} {s : ℝ}

private theorem enclosed {a : HHTrial.P} {l r : ℤ}
    (ok : encloses a l r) (hs : s ∈ Icc (0:ℝ) (1/16)) :
    (l:ℝ)/100 ≤ HHTrial.atP a s ∧ HHTrial.atP a s ≤ (r:ℝ)/100 := by
  have lo : (l:ℝ)*HHTrial.S ≤ 100*((a.headD 0:ℝ) - mass a.tail) := by
    exact_mod_cast ok.1
  have hi : 100*((a.headD 0:ℝ) + mass a.tail) ≤ (r:ℝ)*HHTrial.S := by
    exact_mod_cast ok.2
  obtain ⟨u,v⟩ := abs_le.mp (HHTrial.approx a hs)
  have h : (0:ℝ) < 100 := by norm_num
  rw [HHTrial.atP,div_le_div_iff₀ h HHTrial.pos,div_le_div_iff₀ HHTrial.pos h]
  constructor <;> linarith only [lo,hi,u,v]

private theorem slope_region
    (ok : nearN p = true →
      2*(|10*HHTrial.S - p.y.u.headD 0| + mass p.y.u.tail) ≤ 5*HHTrial.S)
    (hs : s ∈ Icc (0:ℝ) (1/16)) :
    if nearN p then |(10 - p.ref s 0)/10| ≤ 1/4 else 1/10 ≤ |(10 - p.ref s 0)/10| := by
  let a := p.y.u
  have h : |(10 - p.ref s 0)/10| =
      |10*(HHTrial.S:ℝ) - curve (s*16) a| / HHTrial.S / 10 := by
    change |(10 - HHTrial.atP a s)/10| = _
    have eq : 10 - HHTrial.atP a s = (10*(HHTrial.S:ℝ) - curve (s*16) a) / HHTrial.S := by
      rw [sub_div,mul_div_cancel_right₀ _ HHTrial.pos.ne',HHTrial.atP]
    rw [eq,abs_div,abs_div,abs_of_pos HHTrial.pos,abs_of_pos (show (0:ℝ) < 10 by norm_num)]
  have h10 : (0:ℝ) < 10 := by norm_num
  have b := HHTrial.approx a hs
  rw [h]
  split
  · rename_i near
    have t : 2*(|10*(HHTrial.S:ℝ) - (a.headD 0:ℝ)| + mass a.tail) ≤ 5*HHTrial.S := by
      exact_mod_cast ok near
    rw [div_le_iff₀ h10,div_le_iff₀ HHTrial.pos]
    rw [abs_sub_comm] at b
    have e := (abs_sub_le (10*(HHTrial.S:ℝ)) (a.headD 0) (curve (s*16) a)).trans (add_le_add le_rfl b)
    linarith only [e,t]
  · rename_i far
    simp only [nearN,decide_eq_true_eq,not_lt] at far
    have t : (mass a.tail:ℝ) + HHTrial.S ≤ |10*(HHTrial.S:ℝ) - (a.headD 0:ℝ)| := by
      exact_mod_cast far
    rw [le_div_iff₀ h10,le_div_iff₀ HHTrial.pos]
    have e := (abs_sub_le (10*(HHTrial.S:ℝ)) (curve (s*16) a) (a.headD 0)).trans (add_le_add le_rfl b)
    linarith only [e,t]

theorem box_sound (ok : boxOK p = true) (hs : s ∈ Icc (0:ℝ) (1/16)) :
    FieldBox (p.ref s) ∧
    (if nearN p then |(10 - p.ref s 0)/10| ≤ 1/4 else 1/10 ≤ |(10 - p.ref s 0)/10|) ∧
    10^38 ≤ p.D := by
  unfold boxOK at ok
  obtain ⟨u,m,n,h,d,r⟩ := of_decide_eq_true ok
  refine ⟨?_,slope_region r hs,d⟩
  have a := enclosed u hs
  have b := enclosed m hs
  have c := enclosed n hs
  have e := enclosed h hs
  norm_num at a b c e
  change -4 ≤ HHTrial.atP p.y.u s ∧ HHTrial.atP p.y.u s ≤ 14 ∧
    0 ≤ HHTrial.atP p.y.m s ∧ HHTrial.atP p.y.m s ≤ 24/100 ∧
    0 ≤ HHTrial.atP p.y.n s ∧ HHTrial.atP p.y.n s ≤ 49/100 ∧
    0 ≤ HHTrial.atP p.y.h s ∧ HHTrial.atP p.y.h s ≤ 49/100
  norm_num
  exact ⟨a.1,a.2,b.1,b.2,c.1,c.2,e.1,e.2⟩

theorem resid8 (ok : HHTrial.audit p = true) (an : HHTrial.anOK p.y.u p.e.an p.r.an p.D = true)
    (h : 10^38 ≤ p.D) : ∀ s ∈ Icc (0:ℝ) (1/16), ∀ i,
    |HHField.field HH26.J0 (p.ref s) i - p.vel s i| ≤ 1/10^29 := by
  have big : (10:ℝ)^38 ≤ p.D := by exact_mod_cast h
  have d : (0:ℝ) < p.D := lt_of_lt_of_le (by norm_num) big
  intro t ht i
  exact (HHTrial.audit_residual ok an t ht i).trans
    ((div_le_iff₀ d).mpr (by linarith only [big]))

end HH8
#print axioms HH8.box_sound
#print axioms HH8.resid8

````

### `formal/Budget8.lean`

````lean
<!-- R8 formal/Budget8.lean 4182 63c41422a26a2432b9b00f36417442c27dd5a53f62b31104e09bf2c229ea7a3b -->
import Tol8
import FieldDefs8
import HitInput8

/-! # Integer checks on each comparison tube
All rows are checked in units of 10⁻⁶³. The common scale allows exact
comparison without integer division or directed-rounding hypotheses.
-/
namespace HH8
namespace Budget
def unit : ℤ := 10^63
def sc (x : ℤ) : ℤ := 10^33*x
def line (M : IM) (v : IV) (i : Fin 4) : ℤ :=
  10^15*(M i 0*v 0 + (M i 1*v 1 + (M i 2*v 2 + M i 3*v 3)))
def j : IM := fun i _ => if i=0 then 10^11 else 10^8
def f : IM := fun _ _ => 5*10^9
def nonlin (w : IV) : IV :=
  let u:=w 0
  let m:=w 1
  let n:=w 2
  let h:=w 3
  ![1000*(6000*m*m + 3000*m*h + 12*m*u + 2*h*u + 1500*n*n + 18*n*u),
    80*u*u + 500*u*m, 6*u*u + 20*u*n + 10^21*u, 10*u*u + 100*u*h]
def rem (w0 W : IV) (i : Fin 4) : ℤ :=
  10^34 + nonlin W i + line j W i + line f w0 i
def vlimit : IV := ![5*10^58,5*10^56,10^56,10^56]

theorem pos : (0:ℝ) < unit := by norm_num [unit]
noncomputable def val (x : ℤ) : ℝ := (x:ℝ)/unit
theorem mono {x y : ℤ} (h : x ≤ y) : val x ≤ val y :=
  div_le_div_of_nonneg_right (by exact_mod_cast h) pos.le
theorem strict {x y : ℤ} (h : x < y) : val x < val y :=
  (div_lt_div_iff_of_pos_right pos).mpr (by exact_mod_cast h)
theorem plus (x y : ℤ) : val (x+y) = val x + val y := by simp [val,add_div]
theorem scaled (v : IV) (i : Fin 4) : val (sc (v i)) = vec v i := by
  simp only [val,sc,vec,unit,A]
  push_cast
  ring
theorem rows (M : IM) (v : IV) (i : Fin 4) :
    val (line M v i) = ∑ k, mat M i k * vec v k := by
  simp [val,line,mat,vec,S,A,unit,Fin.sum_univ_succ]
  ring
theorem jac : mat j = jtol := by
  ext i k
  simp only [mat,j,jtol,Matrix.of_apply,S]
  split <;> norm_num
theorem deferr : mat f = ftol := by
  ext i k
  norm_num [mat,f,ftol,S]
theorem nonlin_val (W : IV) (i : Fin 4) : val (nonlin W i) = nonlinear (vec W) i := by
  fin_cases i <;> simp [nonlin,nonlinear,vec,val,A,unit] <;> ring
theorem rem_val (w0 W : IV) (i : Fin 4) :
    val (rem w0 W i) = 1/10^29 + nonlinear (vec W) i +
      (∑ k, jtol i k * vec W k) + (∑ k, ftol i k * vec w0 k) := by
  simp only [rem,plus,nonlin_val,rows,jac,deferr]
  norm_num [val,unit]
theorem limited (i : Fin 4) : val (vlimit i) = vtol i := by
  fin_cases i <;> norm_num [val,vlimit,vtol,unit]
end Budget
open Budget

def budgetOK (last : Bool) (J F : PM) (w0 W E : IV) : Bool :=
  decide (sc (W 0) ≤ 10^58 ∧ line (mag J) W 0 + rem w0 W 0 ≤ 125*10^60 ∧
    ∀ i, 0 ≤ w0 i ∧ 0 ≤ W i ∧ sc (W i) ≤ 10^61 ∧ 0 < E i ∧
    line (mag F) w0 i + sc (E i) < sc (W i) ∧
    line (mag J) E i + rem w0 W i < 16 * sc (E i) ∧
    (last = true → line (mag J) W i + rem w0 W i ≤ vlimit i))

theorem budget_sound {last J F w0 W E} (h : budgetOK last J F w0 W E = true) :
    ∃ R : RV, (∀ i, 0 < vec E i) ∧
      (∀ i, (∑ j, mat (mag F) i j * vec w0 j) + vec E i < vec W i) ∧
      (∀ i, (∑ j, mat (mag J) i j * vec E j) + R i < 16 * vec E i) ∧
      (∀ i, vec W i ≤ 1/100) ∧
      (∀ i, 1/10^29 + nonlinear (vec W) i + (∑ j, jtol i j * vec W j) +
         (∑ j, ftol i j * vec w0 j) ≤ R i) ∧ vec W 0 ≤ 1/10^5 ∧
      (∑ j, mat (mag J) 0 j * vec W j) + R 0 ≤ 1/8 ∧
      (last = true → ∀ i, (∑ j, mat (mag J) i j * vec W j) + R i ≤ vtol i) := by
  unfold budgetOK at h
  obtain ⟨vol,rate,b⟩ := of_decide_eq_true h
  refine ⟨fun i => val (rem w0 W i),fun i => ?_,fun i => ?_,fun i => ?_,fun i => ?_,
    fun i => (rem_val w0 W i).symm.le,?_,?_,fun endpt i => ?_⟩
  · exact div_pos (by exact_mod_cast (b i).2.2.2.1) hA
  · simpa only [plus,rows,scaled] using strict (b i).2.2.2.2.1
  · have e : val (16*sc (E i)) = 16*vec E i := by
      rw [← scaled]
      simp only [val,Int.cast_mul,Int.cast_ofNat,mul_div_assoc]
    simpa only [plus,rows,e] using strict (b i).2.2.2.2.2.1
  · rw [← scaled]
    exact (mono (b i).2.2.1).trans_eq (by norm_num [val,unit])
  · rw [← scaled]
    exact (mono vol).trans_eq (by norm_num [val,unit])
  · rw [← rows,← plus]
    exact (mono rate).trans_eq (by norm_num [val,unit])
  · rw [← rows,← plus,← limited]
    exact mono ((b i).2.2.2.2.2.2 endpt)
end HH8
#print axioms HH8.budget_sound

````

### `formal/Control8.lean`

````lean
<!-- R8 formal/Control8.lean 336 18fa34656cc83ad5ea639c4c48672712f41f4595c77b24b02cd14c02061832a3 -->
import FCheck8
import Budget8
import End8
import Wrap8

/-! # Integer certificate for one link between two signed frames -/
namespace HH8

def control (last : Bool) (w v : Frame) (J F : PM) (M C Cp : IM) (W E e : IV) : Bool :=
  fOK J F && budgetOK last J F w.width W E &&
    endOK last F M w.width E e && wrapOK w v M C Cp e

end HH8

````

### `formal/Decays8.lean`

````lean
<!-- R8 formal/Decays8.lean 5281 f8b39a1a88022b79543f8c32972068a6c3b14148bab03016e2fae645688de486 -->
import FieldDefs8

/-! # Quadratic bounds for the exponential and logistic gating rates -/

noncomputable section
namespace HH8
open HHField Real

private theorem decay_bound {f : ℝ → ℝ} {a k B C u d : ℝ}
    (form : ∀ v, f v = a*exp (-v/k)) (ha : 0 ≤ a) (hk : 16 ≤ k)
    (coef : (a*(4/3))/k^2 ≤ B) (sl : B/100 + a*(4/3)/k ≤ C)
    (hu : -4 ≤ u) (hd : |d| ≤ 1/100) :
    |f (u+d)-f u-(-f u/k)*d| ≤ B*d^2 ∧ |f (u+d)-f u| ≤ C*|d| := by
  have kp : 0 < k := by linarith only [hk]
  have fx : |f u| ≤ a*(4/3) := by
    rw [form,abs_of_nonneg (mul_nonneg ha (exp_pos _).le)]
    apply mul_le_mul_of_nonneg_left _ ha
    apply (exp_le_exp.mpr (show -u/k ≤ 1/4 from
      (div_le_iff₀ kp).mpr (by linarith only [hu,hk]))).trans
    exact (exp_bound_div_one_sub_of_interval (by norm_num : (0:ℝ) ≤ 1/4)
      (by norm_num)).trans (by norm_num)
  have bp : 0 ≤ B := le_trans (by positivity) coef
  have small : |-d/k| ≤ 1 := by
    rw [abs_div,abs_neg,abs_of_pos kp,div_le_iff₀ kp]
    linarith only [hd,hk]
  have eq : f (u+d)-f u-(-f u/k)*d = f u * (exp (-d/k) - 1 - -d/k) := by
    rw [form,form,show -(u+d)/k = -u/k + -d/k by ring,exp_add]
    ring
  have l : |f (u+d)-f u-(-f u/k)*d| ≤ B*d^2 := by
    rw [eq,abs_mul]
    apply (mul_le_mul fx (abs_exp_sub_one_sub_id_le small) (abs_nonneg _)
      (by positivity)).trans
    rw [show a*(4/3)*(-d/k)^2 = a*(4/3)/k^2*d^2 by ring]
    exact mul_le_mul_of_nonneg_right coef (sq_nonneg _)
  have b : d^2 ≤ 1/100*|d| := by
    rw [← sq_abs,sq]
    exact mul_le_mul_of_nonneg_right hd (abs_nonneg _)
  refine ⟨l,?_⟩
  have tri := abs_add_le (f (u+d)-f u-(-f u/k)*d) ((-f u/k)*d)
  rw [sub_add_cancel,abs_mul,abs_div,abs_neg,abs_of_pos kp] at tri
  apply tri.trans
  apply (add_le_add (l.trans (mul_le_mul_of_nonneg_left b bp))
    (mul_le_mul_of_nonneg_right (div_le_div_of_nonneg_right fx kp.le) (abs_nonneg d))).trans
  rw [show B*(1/100*|d|) + a*(4/3)/k*|d| = (B/100 + a*(4/3)/k)*|d| by ring]
  exact mul_le_mul_of_nonneg_right sl (abs_nonneg _)

theorem bm_delta {u d : ℝ} (hu : -4 ≤ u) (hd : |d| ≤ 1/100) :
    |bm (u+d)-bm u-(-bm u/18)*d| ≤ 2/100*d^2 ∧ |bm (u+d)-bm u| ≤ 4/10*|d| :=
  decay_bound (a:=4) (fun _ => rfl) (by norm_num) (by norm_num) (by norm_num) (by norm_num) hu hd

theorem bn_delta {u d : ℝ} (hu : -4 ≤ u) (hd : |d| ≤ 1/100) :
    |bn (u+d)-bn u-(-bn u/80)*d| ≤ 1/1000*d^2 ∧ |bn (u+d)-bn u| ≤ 1/100*|d| :=
  decay_bound (a:=1/8) (fun _ => by unfold bn; ring) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) hu hd

theorem ah_delta {u d : ℝ} (hu : -4 ≤ u) (hd : |d| ≤ 1/100) :
    |ah (u+d)-ah u-(-ah u/20)*d| ≤ 1/1000*d^2 ∧ |ah (u+d)-ah u| ≤ 1/100*|d| :=
  decay_bound (a:=7/100) (fun _ => rfl) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) hu hd

theorem bh_unit (u : ℝ) : 0 ≤ bh u ∧ bh u ≤ 1 := by
  unfold bh HHRates.logistic
  exact ⟨by positivity,inv_le_one_of_one_le₀ (le_add_of_nonneg_right (exp_pos _).le)⟩

private def dbh (u : ℝ) := bh u * (1-bh u) / 10

private theorem dbh_der (u : ℝ) : HasDerivAt bh (dbh u) u := by
  have h := ((((hasDerivAt_id' u).const_sub 30).div_const 10).exp.const_add 1).inv
    (by dsimp; positivity)
  have eq : dbh u = -(exp ((30-u)/10)*(-1/10)) / (1+exp ((30-u)/10))^2 := by
    unfold dbh bh HHRates.logistic
    field_simp
    ring
  rw [eq]
  exact h

private theorem dbh_lip (u v : ℝ) : |dbh v - dbh u| ≤ 1/400 * |v-u| := by
  have a : |1-bh u-bh v| ≤ 1 := by
    obtain ⟨l,h⟩ := bh_unit u
    obtain ⟨s,t⟩ := bh_unit v
    exact abs_le.mpr ⟨by linarith only [h,t],by linarith only [l,s]⟩
  rw [show dbh v - dbh u = (bh v - bh u)*(1-bh u-bh v)/10 by unfold dbh;ring,
    abs_div,abs_mul,abs_of_pos (by norm_num : (0:ℝ)<10)]
  apply (div_le_div_of_nonneg_right (mul_le_mul (bh_lip v u) a (abs_nonneg _)
    (by positivity)) (by norm_num : (0:ℝ) ≤ 10)).trans
  exact le_of_eq (by ring)

theorem bh_delta {u d : ℝ} (_hd : |d| ≤ 1/100) :
    |bh (u+d)-bh u- (bh u*(1-bh u)/10)*d| ≤ 9/1000*d^2 := by
  have c : Continuous bh := continuous_iff_continuousAt.mpr fun z => (dbh_der z).continuousAt
  have e : ∃ w, |w-u| ≤ |d| ∧ bh (u+d) - bh u = dbh w * d := by
    rcases lt_trichotomy u (u+d) with h|h|h
    · obtain ⟨w,hw,t⟩ := exists_hasDerivAt_eq_slope bh dbh h c.continuousOn (fun z _ => dbh_der z)
      rw [eq_div_iff (sub_pos.mpr h).ne',add_sub_cancel_left] at t
      refine ⟨w,?_,t.symm⟩
      rw [abs_of_nonneg (sub_nonneg.mpr hw.1.le)]
      linarith only [hw.2,le_abs_self d]
    · have hd : d = 0 := by linarith
      exact ⟨u,by simp [hd]⟩
    · obtain ⟨w,hw,t⟩ := exists_hasDerivAt_eq_slope bh dbh h c.continuousOn (fun z _ => dbh_der z)
      rw [eq_div_iff (sub_pos.mpr h).ne'] at t
      refine ⟨w,?_,by linarith only [t]⟩
      rw [abs_of_nonpos (sub_nonpos.mpr hw.2.le)]
      linarith only [hw.1,neg_le_abs d]
  obtain ⟨w,b,t⟩ := e
  change |bh (u+d)-bh u-dbh u*d| ≤ _
  rw [t,← sub_mul,abs_mul]
  have k : |dbh w - dbh u| ≤ 9/1000 * |d| := (dbh_lip u w).trans
    (mul_le_mul (by norm_num) b (abs_nonneg _) (by norm_num))
  exact (mul_le_mul_of_nonneg_right k (abs_nonneg _)).trans_eq (by rw [mul_assoc,← sq,sq_abs])

end HH8
#print axioms HH8.bh_delta


````

### `formal/End8.lean`

````lean
<!-- R8 formal/End8.lean 3968 830a1a5fb70f62e6f2cdc37e4a1e8fce0ddd55f27ea5e9565d0ac5c752699e2e -->
import Polys8
import Horner

/-!
# Evaluation of the signed transition matrix

At ordinary endpoints the normalized argument is exactly one.
For the final window it is an exact dyadic in the open unit interval.
Each entry is evaluated by integer Horner bounds and the rounding
allowance is charged against the entire possible incoming vector.
-/
namespace HH8
open Matrix HHPacked

namespace Eval

def tick : ℤ := 16 * HH26.grid 15979933134836772223501442 - 255 * HH26.S

theorem clock :
    (HH26.T 9 - HHTrial.time 255) * 16 * HH26.S = (tick:ℝ) := by
  change (HH26.val (HH26.grid 15979933134836772223501442) - HHTrial.time 255) *
    16 * HH26.S = (tick:ℝ)
  norm_num [HH26.val, HH26.S, HHTrial.time, HH26.grid, tick]

def entryOK (f : List ℤ) (u : ℤ) : Bool :=
  let b := HHTrial.horner tick tick HH26.S f
  decide ((u - 10^6) * b.scale ≤ b.lo ∧ b.hi ≤ (u + 10^6) * b.scale)

theorem entry {f : List ℤ} {u : ℤ} (ok : entryOK f u = true) :
    |curve ((HH26.T 9 - HHTrial.time 255)*16) f / (S:ℝ) - (u:ℝ)/S| ≤ 1/10^12 := by
  have h := HHTrial.horner_sound f (a := tick) (b := tick) (d := HH26.S)
     (by decide +kernel) (by decide +kernel) clock.ge clock.le
  let b := HHTrial.horner tick tick HH26.S f
  unfold entryOK at ok
  have a : ((u - 10^6) * b.scale ≤ b.lo ∧ b.hi ≤ (u + 10^6) * b.scale) :=
    of_decide_eq_true ok
  have l : ((u:ℝ)-10^6) * b.scale ≤ (b.lo:ℝ) := by exact_mod_cast a.1
  have r : (b.hi:ℝ) ≤ ((u:ℝ)+10^6) * b.scale := by exact_mod_cast a.2
  have l' := le_of_mul_le_mul_right (l.trans h.2.1) h.1
  have r' := le_of_mul_le_mul_right (h.2.2.trans r) h.1
  rw [← sub_div,abs_div,abs_of_pos hS,div_le_iff₀ hS]
  rw [show (1:ℝ)/10^12 * S = 10^6 by norm_num [S]]
  exact abs_le.mpr ⟨by linarith only [l'],by linarith only [r']⟩

def total (x : IV) : ℤ := x 0 + (x 1 + (x 2 + x 3))
theorem total_cast (x : IV) :
    (total x : ℝ) / A = ∑ i, vec x i := by
  simp [total,vec,add_div,Fin.sum_univ_succ]

theorem price {E e w0 : IV} {i : Fin 4}
    (h : total w0 ≤ 10^12 * (e i - E i)) :
    vec E i + (∑ j, 1 / 10^12 * vec w0 j) ≤ vec e i := by
  rw [← Finset.mul_sum,←total_cast]
  have c : (total w0 : ℝ) ≤ 10^12 * ((e i:ℝ) - E i) := by exact_mod_cast h
  unfold vec
  rw [←mul_div_assoc,←add_div]
  apply div_le_div_of_nonneg_right _ hA.le
  linarith only [c]

end Eval

def endOK (last : Bool) (F : PM) (M : IM) (w0 E e : IV) : Bool :=
  if last then
    decide (∀ i, Eval.total w0 ≤ 10^12 * (e i - E i) ∧
      ∀ j, Eval.entryOK (F i j) (M i j) = true)
  else
    decide (∀ i, E i ≤ e i ∧ ∀ j, (F i j).sum = M i j)

theorem endpoint {last : Bool} {F : PM} {M : IM} {w0 E e : IV} {z z' : RV}
    (ok : endOK last F M w0 E e = true)
    (h : ∀ i, |z i| ≤ vec w0 i)
    (h' : ∀ i, |z' i - (pm F (if last then HH26.T 9 - HHTrial.time 255 else 1/16) *ᵥ z) i|
      ≤ vec E i) :
    ∀ i, |(z' - mat M *ᵥ z) i| ≤ vec e i := by
  cases last
  · simp only [endOK,Bool.false_eq_true,ite_false,decide_eq_true_eq] at ok
    have eq : pm F (1/16) = mat M := by
      ext i j
      simp only [pm,mat,of_apply,show (1:ℝ)/16*16 = 1 by norm_num,HHTrial.curve_one,(ok i).2 j]
    simp only [Bool.false_eq_true,ite_false,eq] at h'
    exact fun i => (h' i).trans (div_le_div_of_nonneg_right (Int.cast_le.mpr (ok i).1) hA.le)
  · simp only [endOK,ite_true,decide_eq_true_eq] at ok
    intro i
    let G := pm F (HH26.T 9 - HHTrial.time 255)
    have g (j : Fin 4) : |(G - mat M) i j| ≤ 1/10^12 := Eval.entry ((ok i).2 j)
    have eq : z' - mat M *ᵥ z = z' - G *ᵥ z + (G - mat M) *ᵥ z := by
      rw [sub_mulVec]
      abel
    rw [eq,Pi.add_apply]
    apply (abs_add_le _ _).trans
    refine (add_le_add (h' i) ?_).trans (Eval.price (ok i).1)
    apply (HHGram.row_bound h ((G - mat M) i)).trans
    exact Finset.sum_le_sum fun j _ =>
      mul_le_mul_of_nonneg_right (g j) ((abs_nonneg _).trans (h j))

end HH8
#print axioms HH8.endpoint


````

### `formal/FCheck8.lean`

````lean
<!-- R8 formal/FCheck8.lean 2462 de0bfc72eafc39c643fdaa0a4a411a89dd24d1890484ef356a173307415bba88 -->
import Tol8
import Mask8

/-!
# Verification of the local linear response
The proposed matrix F has polynomial entries. Every initial coefficient
is tested against the identity. All residuals of F' = J F are bounded
by integer tests on signed polynomial expressions.
-/
namespace HH8
open Set HHPacked
open scoped Matrix

def fResid (J F : PM) (i j : Fin 4) : Expr :=
  let v := fun (k : Fin 4) => Expr.mul (.data (J i k)) (.data (F k j))
  .add (.mul (.const (16*S)) (.data (prime (F i j))))
    (.mul (.const (-1)) (.add (.add (v 0) (v 1)) (.add (v 2) (v 3))))

def fOK (J F : PM) : Bool :=
  decide (∀ i j : Fin 4, (F i j).headD 0 = (if i = j then S else 0) ∧
    Pack.check 26 (fResid J F i j) (5*10^27) = true)

theorem pm_deriv (F : PM) (s : ℝ) (i j : Fin 4) :
    HasDerivAt (fun r => pm F r i j) (dpm F s i j) s := by
  have h := (prime_deriv (F i j) (s*16)).scomp s ((hasDerivAt_id' s).mul_const 16)
  simpa only [pm,dpm,Matrix.of_apply,Function.comp_def,smul_eq_mul,one_mul,mul_comm]
    using h.div_const (S:ℝ)

theorem pm_mag (F : PM) (s : ℝ) (hs : s ∈ Icc (0:ℝ) (1/16)) (i j : Fin 4) :
    |pm F s i j| ≤ mat (mag F) i j := by
  simp only [pm,mat,mag,Matrix.of_apply,abs_div,abs_of_pos hS]
  exact div_le_div_of_nonneg_right (curve_bound (HHTrial.unit hs) _) hS.le

private theorem id_f {J F : PM} (ok : fOK J F = true) : pm F 0 = 1 := by
  unfold fOK at ok
  ext i j
  have h := ((of_decide_eq_true ok) i j).1
  have c : curve 0 (F i j) = ((F i j).headD 0 : ℤ) := by
    cases F i j <;> simp [curve]
  simp only [pm,Matrix.of_apply,zero_mul,c,h,Matrix.one_apply]
  split <;> simp [hS.ne']

theorem f_sound {J F : PM} (ok : fOK J F = true) :
    pm F 0 = 1 ∧ ∀ s ∈ Icc (0:ℝ) (1/16), ∀ i j,
      |dpm F s i j - (pm J s * pm F s) i j| ≤ ftol i j := by
  refine ⟨id_f ok,?_⟩
  intro s hs i j
  unfold fOK at ok
  have h := Pack.sound (((of_decide_eq_true ok) i j).2) (HHTrial.unit hs)
  have rel : (fResid J F i j).value (s*16) =
      (dpm F s i j - (pm J s * pm F s) i j)*(S:ℝ)^2 := by
    simp only [fResid,Expr.value,dpm,pm,Matrix.mul_apply,Fin.sum_univ_succ,
      Finset.univ_eq_empty,Finset.sum_empty,add_zero,Matrix.of_apply]
    push_cast
    have pos := hS
    field_simp
    ring
  rw [rel,abs_mul,abs_of_pos (sq_pos_of_pos hS)] at h
  exact le_of_mul_le_mul_right (h.trans (by norm_num [S,ftol])) (sq_pos_of_pos hS)

end HH8
#print axioms HH8.f_sound
#print axioms HH8.pm_deriv
#print axioms HH8.pm_mag

````

### `formal/Field8.lean`

````lean
<!-- R8 formal/Field8.lean 1226 1de3c3c092d58990aaa61b570b48cbda272be47798970e0ef111036b60667739 -->
import Gate8
import Voltage8

/-!
# Componentwise nonlinear field defect

The reference state y satisfies the stated physical bounds throughout
one time interval. The displacement z is arbitrary in the given box.
-/
noncomputable section
namespace HH8
open HHField
open scoped Matrix

theorem field_remainder {y z w : RV} {sn : ℝ}
    (box : FieldBox y) (small : ∀ i, w i ≤ 1/100) (hz : ∀ i, |z i| ≤ w i)
    (hs : NSlope ((10-y 0)/10) sn) (J : ℝ) (i : Fin 4) :
    |field J (y+z) i - field J y i - (jac y (farSlope ((25-y 0)/10)) sn *ᵥ z) i| ≤
      nonlinear w i := by
  have b := box
  obtain ⟨ul,uu,ml,mu,nl,nu,hl,hu⟩ := box
  fin_cases i
  · exact voltage_remainder b small hz J _ _
  · simpa [field,Matrix.mulVec,dotProduct,Fin.sum_univ_four,jac,nonlinear] using
      gm_remainder ul uu ml (by linarith only [mu]) (hz 0) (small 0) (hz 1)
  · simpa [field,Matrix.mulVec,dotProduct,Fin.sum_univ_four,jac,nonlinear] using
      gn_remainder ul uu nl (by linarith only [nu]) (hz 0) (small 0) (hz 2) hs
  · simpa [field,Matrix.mulVec,dotProduct,Fin.sum_univ_four,jac,nonlinear] using
      gh_remainder ul hl (by linarith only [hu]) (hz 0) (small 0) (hz 3)

end HH8
#print axioms HH8.field_remainder

````

### `formal/FieldDefs8.lean`

````lean
<!-- R8 formal/FieldDefs8.lean 963 71be336547f3d3e5acfac8593ad35b984e3289341e43714bba0e68cac0d71b48 -->
import Base8

/-! # Linear coefficients in physical voltage and gate units -/
noncomputable section
namespace HH8
open HHRates HHField

def jac (y : RV) (sm sn : ℝ) : RM := Matrix.of ![
  ![-3/10 - 120*y 1^3*y 3 - 36*y 2^4, 360*y 1^2*y 3*(115-y 0),
    -144*y 2^3*(y 0 + 12), 120*y 1^3*(115-y 0)],
  ![-sm*(1-y 1)/10 + bm (y 0)*y 1/18, -am (y 0)-bm (y 0), 0, 0],
  ![-sn*(1-y 2)/100 + bn (y 0)*y 2/80, 0, -an (y 0)-bn (y 0), 0],
  ![-ah (y 0)*(1-y 3)/20 - bh (y 0)*(1-bh (y 0))*y 3/10, 0, 0, -ah (y 0)-bh (y 0)]]

def nonlinear (w : RV) : RV := ![
  6000*w 1^2 + 3000*w 1*w 3 + 12*w 1*w 0 + 2*w 3*w 0 + 1500*w 2^2 + 18*w 2*w 0,
  8/100*w 0^2 + 1/2*w 0*w 1,
  6/1000*w 0^2 + 2/100*w 0*w 2 + 1/10^12*w 0,
  1/100*w 0^2 + 1/10*w 0*w 3]

def FieldBox (y : RV) : Prop :=
  -4 ≤ y 0 ∧ y 0 ≤ 14 ∧
  0 ≤ y 1 ∧ y 1 ≤ 24/100 ∧
  0 ≤ y 2 ∧ y 2 ≤ 49/100 ∧
  0 ≤ y 3 ∧ y 3 ≤ 49/100

def farSlope (z : ℝ) := ψ z * (1 - ψ z - z) / z

end HH8

````

### `formal/Fraction8.lean`

````lean
<!-- R8 formal/Fraction8.lean 3169 e8af795946738275e224a9a00709bfebbd48bf86e0d0553bf0bd62c0dbf9244a -->
import Mask8
import Tol8

/-! Rational polynomial expressions with exact, shared integer denominators. -/
namespace HH8
open HHPacked
structure RP where
  num : Expr
  den : ℕ
  pos : 0 < den

namespace RP
def con (a : ℤ) : RP := ⟨.const a,1,by decide⟩
def frac (a : ℤ) (b : ℕ) (h : 0 < b := by decide) : RP := ⟨.const a,b,h⟩
def center (p : List ℤ) : RP := ⟨.data p, 2^220, by decide +kernel⟩
def coef (p : List ℤ) : RP := ⟨.data p, 10^18, by decide +kernel⟩
def plus (x y : RP) : RP :=
  let l := Nat.lcm x.den y.den
  ⟨.add (.mul (.const (l / x.den : ℕ)) x.num) (.mul (.const (l / y.den : ℕ)) y.num),
    l,Nat.lcm_pos x.pos y.pos⟩
def times (x y : RP) : RP :=
  ⟨.mul x.num y.num, x.den*y.den,Nat.mul_pos x.pos y.pos⟩
def minus (x y : RP) := plus x (times (con (-1)) y)
instance : Add RP := ⟨plus⟩
instance : Mul RP := ⟨times⟩
instance : Sub RP := ⟨minus⟩
noncomputable def val (t : ℝ) (x : RP) : ℝ := x.num.value (t*16) / x.den
variable (t : ℝ) (x y : RP)

theorem val_con (a : ℤ) : val t (con a) = (a : ℝ) := by simp [val,con,Expr.value]
theorem val_frac (a : ℤ) (b : ℕ) (h : 0 < b) : val t (frac a b h) = (a:ℝ)/b := rfl
theorem val_center (p : List ℤ) : val t (center p) = HHTrial.atP p t := by
  simp only [val,center,Expr.value,HHTrial.atP,HHTrial.S,Int.cast_pow,Int.cast_ofNat,
    Nat.cast_pow,Nat.cast_ofNat]
theorem val_coef (p : List ℤ) :
    val t (coef p) = curve (t*16) p / (S:ℝ) := by
  simp only [val,coef,Expr.value,S,Int.cast_pow,Int.cast_ofNat,Nat.cast_pow,Nat.cast_ofNat]
theorem val_add : val t (x+y) = val t x + val t y := by
  let l := Nat.lcm x.den y.den
  have lp : 0 < (l:ℝ) := by exact_mod_cast Nat.lcm_pos x.pos y.pos
  have xp : 0 < (x.den:ℝ) := by exact_mod_cast x.pos
  have yp : 0 < (y.den:ℝ) := by exact_mod_cast y.pos
  have left : ((l/x.den:ℕ):ℝ) = (l:ℝ)/x.den := by
    rw [eq_div_iff xp.ne']
    exact_mod_cast Nat.div_mul_cancel (Nat.dvd_lcm_left x.den y.den)
  have right : ((l/y.den:ℕ):ℝ) = (l:ℝ)/y.den := by
    rw [eq_div_iff yp.ne']
    exact_mod_cast Nat.div_mul_cancel (Nat.dvd_lcm_right x.den y.den)
  change val t (plus x y) = _
  simp only [val,plus,Expr.value,Int.cast_natCast]
  rw [left,right]
  change (_ + _) / (l:ℝ) = _
  field_simp
theorem val_mul : val t (x*y) = val t x * val t y := by
  change val t (times x y) = _
  simp only [val,times,Expr.value,Nat.cast_mul,div_mul_div_comm]
theorem val_sub : val t (x-y) = val t x - val t y := by
  change val t (x + con (-1) * y) = _
  simp [val_add,val_mul,val_con,sub_eq_add_neg]

def check (x : RP) (n d : ℕ) : Bool :=
  Pack.check n x.num (x.den / d : ℕ)

theorem bound {x : RP} {n d : ℕ} {s : ℝ} (h : check x n d = true)
    (hd : 0 < d) (hs : s ∈ Set.Icc (0:ℝ) (1/16)) :
    |val s x| ≤ 1/(d:ℝ) := by
  have p : 0 < (x.den:ℝ) := by exact_mod_cast x.pos
  have q : 0 < (d:ℝ) := by exact_mod_cast hd
  rw [val,abs_div,abs_of_pos p,div_le_iff₀ p]
  refine (Pack.sound h (HHTrial.unit hs)).trans ?_
  rw [one_div,inv_mul_eq_div,le_div_iff₀ q,Int.cast_natCast]
  exact_mod_cast Nat.div_mul_le_self x.den d
end RP
end HH8
#print axioms HH8.RP.bound

````

### `formal/Gate8.lean`

````lean
<!-- R8 formal/Gate8.lean 5315 a991726439545bd166a6ffeb8b6332fae9475635225a45b84f3caa8d97a0f13e -->
import Decays8
import NSlope8

/-!
# Remainders for the three gate equations

A single scalar argument separates rate remainders from products of
voltage and gate increments. All estimates hold at the actual reference
voltage, even if the forward potassium rate passes its removable point.
-/
noncomputable section
namespace HH8
open HHRates HHField

theorem am_delta {u d : ℝ} (hu : -4 ≤ u) (hv : u ≤ 14)
    (hd : |d| ≤ 1/100) :
    |am (u+d)-am u-(-farSlope ((25-u)/10)/10)*d| ≤ 5/100*d^2 := by
  have a : |(25-u)/10| ≤ 3 := abs_le.mpr (by constructor <;> linarith)
  have b : 1/10 ≤ |(25-u)/10| := le_trans (by linarith) (le_abs_self _)
  have e : |(-d/10)| ≤ 1/10 := by rw [abs_div,abs_neg]; norm_num; linarith
  have h := psi_far a b e
  unfold am farSlope
  rw [show (25-(u+d))/10 = (25-u)/10 + -d/10 by ring]
  convert h using 1
  · congr 1; ring
  · ring

theorem an_delta {u d sn : ℝ} (hu : -4 ≤ u) (hv : u ≤ 14)
    (hd : |d| ≤ 1/100) (hs : NSlope ((10-u)/10) sn) :
    |an (u+d)-an u-(-sn/100)*d| ≤ 5/1000*d^2 + 1/10^12*|d| := by
  have a : |(10-u)/10| ≤ 3 := abs_le.mpr (by constructor <;> linarith)
  have e : |(-d/10)| ≤ 1/10 := by rw [abs_div,abs_neg]; norm_num; linarith
  have h : |ψ ((10-u)/10 + -d/10) - ψ ((10-u)/10) - sn*(-d/10)| ≤
      5*(-d/10)^2 + 1/10^10*|(-d/10)| := by
    rcases hs with ⟨b,rfl⟩|⟨b,rfl⟩
    · exact (psi_far a b e).trans (le_add_of_nonneg_right (by positivity))
    · exact psi_near b e
  unfold an
  rw [show ψ ((10-(u+d))/10)/10 - ψ ((10-u)/10)/10 - -sn/100*d =
      (ψ ((10-u)/10 + -d/10) - ψ ((10-u)/10) - sn*(-d/10))/10 by
        rw [show (10-(u+d))/10 = (10-u)/10 + -d/10 by ring]; ring,abs_div]
  apply (div_le_div_of_nonneg_right h (abs_nonneg _)).trans
  rw [abs_div,abs_neg,abs_of_pos (by norm_num : (0:ℝ)<10)]
  exact le_of_eq (by ring)

private theorem gate_residue {a b a' b' da db d g z A B L K : ℝ}
    (hg : 0 ≤ g) (hu : g ≤ 1)
    (ha : |a' - a - da*d| ≤ A) (hb : |b' - b - db*d| ≤ B)
    (la : |a' - a| ≤ L) (lb : |b' - b| ≤ K) :
    |gate a' b' (g+z) - gate a b g -
      ((da*(1-g) - db*g)*d + (-a-b)*z)| ≤ A+B+(L+K)*|z| := by
  rw [show gate a' b' (g+z) - gate a b g - ((da*(1-g) - db*g)*d + (-a-b)*z) =
      (a' - a - da*d)*(1-g) - (b' - b - db*d)*g - ((a'-a)+(b'-b))*z by unfold gate; ring]
  refine (abs_sub _ _).trans ((add_le_add_left (abs_sub _ _) _).trans ?_)
  rw [abs_mul,abs_mul,abs_mul,abs_of_nonneg hg,abs_of_nonneg (sub_nonneg.mpr hu)]
  exact add_le_add (add_le_add
    ((mul_le_of_le_one_right (abs_nonneg _) (by linarith : 1-g ≤ 1)).trans ha)
    ((mul_le_of_le_one_right (abs_nonneg _) hu).trans hb))
    (mul_le_mul_of_nonneg_right ((abs_add_le _ _).trans (add_le_add la lb)) (abs_nonneg _))

theorem gm_remainder {u g d z U G : ℝ}
    (hu : -4 ≤ u) (hv : u ≤ 14) (hg : 0 ≤ g) (hl : g ≤ 1)
    (hd : |d| ≤ U) (hw : U ≤ 1/100) (hz : |z| ≤ G) :
    |gate (am (u+d)) (bm (u+d)) (g+z) - gate (am u) (bm u) g -
      ((-farSlope ((25-u)/10)*(1-g)/10 + bm u*g/18)*d + (-am u-bm u)*z)| ≤
      8/100*U^2 + 1/2*U*G := by
  obtain ⟨b,c⟩ := bm_delta hu (hd.trans hw)
  have l := am_lip (u+d) u
  rw [add_sub_cancel_left] at l
  have a := gate_residue (z:=z) hg hl (am_delta hu hv (hd.trans hw)) b l c
  rw [show -farSlope ((25-u)/10)*(1-g)/10 + bm u*g/18 =
            -farSlope ((25-u)/10)/10*(1-g) - -bm u/18*g by ring]
  apply a.trans
  have ub := pow_le_pow_left₀ (abs_nonneg d) hd 2
  rw [sq_abs] at ub
  have v := mul_le_mul hd hz (abs_nonneg _) ((abs_nonneg _).trans hd)
  linarith only [ub,v,sq_nonneg U]

theorem gn_remainder {u g d z U G sn : ℝ}
    (hu : -4 ≤ u) (hv : u ≤ 14) (hg : 0 ≤ g) (hl : g ≤ 1)
    (hd : |d| ≤ U) (hw : U ≤ 1/100) (hz : |z| ≤ G)
    (hs : NSlope ((10-u)/10) sn) :
    |gate (an (u+d)) (bn (u+d)) (g+z) - gate (an u) (bn u) g -
      ((-sn*(1-g)/100 + bn u*g/80)*d + (-an u-bn u)*z)| ≤
      6/1000*U^2 + 2/100*U*G + 1/10^12*U := by
  obtain ⟨b,c⟩ := bn_delta hu (hd.trans hw)
  have l := an_lip (u+d) u
  rw [add_sub_cancel_left] at l
  have a := gate_residue (z:=z) hg hl (an_delta hu hv (hd.trans hw) hs) b l c
  rw [show -sn*(1-g)/100 + bn u*g/80 = -sn/100*(1-g) - -bn u/80*g by ring]
  apply a.trans
  have ub := pow_le_pow_left₀ (abs_nonneg d) hd 2
  rw [sq_abs] at ub
  have v := mul_le_mul hd hz (abs_nonneg _) ((abs_nonneg _).trans hd)
  linarith only [ub,v,hd]

theorem gh_remainder {u g d z U G : ℝ}
    (hu : -4 ≤ u) (hg : 0 ≤ g) (hl : g ≤ 1)
    (hd : |d| ≤ U) (hw : U ≤ 1/100) (hz : |z| ≤ G) :
    |gate (ah (u+d)) (bh (u+d)) (g+z) - gate (ah u) (bh u) g -
      ((-ah u*(1-g)/20 - bh u*(1-bh u)*g/10)*d + (-ah u-bh u)*z)| ≤
      1/100*U^2 + 1/10*U*G := by
  obtain ⟨b,c⟩ := ah_delta hu (hd.trans hw)
  have l := bh_lip (u+d) u
  rw [add_sub_cancel_left] at l
  have a := gate_residue (z:=z) hg hl b (bh_delta (u:=u) (hd.trans hw)) c l
  rw [show -ah u*(1-g)/20 - bh u*(1-bh u)*g/10 =
            -ah u/20*(1-g) - bh u*(1-bh u)/10*g by ring]
  apply a.trans
  have ub := pow_le_pow_left₀ (abs_nonneg d) hd 2
  rw [sq_abs] at ub
  have v := mul_le_mul hd hz (abs_nonneg _) ((abs_nonneg _).trans hd)
  linarith only [ub,v,mul_nonneg ((abs_nonneg _).trans hd) ((abs_nonneg _).trans hz)]

end HH8
#print axioms HH8.am_delta
#print axioms HH8.an_delta

````

### `formal/Hit8.lean`

````lean
<!-- R8 formal/Hit8.lean 2345 fa8a9d2fa614641a2bc314de1d815d1dc36a8af33200416e26e300d6fbae6d98 -->
import HitArc8
import HitRows8

/-!
# Putting the signed terminal projection together

The affine approximation at the nominal time and a bound on the
velocity up to the first hit give the three strict chart inequalities.
All four clock and chart inequalities use the same physical hit.
-/
noncomputable section
namespace HH8
open HHTrial HHHit HHLink HHSection HH26 Set HH26.Gram
open scoped Matrix

def corrected (x : State) (t : ℝ) : V4 :=
  pack x - pack (center 10) - (t - T 9) • speed

theorem atHit {q : Y} (safe : Safe (tilt 9 q)) (f : Forecast q) (vel : VelBand q)
    {t : ℝ} (near : |t - T 9| < eta) (k : Fin 4) :
    |corrected (traj (tilt 9 q) t) t k - pred k ⬝ᵥ params q| ≤ totalErr k := by
  have a := atNominal f k
  have b := clockError safe vel near k
  simp only [corrected,Pi.sub_apply,Pi.smul_apply,smul_eq_mul,totalErr,abs_le] at a b ⊢
  constructor <;> linarith only [a.1,a.2,b.1,b.2]

theorem terminal {q : Y} (hq : q ∈ cube) (h : HHTransit.Prior (tilt 9 q) 255)
    (c : HHTransit.Close (tilt 9 q) 255 p255) (f : Forecast q) (vel : VelBand q) :
    ∃ t, First (tilt 9 q) t ∧ |t-T 9| < eta ∧
      let y := HH26.inv 10 (flow J0 (tilt 9 q,t))
      |y.1 - 3/2*q.1| < 1/2 ∧ |y.2.1| < 1 ∧ |y.2.2| < 1 := by
  obtain ⟨t,hit,near⟩ := firstFlight hq h c f
  refine ⟨t,hit,near,?_⟩
  let x := traj (tilt 9 q) t
  let y := HH26.inv 10 x
  have eq (k : Fin 3) : projection k ⬝ᵥ corrected x t = params y k := by
    rw [corrected,dotProduct_sub,dotProduct_smul,cancel,smul_zero,sub_zero]
    exact readProjection k (x:=x) hit.hit
  have bound (k : Fin 3) : |params y k - aim k ⬝ᵥ params q| < limit k := by
    rw [← eq]
    exact rowBound hq (atHit h.safe f vel near) k
  have x0 := bound 0
  have x1 := bound 1
  have x2 := bound 2
  change |y.1 - (Pi.single 0 (3/2) : V3) ⬝ᵥ params q| < 1/2 at x0
  change |y.2.1 - (0 : V3) ⬝ᵥ params q| < 1 at x1
  change |y.2.2 - (0 : V3) ⬝ᵥ params q| < 1 at x2
  rw [single_dotProduct] at x0
  rw [zero_dotProduct,sub_zero] at x1 x2
  exact ⟨x0,x1,x2⟩

theorem edge9 (h : ∀ q ∈ cube, HHTransit.Prior (tilt 9 q) 255 ∧
    HHTransit.Close (tilt 9 q) 255 p255 ∧ Forecast q ∧ VelBand q) :
    HH26.TiltedEdge 9 10 := by
  intro q hq
  obtain ⟨a,b,c,d⟩ := h q hq
  exact terminal hq a b c d

end HH8
#print axioms HH8.edge9

````

### `formal/HitArc8.lean`

````lean
<!-- R8 formal/HitArc8.lean 3315 2c1e087b188edaadb194cec4c7330e8558b56a2bfeb5c913e729581bcda45cf5 -->
import HitTrial8
import Transit8

/-! # Recovering the trajectory up to its actual first hit
The center time can be before or after the hit. -/
noncomputable section
namespace HH8
open HHTrial HHHit HHLink HHSection HH26 Set HH26.Gram
open scoped Matrix
variable {q : Y}

theorem atNominal (f : Forecast q) (k : Fin 4) :
    |(pack (traj (tilt 9 q) (T 9)) - pack (center 10)) k -
       pred k ⬝ᵥ params q| ≤ err k := by
  have d := f k
  have g := position k
  rw [Pi.sub_apply] at d ⊢
  apply abs_le.mpr
  rw [abs_le] at d g
  constructor <;> linarith only [d.1,d.2,g.1,g.2]

theorem smallVoltage (hq : q ∈ cube) (f : Forecast q) :
    |v (tilt 9 q) (T 9)| ≤ 49/10^10 := by
  have d := atNominal f 0
  change |v (tilt 9 q) (T 9) - pred 0 ⬝ᵥ params q| ≤ err 0 at d
  rw [← sub_zero (v (tilt 9 q) (T 9))]
  apply (abs_sub_le _ (pred 0 ⬝ᵥ params q) 0).trans
  rw [sub_zero]
  exact le_trans (add_le_add d (HHGram.cube_row (HH26.Gram.unit hq) _))
    (by norm_num [pred,predN,err,Fin.sum_univ_succ])

theorem firstFlight (hq : q ∈ cube) (h : HHTransit.Prior (tilt 9 q) 255)
    (c : HHTransit.Close (tilt 9 q) 255 p255) (f : Forecast q) :
    ∃ t, First (tilt 9 q) t ∧ |t - T 9| < eta :=
  HHTransit.arrive h c (by decide +kernel) (smallVoltage hq f)

private theorem arc' {a b l r : ℝ} {x u : ℝ → ℝ} {d e : ℝ}
    (h : a < b) (hl : l ≤ a) (hr : b ≤ r)
    (der : ∀ s ∈ Icc l r, HasDerivAt x (u s) s)
    (sp : ∀ s ∈ Icc l r, |u s - d| ≤ e) :
    |x b - x a - (b-a)*d| ≤ e * |b-a| := by
  have sub : Icc a b ⊆ Icc l r := Icc_subset_Icc hl hr
  obtain ⟨s,hs,w⟩ := exists_hasDerivAt_eq_slope x u h
    (fun t ht => (der t (sub ht)).continuousAt.continuousWithinAt)
    (fun t ht => der t (sub (Ioo_subset_Icc_self ht)))
  rw [eq_div_iff (sub_pos.mpr h).ne'] at w
  rw [← w,mul_comm (b-a),← sub_mul,abs_mul]
  exact mul_le_mul_of_nonneg_right (sp _ (sub (Ioo_subset_Icc_self hs))) (abs_nonneg _)

private theorem arc {a b l r : ℝ} {x u : ℝ → ℝ} {d e : ℝ}
    (ha : a ∈ Icc l r) (hb : b ∈ Icc l r)
    (der : ∀ s ∈ Icc l r, HasDerivAt x (u s) s)
    (sp : ∀ s ∈ Icc l r, |u s - d| ≤ e) :
    |x b - x a - (b-a)*d| ≤ e * |b-a| := by
  rcases lt_trichotomy a b with h|h|h
  · exact arc' h ha.1 hb.2 der sp
  · simp [h]
  · rw [show x b - x a - (b-a)*d = -(x a - x b - (a-b)*d) by ring,
      abs_neg,abs_sub_comm b a]
    exact arc' h hb.1 ha.2 der sp

theorem clockError (safe : Safe (tilt 9 q)) (vel : VelBand q)
    {t : ℝ} (near : |t - T 9| < eta) (k : Fin 4) :
    |pack (traj (tilt 9 q) t) k - pack (traj (tilt 9 q) (T 9)) k - (t-T 9)*speed k| ≤
    2 * vtol k * (5/10^9) := by
  have pos := (abs_nonneg _).trans near.le
  have start : T 9 ∈ Icc (T 9 - eta) (T 9 + eta) :=
    ⟨sub_le_self _ pos,le_add_of_nonneg_right pos⟩
  have stop : t ∈ Icc (T 9 - eta) (T 9 + eta) := by
    obtain ⟨a,b⟩ := abs_lt.mp near
    constructor <;> linarith only [a,b]
  have c := arc start stop
    (fun _ hs => HHTransit.deriv safe ((time_pos _).trans (HHTransit.band hs).1) k)
    (fun _ hs => speedActual vel k hs)
  exact c.trans (mul_le_mul_of_nonneg_left
    (near.le.trans (by norm_num [eta,val,B,HH26.S]))
    (by fin_cases k <;> norm_num [vtol]))
end HH8
#print axioms HH8.clockError
#print axioms HH8.firstFlight

````

### `formal/HitInput8.lean`

````lean
<!-- R8 formal/HitInput8.lean 1048 8699f13612cc279d465bf267d629b0efa6e1a3d20d998a1d1ae6fe2abc53f74e -->
import GramTilt
import Journey
import Set9P

/-! # Inputs to the final return projection
These inequalities concern a single time and a small interval of
velocities. There are no chart-output or return-time hypotheses. -/
noncomputable section
namespace HH8
open HHTrial HHHit HHLink HHSection HH26 Set

def predN : Fin 4 → Fin 3 → ℤ :=
  ![![-112136613093,141558045113,2170170931],
    ![-1074791132,1356154289,20707379],
    ![-220514409,283194298,3738595],
    ![-126827975,283384516,-435053]]

def pred (k : Fin 4) (l : Fin 3) : ℝ := predN k l / (10:ℝ)^20
def err : Fin 4 → ℝ := ![4/10^12,4/10^14,8/10^15,2/10^14]
def vtol : Fin 4 → ℝ := ![5/10^5,5/10^7,1/10^7,1/10^7]

def Forecast (q : Y) : Prop :=
  ∀ k : Fin 4,
    |(pack (traj (tilt 9 q) (T 9)) - p255.ref (T 9 - time 255)) k -
       pred k ⬝ᵥ HH26.Gram.params q| ≤ (95/100) * err k

def VelBand (q : Y) : Prop :=
  ∀ s ∈ Icc (T 9 - eta) (T 9 + eta), ∀ k : Fin 4,
    |pack (field J0 (traj (tilt 9 q) s)) k - p255.vel (s - time 255) k| ≤ vtol k
end HH8

````

### `formal/HitRows8.lean`

````lean
<!-- R8 formal/HitRows8.lean 2905 30aa7a82487364b26bbf75fe15dfad61fc18c298f757a468f7d290711f26c076 -->
import HitTrial8

/-! # A signed inverse projection for the time-adjusted chart
The along-flow contribution is removed before taking absolute values. -/
noncomputable section
namespace HH8
open HHTrial HHHit HHLink HHSection HH26 Set HH26.Gram
open scoped Matrix

def extended (a b c : ℝ) : Fin 4 → ℝ :=
  ![-(a*speed 1 + b*speed 2 + c*speed 3)/speed 0,a,b,c]

def projection (k : Fin 3) : V4 :=
  extended (params (cross N H) k / determinant) (params (cross H M) k / determinant)
    (params (cross M N) k / determinant)

theorem cancel (k : Fin 3) : projection k ⬝ᵥ speed = 0 := by
  have zero : speed 0 ≠ 0 := by norm_num [speed,speedN]
  simp [projection,extended,dotProduct,Fin.sum_univ_succ]
  field_simp
  ring

theorem readProjection (k : Fin 3) {x : State} (hx : x.1 = 9/2) :
    projection k ⬝ᵥ (pack x - pack (center 10)) = params (HH26.inv 10 x) k := by
  have z : x.1 - (center 10).1 = 0 := by change x.1 - 9/2 = 0; rw [hx,sub_self]
  fin_cases k <;> simp [projection,extended,dotProduct,Fin.sum_univ_succ,pack,
    params,HH26.inv,z] <;> ring

def totalErr (k : Fin 4) : ℝ := err k + 2*vtol k*(5/10^9)

def response : Matrix (Fin 4) (Fin 3) ℝ := Matrix.of pred

def RowValid (k : Fin 3) : Prop :=
    (∑ i, |projection k i| * totalErr i) +
    (∑ l, |(projection k ᵥ* response - aim k) l|) < limit k

private theorem cons2 {α : Type} {m : ℕ} (x : α) (v : Fin (m+2) → α) :
    Matrix.vecCons x v 2 = v 1 := rfl
private theorem cons3 {α : Type} {m : ℕ} (x : α) (v : Fin (m+3) → α) :
    Matrix.vecCons x v 3 = v 2 := rfl

set_option maxHeartbeats 8000000 in
theorem rowsValid (k : Fin 3) : RowValid k := by
  have s2 : speedN 2 = 21947636 := rfl
  have s3 : speedN 3 = -1690062 := rfl
  have s0 : speedN 0 = 12677762610 := rfl
  have s1 : speedN 1 = 120983760 := rfl
  simp only [RowValid,Pi.sub_apply,Matrix.vecMul,dotProduct,Fin.sum_univ_succ,response,Matrix.of_apply]
  fin_cases k <;>
    norm_num [projection,extended,totalErr,err,vtol,speed,s0,s1,s2,s3,
      pred,predN,cons2,cons3,params,determinant,HH26.cross,HH26.dot,
      M,N,H,HH26.row,val,HH26.S,B,aim,limit,Pi.single_apply,show (2:Fin 3) ≠ 0 by decide,
      abs_of_pos,abs_of_neg]

theorem rowBound {b : V4} {q : Y} (hq : q ∈ cube)
    (e : ∀ i, |b i - pred i ⬝ᵥ params q| ≤ totalErr i) (k : Fin 3) :
    |projection k ⬝ᵥ b - aim k ⬝ᵥ params q| < limit k := by
  have ee : ∀ i, |(b - response *ᵥ params q) i| ≤ totalErr i := e
  have idn : projection k ⬝ᵥ b - aim k ⬝ᵥ params q =
      projection k ⬝ᵥ (b - response *ᵥ params q) +
      (projection k ᵥ* response - aim k) ⬝ᵥ params q := by
    rw [dotProduct_sub,Matrix.dotProduct_mulVec,sub_dotProduct]; ring
  rw [idn]
  exact lt_of_le_of_lt ((abs_add_le _ _).trans
    (add_le_add (HHGram.row_bound ee _) (HHGram.cube_row (unit hq) _))) (rowsValid k)

end HH8
#print axioms HH8.rowBound

````

### `formal/HitTrial8.lean`

````lean
<!-- R8 formal/HitTrial8.lean 3684 ede1232cff6facc2b372fb19feab3d1bdca563dc8fb049ec1151871912e0f6d0 -->
import HitInput8
import Horner

/-! # Independent Horner tests for the nominal position and terminal speed -/
noncomputable section
namespace HH8
open HHTrial HHHit HHLink HHSection HH26 Set HHPacked

def speedN : Fin 4 → ℤ := ![12677762610,120983760,21947636,-1690062]
def speed (k : Fin 4) : ℝ := speedN k / (10:ℝ)^10
def radN : Fin 4 → ℤ := ![500000,5000,1000,1000]

def speedy (k : Fin 4) : Bool :=
  let b := horner 67893007738 67893023739 (10^11) (prime (p255.y.get k))
  decide ((speedN k - radN k)*HHTrial.S*b.scale ≤ 16*10^10*b.lo ∧
          16*10^10*b.hi ≤ (speedN k + radN k)*HHTrial.S*b.scale)

set_option maxRecDepth 12000 in
theorem speedy_checked : ∀ k, speedy k = true := by decide +kernel

def testTrial : Packet := {p255 with b := ⟨1,1,1,1⟩}
set_option maxRecDepth 12000 in
theorem position_checked : ∀ k, HHTrial.near testTrial 10
    678930157388355576 678930157388355577 (10^18) k 100000 = true := by decide +kernel

theorem position (k : Fin 4) :
    |p255.ref (T 9-time 255) k - pack (center 10) k| ≤ (1/20) * err k := by
  have t : ((678930157388355576:ℤ):ℝ) ≤ (T 9-time 255)*16*((10^18:ℤ):ℝ) ∧
      (T 9-time 255)*16*((10^18:ℤ):ℝ) ≤ ((678930157388355577:ℤ):ℝ) := by
    norm_num [show T 9 = val (grid 15979933134836772223501442) by rfl,time,val,grid,HH26.S]
  have e := near_sound (position_checked k) (by norm_num) (by norm_num) t.1 t.2
    (x := p255.ref (T 9-time 255) k) (by
      change |atP (p255.y.get k) _ - atP (p255.y.get k) _| < _
      rw [sub_self,abs_zero]
      have h : testTrial.b.get k = 1 := by fin_cases k <;> rfl
      rw [h,Int.cast_one]
      exact one_div_pos.mpr HHTrial.pos)
  exact e.le.trans (by fin_cases k <;> norm_num [err])

theorem speedTrial (k : Fin 4) {s : ℝ} (hs : s ∈ Icc (T 9 - eta) (T 9 + eta)) :
    |p255.vel (s-time 255) k - speed k| ≤ vtol k := by
  let p := prime (p255.y.get k)
  let b := horner 67893007738 67893023739 (10^11) p
  let z := (s-time 255)*16
  have ht : ((67893007738:ℤ):ℝ) ≤ z*((10^11:ℤ):ℝ) ∧
      z*((10^11:ℤ):ℝ) ≤ ((67893023739:ℤ):ℝ) := by
    unfold z
    norm_num [show T 9 = val (grid 15979933134836772223501442) by rfl,time,val,grid,HH26.S,eta,B] at hs ⊢
    constructor <;> linarith only [hs.1,hs.2]
  have h : 0 < (b.scale:ℝ) ∧ (b.lo:ℝ) ≤ curve z p*b.scale ∧
      curve z p*b.scale ≤ (b.hi:ℝ) := horner_sound p (by norm_num) (by norm_num) ht.1 ht.2
  have g : ((speedN k - radN k)*HHTrial.S*b.scale ≤ 16*10^10*b.lo ∧
      16*10^10*b.hi ≤ (speedN k + radN k)*HHTrial.S*b.scale) := of_decide_eq_true (speedy_checked k)
  have l : ((speedN k:ℝ) - radN k)*HHTrial.S*b.scale ≤ 16*10^10*(b.lo:ℝ) :=
    by exact_mod_cast g.1
  have r : 16*10^10*(b.hi:ℝ) ≤ ((speedN k:ℝ) + radN k)*HHTrial.S*b.scale :=
    by exact_mod_cast g.2
  have e : vtol k = (radN k:ℝ)/10^10 := by fin_cases k <;> norm_num [vtol,radN]
  rw [e, abs_le]
  change -((radN k:ℝ)/10^10) ≤ curve z p * 16 / HHTrial.S - (speedN k:ℝ)/10^10 ∧
    curve z p * 16 / HHTrial.S - (speedN k:ℝ)/10^10 ≤ (radN k:ℝ)/10^10
  have sp := HHTrial.pos
  constructor
  · field_simp
    apply (mul_le_mul_iff_left₀ h.1).mp
    linarith only [l,h.2.1]
  · field_simp
    apply (mul_le_mul_iff_left₀ h.1).mp
    linarith only [r,h.2.2]

theorem speedActual {q : Y} (vb : VelBand q) (k : Fin 4) {s : ℝ}
    (hs : s ∈ Icc (T 9 - eta) (T 9 + eta)) :
    |pack (field J0 (traj (tilt 9 q) s)) k - speed k| ≤ 2 * vtol k := by
  rw [two_mul]
  exact (abs_sub_le _ (p255.vel (s-time 255) k) _).trans
    (add_le_add (vb _ hs k) (speedTrial k hs))

end HH8
#print axioms HH8.position
#print axioms HH8.speedActual

````

### `formal/JBound8.lean`

````lean
<!-- R8 formal/JBound8.lean 1614 bbc73a7e226a53454db41054ea92919cf47f15bc046f22a45190085c8108f69e -->
import Box8
import Tol8
import JacApprox8
import JValue8

/-! # Numerical matrix enclosure for the whole time window -/

noncomputable section
namespace HH8
open Set HHTrial

private theorem combine {a b c w : ℝ} {i j : Fin 4}
    (approx : |a-b| ≤ 1/10^20)
    (lower : (if i = 0 then (1:ℝ) else 1/10) ≤ |w|)
    (weighted : |w*b - w*c| ≤ 1 / ((if i = 0 then 2*10^7 else 125*10^9 : ℕ) : ℝ)) :
    |a-c| ≤ jtol i j := by
  rw [← mul_sub,abs_mul] at weighted
  have vv := (mul_le_mul_of_nonneg_right lower (abs_nonneg (b-c))).trans weighted
  apply (abs_sub_le a b c).trans
  simp only [jtol,Matrix.of_apply]
  by_cases h : i=0
  · simp only [if_pos h] at vv ⊢
    norm_num at vv
    linarith only [approx,vv]
  · simp only [if_neg h] at vv ⊢
    norm_num at vv
    linarith only [approx,vv]

theorem j_bound {p : HHTrial.Packet} {J : PM} (ok : HHTrial.audit p = true)
    (an : HHTrial.anOK p.y.u p.e.an p.r.an p.D = true) (bx : boxOK p = true)
    (h : jOK p J (nearN p) = true) :
    ∀ s ∈ Icc (0:ℝ) (1/16), FieldBox (p.ref s) ∧
    ∃ sn, NSlope ((10 - p.ref s 0)/10) sn ∧ ∀ i j,
    |jac (p.ref s) (farSlope ((25 - p.ref s 0)/10)) sn i j - pm J s i j| ≤ jtol i j := by
  intro s hs
  obtain ⟨box,hz,hd⟩ := box_sound bx hs
  obtain ⟨sn,ns,est⟩ := jac_approx ok an hd hs box hz
  refine ⟨box,sn,ns,?_⟩
  intro i j
  unfold jOK at h
  have b := RP.bound ((of_decide_eq_true h) i j) (by split <;> norm_num) hs
  rw [RP.val_sub,RP.val_mul,RP.val_coef,target_val box hz] at b
  exact combine (est i j) (weight_bound box hz i j) b

end HH8
#print axioms HH8.j_bound

````

### `formal/JCode8.lean`

````lean
<!-- R8 formal/JCode8.lean 1702 c32faa27a8b63cf8966a0efae909441f7c31ea7bb4e265457c2676754c762368 -->
import Fraction8
import JTrial8

namespace HH8
open HHTrial RP

def zz (p : Packet) (d : ℤ) : RP :=
  (con d - center p.y.u) * frac 1 10

def series (z : RP) : RP :=
  frac 1 2 + z * (frac 1 6 + z * (frac 1 24 + z * (frac 1 120 +
    z * (frac 1 720 + z * (frac 1 5040 + z * (frac 1 40320 +
    z * (frac 1 362880 + z * frac 1 3628800)))))))

def weight (p : Packet) (near : Bool) (i j : Fin 4) : RP :=
  if j = 0 ∧ i = 1 then zz p 25
  else if j = 0 ∧ i = 2 ∧ near = false then zz p 10
  else con 1

def target (p : Packet) (near : Bool) : Fin 4 → Fin 4 → RP :=
  let u := center p.y.u
  let m := center p.y.m
  let n := center p.y.n
  let h := center p.y.h
  let am := center p.r.am
  let bm := center p.r.bm
  let an := center p.r.an
  let bn := center p.r.bn
  let ah := center p.r.ah
  let bh := center p.r.bh
  let zm := zz p 25
  let zn := zz p 10
  let sn := con 10 * an
  let dw := if near then sn * (sn * series zn - con 1) else sn * (con 1 - sn - zn)
  ![![frac (-3) 10 - con 120*m*m*m*h - con 36*n*n*n*n, con 360*m*m*h*(con 115-u),
      con (-144)*n*n*n*(u + con 12), con 120*m*m*m*(con 115-u)],
    ![frac (-1) 10*am*(con 1-am-zm)*(con 1-m) + frac 1 18*bm*m*zm,
      con (-1)*am-bm, con 0, con 0],
    ![frac (-1) 100*dw*(con 1-n) + frac 1 80*bn*n*(if near then con 1 else zn),
      con 0, con (-1)*an-bn, con 0],
    ![frac (-1) 20*ah*(con 1-h) - frac 1 10*bh*(con 1-bh)*h, con 0, con 0,
      con (-1)*ah-bh]]

def jOK (p : Packet) (J : PM) (near : Bool) : Bool :=
  decide (∀ i j : Fin 4, RP.check (target p near i j - weight p near i j * coef (J i j))
    (if i = 2 ∧ j = 0 ∧ near = true then 400 else 145)
    (if i = 0 then 2*10^7 else 125*10^9) = true)
end HH8

````

### `formal/JTrial8.lean`

````lean
<!-- R8 formal/JTrial8.lean 828 59737fca7237695958e610ad44e49f5192a0bcbf6ed63586aacdb64a6786756c -->
import NSlope8

/-! # Linearization with polynomial rate values -/
noncomputable section
namespace HH8
open HHTrial

def polySlope (z v : ℝ) (near : Bool) : ℝ :=
  if near then v*(v*D8 z - 1) else v*(1-v-z)/z

def jTrial (p : Packet) (t : ℝ) (near : Bool) : RM :=
  let y := p.ref t
  let am := atP p.r.am t
  let bm := atP p.r.bm t
  let an := atP p.r.an t
  let bn := atP p.r.bn t
  let ah := atP p.r.ah t
  let bh := atP p.r.bh t
  let sm := polySlope ((25-y 0)/10) am false
  let sn := polySlope ((10-y 0)/10) (10*an) near
  Matrix.of ![
    ![-3/10 - 120*y 1^3*y 3 - 36*y 2^4, 360*y 1^2*y 3*(115-y 0),
      -144*y 2^3*(y 0 + 12), 120*y 1^3*(115-y 0)],
    ![-sm*(1-y 1)/10 + bm*y 1/18, -am-bm, 0, 0],
    ![-sn*(1-y 2)/100 + bn*y 2/80, 0, -an-bn, 0],
    ![-ah*(1-y 3)/20 - bh*(1-bh)*y 3/10, 0, 0, -ah-bh]]

end HH8

````

### `formal/JValue8.lean`

````lean
<!-- R8 formal/JValue8.lean 3142 0f8a893c92d942db381f2a9dec5a4c40a603e738f68214d9398329bc43196623 -->
import JCode8

/-!
# Evaluation of the cleared polynomial Jacobian tests

Each row is a rational polynomial identity. The two nontrivial row
weights are the activation arguments, and division by one of these is
used only in a region certified away from zero.
-/
noncomputable section
namespace HH8
open HHTrial RP

theorem val_series (s : ℝ) (z : RP) : RP.val s (series z) = D8 (RP.val s z) := by
  simp only [series,RP.val_add,RP.val_mul,RP.val_frac]
  norm_num [D8,Finset.sum_range_succ,Nat.factorial]
  ring

theorem val_zz (s : ℝ) (p : Packet) (d : ℤ) :
    RP.val s (zz p d) = ((d:ℝ) - p.ref s 0)/10 := by
  simp [zz,val_mul,val_sub,val_con,val_center,val_frac,Packet.ref,Q.get]
  ring

theorem weight_bound {p : HHTrial.Packet} {s : ℝ} {near : Bool}
    (box : FieldBox (p.ref s))
    (hz : if near then |(10 - p.ref s 0)/10| ≤ 1/4 else 1/10 ≤ |(10 - p.ref s 0)/10|)
    (i j : Fin 4) :
    (if i=0 then (1:ℝ) else 1/10) ≤ |RP.val s (weight p near i j)| := by
  by_cases h : j = 0 ∧ i = 1
  · rw [weight,if_pos h,val_zz,h.2]
    norm_num
    exact le_trans (by linarith only [box.2.1]) (le_abs_self _)
  by_cases h' : j = 0 ∧ i = 2 ∧ near = false
  · rw [weight,if_neg h,if_pos h',val_zz,h'.2.1]
    rw [h'.2.2] at hz
    norm_num at hz ⊢
    exact hz
  rw [weight,if_neg h,if_neg h',val_con]
  split <;> norm_num

private theorem pm_row {z : ℝ} (hz : z ≠ 0) (a b m : ℝ) :
    -1/10*a*(1-a-z)*(1-m) + 1/18*b*m*z =
    z * (-polySlope z a false*(1-m)/10 + b*m/18) := by
  simp only [polySlope,Bool.false_eq_true,if_false]
  field_simp

private theorem pn_row {z : ℝ} (hz : z ≠ 0) (a b n : ℝ) :
    -1/100*(10*a*(1-10*a-z))*(1-n) + 1/80*b*n*z =
    z * (-polySlope z (10*a) false*(1-n)/100 + b*n/80) := by
  simp only [polySlope,Bool.false_eq_true,if_false]
  field_simp

set_option maxHeartbeats 2400000 in
theorem target_val {p : HHTrial.Packet} {s : ℝ} {near : Bool}
    (box : FieldBox (p.ref s))
    (hz : if near then |(10 - p.ref s 0)/10| ≤ 1/4 else 1/10 ≤ |(10 - p.ref s 0)/10|)
    (i j : Fin 4) :
    RP.val s (target p near i j) = RP.val s (weight p near i j) * jTrial p s near i j := by
  have m : (25 - atP p.y.u s)/10 ≠ 0 := by
    have v : atP p.y.u s ≤ 14 := box.2.1
    linarith only [v]
  have n : near = false → (10 - atP p.y.u s)/10 ≠ 0 := by
    intro h
    rw [h] at hz
    exact abs_pos.mp ((by norm_num : (0:ℝ) < 1/10).trans_le hz)
  fin_cases i <;> fin_cases j <;>
    simp [weight,target,jTrial,val_mul,val_sub,val_add,val_con,val_frac,val_zz,
      val_center,Packet.ref,Q.get] <;> try (ring_nf; done)
  · exact Or.inl (Or.inl (by ring))
  · exact Or.inl (by ring)
  · exact Or.inl (by ring)
  · simpa using pm_row m (atP p.r.am s) (atP p.r.bm s) (atP p.y.m s)
  · cases near with
    | false =>
      simp [val_mul,val_con,val_sub,val_frac,val_zz,val_center,Packet.ref,Q.get]
      simpa using pn_row (n rfl) (atP p.r.an s) (atP p.r.bn s) (atP p.y.n s)
    | true =>
      simp [polySlope,val_con,val_mul,val_frac,val_sub,val_series,val_zz,val_center,Packet.ref,Q.get]
      ring

end HH8
#print axioms HH8.target_val
#print axioms HH8.weight_bound

````

### `formal/JacApprox8.lean`

````lean
<!-- R8 formal/JacApprox8.lean 7514 55da75466aea3928d305841a993e7989389b4acc3eab9012bc26fd9b28606061 -->
import JTrial8
import Decays8

/-!
# Rounding the rate values in the linearized field

The all-times estimates for all six scalar rates transfer to all sixteen
entries at once. The only denominator near the removable singularity
has been eliminated by using the degree-eight polynomial from Psi8.
-/

noncomputable section
namespace HH8
open Set HHField HHRates HHTrial

namespace LinearRate

private theorem d_bound {z : ℝ} (h : |z| ≤ 1/4) : |D8 z| ≤ 9 := by
  unfold D8
  apply (Finset.abs_sum_le_sum_abs _ _).trans
  have bound (k : ℕ) : |z^k/((k+2).factorial:ℝ)| ≤ 1 := by
    have hn : (1:ℝ) ≤ (k+2).factorial := by exact_mod_cast Nat.factorial_pos _
    rw [abs_div,abs_pow,abs_of_pos (by linarith only [hn] : (0:ℝ)<(k+2).factorial)]
    exact div_le_one_of_le₀
      ((pow_le_one₀ (abs_nonneg _) (h.trans (by norm_num))).trans hn)
      (zero_le_one.trans hn)
  exact (Finset.sum_le_sum (fun k _ => bound k)).trans (by norm_num)

theorem estimate {z v : ℝ} {near : Bool} (hz : |z| ≤ 3)
    (h : if near then |z| ≤ 1/4 else 1/10 ≤ |z|)
    (hv : |ψ z - v| ≤ 1/10^30) :
    |polySlope z (ψ z) near - polySlope z v near| ≤ 1/10^25 := by
  have a : |ψ z| ≤ 4 := (Activation.norm_psi _).trans (by linarith only [hz])
  have b : |v| ≤ 5 := by
    rw [abs_sub_comm] at hv
    have g := abs_add_le (v-ψ z) (ψ z)
    rw [sub_add_cancel] at g
    linarith only [g,a,hv]
  cases near
  · change 1/10 ≤ |z| at h
    have l : |1-ψ z-v-z| ≤ 13 := by
      have q := abs_sub 1 (ψ z)
      rw [abs_one] at q
      linarith only [q,a,b,hz,abs_sub (1-ψ z) v,abs_sub (1-ψ z-v) z]
    change |ψ z * (1 - ψ z - z) / z - v * (1 - v - z) / z| ≤ _
    rw [← sub_div,show ψ z*(1-ψ z-z)-v*(1-v-z)=(ψ z-v)*(1-ψ z-v-z) by ring,
      abs_div,abs_mul,div_le_iff₀ ((by norm_num : (0:ℝ) < 1/10).trans_le h)]
    exact (mul_le_mul hv l (abs_nonneg _) (by norm_num)).trans
      (by linarith only [h])
  · change |z| ≤ 1/4 at h
    have m := mul_le_mul ((abs_add_le (ψ z) v).trans (add_le_add a b))
      (d_bound h) (abs_nonneg _) (by norm_num)
    have k := abs_sub ((ψ z + v)*D8 z) 1
    rw [abs_mul,abs_one] at k
    have l : |(ψ z + v)*D8 z - 1| ≤ 82 := by linarith only [k,m]
    change |ψ z*(ψ z*D8 z - 1) - v*(v*D8 z - 1)| ≤ _
    rw [show ψ z*(ψ z*D8 z - 1) - v*(v*D8 z - 1) =
      (ψ z - v)*((ψ z + v)*D8 z - 1) by ring, abs_mul]
    exact (mul_le_mul hv l (abs_nonneg _) (by norm_num)).trans (by norm_num)

theorem beta {u v : ℝ} (h : |v-bh u| ≤ 1/10^31) :
    |bh u*(1-bh u) - v*(1-v)| ≤ 1/10^25 := by
  rw [abs_sub_comm] at h
  obtain ⟨a,b⟩ := abs_le.mp h
  obtain ⟨l,r⟩ := bh_unit u
  have c : |1-bh u-v| ≤ 2 :=
    abs_le.mpr ⟨by linarith only [a,r],by linarith only [b,l]⟩
  rw [show bh u*(1-bh u)-v*(1-v)=(bh u-v)*(1-bh u-v) by ring,abs_mul]
  exact (mul_le_mul h c (abs_nonneg _) (by norm_num)).trans (by norm_num)

theorem loss {a b c e : ℝ} (l : |c-a| ≤ 1/10^31) (r : |e-b| ≤ 1/10^31) :
    |-a-b-(-c-e)| ≤ 1/10^20 := by
  rw [show -a-b-(-c-e) = c-a+(e-b) by ring]
  exact (abs_add_le _ _).trans ((add_le_add l r).trans (by norm_num))

private theorem scaled {x y v L : ℝ} (h : |x-y| ≤ 1/10^25) (a : 0 ≤ v)
    (b : v ≤ 1) (d : 1 ≤ L) : |(x-y)*v/L| ≤ 1/10^25 := by
  rw [abs_div,abs_of_pos (zero_lt_one.trans_le d),abs_mul,abs_of_nonneg a]
  exact (div_le_self (by positivity) d).trans ((mul_le_of_le_one_right (abs_nonneg _) b).trans h)

theorem gate_pos {a b c e v k l : ℝ} (av : 0 ≤ v) (bv : v ≤ 1)
    (ka : 1 ≤ k) (kb : 1 ≤ l) (a' : |a-c| ≤ 1/10^25) (b' : |e-b| ≤ 1/10^31) :
    |-a*(1-v)/k + b*v/l - (-c*(1-v)/k + e*v/l)| ≤ 1/10^20 := by
  rw [show -a*(1-v)/k + b*v/l - (-c*(1-v)/k + e*v/l) =
    (c-a)*(1-v)/k - (e-b)*v/l by ring]
  rw [abs_sub_comm] at a'
  exact (abs_sub _ _).trans
    ((add_le_add (scaled a' (sub_nonneg.mpr bv) (sub_le_self _ av) ka)
      (scaled (b'.trans (by norm_num)) av bv kb)).trans (by norm_num))

theorem gate_neg {a b c e v : ℝ} (av : 0 ≤ v) (bv : v ≤ 1)
    (a' : |c-a| ≤ 1/10^31) (b' : |b-e| ≤ 1/10^25) :
    |-a*(1-v)/20 - b*v/10 - (-c*(1-v)/20 - e*v/10)| ≤ 1/10^20 := by
  rw [show -a*(1-v)/20 - b*v/10 - (-c*(1-v)/20 - e*v/10) =
    (c-a)*(1-v)/20 - (b-e)*v/10 by ring]
  exact (abs_sub _ _).trans
    ((add_le_add (scaled (a'.trans (by norm_num)) (sub_nonneg.mpr bv) (sub_le_self _ av)
      (by norm_num : (1:ℝ)≤20))
      (scaled b' av bv (by norm_num : (1:ℝ)≤10))).trans (by norm_num))

end LinearRate


set_option maxHeartbeats 1400000 in
theorem jac_approx {p : Packet} {t : ℝ} {near : Bool} (ok : audit p = true)
    (an : anOK p.y.u p.e.an p.r.an p.D = true) (hd : 10^38 ≤ p.D)
    (ht : t ∈ Icc (0:ℝ) (1/16)) (box : FieldBox (p.ref t))
    (hz : if near then |(10 - p.ref t 0)/10| ≤ 1/4 else 1/10 ≤ |(10 - p.ref t 0)/10|) :
    ∃ sn, NSlope ((10 - p.ref t 0)/10) sn ∧ ∀ i j,
      |jac (p.ref t) (farSlope ((25-p.ref t 0)/10)) sn i j - jTrial p t near i j| ≤ 1/10^20 := by
  let u := p.ref t 0
  let x := (25-u)/10
  let z := (10-u)/10
  have d : (10:ℝ)^38 ≤ p.D := by exact_mod_cast hd
  have dr : 0 < (p.D:ℝ) := by linarith only [d]
  have err : (100000:ℝ)/p.D ≤ 1/10^31 :=
    (div_le_iff₀ dr).mpr (by linarith only [d])
  obtain ⟨r₁,r₂,r₃,r₄,r₅,r₆⟩ := rate_sound ok an ht
  have a : |atP p.r.am t - HHField.am u| ≤ 1/10^31 := r₁.trans err
  have b : |atP p.r.bm t - HHField.bm u| ≤ 1/10^31 := r₂.trans err
  have c : |atP p.r.an t - HHField.an u| ≤ 1/10^31 := r₃.trans err
  have f : |atP p.r.bn t - HHField.bn u| ≤ 1/10^31 := r₄.trans err
  have g : |atP p.r.ah t - HHField.ah u| ≤ 1/10^31 := r₅.trans err
  have k : |atP p.r.bh t - HHField.bh u| ≤ 1/10^31 := r₆.trans err
  obtain ⟨l,h,m,M,n,N,o,O⟩ := box
  change -4 ≤ u at l
  change u ≤ 14 at h
  have hm : |x| ≤ 3 := by
    unfold x
    exact abs_le.mpr ⟨by linarith only [h],by linarith only [l]⟩
  have hn : |z| ≤ 3 := by
    unfold z
    exact abs_le.mpr ⟨by linarith only [h],by linarith only [l]⟩
  have hx : 1/10 ≤ |x| := le_trans (by unfold x; linarith only [h]) (le_abs_self _)
  have xm : |ψ x - atP p.r.am t| ≤ 1/10^30 := by
    rw [abs_sub_comm]
    exact a.trans (by norm_num)
  have zn : |ψ z - 10*atP p.r.an t| ≤ 1/10^30 := by
    rw [show ψ z - 10*atP p.r.an t = -10*(atP p.r.an t - HHField.an u) by
          unfold HHField.an z; ring,abs_mul,abs_of_nonpos (by norm_num : (-10:ℝ) ≤ 0)]
    exact (mul_le_mul_of_nonneg_left c (by norm_num : (0:ℝ) ≤ -(-10))).trans (by norm_num)
  have sm := LinearRate.estimate (near:=false) hm hx xm
  have sn := LinearRate.estimate (near:=near) hn hz zn
  refine ⟨polySlope z (ψ z) near,?_,?_⟩
  · cases near
    · exact Or.inl ⟨hz,rfl⟩
    · exact Or.inr ⟨hz,rfl⟩
  · have mt := LinearRate.gate_pos m (M.trans (by norm_num)) (by norm_num : (1:ℝ)≤10)
      (by norm_num : (1:ℝ)≤18) sm b
    have nt := LinearRate.gate_pos n (N.trans (by norm_num)) (by norm_num : (1:ℝ)≤100)
      (by norm_num : (1:ℝ)≤80) sn f
    have ot := LinearRate.gate_neg o (O.trans (by norm_num)) g (LinearRate.beta k)
    have nonneg : (0:ℝ) ≤ 1/10^20 := by norm_num
    simp only [jac,jTrial,Matrix.of_apply,Fin.forall_fin_succ,Fin.forall_fin_zero,
      Matrix.cons_val_zero,Matrix.cons_val_succ,sub_self,abs_zero,nonneg,true_and,and_true]
    exact ⟨⟨mt,LinearRate.loss a b⟩,⟨nt,LinearRate.loss c f⟩,ot,LinearRate.loss g k⟩

end HH8
#print axioms HH8.jac_approx

````

### `formal/Local8.lean`

````lean
<!-- R8 formal/Local8.lean 2507 8c37c4e4917f1ab794d833f9852bd0529c45a073c9d0b820801b57d98ea146e7 -->
import LocalCore8
import Field8

/-!
# One whole time slab of the physical trajectory

An approximate matrix differential equation gives a uniform enclosure
on the true deviations from the four center polynomials. The tube test
only uses the current deviation, never a presumed future enclosure.
-/
noncomputable section
namespace HH8
open Set Matrix HHTrial HHHit HHLink

theorem localTube {x : State} {n : ℕ} {p : Packet}
    {F dF J : ℝ → RM} {w0 w e R : RV} {Fabs Jabs jtol ftol : RM}
    (safe : Safe x)
    (initial : ∀ i, |δ x n p 0 i| ≤ w0 i)
    (id0 : F 0 = 1)
    (df_ok : ∀ s ∈ Icc (0:ℝ) (1/16), ∀ i j, HasDerivAt (fun t => F t i j) (dF s i j) s)
    (fmag : ∀ s ∈ Icc (0:ℝ) (1/16), ∀ i j, |F s i j| ≤ Fabs i j)
    (posJ : ∀ i j, 0 ≤ Jabs i j)
    (posE : ∀ i, 0 < e i)
    (width : ∀ i, (∑ j, Fabs i j * w0 j) + e i < w i)
    (exit : ∀ i, (∑ j, Jabs i j * e j) + R i < 16 * e i)
    (resid : ∀ s ∈ Icc (0:ℝ) (1/16), ∀ i,
      |HHField.field HH26.J0 (p.ref s) i - p.vel s i| ≤ 1/10^29)
    (small : ∀ i, w i ≤ 1/100)
    (box : ∀ s ∈ Icc (0:ℝ) (1/16), FieldBox (p.ref s) ∧
      ∃ sn, NSlope ((10 - p.ref s 0)/10) sn ∧ ∀ i j,
        |jac (p.ref s) (farSlope ((25 - p.ref s 0)/10)) sn i j - J s i j| ≤ jtol i j)
    (jmag : ∀ s ∈ Icc (0:ℝ) (1/16), ∀ i j, |J s i j| ≤ Jabs i j)
    (fdev : ∀ s ∈ Icc (0:ℝ) (1/16), ∀ i j, |dF s i j - (J s * F s) i j| ≤ ftol i j)
    (charge : ∀ i, 1/10^29 + nonlinear w i + (∑ j, jtol i j * w j) +
      (∑ j, ftol i j * w0 j) ≤ R i) :
    ∀ s ∈ Icc (0:ℝ) (1/16), ∀ i, |δ x n p s i - (F s *ᵥ δ x n p 0) i| ≤ e i ∧
      |δ x n p s i| ≤ w i ∧ |δv x n p s i| ≤ (∑ j, Jabs i j * w j) + R i := by
  have both (s : ℝ) (hs : s ∈ Icc (0:ℝ) (1/16)) (small_z : ∀ i, |δ x n p s i| ≤ w i) :
      ∀ i, |δv x n p s i - (dF s *ᵥ δ x n p 0) i| ≤
        (∑ j, Jabs i j * |δ x n p s j - (F s *ᵥ δ x n p 0) j|) + R i ∧
        |δv x n p s i| ≤ (∑ j, Jabs i j * w j) + R i := by
    obtain ⟨b,sn,ns,approx⟩ := box s hs
    have linear := field_remainder b small small_z ns HH26.J0
    have cost := defect8 (resid s hs) small_z linear approx
    exact lift8 initial small_z (jmag s hs) (fdev s hs) charge cost
  exact tube initial id0 (fun s hs => δ_deriv safe s hs.1) df_ok fmag posJ posE width exit
    (fun s hs k i => (both s hs k i).1) (fun s hs k i => (both s hs k i).2)

end HH8
#print axioms HH8.localTube

````

### `formal/LocalCore8.lean`

````lean
<!-- R8 formal/LocalCore8.lean 4267 883fd877471fd423d97eb5a43ba2fd46f83236b709a69e2e488e47fbb644318f -->
import Tube8
import Transit8
import NSlope8

/-! # A physical deviation from the packet center and its local linearization -/
noncomputable section
namespace HH8
open Set Matrix HHTrial HHHit HHLink

def δ (x : State) (n : ℕ) (p : Packet) (s : ℝ) : RV :=
  pack (traj x (time n+s)) - p.ref s

def δv (x : State) (n : ℕ) (p : Packet) (s : ℝ) : RV :=
  pack (field HH26.J0 (traj x (time n+s))) - p.vel s

variable {x : State} {n : ℕ} {p : Packet}

theorem δ_deriv (safe : Safe x) (s : ℝ) (hs : 0 ≤ s) (i : Fin 4) :
    HasDerivAt (fun t => δ x n p t i) (δv x n p s i) s := by
  unfold δv
  rw [field_eq]
  exact (HHTransit.local_deriv safe n s hs i).sub (derivP (p.y.get i) s)

def linkOK (p q : Packet) : Bool :=
  decide (∀ j, (p.y.get j).sum = (q.y.get j).headD 0)

theorem link8 {q : Packet} (ok : linkOK p q = true) :
    δ x (n+1) q 0 = δ x n p (1/16) := by
  have glue := of_decide_eq_true ok
  funext j
  simp only [δ,time_next,add_zero,Pi.sub_apply,Packet.ref,finishP,zero,glue]

theorem close8 {w D : ℝ}
    (box : ∀ s ∈ Icc (0:ℝ) (1/16), |δ x n p s 0| ≤ w ∧ |δv x n p s 0| ≤ D)
    (small : w ≤ 1/10^5) (speed : D ≤ 1/8) : HHTransit.Close x n p :=
  fun s hs => ⟨(box s hs).1.trans small,(box s hs).2.trans speed⟩

theorem mvBound8 {M B : RM} {z w : RV} (i : Fin 4) (m : ∀ j, |M i j| ≤ B i j)
    (b : ∀ j, |z j| ≤ w j) : |(M *ᵥ z) i| ≤ ∑ j, B i j * w j :=
  (HHGram.row_bound b (M i)).trans (Finset.sum_le_sum fun j _ =>
    mul_le_mul_of_nonneg_right (m j) ((abs_nonneg _).trans (b j)))

/-- The local error budget separates the center residual, nonlinear remainder
and error in the coefficients of the approximate Jacobian. -/
theorem defect8 {w : RV} {s : ℝ} {J L jtol : RM}
    (resid : ∀ i, |HHField.field HH26.J0 (p.ref s) i - p.vel s i| ≤ 1/10^29)
    (small : ∀ i, |δ x n p s i| ≤ w i)
    (linear : ∀ i, |HHField.field HH26.J0 (p.ref s + δ x n p s) i -
      HHField.field HH26.J0 (p.ref s) i - (L *ᵥ δ x n p s) i| ≤ nonlinear w i)
    (approx : ∀ i j, |L i j - J i j| ≤ jtol i j) (i : Fin 4) :
    |δv x n p s i - (J *ᵥ δ x n p s) i| ≤
      1/10^29 + nonlinear w i + (∑ j, jtol i j * w j) := by
  have eq : δv x n p s i - (J *ᵥ δ x n p s) i =
      HHField.field HH26.J0 (p.ref s) i - p.vel s i +
      (HHField.field HH26.J0 (p.ref s + δ x n p s) i -
        HHField.field HH26.J0 (p.ref s) i - (L *ᵥ δ x n p s) i) +
      ((L-J) *ᵥ δ x n p s) i := by
    rw [sub_mulVec]
    simp only [δv,δ,field_eq,Pi.sub_apply,add_sub_cancel]
    ring
  rw [eq]
  refine (abs_add_le _ _).trans (add_le_add ?_ (mvBound8 (M:=L-J) i (approx i) small))
  exact (abs_add_le _ _).trans (add_le_add (resid i) (linear i))

theorem lift8 {w0 w R z dz z0 : RV} {J Jabs jtol ftol F dF : RM}
    (initial : ∀ i, |z0 i| ≤ w0 i)
    (box : ∀ i, |z i| ≤ w i)
    (jmag : ∀ i j, |J i j| ≤ Jabs i j)
    (fdev : ∀ i j, |dF i j - (J * F) i j| ≤ ftol i j)
    (charge : ∀ i, 1/10^29 + nonlinear w i + (∑ j, jtol i j * w j) +
      (∑ j, ftol i j * w0 j) ≤ R i)
    (cost : ∀ i, |dz i - (J *ᵥ z) i| ≤ 1/10^29 + nonlinear w i + (∑ j, jtol i j * w j))
    (i : Fin 4) :
    |dz i - (dF *ᵥ z0) i| ≤ (∑ j, Jabs i j * |z j - (F *ᵥ z0) j|) + R i ∧
      |dz i| ≤ (∑ j, Jabs i j * w j) + R i := by
  have rem := mvBound8 (M:=dF-J*F) i (fdev i) initial
  constructor
  · have main : |(J *ᵥ (z - F *ᵥ z0)) i| ≤ ∑ j, Jabs i j * |z j - (F *ᵥ z0) j| :=
      mvBound8 (M:=J) (w:=fun j => |z j - (F *ᵥ z0) j|) i (jmag i) (fun _ => le_rfl)
    have eq : dz i - (dF *ᵥ z0) i = (J *ᵥ (z - F *ᵥ z0)) i +
        ((dz i - (J *ᵥ z) i) - ((dF - J*F) *ᵥ z0) i) := by
      rw [sub_mulVec,mulVec_sub,mulVec_mulVec]
      simp only [Pi.sub_apply]
      ring
    rw [eq]
    refine (abs_add_le _ _).trans (add_le_add main ?_)
    exact (abs_sub _ _).trans ((add_le_add (cost i) rem).trans (charge i))
  · calc
      _ = |(J *ᵥ z) i + (dz i - (J *ᵥ z) i)| := by rw [add_sub_cancel]
      _ ≤ _ := by
        refine (abs_add_le _ _).trans (add_le_add (mvBound8 (M:=J) i (jmag i) box) ?_)
        exact (cost i).trans ((le_add_of_nonneg_right ((abs_nonneg _).trans rem)).trans (charge i))

end HH8
#print axioms HH8.lift8

````

### `formal/Mask8.lean`

````lean
<!-- R8 formal/Mask8.lean 3964 b01bab4fe1a8f4afe1706e27077ac2253651d04818a35eaa92e2b40e6ce1a124 -->
import PTrial

/-! A single integer mask bounds all signed digits of a residual. -/
namespace HH8.Pack
open HHTrial
open HHPacked

def rep (B a : ℕ) : ℕ → ℕ
| 0 => 0
| n+1 => a + B*rep B a n

private theorem pieces {B k m : ℕ} (eq : B = 2^k) (d : 2*m < B)
    (n : ℕ) (x : ℕ) (h : x &&& rep B (2*m-1) (n+1) = x) :
    x % B ≤ 2*m-1 ∧ (x / B) &&& rep B (2*m-1) n = x / B := by
  have l : 2*m-1 < B := by omega
  have bp : 0 < B := by omega
  have a := congrArg (· % B) h
  have b := congrArg (· / B) h
  have em : (x &&& rep B (2*m-1) (n+1)) % B =
      x%B &&& (rep B (2*m-1) (n+1) %B) := by rw [eq,Nat.and_mod_two_pow]
  have ed : (x &&& rep B (2*m-1) (n+1)) / B =
      x/B &&& (rep B (2*m-1) (n+1) /B) := by rw [eq,Nat.and_div_two_pow]
  rw [em,rep,Nat.add_mul_mod_self_left,Nat.mod_eq_of_lt l] at a
  rw [ed,rep,Nat.add_mul_div_left _ _ bp,Nat.div_eq_of_lt l,zero_add] at b
  exact ⟨a ▸ (Nat.and_le_right (n := x % B) (m := 2*m-1)),b⟩

theorem decode {B k m : ℕ} (eq : B = 2^k) (d : 2*m < B) (hm : 0 < m)
    (n : ℕ) (x : ℕ) (z : ℤ) (ex : z = (x:ℤ) - rep B m n)
    (hx : x &&& rep B (2*m-1) n = x) :
    pack B (digits B n z) = z ∧ mass (digits B n z) ≤ (n:ℤ)*m := by
  induction n generalizing z x with
  | zero =>
    simp [rep] at hx
    subst x
    simp [ex,rep,digits,pack,mass]
  | succ n ih =>
    obtain ⟨rem,tail⟩ := pieces eq d n x hx
    let u : ℤ := (x%B:ℕ) - (m:ℤ)
    let v : ℤ := (x/B:ℕ) - (rep B m n:ℤ)
    have ez : z = u + (B:ℤ)*v := by
      rw [ex,rep]
      unfold u v
      push_cast
      have p : ((x%B:ℕ):ℤ) + (B:ℤ)*((x/B:ℕ):ℤ) = x := by exact_mod_cast Nat.mod_add_div x B
      push_cast at p
      linarith only [p]
    have pos : (0:ℤ) < B := by omega
    have bound : -(m:ℤ) ≤ u ∧ u < m := by unfold u; omega
    have lift : (z + B / 2) % B - B / 2 = u := by
      rw [ez,add_right_comm,Int.add_mul_emod_self_left,Int.emod_eq_of_lt (by omega) (by omega)]
      omega
    have cut : (z-u) / B = v := by rw [ez,add_sub_cancel_left,Int.mul_ediv_cancel_left _ pos.ne']
    obtain ⟨p,q⟩ := ih _ v rfl tail
    by_cases h : z = 0
    · simp [digits,h,pack,mass]
    · rw [digits,if_neg h]
      dsimp only
      rw [lift,cut,pack,mass,p]
      refine ⟨by linarith only [ez],?_⟩
      push_cast
      rw [add_mul,one_mul]
      have : |u| ≤ (m:ℤ) := abs_le.mpr ⟨bound.1,bound.2.le⟩
      omega

theorem rep_mul (B a n : ℕ) : rep B a n = a * rep B 1 n := by
  induction n with
  | zero => simp [rep]
  | succ n ih => rw [rep,rep,ih]; ring

def check (n : ℕ) (e : Expr) (budget : ℤ) : Bool :=
  let B : ℕ := 2 ^ ((e.size + budget).toNat.log2+2)
  let m : ℕ := 2 ^ (budget.toNat / n).log2
  let f := rep B 1 n
  let z := e.code B + ((m*f:ℕ):ℤ)
  decide (0 < m ∧ 2*m < B ∧ (n:ℤ)*m ≤ budget ∧ e.size+budget < B ∧
    0 ≤ z ∧ z.toNat &&& ((2*m-1)*f) = z.toNat)

theorem sound {n : ℕ} {e : Expr} {budget : ℤ} (ok : check n e budget = true)
    {t : ℝ} (ht : |t| ≤ 1) : |e.value t| ≤ (budget : ℝ) := by
  let k : ℕ := (e.size+budget).toNat.log2+2
  let B : ℕ := 2 ^ k
  let m : ℕ := 2 ^ (budget.toNat / n).log2
  let z := e.code B + ((m*rep B 1 n:ℕ):ℤ)
  simp only [check,decide_eq_true_eq] at ok
  obtain ⟨hm,hb,mb,hsize,hz,mask⟩ := ok
  have ex : e.code B = (z.toNat:ℤ) - rep B m n := by
    rw [Int.toNat_of_nonneg hz,rep_mul B m n]
    exact (add_sub_cancel_right (e.code B) (((m*rep B 1 n:ℕ):ℤ))).symm
  have hh : z.toNat &&& rep B (2*m-1) n = z.toNat := by
    rw [rep_mul]
    exact mask
  obtain ⟨p,q⟩ := decode (B:=B) (m:=m) (k:=k) rfl hb hm n z.toNat (e.code B) ex hh
  have h : mass (digits B n (e.code B)) ≤ budget := q.trans mb
  refine Expr.verified (B:=B) (w:=digits B n (e.code B)) ?_ ht
  simp only [Expr.verify,decide_eq_true_eq]
  exact ⟨by unfold B; positivity,lt_of_le_of_lt (add_le_add le_rfl h) hsize,p.symm,h⟩

end HH8.Pack
#print axioms HH8.Pack.sound

````

### `formal/NSlope8.lean`

````lean
<!-- R8 formal/NSlope8.lean 191 803a2ce7c9d902d9ded20b1ca916180a960c1990e5723d6ac588b805b60a5120 -->
import FieldDefs8
import Psi8

namespace HH8
open HHRates

def NSlope (z sn : ℝ) : Prop :=
  (1/10 ≤ |z| ∧ sn = farSlope z) ∨ (|z| ≤ 1/4 ∧ sn = ψ z * (ψ z * D8 z - 1))

end HH8

````

### `formal/Polys8.lean`

````lean
<!-- R8 formal/Polys8.lean 381 2bc016de283ffece88196d3e1ae81cde07b0a10e415fc4fa025fabb2aa028eb2 -->
import Base8

namespace HH8
abbrev PM := Fin 4 → Fin 4 → List ℤ
noncomputable def pm (F : PM) (t : ℝ) : RM :=
  Matrix.of fun i j => HHPacked.curve (t*16) (F i j) / (S:ℝ)
noncomputable def dpm (F : PM) (t : ℝ) : RM :=
  Matrix.of fun i j => HHPacked.curve (t*16) (HHPacked.prime (F i j)) * 16 / (S:ℝ)
def mag (F : PM) : IM := fun i j => HHPacked.mass (F i j)
end HH8

````

### `formal/Psi8.lean`

````lean
<!-- R8 formal/Psi8.lean 9625 02879be72ff877dad19ec5dc53ac7b9f9bfd3dc6abcdce386daa2995c7838e20 -->
import HHRates
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus

/-!
# First-order activation increments, including the removable singularity

Write K(z) = ∫ exp(tz), L(z) = ∫ t exp(tz), with both integrals over [0,1].
The normalized first moment θ = L/K lies between zero and one.  The linear
coefficient is −ψ θ.  The two terms left in our error formula have opposite
signs, so their individual bounds suffice.
-/

noncomputable section
namespace HH8
open Real Set HHRates

def D8 (z : ℝ) : ℝ := ∑ k ∈ Finset.range 9, z^k / ((k+2).factorial:ℝ)

namespace Activation

def K (z : ℝ) := ∫ t : ℝ in (0:ℝ)..1, exp (t*z)
def L (z : ℝ) := ∫ t : ℝ in (0:ℝ)..1, t * exp (t*z)
def θ (z : ℝ) := ψ z * L z

private theorem ce (z : ℝ) : Continuous (fun t : ℝ => exp (t*z)) :=
  (continuous_id.mul continuous_const).rexp

private theorem de (z t : ℝ) : HasDerivAt (fun x => exp (x*z)) (z * exp (t*z)) t := by
  simpa [mul_comm] using ((hasDerivAt_id' t).mul_const z).exp

theorem k_id (z : ℝ) : z * K z = exp z - 1 := by
  unfold K
  rw [← intervalIntegral.integral_const_mul]
  have h : ∀ t ∈ uIcc (0:ℝ) 1, HasDerivAt (fun x => exp (x*z)) (z * exp (t*z)) t :=
    fun t _ => de z t
  simpa using intervalIntegral.integral_eq_sub_of_hasDerivAt h
    ((continuous_const.mul (ce z)).intervalIntegrable 0 1)

theorem l_id (z : ℝ) : K z + z * L z = exp z := by
  have h : ∀ t ∈ uIcc (0:ℝ) 1,
      HasDerivAt (fun x => x * exp (x*z)) (exp (t*z) + z * (t * exp (t*z))) t := by
    intro t _
    rw [show exp (t*z) + z * (t * exp (t*z)) = 1*exp (t*z) + t * (z * exp (t*z)) by ring]
    exact (hasDerivAt_id' t).mul (de z t)
  have f : Continuous (fun t : ℝ => z * (t*exp (t*z))) := continuous_const (y := z) |>.mul (continuous_id.mul (ce z))
  unfold K L
  rw [← intervalIntegral.integral_const_mul,
    ← intervalIntegral.integral_add ((ce z).intervalIntegrable 0 1) (f.intervalIntegrable 0 1)]
  simpa using intervalIntegral.integral_eq_sub_of_hasDerivAt h
    (((ce z).add f).intervalIntegrable 0 1)

theorem reciprocal (z : ℝ) : ψ z * K z = 1 := by
  by_cases h : z = 0
  · simp [h,K,ψ]
  · have ne : exp z - 1 ≠ 0 := sub_ne_zero.mpr fun he =>
      h (exp_injective (he.trans exp_zero.symm))
    rw [psi_ne h,div_mul_eq_mul_div,k_id,div_self ne]

theorem theta_bounds (z : ℝ) : 0 ≤ θ z ∧ θ z ≤ 1 := by
  have hn : 0 ≤ L z := intervalIntegral.integral_nonneg zero_le_one
    (fun t ht => mul_nonneg ht.1 (exp_pos _).le)
  have hb : L z ≤ K z := intervalIntegral.integral_mono_on zero_le_one
    ((continuous_id.mul (ce z)).intervalIntegrable 0 1) ((ce z).intervalIntegrable 0 1)
    (fun t ht => mul_le_of_le_one_left (exp_pos _).le ht.2)
  exact ⟨mul_nonneg (psi_pos _).le hn,
    (mul_le_mul_of_nonneg_left hb (psi_pos z).le).trans_eq (reciprocal _)⟩

theorem moments {z d : ℝ} (hd : |d| ≤ 1) :
    0 ≤ K (z+d) - K z - d * L z ∧ K (z+d) - K z - d * L z ≤ d^2 * K z := by
  have he := (ce z).intervalIntegrable (μ := MeasureTheory.volume) 0 1
  have hl : IntervalIntegrable (fun t : ℝ => d * (t*exp (t*z))) MeasureTheory.volume 0 1 :=
    (continuous_const (y := d) |>.mul (continuous_id.mul (ce z))).intervalIntegrable
      (μ := MeasureTheory.volume) 0 1
  have he' := (ce (z+d)).intervalIntegrable (μ := MeasureTheory.volume) 0 1
  have eq (t : ℝ) : exp (t*(z+d)) - exp (t*z) - d*(t*exp (t*z)) =
      (exp (t*d) - 1 - t*d)*exp (t*z) := by
    rw [mul_add,exp_add]
    ring
  unfold K L
  rw [← intervalIntegral.integral_const_mul, ← intervalIntegral.integral_const_mul,
    ← intervalIntegral.integral_sub he' he,← intervalIntegral.integral_sub (he'.sub he) hl]
  constructor
  · apply intervalIntegral.integral_nonneg zero_le_one
    intro t _
    rw [eq]
    exact mul_nonneg (by linarith only [add_one_le_exp (t*d)]) (exp_pos _).le
  · apply intervalIntegral.integral_mono_on zero_le_one ((he'.sub he).sub hl)
      ((continuous_const.mul (ce z)).intervalIntegrable 0 1)
    intro t ht
    rw [eq]
    have sml : |t*d| ≤ |d| := by
      rw [abs_mul,abs_of_nonneg ht.1]
      exact mul_le_of_le_one_left (abs_nonneg _) ht.2
    apply mul_le_mul_of_nonneg_right _ (exp_pos _).le
    have b := abs_exp_sub_one_sub_id_le (sml.trans hd)
    have s := pow_le_pow_left₀ (abs_nonneg _) sml 2
    rw [sq_abs,sq_abs] at s
    exact (le_abs_self _).trans (b.trans s)


theorem norm_psi (x : ℝ) : |ψ x| ≤ 1 + |x| := by
  have l := psi_lip x 0
  rw [show ψ 0 = 1 from if_pos rfl,sub_zero] at l
  rw [abs_of_pos (psi_pos _)]
  linarith only [le_abs_self (ψ x - 1),l]

theorem increment {z d : ℝ} (hz : |z| ≤ 3) (hd : |d| ≤ 1/10) :
    |ψ (z+d) - ψ z + ψ z * θ z * d| ≤ 5*d^2 := by
  let r := ψ z * (K (z+d) - K z - d*L z)
  have m := moments (z:=z) (hd.trans (by norm_num : (1:ℝ)/10 ≤ 1))
  have rn : 0 ≤ r := mul_nonneg (psi_pos _).le m.1
  have ru : r ≤ d^2 := (mul_le_mul_of_nonneg_left m.2 (psi_pos _).le).trans_eq
    (by rw [mul_left_comm,reciprocal,mul_one])
  have eq : ψ (z+d) - ψ z + ψ z * θ z * d =
      (ψ z - ψ (z+d)) * d * θ z - ψ (z+d) * r := by
    unfold r θ
    linear_combination ψ z * reciprocal (z+d) - ψ (z+d) * reciprocal z
  have a : 0 ≤ (ψ z - ψ (z+d)) * d := by
    rcases le_total 0 d with he|he
    · exact mul_nonneg (sub_nonneg.mpr (psi_anti (le_add_of_nonneg_right he))) he
    · exact mul_nonneg_of_nonpos_of_nonpos
        (sub_nonpos.mpr (psi_anti (add_le_of_nonpos_right he))) he
  have b : (ψ z - ψ (z+d)) * d ≤ d^2 := by
    have t := psi_lip (z+d) z
    rw [add_sub_cancel_left,abs_sub_comm] at t
    apply (le_abs_self _).trans
    rw [abs_mul]
    exact (mul_le_mul_of_nonneg_right t (abs_nonneg _)).trans_eq
      (by rw [← sq,sq_abs])
  have c : ψ (z+d) ≤ 5 := (le_abs_self _).trans ((norm_psi _).trans
    (by linarith only [abs_add_le z d,hz,hd]))
  have l := mul_le_mul c ru rn (by norm_num)
  have u := mul_le_of_le_one_right a (theta_bounds z).2
  rw [eq]
  exact abs_sub_le_iff.mpr ⟨by linarith only [b,u,sq_nonneg d,mul_nonneg (psi_pos (z+d)).le rn],
    by linarith only [l,mul_nonneg a (theta_bounds z).1]⟩

theorem θ_id (z : ℝ) : z * θ z = z - 1 + ψ z := by
  unfold θ
  linear_combination ψ z * l_id z - ψ z * k_id z + (z - 1) * reciprocal z

end Activation

open Activation

theorem psi_far {z d : ℝ} (hz : |z| ≤ 3) (h : 1/10 ≤ |z|) (hd : |d| ≤ 1/10) :
    |ψ (z+d) - ψ z - ψ z * (1 - ψ z - z) / z * d| ≤ 5*d^2 := by
  have hn : z ≠ 0 := abs_pos.mp ((by norm_num : (0:ℝ) < 1/10).trans_le h)
  have e : ψ z * (1 - ψ z - z) / z = -(ψ z * θ z) := by
    apply (div_eq_iff hn).mpr
    linear_combination ψ z * θ_id z
  rw [e,neg_mul,sub_neg_eq_add]
  exact increment hz hd


namespace Activation

private theorem L_zero : L 0 = 1/2 := by
  have h : ∀ t ∈ uIcc (0:ℝ) 1, HasDerivAt (fun x => x*x/2) (t * exp (t*0)) t := by
    intro t _
    rw [show t * exp (t*0) = (1*t + t*1) / 2 by simp]
    exact ((hasDerivAt_id' t).mul (hasDerivAt_id' t)).div_const 2
  have f : Continuous (fun t : ℝ => t * exp (t*0)) := continuous_id.mul (ce 0)
  simpa [L] using intervalIntegral.integral_eq_sub_of_hasDerivAt h (f.intervalIntegrable 0 1)

private theorem Taylor_eq (z : ℝ) :
    (∑ k ∈ Finset.range 11, z^k / (k.factorial:ℝ)) = 1 + z + z^2 * D8 z := by
  rw [show 11 = (2+9:ℕ) by decide,Finset.sum_range_add,
    show (∑ k ∈ Finset.range 2, z^k / (k.factorial:ℝ)) = 1 + z by
      norm_num [Finset.sum_range_succ,Nat.factorial],D8,Finset.mul_sum]
  apply congrArg ((1+z) + ·)
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [pow_add, Nat.add_comm 2 k,mul_div_assoc]

private theorem D8_error {z : ℝ} (hz : |z| ≤ 1/4) :
    |D8 z - (K z - L z)| ≤ 1/10^12 := by
  by_cases h : z = 0
  · have h0 : D8 0 = 1/2 := by
      norm_num [D8,Finset.sum_range_succ,Nat.factorial]
    rw [h,h0,L_zero,show K 0 = 1 by simp [K]]
    norm_num
  have b := Real.exp_bound (hz.trans (by norm_num : (1:ℝ)/4 ≤ 1)) (n:=11) (by decide)
  rw [Taylor_eq] at b
  have e : exp z - (1 + z + z^2*D8 z) = z^2 * ((K z - L z) - D8 z) := by
    linear_combination z * l_id z - (z+1) * k_id z
  rw [e,abs_mul,abs_pow,abs_sub_comm] at b
  apply (mul_le_mul_iff_right₀ (pow_pos (abs_pos.mpr h) 2)).mp
  apply b.trans
  rw [show 11 = (2+9:ℕ) by decide,pow_add,mul_assoc]
  apply mul_le_mul_of_nonneg_left _ (sq_nonneg _)
  apply (mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (abs_nonneg _) hz 9)
    (by positivity : (0:ℝ) ≤ ((11:ℕ).succ:ℝ)/((11:ℕ).factorial* (11:ℝ)))).trans
  norm_num [Nat.factorial]

theorem coeff_near {z : ℝ} (hz : |z| ≤ 1/4) :
    |ψ z * (ψ z * D8 z - 1) + ψ z * θ z| ≤ 1/10^10 := by
  have hψ : |ψ z| ≤ 2 := (norm_psi z).trans (by linarith only [hz])
  have eq : ψ z * (ψ z * D8 z - 1) + ψ z * θ z = (ψ z)^2 * (D8 z - (K z - L z)) := by
    unfold θ
    linear_combination ψ z * reciprocal z
  rw [eq,abs_mul,abs_pow]
  exact (mul_le_mul (pow_le_pow_left₀ (abs_nonneg _) hψ 2) (D8_error hz)
    (abs_nonneg _) (by norm_num)).trans (by norm_num)

end Activation

theorem psi_near {z d : ℝ} (hz : |z| ≤ 1/4) (hd : |d| ≤ 1/10) :
    |ψ (z+d) - ψ z - ψ z * (ψ z * D8 z - 1) * d| ≤ 5*d^2 + 1/10^10 * |d| := by
  rw [show ψ (z+d) - ψ z - ψ z * (ψ z * D8 z - 1) * d =
    ψ (z+d) - ψ z + ψ z * θ z * d - (ψ z * (ψ z * D8 z - 1) + ψ z * θ z)*d by ring]
  apply (abs_sub _ _).trans
  rw [abs_mul]
  exact add_le_add (increment (hz.trans (by norm_num)) hd)
    (mul_le_mul_of_nonneg_right (coeff_near hz) (abs_nonneg _))

end HH8

#print axioms HH8.psi_far
#print axioms HH8.psi_near


````

### `formal/Quantitative8.lean`

````lean
<!-- R8 formal/Quantitative8.lean 10512 1c2ddda884c2596191e61340b8e066c32d5ea26372226e7016357af7a6cfbc72 -->
import RoundEight

/-!
# Quantitative margin on the entire tilted strip
Expose the slack in the three endpoint inequalities, independently
of any display rounding. Keep the original HH26.TiltedEdge theorem
and the graph reduction unchanged.
-/
noncomputable section
namespace HH8
open HHTrial HHHit HHLink HHSection HH26 Set HH26.Gram
open scoped Matrix

namespace Margin

def cap : Fin 3 → ℝ := ![353011/10^6,355459/10^6,108519/10^6]

def RowValid (k : Fin 3) : Prop :=
    (∑ i, |projection k i| * totalErr i) +
    (∑ l, |(projection k ᵥ* response - aim k) l|) < cap k

private theorem cons2 {α : Type} {m : ℕ} (x : α) (v : Fin (m+2) → α) :
    Matrix.vecCons x v 2 = v 1 := rfl
private theorem cons3 {α : Type} {m : ℕ} (x : α) (v : Fin (m+3) → α) :
    Matrix.vecCons x v 3 = v 2 := rfl

set_option maxHeartbeats 8000000 in
theorem rowsValid (k : Fin 3) : RowValid k := by
  have s2 : speedN 2 = 21947636 := rfl
  have s3 : speedN 3 = -1690062 := rfl
  have s0 : speedN 0 = 12677762610 := rfl
  have s1 : speedN 1 = 120983760 := rfl
  simp only [RowValid,Pi.sub_apply,Matrix.vecMul,dotProduct,Fin.sum_univ_succ,response,Matrix.of_apply]
  fin_cases k <;>
    norm_num [projection,extended,totalErr,err,vtol,speed,s0,s1,s2,s3,
      pred,predN,cons2,cons3,params,determinant,HH26.cross,HH26.dot,
      M,N,H,HH26.row,val,HH26.S,B,aim,cap,Pi.single_apply,show (2:Fin 3) ≠ 0 by decide,
      abs_of_pos,abs_of_neg]

theorem rowBound {b : V4} {q : Y} (hq : q ∈ cube)
    (e : ∀ i, |b i - pred i ⬝ᵥ params q| ≤ totalErr i) (k : Fin 3) :
    |projection k ⬝ᵥ b - aim k ⬝ᵥ params q| < cap k := by
  have ee : ∀ i, |(b - response *ᵥ params q) i| ≤ totalErr i := e
  have idn : projection k ⬝ᵥ b - aim k ⬝ᵥ params q =
      projection k ⬝ᵥ (b - response *ᵥ params q) +
      (projection k ᵥ* response - aim k) ⬝ᵥ params q := by
    rw [dotProduct_sub,Matrix.dotProduct_mulVec,sub_dotProduct]; ring
  rw [idn]
  exact lt_of_le_of_lt ((abs_add_le _ _).trans
    (add_le_add (HHGram.row_bound ee _) (HHGram.cube_row (unit hq) _))) (rowsValid k)


set_option maxHeartbeats 2500000
set_option maxRecDepth 20000

private theorem before : active 255 p255 fr255 := by
  have h16 := blockA
  have h32 := blockB h16
  have h48 := blockC h32
  have h64 := blockD h48
  have h80 := blockE h64
  have h96 := blockF h80
  have h112 := blockG h96
  have h128 := blockH h112
  have h144 := blockI h128
  have h160 := blockJ h144
  have h176 := blockK h160
  have h192 := blockL h176
  have h208 := blockM h192
  have h224 := blockN h208
  have h240 := blockO h224
  have h241 : active 241 p241 fr241 := carry h240 audit240 an240 bx240 (j_bound audit240 an240 bx240 jac240) ctl240 ln240 side240
  have h242 : active 242 p242 fr242 := carry h241 audit241 an241 bx241 (j_bound audit241 an241 bx241 jac241) ctl241 ln241 side241
  have h243 : active 243 p243 fr243 := carry h242 audit242 an242 bx242 (j_bound audit242 an242 bx242 jac242) ctl242 ln242 side242
  have h244 : active 244 p244 fr244 := carry h243 audit243 an243 bx243 (j_bound audit243 an243 bx243 jac243) ctl243 ln243 side243
  have h245 : active 245 p245 fr245 := carry h244 audit244 an244 bx244 (j_bound audit244 an244 bx244 jac244) ctl244 ln244 side244
  have h246 : active 246 p246 fr246 := carry h245 audit245 an245 bx245 (j_bound audit245 an245 bx245 jac245) ctl245 ln245 side245
  have h247 : active 247 p247 fr247 := carry h246 audit246 an246 bx246 (j_bound audit246 an246 bx246 jac246) ctl246 ln246 side246
  have h248 : active 248 p248 fr248 := carry h247 audit247 an247 bx247 (j_bound audit247 an247 bx247 jac247) ctl247 ln247 side247
  have h249 : active 249 p249 fr249 := carry h248 audit248 an248 bx248 (j_bound audit248 an248 bx248 jac248) ctl248 ln248 side248
  have h250 : active 250 p250 fr250 := carry h249 audit249 an249 bx249 (j_bound audit249 an249 bx249 jac249) ctl249 ln249 side249
  have h251 : active 251 p251 fr251 := carry h250 audit250 an250 bx250 (j_bound audit250 an250 bx250 jac250) ctl250 ln250 side250
  have h252 : active 252 p252 fr252 := carry h251 audit251 an251 bx251 (j_bound audit251 an251 bx251 jac251) ctl251 ln251 side251
  have h253 : active 253 p253 fr253 := carry h252 audit252 an252 bx252 (j_bound audit252 an252 bx252 jac252) ctl252 ln252 side252
  have h254 : active 254 p254 fr254 := carry h253 audit253 an253 bx253 (j_bound audit253 an253 bx253 jac253) ctl253 ln253 side253
  have h255 : active 255 p255 fr255 := carry h254 audit254 an254 bx254 (j_bound audit254 an254 bx254 jac254) ctl254 ln254 side254

  exact h255

private theorem complete : ∀ q ∈ cube, HHTransit.Prior (tilt 9 q) 255 ∧
    HHTransit.Close (tilt 9 q) 255 p255 ∧ Forecast q ∧ VelBand q := by
  intro q hq
  obtain ⟨close,forecast,vel⟩ := transport before audit255 an255 bx255
    (j_bound audit255 an255 bx255 jac255) ctl255 q hq
  refine ⟨(before q hq).1,close,finish_frame (w := fr256) hq ?_ (by decide +kernel),?_⟩
  · simp only [δ,stop,ite_true,add_sub_cancel] at forecast
    exact forecast
  · intro t ht k
    have localBound := vel rfl _ (nearEnd ht) k
    simp only [δv,add_sub_cancel,Pi.sub_apply] at localBound
    exact localBound

theorem terminal {q : Y} (hq : q ∈ cube) :
    ∃ t, First (tilt 9 q) t ∧ |t-T 9| < eta ∧
      let y := HH26.inv 10 (flow J0 (tilt 9 q,t))
      |y.1 - 3/2*q.1| < 353011/10^6 ∧ |y.2.1| < 355459/10^6 ∧ |y.2.2| < 108519/10^6 := by
  obtain ⟨h,c,f,vel⟩ := complete q hq
  obtain ⟨t,hit,near⟩ := firstFlight hq h c f
  refine ⟨t,hit,near,?_⟩
  let x := traj (tilt 9 q) t
  let y := HH26.inv 10 x
  have eq (k : Fin 3) : projection k ⬝ᵥ corrected x t = params y k := by
    rw [corrected,dotProduct_sub,dotProduct_smul,cancel,smul_zero,sub_zero]
    exact readProjection k (x:=x) hit.hit
  have bound (k : Fin 3) : |params y k - aim k ⬝ᵥ params q| < cap k := by
    rw [← eq]
    exact rowBound hq (atHit h.safe f vel near) k
  have x0 := bound 0
  have x1 := bound 1
  have x2 := bound 2
  change |y.1 - (Pi.single 0 (3/2) : V3) ⬝ᵥ params q| < 353011/10^6 at x0
  change |y.2.1 - (0 : V3) ⬝ᵥ params q| < 355459/10^6 at x1
  change |y.2.2 - (0 : V3) ⬝ᵥ params q| < 108519/10^6 at x2
  rw [single_dotProduct] at x0
  rw [zero_dotProduct,sub_zero] at x1 x2
  exact ⟨x0,x1,x2⟩


end Margin

theorem quantitative {x : State} (hx : x ∈ patch 9) :
    let y := HH26.inv 10 (P x)
    |y.1 - 3/2*ν 9 x| < 353011/10^6 ∧ |y.2.1| < 355459/10^6 ∧
      |y.2.2| < 108519/10^6 := by
  obtain ⟨q,hq,rfl⟩ := hx
  obtain ⟨_,hf,_,b⟩ := Margin.terminal hq
  rw [hf.value,read_tilt (by norm_num [Valid] : Valid 9)]
  exact b

theorem beyond_faces {x : State} (hx : x ∈ patch 9) :
    (ν 9 x = -1 → (HH26.inv 10 (P x)).1 < -(1146989/10^6)) ∧
    (ν 9 x = 1 → 1146989/10^6 < (HH26.inv 10 (P x)).1) := by
  obtain ⟨l,u⟩ := abs_lt.mp (quantitative hx).1
  constructor <;> intro e <;> linarith only [l,u,e]

theorem central_region {x : State} (hx : x ∈ patch 9) (h : |ν 9 x| ≤ 43/100) :
    P x ∈ region 10 := by
  obtain ⟨a,b,c⟩ := quantitative hx
  refine ⟨HH26.inv 10 (P x),⟨?_,?_,?_⟩, point_inv 10 (Single.timing strip9 hx).hit⟩
  · obtain ⟨l,u⟩ := abs_lt.mp a
    obtain ⟨hl,hu⟩ := abs_le.mp h
    constructor <;> linarith only [l,u,hl,hu]
  · exact abs_le.mp (b.le.trans (by norm_num))
  · exact abs_le.mp (c.le.trans (by norm_num))

/-- Any point whose return lies in the next tilted patch must have
started strictly within the central 27 percent of the launch direction. -/
theorem localization {x : State} (hx : x ∈ patch 9) (hy : P x ∈ patch 10) :
    |ν 9 x| < 27/100 := by
  obtain ⟨a,b,c⟩ := quantitative hx
  obtain ⟨q,hq,eq⟩ := hy
  rw [←eq,tilt,inv_point,expand] at a b c
  have hq1 := abs_le.mpr (show -1 ≤ q.1 ∧ q.1 ≤ 1 from hq.1)
  have ea : α 10 = 44338617113/10^12 := by
    change ((44338617113:ℤ):ℝ)/10^12 = _
    norm_num
  have eb : β 10 = -12752258913/10^12 := by
    change ((-12752258913:ℤ):ℝ)/10^12 = _
    norm_num
  have ec : γ 10 = 680458793/10^12 := by
    change ((680458793:ℤ):ℝ)/10^12 = _
    norm_num
  simp only [ea,eb,ec] at a
  rw [abs_lt] at a b c ⊢
  rw [abs_le] at hq1
  constructor <;> linarith only [a,b,c,hq1]


/-- The clock bound is tighter when one retains the signed voltage row
of the affine prediction at the common first hit. Units are ms. -/
theorem clock_margin {x : State} (hx : x ∈ patch 9) :
    |HH26.clock x - T 9| < 2022/10^12 := by
  obtain ⟨q,hq,rfl⟩ := hx
  obtain ⟨h,c,f,v⟩ := Margin.complete q hq
  obtain ⟨t,hit,near⟩ := firstFlight hq h c f
  rw [hit.time]
  have e := atHit h.safe f v near 0
  have z : (traj (tilt 9 q) t).1 = 9/2 := hit.hit
  change |(traj (tilt 9 q) t).1 - 9/2 - (t-T 9)*speed 0 -
      pred 0 ⬝ᵥ params q| ≤ totalErr 0 at e
  rw [z,sub_self,zero_sub] at e
  have p := HHGram.cube_row (unit hq) (pred 0)
  have d : |-(t-T 9)*speed 0| ≤ totalErr 0 + (∑ k, |pred 0 k|) := by
    rw [neg_mul,← sub_add_cancel (-((t-T 9)*speed 0)) (pred 0 ⬝ᵥ params q)]
    exact (abs_add_le _ _).trans (add_le_add e p)
  rw [abs_mul,abs_neg] at d
  norm_num [speed,speedN,totalErr,err,vtol,pred,predN,Fin.sum_univ_succ] at d
  linarith only [d]

/-- Every transverse line reaches every target level, and all such
hits on the target patch come from a restricted range in that line. -/
theorem narrow_cover (b c r : ℝ) (hb : b ∈ U) (hc : c ∈ U) (hr : r ∈ U) :
    ∃ s : ℝ, |s| < 27/100 ∧ P (tilt 9 (s,b,c)) ∈ patch 10 ∧
      ν 10 (P (tilt 9 (s,b,c))) = r := by
  obtain ⟨δ,hd,_,_,_,all⟩ := family_of_crossings
  obtain ⟨_,_,lines,_⟩ := all J0 (by rw [sub_self,abs_zero];exact hd.le)
  obtain ⟨s,hs,hp,eq⟩ := lines b hb c hc r hr
  have mem : tilt 9 (s,b,c) ∈ patch 9 := ⟨(s,b,c),⟨hs,hb,hc⟩,rfl⟩
  have via : nextAt J0 (tilt 9 (s,b,c)) = P (tilt 9 (s,b,c)) := by
    have f := Single.timing strip9 mem
    exact Joint.returned (s:=HH26.clock (tilt 9 (s,b,c))) ⟨f.pos,f.hit,f.up,f.earlier⟩
  rw [via] at hp eq
  have loc := localization mem hp
  rw [read_tilt (by norm_num [Valid] : Valid 9)] at loc
  exact ⟨s,loc,hp,eq⟩

end HH8
#check HH8.clock_margin
#check HH8.narrow_cover
#print axioms HH8.clock_margin
#print axioms HH8.narrow_cover



#check HH8.Margin.terminal
#check HH8.quantitative
#print axioms HH8.Margin.terminal
#print axioms HH8.quantitative
#print axioms HH8.beyond_faces
#print axioms HH8.central_region
#print axioms HH8.localization

````

### `formal/Reject8.lean`

````lean
<!-- R8 formal/Reject8.lean 1773 80083965692cbce2dc7678bfcde9dc312fdb4faecc0f44e5af48fee1ff2f5557 -->
import Raw8A
import Raw8J
import Raw8P
import Budget8

/-! # Controls on the full-strip error propagation
The budget checks on the extreme windows and the signed propagation
at a large intermediate deviation are compared to altered versions.
-/
namespace HH8.Controls

set_option maxHeartbeats 0
set_option maxRecDepth 12000

theorem launch : budgetOK false jj0 ff0 fr0.width ww0 ee0 = true := by decide +kernel
theorem finish : budgetOK true jj255 ff255 fr255.width ww255 ee255 = true := by decide +kernel
theorem transition : wrapOK fr144 fr145 mm144 cc144 cp144 ex144 = true := by decide +kernel

/-- Shrink a tight enclosing radius by one integer unit. -/
theorem narrow : budgetOK true jj255 ff255 fr255.width
    (fun i => if i=0 then ww255 i - 1 else ww255 i) ee255 = false := by decide +kernel

/-- An omitted comparison error would give a spurious improvement. -/
theorem no_error : budgetOK false jj0 ff0 fr0.width ww0 (fun _ => 0) = false := by decide +kernel

/-- Rotate the error directions incorrectly. -/
theorem unsigned : wrapOK fr144 fr145 mm144
    (fun i k => |cc144 i k|) (fun i k => |cp144 i k|) ex144 = false := by decide +kernel

/-- Ignore the correlations in the previous frame. -/
theorem lose_direction : wrapOK {fr144 with D := Wrap.Id} fr145 mm144 cc144 cp144 ex144 = false :=
  by decide +kernel

/-- Skip a central time slab. -/
theorem skip : wrapOK fr144 fr146 mm144 cc144 cp144 ex144 = false := by decide +kernel

/-- Use the wrong response to the first input parameter. -/
theorem opposite_face : wrapOK fr144
    {fr145 with V := fun i j => if j=0 then -(fr145.V i j) else fr145.V i j}
    mm144 cc144 cp144 ex144 = false := by decide +kernel

end HH8.Controls
#print axioms HH8.Controls.narrow
#print axioms HH8.Controls.opposite_face

````

### `formal/Robust8.lean`

````lean
<!-- R8 formal/Robust8.lean 5679 fe23191c68a528012410c7fda4313b1e478a029b2d80e44c5eb1c28eae018e7f -->
import Tilted

/-!
# A single tilted edge, independent of the other 26

A strict covering holds simultaneously for the entire closed strip on
some open current interval. At the fixed current each path across the
strip has a subpath sent across the next tilted strip. Thus these two
consequences use only the stated edge as a numerical premise.
-/
noncomputable section
namespace HH8
open Set Filter Topology HHHit HH26 HHSection

def StripAt (J : ℝ) (i j : ℤ) : Prop :=
  ∀ q ∈ cube, 0 < (field J (tilt i q)).1 ∧
    ∃ t, FirstAt J (tilt i q) t ∧ |t-T i| < eta ∧
      let y := HH26.inv j (flow J (tilt i q,t))
      |y.1 - 3/2*q.1| < 1/2 ∧ |y.2.1| < 1 ∧ |y.2.2| < 1

def Robust (i j : ℤ) : Prop :=
  ∃ δ : ℝ, 0 < δ ∧ δ ≤ 1/1000 ∧ ∀ J, |J-J0| < δ → StripAt J i j

def Crossing (i j : ℤ) : Prop :=
  ∀ (a b : ℝ), a ≤ b → ∀ g : ℝ → State,
    ContinuousOn g (Icc a b) → MapsTo g (Icc a b) (patch i) →
    HH.Ends (ν i (g a)) (ν i (g b)) →
    ∃ u w, a ≤ u ∧ u ≤ w ∧ w ≤ b ∧ ContinuousOn (P ∘ g) (Icc u w) ∧
      MapsTo (P ∘ g) (Icc u w) (patch j) ∧ HH.Ends (ν j (P (g u))) (ν j (P (g w)))

namespace Single

def Target (i j : ℤ) (z : Aug) (t : ℝ) : Prop :=
  |t-T i| < eta ∧
    let y := HH26.inv j (family (z,t))
    |y.1 - 3/2*ν i z.2| < 1/2 ∧ |y.2.1| < 1 ∧ |y.2.2| < 1

theorem target_open (i j : ℤ) : IsOpen {p : Aug × ℝ | Target i j p.1 p.2} := by
  have n : Continuous (fun p : Aug × ℝ => ν i p.1.2) :=
    (nu_cont i).comp continuous_fst.snd
  have e : Continuous (fun p : Aug × ℝ => HH26.inv j (family p)) :=
    (inv_cont j).comp family_cont
  unfold Target
  dsimp only
  repeat' first | apply IsOpen.and | apply isOpen_lt | fun_prop

variable {i j : ℤ}

theorem launch_persist (hi : Valid i) (edge : TiltedEdge i j) :
    ∀ᶠ J in 𝓝 J0, ∀ x ∈ patch i, Wide J → Safe x → x.1 = 9/2 →
      ∃ t, FirstAt J x t ∧ Target i j (J,x) t := by
  apply (patch_compact i).eventually_forall_of_forall_eventually
  rintro _ ⟨q,hq,rfl⟩
  obtain ⟨t,hf,near,limits⟩ := edge q hq
  have s := starts_of_region hi (patch_sub hi (show tilt i q ∈ patch i from ⟨q,hq,rfl⟩)) hf
  apply HH26.persist s hf
  apply (target_open i j).mem_nhds
  change Target i j (J0,tilt i q) t
  unfold Target
  rw [read_tilt hi]
  exact ⟨near,limits⟩

theorem timing (edge : TiltedEdge i j) {x : State} (hx : x ∈ patch i) :
    First x (clock x) := by
  obtain ⟨q,hq,rfl⟩ := hx
  obtain ⟨_,hf,_⟩ := edge q hq
  rwa [hf.time]

theorem output (hi : Valid i) (edge : TiltedEdge i j) {x : State} (hx : x ∈ patch i) :
    |(HH26.inv j (P x)).1 - 3/2*ν i x| < 1/2 ∧
    |(HH26.inv j (P x)).2.1| < 1 ∧ |(HH26.inv j (P x)).2.2| < 1 := by
  obtain ⟨q,hq,rfl⟩ := hx
  obtain ⟨_,hf,_,b⟩ := edge q hq
  rw [hf.value,read_tilt hi]
  exact b

theorem spans (hi : Valid i) (edge : TiltedEdge i j) {x y : State}
    (hx : x ∈ patch i) (hy : y ∈ patch i) (ends : HH.Ends (ν i x) (ν i y)) :
    HH.Spans (HH26.inv j (P x)).1 (HH26.inv j (P y)).1 := by
  obtain ⟨a,b⟩ := abs_lt.mp (output hi edge hx).1
  obtain ⟨c,d⟩ := abs_lt.mp (output hi edge hy).1
  rcases ends with ⟨l,r⟩|⟨r,l⟩
  · exact Or.inl ⟨by linarith only [b,l],by linarith only [c,r]⟩
  · exact Or.inr ⟨by linarith only [d,l],by linarith only [a,r]⟩

end Single

variable {i j : ℤ}

theorem robust (hi : Valid i) (edge : TiltedEdge i j) : Robust i j := by
  obtain ⟨d,hd,good⟩ := Metric.eventually_nhds_iff.mp (Single.launch_persist hi edge)
  refine ⟨min d (1/1000),lt_min hd (by norm_num),min_le_right _ _,?_⟩
  intro J hj q hq
  have w : Wide J := (lt_min_iff.mp hj).2.le
  have inPatch : tilt i q ∈ patch i := ⟨q,hq,rfl⟩
  obtain ⟨safe,v,a,_⟩ := launch hi (patch_sub hi inPatch)
  have up : 0 < (field J (tilt i q)).1 := by
    have e : (field J (tilt i q)).1 = (field J0 (tilt i q)).1 + (J-J0) := by
      simp only [field,drive]; ring
    linarith only [e,a,(abs_lt.mp (lt_min_iff.mp hj).2).1]
  obtain ⟨r,f,g⟩ := good (y := J) (by rw [Real.dist_eq];exact (lt_min_iff.mp hj).1)
    _ inPatch w safe v
  unfold Single.Target at g
  rw [read_tilt hi] at g
  exact ⟨up,r,f,g⟩

theorem crosses (hi : Valid i) (hj : Valid j) (edge : TiltedEdge i j) : Crossing i j := by
  intro a b hab g gc gm ends
  have starts : patch i ⊆ {x | Starts x} :=
    fun _ hx => starts_of_region hi (patch_sub hi hx) (Single.timing edge hx)
  have cp := (return_cont.mono starts).comp gc gm
  have sp :=
    Single.spans hi edge (gm (left_mem_Icc.mpr hab)) (gm (right_mem_Icc.mpr hab)) ends
  obtain ⟨l,r,al,lr,rb,ee,me⟩ :=
    HH.subcross hab ((inv_cont j).fst.comp_continuousOn cp) sp
  have sub := Icc_subset_Icc al rb
  have mg : MapsTo (P ∘ g) (Icc l r) (region j) := by
    intro u hu
    have hx := gm (sub hu)
    obtain ⟨_,h₂,h₃⟩ := Single.output hi edge hx
    exact ⟨HH26.inv j (P (g u)),⟨me hu,abs_le.mp h₂.le,abs_le.mp h₃.le⟩,
      point_inv j (Single.timing edge hx).hit⟩
  have ns := strip_spans hj (mg (left_mem_Icc.mpr lr)) (mg (right_mem_Icc.mpr lr)) ee
  obtain ⟨u,w,lu,uw,wr,ee',me'⟩ :=
    HH.subcross lr ((nu_cont j).comp_continuousOn (cp.mono sub)) ns
  have sub' := Icc_subset_Icc lu wr
  exact ⟨u,w,al.trans lu,uw,wr.trans rb,(cp.mono sub).mono sub',
    fun _ ht => restrict hj (mg (sub' ht)) (me' ht),ee'⟩

theorem robust9 (edge : TiltedEdge 9 10) : Robust 9 10 :=
  robust (by norm_num [Valid]) edge

theorem crosses9 (edge : TiltedEdge 9 10) : Crossing 9 10 :=
  crosses (by norm_num [Valid]) (by norm_num [Valid]) edge
end HH8

#print axioms HH8.robust9
#print axioms HH8.crosses9


````

### `formal/StripMap8.lean`

````lean
<!-- R8 formal/StripMap8.lean 14377 903eaffe270f2dcfebdf0094ee5cf610b902ff1d988c08022f7ce8d96359540b -->
import Robust8

/-!
# A continuous family of strip crossings

The existence of a strictly covering edge at one current gives a closed
interval of currents. On this interval the first-hit clock is jointly
continuous in the current and physical launch, and the return map embeds
each closed launch strip into the section. The entire output patch need
not lie in the image. The statement concerns paths across its two marked
faces and surjectivity on the transverse coordinate along each launch line.
-/
noncomputable section
namespace HH8
open Set Filter Topology HHHit HH26 HHSection

def elapsed (z : Aug) : ℝ := by
  classical
  exact if h : ∃ t, FirstAt z.1 z.2 t then h.choose else 0

def arrival (z : Aug) : State := family (z,elapsed z)

def nextAt (J : ℝ) (x : State) := arrival (J,x)

namespace Joint

def StartsAt (z : Aug) : Prop := Wide z.1 ∧ Safe z.2 ∧ z.2.1 = 9/2 ∧
  0 < (field z.1 z.2).1 ∧ ∃ t, FirstAt z.1 z.2 t

variable {J : ℝ} {x y : State} {s t : ℝ}

theorem unique (a : FirstAt J x s) (b : FirstAt J x t) : s = t := by
  rcases lt_trichotomy s t with h|h|h
  · exact (a.up.not_ge (b.earlier s a.pos h a.hit).le).elim
  · exact h
  · exact (b.up.not_ge (a.earlier t b.pos h b.hit).le).elim

theorem duration (a : FirstAt J x s) : elapsed (J,x) = s := by
  have h : ∃ t, FirstAt J x t := ⟨s,a⟩
  unfold elapsed
  rw [dif_pos h]
  exact unique h.choose_spec a

theorem returned (a : FirstAt J x s) : nextAt J x = flow J (x,s) := by
  rw [nextAt,arrival,duration a]
  rfl

/- This is the local argument of Near26.persist centered at an arbitrary
current with a physical flow, not just at J0. -/

private def volts (x : Aug) (s : ℝ) := (family (x,s)).1 - 9/2
private def speed (x : Aug) (s : ℝ) := (field x.1 (family (x,s))).1

private theorem voltCont : Continuous (fun q : Aug × ℝ => volts q.1 q.2) :=
  family_cont.fst.sub continuous_const

private theorem speedCont : Continuous (fun q : Aug × ℝ => speed q.1 q.2) :=
  (lifted_C1.continuous.comp (continuous_fst.fst.prodMk family_cont)).snd.fst

private theorem deriv {x : Aug} (hj : Wide x.1) (hx : Safe x.2) {u : ℝ} (hu : 0 ≤ u) :
    HasDerivAt (volts x) (speed x u) u := by
  have h : HasDerivAt (fun v => (family (x,v)).1) (speed x u) u := by
    simpa [speed,flow] using ((flow_complete hj).solves _ hx u hu).hasFDerivAt.fst.hasDerivAt
  exact h.sub_const (9/2)

private theorem slab {p : Aug} {s : ℝ} {R : Aug → ℝ → Prop}
    (test : ∀ᶠ q : Aug × ℝ in 𝓝 (p,s), R q.1 q.2) :
    ∃ δ : ℝ, 0 < δ ∧ ∀ᶠ q in 𝓝 p, ∀ u ∈ Icc (s-δ) (s+δ), R q u := by
  obtain ⟨d,hd,good⟩ := Metric.eventually_nhds_iff.mp test
  refine ⟨d/2,by linarith,Metric.eventually_nhds_iff.mpr ⟨d,hd,?_⟩⟩
  intro q hq u hu
  apply good (y := (q,u))
  rw [Prod.dist_eq, max_lt_iff]
  refine ⟨hq,?_⟩
  rw [Real.dist_eq,abs_lt]
  constructor <;> linarith [hu.1,hu.2]

/- Any strict target in joint input-time space persists. No bound on
the flight duration is needed. A neighborhood radius is not computed. -/
set_option maxHeartbeats 1600000 in
theorem persists (hp : StartsAt (J,x)) (f : FirstAt J x t)
    {R : Aug → ℝ → Prop} (op : ∀ᶠ z : Aug × ℝ in 𝓝 ((J,x),t), R z.1 z.2) :
    ∀ᶠ q : Aug in 𝓝 (J,x), Wide q.1 → Safe q.2 → q.2.1 = 9/2 →
      ∃ s, FirstAt q.1 q.2 s ∧ R q s := by
  let p : Aug := (J,x)
  let m := speed p t / 2
  have up : 0 < speed p t := f.up
  have hm : 0 < m := half_pos up
  have up0 : 0 < speed p 0 := by
    change 0 < (field J (flow J (x,0))).1
    rw [(flow_complete hp.1).start]
    exact hp.2.2.2.1
  obtain ⟨d,hd,start⟩ := slab (p := p) (s := 0)
    (R := fun q u => speed p 0 / 2 < speed q u)
    ((speedCont.continuousAt (x := (p,0))).eventually (lt_mem_nhds (half_lt_self up0)))
  have target : ∀ᶠ q : Aug × ℝ in 𝓝 (p,t), m < speed q.1 q.2 ∧
      R q.1 q.2 ∧ 0 < q.2 := by
    refine ((speedCont.continuousAt (x := (p,t))).eventually (lt_mem_nhds (half_lt_self up))).and ?_
    exact op.and
      ((continuous_snd.continuousAt (x := (p,t))).eventually (lt_mem_nhds f.pos))
  obtain ⟨r,hr,finish⟩ := slab (p := p) (s := t)
    (R := fun q u => m < speed q u ∧ R q u ∧ 0 < u) target
  have middle : ∀ᶠ q in 𝓝 p, ∀ u ∈ Icc d (t-r), volts q u ≠ 0 ∨ speed q u < 0 := by
    apply isCompact_Icc.eventually_forall_of_forall_eventually
    intro u hu
    by_cases hz : volts p u = 0
    · have neg : speed p u < 0 :=
        f.earlier u (hd.trans_le hu.1) (hu.2.trans_lt (sub_lt_self _ hr)) (sub_eq_zero.mp hz)
      exact ((speedCont.continuousAt (x := (p,u))).eventually (gt_mem_nhds neg)).mono (fun _ h => Or.inr h)
    · exact ((voltCont.continuousAt (x := (p,u))).eventually
        ((isOpen_ne (x := (0:ℝ))).mem_nhds hz)).mono (fun _ h => Or.inl h)
  have res : ∀ᶠ q in 𝓝 p, |volts q t| < m * (r/2) := by
    have c : Continuous (fun q => |volts q t|) :=
      (voltCont.comp (continuous_id.prodMk continuous_const)).abs
    have v0 : volts p t = 0 := sub_eq_zero.mpr f.hit
    exact c.continuousAt.eventually (gt_mem_nhds
      (show |volts p t| < m * (r/2) by rw [v0,abs_zero];exact mul_pos hm (half_pos hr)))
  filter_upwards [start,middle,finish,res] with q first mid last rem
  intro hj hq eq0
  obtain ⟨s,hs,_,zero,up',unique⟩ := HHHit.root (v := volts q) (w := speed q)
    (l := t-r) (r := t+r) (s := t) (ε := r/2)
    (fun u hu => deriv hj hq (last u hu).2.2.le) hm (fun u hu => (last u hu).1.le)
    (half_pos hr).le (by linarith) (by linarith) rem.le
  obtain ⟨inO,pos⟩ := (last s (Ioo_subset_Icc_self hs)).2
  refine ⟨s,⟨pos,sub_eq_zero.mp zero,up',?_⟩,inO⟩
  intro u hu us eq
  have vu : volts q u = 0 := sub_eq_zero.mpr eq
  rcases le_or_gt u d with ud|ud
  · have mono := strictly_up (v := volts q) (w := speed q) (l := 0) (r := u)
      (fun _ h' => deriv hj hq h'.1)
      (half_pos up0) (fun v hv => (first v ⟨by linarith [hv.1],by linarith [hv.2]⟩).le)
    have init : volts q 0 = 0 := by
      change (flow q.1 (q.2,0)).1 - 9/2 = 0
      rw [(flow_complete hj).start,eq0,sub_self]
    exact ((mono ⟨le_rfl,hu.le⟩ ⟨hu.le,le_rfl⟩ hu).ne (init.trans vu.symm)).elim
  rcases le_or_gt u (t-r) with ul|ul
  · exact (mid u ⟨ud.le,ul⟩).resolve_left (fun ne => ne vu)
  · exact (us.ne (unique u ⟨ul.le,(us.trans hs.2).le⟩ vu)).elim


theorem continuous_elapsed : ContinuousOn elapsed {z | StartsAt z} := by
  rintro ⟨J,x⟩ h
  change StartsAt (J,x) at h
  obtain ⟨u,f⟩ := h.2.2.2.2
  change Tendsto elapsed _ (𝓝 (elapsed (J,x)))
  rw [duration f]
  apply tendsto_def.mpr
  intro O op
  have near := persists h f (R := fun _ r => r ∈ O)
    ((continuous_snd.continuousAt (x := ((J,x),u))).eventually
      (show ∀ᶠ r in 𝓝 u, r ∈ O from op))
  apply mem_nhdsWithin_iff_exists_mem_nhds_inter.mpr
  refine ⟨_,near,?_⟩
  rintro ⟨K,y⟩ ⟨hk,hy⟩
  change StartsAt (K,y) at hy
  obtain ⟨r,g,sub⟩ := hk hy.1 hy.2.1 hy.2.2.1
  change elapsed (K,y) ∈ O
  rwa [duration g]

theorem continuous_arrival : ContinuousOn arrival {z | StartsAt z} :=
  family_cont.comp_continuousOn (continuousOn_id.prodMk continuous_elapsed)

theorem ordered (a : StartsAt (J,x)) (b : StartsAt (J,y))
    (f : FirstAt J x t) (g : FirstAt J y s) (e : nextAt J x = nextAt J y) : t ≤ s := by
  by_contra! lt
  rw [returned f,returned g] at e
  have comp := flow_complete a.1
  have pos : 0 < t-s := sub_pos.mpr lt
  have same : flow J (x,t-s) = y := by
    apply comp.injOn g.pos.le (comp.safe x a.2.1 _ pos.le) b.2.1
    change flow J (flow J (x,t-s),s) = flow J (y,s)
    rw [← comp.add a.2.1 pos.le g.pos.le,sub_add_cancel,e]
  have bad := f.earlier (t-s) pos (by linarith [g.pos]) (by rw [same,b.2.2.1])
  rw [same] at bad
  exact b.2.2.2.1.not_ge bad.le

theorem injective (a : StartsAt (J,x)) (b : StartsAt (J,y))
    (e : nextAt J x = nextAt J y) : x = y := by
  obtain ⟨u,f⟩ := a.2.2.2.2
  obtain ⟨r,g⟩ := b.2.2.2.2
  have eq := le_antisymm (ordered a b f g e) (ordered b a g f e.symm)
  rw [returned f,returned g,← eq] at e
  exact (flow_complete a.1).injOn f.pos.le a.2.1 b.2.1 e

variable {i j : ℤ}

theorem starts (hi : Valid i) (wide : Wide J) (strip : StripAt J i j)
    (hx : x ∈ patch i) : StartsAt (J,x) := by
  obtain ⟨safe,voltage,_⟩ := launch hi (patch_sub hi hx)
  obtain ⟨q,hq,rfl⟩ := hx
  obtain ⟨up,t,f,_⟩ := strip q hq
  exact ⟨wide,safe,voltage,up,t,f⟩

theorem next_cont (hi : Valid i) (wide : Wide J) (strip : StripAt J i j) :
    ContinuousOn (nextAt J) (patch i) := by
  have c : Continuous (fun x : State => (J,x)) := continuous_const.prodMk continuous_id
  exact continuous_arrival.comp c.continuousOn (fun _ hx => starts hi wide strip hx)

theorem embed (hi : Valid i) (wide : Wide J) (strip : StripAt J i j) :
    ∃ f : patch i ≃ₜ (nextAt J '' patch i), ∀ x, (f x).val = nextAt J x.val := by
  let : CompactSpace (patch i) := isCompact_iff_compactSpace.mp (patch_compact i)
  have inj : InjOn (nextAt J) (patch i) :=
    fun _ hx _ hy => injective (starts hi wide strip hx) (starts hi wide strip hy)
  have bij : BijOn (nextAt J) (patch i) (nextAt J '' patch i) :=
    ⟨mapsTo_iff_image_subset.mpr (Subset.refl _),inj,Subset.refl _⟩
  have c := (next_cont hi wide strip).mapsToRestrict bij.1
  exact ⟨(Equiv.ofBijective _ bij.bijective).toHomeomorphOfContinuousClosed c c.isClosedMap,
    fun _ => rfl⟩

theorem output (hi : Valid i) (strip : StripAt J i j) (hx : x ∈ patch i) :
    (nextAt J x).1 = 9/2 ∧ |(HH26.inv j (nextAt J x)).1 - 3/2*ν i x| < 1/2 ∧
    |(HH26.inv j (nextAt J x)).2.1| < 1 ∧ |(HH26.inv j (nextAt J x)).2.2| < 1 := by
  obtain ⟨q,hq,rfl⟩ := hx
  obtain ⟨_,_,hf,_,b⟩ := strip q hq
  rw [returned hf,read_tilt hi]
  exact ⟨hf.hit,b⟩

theorem spans (hi : Valid i) (strip : StripAt J i j)
    (hx : x ∈ patch i) (hy : y ∈ patch i) (ends : HH.Ends (ν i x) (ν i y)) :
    HH.Spans (HH26.inv j (nextAt J x)).1 (HH26.inv j (nextAt J y)).1 := by
  obtain ⟨a,b⟩ := abs_lt.mp (output hi strip hx).2.1
  obtain ⟨c,d⟩ := abs_lt.mp (output hi strip hy).2.1
  rcases ends with ⟨l,r⟩|⟨r,l⟩
  · exact Or.inl ⟨by linarith only [b,l],by linarith only [c,r]⟩
  · exact Or.inr ⟨by linarith only [d,l],by linarith only [a,r]⟩

end Joint

def PathCrossing (J : ℝ) (i j : ℤ) : Prop :=
  ∀ (a b : ℝ), a ≤ b → ∀ g : ℝ → State,
    ContinuousOn g (Icc a b) → MapsTo g (Icc a b) (patch i) →
    HH.Ends (ν i (g a)) (ν i (g b)) →
    ∃ u w, a ≤ u ∧ u ≤ w ∧ w ≤ b ∧ ContinuousOn (nextAt J ∘ g) (Icc u w) ∧
      MapsTo (nextAt J ∘ g) (Icc u w) (patch j) ∧
      HH.Ends (ν j (nextAt J (g u))) (ν j (nextAt J (g w)))

def LineCover (J : ℝ) (i j : ℤ) : Prop :=
  ∀ b ∈ U, ∀ c ∈ U, ∀ r ∈ U,
    ∃ s ∈ U, nextAt J (tilt i (s,b,c)) ∈ patch j ∧ ν j (nextAt J (tilt i (s,b,c))) = r

def band (i : ℤ) (δ : ℝ) : Set Aug := {z | |z.1-J0| ≤ δ ∧ z.2 ∈ patch i}

def StripMap (i j : ℤ) : Prop :=
  ∃ δ : ℝ, 0 < δ ∧ δ ≤ 1/1000 ∧
    ContinuousOn elapsed (band i δ) ∧ ContinuousOn arrival (band i δ) ∧
    ∀ J, |J-J0| ≤ δ → StripAt J i j ∧ PathCrossing J i j ∧ LineCover J i j ∧
      ∃ f : patch i ≃ₜ (nextAt J '' patch i), ∀ x, (f x).val = nextAt J x.val

variable {J : ℝ} {i j : ℤ}

theorem cross_at (hi : Valid i) (hj : Valid j) (wide : Wide J) (strip : StripAt J i j) :
    PathCrossing J i j := by
  intro a b hab g gc gm ends
  have cp := (Joint.next_cont hi wide strip).comp gc gm
  have sp :=
    Joint.spans hi strip (gm (left_mem_Icc.mpr hab)) (gm (right_mem_Icc.mpr hab)) ends
  obtain ⟨l,r,al,lr,rb,ee,me⟩ :=
    HH.subcross hab ((inv_cont j).fst.comp_continuousOn cp) sp
  have sub := Icc_subset_Icc al rb
  have mg : MapsTo (nextAt J ∘ g) (Icc l r) (region j) := by
    intro u hu
    have hx := gm (sub hu)
    obtain ⟨hit,_,h₂,h₃⟩ := Joint.output hi strip hx
    exact ⟨HH26.inv j (nextAt J (g u)),⟨me hu,abs_le.mp h₂.le,abs_le.mp h₃.le⟩,
      point_inv j hit⟩
  have ns := strip_spans hj (mg (left_mem_Icc.mpr lr)) (mg (right_mem_Icc.mpr lr)) ee
  obtain ⟨u,w,lu,uw,wr,ee',me'⟩ :=
    HH.subcross lr ((nu_cont j).comp_continuousOn (cp.mono sub)) ns
  have sub' := Icc_subset_Icc lu wr
  exact ⟨u,w,al.trans lu,uw,wr.trans rb,(cp.mono sub).mono sub',
    fun _ ht => restrict hj (mg (sub' ht)) (me' ht),ee'⟩

theorem cover_at (hi : Valid i) (paths : PathCrossing J i j) : LineCover J i j := by
  intro b hb c hc r hr
  let g : ℝ → State := fun u => tilt i (u,b,c)
  have gc : Continuous g :=
    (tilt_cont _).comp (continuous_id.prodMk (continuous_const.prodMk continuous_const))
  have gm : MapsTo g U (patch i) := fun t ht => ⟨(t,b,c),⟨ht,hb,hc⟩,rfl⟩
  have e : HH.Ends (ν i (g (-1))) (ν i (g 1)) :=
    Or.inl ⟨read_tilt hi _,read_tilt hi _⟩
  obtain ⟨u,w,lo,uw,hi',cp,mp,ends⟩ := paths (-1) 1 (by norm_num) g gc.continuousOn gm e
  let f : ℝ → ℝ := ν j ∘ nextAt J ∘ g
  have fc : ContinuousOn f (Icc u w) := (nu_cont j).comp_continuousOn cp
  have rr : r ∈ f '' Icc u w := by
    rcases ends with ⟨l,h⟩|⟨h,l⟩
    · exact intermediate_value_Icc uw fc (show r ∈ Icc (f u) (f w) by
        change f u = -1 at l
        change f w = 1 at h
        rw [l,h]; exact hr)
    · exact intermediate_value_Icc' uw fc (show r ∈ Icc (f w) (f u) by
        change f w = -1 at l
        change f u = 1 at h
        rw [l,h]; exact hr)
  obtain ⟨s,hs,eq⟩ := rr
  exact ⟨s,Icc_subset_Icc lo hi' hs,mp hs,eq⟩

theorem strip_map (hi : Valid i) (hj : Valid j) (edge : TiltedEdge i j) : StripMap i j := by
  obtain ⟨d,hd,sm,all⟩ := robust hi edge
  have ht := half_lt_self hd
  have sub : band i (d/2) ⊆ {z | Joint.StartsAt z} :=
    fun z hz => Joint.starts hi ((hz.1.trans ht.le).trans sm) (all _ (hz.1.trans_lt ht)) hz.2
  refine ⟨d/2,half_pos hd,ht.le.trans sm,Joint.continuous_elapsed.mono sub,
    Joint.continuous_arrival.mono sub,?_⟩
  intro J hJ
  have wide : Wide J := hJ.trans (ht.le.trans sm)
  have strip := all J (hJ.trans_lt ht)
  have paths := cross_at hi hj wide strip
  exact ⟨strip,paths,cover_at hi paths,Joint.embed hi wide strip⟩

theorem stripMap9 (edge : TiltedEdge 9 10) : StripMap 9 10 :=
  strip_map (by norm_num [Valid]) (by norm_num [Valid]) edge

end HH8
#print axioms HH8.stripMap9


````

### `formal/Tol8.lean`

````lean
<!-- R8 formal/Tol8.lean 181 b606be0deef69a4a660b6ee31cb4c838f723543e240b0c341d03055deec7c137 -->
import Polys8
namespace HH8
noncomputable def jtol : RM := Matrix.of fun i _ => if i = 0 then 1/10^7 else 1/10^10
noncomputable def ftol : RM := Matrix.of fun _ _ => 5/10^9
end HH8

````

### `formal/Transit8.lean`

````lean
<!-- R8 formal/Transit8.lean 5188 7cb7e43738e550f281e7e319e91004b0c5ef5dd2c744577d87b769a9f51fe3a7 -->
import Journey
import TiltChart

/-!
# First upward return from a family of launches

A signed error calculation only has to supply the uniform `Close` bounds
through each interval. The prior-contact certificate depends on the center
curve and the coarse voltage tube. The final event uses the much sharper
scalar bound at the nominal clock.
-/
noncomputable section
namespace HHTransit
open Set HHTrial HHHit HHSection

variable {x : State} {n : ℕ} {p : Packet}

structure Prior (x : State) (n : ℕ) : Prop where
  safe : Safe x
  «section» : x.1 = 9/2
  prior : Chain (v x) (w x) (time n)

theorem start {q : Y} (hq : q ∈ cube) : Prior (HH26.tilt 9 q) 0 := by
  have h : HH26.Valid 9 := by norm_num [HH26.Valid]
  have a := HH26.launch h (HH26.patch_sub h ⟨q,hq,rfl⟩)
  exact ⟨a.1,a.2.1,by rw [show time 0 = 0 by norm_num [time]]; exact .start⟩

def Close (x : State) (n : ℕ) (p : Packet) : Prop :=
  ∀ s ∈ Icc (0:ℝ) (1/16), |(traj x (time n+s)).1 - atP p.y.u s| ≤ 1/10^5 ∧
    |w x (time n+s) - dP p.y.u s| ≤ 1/8

theorem deriv (safe : Safe x) {s : ℝ} (hs : 0 ≤ s) (k : Fin 4) :
    HasDerivAt (fun t => HHLink.pack (traj x t) k)
      (HHLink.pack (field HH26.J0 (traj x s)) k) s :=
  HHLink.components (HH26.complete.solves _ safe _ hs) k

theorem local_deriv (safe : Safe x) (n : ℕ) (s : ℝ) (hs : 0 ≤ s) (k : Fin 4) :
    HasDerivAt (fun t => HHLink.pack (traj x (time n+t)) k)
      (HHField.field HH26.J0 (HHLink.pack (traj x (time n+s))) k) s := by
  have d := deriv safe (add_nonneg (time_pos n) hs) k
  simpa only [Function.comp_def,HHLink.field_eq,mul_one] using
    d.comp s ((hasDerivAt_id' s).const_add (time n))

def pad (p : Packet) : Packet := {p with b := {p.b with u := S/10^4}}

def valid (n : ℕ) (p : Packet) : Bool :=
  sides (pad p) && decide (2*axis p = 9*S → n = 0)

theorem vol (c : Close x n p) {s : ℝ} (hs : s ∈ Icc (0:ℝ) (1/16)) :
    |(traj x (time n+s)).1 - atP (pad p).y.u s| < ((pad p).b.u:ℝ)/S := by
  have bound : (1:ℝ)/10^5 < ((S/10^4:ℤ):ℝ)/S := by norm_num [S]
  exact (c s hs).1.trans_lt bound

theorem speed (c : Close x n p) {t : ℝ} (ht : t ∈ Icc (time n) (time (n+1))) :
    |w x t - dP p.y.u (t-time n)| ≤ 1/8 := by
  have k := (c _ (localTime ht)).2
  rwa [add_sub_cancel] at k

theorem rise (c : Close x n p) (r : rising p) :
    ∀ t ∈ Icc (time n) (time (n+1)), 1 ≤ w x t :=
  fun _ ht => up r (localTime ht) (speed c ht)

theorem advance (h : Prior x n) (c : Close x n p) (ok : valid n p = true) :
    Prior x (n+1) := by
  refine ⟨h.safe,h.section,.step h.prior (time_lt n).le ?_⟩
  have coord : ∀ t ∈ Icc (time n) (time (n+1)),
      |(traj x t).1 - atP (pad p).y.u (t-time n)| < ((pad p).b.u:ℝ)/S := by
    intro t ht
    have b := vol c (localTime ht)
    rwa [add_sub_cancel] at b
  simp only [valid,sides,Bool.and_eq_true,decide_eq_true_eq] at ok
  obtain ⟨ok,zero⟩ := ok
  rcases ok with ah|bh|dh|⟨r,endpoints⟩
  · left
    exact fun t ht => above ah.le (span (localTime ht) (coord t ht)).1
  · right; left
    exact fun t ht => below bh (span (localTime ht) (coord t ht)).2
  · right; right; left
    exact fun t ht => down dh (localTime ht) (speed c ht)
  · right; right; right
    refine ⟨1,by norm_num,rise c r,?_⟩
    rcases endpoints with e|e|e
    · left
      rw [zero e,show time 0 = 0 by norm_num [time],v,traj,HH26.complete.start,h.section]
      exact sub_nonneg.mpr le_rfl
    · left
      have a := vol c (s:=0) ⟨le_rfl,by norm_num⟩
      rw [add_zero] at a
      exact (above e (early a).1).le
    · right
      rw [time_next]
      exact below e (late (vol c (s:=1/16) ⟨by norm_num,le_rfl⟩)).2

theorem band : Icc (HH26.T 9 - HH26.eta) (HH26.T 9 + HH26.eta) ⊆
    Icc (time 255) (time 256) := by
  rw [show HH26.T 9 = HH26.val (HH26.grid 15979933134836772223501442) by rfl]
  apply Icc_subset_Icc <;>
    norm_num [HH26.eta,HH26.B,HH26.val,HH26.grid,HH26.S,time]

theorem margin : (49:ℝ)/10^10 < HH26.eta := by
  norm_num [HH26.eta,HH26.B,HH26.val,HH26.S]

theorem arrive (h : Prior x 255) (c : Close x 255 p) (r : rising p)
    (small : |v x (HH26.T 9)| ≤ 49/10^10) :
    ∃ t, HH26.First x t ∧ |t-HH26.T 9| < HH26.eta := by
  have dh : ∀ t ∈ Icc (time 255) (time 256), HasDerivAt (v x) (w x t) t :=
    fun _ ht => dv h.safe ((time_pos _).trans ht.1)
  have endpoints : HH26.T 9 - HH26.eta ≤ HH26.T 9 + HH26.eta := by
    linarith only [margin]
  have l := (band (left_mem_Icc.mpr endpoints)).1
  have u := (band (right_mem_Icc.mpr endpoints)).2
  obtain ⟨t,ht,b,z,d,unique⟩ := root dh (by norm_num : (0:ℝ) < 1) (rise c r)
    (by norm_num : (0:ℝ) ≤ 49/10^10) (s:=HH26.T 9)
    (by linarith only [margin,l]) (by linarith only [margin,u]) (by rwa [one_mul])
  refine ⟨t,⟨(time_pos _).trans_lt ht.1,sub_eq_zero.mp z,d,?_⟩,b.trans_lt margin⟩
  intro s hs st hit
  have vz : v x s = 0 := sub_eq_zero.mpr hit
  rcases le_or_gt s (time 255) with earlier|later
  · exact h.prior.down (fun _ hu => dv h.safe hu.1) ⟨hs,earlier⟩ vz
  · exact (st.ne (unique s ⟨later.le,(st.trans ht.2).le⟩ vz)).elim

end HHTransit
#print axioms HHTransit.advance
#print axioms HHTransit.arrive

````

### `formal/Transport8.lean`

````lean
<!-- R8 formal/Transport8.lean 4416 936044dba2c408b010d2ca496f45ad39267d239a3a6aa218cc0a50c4778d03d0 -->
import Control8
import Local8
import Box8
import WrapEnds8
import Hit8

/-!
# Physical return on an entire tilted strip

A strip point keeps the same three coordinates for the whole flight.
At each restart the state is an affine function of those coordinates,
up to a bounded vector. Both the vector and four signed projections
of it are tracked. The estimates below use the actual HH trajectory.
-/
noncomputable section
namespace HH8
open HHTrial HHSection HHHit HHLink HHTransit Set
open HH26 (tilt)
open HH26.Gram (params)

def active (n : ℕ) (p : Packet) (a : Frame) : Prop :=
  ∀ q ∈ cube, Prior (tilt 9 q) n ∧ a.holds (params q) (δ (tilt 9 q) n p 0)

def fits (p : Packet) (J : PM) : Prop :=
  ∀ s ∈ Icc (0:ℝ) (1/16), FieldBox (p.ref s) ∧
    ∃ sn, NSlope ((10 - p.ref s 0)/10) sn ∧ ∀ i j,
      |jac (p.ref s) (farSlope ((25 - p.ref s 0)/10)) sn i j - pm J s i j| ≤ jtol i j

variable {n : ℕ} {p : Packet} {a b : Frame} {J F : PM} {M C Cp : IM} {W E e : IV}

theorem begin9 (ok : startOK a = true) : active 0 p0 a := by
  intro q hq
  refine ⟨HHTransit.start hq,?_⟩
  unfold δ
  rw [add_zero]
  exact start_frame hq ok

def stop (last : Bool) := if last then HH26.T 9 - time 255 else (1:ℝ)/16

theorem nearEnd {s : ℝ} (h : s ∈ Icc (HH26.T 9 - HH26.eta) (HH26.T 9 + HH26.eta)) :
    s - time 255 ∈ Icc (0:ℝ) (1/16) := by
  obtain ⟨l,u⟩ := HHTransit.band h
  rw [show 256 = (255:ℕ)+1 from rfl,time_next] at u
  exact ⟨sub_nonneg.mpr l,by linarith only [u]⟩

theorem stop_mem (last : Bool) : stop last ∈ Icc (0:ℝ) (1/16) := by
  cases last
  · change (1:ℝ)/16 ∈ Icc (0:ℝ) (1/16)
    exact ⟨by norm_num,le_rfl⟩
  · have d : 0 ≤ HH26.eta := by norm_num [HH26.eta, HH26.val,HH26.B,HH26.S]
    exact nearEnd (s:=HH26.T 9) ⟨sub_le_self _ d,le_add_of_nonneg_right d⟩

theorem transport {last : Bool} (h : active n p a)
    (base : audit p = true) (an : anOK p.y.u p.e.an p.r.an p.D = true)
    (bx : boxOK p = true) (good : fits p J)
    (con : control last a b J F M C Cp W E e = true) :
    ∀ q ∈ cube, Close (tilt 9 q) n p ∧ b.holds (params q) (δ (tilt 9 q) n p (stop last)) ∧
    (last = true → ∀ s ∈ Icc (0:ℝ) (1/16), ∀ i, |δv (tilt 9 q) n p s i| ≤ vtol i) := by
  simp only [control,Bool.and_eq_true] at con
  obtain ⟨⟨⟨fo,bud⟩,endOk⟩,wr⟩ := con
  obtain ⟨id0,fdev⟩ := f_sound fo
  obtain ⟨R,pe,width,exit,small,charge,sl,slow,terminalRate⟩ := budget_sound bud
  have nn (i j : Fin 4) : 0 ≤ mat (mag J) i j :=
    div_nonneg (by exact_mod_cast HHPacked.mass_nonneg (J i j)) hS.le
  have d := (box_sound bx (s:=0) ⟨le_rfl,by norm_num⟩).2.2
  intro q hq
  obtain ⟨prior,h0⟩ := h q hq
  have unit := HH26.Gram.unit hq
  have init := h0.bound unit
  have u := localTube (n:=n) (p:=p) (F:=pm F) (dF:=dpm F) (J:=pm J) prior.safe init id0
    (fun s _ => pm_deriv F s) (pm_mag F) nn pe width exit (resid8 base an d) small
    good (pm_mag J) fdev charge
  refine ⟨close8 (fun s hs => (u s hs 0).2) sl slow,?_,?_⟩
  · exact wrap h0 unit (endpoint endOk init (fun i => (u _ (stop_mem last) i).1)) wr
  · exact fun yes s hs i => (u s hs i).2.2.trans (terminalRate yes i)

theorem carry {p' : Packet} (h : active n p a)
    (base : audit p = true) (an : anOK p.y.u p.e.an p.r.an p.D = true)
    (bx : boxOK p = true) (good : fits p J)
    (con : control false a b J F M C Cp W E e = true)
    (ln : linkOK p p' = true) (ok : HHTransit.valid n p = true) :
    active (n+1) p' b := by
  intro q hq
  obtain ⟨c,t,_⟩ := transport h base an bx good con q hq
  refine ⟨HHTransit.advance (h q hq).1 c ok,?_⟩
  rw [link8 ln]
  exact t

theorem complete9 (h : active 255 p255 a)
    (base : audit p255 = true) (an : anOK p255.y.u p255.e.an p255.r.an p255.D = true)
    (bx : boxOK p255 = true) (good : fits p255 J)
    (con : control true a b J F M C Cp W E e = true)
    (finalTest : finishOK b = true) : HH26.TiltedEdge 9 10 := by
  apply edge9
  intro q hq
  obtain ⟨close,forecast,vel⟩ := transport h base an bx good con q hq
  refine ⟨(h q hq).1,close,finish_frame hq ?_ finalTest,?_⟩
  · simp only [δ,stop,ite_true,add_sub_cancel] at forecast
    exact forecast
  · intro s hs k
    have localBound := vel rfl _ (nearEnd hs) k
    simp only [δv,add_sub_cancel,Pi.sub_apply] at localBound
    exact localBound
end HH8
#print axioms HH8.transport
#print axioms HH8.complete9

````

### `formal/Tube8.lean`

````lean
<!-- R8 formal/Tube8.lean 4565 10e8a4705a745f8e0f43f58ce640c9ce419da93eb9851a2742b8423855fb215a -->
import Base8

/-!
# Error bound for one trial transition matrix

For each initial deviation, compare the true deviation z(s) to F(s)z(0).
At a first possible exit of any coordinate of this error, all preceding
states still lie inside the box where the derivative estimate applies.
A scalar mean-value bound then rules out that exit. No differentiability
with respect to the initial state is required.
-/
noncomputable section
namespace HH8
open Set Matrix

private theorem stay {f g : ℝ → RV} {e : RV}
    (e0 : ∀ i, 0 < e i) (z : ∀ i, f 0 i = 0)
    (der : ∀ s ∈ Icc (0:ℝ) (1/16), ∀ i, HasDerivAt (fun t => f t i) (g s i) s)
    (bound : ∀ s ∈ Icc (0:ℝ) (1/16), (∀ i, |f s i| ≤ e i) → ∀ i, |g s i| < 16*e i) :
    ∀ s ∈ Icc (0:ℝ) (1/16), ∀ i, |f s i| ≤ e i := by
  have cont (i : Fin 4) : ContinuousOn (fun t => f t i) (Icc (0:ℝ) (1/16)) :=
    fun s hs => (der s hs i).continuousAt.continuousWithinAt
  let bad := ⋃ i, {s : ℝ | s ∈ Icc (0:ℝ) (1/16) ∧ e i ≤ |f s i|}
  have compact : IsCompact bad := by
    apply isCompact_Icc.of_isClosed_subset
      (isClosed_iUnion_of_finite fun i => isClosed_Icc.isClosed_le continuousOn_const (cont i).abs)
    intro s hs
    obtain ⟨_,hs'⟩ := mem_iUnion.mp hs
    exact hs'.1
  intro s hs i
  by_contra! fail
  obtain ⟨t,least⟩ := compact.exists_isLeast ⟨s,mem_iUnion.mpr ⟨i,hs,fail.le⟩⟩
  obtain ⟨j,ht,hj⟩ := mem_iUnion.mp least.1
  have pos : 0 < t := lt_of_le_of_ne ht.1 (by
    intro eq
    subst t
    rw [z,abs_zero] at hj
    exact (e0 j).not_ge hj)
  obtain ⟨u,hu,eq⟩ := exists_hasDerivAt_eq_slope (fun v => f v j) (fun v => g v j)
    pos ((cont j).mono (Icc_subset_Icc_right ht.2))
    (fun v hv => der v ⟨hv.1.le,hv.2.le.trans ht.2⟩ j)
  have ub : u ∈ Icc (0:ℝ) (1/16) := ⟨hu.1.le,hu.2.le.trans ht.2⟩
  have earlier (k : Fin 4) : |f u k| ≤ e k := by
    apply le_of_not_gt
    intro ge
    exact hu.2.not_ge (least.2 (mem_iUnion.mpr ⟨k,ub,ge.le⟩))
  have change := bound u ub earlier j
  rw [sub_zero,eq_div_iff pos.ne',z,sub_zero] at eq
  rw [← eq,abs_mul,abs_of_pos pos] at hj
  have tight := mul_lt_mul_of_pos_right change pos
  have small := mul_le_mul_of_nonneg_left ht.2
    (mul_nonneg (by norm_num : (0:ℝ) ≤ 16) (e0 j).le)
  linarith only [tight,small,hj]

theorem tube {z dz : ℝ → RV} {F dF : ℝ → RM} {w0 w e R : RV} {Fabs Jabs : RM}
    (initial : ∀ i, |z 0 i| ≤ w0 i)
    (id0 : F 0 = 1)
    (dz_ok : ∀ s ∈ Icc (0:ℝ) (1/16), ∀ i, HasDerivAt (fun t => z t i) (dz s i) s)
    (df_ok : ∀ s ∈ Icc (0:ℝ) (1/16), ∀ i j, HasDerivAt (fun t => F t i j) (dF s i j) s)
    (fmag : ∀ s ∈ Icc (0:ℝ) (1/16), ∀ i j, |F s i j| ≤ Fabs i j)
    (posJ : ∀ i j, 0 ≤ Jabs i j)
    (posE : ∀ i, 0 < e i)
    (width : ∀ i, (∑ j, Fabs i j * w0 j) + e i < w i)
    (exit : ∀ i, (∑ j, Jabs i j * e j) + R i < 16 * e i)
    (dev : ∀ s ∈ Icc (0:ℝ) (1/16), (∀ i, |z s i| ≤ w i) →
      ∀ i, |dz s i - (dF s *ᵥ z 0) i| ≤ (∑ j, Jabs i j * |z s j - (F s *ᵥ z 0) j|) + R i)
    (speed : ∀ s ∈ Icc (0:ℝ) (1/16), (∀ i, |z s i| ≤ w i) →
      ∀ i, |dz s i| ≤ (∑ j, Jabs i j * w j) + R i) :
    ∀ s ∈ Icc (0:ℝ) (1/16), ∀ i, |z s i - (F s *ᵥ z 0) i| ≤ e i ∧
      |z s i| ≤ w i ∧ |dz s i| ≤ (∑ j, Jabs i j * w j) + R i := by
  have box (s : ℝ) (hs : s ∈ Icc (0:ℝ) (1/16))
      (small : ∀ j, |z s j - (F s *ᵥ z 0) j| ≤ e j) (i : Fin 4) : |z s i| ≤ w i := by
    calc
      _ = |(F s *ᵥ z 0) i + (z s i - (F s *ᵥ z 0) i)| := by rw [add_sub_cancel]
      _ ≤ _ := by
        refine (abs_add_le _ _).trans ((add_le_add ?_ (small i)).trans (width i).le)
        refine (HHGram.row_bound initial (F s i)).trans ?_
        exact Finset.sum_le_sum fun j _ =>
          mul_le_mul_of_nonneg_right (fmag s hs i j) ((abs_nonneg _).trans (initial j))
  have result := stay (f := fun s => z s - F s *ᵥ z 0) (g := fun s => dz s - dF s *ᵥ z 0)
    posE (by simp [id0]) (by
      intro s hs i
      refine (dz_ok s hs i).sub ?_
      simp only [mulVec,dotProduct]
      exact HasDerivAt.fun_sum fun j _ => (df_ok s hs i j).mul_const (z 0 j))
    (by
      intro s hs small i
      refine lt_of_le_of_lt (dev s hs (box s hs small) i) ?_
      refine lt_of_le_of_lt (add_le_add ?_ le_rfl) (exit i)
      exact Finset.sum_le_sum fun j _ => mul_le_mul_of_nonneg_left (small j) (posJ i j))
  intro s hs i
  have b := box s hs (result s hs)
  exact ⟨result s hs i,b i,speed s hs b i⟩

end HH8
#print axioms HH8.tube

````

### `formal/Voltage8.lean`

````lean
<!-- R8 formal/Voltage8.lean 6178 0b87bfd684cd8b743cf68c28105aa2ef193c979bab6cd4e2592b1ea92185f29a -->
import FieldDefs8

/-!
# Ionic voltage remainder on a physical neighborhood

The voltage equation is polynomial. The proof uses factored remainders
at the initial and final gate values, keeping all coefficients explicit.
-/
noncomputable section
namespace HH8
open HHField
open scoped Matrix

namespace Voltage

private theorem cube {m t : ℝ} (hm : |m| ≤ 1/4) (hx : |m+t| ≤ 1/4) :
    |(m+t)^3 - m^3 - 3*m^2*t| ≤ 3/4*t^2 ∧
    |(m+t)^3 - m^3| ≤ 3/16*|t| := by
  have a : peak (m+t) m ≤ 1/4 := max_le hx hm
  constructor
  · rw [show (m+t)^3 - m^3 - 3*m^2*t = ((m+t)+2*m)*t^2 by ring,
      abs_mul,abs_of_nonneg (sq_nonneg t)]
    apply mul_le_mul_of_nonneg_right _ (sq_nonneg t)
    refine (abs_add_le _ _).trans ?_
    rw [abs_mul,abs_of_pos (show (0:ℝ)<2 by norm_num)]
    linarith only [hm,hx]
  · have b := power (m+t) m 2
    rw [add_sub_cancel_left] at b
    apply b.trans
    apply mul_le_mul_of_nonneg_right _ (abs_nonneg _)
    have c := pow_le_pow_left₀ (peak_nn (m+t) m) a 2
    norm_num
    linarith only [c]

private theorem fourth {n t : ℝ} (hn : |n| ≤ 1/2) (hx : |n+t| ≤ 1/2) :
    |(n+t)^4 - n^4 - 4*n^3*t| ≤ 3/2*t^2 ∧
    |(n+t)^4 - n^4| ≤ 1/2*|t| := by
  have a : peak (n+t) n ≤ 1/2 := max_le hx hn
  constructor
  · rw [show (n+t)^4 - n^4 - 4*n^3*t = ((n+t)^2 + 2*n*(n+t) + 3*n^2)*t^2 by ring,
      abs_mul,abs_of_nonneg (sq_nonneg t)]
    apply mul_le_mul_of_nonneg_right _ (sq_nonneg t)
    refine (abs_add_le _ _).trans ((add_le_add_left (abs_add_le _ _) _).trans ?_)
    rw [abs_pow,abs_mul,abs_mul,abs_mul,abs_pow]
    have b := pow_le_pow_left₀ (abs_nonneg n) hn 2
    have c := pow_le_pow_left₀ (abs_nonneg (n+t)) hx 2
    have d := mul_le_mul hn hx (abs_nonneg (n+t)) (by norm_num)
    norm_num
    simp only [sq_abs] at b c
    linarith only [b,c,d]
  · have b := power (n+t) n 3
    rw [add_sub_cancel_left] at b
    apply b.trans
    apply mul_le_mul_of_nonneg_right _ (abs_nonneg _)
    have c := pow_le_pow_left₀ (peak_nn (n+t) n) a 3
    norm_num
    linarith only [c]

set_option maxHeartbeats 1000000 in
theorem sodium {m h u a b d : ℝ} (hm : |m| ≤ 1/4) (hx : |m+a| ≤ 1/4)
    (hh : |h| ≤ 1/2) (hu : |115-u| ≤ 120) :
    |120 * ((m+a)^3*(h+b)*(115-(u+d)) - m^3*h*(115-u) -
        ((3*m^2*h*a + m^3*b)*(115-u) - m^3*h*d))| ≤
    6000*a^2 + 3000*|a| *|b| + 12*|a| *|d| + 2*|b| *|d| := by
  obtain ⟨p,q⟩ := cube hm hx
  have c : |(m+a)^3*(h+b) - m^3*h| ≤ 1/64*|b| + 1/2*(3/16*|a|) := by
    have hhx : |(m+a)^3| ≤ 1/64 := by
      rw [abs_pow]
      exact (pow_le_pow_left₀ (abs_nonneg _) hx 3).trans (by norm_num)
    exact product hhx hh q (by rw [add_sub_cancel_left])
  have l : |(m+a)^3*(h+b) - m^3*h - (3*m^2*h*a + m^3*b)| ≤
      (3/4*a^2)*(1/2) + (3/16*|a|)*|b| := by
    rw [show (m+a)^3*(h+b) - m^3*h - (3*m^2*h*a + m^3*b) =
            ((m+a)^3 - m^3 - 3*m^2*a)*h + ((m+a)^3 - m^3)*b by ring]
    apply (abs_add_le _ _).trans
    rw [abs_mul,abs_mul]
    exact add_le_add (mul_le_mul p hh (abs_nonneg h) (by positivity))
      (mul_le_mul_of_nonneg_right q (abs_nonneg _))
  rw [show (m+a)^3*(h+b)*(115-(u+d)) - m^3*h*(115-u) -
           ((3*m^2*h*a + m^3*b)*(115-u) - m^3*h*d) =
           ((m+a)^3*(h+b) - m^3*h - (3*m^2*h*a + m^3*b))*(115-u) -
           ((m+a)^3*(h+b) - m^3*h)*d by ring,
      abs_mul,abs_of_pos (show (0:ℝ)<120 by norm_num)]
  refine (mul_le_mul_of_nonneg_left (abs_sub _ _) (by norm_num : (0:ℝ) ≤ 120)).trans ?_
  rw [abs_mul,abs_mul]
  refine (mul_le_mul_of_nonneg_left
    (add_le_add (mul_le_mul l hu (abs_nonneg _) (by positivity))
      (mul_le_mul_of_nonneg_right c (abs_nonneg _))) (by norm_num : (0:ℝ) ≤ 120)).trans ?_
  linarith only [sq_nonneg a, mul_nonneg (abs_nonneg a) (abs_nonneg b),
    mul_nonneg (abs_nonneg a) (abs_nonneg d),mul_nonneg (abs_nonneg b) (abs_nonneg d)]

theorem potassium {n u a d : ℝ} (hn : |n| ≤ 1/2) (hx : |n+a| ≤ 1/2)
    (hu : |u+12| ≤ 26) :
    |36 * ((n+a)^4*(u+d+12) - n^4*(u+12) - (4*n^3*a*(u+12) + n^4*d))| ≤
    1500*a^2 + 18*|a| *|d| := by
  obtain ⟨p,q⟩ := fourth hn hx
  rw [show (n+a)^4*(u+d+12) - n^4*(u+12) - (4*n^3*a*(u+12) + n^4*d) =
           ((n+a)^4 - n^4 - 4*n^3*a)*(u+12) + ((n+a)^4 - n^4)*d by ring,
      abs_mul,abs_of_pos (show (0:ℝ)<36 by norm_num)]
  refine (mul_le_mul_of_nonneg_left (abs_add_le _ _) (by norm_num : (0:ℝ) ≤ 36)).trans ?_
  rw [abs_mul,abs_mul]
  refine (mul_le_mul_of_nonneg_left
    (add_le_add (mul_le_mul p hu (abs_nonneg _) (by positivity))
      (mul_le_mul_of_nonneg_right q (abs_nonneg _))) (by norm_num : (0:ℝ) ≤ 36)).trans ?_
  linarith only [sq_nonneg a]

end Voltage

set_option maxHeartbeats 1500000 in
theorem voltage_remainder {y z w : RV} (box : FieldBox y) (small : ∀ i, w i ≤ 1/100)
    (hz : ∀ i, |z i| ≤ w i) (J sm sn : ℝ) :
    |field J (y+z) 0 - field J y 0 - (jac y sm sn *ᵥ z) 0| ≤ nonlinear w 0 := by
  obtain ⟨ul,uu,ml,mu,nl,nu,hl,hu⟩ := box
  have m : |y 1| ≤ 1/4 := by rw [abs_of_nonneg ml]; linarith
  have h : |y 3| ≤ 1/2 := by rw [abs_of_nonneg hl]; linarith
  have n : |y 2| ≤ 1/2 := by rw [abs_of_nonneg nl]; linarith
  have m' : |y 1 + z 1| ≤ 1/4 := by
    refine (abs_add_le _ _).trans ?_
    rw [abs_of_nonneg ml]
    linarith only [mu,hz 1,small 1]
  have n' : |y 2 + z 2| ≤ 1/2 := by
    refine (abs_add_le _ _).trans ?_
    rw [abs_of_nonneg nl]
    linarith only [nu,hz 2,small 2]
  have vu : |115-y 0| ≤ 120 := abs_le.mpr (by constructor <;> linarith)
  have vv : |y 0+12| ≤ 26 := abs_le.mpr (by constructor <;> linarith)
  have a := Voltage.sodium (b := z 3) (d := z 0) m m' h vu
  have b := Voltage.potassium (d := z 0) n n' vv
  have c := (abs_sub _ _).trans (add_le_add a b)
  rw [← sq_abs (z 1),← sq_abs (z 2)] at c
  refine le_trans (le_trans (le_of_eq (congrArg abs ?_)) c) ?_
  · simp [field,voltage,Matrix.mulVec,dotProduct,Fin.sum_univ_four,jac]
    ring
  · simp only [nonlinear, Matrix.cons_val_zero]
    have p (i : Fin 4) : 0 ≤ w i := (abs_nonneg _).trans (hz i)
    rw [← add_assoc]
    have p0 := p 0
    have p1 := p 1
    have p2 := p 2
    have p3 := p 3
    gcongr <;> apply hz

end HH8
#print axioms HH8.voltage_remainder

````

### `formal/Wrap8.lean`

````lean
<!-- R8 formal/Wrap8.lean 7012 07702a097c12713aa88663dd758525d98369553b0c4fdf8d9b6bf58fab34aeac -->
import Base8

/-!
# Signed propagation of a four-dimensional residual

Each frame bounds both the physical residual and its four signed
projections. The matrices D may be chosen by orthogonalizing a
numerical approximation. No invertibility or orthogonality premise is
necessary. The defect in the change of coordinates is charged to the
physical residual. All identities use the same three launch coordinates.
-/
namespace HH8
open Matrix

structure Frame where
  V : IV3
  D : IM
  R : IV
  r : IV

abbrev T3 := Matrix (Fin 4) (Fin 3) ℝ

noncomputable def liftV (v : IV3) : T3 := Matrix.of fun i j => (v i j : ℝ) / A
def Frame.holds (w : Frame) (q : Fin 3 → ℝ) (z : RV) : Prop :=
  let x := z - liftV w.V *ᵥ q
  (∀ i, |x i| ≤ vec w.R i) ∧ ∀ i, |(mat w.D *ᵥ x) i| ≤ vec w.r i

namespace Wrap
def ip (f : IV) (g : IV) : ℤ :=
  f 0 * g 0 + (f 1 * g 1 + (f 2 * g 2 + f 3 * g 3))

def wt (a : IV) (r : IV) : ℤ := ip (fun i => |a i|) r
def size3 (a : Fin 3 → ℤ) : ℤ := |a 0| + (|a 1| + |a 2|)

def mul4 {n : ℕ} (P : IM) (Q : Fin 4 → Fin n → ℤ) : Fin 4 → Fin n → ℤ :=
  fun i j => ip (P i) (fun k => Q k j)

def transfer (w v : Frame) (M : IM) : IV3 :=
  fun i j => mul4 M w.V i j - S * v.V i j

def lost (w : Frame) (H M C : IM) : IM :=
  fun i j => mul4 H M i j - mul4 C w.D i j

def cost (w v : Frame) (H M C : IM) (e : IV) (i : Fin 4) : ℤ :=
  S * wt (C i) w.r + wt (lost w H M C i) w.R +
    S * wt (H i) e + size3 (mul4 H (transfer w v M) i)

def projectOK (w v : Frame) (H M C : IM) (e b : IV) : Bool :=
  decide (∀ i, cost w v H M C e i ≤ S*S*b i)

def Id : IM := fun i j => if i=j then S else 0

theorem mat_id : mat Id = (1:RM) := by
  ext i j
  simp only [mat,of_apply,Id,one_apply]
  split
  · exact div_self hS.ne'
  · simp

theorem size3_cast (a : Fin 3 → ℤ) : (size3 a : ℝ) = ∑ i, |(a i:ℝ)| := by
  simp [size3,Fin.sum_univ_succ]

theorem ip_cast (a b : IV) : (ip a b : ℝ) = ∑ i, (a i : ℝ) * (b i : ℝ) := by
  simp [ip,Fin.sum_univ_succ]

theorem wt_cast (a b : IV) : (wt a b : ℝ) = ∑ i, |(a i : ℝ)| * (b i : ℝ) := by
  simp only [wt,ip_cast,Int.cast_abs]

theorem mul4_cast {n : ℕ} (P : IM) (Q : Fin 4 → Fin n → ℤ) (d : ℤ)
    (i : Fin 4) (j : Fin n) :
    (mul4 P Q i j:ℝ) / ((S:ℝ)*d) =
      (mat P * (Matrix.of fun i j => (Q i j:ℝ) / d : Matrix (Fin 4) (Fin n) ℝ)) i j := by
  simp only [mul4,ip_cast,mul_apply,mat,of_apply,Finset.sum_div,div_mul_div_comm]

theorem transfer_cast (w v : Frame) (M : IM) (i : Fin 4) (j : Fin 3) :
    (transfer w v M i j:ℝ) / ((S:ℝ)*A) = (mat M * liftV w.V - liftV v.V) i j := by
  simp only [transfer,Int.cast_sub,Int.cast_mul,sub_div,mul4_cast,Matrix.sub_apply,liftV,of_apply]
  rw [mul_div_mul_left _ _ hS.ne']

theorem lost_cast (w : Frame) (H M C : IM) (i j : Fin 4) :
    (lost w H M C i j:ℝ) / ((S:ℝ)*S) = (mat H * mat M - mat C * mat w.D) i j := by
  simp only [lost,Int.cast_sub,sub_div,mul4_cast,Matrix.sub_apply]
  rfl

theorem final_cast (w v : Frame) (H M : IM) (i : Fin 4) (j : Fin 3) :
    (mul4 H (transfer w v M) i j:ℝ) / ((S:ℝ)*S*A) =
      (mat H * (mat M * liftV w.V - liftV v.V)) i j := by
  have eq : Matrix.of (fun i j => (transfer w v M i j:ℝ) / ((S:ℝ)*A)) =
      mat M * liftV w.V - liftV v.V := by
    ext k l
    exact transfer_cast w v M k l
  rw [← eq,mul_assoc,← Int.cast_mul,mul4_cast]

theorem weight_scaled (a b : IV) {d : ℝ} (pos : 0 < d) :
    (wt a b:ℝ) / (d*A) = ∑ j, |(a j:ℝ)/d| * vec b j := by
  simp only [wt_cast,Finset.sum_div,vec,abs_div,abs_of_pos pos,div_mul_div_comm]

theorem size_scaled (a : Fin 3 → ℤ) {d : ℝ} (pos : 0 < d) :
    (size3 a:ℝ) / d = ∑ j, |(a j:ℝ)/d| := by
  simp only [size3_cast,Finset.sum_div,abs_div,abs_of_pos pos]

theorem cost_real (w v : Frame) (H M C : IM) (e : IV) (i : Fin 4) :
    (cost w v H M C e i:ℝ) / ((S:ℝ)*S*A) =
      (∑ j, |mat C i j| * vec w.r j) + (∑ j, |(mat H*mat M-mat C*mat w.D) i j| * vec w.R j) +
      (∑ j, |mat H i j| * vec e j) + ∑ j, |(mat H*(mat M*liftV w.V-liftV v.V)) i j| := by
  have ex (k : ℤ) : (S:ℝ)*k / ((S:ℝ)*S*A) = (k:ℝ)/((S:ℝ)*A) := by
    rw [mul_assoc,mul_div_mul_left _ _ hS.ne']
  have h2 := mul_pos hS hS
  simp only [cost,Int.cast_add,Int.cast_mul,add_div,ex,weight_scaled _ _ hS,
    weight_scaled _ _ h2,size_scaled _ (mul_pos h2 hA),lost_cast,final_cast]
  rfl

theorem project {w v : Frame} {H M C : IM} {e b : IV} {q : Fin 3 → ℝ} {z z' : RV}
    (h : w.holds q z) (unit : ∀ i, |q i| ≤ 1)
    (step : ∀ i, |(z' - mat M *ᵥ z) i| ≤ vec e i)
    (ok : projectOK w v H M C e b = true) (i : Fin 4) :
    |(mat H *ᵥ (z' - liftV v.V *ᵥ q)) i| ≤ vec b i := by
  let x := z - liftV w.V *ᵥ q
  have eq : mat H *ᵥ (z' - liftV v.V *ᵥ q) =
      mat C *ᵥ mat w.D *ᵥ x + (mat H*mat M-mat C*mat w.D) *ᵥ x +
      mat H *ᵥ (z' - mat M *ᵥ z) + (mat H*(mat M*liftV w.V-liftV v.V)) *ᵥ q := by
    simp only [x,← mulVec_mulVec,sub_mulVec,mulVec_sub]
    abel
  have c : cost w v H M C e i ≤ S*S*b i := (of_decide_eq_true ok) i
  have c' : (cost w v H M C e i:ℝ) / ((S:ℝ)*S*A) ≤ vec b i := by
    have c'' : (cost w v H M C e i:ℝ) ≤ (S:ℝ)*S*b i := by exact_mod_cast c
    apply (div_le_div_of_nonneg_right c'' (mul_pos (mul_pos hS hS) hA).le).trans_eq
    exact mul_div_mul_left _ _ (mul_pos hS hS).ne'
  rw [cost_real] at c'
  rw [eq,Pi.add_apply,Pi.add_apply,Pi.add_apply]
  refine (abs_add_le _ _).trans ((add_le_add ?_ (HHGram.cube_row unit _)).trans c')
  apply (abs_add_le _ _).trans
  refine add_le_add ?_ (HHGram.row_bound step _)
  apply (abs_add_le _ _).trans
  exact add_le_add (HHGram.row_bound h.2 _) (HHGram.row_bound h.1 _)
end Wrap

def Frame.width (w : Frame) : IV := fun i => Wrap.size3 (w.V i) + w.R i

theorem Frame.holds.bound {w : Frame} {q : Fin 3 → ℝ} {z : RV}
    (h : w.holds q z) (unit : ∀ i, |q i| ≤ 1) : ∀ i, |z i| ≤ vec w.width i := by
  intro i
  have eq : vec w.width i = (∑ j, |liftV w.V i j|) + vec w.R i := by
    simp only [vec,Frame.width,Int.cast_add,add_div,Wrap.size_scaled _ hA,liftV,of_apply]
  rw [eq]
  calc
    |z i| = |liftV w.V i ⬝ᵥ q + (z - liftV w.V *ᵥ q) i| := by
      change _ = |liftV w.V i ⬝ᵥ q + (z i - liftV w.V i ⬝ᵥ q)|
      rw [add_sub_cancel]
    _ ≤ _ := (abs_add_le _ _).trans (add_le_add (HHGram.cube_row unit _) (h.1 i))

def wrapOK (w v : Frame) (M C C' : IM) (e : IV) : Bool :=
  Wrap.projectOK w v Wrap.Id M C' e v.R && Wrap.projectOK w v v.D M C e v.r

theorem wrap {w v : Frame} {M C C' : IM} {e : IV} {q : Fin 3 → ℝ} {z z' : RV}
    (h : w.holds q z) (unit : ∀ i, |q i| ≤ 1)
    (step : ∀ i, |(z' - mat M *ᵥ z) i| ≤ vec e i)
    (ok : wrapOK w v M C C' e = true) : v.holds q z' := by
  simp only [wrapOK,Bool.and_eq_true] at ok
  obtain ⟨p,r⟩ := ok
  have t := Wrap.project h unit step p
  rw [Wrap.mat_id,one_mulVec] at t
  exact ⟨t,Wrap.project h unit step r⟩

end HH8
#print axioms HH8.wrap
#print axioms HH8.Frame.holds.bound


````

### `formal/WrapEnds8.lean`

````lean
<!-- R8 formal/WrapEnds8.lean 4773 f0135cdb3a4cbdd871558bf008aaadbbd2b338418d25d0d581b0a39aa923a8e5 -->
import Wrap8
import HitInput8
import Set9A

/-! The two ends of the moving-frame chain at HH26.T 9. -/
namespace HH8
open Matrix HHLink HHSection HH26

namespace Ends

def initial : IV3 :=
  ![![0,0,0],
    ![-1214515768352946,174154363527311737,830961056317310714],
    ![-6708368547490321,1258418357890768880,55075170155430523],
    ![-34318655092994585,9955703473358229631,-29503791525368326]]

def three : IV := fun _ => 3

noncomputable def raw (r : Y) : Fin 3 → ℝ :=
  ![r.1*α 9,r.1*β 9+r.2.1,r.1*γ 9+r.2.2]

noncomputable def exactMap : T3 := Matrix.of ![(fun _ => 0),raw M,raw N,raw H]

theorem start_ref : HHTrial.p0.ref 0 = pack (center 9) := by
  have ok : HHTrial.seed 9 HHTrial.p0 = true := by decide +kernel
  unfold HHTrial.seed at ok
  funext i
  rw [HHTrial.Packet.ref,HHTrial.zero,HHTrial.launchCoord_eq]
  apply (div_eq_div_iff HHTrial.pos.ne' (by norm_num [HH26.S])).mpr
  exact_mod_cast ((of_decide_eq_true ok) i).1.symm

theorem initial_map (q : Y) :
    pack (HHTrial.traj (tilt 9 q) (HHTrial.time 0)) - HHTrial.p0.ref 0 =
      exactMap *ᵥ Gram.params q := by
  have z : HHTrial.time 0 = 0 := by norm_num [HHTrial.time]
  rw [z,HHTrial.traj,HH26.complete.start,start_ref]
  funext i
  fin_cases i <;>
    simp [pack,tilt,point,expand,dot,center,exactMap,raw,Gram.params,mulVec,dotProduct,
      Fin.sum_univ_succ] <;> ring

set_option maxHeartbeats 3200000 in
theorem initial_error (i : Fin 4) :
    (∑ j, |(exactMap-liftV initial) i j|) ≤ vec three i := by
  fin_cases i <;>
    norm_num [exactMap,raw,initial,liftV,vec,three,Fin.sum_univ_succ,Matrix.sub_apply,
      α,β,γ,show (9:ℤ).toNat = 9 from rfl,tilts,M,N,H,HH26.row,val,B,HH26.S,A,abs_of_pos,abs_of_neg]

def finishDifference (w : Frame) : IV3 :=
  fun i j => w.V i j - predN i j * 10^10

def tolerance : IV := ![38*10^17,38*10^15,76*10^14,19*10^15]

theorem tol (i : Fin 4) : vec tolerance i = (95/100) * err i := by
  fin_cases i <;> norm_num [vec,tolerance,A,err]

theorem delta (w : Frame) (i : Fin 4) :
    liftV (finishDifference w) i = liftV w.V i - pred i := by
  funext j
  simp only [liftV,of_apply,finishDifference,Int.cast_sub,Int.cast_mul,Int.cast_pow,
    Int.cast_ofNat,Pi.sub_apply,pred,A]
  ring
end Ends

def startOK (w : Frame) : Bool :=
  decide ((∀ i j, w.V i j = Ends.initial i j) ∧
    ∀ i, 3 ≤ w.R i ∧ Wrap.wt (w.D i) Ends.three ≤ S * w.r i)

theorem start_frame {w : Frame} {q : Y} (unit : q ∈ cube) (ok : startOK w = true) :
    w.holds (Gram.params q)
      (pack (HHTrial.traj (tilt 9 q) (HHTrial.time 0)) - HHTrial.p0.ref 0) := by
  unfold startOK at ok
  obtain ⟨same,budget⟩ := of_decide_eq_true ok
  have eq : w.V = Ends.initial := funext fun i => funext (same i)
  rw [Ends.initial_map,Frame.holds,eq,←Matrix.sub_mulVec]
  let x := (Ends.exactMap - liftV Ends.initial) *ᵥ Gram.params q
  have b (i : Fin 4) : |x i| ≤ vec Ends.three i :=
    (HHGram.cube_row (Gram.unit unit) _).trans (Ends.initial_error i)
  constructor
  · intro i
    exact (b i).trans (div_le_div_of_nonneg_right
      (Int.cast_le.mpr (budget i).1) hA.le)
  · intro i
    apply (HHGram.row_bound b (mat w.D i)).trans
    change (∑ j, |(w.D i j:ℝ)/S| * vec Ends.three j) ≤ vec w.r i
    rw [← Wrap.weight_scaled _ _ hS]
    have hp : (Wrap.wt (w.D i) Ends.three:ℝ) ≤ (S:ℝ)*w.r i := by
      exact_mod_cast (budget i).2
    exact (div_le_div_of_nonneg_right hp (mul_pos hS hA).le).trans_eq
      (mul_div_mul_left _ _ hS.ne')

def finishOK (w : Frame) : Bool :=
  decide (∀ i, w.R i + Wrap.size3 (Ends.finishDifference w i) ≤ Ends.tolerance i)

theorem finish_frame {w : Frame} {q : Y} (unit : q ∈ cube)
    (h : w.holds (Gram.params q) (pack (HHTrial.traj (tilt 9 q) (T 9)) -
      HHTrial.p255.ref (T 9 - HHTrial.time 255)))
    (ok : finishOK w = true) : Forecast q := by
  unfold finishOK at ok
  intro i
  let z := pack (HHTrial.traj (tilt 9 q) (T 9)) - HHTrial.p255.ref (T 9 - HHTrial.time 255)
  have cost : vec w.R i + (∑ k, |liftV (Ends.finishDifference w) i k|) ≤ (95/100)*err i := by
    have hv := div_le_div_of_nonneg_right
      (Int.cast_le.mpr ((of_decide_eq_true ok) i) :
      ((w.R i + Wrap.size3 (Ends.finishDifference w i) : ℤ):ℝ) ≤ Ends.tolerance i) hA.le
    rw [Int.cast_add,add_div,Wrap.size_scaled _ hA] at hv
    rw [←Ends.tol]
    exact hv
  have eq : z i - pred i ⬝ᵥ Gram.params q =
      (z - liftV w.V *ᵥ Gram.params q) i + liftV (Ends.finishDifference w) i ⬝ᵥ Gram.params q := by
    rw [Ends.delta,sub_dotProduct]
    change _ = z i - liftV w.V i ⬝ᵥ Gram.params q + _
    abel
  rw [eq]
  exact (abs_add_le _ _).trans
    ((add_le_add (h.1 i) (HHGram.cube_row (Gram.unit unit) _)).trans cost)

end HH8
#print axioms HH8.start_frame
#print axioms HH8.finish_frame


````

### `hit/audit8.log`

````text
<!-- R8 hit/audit8.log 457 e2306b6dd309234e4cd485d19a838a53f48b450438bef1d13ac3cd62ea0ce463 -->
PASS terminal clock, trial end, derivative band and crossing slope
PASS four negative controls for F, terminal evaluation, tube and wrap
PASS 256 frames advanced, 4096 scalar residuals and endpoint entries
Largest absolute coefficient sum times 10^36 for F-prime minus JF: 33242420582154863557554418
Terminal projection budgets in parts per million, rounded up: 353011 355459 108519
This checks the rational arithmetic only. See the Lean proof for the ODE.

````

### `hit/audit8.py`

````python
<!-- R8 hit/audit8.py 10386 3bccef935d37b98112e937933b272a2077176c246dc8e390e4c335e39d459e65 -->
"""Recheck 256 signed frame transfers directly from Lean data in physical units.

No dependency on the witness generator. This uses ordinary exact rational
arithmetic instead of packing polynomials or clearing denominators. It checks
the local matrix ODE defects, tube costs, both endpoint conventions, the
signed transfer inequalities, and the terminal projection budgets. The
Jacobian and physical comparison arguments must be justified separately.
Run python3 -I audit8.py PATH_TO_FORMAL_DIRECTORY [PATH_TO_Set9P.lean].
The optional argument adds a direct check of the terminal trial curve.
"""
import ast
from fractions import Fraction as Q
from math import ceil
from pathlib import Path
import re
import sys

S, A, G = 10**18, 10**30, 2**118
I = range(4)
clock9 = Q((15979933134836772223501442*G)//10**24, G)
phase = 16*clock9 - 255
tilt = [Q(a, 10**12) for a in (41987095352, -43825190561, 2330558251)]
basis = [
    [-347111156369647, 172886679146166, 9972341638577220],
    [-1917265814531972, 1251416312917606, 665370341528584],
    [-9808343674726676, 9919882429138840, -331186582024642]
]
B = G//10**11
basis = [[Q((c*w)//10**16, G) for c, w in zip(row, (B//12, B, B//12), strict=True)]
         for row in basis]
prediction = [
    [-112136613093, 141558045113, 2170170931],
    [-1074791132, 1356154289, 20707379],
    [-220514409, 283194298, 3738595],
    [-126827975, 283384516, -435053]]
e = [Q(4, 10**12), Q(4, 10**14), Q(8, 10**15), Q(2, 10**14)]
v = [Q(5, 10**5), Q(5, 10**7), Q(1, 10**7), Q(1, 10**7)]
speed = [Q(x, 10**10) for x in (12677762610, 120983760, 21947636, -1690062)]
unit = [[Q(i == j) for j in I] for i in I]


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def shape(xs, dims):
    if not dims:
        return type(xs) is int
    return (type(xs) is list and (dims[0] is None or len(xs) == dims[0])
            and all(shape(x, dims[1:]) for x in xs))


def parse(folder):
    rows = {}
    for letter in 'ABCDEFGHIJKLMNOP':
        path = folder/('Raw8'+letter+'.lean')
        for line in path.read_text().splitlines():
            if not line.startswith('def '):
                continue
            name, data = line.split(' := ')
            key = name.split()[1]
            require(key not in rows, 'duplicate data')
            data = data.replace('!', '').replace('⟨', '[').replace('⟩', ']')
            require(re.fullmatch(r'[\[\]0-9,\-]+', data), 'non-integer list')
            rows[key] = ast.literal_eval(data)
    require(len(rows) == 256*9+1, 'data count')
    for key, item in rows.items():
        tag = key[:2]
        if tag == 'fr':
            dims = [(4, 3), (4, 4), (4,), (4,)]
            ok = len(item) == 4 and all(shape(x, d) for x, d in zip(item, dims))
        elif tag in ('jj', 'ff'):
            ok = shape(item, (4, 4, None))
        elif tag in ('mm', 'cc', 'cp'):
            ok = shape(item, (4, 4))
        else:
            ok = shape(item, (4,))
        require(ok, 'bad shape for '+key)
    return rows


def scale(x, d):
    return [scale(a, d) for a in x] if isinstance(x, list) else Q(x, d)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def cost(a, r):
    return dot([abs(x) for x in a], r)


def mm(a, b):
    return [[dot(x, y) for y in zip(*b, strict=True)] for x in a]


def sub(a, b):
    return [[x-y for x, y in zip(r, t, strict=True)] for r, t in zip(a, b, strict=True)]


def norm(a):
    return sum(map(abs, a))


def frame(data, n):
    x = data['fr'+str(n)]
    return scale(x[0], A), scale(x[1], S), scale(x[2], A), scale(x[3], A)


def evalpoly(p, x):
    return sum(c*x**i for i, c in enumerate(p))


def step(data, n):
    def read(s, d):
        return scale(data[s+str(n)], d)
    F, J, M, C, K = [read(s, S) for s in ('ff', 'jj', 'mm', 'cc', 'cp')]
    W, E, L = [read(s, A) for s in ('ww', 'ee', 'ex')]
    V, D, R, r = frame(data, n)
    Y, T, P, p = frame(data, n+1)
    # R and r bound residuals in physical and transformed coordinates.
    # The incoming cube may range over a full signed unit in each column.
    w = [norm(V[i])+R[i] for i in I]
    require(min(w+W+R+r) >= 0 and min(E) > 0 and max(W) <= Q(1, 100), 'width domain')
    u, m, a, h = W
    nonlin = [6000*m*m+3000*m*h+12*m*u+2*h*u+1500*a*a+18*a*u,
              Q(8, 100)*u*u+u*m/2,
              Q(6, 1000)*u*u+Q(2, 100)*u*a+Q(1, 10**12)*u,
              Q(1, 100)*u*u+u*h/10]
    worst = 0
    for i in I:
        for j in I:
            f = F[i][j]
            require((f[0] if f else 0) == unit[i][j], 'F(0)')
            # Normalized phase is 16 times elapsed time on this slab.
            diff = [16*k*c for k, c in enumerate(f) if k]
            for k in I:
                for s, b in enumerate(J[i][k]):
                    for t, c in enumerate(F[k][j]):
                        if len(diff) <= s+t:
                            diff.extend([0]*(s+t+1-len(diff)))
                        diff[s+t] -= b*c
            require(norm(diff) <= Q(5, 10**9), 'matrix ODE')
            worst = max(worst, norm(diff))
            if n == 255:
                require(abs(evalpoly(f, phase)-M[i][j]) <= Q(1, 10**12), 'end tick')
            else:
                require(sum(f) == M[i][j], 'end sum')
        require(E[i]+(sum(w)/10**12 if n == 255 else 0) <= L[i], 'end charge')
        rem = Q(1, 10**29)+nonlin[i]+sum(W)/10**(7 if i == 0 else 10)+5*sum(w)/10**9
        require(dot(list(map(norm, F[i])), w)+E[i] < W[i], 'trial tube')
        require(dot(list(map(norm, J[i])), E)+rem < 16*E[i], 'error tube')
        rate = dot(list(map(norm, J[i])), W)+rem
        if i == 0:
            require(W[0] <= Q(1, 10**5) and rate <= Q(1, 8), 'slab')
        if n == 255:
            require(rate <= v[i], 'velocity')
    # Transfer in both coordinate systems. Account for a possible
    # imperfect basis change and imperfect prediction using signed products.
    for H, O, b in [(unit, K, P), (T, C, p)]:
        loss = sub(mm(H, M), mm(O, D))
        shift = mm(H, sub(mm(M, V), Y))
        for i in I:
            require(cost(O[i], r)+cost(loss[i], R)+cost(H[i], L)+norm(shift[i]) <= b[i],
                    'signed propagation')
    return worst


def inverse(a):
    z = [r+s for r, s in zip(a, unit, strict=True)]
    for i in I:
        j = next(j for j in range(i, 4) if z[j][i])
        z[i], z[j] = z[j], z[i]
        z[i] = [x/z[i][i] for x in z[i]]
        for j in I:
            if i != j:
                z[j] = [x-z[j][i]*y for x, y in zip(z[j], z[i], strict=True)]
    return [r[4:] for r in z]


def terminal(source):
    # Uniform derivative enclosure from the absolute coefficient sum of
    # the second derivative, independent of the Lean Horner implementation.
    y = source.read_text().split('def p255 : Packet :=')[1].splitlines()[1]
    p = [ast.literal_eval(a) for a in re.findall(r'\[[0-9,\-]+\]', y)]
    require(shape(p, (4, None)), 'terminal data')
    grid10 = (85077010614973800686851, 376937675983572315579994, 436907703587594514999755)
    center = [Q(9, 2)]+[Q(a*G//10**24, G) for a in grid10]
    eta = Q(500*B, G)
    require(Q(49, 10**10) < eta <= Q(5, 10**9), 'time margin')
    require(0 < phase-16*eta and phase+16*eta < 1, 'terminal interval')
    for i, x in enumerate(scale(p, 2**220)):
        require(abs(evalpoly(x, phase)-center[i]) <= e[i]/20, 'trial end')
        vel = [16*k*c for k, c in enumerate(x) if k]
        acc = [16*k*c for k, c in enumerate(vel) if k]
        require(abs(evalpoly(vel, phase)-speed[i])+norm(acc)*eta <= v[i], 'trial speed')
        if i == 0:
            require(vel[0]-norm(vel[1:]) >= Q(9, 8), 'rising')
    print('PASS terminal clock, trial end, derivative band and crossing slope')


def ends(data):
    start = [[Q(0)]*3]+mm(basis, [tilt, [0, 1, 0], [0, 0, 1]])
    V, D, R, r = frame(data, 0)
    for i, d in enumerate(sub(start, V)):
        require(norm(d) <= Q(3, A) <= R[i] and norm(D[i])*Q(3, A) <= r[i], 'launch')
    V, D, R, r = frame(data, 256)
    predict = scale(prediction, 10**20)
    for i, d in enumerate(sub(predict, V)):
        require(norm(d)+R[i] <= Q(95, 100)*e[i], 'nominal matrix')
    require(norm(predict[0])+e[0] <= Q(49, 10**10), 'voltage at nominal time')
    # The fourth column is time displacement along the velocity.
    # Inverting this matrix removes the clock from the first three outputs.
    h = inverse([x+[s] for x, s in zip([[0, 0, 0]]+basis, speed, strict=True)])
    require(mm(h, [[0, 0, 0, speed[0]]]+[r+[speed[i+1]] for i, r in enumerate(basis)]) == unit,
            'terminal inverse')
    limits = [Q(1, 2), Q(1), Q(1)]
    budgets = [e[i]+2*v[i]*Q(5, 10**9) for i in I]
    bounds = []
    for i, row in enumerate(mm(h, predict)[:3]):
        if i == 0:
            row[0] -= Q(3, 2)
        bound = norm(row)+cost(h[i], budgets)
        require(bound < limits[i], 'projection')
        bounds.append(bound)
    return bounds


def negatives(data):
    # Check that the same validator rejects four independently altered inputs.
    tests = [
        (0, data['ff0'][0][0], 1, 10**15, 'matrix ODE'),
        (255, data['mm255'][0], 0, 10**9, 'end tick'),
        (255, data['ww255'], 0, -1, 'trial tube'),
        (144, data['fr145'][0][0], 0, 10**21, 'signed propagation')
    ]
    for n, row, i, delta, reason in tests:
        old = row[i]
        row[i] += delta
        try:
            step(data, n)
        except ArithmeticError as exc:
            require(str(exc) == reason, 'unexpected failure in '+reason)
        else:
            raise ArithmeticError('altered witness accepted in '+reason)
        finally:
            row[i] = old
    print('PASS four negative controls for F, terminal evaluation, tube and wrap')


def main():
    require(len(sys.argv) in (2, 3), __doc__)
    data = parse(Path(sys.argv[1]))
    if len(sys.argv) == 3:
        terminal(Path(sys.argv[2]))
    errors = [step(data, i) for i in range(256)]
    bounds = ends(data)
    negatives(data)
    print('PASS 256 frames advanced, 4096 scalar residuals and endpoint entries')
    print('Largest absolute coefficient sum times 10^36 for F-prime minus JF:',
          max(errors)*S**2)
    print('Terminal projection budgets in parts per million, rounded up:',
          *[ceil(x*10**6) for x in bounds])
    print('This checks the rational arithmetic only. See the Lean proof for the ODE.')


if __name__ == '__main__':
    main()

````

### `imports.txt`

````text
<!-- R8 imports.txt 1014 ffe9e225d0f66fb6d032636981df76c75d5d59c13f93695ad3d30536e158050f -->
import Mathlib.Algebra.Polynomial.Div
import Mathlib.Algebra.Polynomial.Eval.Coeff
import Mathlib.Analysis.Analytic.Order
import Mathlib.Analysis.Calculus.ContDiff.RCLike
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Shift
import Mathlib.Analysis.Calculus.Deriv.Slope
import Mathlib.Analysis.ODE.ExistUnique
import Mathlib.Analysis.ODE.Gronwall
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Data.Matrix.Basic
import Mathlib.Dynamics.TopologicalEntropy.NetEntropy
import Mathlib.LinearAlgebra.FiniteDimensional.Basic
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Topology.Instances.Real.Lemmas
import Mathlib.Topology.Order.IntermediateValue

````

### `jchecks.py`

````python
<!-- R8 jchecks.py 818 fee3a14e18a3aff7421f6878dd6ad5ea877a09a8f93e004482ca9d4099a93a97 -->
from pathlib import Path
root=Path(__file__).resolve().parent
letters='ABCDEFGHIJKLMNOP'
for d,l in enumerate(letters):
    s=[f'import JCode8\nimport Box8\nimport LocalCore8\nimport Raw8{l}\nimport Set9{l}']
    if d<15:s.append('import Set9'+letters[d+1])
    s.append('\nnamespace HH8\nopen HHTrial\nset_option maxHeartbeats 0\nset_option maxRecDepth 20000')
    for j in range(16*d,16*d+16):
        s+= [f'theorem jac{j} : jOK p{j} jj{j} (nearN p{j}) = true := by decide +kernel',
             f'theorem bx{j} : boxOK p{j} = true := by decide +kernel']
        if j<255:s+= [f'theorem ln{j} : linkOK p{j} p{j+1} = true := by decide +kernel',
                     f'theorem side{j} : HHTransit.valid {j} p{j} = true := by decide +kernel']
    (root/'formal'/f'Jac8{l}.lean').write_text('\n'.join(s+['end HH8\n']))

````

### `num/checkj.log`

````text
<!-- R8 num/checkj.log 429 ee0a21a9876a6f9f903a3cec4b19aa67fe0ea0b97e92ca27a005a2d760cca972 -->
PASS 4096 Jacobian residuals on 256 steps, 39 near the removable point
row 0 max ratio <= 45608 /10^6 at step 169 max L1 <= 1246829 /10^17 at step 91
row 1 max ratio <= 638062 /10^6 at step 180 max L1 <= 3105 /10^17 at step 180
row 2 max ratio <= 821469 /10^6 at step 73 max L1 <= 1247 /10^17 at step 123
row 3 max ratio <= 370808 /10^6 at step 60 max L1 <= 1238 /10^17 at step 65
PASS four signed coefficient mutations rejected

````

### `num/checkj.py`

````python
<!-- R8 num/checkj.py 5351 43aecd555f552de6cf15e3876d7d1146f74930111976892652c5c062a680030b -->
"""Independent Jacobian residual check by direct integer convolutions.

Run from a reconstructed archive with CPython 3.12 and the standard library.
Supply the Round 7 generator as the first path, followed by the Round 8
data. This code shares the trial input data with the Lean proof but does
not use the packed polynomial code or the QR witness generator.
"""
import runpy
from fractions import Fraction as Rat
import math, json, sys
from pathlib import Path
from itertools import zip_longest


class Error(ArithmeticError):
    pass


def check_box(t, step):
    """Direct coefficient-sum tests in units of the physical state."""
    for name, lo, hi in [('u', -400, 1400), ('m', 0, 24), ('n', 0, 49), ('h', 0, 49)]:
        x = t[name]
        d = sum(map(abs, x[1:]))
        if lo * 2**220 > 100 * (x[0] - d) or 100 * (x[0] + d) > hi * 2**220:
            raise Error(('box', step, name))
    u = t['u']
    radius = sum(map(abs, u[1:]))
    displacement = abs(u[0] - 10 * 2**220)
    near = displacement - radius < 2**220
    if near and displacement + radius > 5 * 2**219:
        raise Error(('near', step))
    return near


def check_shape(z, step):
    J = z['J']
    if len(J) != 4 or any(len(row) != 4 for row in J):
        raise Error(('matrix shape', step))
    for row in J:
        for coeffs in row:
            if not isinstance(coeffs, list) or any(type(a) is not int for a in coeffs):
                raise Error(('integer coefficients', step))



class P:
    """Unreduced polynomial numerator with a common positive denominator."""
    def __init__(self, v, d=1):
        self.v = v if isinstance(v, list) else [v]
        self.d = d

    def __add__(a, b):
        if isinstance(b, int):
            b = P(b)
        d = math.lcm(a.d, b.d)
        f, g = d // a.d, d // b.d
        return P([f*x + g*y for x, y in zip_longest(a.v, b.v, fillvalue=0)], d)

    __radd__ = __add__

    def __neg__(a):
        return P([-t for t in a.v], a.d)

    def __sub__(a, b):
        return a + (-b)

    def __rsub__(a, b):
        return b + (-a)

    def __mul__(a, b):
        if isinstance(b, int):
            b = P(b)
        if not a.v or not b.v:
            return P([], a.d*b.d)
        v = [0] * (len(a.v) + len(b.v) - 1)
        for i, x in enumerate(a.v):
            for j, y in enumerate(b.v):
                v[i+j] += x*y
        return P(v, a.d*b.d)

    __rmul__ = __mul__


def probe(t,z,index,near):
    u,m,n,h,am,bm,an,bn,ah,bh=[P(t[k],2**220)for k in 'u m n h am bm an bn ah bh'.split()]
    zm=(25-u)*P(1,10);zn=(10-u)*P(1,10)
    sn=10*an
    if near:
        # At the removable point use the denominator-free polynomial
        # sum z^k / (k+2)! for k = 0,...,8.
        G=P(1,math.factorial(10))
        for j in reversed(range(8)):
            G=P(1,math.factorial(j+2))+zn*G
        dw=sn*(sn*G-1)
    else:dw=sn*(1-sn-zn)
    target=[
      [P(-3,10)-120*m*m*m*h-36*n*n*n*n,360*m*m*h*(115-u),-144*n*n*n*(u+12),120*m*m*m*(115-u)],
      [P(-1,10)*am*(1-am-zm)*(1-m)+P(1,18)*bm*m*zm,-am-bm,0,0],
      [P(-1,100)*dw*(1-n)+P(1,80)*bn*n*(1 if near else zn),0,-an-bn,0],
      [P(-1,20)*ah*(1-h)-P(1,10)*bh*(1-bh)*h,0,0,-ah-bh]]
    # Clear an activation argument only if the physical voltage tube
    # stays sufficiently far from its zero. Test both the signed digit
    # bound and the full sum of absolute values directly.
    for i,row in enumerate(target):
      for j,x in enumerate(row):
        weight=(zm if i==1 and j==0 else zn if i==2 and j==0 and not near else 1)
        y=x-weight*P(z['J'][i][j],10**18)
        nterms=400 if near and i==2 and j==0 else 145
        tol=2*10**7 if i==0 else 125*10**9
        cap=2**((y.d//tol//nterms).bit_length()-1)
        if any(y.v[nterms:]):raise Error(('degree',index,i,j))
        mx=max(map(abs,y.v),default=0)
        l1=sum(map(abs,y.v))
        if mx>=cap:raise Error(('coefficient',index,i,j))
        if l1*tol>y.d:raise Error(('total',index,i,j))
        yield (Rat(mx,cap),Rat(l1,y.d),index,i,j)


def run(tables,data):
    if len(data)!=256 or len(tables)!=256:raise Error('step count')
    out=[]
    ct=0
    for j,(t,z) in enumerate(zip(tables,data,strict=True)):
        check_shape(z, j)
        near = check_box(t, j)
        ct += int(near)
        out.extend(probe(t,z,j,near))
    print('PASS',len(out),'Jacobian residuals on',len(tables),'steps,',ct,'near the removable point')
    for i in range(4):
        row=[a for a in out if a[3]==i]
        cap=max(row)
        largest=max(row,key=lambda a:a[1])
        print('row',i,'max ratio <=',math.ceil(cap[0]*10**6),'/10^6 at step',cap[2],
              'max L1 <=',math.ceil(largest[1]*10**17),'/10^17 at step',largest[2])
    for idx,i,j in [(0,0,3),(180,1,0),(73,2,0),(7,3,3)]:
        h=data[idx]['J'][i][j]
        h[0]*=-1
        try:
            near = check_box(tables[idx],idx)
            list(probe(tables[idx],data[idx],idx,near))
        except Error:
            pass
        else:raise Error(('mutation accepted',idx))
        finally:h[0]*=-1
    print('PASS four signed coefficient mutations rejected')
if __name__=='__main__':
    if len(sys.argv)!=3:raise SystemExit('usage: python3 -I checkj.py PATH_TO_CENTERS.PY DATA8.JSON')
    tables=list(runpy.run_path(sys.argv[1])['trajectory'](9))
    data=json.loads(Path(sys.argv[2]).read_text())
    run(tables,data)

````

### `num/gen8.py`

````python
<!-- R8 num/gen8.py 8137 06dc921d541d3f105aa68a537b4263ec2b0fb8337995f300eea546fb0e6532c6 -->
"""Generate rational 9-10 strip trial data for the Lean checks.
All proposals use integer arithmetic on the 256 central trajectory windows.
The gate chart is adapted from Chase Hendrick, hh-dynamics, Apache-2.0,
using the rounded and rescaled basis of Round 7. See full/NOTICE.txt.
Use --write to generate a new file, or --check to reproduce an existing one.
The matrices are untrusted inputs to the Lean proof.
"""
from math import isqrt, factorial
import json, sys, runpy
from pathlib import Path
HERE=Path(__file__).resolve().parent
wrapcost=runpy.run_path(str(HERE/'wrap8.py'))['wrapcost']

# Denominators for the matrix coefficients, the state deviations
# and temporary proposal arithmetic. K truncates only the proposal.
S=10**18
A=10**30
G=10**45
K=24
I=range(4)
Q=range(3)
HS=2**118
B=HS//10**11
E3=[[-347111156369647,172886679146166,9972341638577220],[-1917265814531972,1251416312917606,665370341528584],[-9808343674726676,9919882429138840,-331186582024642]]
chart=[[0,0,0]]+[[q*r//10**16 for q,r in zip(row,[B//12,B,B//12])] for row in E3]
tilt=[[41987095352,-43825190561,2330558251],[0,10**12,0],[0,0,10**12]]
st=16*(15979933134836772223501442*HS//10**24)-255*HS
def rd(x,y):
    return (2*x+y)//(2*y)
def ceil(x,y):
    return -(-x//y)
def mat(f):
    return [[f(i,j) for j in I] for i in I]
def dot(x,y,i,j):
    return sum(x[i][k]*y[k][j] for k in range(len(y)))
def vec(x,v,i):
    return sum(x[i][k]*v[k] for k in I)
def norm(p):return sum(map(abs,p))
def c(n):return [n*G]+[0]*K
def scale(x,a,b=1):return [rd(v*a,b) for v in x]
def add(*args):return [sum(q) for q in zip(*args)]
def prod(x,y):return [rd(sum(a*b for a,b in zip(x[:k+1],y[k::-1])),G) for k in range(K+1)]
def mul(*terms):
    a,*other=terms
    for t in other:a=prod(a,t)
    return a
def negate(x):return [-v for v in x]
def sub(x,y):return add(x,negate(y))

def deriv(z,a):
    # -psi'(z) = psi(z)^2 int_0^1 s*exp(sz)ds.
    p=c(0)
    for k in range(45,-1,-1):
        p=prod(p,z)
        p[0]+=rd(G,(k+2)*factorial(k))
    return mul(a,a,p)
def jac(t):
    u,m,n,h,am,bm,an,bn,ah,bh=[scale(t[k][:K+1],G,2**220) for k in 'u m n h am bm an bn ah bh'.split()]
    m2=mul(m,m);m3=mul(m,m2);n3=mul(n,n,n)
    U=sub(c(115),u)
    one=c(1)
    j=mat(lambda i,k:c(0))
    j[0]=[negate(add(scale(one,3,10),scale(mul(m3,h),120),scale(mul(n3,n),36))),
          scale(mul(m2,h,U),360),scale(mul(n3,add(u,c(12))),-144),scale(mul(m3,U),120)]
    j[1][0]=add(scale(mul(deriv(scale(sub(c(25),u),1,10),am),sub(one,m)),1,10),scale(mul(bm,m),1,18))
    j[2][0]=add(scale(mul(deriv(scale(sub(c(10),u),1,10),scale(an,10)),sub(one,n)),1,100),scale(mul(bn,n),1,80))
    j[3][0]=negate(add(scale(mul(ah,sub(one,h)),1,20),scale(mul(bh,sub(one,bh),h),1,10)))
    j[1][1]=negate(add(am,bm))
    j[2][2]=negate(add(an,bn))
    j[3][3]=negate(add(ah,bh))
    return j

def trim(x):
    while x and x[-1]==0:x.pop()
    return x
def reducej(j,limit):
    def calc(i,k):
        z=j[i][k]
        for n in range(16):
            if norm(z[n+1:])<=limit[i][k]*(G//S)//8000: break
        else:raise ValueError(('J degree',i,k,norm(z[16:])/G))
        return trim(scale(z[:n+1],S,G))
    return mat(calc)
def solve(J,lim):
    # Coefficients in normalized time. Generate by triangular integration
    # and trim each column only if all four differential residuals fit.
    jt=mat(lambda i,k:J[i][k]+[0]*16)
    f=mat(lambda i,k:[G*int(i==k)])
    for n in range(16):
        for i in I:
            for k in I:
                a=sum(sum(p*q for p,q in zip(jt[i][l],f[l][k][n::-1])) for l in I)
                f[i][k].append(rd(a,16*S*(n+1)))
    F=mat(lambda i,k:scale(f[i][k],S,G))
    # test variable truncation degree per column
    for k in I:
        for n in range(4,16):
            ok=True
            for i in I:
                d=[0]*(n+16)
                for m in range(n): d[m]=16*(m+1)*F[i][k][m+1]*S
                for l in I:
                    for m,v in enumerate(J[i][l]):
                        for b,w in enumerate(F[l][k][:n+1]):
                            d[m+b]-=v*w
                if norm(d)>lim[i][k]*S//150:
                    ok=False;break
            if ok:break
        else:raise ValueError(('F degree',k,i,norm(d)/S**2))
        for i in I:F[i][k]=trim(F[i][k][:n+1])
    return F
def qr(b):
    # Approximate orthogonalization controls wrapping. The final checks
    # recompute the matrix defects without assuming exact orthogonality.
    cols=[]
    for j in I:
        v=[b[k][j] for k in I]
        for h in cols:
            dotp=sum(y*z for y,z in zip(v,h))
            v=[y-rd(dotp*z,G*G) for y,z in zip(v,h)]
        length=isqrt(sum(y*y for y in v))
        cols.append(scale(v,G,length))
    return mat(lambda i,k:cols[k][i])
weights=[100*G,G,G//5,G//4]
def frame0():
    V=[[rd(dot(chart,tilt,i,j)*10**18,HS) for j in Q] for i in I]
    return dict(V=V,D=mat(lambda i,k:int(i==k)*rd(S*G,weights[i])),R=[3]*4,r=[20]*4)
def propagate(frame,U,M,e):
    # Dnext projects a physical error into the new frame. C and Cp
    # express the projected and unprojected action on the old frame.
    V=frame['V']
    Vnext=[[rd(dot(M,V,i,j),S) for j in Q] for i in I]
    WU=mat(lambda i,j:rd(U[i][j]*weights[i],G))
    MWU=mat(lambda i,j:rd(dot(M,WU,i,j),S))
    Unext=qr(mat(lambda i,j:rd(MWU[i][j]*G,weights[i])))
    Dnext=mat(lambda i,j:rd(Unext[j][i]*S,weights[j]))
    Cp=mat(lambda i,j:rd(MWU[i][j]*S,G))
    C=mat(lambda i,j:rd(dot(Dnext,Cp,i,j),S))
    R,r=wrapcost(**frame,M=M,C=C,Cp=Cp,e=e,Vnext=Vnext,Dnext=Dnext)
    return dict(V=Vnext,D=Dnext,R=R,r=r),Unext,C,Cp
Jmax=mat(lambda i,k:10**11 if i==0 else 10**8)
Fmax=mat(lambda i,k:5*10**9)
def nonlinear(w):
    u,m,n,h=w
    return [6000*m*m+3000*m*h+12*m*u+2*h*u+1500*n*n+18*n*u,
            ceil(8*u*u+50*u*m,100),
            ceil(6*u*u+20*u*n,1000)+u*10**18,
            ceil(u*u+10*u*h,100)]
def tube(frame,J,F,step):
    # E is the all-times defect in the matrix response to the incoming
    # deviation. W bounds the full deviation from the reference curve.
    w0=[norm(row)+R for row,R in zip(frame['V'],frame['R'])]
    Fj=mat(lambda i,k:norm(F[i][k]))
    Jj=mat(lambda i,k:norm(J[i][k]))
    W=[ceil(vec(Fj,w0,i),S)+1 for i in I]
    E=[0]*4
    for _ in range(200):
        rem=nonlinear(W)
        E1=[( (vec(Jj,E,i)+vec(Jmax,W,i)+vec(Fmax,w0,i))*(A//S)+rem[i]+10*A )//(16*A)+1 for i in I]
        W1=[vec(Fj,w0,i)//S+1+E1[i] for i in I]
        if E1==E and W1==W: break
        W,E=W1,E1
    else:raise ValueError('tube')
    speed=[(vec(Jj,W,i)+vec(Jmax,W,i)+vec(Fmax,w0,i))*(A//S)+rem[i]+10*A for i in I]
    if step==255:
        if not all(v<t*(A*A//10**7) for v,t in zip(speed,[500,5,1,1])): raise ValueError("final speed")
    elif speed[0] >= A*A//8: raise ValueError("speed")
    return W,E,[z+(ceil(sum(w0),10**12) if step==255 else 0) for z in E]
def final(p):
    y=0
    for q in reversed(p):y=q+rd(y*st,HS)
    return y
def generate(tables):
    U=mat(lambda i,k:int(i==k)*G)
    frame=frame0()
    result=[]
    for n,t in enumerate(tables):
        J=reducej(jac(t),Jmax)
        F=solve(J,Fmax)
        M=mat(lambda i,j:(final if n==255 else sum)(F[i][j]))
        W,E,e=tube(frame,J,F,n)
        nxt,U,C,Cp=propagate(frame,U,M,e)
        result.append(dict(frame=frame,J=J,F=F,M=M,C=C,Cp=Cp,W=W,E=E,e=e,next=nxt))
        frame=nxt
    return result
def produce(centers):
    trajectory=runpy.run_path(str(centers))['trajectory']
    data=generate(trajectory(9))
    if len(data)!=256:raise ValueError('incorrect number of time steps')
    return json.dumps(data,separators=(',',':')).encode('ascii')
if __name__=='__main__':
    if len(sys.argv)!=4 or sys.argv[1] not in ('--check','--write'):
        raise SystemExit('usage: python3 -I gen8.py (--check|--write) PATH_TO_CENTERS.PY DATA8.JSON')
    body=produce(sys.argv[2])
    out=Path(sys.argv[3])
    if sys.argv[1]=='--check':
        if out.read_bytes()!=body:raise ValueError('regeneration mismatch')
        print('PASS generated all 256 step witnesses byte for byte')
    else:
        with out.open('xb') as f:
            f.write(body)
        print('Generated 256 step witnesses')

````

### `num/wrap8.py`

````python
<!-- R8 num/wrap8.py 1062 19751a83cd0d4b8784e0a56374b647f833e4d9b7f2d393ae5ea3d7e319320566 -->
"""Exact transfer check associated with Wrap8.lean. A radius is in units of 10^-30."""
S=10**18
A=10**30
I=range(4)
J=range(3)
def _dot(M,N,i,j):
    return sum(int(M[i][k])*int(N[k][j]) for k in I)

def wrapcost(V,D,R,r,M,C,Cp,e,Vnext,Dnext):
    """Inputs are integers. Matrix storage is row-major, V is 4x3.
    V, R, r, e have denominator A. Matrix D, M, C and Cp have denominator S.
    Returns the minimum physical and projected endpoint radii.
    """
    T = [[_dot(M,V,i,j) - S*int(Vnext[i][j]) for j in J] for i in I]
    Rmin=[]
    rmin=[]
    for i in I:
        u = sum(S*abs(int(Cp[i][j]))*int(r[j])
              + abs(S*int(M[i][j])-_dot(Cp,D,i,j))*int(R[j]) for j in I)
        u += int(e[i])*S*S + S*sum(abs(x) for x in T[i])
        v = sum(S*abs(int(C[i][j]))*int(r[j])
              + abs(_dot(Dnext,M,i,j)-_dot(C,D,i,j))*int(R[j])
              + S*abs(int(Dnext[i][j]))*int(e[j]) for j in I)
        v += sum(abs(_dot(Dnext,T,i,j)) for j in J)
        Rmin.append(-((-u)//(S*S)))
        rmin.append(-((-v)//(S*S)))
    return Rmin,rmin


````

### `prior.txt`

````text
<!-- R8 prior.txt 1662 e3769186c94e5dfd06381295dd1fcfaa8f9b3ad06bb2c6832b0b34d1f1e62574 -->
formal/AnCore.lean
formal/AnTrial.lean
formal/Audit.lean
formal/Block.lean
formal/Box.lean
formal/Certified.lean
formal/ChainExists.lean
formal/Cover.lean
formal/ETrial.lean
formal/Edges.lean
formal/Entropy.lean
formal/Envelope.lean
formal/EnvelopeBound.lean
formal/ErrorFace.lean
formal/Exit.lean
formal/ExpStability.lean
formal/Exponent.lean
formal/Factor.lean
formal/FirstExp.lean
formal/FirstVoltage.lean
formal/Flow.lean
formal/GateFace.lean
formal/Geometry.lean
formal/Geometry26.lean
formal/Global.lean
formal/Gluing.lean
formal/GramTilt.lean
formal/GramTrack.lean
formal/Gramian.lean
formal/GraphEntropy.lean
formal/Growth.lean
formal/HHField.lean
formal/HHIntegral.lean
formal/HHLink.lean
formal/HHRates.lean
formal/HHResidual.lean
formal/Hit.lean
formal/Horner.lean
formal/InitExp.lean
formal/Input.lean
formal/Interior.lean
formal/Invariant.lean
formal/Journey.lean
formal/Last.lean
formal/Laws.lean
formal/Marker.lean
formal/MarkerGrowth.lean
formal/Model.lean
formal/Moving.lean
formal/Near26.lean
formal/PTrial.lean
formal/Packed.lean
formal/PackedExp.lean
formal/Packet.lean
formal/Physical.lean
formal/Plan.lean
formal/RateSound.lean
formal/Residual.lean
formal/Return26.lean
formal/Returns.lean
formal/Rows.lean
formal/Segment.lean
formal/ShootGluing.lean
formal/Shooting.lean
formal/Slab.lean
formal/StepSigns.lean
formal/Stitch.lean
formal/TestTools.lean
formal/Tiles.lean
formal/TiltChart.lean
formal/Tilted.lean
formal/Trace.lean
formal/Tube.lean
formal/Unchart.lean
formal/Vel.lean
formal/Verified.lean
formal/Vertices.lean
formal/ViaWindows.lean
formal/VoltageFace.lean
formal/Walk.lean
full/NOTICE.txt
numeric/centers.py
numeric/emit9.py

````

### `proofs.sha256`

````text
<!-- R8 proofs.sha256 18544 c531fa461ba5603dcb28f0e6bc6263aa2898cbe5c4a3f467d7d809ff3f55a869 -->
14a4d93ba94e2b5bb3a28792c3f3cd8cf2f2966166957ea51a7bd78eb714a14e  formal/AnCore.lean
19dfc8d14c7dda050ee4ae83423d3bfc41f0b5bc17af01367713e8bd8e3b7a75  formal/AnTrial.lean
a462cdcc344e5b9f851b4be3abefb92896ce906f6dc3de0d26ba84bafec55111  formal/Audit.lean
40bec1dec2b81dc81ea09cfcfe32fe4197226eaa0f6fb3f78dde42fa70f44932  formal/Base8.lean
8e0c56841ad2707fb44e070d7f59fa8ff5b2f996f96d8a5a07de408d3c98dab5  formal/Block.lean
d9e0ccdca9b1e67602ead5230c0d49ce681787321ae33cb955779dc1a21aa8d8  formal/Box.lean
b2e2cb69be864f0315b27a37d7bd8065e1098790c1042ace4e3fa99ad7b1b22c  formal/Box8.lean
63c41422a26a2432b9b00f36417442c27dd5a53f62b31104e09bf2c229ea7a3b  formal/Budget8.lean
320899f79cdfa7bde4937dbfec6955605acd9f25ecebca0c17f2601f9e04f969  formal/Certified.lean
378d722010c3aad3f03ea9cac3af972abb97a32bcb3d4f7246cdd5ea9b18206c  formal/Chain8A.lean
4d3bfad11819efa178cad6e9f8c98a3634e837ac0838a24700d2ea11d80f14e4  formal/Chain8B.lean
d71d90179d1853e5664766201fdd9b66b8e205fac9ddfa0858969ba02106200e  formal/Chain8C.lean
e9b8f29cae768ac35891473b204c51378f45cbe74c6d9da766bcbcab401d4587  formal/Chain8D.lean
297becb30a2e61db76afb9af728cdcd7427aebe75f52362464a2862ca168c70c  formal/Chain8E.lean
c6387fcfc83b5cf44c75c47dab1c6f923736a24e3579d8868c0a5fe0b479b048  formal/Chain8F.lean
828dbcaa49ecc3f1016416f258b7ee05eec8bd2fa7c66f8d09b9144834bea347  formal/Chain8G.lean
bac977459ae2e254f4ddffdf5851c167b78990124db8f7f848ecd5ecd982e290  formal/Chain8H.lean
6bc07deb33cdf2c2d36acb6dceac3b486219083d68e6515cb0f637bb8c21d808  formal/Chain8I.lean
c197622d5ec7011072cf49a19b8bf92af5b8ed245cec2beadbf972684492fb1b  formal/Chain8J.lean
a3edfdd68c184eb43443093fce89107dbddfb598c10ebc486fe8be3fead7356b  formal/Chain8K.lean
9ce88ea6b82c5fa6b7250a63e0fa429649f6b19ed500f95e27d9018a44f007d6  formal/Chain8L.lean
91051471f93856027a2de07383bac0a22877df413391dbdf7806b7fad525e162  formal/Chain8M.lean
08e473886bf7c217905a8fc97ef3c235dac80404d45e9b1d44ca1b3fc32646da  formal/Chain8N.lean
596c32e4618e9b9ae2c458feab069a9cd3b083dfcf143664e2dbf61c775fbc90  formal/Chain8O.lean
5cd4934aea54c45eae978257a8c56049bf6c80c96bb009776b03a9986fa6b661  formal/Chain8P.lean
db1add54a850354b41a2cdc8c21f95ecc8ef07e2f6125cd14de6ded6939a053d  formal/ChainExists.lean
47b7df9c618c96e2ed9d969ca4e590b2682dec0843929eaecb8b75b600be5f19  formal/Check8A.lean
1ab892477b3ef78f93d3da5222b23d9c4cdd5ab9c1a5a63b056e04b17a73fc36  formal/Check8B.lean
eced1d8dd8aabcf470ca9268dfb13e4654b2223df68f3398d63a64f0e4e614c2  formal/Check8C.lean
affea3da1c22db2861fbb4d731c3cc0c1b47f35641b54b16147d6a08acfdfe32  formal/Check8D.lean
ca8ebac3da588bbd16a3d36eb94bec1d9c8b2bf28ca54aca3b2e7726cb7ff893  formal/Check8E.lean
999ef8bab39c71b8bc466925c50e96808e32c71d08ee371077aac0ba49c4932a  formal/Check8F.lean
b7bba539bf8586b9b999096b539a030326ab3e9c620bbb097f7747ba37dc2fb8  formal/Check8G.lean
b379653dedf990a23ff7c4a43fd968bae1ec1137bc447af9ccc5817a5a923775  formal/Check8H.lean
6de1cc10084a4edfec699de6a28d9071e9b2c083745afcf5ecce070376241e36  formal/Check8I.lean
45dbb70682955cfc42034617947269200c6dcbb73346ec4e6535ffe3df536c42  formal/Check8J.lean
51b0b6bac0239f83274423400742463925876a00d5b11c8d6ad8c07fbd53bf7a  formal/Check8K.lean
f2068cd71de466f6c4d2c1579a5e0c1747dbdc8d0b0dc85c526dddcfe39b8ff5  formal/Check8L.lean
73ae642b5c3ece8d36c82770ec2a9ea43262a8af287617cbcf52fcdf075d8a25  formal/Check8M.lean
1f7661ecb3349c6dd85f4d08dc21ba9e9b1613e66760a2d7122329a64beac463  formal/Check8N.lean
252f50b0831e02430239e37f4296a98b582ace9ed359a528b30016fb2772350d  formal/Check8O.lean
ceb01292dc504a531cef7047621253d4bc341ca73bcb0520f120ca5c922e5506  formal/Check8P.lean
18fa34656cc83ad5ea639c4c48672712f41f4595c77b24b02cd14c02061832a3  formal/Control8.lean
b1c65555c93f5f2a437ce63bf75019a4eee2762bbc7c5b71b351edd2e45f8b91  formal/Cover.lean
f8b39a1a88022b79543f8c32972068a6c3b14148bab03016e2fae645688de486  formal/Decays8.lean
00c3629d72357aa0f06a89f31275129e2b71845a43eba5f65702a09f5feb8b90  formal/ETrial.lean
9502f509bccc56023a8ee90ecc41d3436fdc2f1f8053f0e6814b16beda8fd57a  formal/Edges.lean
830a1a5fb70f62e6f2cdc37e4a1e8fce0ddd55f27ea5e9565d0ac5c752699e2e  formal/End8.lean
c1c560589748978b560e1ef1af188b7a5632e8620851d7961b352907161b5f20  formal/Entropy.lean
a6a2f5822c0c87079b27bf0c38841ddea56c04d8710f5c37260f0ff8af18fa10  formal/Envelope.lean
7d6276e0db5f8bf815f0a666397d8100eb104b1e88068c15b42f6c1294021b8b  formal/EnvelopeBound.lean
509ec5e8dd4d02495f9d535e6601568cb80a7140115d5c68760466acd66a19fd  formal/ErrorFace.lean
814b19f924a0addc9d8d80c365efa377e18ec1b7937cb16a3a6333600bbdcc2b  formal/Exit.lean
453d3cb6eac90d5c218909b3cc113bda884088ad25b07b0b429e9a2bce16b54e  formal/ExpStability.lean
71ffe67b67c4970eb0b887029f55863f2c24711c98a10ccf0e81980f491327ab  formal/Exponent.lean
de0bfc72eafc39c643fdaa0a4a411a89dd24d1890484ef356a173307415bba88  formal/FCheck8.lean
6897792fda53e87643f4b349d2b08dd94c56b0007f079da840387c630fa289ef  formal/Factor.lean
1de3c3c092d58990aaa61b570b48cbda272be47798970e0ef111036b60667739  formal/Field8.lean
71be336547f3d3e5acfac8593ad35b984e3289341e43714bba0e68cac0d71b48  formal/FieldDefs8.lean
fe0c5128260ca3e3770dc6e2212683c72f94a3c5a666ae58e14196b9cdeb9f3e  formal/FirstExp.lean
2cf13144290f762a862d3dce4a0f3371ec1f17ff58a116b0b0039e546ca877b5  formal/FirstVoltage.lean
86a991d0c86b00afb1d4def035cf02654d71c59cc7d119a78d4c564dae61eb14  formal/Flow.lean
e8af795946738275e224a9a00709bfebbd48bf86e0d0553bf0bd62c0dbf9244a  formal/Fraction8.lean
a991726439545bd166a6ffeb8b6332fae9475635225a45b84f3caa8d97a0f13e  formal/Gate8.lean
493ec9ece0f9d1c3128e82a55462b62d40f618d61b9ae9e1c513a62bca8ff6ae  formal/GateFace.lean
96096fd522f0bd30e262f42ad72227a366a835480a034e28a45f5a49eb275d23  formal/Geometry.lean
7aa873d81e4817bb437118508e21fc8d6834b261034a51fb3374046735d2b509  formal/Geometry26.lean
06d6734b22459d4765647e88b70f51215953a3710db3a787ec893ccf6de5bc68  formal/Global.lean
e6360f19dc4364ee3bc26596c6750637b03fc3af1aedaaa219602949b0eab39f  formal/Gluing.lean
a571dcd1b3d92631f8f6acd19b815a1137b45163ac2871d69c0ec8c181a1d31b  formal/GramTilt.lean
06041bfdf297257fdb785b404c86d8a2ddd15f398b7684c378ee1edad9f1b524  formal/GramTrack.lean
fa9513808f6d8845c60f308e22337d80e5ecf0970e27c74ac28052e03de42b3f  formal/Gramian.lean
50867c03af03b45e78b959303dfa80ea52287dbb2a352869caf2a0539632edd0  formal/GraphEntropy.lean
a2469bcade8ab48c00b582890781d5b089412edccfa14603a2101d62d325b44e  formal/Growth.lean
3ce3f6162ee97dfb036951abe6d59f07b87c79e750fc75a52a135ad0cf404e70  formal/HHField.lean
a1f6a850aab822f9df3379cd36df9c876245384ec8101818029adcb09cf10c37  formal/HHIntegral.lean
51c47791cc427a3fdcfd3e74cf67ea3922472fdeddb80e33a3a5bf0e8845a123  formal/HHLink.lean
41a0b825b839ba4fe855a4877c14d883ef4abe3038bb6bea05c0116cc618dfb6  formal/HHRates.lean
773068868965270131ee76d23465237b59bc5cdecfa459d99e73839b556c57fb  formal/HHResidual.lean
a03fee48db6d07c0c77278e6a7cfd9f44c4fb5334e870e6f7f62e5015e9949d8  formal/Hit.lean
fa8a9d2fa614641a2bc314de1d815d1dc36a8af33200416e26e300d6fbae6d98  formal/Hit8.lean
2c1e087b188edaadb194cec4c7330e8558b56a2bfeb5c913e729581bcda45cf5  formal/HitArc8.lean
8699f13612cc279d465bf267d629b0efa6e1a3d20d998a1d1ae6fe2abc53f74e  formal/HitInput8.lean
30aa7a82487364b26bbf75fe15dfad61fc18c298f757a468f7d290711f26c076  formal/HitRows8.lean
ede1232cff6facc2b372fb19feab3d1bdca563dc8fb049ec1151871912e0f6d0  formal/HitTrial8.lean
7ef0c89d0fa06ee2bc82c17cd8070142f2b9eac00c7ca76b8828e4724ccd48df  formal/Horner.lean
99047ead739ce58b22b596d25ddaa7490c9a634f01410ee311071b5fc0bf3827  formal/InitExp.lean
edc03b4abfd500747af9e0f03c429ca39f0952e61ff633813e3e882bd8640eea  formal/Input.lean
9bd8d81339bf83ee9e683a0f604399c6707e54a936fadd7d6a23b97f35165831  formal/Interior.lean
0943f1d8151c0af64aa1c09bbef43ae0ccb631cb46c14222fd1f1d095af572ad  formal/Invariant.lean
bbc73a7e226a53454db41054ea92919cf47f15bc046f22a45190085c8108f69e  formal/JBound8.lean
c32faa27a8b63cf8966a0efae909441f7c31ea7bb4e265457c2676754c762368  formal/JCode8.lean
59737fca7237695958e610ad44e49f5192a0bcbf6ed63586aacdb64a6786756c  formal/JTrial8.lean
0f8a893c92d942db381f2a9dec5a4c40a603e738f68214d9398329bc43196623  formal/JValue8.lean
c2344d7248f0fb22c0a5fb1f2800a86025adee62f0c7e9a177673694aeedc7c2  formal/Jac8A.lean
3fbe7845be1cccec627ee703196d0c061430dff6b089c1600cbd6b6a728b53e8  formal/Jac8B.lean
4f0cb5550df91a1034b85ee921fecdabb414fb8e06702555ebe118c7f7155630  formal/Jac8C.lean
056175348dd518cbe661d9af4df1696a5d51937849cff33da568d39c500c5c84  formal/Jac8D.lean
7e781735d3de1ed15a8208cc21f374507800c51f43bc986c9e7f45f042666cb4  formal/Jac8E.lean
e68ea2b7cd796eb42b722048c538663c767bb2ea24afb880300672105d38a21d  formal/Jac8F.lean
6261bf7543ddd840da5e76b260e3889b9acd7cf9d75de0e5961068fd5ba0ae06  formal/Jac8G.lean
27b6e0be4255e0cf469a250b4361d275cd0ca9312491253800c588a583cc7f3d  formal/Jac8H.lean
42729ba13c1fb0297a83f532b68bca949ed8b564f46aacc05978ec1df5d4ec57  formal/Jac8I.lean
b3d9e86400f4f4589204e08a1d03e33f1de781e167557078411543fd91ebee29  formal/Jac8J.lean
7ac1ad2493a0d3513a407b0d1139b776632522d4588c448488929fdad161095d  formal/Jac8K.lean
4216a571d057ccd57b57e7a4d3c9b04c74787a2076dadb9c4d4b9c45f1e2536c  formal/Jac8L.lean
edbe587c5bf4d79a2e14ec824cfa09a1332a8ebd25f4e85d5d36398b60603284  formal/Jac8M.lean
765320f6a509402b709b5ba103104e7c93d3256bdf2c77a0aec4db968a8c016e  formal/Jac8N.lean
e11f4b8c2250ad352100501f5db5ded366c753ddfd3b1f91eab390271a0c63f0  formal/Jac8O.lean
666155608bc646e3601b6a0dcfa80cdac8fb55df312520b625df859a814daffd  formal/Jac8P.lean
55da75466aea3928d305841a993e7989389b4acc3eab9012bc26fd9b28606061  formal/JacApprox8.lean
75807ed4ceeb9dc09e3147305f227a53b124afa2099c7c408b1b5c466124cf9c  formal/Journey.lean
afc20055fdac8a98d8bab869609a248f9544c0d2950037decfcd30af83197654  formal/Last.lean
c35527a5d68b31f1eb0a293acdfda383a713c749db86100c6a224015d39be626  formal/Laws.lean
8c37c4e4917f1ab794d833f9852bd0529c45a073c9d0b820801b57d98ea146e7  formal/Local8.lean
883fd877471fd423d97eb5a43ba2fd46f83236b709a69e2e488e47fbb644318f  formal/LocalCore8.lean
5cc1342a011df09370bd0109c564d4212ec0a4b809157ce70bf989c8fca900a9  formal/Marker.lean
39ed4f2528f0a10eb44bfef3c19362177322af65514d5d9c75ddf8a9956ad5b5  formal/MarkerGrowth.lean
b01bab4fe1a8f4afe1706e27077ac2253651d04818a35eaa92e2b40e6ce1a124  formal/Mask8.lean
10d38437b26f336bb9d5271924102e884ddf9a150edc3afa7d9406669048c2e3  formal/Model.lean
4d66480ec55ced6f63a11dd6440413520ffd4f89a4740251eb6c60580cd9a955  formal/Moving.lean
803a2ce7c9d902d9ded20b1ca916180a960c1990e5723d6ac588b805b60a5120  formal/NSlope8.lean
7a2b4301c36c8fbc27c58ac55d477db549affec2bd4df2b386d5243bee23f259  formal/Near26.lean
d9367d2cde52e4f916c2bfadc9a9658616e49a0b7ca4400459ad6aa33a2c7533  formal/PTrial.lean
f4dfba9e6b8fa1b66334192e10f242d90b28f7ef23c45e5430a5c94b9a7148b2  formal/Packed.lean
9a7fd5dcd6ce967013d9dda64eac9104475c4a08f5b06c71759e5f6d65e51139  formal/PackedExp.lean
84bf27ce4affdb0383e51358e0f056d61b8aa6d2baac7f7378df6a20349fcdce  formal/Packet.lean
27df37fb31765ba4741334c0e3fb05407491fa8de2e26e184be89c7bfe3513bd  formal/Physical.lean
81ad002b313b952f77aa2cc2a664bd0bec82c4a6a9cbccab0950fdd37daf1138  formal/Plan.lean
2bc016de283ffece88196d3e1ae81cde07b0a10e415fc4fa025fabb2aa028eb2  formal/Polys8.lean
02879be72ff877dad19ec5dc53ac7b9f9bfd3dc6abcdce386daa2995c7838e20  formal/Psi8.lean
1c2ddda884c2596191e61340b8e066c32d5ea26372226e7016357af7a6cfbc72  formal/Quantitative8.lean
5892dfe7f70e44378bf0fd926ca891588854a56326396e069625e5e546f596c8  formal/RateSound.lean
5c05ece24660be05019805c8dbdb83242b95dce8fce1bd65bc1ead184bf2accf  formal/Raw8A.lean
7ebfb4199d615f4b624cf655829b1a0146024f9ce123b3f339ba1d86625091c7  formal/Raw8B.lean
e9cb5f2bb0cf6ad795fdfb446edeee4108001cb79074ce7467e9b94203b71dcb  formal/Raw8C.lean
582beb9f8d0cd4eaac34f5d53e47817f2a6967b32c09a0f395ce9e43cb560eac  formal/Raw8D.lean
f2ebe8bb48683815976715bdc3b884102afa508059ef001149a5cb03b6b27b2f  formal/Raw8E.lean
feb8b36df8f3510c4fd6f6a2492dddf22f1baa13bf9122ca7adb9f74eb742091  formal/Raw8F.lean
4483b3630e9c2c0cb201b40b56863a2bd2163d5c3c54bf0d21063fd3ab453a9d  formal/Raw8G.lean
40718b3ce6c98ce013a832576349289a4e9b56f148897bebf9e004dea52e6c90  formal/Raw8H.lean
e6147e1389149091caf23a53bf073cd965c01e79f06896e4ccb0362efe51df4d  formal/Raw8I.lean
34ac986248f5eac1b1b7a6bf246745ba2167d0dbd9823ab0c66219b1a228c8ab  formal/Raw8J.lean
bacba9de3c47590e8fa535f83c558f6d31ce6fba788aeb111e774c8893fc03d7  formal/Raw8K.lean
11183956921bcfaa7357c0e20a6910fb6b5225f773dda503b6b3eca99aad0ff4  formal/Raw8L.lean
4f9a46e9d810bf1cd249411e85f56057b6f348b1cce8683489e9c27c1d768170  formal/Raw8M.lean
2e3f71ca867a65a7c45f6130dabb0fc796cdfc3603af89947a02576b94a8c8ef  formal/Raw8N.lean
aeaf31b9430aaa10c9b677d3f19c421f8187b1a98f2a7579a32d3e0f07c6e862  formal/Raw8O.lean
33f07a7d38c3b5ddcc2cc4100da72e5d4dde04ad6f13d56769bca5b07c28ee6d  formal/Raw8P.lean
80083965692cbce2dc7678bfcde9dc312fdb4faecc0f44e5af48fee1ff2f5557  formal/Reject8.lean
70a26d2e3aaa61548ea8ba341fe8e366acc10a1f45891b4d7181a4480a0430f1  formal/Residual.lean
ef0b7afcae0e11ef5cc18a763cb5165575b6b9f0ed6e5061dd7dff0eb77dd757  formal/Return26.lean
aab3a9bf4985d7c94e44c5eceb1a74e852009c22aabff6230ed0b0701c367abb  formal/Returns.lean
fe23191c68a528012410c7fda4313b1e478a029b2d80e44c5eb1c28eae018e7f  formal/Robust8.lean
3d0e29fb176846c86cf4d5952c643bc6817eb083cf83e2f82757c1cb470639a5  formal/RoundEight.lean
e71753e5a3f05c501eec9b7d403e83c47a2efb2ea4293d6830ac6b4586a4071a  formal/Rows.lean
9afd138335e819976e72643f6525cf75183b6cf8bbdef140dc92405a169ca1ab  formal/Run9A.lean
17e35fb6fb2502c6d40a74970507a4d6e1412a4578618210ea0457f193b3af52  formal/Run9B.lean
00cace0ade693bd5929778c30fa2ffc526ca2104251a8e875bcb61813b90e100  formal/Run9C.lean
ba967ac74f5c2537a8bf638a762fd5ffce18b252fd946f581176f18a48cffc32  formal/Run9D.lean
08f77675d268ae16ce7ecb4dc80a435429fd21c5bd04a4824ae7e17e76e20925  formal/Run9E.lean
a7ca207a0182fc966ece16c49f7a47ec9c8a7e72d5f3ee899440917c9c8bea93  formal/Run9F.lean
396520afe9eea32e9dc74775a5488659e98df0eee8ad14e3c506c471fd8273d9  formal/Run9G.lean
ba95b3f2ed8ea7f289848311d4aa7aee118859b2d86292f8b27259a3b785eb36  formal/Run9H.lean
960232d0478aa6c15bc27b5c4f01785a07f6d2297974578f518eccc7d5b41e44  formal/Run9I.lean
1c668162b24817c5a1d112030b8661623dc6dc0654214a1c33fa8f941a1f35a2  formal/Run9J.lean
f6b3636928f577145841ab86bdd138c7ee8f9aa2557e3222511689f297d637aa  formal/Run9K.lean
f6a9014a4ec91e839077d8c66a955921e58c7c2d02487e4c4c3f96d6dd038613  formal/Run9L.lean
9306e83ab667cb14a7891591c1ce51bb67050d3923c6c1f793c3378e13134e26  formal/Run9M.lean
2aa2e8c7a50803bf4dd4252c7cd9ab65e839691c5f6b02510d10c350686cd18c  formal/Run9N.lean
db9981eab7b964b8d60cb6f8904c501ae04b5c049a0140eea45834c39e9e08d7  formal/Run9O.lean
42bafc987fb613a9015696ab367203827f40093463772d2e67d48b05850098ca  formal/Run9P.lean
3e211bae0e88235fe843283c7c97a262d9342af18f81cd89cd56b9ea1484493c  formal/Segment.lean
2c71f7ee39a9f064534cccac098b68d0c77b419abc45a9b658538763719018ab  formal/Set9A.lean
4bef61fc8994c738d812b7f8a719546d033a02c7b7a72341d0fc456b56bfc16e  formal/Set9B.lean
7491475e2cc8ebba31a28ded86bcafca0da1f7988b7bb53d08f0bed4e9be94eb  formal/Set9C.lean
c08ecbfbd0cd0eda0ca13d0fdbe92a4728ad9042557d8e36301b514026449ef5  formal/Set9D.lean
f30c9e0567fdb2b16e44121ac210eb89860f87580b18e6bd9be1d509d8d0d56e  formal/Set9E.lean
0f0486fdee2919b08348ce49058f93cf1b2f898048230a0e583308621bf96524  formal/Set9F.lean
9929a3eadde8be7e0990a31c3fcb5440a922ad70f594043e5b8f59575b68bb3e  formal/Set9G.lean
b9bfc9f97756b15ddf0d36172dcbe89d4ccac8d7caf0081b5790bb442a48f892  formal/Set9H.lean
ba0425eb2e1524ceec2a02d17a3f7adaa6fdf0f94f05885d6d4aabbd00727d37  formal/Set9I.lean
48238d14e0a1eb8ed4b498ae4417072a1130403be1708f84a8c08937a2e4c5c7  formal/Set9J.lean
333fd38cab92110ccf57d401a13914b9639d3fbac5f3feb7c7073769d1af9146  formal/Set9K.lean
41779fcfa90570669e5310324580efba98f558484658431401251d3bfcceabd4  formal/Set9L.lean
cb1de50065b53f035091ce1dcf9ce16de0c61c8073b45d8df94975df0ab81b68  formal/Set9M.lean
9e40a0fed70ff910bebb95709c7e6c71d886da6660f2e0808406ee576a0bc72c  formal/Set9N.lean
4c581d35277da8aef32215c5948bff60c4dc503f6b42aae32768f9acdc598214  formal/Set9O.lean
4d51355c8db70a136a3c9b4e7c8492a214b06b8272f6c09bdd87eba3aaa11a71  formal/Set9P.lean
2d14f79ce21d0cbc7d74e159abc16f79c9ff287ae9cb2ebd761f210940027ffb  formal/ShootGluing.lean
5e79840d547faffe78a3462a670ef07797fd424ff8acd7d8c11cca6169b3f297  formal/Shooting.lean
5cd44ca630717f9db087fb3eeb228ff6dd7e7ff5dfddb6254a8bbe7d76179ab5  formal/Slab.lean
ee13f39ca596ff5e986442ddd1190000445b1080bdc953811ebc9044465472fd  formal/StepSigns.lean
ec98c69ec171b1af216c1c53821f78730f5740556e79c3230d83233599dd90d1  formal/Stitch.lean
b07e1422733b5a1e420b748d03b1b68705fb9c60239357de329602a4f58814f1  formal/Strip9.lean
903eaffe270f2dcfebdf0094ee5cf610b902ff1d988c08022f7ce8d96359540b  formal/StripMap8.lean
ad72bdb6f79bbd6bcb62cd45ff2e84a176ca234ab25fdd53bc154bf7223ac704  formal/TestTools.lean
b7f17d2a429a61e1cbdd14d1998fee644d033e7abc32cc3aa9915e1a09b422e6  formal/Tiles.lean
1e7fe69e69131b8aa279dbc1b43e0ef72c71af6d240f198afdf8d651703859bd  formal/TiltChart.lean
a59fd0c593804d71f92d439231d660551788b96eb87eb5c7400f89791cb92917  formal/Tilted.lean
b606be0deef69a4a660b6ee31cb4c838f723543e240b0c341d03055deec7c137  formal/Tol8.lean
740879e91b290805e791099ced2bf84cd2dbd74b91ad6de5197bce0f8263acbe  formal/Trace.lean
7cb7e43738e550f281e7e319e91004b0c5ef5dd2c744577d87b769a9f51fe3a7  formal/Transit8.lean
936044dba2c408b010d2ca496f45ad39267d239a3a6aa218cc0a50c4778d03d0  formal/Transport8.lean
4262b4d1a08a7ad1e36e37af08db74d54852db516bf0f49f744f0a1cc79a2b67  formal/Tube.lean
10e8a4705a745f8e0f43f58ce640c9ce419da93eb9851a2742b8423855fb215a  formal/Tube8.lean
c2cec97841831575514842ee568c83ef7ebffa04c9507e7ce123be7a8eb63b46  formal/Unchart.lean
a4d9d7d967269ba58a67bbbd7a9aaac5bc117e25b12dd98e792b4fd8307b3d74  formal/Vel.lean
13169c5540faf0aba661bb92674ee2f52eb6724fd636ed0f5e88afee16315113  formal/Verified.lean
cb187fa673095befe70536742120e69481bc61f07335b0df4605d2a4508cad7d  formal/Vertices.lean
92714c432c30123b72b9fec535b7ac1e12ccf4e1cc473bc5a06d0f81547e4928  formal/ViaWindows.lean
0b87bfd684cd8b743cf68c28105aa2ef193c979bab6cd4e2592b1ea92185f29a  formal/Voltage8.lean
b4da7235f0e83facfcf6fc1ce6eb4bec728ab9453d19b62b8d69526ea31466d7  formal/VoltageFace.lean
b692080ec8ea6dec1b8dc90022eab52b361373cabe1ba8e97aa7b83f1d48470d  formal/Walk.lean
07702a097c12713aa88663dd758525d98369553b0c4fdf8d9b6bf58fab34aeac  formal/Wrap8.lean
f0135cdb3a4cbdd871558bf008aaadbbd2b338418d25d0d581b0a39aa923a8e5  formal/WrapEnds8.lean
76c3bed5da3b46ff7756134dceaa1860791d5d60acdc8bd7171e0432bde9c457  num/data8.json

````

### `regenerate.py`

````python
<!-- R8 regenerate.py 2323 e23a5b7bc652fc13de886ed6f563ea0a4b9f7e6fd9bacce2c2d5b8c90299042d -->
"""Expand the deterministic proof data. No external libraries or network required."""
from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
from shutil import copyfile
import subprocess, sys

root = Path(__file__).resolve().parent
target = root/'formal'
numeric = root/'numeric'
def digest(p):
    return sha256(p.read_bytes()).hexdigest()
def run(script,*args):
    subprocess.run([sys.executable,'-I',script,*args],check=True)

def runfile(k,c):
    lines = ['import Audit','import AnTrial','import Set9'+c,'',
             'set_option maxHeartbeats 0','set_option maxRecDepth 16000','namespace HHTrial']
    for i in range(16*k,16*k+16):
        lines.extend([f'theorem audit{i} : audit p{i} = true := by decide +kernel',
                      f'theorem an{i} : anOK p{i}.y.u p{i}.e.an p{i}.r.an p{i}.D = true := by decide +kernel'])
    return '\n'.join(lines+['end HHTrial',''])

if __name__ == '__main__':
    with TemporaryDirectory() as temp:
        path = Path(temp)
        formal = path/'formal'
        run(numeric/'emit9.py',formal)
        for k,c in enumerate('ABCDEFGHIJKLMNOP'):
            (formal/f'Run9{c}.lean').write_text(runfile(k,c))
        (formal/'sharp9.json').unlink()
        num=path/'num'
        num.mkdir()
        run(root/'num/gen8.py','--write',numeric/'centers.py',num/'data8.json')
        for script in ('emit.py','jchecks.py','controls.py','chain8.py'):
            copyfile(root/script,path/script)
            run(path/script)
        hashes = {name:val for val,name in (s.split() for s in (root/'proofs.sha256').read_text().splitlines())}
        count = 0
        for f in [*formal.glob('*.lean'),num/'data8.json']:
            name = f.relative_to(path)
            if digest(f)!=hashes[str(name)]:
                raise ValueError('generated bytes differ: '+str(name))
            p = root/name
            if p.exists():
                if digest(p)!=digest(f):
                    raise ValueError('existing bytes differ: '+str(name))
            else:
                copyfile(f,p)
            count+=1
        for name,val in hashes.items():
            if digest(root/name)!=val:
                raise ValueError(name)
        print('PASS',count,'generated files and',len(hashes)-1,'total source modules checked against manifest')


````

### `source.sha256`

````text
<!-- R8 source.sha256 11673 4f825e57d86e05496b5266bb563b8cd7fcd871192807cd6b08d9351301e759a7 -->
4b5a9dab3799367d072ce573b972ce7efa142265ecc8f00e51a955d223f131ed  chain8.py
32839fdb3b2c2eb3f456b5f6b151582125062bed40184cb403ca80f570e4c130  check.py
bfb04c4dfe246031b83c1241451ee2aa73bc99107453064fcf3a490f62e3e33e  controls.py
d258efce18e870b34b3ca4f6e24dbef3f7b0472c91dde3590d5f5f6440eb9c32  emit.py
14a4d93ba94e2b5bb3a28792c3f3cd8cf2f2966166957ea51a7bd78eb714a14e  formal/AnCore.lean
19dfc8d14c7dda050ee4ae83423d3bfc41f0b5bc17af01367713e8bd8e3b7a75  formal/AnTrial.lean
a462cdcc344e5b9f851b4be3abefb92896ce906f6dc3de0d26ba84bafec55111  formal/Audit.lean
40bec1dec2b81dc81ea09cfcfe32fe4197226eaa0f6fb3f78dde42fa70f44932  formal/Base8.lean
8e0c56841ad2707fb44e070d7f59fa8ff5b2f996f96d8a5a07de408d3c98dab5  formal/Block.lean
d9e0ccdca9b1e67602ead5230c0d49ce681787321ae33cb955779dc1a21aa8d8  formal/Box.lean
b2e2cb69be864f0315b27a37d7bd8065e1098790c1042ace4e3fa99ad7b1b22c  formal/Box8.lean
63c41422a26a2432b9b00f36417442c27dd5a53f62b31104e09bf2c229ea7a3b  formal/Budget8.lean
320899f79cdfa7bde4937dbfec6955605acd9f25ecebca0c17f2601f9e04f969  formal/Certified.lean
db1add54a850354b41a2cdc8c21f95ecc8ef07e2f6125cd14de6ded6939a053d  formal/ChainExists.lean
18fa34656cc83ad5ea639c4c48672712f41f4595c77b24b02cd14c02061832a3  formal/Control8.lean
b1c65555c93f5f2a437ce63bf75019a4eee2762bbc7c5b71b351edd2e45f8b91  formal/Cover.lean
f8b39a1a88022b79543f8c32972068a6c3b14148bab03016e2fae645688de486  formal/Decays8.lean
00c3629d72357aa0f06a89f31275129e2b71845a43eba5f65702a09f5feb8b90  formal/ETrial.lean
9502f509bccc56023a8ee90ecc41d3436fdc2f1f8053f0e6814b16beda8fd57a  formal/Edges.lean
830a1a5fb70f62e6f2cdc37e4a1e8fce0ddd55f27ea5e9565d0ac5c752699e2e  formal/End8.lean
c1c560589748978b560e1ef1af188b7a5632e8620851d7961b352907161b5f20  formal/Entropy.lean
a6a2f5822c0c87079b27bf0c38841ddea56c04d8710f5c37260f0ff8af18fa10  formal/Envelope.lean
7d6276e0db5f8bf815f0a666397d8100eb104b1e88068c15b42f6c1294021b8b  formal/EnvelopeBound.lean
509ec5e8dd4d02495f9d535e6601568cb80a7140115d5c68760466acd66a19fd  formal/ErrorFace.lean
814b19f924a0addc9d8d80c365efa377e18ec1b7937cb16a3a6333600bbdcc2b  formal/Exit.lean
453d3cb6eac90d5c218909b3cc113bda884088ad25b07b0b429e9a2bce16b54e  formal/ExpStability.lean
71ffe67b67c4970eb0b887029f55863f2c24711c98a10ccf0e81980f491327ab  formal/Exponent.lean
de0bfc72eafc39c643fdaa0a4a411a89dd24d1890484ef356a173307415bba88  formal/FCheck8.lean
6897792fda53e87643f4b349d2b08dd94c56b0007f079da840387c630fa289ef  formal/Factor.lean
1de3c3c092d58990aaa61b570b48cbda272be47798970e0ef111036b60667739  formal/Field8.lean
71be336547f3d3e5acfac8593ad35b984e3289341e43714bba0e68cac0d71b48  formal/FieldDefs8.lean
fe0c5128260ca3e3770dc6e2212683c72f94a3c5a666ae58e14196b9cdeb9f3e  formal/FirstExp.lean
2cf13144290f762a862d3dce4a0f3371ec1f17ff58a116b0b0039e546ca877b5  formal/FirstVoltage.lean
86a991d0c86b00afb1d4def035cf02654d71c59cc7d119a78d4c564dae61eb14  formal/Flow.lean
e8af795946738275e224a9a00709bfebbd48bf86e0d0553bf0bd62c0dbf9244a  formal/Fraction8.lean
a991726439545bd166a6ffeb8b6332fae9475635225a45b84f3caa8d97a0f13e  formal/Gate8.lean
493ec9ece0f9d1c3128e82a55462b62d40f618d61b9ae9e1c513a62bca8ff6ae  formal/GateFace.lean
96096fd522f0bd30e262f42ad72227a366a835480a034e28a45f5a49eb275d23  formal/Geometry.lean
7aa873d81e4817bb437118508e21fc8d6834b261034a51fb3374046735d2b509  formal/Geometry26.lean
06d6734b22459d4765647e88b70f51215953a3710db3a787ec893ccf6de5bc68  formal/Global.lean
e6360f19dc4364ee3bc26596c6750637b03fc3af1aedaaa219602949b0eab39f  formal/Gluing.lean
a571dcd1b3d92631f8f6acd19b815a1137b45163ac2871d69c0ec8c181a1d31b  formal/GramTilt.lean
06041bfdf297257fdb785b404c86d8a2ddd15f398b7684c378ee1edad9f1b524  formal/GramTrack.lean
fa9513808f6d8845c60f308e22337d80e5ecf0970e27c74ac28052e03de42b3f  formal/Gramian.lean
50867c03af03b45e78b959303dfa80ea52287dbb2a352869caf2a0539632edd0  formal/GraphEntropy.lean
a2469bcade8ab48c00b582890781d5b089412edccfa14603a2101d62d325b44e  formal/Growth.lean
3ce3f6162ee97dfb036951abe6d59f07b87c79e750fc75a52a135ad0cf404e70  formal/HHField.lean
a1f6a850aab822f9df3379cd36df9c876245384ec8101818029adcb09cf10c37  formal/HHIntegral.lean
51c47791cc427a3fdcfd3e74cf67ea3922472fdeddb80e33a3a5bf0e8845a123  formal/HHLink.lean
41a0b825b839ba4fe855a4877c14d883ef4abe3038bb6bea05c0116cc618dfb6  formal/HHRates.lean
773068868965270131ee76d23465237b59bc5cdecfa459d99e73839b556c57fb  formal/HHResidual.lean
a03fee48db6d07c0c77278e6a7cfd9f44c4fb5334e870e6f7f62e5015e9949d8  formal/Hit.lean
fa8a9d2fa614641a2bc314de1d815d1dc36a8af33200416e26e300d6fbae6d98  formal/Hit8.lean
2c1e087b188edaadb194cec4c7330e8558b56a2bfeb5c913e729581bcda45cf5  formal/HitArc8.lean
8699f13612cc279d465bf267d629b0efa6e1a3d20d998a1d1ae6fe2abc53f74e  formal/HitInput8.lean
30aa7a82487364b26bbf75fe15dfad61fc18c298f757a468f7d290711f26c076  formal/HitRows8.lean
ede1232cff6facc2b372fb19feab3d1bdca563dc8fb049ec1151871912e0f6d0  formal/HitTrial8.lean
7ef0c89d0fa06ee2bc82c17cd8070142f2b9eac00c7ca76b8828e4724ccd48df  formal/Horner.lean
99047ead739ce58b22b596d25ddaa7490c9a634f01410ee311071b5fc0bf3827  formal/InitExp.lean
edc03b4abfd500747af9e0f03c429ca39f0952e61ff633813e3e882bd8640eea  formal/Input.lean
9bd8d81339bf83ee9e683a0f604399c6707e54a936fadd7d6a23b97f35165831  formal/Interior.lean
0943f1d8151c0af64aa1c09bbef43ae0ccb631cb46c14222fd1f1d095af572ad  formal/Invariant.lean
bbc73a7e226a53454db41054ea92919cf47f15bc046f22a45190085c8108f69e  formal/JBound8.lean
c32faa27a8b63cf8966a0efae909441f7c31ea7bb4e265457c2676754c762368  formal/JCode8.lean
59737fca7237695958e610ad44e49f5192a0bcbf6ed63586aacdb64a6786756c  formal/JTrial8.lean
0f8a893c92d942db381f2a9dec5a4c40a603e738f68214d9398329bc43196623  formal/JValue8.lean
55da75466aea3928d305841a993e7989389b4acc3eab9012bc26fd9b28606061  formal/JacApprox8.lean
75807ed4ceeb9dc09e3147305f227a53b124afa2099c7c408b1b5c466124cf9c  formal/Journey.lean
afc20055fdac8a98d8bab869609a248f9544c0d2950037decfcd30af83197654  formal/Last.lean
c35527a5d68b31f1eb0a293acdfda383a713c749db86100c6a224015d39be626  formal/Laws.lean
8c37c4e4917f1ab794d833f9852bd0529c45a073c9d0b820801b57d98ea146e7  formal/Local8.lean
883fd877471fd423d97eb5a43ba2fd46f83236b709a69e2e488e47fbb644318f  formal/LocalCore8.lean
5cc1342a011df09370bd0109c564d4212ec0a4b809157ce70bf989c8fca900a9  formal/Marker.lean
39ed4f2528f0a10eb44bfef3c19362177322af65514d5d9c75ddf8a9956ad5b5  formal/MarkerGrowth.lean
b01bab4fe1a8f4afe1706e27077ac2253651d04818a35eaa92e2b40e6ce1a124  formal/Mask8.lean
10d38437b26f336bb9d5271924102e884ddf9a150edc3afa7d9406669048c2e3  formal/Model.lean
4d66480ec55ced6f63a11dd6440413520ffd4f89a4740251eb6c60580cd9a955  formal/Moving.lean
803a2ce7c9d902d9ded20b1ca916180a960c1990e5723d6ac588b805b60a5120  formal/NSlope8.lean
7a2b4301c36c8fbc27c58ac55d477db549affec2bd4df2b386d5243bee23f259  formal/Near26.lean
d9367d2cde52e4f916c2bfadc9a9658616e49a0b7ca4400459ad6aa33a2c7533  formal/PTrial.lean
f4dfba9e6b8fa1b66334192e10f242d90b28f7ef23c45e5430a5c94b9a7148b2  formal/Packed.lean
9a7fd5dcd6ce967013d9dda64eac9104475c4a08f5b06c71759e5f6d65e51139  formal/PackedExp.lean
84bf27ce4affdb0383e51358e0f056d61b8aa6d2baac7f7378df6a20349fcdce  formal/Packet.lean
27df37fb31765ba4741334c0e3fb05407491fa8de2e26e184be89c7bfe3513bd  formal/Physical.lean
81ad002b313b952f77aa2cc2a664bd0bec82c4a6a9cbccab0950fdd37daf1138  formal/Plan.lean
2bc016de283ffece88196d3e1ae81cde07b0a10e415fc4fa025fabb2aa028eb2  formal/Polys8.lean
02879be72ff877dad19ec5dc53ac7b9f9bfd3dc6abcdce386daa2995c7838e20  formal/Psi8.lean
1c2ddda884c2596191e61340b8e066c32d5ea26372226e7016357af7a6cfbc72  formal/Quantitative8.lean
5892dfe7f70e44378bf0fd926ca891588854a56326396e069625e5e546f596c8  formal/RateSound.lean
80083965692cbce2dc7678bfcde9dc312fdb4faecc0f44e5af48fee1ff2f5557  formal/Reject8.lean
70a26d2e3aaa61548ea8ba341fe8e366acc10a1f45891b4d7181a4480a0430f1  formal/Residual.lean
ef0b7afcae0e11ef5cc18a763cb5165575b6b9f0ed6e5061dd7dff0eb77dd757  formal/Return26.lean
aab3a9bf4985d7c94e44c5eceb1a74e852009c22aabff6230ed0b0701c367abb  formal/Returns.lean
fe23191c68a528012410c7fda4313b1e478a029b2d80e44c5eb1c28eae018e7f  formal/Robust8.lean
3d0e29fb176846c86cf4d5952c643bc6817eb083cf83e2f82757c1cb470639a5  formal/RoundEight.lean
e71753e5a3f05c501eec9b7d403e83c47a2efb2ea4293d6830ac6b4586a4071a  formal/Rows.lean
3e211bae0e88235fe843283c7c97a262d9342af18f81cd89cd56b9ea1484493c  formal/Segment.lean
2d14f79ce21d0cbc7d74e159abc16f79c9ff287ae9cb2ebd761f210940027ffb  formal/ShootGluing.lean
5e79840d547faffe78a3462a670ef07797fd424ff8acd7d8c11cca6169b3f297  formal/Shooting.lean
5cd44ca630717f9db087fb3eeb228ff6dd7e7ff5dfddb6254a8bbe7d76179ab5  formal/Slab.lean
ee13f39ca596ff5e986442ddd1190000445b1080bdc953811ebc9044465472fd  formal/StepSigns.lean
ec98c69ec171b1af216c1c53821f78730f5740556e79c3230d83233599dd90d1  formal/Stitch.lean
903eaffe270f2dcfebdf0094ee5cf610b902ff1d988c08022f7ce8d96359540b  formal/StripMap8.lean
ad72bdb6f79bbd6bcb62cd45ff2e84a176ca234ab25fdd53bc154bf7223ac704  formal/TestTools.lean
b7f17d2a429a61e1cbdd14d1998fee644d033e7abc32cc3aa9915e1a09b422e6  formal/Tiles.lean
1e7fe69e69131b8aa279dbc1b43e0ef72c71af6d240f198afdf8d651703859bd  formal/TiltChart.lean
a59fd0c593804d71f92d439231d660551788b96eb87eb5c7400f89791cb92917  formal/Tilted.lean
b606be0deef69a4a660b6ee31cb4c838f723543e240b0c341d03055deec7c137  formal/Tol8.lean
740879e91b290805e791099ced2bf84cd2dbd74b91ad6de5197bce0f8263acbe  formal/Trace.lean
7cb7e43738e550f281e7e319e91004b0c5ef5dd2c744577d87b769a9f51fe3a7  formal/Transit8.lean
936044dba2c408b010d2ca496f45ad39267d239a3a6aa218cc0a50c4778d03d0  formal/Transport8.lean
4262b4d1a08a7ad1e36e37af08db74d54852db516bf0f49f744f0a1cc79a2b67  formal/Tube.lean
10e8a4705a745f8e0f43f58ce640c9ce419da93eb9851a2742b8423855fb215a  formal/Tube8.lean
c2cec97841831575514842ee568c83ef7ebffa04c9507e7ce123be7a8eb63b46  formal/Unchart.lean
a4d9d7d967269ba58a67bbbd7a9aaac5bc117e25b12dd98e792b4fd8307b3d74  formal/Vel.lean
13169c5540faf0aba661bb92674ee2f52eb6724fd636ed0f5e88afee16315113  formal/Verified.lean
cb187fa673095befe70536742120e69481bc61f07335b0df4605d2a4508cad7d  formal/Vertices.lean
92714c432c30123b72b9fec535b7ac1e12ccf4e1cc473bc5a06d0f81547e4928  formal/ViaWindows.lean
0b87bfd684cd8b743cf68c28105aa2ef193c979bab6cd4e2592b1ea92185f29a  formal/Voltage8.lean
b4da7235f0e83facfcf6fc1ce6eb4bec728ab9453d19b62b8d69526ea31466d7  formal/VoltageFace.lean
b692080ec8ea6dec1b8dc90022eab52b361373cabe1ba8e97aa7b83f1d48470d  formal/Walk.lean
07702a097c12713aa88663dd758525d98369553b0c4fdf8d9b6bf58fab34aeac  formal/Wrap8.lean
f0135cdb3a4cbdd871558bf008aaadbbd2b338418d25d0d581b0a39aa923a8e5  formal/WrapEnds8.lean
e557ebae80939420484e19f5aaeba7860b3a1d2a280c08d084f6d4be5dae5870  full/NOTICE.txt
e2306b6dd309234e4cd485d19a838a53f48b450438bef1d13ac3cd62ea0ce463  hit/audit8.log
3bccef935d37b98112e937933b272a2077176c246dc8e390e4c335e39d459e65  hit/audit8.py
ffe9e225d0f66fb6d032636981df76c75d5d59c13f93695ad3d30536e158050f  imports.txt
fee3a14e18a3aff7421f6878dd6ad5ea877a09a8f93e004482ca9d4099a93a97  jchecks.py
ee0a21a9876a6f9f903a3cec4b19aa67fe0ea0b97e92ca27a005a2d760cca972  num/checkj.log
43aecd555f552de6cf15e3876d7d1146f74930111976892652c5c062a680030b  num/checkj.py
06dc921d541d3f105aa68a537b4263ec2b0fb8337995f300eea546fb0e6532c6  num/gen8.py
19751a83cd0d4b8784e0a56374b647f833e4d9b7f2d393ae5ea3d7e319320566  num/wrap8.py
61ec410004dfb21ac83a510c4ec8f763aa1835c59e3b0baf49b2342657c21132  numeric/centers.py
34fdb7af225ec4bb310483000d56a071a92e613169480a8dd446ae958b986488  numeric/emit9.py
e3769186c94e5dfd06381295dd1fcfaa8f9b3ad06bb2c6832b0b34d1f1e62574  prior.txt
c531fa461ba5603dcb28f0e6bc6263aa2898cbe5c4a3f467d7d809ff3f55a869  proofs.sha256
e23a5b7bc652fc13de886ed6f563ea0a4b9f7e6fd9bacce2c2d5b8c90299042d  regenerate.py

````
