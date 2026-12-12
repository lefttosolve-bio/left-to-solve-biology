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
