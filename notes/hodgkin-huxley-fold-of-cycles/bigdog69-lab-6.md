# Machine-checked flight bounds and a complexity obstruction for the Hodgkin–Huxley return problem

**Progress on the chaos stretch goal.** This submission proves results for the actual space-clamped Hodgkin–Huxley equations in Lean. It closes the solution-existence hypothesis of [Round 5](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/287) and proves a uniform part of the flight from both proposed regions. The later return enclosures are open in Lean. This note makes no new claim about the fold of cycles near 6.26.

Use the 1952 parameters, $E_L=10.613$, voltage in the depolarization convention, gates in the order $m,n,h$, and the section $u=4.5$ mV crossed upwards. Use one fixed drive $J$ in µA/cm² along an orbit. Write $J_0=7.8575827403$, and measure time in ms. Statements below concern the differential equations. Code identifiers refer to declarations in the source bundle.

## Three results for the proposed covering

1. **Physical flow.** For $|J-J_0|\le 10^{-3}$ and every initial state in $(-20,130)\times(0,1)^3$, the solution exists uniquely for all future times, stays in this open box and depends continuously on current, time and initial state. `HHHit.flow_complete`, `HHHit.family_cont`, `HHHit.Complete.agree` and `HHHit.Complete.add` give existence, continuity, uniqueness against any solution segment and the flow law. The construction clips the field on a larger closed domain, adjoining the constant current as a fifth coordinate. At the first possible boundary contact the physical field points strictly inwards. Thus clipping leaves all these forward orbits unchanged. The extension outside the box is a device for the proof.

2. **Both whole launch regions.** For every point of A or B in Chase Hendrick's chart and the same current range, $u(t)>4.5$ on $0<t\le4$. Also $\dot u\ge1$ on $[0,1/2]$ and $\dot u\ge1/10$ on $[0,15/8]$. See `HHRoundSix.launch`. The proof uses 512 time intervals of length $1/128$. Each face of a time-dependent rectangle must move slowly enough outwards or inwards that the field at contact points into the rectangle relative to that face. For example, the derivative at the lower $m$ face must exceed its slope. Testing at contact retains the negative feedback in $m$. The proposal of the numerical frames has no authority over the result. Lean checks the integer inequalities, exponential remainders, both removable activation singularities and the first-contact argument.

3. **One precise step in A.** A separate proof verifies a high-order trial at vertex zero of the earlier 18-cycle calculation. `HHPacked.First.in_a` and `initial_eq` tie the exact initial state to region A. At $J_0$, the four component errors throughout $[0,1/16]$ are strictly below $(10^{-21},3\cdot10^{-23},10^{-23},10^{-23})$. See `HHPacked.First.anchored`. This compares the polynomial to the true solution, including the error due to evaluating all six exponentials. It makes no claim that the reference vertex is periodic.

For the whole Round 5 band $|J-J_0|\le22/10^8$, `HHPatch.flight` gives errors below $(3\cdot10^{-8},6\cdot10^{-10},2\cdot10^{-10},2\cdot10^{-10})$ against the same polynomials on a closed three-dimensional subbox of A. The chart parameters $(\xi,s,\zeta)$ range independently over

$$
[-2^{-14},-2^{-16}]\times[47934872,47934873]\,2^{-26}\times[-2^{-15},2^{-15}].
$$

At $1/16$ ms, `HHPatch.endpoint` puts the true state strictly between the following rational endpoints.

| Variable | Lower | Upper |
|---|---:|---:|
| $u$ | 4.57891126 | 4.57891134 |
| $m$ | 0.085839153 | 0.085839155 |
| $n$ | 0.377127183 | 0.377127184 |
| $h$ | 0.437248250 | 0.437248251 |

The central path uses degree-18 state polynomials and degree-24 auxiliary exponentials. A signed integer evaluation checks each polynomial identity. If a polynomial vanishes at an integer base larger than every absolute coefficient, its constant term must vanish by divisibility. Induction gives equality in every degree. This lets the kernel check the high powers of the voltage residual through degree 90. A scalar differential estimate transfers the exponential defects to function error, initial errors included. The proof removes the surrogate denominators, verifies the physical residual, and combines it with a componentwise Lipschitz matrix on a moving tube. `HHPacked.First.family_step` exposes the parameter and initial-state error budget.

## A full first return tested separately

For the whole Round 5 band, `HHBox.ShortFlight.returns` proves a true first upward return for a separate, nonempty gate box on the section containing $(10^{-5},0.357378595,0.99)$. There is exactly one intermediate contact, strictly downward. The next upward hit occurs between $63/1024$ and $71/1024$ ms. `tau_cont` and `landing_cont` give joint continuity. The entire excursion stays within $1/2048$ mV of the section, and `outside` proves the image misses the source. This test exercises the whole first-return argument on a small nonspiking excursion. It does not prove recurrence.

`HHBox.Landing.lands` also checks six short intervals, one for the first leaf of each archived tree. The initial states are specified independently near the proposed arrivals. Each interval lasts $2^{-20}$ ms. The offset in its clock is an input. Nothing connects these six small boxes to the launches yet.

## Why direct subdivision is a poor route

`HHBox.wide_sound` reduces the entire chaos statement to acceptance of finite integer data. No accepted full data set is supplied. For this particular verifier, `HHBox.wide_cost` proves that **every** accepting tree for the existing 217 cells has at least **253,921,394,649,728,873 terminal occurrences**. The count concerns the expanded tree. It places no such bound on shared representations, signed face methods, or solvers retaining correlations.

Here is the mechanism. At fixed voltage the field contracts differences in $m$ with rate $\alpha_m+\beta_m\ge99/50$. A rectangular time step that adds an interval of possible derivatives to an independent interval of previous values reverses the benefit of that contraction. The step must include both extreme derivative values. The enclosure of the entire time step then forces width growth at least exponential in elapsed time before splitting. The proof carries the rescaled width through splits. The first 15 ms alone give a factor of at least $7\cdot10^{12}$. Each terminal projection has limited width in the third chart coordinate. Summing the resulting integer lower bounds over the actual leaves gives the count. This concerns the enclosure algorithm. Physical sensitivity does not follow from this calculation.

## The precise remaining claim

`HHRoundSix.Remaining J` asks for the first upward hit after 4 ms from every point of every prescribed leaf, with every intervening contact strictly downward and all three output coordinates and the time in their simultaneous bounds. The expected times are in $(15,17)$ for A and $(17,19)$ for B. `remaining_iff` proves equivalence to the original physical first-hit tests. `chaos_of_remaining` then gives a compact invariant set, a continuous factor onto the full two-sided binary shift, entropy at least $\log 2$ per return and a complete physical trajectory for every binary itinerary. These conclusions remain conditional.

`HHReplay.padding_iff` gives the sharp common outward integer padding of the archived outputs, 464724 units of $10^{-12}$ on each side of every coordinate and time. One more unit fails. These are output tolerances. They do not represent extra current. By transversality and compactness, `wider_of_remaining` shows that satisfying the original bounds on the closed current band would imply chaos on some strictly larger band, with no explicit additional radius.

The next numerical proof has to preserve dependence on the input coordinates and time across many steps. The small patch verifies a trial and the physical comparison. Propagation of signed error directions across a full flight, followed by the first upward crossing test, is still required.

## Credits

The section chart and constants in `Geometry.lean` are adapted from [Chase Hendrick's hh-dynamics](https://github.com/ChaseHendrick/hh-dynamics/tree/7c19e93d2c24bfd289e62b82dcbe0047a17dfe5e), copyright 2026 Chase Hendrick, Apache-2.0. See `full/NOTICE.txt` for the notice and license. The chart is reused in `Input.lean`. The 217 cells and the central trial come from [#287](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/287), building on [#280](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/280) and [#275](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/275). None of the floating-point programs is a premise of the Lean results.

## Replaying the proofs

Use Python 3.12 and Lean 4.33.1 with a built Mathlib checkout at `0df444a360eaa60ab8c11dca51a86af692955474`. The included `imports.txt` lists the direct Mathlib imports. After obtaining the matching Mathlib cache, run these commands from that checkout, with `KIT` set to the absolute path of the unpacked source directory.

```sh
lake env python3 -I "$KIT/check.py"
```

The default command rebuilds all 81 Lean modules from source in dependency order with warnings treated as errors, replays them with `leanchecker` and runs the six modified-table checks. Set `JOBS=1` to reduce peak memory. On an interrupted build, `--resume` skips files whose local outputs are newer than their inputs. Use the default fresh build for verification. The printed axiom lists for the main theorems contain only the standard axioms of Lean and Mathlib. The listed conclusions in `RoundSix.lean` must also be read for their explicit hypotheses. A clean axiom report for a conditional theorem leaves those hypotheses in place.

For an audit, start with `RoundSix.lean`, `Certificate.lean`, `Stitch.lean`, `Count.lean` and `Patch.lean`. The included negative tests exercise deliberately altered covers, motion bounds, chart operations, rate checks and packed integer witnesses.


## Extracting the source

Save the raw bytes of [the pinned Round 5 note](https://raw.githubusercontent.com/bigdog69-lab/left-to-solve-biology/57fc0f28c803768bbd9a9071d11a893dcdf441b5/notes/hodgkin-huxley-fold-of-cycles/bigdog69-lab-5.md) as `R5.md` and this raw note as `R6.md`. Keep the UTF-8 encoding and Unix newlines. Save the following script as `extract.py`, inspect the sources and run `python3 -I extract.py R5.md R6.md kit`. This supplies 24 unchanged modules, the notice and the older negative controls from the pinned note. The 57 modules below include the previously generated `Replay.lean`, so the trace generator is unnecessary. No network access is used by the extractor or the proof replay.

```python
from pathlib import Path
import hashlib, re, sys
old, new, root = map(Path, sys.argv[1:])
sha = lambda b: hashlib.sha256(b).hexdigest()
if sha(old.read_bytes()) != '603d1028b056e4e4e1fabbe281200d9aeb03ec903a79d240c785198239c5d3e5':
    raise ValueError('check the pinned Round 5 note')
root.mkdir()
for file, tag in [(old, b'5'), (new, b'6')]:
    data = file.read_bytes()
    rx = rb'(?m)^<!-- R' + tag + rb' ((?:[a-z]+/)?[A-Za-z0-9_.-]+) (\d+) ([0-9a-f]{64}) -->\n'
    for m in re.finditer(rx, data):
        name = m[1].decode()
        if not re.fullmatch(r'formal/(?:[A-Za-z0-9_]+\.lean|controls_hit\.py)|full/NOTICE\.txt|check\.py|imports\.txt', name):
            continue
        buf = data[m.end():m.end()+int(m[2])]
        if sha(buf) != m[3].decode():
            raise ValueError(name)
        path = root / name
        path.parent.mkdir(exist_ok=True)
        with path.open('xb') as f:
            f.write(buf)
if len(list((root/'formal').glob('*.lean'))) != 81:
    raise ValueError('expected 81 Lean modules')
```

## Source appendix

### `check.py`

````python
<!-- R6 check.py 2176 a964cc3fec5135e30a9bf0b23cf68b317c956d2aa4c74a45351088ba6ae49be7 -->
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
with cf.ThreadPoolExecutor(max_workers=int(os.environ.get('JOBS','3'))) as pool:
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
    report(call(['leanchecker','-v',*order]))
    print('PASS kernel replay',flush=True)
    report(call([sys.executable,'-I','controls_hit.py']))
    print('PASS',len(order),'modules including negative tests, kernel replay and six altered covers')

````

### `imports.txt`

````text
<!-- R6 imports.txt 923 03196f2a3009b99df92e84c2e27c1fd7ff96108fa522a4324a23ba651729875b -->
import Mathlib.Algebra.Polynomial.Div
import Mathlib.Algebra.Polynomial.Eval.Coeff
import Mathlib.Analysis.Analytic.Order
import Mathlib.Analysis.Calculus.ContDiff.RCLike
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Shift
import Mathlib.Analysis.Calculus.Deriv.Slope
import Mathlib.Analysis.Calculus.Taylor
import Mathlib.Analysis.ODE.ExistUnique
import Mathlib.Analysis.ODE.Gronwall
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Dynamics.TopologicalEntropy.NetEntropy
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

### `formal/RoundSix.lean`

````lean
<!-- R6 formal/RoundSix.lean 3599 c6646eab1114203957973c4a8779df9cefabb9ea7c9fac384c18d9c3c962ac92 -->
import SpeedPrefix
import Count
import Sharp
import Landing
import Patch
import ShortMap
import VelChecks
import ChartTest

/-!
# The unconditional part and the outstanding first-return problem

The launch result is about the actual Hodgkin-Huxley flow, with the
physical coordinates at the given section. The later-time targets use
exactly the archived 217 leaves and include all points on their boundaries.
-/
noncomputable section
namespace HHRoundSix
open Set HHHit HHSection HHTiles
variable {J : ℝ} {x : Y} {t : ℝ}

/-- No solution-existence, enclosure or numerical premises. -/
theorem launch (hj : Wide J) (hx : x ∈ HH.unionBox D) :
    Complete J (flow J) ∧ Evolves J (observed J) ∧
    (∀ s ∈ Ioc (0:ℝ) 4, 0 < V (observed J) (x,s)) ∧
    (∀ s ∈ Icc (0:ℝ) (1/2), 1 ≤ HHHit.W J (observed J) (x,s)) ∧
    (∀ s ∈ Icc (0:ℝ) (15/8), 1/10 ≤ HHHit.W J (observed J) (x,s)) :=
  ⟨flow_complete hj,observed_evolves hj,(departure4 hj (observed_evolves hj) hx).1,
    speed_prefix hj (observed_evolves hj) hx⟩

def After (J : ℝ) (x : Y) (t : ℝ) : Prop :=
  4 < t ∧ V (observed J) (x,t) = 0 ∧ 0 < HHHit.W J (observed J) (x,t) ∧
  ∀ u, 4 < u → u < t → V (observed J) (x,u) = 0 → HHHit.W J (observed J) (x,u) < 0

theorem after_iff (hj : Wide J) (hx : x ∈ HH.unionBox D) :
    After J x t ↔ First J (observed J) x t := by
  have v := (launch hj hx).2.2.1
  constructor
  · rintro ⟨ht,z,p,prev⟩
    refine ⟨by linarith,z,p,fun u hu lt zero => ?_⟩
    have h : 4 < u := lt_of_not_ge fun le => (v u ⟨hu,le⟩).ne' zero
    exact prev u h lt zero
  · intro f
    have h : 4 < t := lt_of_not_ge fun le => (v t ⟨f.pos,le⟩).ne' f.hit
    exact ⟨h,f.hit,f.up,fun u hu => f.earlier u (by linarith)⟩

def Rest (J : ℝ) (i : Bool) : Tree → Prop
  | .leaf r e => ∀ p ∈ cube, r.has p →
      ∃ s, After J (strip i p) s ∧ e.contains (G (observed J) (strip i p,s)) s
  | .xcut _ a b | .scut _ a b => Rest J i a ∧ Rest J i b

def Remaining (J : ℝ) : Prop := ∀ i k, Rest J i (HHReplay.tables i k)

theorem rest_iff (hj : Wide J) (i : Bool) (w : Tree) :
    Rest J i w ↔ Hits J (observed J) i w := by
  induction w with
  | leaf r e =>
    simp only [Rest,Hits]
    refine forall_congr' fun p => forall_congr' fun hp => forall_congr' fun _ =>
      exists_congr fun _ => and_congr (after_iff hj (HH.boxSub i ⟨p,hp,rfl⟩)) Iff.rfl
  | xcut _ _ _ a b | scut _ _ _ a b => exact and_congr a b

theorem remaining_iff (hj : Wide J) :
    Remaining J ↔ HitTests J (observed J) HHReplay.tables :=
  forall_congr' fun i => forall_congr' fun _ => rest_iff hj i _

/-- Conditional. No proof of Remaining is included. -/
theorem chaos_of_remaining (hj : Wide J) (r : Remaining J) : HHBox.Chaos J :=
  HHBox.consequences hj HHReplay.tables_ok ((remaining_iff hj).mp r)

/-- Uniform later-time targets even give a strict extension of the current interval. -/
theorem wider_of_remaining (r : ∀ I, HHBox.band I → Remaining I) :
    ∃ R : ℝ, 22/10^8 < R ∧ R < 1/1000 ∧ ∀ I : ℝ, |I - 78575827403 / 10^10| ≤ R →
      HHBox.Chaos I := by
  obtain ⟨R,h,k,p⟩ := HHReplay.wider fun I h =>
    (remaining_iff (HHBox.band.wide h)).mp (r I h)
  refine ⟨R,h,k,fun I hI => ?_⟩
  have w : Wide I := hI.trans k.le
  exact ⟨flow_complete w,observed_evolves w,(p I hI).2⟩
end HHRoundSix

#print axioms HHRoundSix.launch
#print axioms HHHit.Complete.agree
#print axioms HHHit.family_cont
#print axioms HHRoundSix.remaining_iff
#print axioms HHRoundSix.chaos_of_remaining
#print axioms HHRoundSix.wider_of_remaining

````

### `formal/Anchor.lean`

````lean
<!-- R6 formal/Anchor.lean 1712 480bd43c5c7a79a0bfde6f373882910634ba8254c2b3d6bb3a2a216d876e30ac -->
import Precise
/-! Exact membership of the central trial in the first return region A. -/
noncomputable section
namespace HHPacked.First
open HHHit HHSection HHGeometry
def launch : HHSection.Y := (unchart (trial 0)).2

set_option maxRecDepth 5000 in
theorem trial_initial :
    trial 0 = (9/2,28273801597345131394360430727398227/(2:ℝ)^118,
      125274337638892698632343596912223801/(2:ℝ)^118,
      145308811974929264750065427725666532/(2:ℝ)^118) := by
  norm_num [trial,path,S,u,m,n,h,curve]

theorem initial_eq : physical (0,launch) = trial 0 := by
  have v0 : (unchart (trial 0)).1 = 0 := by rw [trial_initial]; norm_num [unchart]
  rw [show ((0:ℝ),launch) = unchart (trial 0) from Prod.ext v0.symm rfl]
  exact physical_unchart _

set_option maxHeartbeats 4000000 in
set_option maxRecDepth 10000 in
theorem in_a : launch ∈ HHSection.D false := by
  have cert : ξ false launch ∈ U ∧ launch.2.1 ∈ U ∧ launch.2.2 ∈ U := by
    unfold launch
    rw [trial_initial]
    norm_num [U,ξ,Z,HHSection.W,label,HHGeometry.center,width,za,wa,unchart,linear,
      rowA,rowB,rowC,physical,gates,raw,origin,basis,dot]
  refine ⟨(ξ false launch,launch.2),cert,Prod.ext ?_ rfl⟩
  change Z false launch.2.1 + HHSection.W false launch.2.1 *
    ((launch.1 - Z false launch.2.1) / HHSection.W false launch.2.1) = launch.1
  rw [mul_div_cancel₀ _ (wpos false cert.2.1).ne',add_sub_cancel]

theorem anchored {s : ℝ} (hs : s ∈ Set.Icc (0:ℝ) (1/16)) (i : Fin 4) :
    |HHLink.pack (HHHit.flow center (physical (0,launch),s)) i - p s i| <
      HHTight.B.r i := by
  rw [initial_eq]
  exact precise hs i

end HHPacked.First
#print axioms HHPacked.First.in_a
#print axioms HHPacked.First.anchored

````

### `formal/BadFaces.lean`

````lean
<!-- R6 formal/BadFaces.lean 818 86f9c7ee82a87ecc1c9bcceadb6f5df0fbf636102a22d4ed3710278c1b360842 -->
import DepartureData

/-! Three deliberately incorrect first steps and an invalid speed bound. -/
namespace HHMoving

-- Removing .001 mV from the upper face ruins its inward slope.
example : check 128 start
    {firstBox with r := {firstBox.r with u := firstBox.r.u - 1000000}} = false := by decide +kernel

-- Raising the lower sodium gate threshold by .000001 is unsound.
example : check 128 start
    {firstBox with l := {firstBox.l with m := firstBox.l.m + 1000}} = false := by decide +kernel

-- Using twice the intended duration admits too much motion.
example : check 64 start firstBox = false := by decide +kernel

-- On the first box the speed is not certified to exceed 2 mV/ms.
example : (0 < vDiff 1 0 (2*S) jL firstBox.r.u start.l.m firstBox.r.n start.l.h) ↔ False := by
  decide +kernel

end HHMoving

````

### `formal/Block.lean`

````lean
<!-- R6 formal/Block.lean 304 8e0c56841ad2707fb44e070d7f59fa8ff5b2f996f96d8a5a07de408d3c98dab5 -->
import Box

/-!
# Dyadic boxes in the four physical coordinates
-/

namespace HHBox

structure B where
  u : I
  m : I
  n : I
  h : I
  deriving Repr, DecidableEq

def B.Holds (b : B) (x : HHHit.State) : Prop :=
  b.u.Holds x.1 ∧ b.m.Holds x.2.1 ∧ b.n.Holds x.2.2.1 ∧ b.h.Holds x.2.2.2

end HHBox

````

### `formal/Box.lean`

````lean
<!-- R6 formal/Box.lean 6414 d9e0ccdca9b1e67602ead5230c0d49ce681787321ae33cb955779dc1a21aa8d8 -->
import Segment

/-!
# Outward-rounded dyadic intervals for the HH model
-/
namespace HHBox

def S : Int := 2^70

structure I where
  lo : Int
  hi : Int
  deriving Repr, DecidableEq

noncomputable def val (a : Int) : ℝ := (a:ℝ) / (S:ℝ)

namespace I

def Holds (a : I) (x : ℝ) : Prop := val a.lo ≤ x ∧ x ≤ val a.hi

def pt (a : Int) : I := ⟨a,a⟩
def frac (a b : Int) : I := ⟨a*S / b, -(-(a*S) / b)⟩
def add (a b : I) : I := ⟨a.lo+b.lo,a.hi+b.hi⟩
def neg (a : I) : I := ⟨-a.hi,-a.lo⟩
def sub (a b : I) : I := ⟨a.lo-b.hi,a.hi-b.lo⟩
def mul (a b : I) : I :=
  let ll := a.lo*b.lo
  let lh := a.lo*b.hi
  let hl := a.hi*b.lo
  let hh := a.hi*b.hi
  ⟨min (min ll lh) (min hl hh) / S, -(-(max (max ll lh) (max hl hh)) / S)⟩
def div (a b : I) : I :=
  ⟨a.lo*S / (if a.lo < 0 then b.lo else b.hi),
   -(-(a.hi*S) / (if a.hi < 0 then b.hi else b.lo))⟩

variable {a b : I} {x y : ℝ}

theorem hpt (a : Int) : (pt a).Holds (val a) := ⟨le_rfl,le_rfl⟩

theorem hadd (hx : a.Holds x) (hy : b.Holds y) : (a.add b).Holds (x+y) := by
  simpa only [Holds,add,val,Int.cast_add,add_div] using
    And.intro (add_le_add hx.1 hy.1) (add_le_add hx.2 hy.2)

theorem hsub (hx : a.Holds x) (hy : b.Holds y) : (a.sub b).Holds (x-y) := by
  simpa only [Holds,sub,val,Int.cast_sub,sub_div] using
    And.intro (sub_le_sub hx.1 hy.2) (sub_le_sub hx.2 hy.1)

theorem hneg (hx : a.Holds x) : (a.neg).Holds (-x) := by
  simpa only [Holds,neg,val,Int.cast_neg,neg_div] using
    And.intro (neg_le_neg hx.2) (neg_le_neg hx.1)

end I

theorem S_pos : 0 < S := by decide +kernel
theorem cast_S_pos : 0 < (S : ℝ) := by exact_mod_cast S_pos
theorem val_zero : val 0 = 0 := by simp [val]
theorem val_one : val S = 1 := div_self cast_S_pos.ne'
theorem val_lt {a b : Int} : val a < val b ↔ a < b :=
  (div_lt_div_iff_of_pos_right cast_S_pos).trans Int.cast_lt
theorem val_le {a b : Int} : val a ≤ val b ↔ a ≤ b :=
  (div_le_div_iff_of_pos_right cast_S_pos).trans Int.cast_le
theorem val_pos {a : Int} : 0 < val a ↔ 0 < a := by rw [← val_zero,val_lt]
theorem val_nonneg {a : Int} : 0 ≤ val a ↔ 0 ≤ a := by rw [← val_zero,val_le]
theorem val_neg (a : Int) : val (-a) = -val a := by simp [val,neg_div]
theorem val_sub (a b : Int) : val (a-b) = val a - val b := by simp [val,sub_div]
theorem val_add (a b : Int) : val (a+b) = val a + val b := by simp [val,add_div]
theorem val_div (a b : Int) : val a / val b = (a:ℝ) / b :=
  div_div_div_cancel_right₀ cast_S_pos.ne' _ _

theorem ediv_le (a b : Int) (hb : 0 < b) :
    ((a/b : Int) : ℝ) ≤ (a:ℝ) / b := by
  apply (le_div_iff₀ (by exact_mod_cast hb : (0:ℝ) < b)).mpr
  exact_mod_cast Int.ediv_mul_le a hb.ne'

theorem le_ceildiv (a b : Int) (hb : 0 < b) :
    (a:ℝ) / b ≤ ((-(-a / b) : Int) : ℝ) := by
  simpa only [Int.cast_neg,neg_div,neg_neg] using neg_le_neg (ediv_le (-a) b hb)

namespace I
variable {a b : I} {x y : ℝ}

theorem hfrac (a b : Int) (hb : 0 < b) : (frac a b).Holds ((a:ℝ)/b) := by
  have eq : ((a*S : Int):ℝ) / b / S = (a:ℝ) / b := by
    rw [Int.cast_mul,div_div,mul_comm (b:ℝ),← div_div,mul_div_cancel_right₀ _ cast_S_pos.ne']
  exact ⟨(div_le_div_of_nonneg_right (ediv_le (a*S) b hb) cast_S_pos.le).trans_eq eq,
    eq.symm.trans_le (div_le_div_of_nonneg_right (le_ceildiv (a*S) b hb) cast_S_pos.le)⟩

private theorem frac_val (a b : Int) (hb : 0 < b) : (frac a b).Holds (val a / val b) :=
  (val_div a b).symm ▸ hfrac a b hb

private theorem div_nonpos {u v w : ℝ} (hu : u ≤ 0) (hv : 0 < v) (vw : v ≤ w) :
    u / v ≤ u / w := by
  have k := div_le_div_of_nonneg_left (neg_nonneg.mpr hu) hv vw
  simpa only [neg_div,neg_le_neg_iff] using k

theorem hdiv (hx : a.Holds x) (hy : b.Holds y) (hb : 0 < b.lo) :
    (a.div b).Holds (x/y) := by
  have bl := val_pos.mpr hb
  have yp := bl.trans_le hy.1
  have top := val_pos.mp (yp.trans_le hy.2)
  constructor
  · refine le_trans ?_ (div_le_div_of_nonneg_right hx.1 yp.le)
    dsimp only [div]
    split
    next h =>
      have low : val a.lo ≤ 0 := by rw [← val_zero,val_le]; exact h.le
      exact (frac_val _ _ hb).1.trans (div_nonpos low bl hy.1)
    next h =>
      exact (frac_val _ _ top).1.trans (div_le_div_of_nonneg_left
        (val_nonneg.mpr (le_of_not_gt h)) yp hy.2)
  · refine (div_le_div_of_nonneg_right hx.2 yp.le).trans ?_
    dsimp only [div]
    split
    next h =>
      have low : val a.hi ≤ 0 := by rw [← val_zero,val_le]; exact h.le
      exact (div_nonpos low yp hy.2).trans (frac_val _ _ top).2
    next h =>
      exact (div_le_div_of_nonneg_left (val_nonneg.mpr (le_of_not_gt h)) bl hy.1).trans
        (frac_val _ _ hb).2

private theorem prod_mid {c : I} {u v w d : ℝ}
    (lo : u ≤ v) (hi : v ≤ w) (h₁ : c.Holds (u*d)) (h₂ : c.Holds (w*d)) :
    c.Holds (v*d) := by
  rcases le_total 0 d with h|h
  · exact ⟨h₁.1.trans (mul_le_mul_of_nonneg_right lo h),
      (mul_le_mul_of_nonneg_right hi h).trans h₂.2⟩
  · exact ⟨h₂.1.trans (mul_le_mul_of_nonpos_right hi h),
      (mul_le_mul_of_nonpos_right lo h).trans h₁.2⟩

private theorem prod_ends {m n u v : Int} (lo : m ≤ u*v) (hi : u*v ≤ n) :
    Holds ⟨m/S, -(-n/S)⟩ (val u * val v) := by
  have eq : val u * val v = ((u*v : Int):ℝ) / S / S := by
    rw [Int.cast_mul,div_div,mul_div_mul_comm]; rfl
  rw [eq]
  constructor
  · exact div_le_div_of_nonneg_right ((ediv_le m S S_pos).trans
      (div_le_div_of_nonneg_right (Int.cast_le.mpr lo) cast_S_pos.le)) cast_S_pos.le
  · exact div_le_div_of_nonneg_right ((div_le_div_of_nonneg_right (Int.cast_le.mpr hi)
      cast_S_pos.le).trans (le_ceildiv n S S_pos)) cast_S_pos.le

theorem hmul (hx : a.Holds x) (hy : b.Holds y) : (a.mul b).Holds (x*y) := by
  rw [mul_comm]
  refine prod_mid hy.1 hy.2 ?_ ?_
  · rw [mul_comm]
    refine prod_mid hx.1 hx.2 ?_ ?_
    · exact prod_ends (min_le_of_left_le (min_le_left _ _))
        (le_max_of_le_left (le_max_left _ _))
    · exact prod_ends (min_le_of_right_le (min_le_left _ _))
        (le_max_of_le_right (le_max_left _ _))
  · rw [mul_comm]
    refine prod_mid hx.1 hx.2 ?_ ?_
    · exact prod_ends (min_le_of_left_le (min_le_right _ _))
        (le_max_of_le_left (le_max_right _ _))
    · exact prod_ends (min_le_of_right_le (min_le_right _ _))
        (le_max_of_le_right (le_max_right _ _))

end I
end HHBox
#print axioms HHBox.I.hfrac
#print axioms HHBox.I.hdiv
#print axioms HHBox.I.hmul

````

### `formal/Certificate.lean`

````lean
<!-- R6 formal/Certificate.lean 5770 f4bb981eeb0e7573a1e2838c5cfdce56d3e948b54bfbe52873b775c31c9ac049 -->
import Plan
import Replay

/-!
# From a finite Boolean check to complete, two-sided HH trajectories

This file proves soundness of a verifier, not successful execution of
that verifier for the full flight. No hypotheses about the existence,
uniqueness, joint continuity or enclosures of solutions enter the
certificate implication. All provided times and coordinates are integers.
-/
namespace HHBox
open HHHit HHSection HHTiles

variable {J : ℝ} {X : Obs} {x : Y} {a : Int} {b : B} {j : I} {e : Bounds}

theorem Plan.sound {p : Plan} (sol : Evolves J X) (hx : x ∈ HH.unionBox D)
    (hj : j.Holds J) (prior : Run J X x (val a) b) (ok : p.check e j a b = true) :
    ∃ r, First J X x r ∧ e.contains (G X (x,r)) r := by
  induction p generalizing a j b with
  | finish dt t =>
    simp only [check,Bool.and_eq_true,decide_eq_true_eq] at ok
    exact prior.finish sol hx ok.2 (vel_sound hj ok.1.1.2) (before19 ok.1.2)
  | step l r ih =>
    simp only [check,Bool.and_eq_true] at ok
    exact ih hj (Leg.sound sol hx hj prior ok.1.2) ok.2
  | space k m l r il ir =>
    simp only [check,Bool.and_eq_true] at ok
    rcases B.sides prior.box k m with left|right
    · exact il hj ⟨prior.past,left⟩ ok.1.2
    · exact ir hj ⟨prior.past,right⟩ ok.2
  | current m l r il ir =>
    simp only [check,Bool.and_eq_true] at ok
    rcases I.sides hj m with left|right
    · exact il left prior ok.1.2
    · exact ir right prior ok.2

/-- Subdivide the third chart input before conversion to physical space. -/
inductive Start where
  | launch (p : Plan)
  | divide (m : Int) (l r : Start)

def Start.check (e : Bounds) (j : I) (i : Bool) (r : Rect) (z : I) : Start → Bool
  | .launch p => p.check e j 0 (input i r z)
  | .divide m l h => l.check e j i r (z.lower m) && h.check e j i r (z.upper m)

theorem Start.sound {w : Start} {r : Rect} {i : Bool} {z : I} {p : Y}
    (sol : Evolves J X) (hj : j.Holds J) (hp : p ∈ cube)
    (hr : r.has p) (hz : z.Holds p.2.2) (ok : w.check e j i r z = true) :
    ∃ s, First J X (strip i p) s ∧ e.contains (G X (strip i p,s)) s := by
  induction w generalizing z with
  | launch plan =>
    rw [check] at ok
    exact plan.sound sol (HH.boxSub i ⟨p,hp,rfl⟩) hj (HHBox.launch sol hp hr hz) ok
  | divide m l h il ih =>
    simp only [check,Bool.and_eq_true] at ok
    rcases I.sides hz m with low|high
    · exact il low ok.1
    · exact ih high ok.2

inductive Forest where
  | leaf (w : Start)
  | fork (l r : Forest)

def Forest.check (j : I) (i : Bool) : Forest → Tree → Bool
  | .leaf w, .leaf r e => w.check e j i r fullZ
  | .fork l h, .xcut _ a b | .fork l h, .scut _ a b =>
    l.check j i a && h.check j i b
  | _,_ => false

theorem Forest.sound {f : Forest} {t : Tree} {i : Bool} (sol : Evolves J X)
    (hj : j.Holds J) (ok : f.check j i t = true) : Hits J X i t := by
  induction t generalizing f with
  | leaf r e =>
    cases f with
    | leaf w =>
      simp only [check] at ok
      exact fun p hp hr => w.sound sol hj hp hr (fullZ_holds hp) ok
    | fork => simp [check] at ok
  | xcut m a b ia ib | scut m a b ia ib =>
    cases f with
    | leaf => simp [check] at ok
    | fork l h =>
      simp only [check,Bool.and_eq_true] at ok
      exact ⟨ia ok.1,ib ok.2⟩

/-- Six finite plans for the bodies and faces of both input regions. -/
structure ProofData where
  abody : Forest
  alow : Forest
  ahigh : Forest
  bbody : Forest
  blow : Forest
  bhigh : Forest

def ProofData.atPart (w : ProofData) : Bool → Part → Forest
  | false,.body => w.abody
  | false,.low => w.alow
  | false,.high => w.ahigh
  | true,.body => w.bbody
  | true,.low => w.blow
  | true,.high => w.bhigh

def every (g : Bool → Part → Bool) : Bool :=
  g false .body && g false .low && g false .high &&
    g true .body && g true .low && g true .high

theorem all_parts {g : Bool → Part → Bool} (q : every g = true) : ∀ i k, g i k = true := by
  simp only [every,Bool.and_eq_true] at q
  intro i k
  cases i <;> cases k <;> tauto

def ProofData.verify (w : ProofData) (j : I) (d : Tables) : Bool :=
  every fun i k => (w.atPart i k).check j i (d i k)

def geometry (d : Tables) : Bool :=
  every fun i k => (d i k).check i k (HHTiles.root i k)

/-- Full chaos claim for the *particular physical flow* constructed in Flow.
Realization includes the order of every upward crossing at all real times. -/
def Chaos (J : ℝ) : Prop :=
  Complete J (flow J) ∧ Evolves J (observed J) ∧ Result J (observed J) ∧ Realization J

theorem consequences {d : Tables} (hj : Wide J) (tables : Checked d)
    (hits : HitTests J (observed J) d) : Chaos J := by
  have sol := observed_evolves hj
  have result := from_hits hj sol tables hits
  exact ⟨flow_complete hj, sol, result, stitch hj (flow_complete hj) sol result⟩

theorem ProofData.sound {w : ProofData} {d : Tables} (hj : Wide J) (mem : j.Holds J)
    (tab : Checked d) (checked : w.verify j d = true) : Chaos J := by
  refine consequences hj tab fun i k => ?_
  exact Forest.sound (observed_evolves hj) mem (all_parts checked i k)

/-- A single finite obligation for the wide trace. -/
def verifyWide (w : ProofData) : Bool := w.verify drives HHReplay.tables

theorem wide_sound (w : ProofData) (ok : verifyWide w = true) :
    ∀ J : ℝ, band J → Chaos J := by
  intro J hj
  exact w.sound hj.wide hj.holds HHReplay.tables_ok ok

/-- A different partition or tighter drive also works. -/
theorem other_sound (w : ProofData) (d : Tables) (j : I)
    (ok : (geometry d && w.verify j d) = true) (hj : Wide J) (mem : j.Holds J) :
    Chaos J := by
  obtain ⟨a,b'⟩ := Bool.and_eq_true_iff.mp ok
  exact w.sound hj mem (all_parts a) b'

end HHBox
#print axioms HHBox.Plan.sound
#print axioms HHBox.wide_sound
#print axioms HHBox.other_sound

````

### `formal/ChainExists.lean`

````lean
<!-- R6 formal/ChainExists.lean 8154 db1add54a850354b41a2cdc8c21f95ecc8ef07e2f6125cd14de6ded6939a053d -->
import ViaWindows

/-!
# Completeness of the event tests for the HH flow

A first transverse upward return, with every intervening section contact
strictly descending, always admits a finite chain of sign or slope tests.
This implication uses continuity and the order completeness of the real
line. It requires no prescribed integration mesh.

The theorem turns a direct first-hit enclosure into a Window. In this
direction only, the hit itself is chosen as the predictor. This is an
equivalence of analytic conditions, not a way of computing the hit.
-/
noncomputable section
namespace HHHit
open Set Topology HHSection HHTiles HHGeometry

private theorem neighborhood {p : ℝ → Prop} {x : ℝ} (hp : ∀ᶠ u in 𝓝 x, p u) :
    ∃ δ : ℝ, 0 < δ ∧ ∀ u ∈ Icc (x-δ) (x+δ), p u := by
  obtain ⟨d,hd,b⟩ := Metric.eventually_nhds_iff.mp hp
  refine ⟨d/2,by linarith,fun u hu => b ?_⟩
  rw [Real.dist_eq, abs_lt]
  constructor <;> linarith [hu.1,hu.2]

/-- A short interval of strictly positive slope at a transverse departure. -/
theorem positive_slab {w : ℝ → ℝ} {x : ℝ} (cw : Continuous w) (pos : 0 < w x) :
    ∃ δ m : ℝ, 0 < δ ∧ 0 < m ∧ ∀ u ∈ Icc (x-δ) (x+δ), m ≤ w u := by
  obtain ⟨δ,hδ,p⟩ := neighborhood (x := x) (p := fun u => w x / 2 < w u)
    ((cw.continuousAt (x := x)).eventually (lt_mem_nhds (by linarith)))
  exact ⟨δ,w x / 2,hδ,by linarith,fun _ h => (p _ h).le⟩

private theorem local_piece {v w : ℝ → ℝ} {x : ℝ} (cv : Continuous v)
    (cw : Continuous w) (down : v x = 0 → w x < 0) :
    ∃ δ : ℝ, 0 < δ ∧ ∀ a b, x - δ ≤ a → b ≤ x + δ → Piece v w a b := by
  rcases lt_trichotomy 0 (v x) with pos|eq|neg
  · obtain ⟨δ,hδ,p⟩ := neighborhood (x := x) (p := fun u => 0 < v u)
      ((cv.continuousAt (x := x)).eventually (lt_mem_nhds pos))
    exact ⟨δ,hδ,fun _ _ l r => Or.inl (fun _ h => p _ (Icc_subset_Icc l r h))⟩
  · obtain ⟨δ,hδ,p⟩ := neighborhood (x := x) (p := fun u => w u < 0)
      ((cw.continuousAt (x := x)).eventually (gt_mem_nhds (down eq.symm)))
    exact ⟨δ,hδ,fun _ _ l r => Or.inr (Or.inr (Or.inl
      (fun _ h => p _ (Icc_subset_Icc l r h))))⟩
  · obtain ⟨δ,hδ,p⟩ := neighborhood (x := x) (p := fun u => v u < 0)
      ((cv.continuousAt (x := x)).eventually (gt_mem_nhds neg))
    exact ⟨δ,hδ,fun _ _ l r => Or.inr (Or.inl (fun _ h => p _ (Icc_subset_Icc l r h)))⟩

/-- Given only continuity, launch and descent of all later zeros, there
is a finite chain covering the whole interval. -/
theorem Chain.exists {v w : ℝ → ℝ} {b : ℝ} (cv : Continuous v)
    (cw : Continuous w) (start : v 0 = 0) (up : 0 < w 0) (hb : 0 ≤ b)
    (down : ∀ t ∈ Ioc 0 b, v t = 0 → w t < 0) : Chain v w b := by
  rcases hb.eq_or_lt with rfl|pos
  · exact .start
  let S := {u : ℝ | u ≤ b ∧ Chain v w u}
  have ub : BddAbove S := ⟨b,fun _ h => h.1⟩
  obtain ⟨d,m,hd,hm,rise⟩ := positive_slab cw up
  have seed : min d b ∈ S :=
    ⟨min_le_right _ _, .step .start (le_min hd.le hb) (Or.inr (Or.inr (Or.inr
      ⟨m,hm,fun u hu => rise u ⟨by linarith [hu.1],by linarith [hu.2.trans (min_le_left d b)]⟩,
       Or.inl start.ge⟩)))⟩
  have nonempty : S.Nonempty := ⟨_,seed⟩
  let x := sSup S
  have xp : 0 < x := (lt_min hd pos).trans_le (le_csSup ub seed)
  have xb : x ≤ b := csSup_le nonempty (fun _ h => h.1)
  obtain ⟨δ,hδ,piece⟩ := local_piece cv cw (down x ⟨xp,xb⟩)
  obtain ⟨a,ha,lt⟩ := exists_lt_of_lt_csSup nonempty (show x - δ < x by linarith)
  have ax : a ≤ x := le_csSup ub ha
  have reach : min (x+δ) b ∈ S := by
    refine ⟨min_le_right _ _, .step ha.2 (le_min (by linarith) ha.1)
      (piece a _ lt.le (min_le_left _ _))⟩
  have bound : min (x+δ) b ≤ x := le_csSup ub reach
  have eq : min (x+δ) b = b := min_eq_right (by
    rcases min_le_iff.mp bound with h|h <;> linarith)
  exact eq ▸ reach.2

variable {J : ℝ} {X : Obs} {x : Y} {t l r : ℝ} {e : Bounds}

private theorem exact_row {c : Triple ℝ} {off : ℝ} {lo hi : Int}
    (h : Evolves J X) (b : lo ≤ output c (X (x,t)) - off ∧
      output c (X (x,t)) - off ≤ hi) : RowTest J X x l r t 0 c off lo hi := by
  have cont : Continuous (fun u : ℝ => rate c J (X (x,u))) := by
    have g : Continuous (fun u : ℝ => field J (physical (X (x,u)))) := (field_C1 J).continuous.comp
      (physical_cont.comp (h.joint.comp (continuous_const.prodMk continuous_id)))
    exact (((continuous_const.mul g.snd.fst).add (continuous_const.mul g.snd.snd.fst)).add
      (continuous_const.mul g.snd.snd.snd))
  obtain ⟨K,bnd⟩ := (isCompact_Icc (a := l) (b := r)).exists_bound_of_continuousOn cont.continuousOn
  exact ⟨0,K,by simpa [Real.norm_eq_abs] using bnd,by simpa using b.1,by simpa using b.2⟩

theorem First.window (f : First J X x t) (h : Evolves J X) (hj : Wide J)
    (hx : x ∈ HH.unionBox D) (ht : t < 19) (bound : e.contains (G X (x,t)) t) :
    Window J X x e := by
  have cv : Continuous (fun u : ℝ => V X (x,u)) :=
    h.joint.fst.comp (continuous_const.prodMk continuous_id)
  have cw : Continuous (fun u : ℝ => W J X (x,u)) :=
    ((field_C1 J).continuous.comp (physical_cont.comp h.joint)).fst.comp
      (continuous_const.prodMk continuous_id)
  have start : V X (x,0) = 0 := by rw [V,h.start x hx]
  have up : 0 < W J X (x,0) := by rw [W,h.start x hx]; exact starts_wide hj hx
  obtain ⟨δ,m,hδ,hm,rise⟩ := positive_slab (x := t) cw f.up
  let l := max 0 (t-δ)
  let r := min 19 (t+δ)
  have lt : l < t := max_lt f.pos (by linarith)
  have tr : t < r := lt_min ht (by linarith)
  have past := Chain.exists cv cw start up (show 0 ≤ l from le_max_left _ _)
    (fun u hu => f.earlier u hu.1 (hu.2.trans_lt lt))
  obtain ⟨a,b,c,d,i,j,k,q⟩ := bound
  refine ⟨l,r,t,0,m,past,min_le_left _ _,hm,fun _ hu => rise _
    (Icc_subset_Icc (le_max_right _ _) (min_le_right _ _) hu),le_rfl,by simpa,by simpa,
    by simp [f.hit],by simpa,by simpa,exact_row h ?_,exact_row h ?_,exact_row h ?_⟩
  · rw [sub_zero,rowA_ok]
    exact ⟨a,b⟩
  · rw [rowB_ok]
    exact ⟨c,d⟩
  · rw [sub_zero,rowC_ok]
    exact ⟨i,j⟩

end HHHit
#print axioms HHHit.Chain.exists
#print axioms HHHit.First.window

namespace HHHit
open Set HHSection HHTiles

/-- The physical content of a leaf. There is one actual first upward
hit within all four simultaneous bounds, with no prior grazing contact. -/
def Hits (J : ℝ) (X : Obs) (i : Bool) : Tree → Prop
  | .leaf r e => ∀ p ∈ cube, r.has p →
      ∃ t, First J X (strip i p) t ∧ e.contains (G X (strip i p,t)) t
  | .xcut _ a b => Hits J X i a ∧ Hits J X i b
  | .scut _ a b => Hits J X i a ∧ Hits J X i b

def HitTests (J : ℝ) (X : Obs) (d : Tables) : Prop := ∀ i k, Hits J X i (d i k)

theorem hits_iff {J : ℝ} {X : Obs} {tree : Tree} {i : Bool} {k : Part} {r : Rect}
    (h : Evolves J X) (hj : Wide J) (ok : tree.check i k r = true) :
    Hits J X i tree ↔ Tests J X i tree := by
  induction tree generalizing r with
  | leaf box e =>
    simp only [Tree.check,Bool.and_eq_true,decide_eq_true_eq] at ok
    constructor
    · intro input p hp mem
      obtain ⟨t,f,contain⟩ := input p hp mem
      have times := (Bounds.interpret ok.2 contain).2.1
      have ht : t < 19 := by cases i <;> simp [timing] at times <;> linarith
      exact f.window h hj (HH.boxSub i ⟨p,hp,rfl⟩) ht contain
    · intro input p hp mem
      exact ⟨clock J X (strip i p), (input p hp mem).sound h (HH.boxSub i ⟨p,hp,rfl⟩)⟩
  | xcut m a b ia ib | scut m a b ia ib =>
    simp only [Tree.check,Bool.and_eq_true] at ok
    exact and_congr (ia ok.1.2) (ib ok.2)

theorem hitTests_iff {J : ℝ} {X : Obs} {d : Tables}
    (h : Evolves J X) (hj : Wide J) (ok : Checked d) :
    HitTests J X d ↔ AllTests J X d :=
  forall_congr' fun i => forall_congr' fun k => hits_iff h hj (ok i k)

theorem from_hits {J : ℝ} {X : Obs} {d : Tables}
    (hj : Wide J) (h : Evolves J X) (ok : Checked d)
    (tests : HitTests J X d) : Result J X :=
  from_windows hj h ok ((hitTests_iff h hj ok).mp tests)

end HHHit
#print axioms HHHit.hitTests_iff
#print axioms HHHit.from_hits

````

### `formal/ChartTest.lean`

````lean
<!-- R6 formal/ChartTest.lean 1232 ab12293ea95c1569247ebed961521e2fa711971086ddf7fe6d1615553bde342f -->
import Input
import Exit

/-!
# Round-trip checks of the chart operations only

These examples pass physical input boxes directly to the inverse projection,
with synthetic times. No trajectory is claimed to connect the endpoints.
Each of the three chart coordinates and time is corrupted separately.
-/
namespace HHBox.ChartTest
open HHTiles

def a := input false ⟨0,0,0,0⟩ (I.pt 0)
def b := input true ⟨4096,4096,-4096,-4096⟩ (I.pt S)
def rt := I.frac 35 2

def boxA : Bounds :=
  ⟨5835445,5835446,-2000000001,-1999999999,-1,1,17499999999999,17500000000001⟩
def boxB : Bounds :=
  ⟨28856968,28856969,-3400000001,-3399999999,999999,1000001,17499999999999,17500000000001⟩

set_option maxRecDepth 8000 in
theorem roundtrip : exitCheck boxA a rt = true ∧ exitCheck boxB b rt = true := by
  decide +kernel

set_option maxRecDepth 8000 in
theorem reject :
    exitCheck { boxA with ah := 5835445 } a rt = false ∧
    exitCheck { boxB with bl := -3399999999 } b rt = false ∧
    exitCheck { boxB with ch := 999999 } b rt = false ∧
    exitCheck { boxA with tl := 17500000000001 } a rt = false := by
  decide +kernel

end HHBox.ChartTest
#print axioms HHBox.ChartTest.roundtrip
#print axioms HHBox.ChartTest.reject

````

### `formal/Count.lean`

````lean
<!-- R6 formal/Count.lean 5365 0d6337c36dbe4d376b20d3e8cf92a43380b22dcc6433d4b4caa748f88e2421b4 -->
import Certificate
import Width

/-!
# Terminal-branch requirement on the 217-cell table

The counting argument bounds the work needed by this particular interval
verifier. It does not give a bound for moving faces, affine coordinates, or
other integration methods. At each output leaf use its actual c₃ width in
trillionths, round the necessary number of terminal branches upwards, and
add over the six trees. A branch is counted once for each occurrence.
-/
namespace HHBox
open HHSection HHHit HHTiles

def Grid (r : Rect) : Prop :=
  -8192 ≤ r.xl ∧ r.xl ≤ r.xh ∧ r.xh ≤ 8192 ∧
  -8192 ≤ r.sl ∧ r.sl ≤ r.sh ∧ r.sh ≤ 8192

theorem Grid.root (i : Bool) (k : Part) : Grid (HHTiles.root i k) := by
  cases i <;> cases k <;> unfold Grid <;> decide +kernel

theorem Grid.corner {r : Rect} (h : Grid r) : ∃ p ∈ cube, r.has p := by
  obtain ⟨xl,x,xh,sl,s,sh⟩ := h
  have x₁ : (-8192:ℝ) ≤ r.xl := by exact_mod_cast xl
  have x₂ : (r.xl:ℝ) ≤ r.xh := by exact_mod_cast x
  have x₃ : (r.xh:ℝ) ≤ 8192 := by exact_mod_cast xh
  have s₁ : (-8192:ℝ) ≤ r.sl := by exact_mod_cast sl
  have s₂ : (r.sl:ℝ) ≤ r.sh := by exact_mod_cast s
  have s₃ : (r.sh:ℝ) ≤ 8192 := by exact_mod_cast sh
  refine ⟨(r.xl / (8192:ℝ), r.sl / (8192:ℝ), 0), ?_, ?_⟩
  · refine ⟨⟨?_,?_⟩,⟨?_,?_⟩,⟨?_,?_⟩⟩ <;> dsimp <;> linarith
  · refine ⟨?_,?_,?_,?_⟩ <;> dsimp <;> linarith

def tileCount : Tree → Nat
  | .leaf _ _ => 1
  | .xcut _ a b | .scut _ a b => tileCount a + tileCount b

def checkedTiles (d : Tables) : Nat :=
  tileCount (d false .body) + tileCount (d false .low) + tileCount (d false .high) +
  tileCount (d true .body) + tileCount (d true .low) + tileCount (d true .high)

set_option maxRecDepth 10000 in
theorem tiles_217 : checkedTiles HHReplay.tables = 217 := by decide +kernel


/-- For a successful tile the divisor is strictly positive. Integer ceiling
division makes each tile contribute an integer lower bound. -/
def fee (e : Bounds) : Nat :=
  (-((-13860000000000000000 : Int) / (e.ch-e.cl))).toNat

theorem fee_lb {e : Bounds} {n : Nat}
    (h : 13860000000000000000 ≤ (n:ℝ) * ((e.ch:ℝ) - e.cl)) : fee e ≤ n := by
  have pos : 0 < e.ch - e.cl := by
    by_contra! hi
    have hi' : (e.ch:ℝ) - e.cl ≤ 0 := by exact_mod_cast hi
    have k := mul_nonpos_of_nonneg_of_nonpos (Nat.cast_nonneg (α := ℝ) n) hi'
    linarith only [h,k]
  have hi : 13860000000000000000 ≤ (n:Int) * (e.ch - e.cl) := by exact_mod_cast h
  have ne : -(n:Int) * (e.ch - e.cl) ≤ -13860000000000000000 := by
    rw [neg_mul]
    exact Int.neg_le_neg hi
  exact Int.toNat_le.mpr (by
    have k := Int.neg_le_neg (Int.le_ediv_of_mul_le pos ne)
    rw [neg_neg] at k
    exact k)

def needed : Tree → Nat
  | .leaf _ e => fee e
  | .xcut _ a b | .scut _ a b => needed a + needed b

def fullCost (d : Tables) : Nat :=
  needed (d false .body) + needed (d false .low) + needed (d false .high) +
  needed (d true .body) + needed (d true .low) + needed (d true .high)

set_option maxRecDepth 10000 in
set_option maxHeartbeats 1600000 in
theorem sum_fees : fullCost HHReplay.tables = 253921394649728873 := by decide +kernel

def Forest.total : Forest → Nat
  | .leaf w => w.leaves
  | .fork l r => l.total + r.total

def ProofData.total (w : ProofData) : Nat :=
  w.abody.total + w.alow.total + w.ahigh.total +
  w.bbody.total + w.blow.total + w.bhigh.total

theorem forest_lb {J : ℝ} {j : I} {i : Bool} {k : Part} {r : Rect}
    {tree : Tree} {f : Forest} (hj : j.Holds J) (g : Grid r)
    (ok : tree.check i k r = true) (hf : f.check j i tree = true) :
    needed tree ≤ f.total := by
  induction tree generalizing f r with
  | leaf l e =>
    simp only [Tree.check,Bool.and_eq_true,decide_eq_true_eq] at ok
    obtain ⟨rfl,pass⟩ := ok
    obtain ⟨p,hp,hr⟩ := g.corner
    cases f with
    | leaf w => exact fee_lb (Start.cost (w := w) hp hr pass hj hf)
    | fork => simp [Forest.check] at hf
  | xcut m a b ia ib | scut m a b ia ib =>
    cases f with
    | leaf => simp [Forest.check] at hf
    | fork l h =>
      simp only [Tree.check,Bool.and_eq_true,decide_eq_true_eq] at ok
      simp only [Forest.check,Bool.and_eq_true] at hf
      refine Nat.add_le_add (ia ?_ ok.1.2 hf.1) (ib ?_ ok.2 hf.2)
      all_goals obtain ⟨left,right⟩ := ok.1.1; simp only [Grid] at g ⊢; omega

theorem total_lb {J : ℝ} {j : I} {w : ProofData} {d : Tables}
    (hj : j.Holds J) (ok : Checked d) (hf : w.verify j d = true) :
    fullCost d ≤ w.total := by
  have part (i : Bool) (k : Part) :=
    forest_lb hj (Grid.root i k) (ok i k) (all_parts hf i k)
  exact Nat.add_le_add (Nat.add_le_add (Nat.add_le_add (Nat.add_le_add
    (Nat.add_le_add (part false .body) (part false .low)) (part false .high))
    (part true .body)) (part true .low)) (part true .high)

/-- Every accepting certificate for the wider band has at least this many
terminal branches when counted as a tree. No assertion of existence of such
a certificate is being made. -/
theorem wide_cost {w : ProofData} (ok : verifyWide w = true) :
    253921394649728873 ≤ w.total := by
  have center : band (78575827403 / 10^10) := by norm_num [band]
  rw [← sum_fees]
  exact total_lb center.holds HHReplay.tables_ok ok

end HHBox
#print axioms HHBox.tiles_217
#print axioms HHBox.sum_fees
#print axioms HHBox.wide_cost

````

### `formal/Departure.lean`

````lean
<!-- R6 formal/Departure.lean 3368 5422f31eaa7bb347b78cd82e57ccb142bd05b46f39b189325d0739daaa7f51e1 -->
import DepartureData

/-!
# Uniform departure from the Hodgkin–Huxley voltage section

This result concerns the entire two regions and every current within
10⁻³ of the central drive. The bounds require no assumptions about
computed enclosures; only the starting state and ODE in Evolves.
-/
namespace HHMoving
open HHHit HHSection HHGeometry HHLink

theorem initial {J : ℝ} {X : Obs} (sol : Evolves J X) {x : Y} (hx : x ∈ HH.unionBox D) :
    within start X x 0 := by
  have one (i : Bool) : ∀ z ∈ D i, GateBox (HHGeometry.gates (raw z)) := by
    rintro _ ⟨p,hp,rfl⟩
    exact HHGeometry.gate_bounds (prism_bound (label i) (p := ⟨p.1,p.2.1,p.2.2⟩) hp)
  obtain ⟨a,b,c,d,e,f⟩ := hx.elim (one false x) (one true x)
  unfold within orbit
  rw [sol.start x hx]
  intro i
  fin_cases i <;>
    norm_num [pack,physical,pt,start,value,S] <;>
    constructor <;> linarith only [a,b,c,d,e,f]

end HHMoving

namespace HHHit
open Set HHSection HHMoving

theorem departure_speed {J : ℝ} {X : Obs} (hj : Wide J) (sol : Evolves J X)
    {x : Y} (hx : x ∈ HH.unionBox D) :
    ∀ t ∈ Icc (0:ℝ) (1/128), 1 ≤ W J X (x,t) := by
  obtain ⟨ok,test,_⟩ := verified
  simpa only [Nat.cast_ofNat] using rise hj sol hx (by norm_num) (by norm_num)
    (initial sol hx) ok test

theorem departure4 {J : ℝ} {X : Obs} (hj : Wide J) (sol : Evolves J X)
    {x : Y} (hx : x ∈ HH.unionBox D) :
    (∀ t ∈ Ioc (0:ℝ) 4, 0 < V X (x,t)) ∧
    Chain (fun u => V X (x,u)) (fun u => W J X (x,u)) 4 := by
  obtain ⟨ok,_,ha,cert,len⟩ := verified
  have v0 : V X (x,0) = 0 := by rw [V,sol.start x hx]
  have speed := departure_speed hj sol hx
  have end1 : within firstBox X x (1/128) := by
    simpa only [Nat.cast_ofNat,zero_add] using
      transfer hj sol hx (by norm_num) le_rfl (by norm_num) (initial sol hx) ok
  have bound : (1/128:ℝ) + (rows.length:ℝ) / (128:ℕ) = 4 := by rw [len]; norm_num
  have late := replay hj sol hx (by norm_num) (by norm_num)
    (by rw [bound]; norm_num) end1 ha cert
  rw [bound] at late
  refine ⟨?_,.step (a := 1/128) (.step .start (by norm_num) ?_) (by norm_num) (Or.inl late)⟩
  · intro t ht
    rcases le_total t (1/128) with h|h
    · have lt := strictly_up (v := fun u => V X (x,u)) (w := fun u => W J X (x,u))
        (fun u hu => sol.dV hx ⟨hu.1,hu.2.trans (by norm_num)⟩)
        (by norm_num) speed (show (0:ℝ) ∈ Icc 0 (1/128) from ⟨le_rfl,by norm_num⟩) ⟨ht.1.le,h⟩ ht.1
      exact v0 ▸ lt
    · exact late t ⟨h,ht.2⟩
  · exact Or.inr (Or.inr (Or.inr ⟨1,by norm_num,speed,Or.inl v0.ge⟩))

theorem departure {J : ℝ} {X : Obs} (hj : Wide J) (sol : Evolves J X)
    {x : Y} (hx : x ∈ HH.unionBox D) :
    (∀ t ∈ Ioc (0:ℝ) 3, 0 < V X (x,t)) ∧
    Chain (fun u => V X (x,u)) (fun u => W J X (x,u)) 3 := by
  have pos := (departure4 hj sol hx).1
  have v0 : V X (x,0) = 0 := by rw [V,sol.start x hx]
  have speed := departure_speed hj sol hx
  refine ⟨fun t ht => pos t ⟨ht.1,ht.2.trans (by norm_num)⟩,
    .step (a := 1/128) (.step .start (by norm_num) ?_) (by norm_num)
      (Or.inl fun u hu => pos u ⟨lt_of_lt_of_le (by norm_num) hu.1,hu.2.trans (by norm_num)⟩)⟩
  exact Or.inr (Or.inr (Or.inr ⟨1,by norm_num,speed,Or.inl v0.ge⟩))

end HHHit
#print axioms HHHit.departure4
#print axioms HHHit.departure_speed
#print axioms HHHit.departure

````

### `formal/DepartureData.lean`

````lean
<!-- R6 formal/DepartureData.lean 53321 e1b4dbd08a8668a6fe48558176e0b5d0e98bb6acc3a40758c8009931ac3ea710 -->
import MovingReplay

/-!
The arithmetic portion of the moving-face proof. Coordinates are in
units of 10⁻⁹, in order u,m,n,h. Each frame gives lower and upper
endpoints. The table was proposed by floating-point arithmetic. All
the slopes, signs and transcendental bounds are rechecked in Lean.
-/
set_option maxRecDepth 100000
set_option maxHeartbeats 0
namespace HHMoving

def start : Frame := ⟨⟨4499999999,84997969,376375139,432471009⟩,⟨4500000001,85098321,377084551,438069571⟩⟩
def firstBox : Frame := ⟨⟨4509296455,85092079,376393102,432473753⟩,⟨4510661113,85195027,377101740,438067094⟩⟩
def rows : List Frame := [
  ⟨⟨4518590237,85186078,376411263,432476121⟩,⟨4521312237,85291901,377119162,438064292⟩⟩,
  ⟨⟨4527881171,85279971,376429622,432478113⟩,⟨4531953573,85388938,377136816,438061165⟩⟩,
  ⟨⟨4537169088,85373761,376448179,432479730⟩,⟨4542585316,85486135,377154702,438057714⟩⟩,
  ⟨⟨4546453823,85467452,376466933,432480972⟩,⟨4553207657,85583487,377172819,438053938⟩⟩,
  ⟨⟨4555735216,85561049,376485885,432481840⟩,⟨4563820782,85680990,377191166,438049839⟩⟩,
  ⟨⟨4565013114,85654555,376505033,432482335⟩,⟨4574424870,85778640,377209744,438045416⟩⟩,
  ⟨⟨4574287364,85747974,376524378,432482457⟩,⟨4585020099,85876434,377228551,438040670⟩⟩,
  ⟨⟨4583557805,85841309,376543919,432482206⟩,⟨4595606641,85974369,377247587,438035601⟩⟩,
  ⟨⟨4592824287,85934564,376563656,432481583⟩,⟨4606184666,86072441,377266852,438030210⟩⟩,
  ⟨⟨4602086671,86027742,376583588,432480588⟩,⟨4616754339,86170647,377286345,438024497⟩⟩,
  ⟨⟨4611344822,86120845,376603715,432479221⟩,⟨4627315822,86268984,377306066,438018462⟩⟩,
  ⟨⟨4620598609,86213877,376624037,432477484⟩,⟨4637869273,86367449,377326014,438012106⟩⟩,
  ⟨⟨4629847904,86306841,376644553,432475376⟩,⟨4648414846,86466039,377346189,438005429⟩⟩,
  ⟨⟨4639092583,86399740,376665264,432472898⟩,⟨4658952692,86564751,377366590,437998431⟩⟩,
  ⟨⟨4648332526,86492576,376686168,432470051⟩,⟨4669482959,86663583,377387217,437991113⟩⟩,
  ⟨⟨4657567616,86585351,376707266,432466835⟩,⟨4680005792,86762532,377408070,437983475⟩⟩,
  ⟨⟨4666797736,86678068,376728557,432463251⟩,⟨4690521332,86861596,377429148,437975517⟩⟩,
  ⟨⟨4676022775,86770730,376750040,432459299⟩,⟨4701029719,86960773,377450450,437967240⟩⟩,
  ⟨⟨4685242625,86863338,376771716,432454980⟩,⟨4711531090,87060061,377471976,437958644⟩⟩,
  ⟨⟨4694457180,86955895,376793584,432450294⟩,⟨4722025579,87159457,377493726,437949730⟩⟩,
  ⟨⟨4703666336,87048403,376815643,432445241⟩,⟨4732513317,87258960,377515699,437940498⟩⟩,
  ⟨⟨4712869993,87140864,376837893,432439822⟩,⟨4742994434,87358567,377537895,437930948⟩⟩,
  ⟨⟨4722068052,87233280,376860334,432434038⟩,⟨4753469057,87458277,377560314,437921081⟩⟩,
  ⟨⟨4731260416,87325652,376882966,432427889⟩,⟨4763937310,87558088,377582954,437910897⟩⟩,
  ⟨⟨4740446993,87417983,376905788,432421375⟩,⟨4774399314,87657998,377605816,437900397⟩⟩,
  ⟨⟨4749627691,87510274,376928799,432414497⟩,⟨4784855190,87758006,377628899,437889581⟩⟩,
  ⟨⟨4758802420,87602526,376952000,432407255⟩,⟨4795305057,87858110,377652203,437878450⟩⟩,
  ⟨⟨4767971093,87694741,376975390,432399650⟩,⟨4805749031,87958309,377675727,437867004⟩⟩,
  ⟨⟨4777133624,87786921,376998968,432391682⟩,⟨4816187226,88058601,377699471,437855243⟩⟩,
  ⟨⟨4786289929,87879067,377022735,432383351⟩,⟨4826619756,88158985,377723435,437843168⟩⟩,
  ⟨⟨4795439927,87971180,377046689,432374658⟩,⟨4837046730,88259460,377747618,437830779⟩⟩,
  ⟨⟨4804583537,88063262,377070831,432365603⟩,⟨4847468260,88360024,377772019,437818076⟩⟩,
  ⟨⟨4813720682,88155314,377095160,432356187⟩,⟨4857884452,88460677,377796639,437805060⟩⟩,
  ⟨⟨4822851284,88247337,377119675,432346410⟩,⟨4868295413,88561417,377821477,437791732⟩⟩,
  ⟨⟨4831975269,88339332,377144377,432336273⟩,⟨4878701248,88662243,377846532,437778092⟩⟩,
  ⟨⟨4841092563,88431300,377169265,432325776⟩,⟨4889102060,88763154,377871804,437764140⟩⟩,
  ⟨⟨4850203093,88523242,377194338,432314919⟩,⟨4899497951,88864150,377897293,437749877⟩⟩,
  ⟨⟨4859306788,88615159,377219596,432303703⟩,⟨4909889023,88965229,377922999,437735303⟩⟩,
  ⟨⟨4868403578,88707053,377245039,432292128⟩,⟨4920275375,89066391,377948921,437720419⟩⟩,
  ⟨⟨4877493396,88798923,377270666,432280195⟩,⟨4930657106,89167635,377975058,437705225⟩⟩,
  ⟨⟨4886576173,88890771,377296477,432267904⟩,⟨4941034315,89268960,378001411,437689722⟩⟩,
  ⟨⟨4895651844,88982598,377322472,432255255⟩,⟨4951407097,89370365,378027978,437673910⟩⟩,
  ⟨⟨4904720344,89074404,377348650,432242249⟩,⟨4961775548,89471850,378054760,437657789⟩⟩,
  ⟨⟨4913781609,89166190,377375010,432228886⟩,⟨4972139762,89573414,378081756,437641360⟩⟩,
  ⟨⟨4922835577,89257956,377401553,432215166⟩,⟨4982499833,89675057,378108966,437624624⟩⟩,
  ⟨⟨4931882184,89349704,377428277,432201090⟩,⟨4992855854,89776778,378136389,437607581⟩⟩,
  ⟨⟨4940921370,89441434,377455183,432186658⟩,⟨5003207918,89878577,378164026,437590231⟩⟩,
  ⟨⟨4949953075,89533146,377482270,432171870⟩,⟨5013556117,89980453,378191875,437572575⟩⟩,
  ⟨⟨4958977239,89624841,377509538,432156727⟩,⟨5023900541,90082405,378219937,437554613⟩⟩,
  ⟨⟨4967993804,89716519,377536986,432141230⟩,⟨5034241278,90184434,378248211,437536346⟩⟩,
  ⟨⟨4977002711,89808181,377564614,432125378⟩,⟨5044578420,90286539,378276697,437517775⟩⟩,
  ⟨⟨4986003902,89899827,377592421,432109172⟩,⟨5054912055,90388719,378305394,437498899⟩⟩,
  ⟨⟨4994997321,89991458,377620407,432092612⟩,⟨5065242270,90490975,378334302,437479720⟩⟩,
  ⟨⟨5003982913,90083074,377648572,432075699⟩,⟨5075569155,90593306,378363421,437460237⟩⟩,
  ⟨⟨5012960622,90174675,377676915,432058433⟩,⟨5085892795,90695712,378392750,437440452⟩⟩,
  ⟨⟨5021930393,90266262,377705436,432040814⟩,⟨5096213278,90798192,378422289,437420364⟩⟩,
  ⟨⟨5030892172,90357835,377734134,432022843⟩,⟨5106530690,90900747,378452038,437399975⟩⟩,
  ⟨⟨5039845905,90449394,377763009,432004520⟩,⟨5116845117,91003376,378481996,437379284⟩⟩,
  ⟨⟨5048791539,90540939,377792060,431985845⟩,⟨5127156645,91106080,378512163,437358292⟩⟩,
  ⟨⟨5057729021,90632471,377821288,431966819⟩,⟨5137465360,91208858,378542539,437337000⟩⟩,
  ⟨⟨5066658298,90723990,377850691,431947441⟩,⟨5147771346,91311710,378573123,437315408⟩⟩,
  ⟨⟨5075579319,90815496,377880269,431927713⟩,⟨5158074689,91414636,378603915,437293517⟩⟩,
  ⟨⟨5084492032,90906989,377910022,431907634⟩,⟨5168375473,91517636,378634915,437271327⟩⟩,
  ⟨⟨5093396385,90998469,377939950,431887205⟩,⟨5178673782,91620710,378666123,437248839⟩⟩,
  ⟨⟨5102292326,91089936,377970052,431866426⟩,⟨5188969700,91723858,378697538,437226053⟩⟩,
  ⟨⟨5111179804,91181390,378000327,431845298⟩,⟨5199263312,91827080,378729160,437202970⟩⟩,
  ⟨⟨5120058767,91272832,378030775,431823820⟩,⟨5209554701,91930376,378760988,437179590⟩⟩,
  ⟨⟨5128929166,91364261,378061396,431801993⟩,⟨5219843952,92033746,378793022,437155914⟩⟩,
  ⟨⟨5137790950,91455678,378092189,431779818⟩,⟨5230131147,92137190,378825262,437131942⟩⟩,
  ⟨⟨5146644070,91547082,378123154,431757294⟩,⟨5240416371,92240709,378857708,437107675⟩⟩,
  ⟨⟨5155488474,91638474,378154291,431734422⟩,⟨5250699707,92344302,378890359,437083113⟩⟩,
  ⟨⟨5164324113,91729853,378185599,431711203⟩,⟨5260981238,92447970,378923215,437058257⟩⟩,
  ⟨⟨5173150937,91821220,378217077,431687636⟩,⟨5271261048,92551713,378956276,437033107⟩⟩,
  ⟨⟨5181968896,91912574,378248725,431663722⟩,⟨5281539222,92655531,378989541,437007664⟩⟩,
  ⟨⟨5190777941,92003915,378280543,431639461⟩,⟨5291815843,92759425,379023011,436981928⟩⟩,
  ⟨⟨5199578020,92095243,378312530,431614853⟩,⟨5302090996,92863394,379056684,436955900⟩⟩,
  ⟨⟨5208369084,92186558,378344686,431589899⟩,⟨5312364765,92967439,379090561,436929580⟩⟩,
  ⟨⟨5217151083,92277860,378377010,431564599⟩,⟨5322637233,93071560,379124641,436902969⟩⟩,
  ⟨⟨5225923968,92369149,378409502,431538953⟩,⟨5332908486,93175757,379158924,436876068⟩⟩,
  ⟨⟨5234687689,92460424,378442162,431512961⟩,⟨5343178608,93280031,379193410,436848877⟩⟩,
  ⟨⟨5243442194,92551686,378474989,431486624⟩,⟨5353447683,93384382,379228099,436821396⟩⟩,
  ⟨⟨5252187434,92642934,378507983,431459942⟩,⟨5363715797,93488810,379262990,436793626⟩⟩,
  ⟨⟨5260923359,92734168,378541143,431432915⟩,⟨5373983034,93593316,379298083,436765568⟩⟩,
  ⟨⟨5269649917,92825388,378574469,431405543⟩,⟨5384249481,93697900,379333378,436737222⟩⟩,
  ⟨⟨5278367058,92916593,378607960,431377827⟩,⟨5394515223,93802562,379368874,436708589⟩⟩,
  ⟨⟨5287074731,93007784,378641616,431349767⟩,⟨5404780346,93907303,379404571,436679669⟩⟩,
  ⟨⟨5295772886,93098960,378675436,431321363⟩,⟨5415044937,94012123,379440469,436650463⟩⟩,
  ⟨⟨5304461471,93190120,378709420,431292616⟩,⟨5425309083,94117023,379476568,436620971⟩⟩,
  ⟨⟨5313140434,93281265,378743568,431263525⟩,⟨5435572871,94222003,379512867,436591194⟩⟩,
  ⟨⟨5321809724,93372394,378777879,431234091⟩,⟨5445836389,94327063,379549366,436561132⟩⟩,
  ⟨⟨5330469288,93463507,378812353,431204314⟩,⟨5456099724,94432204,379586065,436530786⟩⟩,
  ⟨⟨5339119075,93554604,378846989,431174194⟩,⟨5466362964,94537426,379622964,436500157⟩⟩,
  ⟨⟨5347759031,93645684,378881787,431143732⟩,⟨5476626198,94642730,379660062,436469245⟩⟩,
  ⟨⟨5356389104,93736747,378916746,431112928⟩,⟨5486889516,94748116,379697359,436438050⟩⟩,
  ⟨⟨5365009241,93827793,378951866,431081782⟩,⟨5497153006,94853585,379734855,436406573⟩⟩,
  ⟨⟨5373619389,93918821,378987146,431050294⟩,⟨5507416760,94959138,379772550,436374815⟩⟩,
  ⟨⟨5382219493,94009831,379022586,431018464⟩,⟨5517680869,95064775,379810443,436342776⟩⟩,
  ⟨⟨5390809499,94100823,379058186,430986293⟩,⟨5527945424,95170496,379848535,436310457⟩⟩,
  ⟨⟨5399389352,94191796,379093945,430953781⟩,⟨5538210516,95276302,379886825,436277859⟩⟩,
  ⟨⟨5407958997,94282750,379129862,430920928⟩,⟨5548476238,95382193,379925312,436244982⟩⟩,
  ⟨⟨5416518380,94373684,379165937,430887734⟩,⟨5558742682,95488171,379963997,436211826⟩⟩,
  ⟨⟨5425067443,94464598,379202170,430854199⟩,⟨5569009943,95594235,380002879,436178392⟩⟩,
  ⟨⟨5433606131,94555492,379238560,430820324⟩,⟨5579278114,95700387,380041958,436144681⟩⟩,
  ⟨⟨5442134387,94646365,379275107,430786108⟩,⟨5589547291,95806626,380081234,436110693⟩⟩,
  ⟨⟨5450652154,94737217,379311810,430751552⟩,⟨5599817568,95912954,380120707,436076429⟩⟩,
  ⟨⟨5459159374,94828047,379348669,430716657⟩,⟨5610089041,96019371,380160376,436041890⟩⟩,
  ⟨⟨5467655989,94918855,379385684,430681422⟩,⟨5620361807,96125878,380200242,436007076⟩⟩,
  ⟨⟨5476141940,95009640,379422854,430645847⟩,⟨5630635963,96232475,380240304,435971987⟩⟩,
  ⟨⟨5484617167,95100402,379460178,430609933⟩,⟨5640911607,96339164,380280561,435936624⟩⟩,
  ⟨⟨5493081611,95191141,379497656,430573680⟩,⟨5651188838,96445944,380321014,435900988⟩⟩,
  ⟨⟨5501535212,95281856,379535288,430537088⟩,⟨5661467755,96552817,380361663,435865080⟩⟩,
  ⟨⟨5509977909,95372546,379573073,430500157⟩,⟨5671748459,96659783,380402507,435828900⟩⟩,
  ⟨⟨5518409640,95463211,379611010,430462887⟩,⟨5682031050,96766843,380443546,435792448⟩⟩,
  ⟨⟨5526830343,95553850,379649100,430425278⟩,⟨5692315631,96873998,380484780,435755725⟩⟩,
  ⟨⟨5535239955,95644463,379687341,430387331⟩,⟨5702602304,96981248,380526208,435718732⟩⟩,
  ⟨⟨5543638414,95735050,379725733,430349046⟩,⟨5712891172,97088594,380567831,435681469⟩⟩,
  ⟨⟨5552025656,95825609,379764276,430310422⟩,⟨5723182340,97196037,380609648,435643937⟩⟩,
  ⟨⟨5560401616,95916140,379802969,430271460⟩,⟨5733475912,97303578,380651659,435606137⟩⟩,
  ⟨⟨5568766228,96006643,379841812,430232161⟩,⟨5743771996,97411218,380693864,435568069⟩⟩,
  ⟨⟨5577119427,96097117,379880805,430192524⟩,⟨5754070698,97518957,380736263,435529734⟩⟩,
  ⟨⟨5585461146,96187562,379919946,430152549⟩,⟨5764372126,97626796,380778856,435491132⟩⟩,
  ⟨⟨5593791318,96277977,379959236,430112237⟩,⟨5774676388,97734736,380821642,435452264⟩⟩,
  ⟨⟨5602109876,96368361,379998674,430071587⟩,⟨5784983594,97842778,380864621,435413131⟩⟩,
  ⟨⟨5610416750,96458714,380038259,430030600⟩,⟨5795293855,97950922,380907793,435373733⟩⟩,
  ⟨⟨5618711872,96549035,380077991,429989276⟩,⟨5805607282,98059170,380951158,435334071⟩⟩,
  ⟨⟨5626995172,96639323,380117869,429947615⟩,⟨5815923987,98167522,380994716,435294146⟩⟩,
  ⟨⟨5635266578,96729578,380157893,429905616⟩,⟨5826244085,98275980,381038467,435253958⟩⟩,
  ⟨⟨5643526018,96819799,380198063,429863281⟩,⟨5836567691,98384544,381082410,435213507⟩⟩,
  ⟨⟨5651773420,96909985,380238378,429820609⟩,⟨5846894920,98493215,381126546,435172795⟩⟩,
  ⟨⟨5660008710,97000136,380278837,429777600⟩,⟨5857225889,98601994,381170874,435131822⟩⟩,
  ⟨⟨5668231813,97090252,380319440,429734254⟩,⟨5867560717,98710881,381215394,435090589⟩⟩,
  ⟨⟨5676442656,97180331,380360187,429690572⟩,⟨5877899521,98819878,381260106,435049096⟩⟩,
  ⟨⟨5684641162,97270373,380401077,429646553⟩,⟨5888242421,98928986,381305010,435007344⟩⟩,
  ⟨⟨5692827255,97360377,380442110,429602198⟩,⟨5898589538,99038206,381350105,434965333⟩⟩,
  ⟨⟨5701000858,97450342,380483285,429557506⟩,⟨5908940994,99147539,381395392,434923065⟩⟩,
  ⟨⟨5709161892,97540268,380524601,429512478⟩,⟨5919296914,99256985,381440870,434880540⟩⟩,
  ⟨⟨5717310278,97630154,380566058,429467114⟩,⟨5929657422,99366546,381486540,434837758⟩⟩,
  ⟨⟨5725445935,97719999,380607656,429421414⟩,⟨5940022644,99476223,381532401,434794720⟩⟩,
  ⟨⟨5733568782,97809803,380649394,429375378⟩,⟨5950392707,99586017,381578453,434751427⟩⟩,
  ⟨⟨5741678738,97899564,380691271,429329005⟩,⟨5960767740,99695928,381624696,434707880⟩⟩,
  ⟨⟨5749775719,97989282,380733287,429282296⟩,⟨5971147873,99805958,381671130,434664079⟩⟩,
  ⟨⟨5757859641,98078956,380775442,429235251⟩,⟨5981533236,99916108,381717754,434620025⟩⟩,
  ⟨⟨5765930420,98168586,380817735,429187870⟩,⟨5991923961,100026379,381764569,434575718⟩⟩,
  ⟨⟨5773987970,98258170,380860165,429140153⟩,⟨6002320183,100136773,381811575,434531160⟩⟩,
  ⟨⟨5782032203,98347708,380902732,429092100⟩,⟨6012722037,100247290,381858771,434486350⟩⟩,
  ⟨⟨5790063032,98437199,380945436,429043711⟩,⟨6023129660,100357931,381906157,434441290⟩⟩,
  ⟨⟨5798080368,98526642,380988276,428994986⟩,⟨6033543189,100468698,381953734,434395980⟩⟩,
  ⟨⟨5806084120,98616037,381031251,428945925⟩,⟨6043962764,100579592,382001501,434350421⟩⟩,
  ⟨⟨5814074199,98705382,381074361,428896528⟩,⟨6054388526,100690614,382049458,434304614⟩⟩,
  ⟨⟨5822050511,98794677,381117606,428846795⟩,⟨6064820617,100801765,382097605,434258559⟩⟩,
  ⟨⟨5830012964,98883921,381160985,428796726⟩,⟨6075259181,100913046,382145942,434212257⟩⟩,
  ⟨⟨5837961464,98973112,381204497,428746321⟩,⟨6085704362,101024459,382194469,434165709⟩⟩,
  ⟨⟨5845895914,99062250,381248142,428695580⟩,⟨6096156309,101136004,382243186,434118915⟩⟩,
  ⟨⟨5853816218,99151335,381291919,428644503⟩,⟨6106615168,101247683,382292092,434071877⟩⟩,
  ⟨⟨5861722279,99240365,381335828,428593090⟩,⟨6117081090,101359498,382341188,434024595⟩⟩,
  ⟨⟨5869613999,99329339,381379868,428541341⟩,⟨6127554228,101471449,382390474,433977069⟩⟩,
  ⟨⟨5877491276,99418256,381424039,428489256⟩,⟨6138034734,101583538,382439949,433929300⟩⟩,
  ⟨⟨5885354009,99507116,381468340,428436834⟩,⟨6148522763,101695766,382489614,433881289⟩⟩,
  ⟨⟨5893202096,99595917,381512771,428384076⟩,⟨6159018472,101808135,382539469,433833037⟩⟩,
  ⟨⟨5901035432,99684659,381557331,428330982⟩,⟨6169522019,101920645,382589513,433784545⟩⟩,
  ⟨⟨5908853914,99773340,381602020,428277551⟩,⟨6180033564,102033299,382639747,433735813⟩⟩,
  ⟨⟨5916657434,99861960,381646837,428223784⟩,⟨6190553269,102146097,382690170,433686842⟩⟩,
  ⟨⟨5924445885,99950517,381691781,428169680⟩,⟨6201081297,102259041,382740782,433637632⟩⟩,
  ⟨⟨5932219158,100039011,381736852,428115239⟩,⟨6211617814,102372133,382791584,433588185⟩⟩,
  ⟨⟨5939977143,100127440,381782050,428060462⟩,⟨6222162988,102485374,382842575,433538501⟩⟩,
  ⟨⟨5947719729,100215804,381827374,428005348⟩,⟨6232716988,102598765,382893756,433488581⟩⟩,
  ⟨⟨5955446802,100304101,381872823,427949897⟩,⟨6243279985,102712308,382945126,433438426⟩⟩,
  ⟨⟨5963158248,100392331,381918397,427894109⟩,⟨6253852153,102826004,382996685,433388036⟩⟩,
  ⟨⟨5970853953,100480492,381964095,427837983⟩,⟨6264433666,102939855,383048434,433337412⟩⟩,
  ⟨⟨5978533799,100568583,382009917,427781520⟩,⟨6275024702,103053862,383100372,433286555⟩⟩,
  ⟨⟨5986197667,100656603,382055862,427724719⟩,⟨6285625439,103168027,383152499,433235466⟩⟩,
  ⟨⟨5993845438,100744552,382101929,427667581⟩,⟨6296236059,103282351,383204816,433184146⟩⟩,
  ⟨⟨6001476991,100832427,382148118,427610105⟩,⟨6306856745,103396836,383257322,433132595⟩⟩,
  ⟨⟨6009092202,100920228,382194429,427552291⟩,⟨6317487683,103511484,383310018,433080814⟩⟩,
  ⟨⟨6016690947,101007954,382240861,427494139⟩,⟨6328129060,103626296,383362903,433028804⟩⟩,
  ⟨⟨6024273101,101095603,382287413,427435649⟩,⟨6338781066,103741274,383415978,432976566⟩⟩,
  ⟨⟨6031838536,101183175,382334084,427376820⟩,⟨6349443893,103856420,383469242,432924100⟩⟩,
  ⟨⟨6039387124,101270668,382380875,427317653⟩,⟨6360117737,103971735,383522696,432871407⟩⟩,
  ⟨⟨6046918734,101358081,382427784,427258147⟩,⟨6370802793,104087221,383576339,432818489⟩⟩,
  ⟨⟨6054433235,101445412,382474811,427198302⟩,⟨6381499261,104202880,383630172,432765345⟩⟩,
  ⟨⟨6061930493,101532661,382521955,427138118⟩,⟨6392207342,104318713,383684195,432711977⟩⟩,
  ⟨⟨6069410372,101619826,382569216,427077594⟩,⟨6402927240,104434722,383738408,432658386⟩⟩,
  ⟨⟨6076872735,101706906,382616593,427016730⟩,⟨6413659160,104550910,383792810,432604572⟩⟩,
  ⟨⟨6084317444,101793900,382664086,426955527⟩,⟨6424403313,104667277,383847402,432550536⟩⟩,
  ⟨⟨6091744360,101880806,382711694,426893983⟩,⟨6435159909,104783826,383902184,432496279⟩⟩,
  ⟨⟨6099153340,101967623,382759416,426832099⟩,⟨6445929161,104900559,383957157,432441802⟩⟩,
  ⟨⟨6106544239,102054350,382807252,426769874⟩,⟨6456711287,105017477,384012320,432387106⟩⟩,
  ⟨⟨6113916912,102140985,382855201,426707309⟩,⟨6467506505,105134583,384067673,432332192⟩⟩,
  ⟨⟨6121271212,102227527,382903262,426644402⟩,⟨6478315038,105251878,384123217,432277060⟩⟩,
  ⟨⟨6128606989,102313975,382951435,426581154⟩,⟨6489137111,105369364,384178951,432221711⟩⟩,
  ⟨⟨6135924093,102400328,382999720,426517564⟩,⟨6499972950,105487044,384234876,432166147⟩⟩,
  ⟨⟨6143222372,102486583,383048115,426453632⟩,⟨6510822785,105604919,384290992,432110368⟩⟩,
  ⟨⟨6150501670,102572740,383096620,426389358⟩,⟨6521686850,105722992,384347298,432054375⟩⟩,
  ⟨⟨6157761832,102658797,383145235,426324741⟩,⟨6532565382,105841264,384403795,431998168⟩⟩,
  ⟨⟨6165002699,102744753,383193959,426259781⟩,⟨6543458617,105959738,384460484,431941749⟩⟩,
  ⟨⟨6172224111,102830606,383242791,426194478⟩,⟨6554366798,106078415,384517364,431885119⟩⟩,
  ⟨⟨6179425905,102916355,383291730,426128831⟩,⟨6565290169,106197298,384574435,431828278⟩⟩,
  ⟨⟨6186607918,103001998,383340776,426062840⟩,⟨6576228979,106316389,384631698,431771228⟩⟩,
  ⟨⟨6193769983,103087534,383389928,425996505⟩,⟨6587183479,106435691,384689153,431713969⟩⟩,
  ⟨⟨6200911932,103172961,383439186,425929825⟩,⟨6598153924,106555205,384746800,431656502⟩⟩,
  ⟨⟨6208033594,103258277,383488549,425862800⟩,⟨6609140570,106674934,384804639,431598828⟩⟩,
  ⟨⟨6215134796,103343481,383538016,425795430⟩,⟨6620143678,106794880,384862670,431540949⟩⟩,
  ⟨⟨6222215364,103428572,383587587,425727714⟩,⟨6631163513,106915046,384920894,431482865⟩⟩,
  ⟨⟨6229275122,103513548,383637261,425659652⟩,⟨6642200342,107035434,384979310,431424577⟩⟩,
  ⟨⟨6236313891,103598407,383687037,425591243⟩,⟨6653254437,107156046,385037919,431366086⟩⟩,
  ⟨⟨6243331490,103683147,383736915,425522487⟩,⟨6664326072,107276885,385096721,431307393⟩⟩,
  ⟨⟨6250327736,103767767,383786894,425453384⟩,⟨6675415525,107397953,385155717,431248498⟩⟩,
  ⟨⟨6257302442,103852266,383836973,425383933⟩,⟨6686523077,107519252,385214906,431189403⟩⟩,
  ⟨⟨6264255422,103936641,383887151,425314133⟩,⟨6697649013,107640786,385274289,431130109⟩⟩,
  ⟨⟨6271186485,104020891,383937428,425243984⟩,⟨6708793624,107762556,385333866,431070617⟩⟩,
  ⟨⟨6278095439,104105014,383987804,425173486⟩,⟨6719957202,107884566,385393637,431010928⟩⟩,
  ⟨⟨6284982089,104189008,384038277,425102638⟩,⟨6731140043,108006818,385453603,430951042⟩⟩,
  ⟨⟨6291846238,104272872,384088847,425031440⟩,⟨6742342448,108129314,385513764,430890961⟩⟩,
  ⟨⟨6298687686,104356604,384139513,424959891⟩,⟨6753564721,108252058,385574120,430830686⟩⟩,
  ⟨⟨6305506232,104440201,384190274,424887990⟩,⟨6764807172,108375052,385634671,430770218⟩⟩,
  ⟨⟨6312301671,104523662,384241130,424815737⟩,⟨6776070113,108498299,385695418,430709558⟩⟩,
  ⟨⟨6319073795,104606986,384292080,424743132⟩,⟨6787353862,108621801,385756361,430648707⟩⟩,
  ⟨⟨6325822396,104690170,384343123,424670174⟩,⟨6798658738,108745562,385817500,430587666⟩⟩,
  ⟨⟨6332547262,104773212,384394259,424596862⟩,⟨6809985067,108869585,385878835,430526436⟩⟩,
  ⟨⟨6339248178,104856111,384445487,424523196⟩,⟨6821333180,108993872,385940367,430465018⟩⟩,
  ⟨⟨6345924928,104938864,384496806,424449175⟩,⟨6832703410,109118426,386002096,430403413⟩⟩,
  ⟨⟨6352577291,105021470,384548215,424374798⟩,⟨6844096095,109243251,386064023,430341622⟩⟩,
  ⟨⟨6359205045,105103926,384599714,424300065⟩,⟨6855511580,109368349,386126148,430279646⟩⟩,
  ⟨⟨6365807964,105186230,384651302,424224975⟩,⟨6866950211,109493724,386188471,430217487⟩⟩,
  ⟨⟨6372385820,105268381,384702978,424149528⟩,⟨6878412342,109619379,386250992,430155145⟩⟩,
  ⟨⟨6378938384,105350376,384754741,424073723⟩,⟨6889898331,109745317,386313712,430092622⟩⟩,
  ⟨⟨6385465421,105432213,384806591,423997559⟩,⟨6901408541,109871541,386376632,430029918⟩⟩,
  ⟨⟨6391966694,105513890,384858527,423921036⟩,⟨6912943338,109998054,386439751,429967035⟩⟩,
  ⟨⟨6398441964,105595405,384910548,423844153⟩,⟨6924503094,110124860,386503070,429903974⟩⟩,
  ⟨⟨6404890989,105676756,384962653,423766909⟩,⟨6936088187,110251962,386566590,429840736⟩⟩,
  ⟨⟨6411313524,105757941,385014841,423689303⟩,⟨6947698999,110379364,386630311,429777322⟩⟩,
  ⟨⟨6417709322,105838957,385067112,423611335⟩,⟨6959335920,110507069,386694233,429713733⟩⟩,
  ⟨⟨6424078131,105919802,385119465,423533004⟩,⟨6970999344,110635081,386758357,429649971⟩⟩,
  ⟨⟨6430419696,106000474,385171899,423454309⟩,⟨6982689670,110763403,386822683,429586037⟩⟩,
  ⟨⟨6436733761,106080970,385224413,423375249⟩,⟨6994407302,110892039,386887212,429521931⟩⟩,
  ⟨⟨6443020065,106161288,385277007,423295824⟩,⟨7006152651,111020992,386951944,429457656⟩⟩,
  ⟨⟨6449278343,106241426,385329679,423216032⟩,⟨7017926133,111150266,387016879,429393212⟩⟩,
  ⟨⟨6455508330,106321381,385382429,423135873⟩,⟨7029728169,111279865,387082018,429328600⟩⟩,
  ⟨⟨6461709756,106401151,385435256,423055346⟩,⟨7041559188,111409793,387147362,429263822⟩⟩,
  ⟨⟨6467882347,106480734,385488160,422974450⟩,⟨7053419624,111540054,387212911,429198879⟩⟩,
  ⟨⟨6474025827,106560127,385541139,422893184⟩,⟨7065309917,111670651,387278666,429133772⟩⟩,
  ⟨⟨6480139915,106639327,385594192,422811547⟩,⟨7077230512,111801589,387344627,429068502⟩⟩,
  ⟨⟨6486224328,106718332,385647319,422729539⟩,⟨7089181864,111932872,387410794,429003071⟩⟩,
  ⟨⟨6492278780,106797140,385700519,422647158⟩,⟨7101164432,112064504,387477169,428937480⟩⟩,
  ⟨⟨6498302980,106875747,385753791,422564404⟩,⟨7113178682,112196489,387543752,428871730⟩⟩,
  ⟨⟨6504296633,106954152,385807134,422481275⟩,⟨7125225087,112328831,387610543,428805823⟩⟩,
  ⟨⟨6510259443,107032351,385860547,422397770⟩,⟨7137304126,112461534,387677543,428739760⟩⟩,
  ⟨⟨6516191109,107110342,385914029,422313889⟩,⟨7149416284,112594603,387744752,428673542⟩⟩,
  ⟨⟨6522091327,107188122,385967580,422229630⟩,⟨7161562056,112728043,387812172,428607170⟩⟩,
  ⟨⟨6527959787,107265688,386021198,422144992⟩,⟨7173741943,112861858,387879802,428540646⟩⟩,
  ⟨⟨6533796178,107343038,386074883,422059975⟩,⟨7185956454,112996052,387947644,428473971⟩⟩,
  ⟨⟨6539600184,107420169,386128633,421974577⟩,⟨7198206104,113130630,388015698,428407146⟩⟩,
  ⟨⟨6545371486,107497078,386182448,421888797⟩,⟨7210491416,113265597,388083965,428340173⟩⟩,
  ⟨⟨6551109761,107573762,386236327,421802634⟩,⟨7222812921,113400957,388152445,428273053⟩⟩,
  ⟨⟨6556814681,107650218,386290269,421716086⟩,⟨7235171157,113536716,388221139,428205788⟩⟩,
  ⟨⟨6562485915,107726443,386344273,421629153⟩,⟨7247566672,113672878,388290048,428138379⟩⟩,
  ⟨⟨6568123128,107802434,386398338,421541833⟩,⟨7260000020,113809448,388359173,428070828⟩⟩,
  ⟨⟨6573725979,107878188,386452463,421454125⟩,⟨7272471764,113946432,388428514,428003135⟩⟩,
  ⟨⟨6579294125,107953702,386506647,421366028⟩,⟨7284982476,114083834,388498072,427935303⟩⟩,
  ⟨⟨6584827218,108028973,386560889,421277540⟩,⟨7297532736,114221660,388567848,427867332⟩⟩,
  ⟨⟨6590324906,108103998,386615188,421188661⟩,⟨7310123134,114359915,388637842,427799225⟩⟩,
  ⟨⟨6595786834,108178774,386669544,421099389⟩,⟨7322754267,114498604,388708056,427730982⟩⟩,
  ⟨⟨6601212642,108253297,386723955,421009722⟩,⟨7335426741,114637733,388778490,427662605⟩⟩,
  ⟨⟨6606601965,108327564,386778420,420919659⟩,⟨7348141172,114777307,388849145,427594096⟩⟩,
  ⟨⟨6611954433,108401572,386832938,420829199⟩,⟨7360898185,114917332,388920022,427525456⟩⟩,
  ⟨⟨6617269672,108475318,386887508,420738341⟩,⟨7373698415,115057814,388991121,427456687⟩⟩,
  ⟨⟨6622547306,108548798,386942129,420647083⟩,⟨7386542508,115198759,389062444,427387790⟩⟩,
  ⟨⟨6627786952,108622009,386996800,420555423⟩,⟨7399431119,115340172,389133992,427318767⟩⟩,
  ⟨⟨6632988222,108694947,387051521,420463360⟩,⟨7412364912,115482059,389205765,427249619⟩⟩,
  ⟨⟨6638150724,108767609,387106290,420370893⟩,⟨7425344559,115624427,389277764,427180348⟩⟩,
  ⟨⟨6643274062,108839992,387161105,420278019⟩,⟨7438370747,115767281,389349990,427110956⟩⟩,
  ⟨⟨6648357836,108912091,387215966,420184738⟩,⟨7451444172,115910628,389422445,427041444⟩⟩,
  ⟨⟨6653401638,108983904,387270872,420091048⟩,⟨7464565541,116054474,389495129,426971813⟩⟩,
  ⟨⟨6658405059,109055426,387325822,419996947⟩,⟨7477735571,116198826,389568043,426902066⟩⟩,
  ⟨⟨6663367682,109126654,387380814,419902433⟩,⟨7490954990,116343690,389641188,426832204⟩⟩,
  ⟨⟨6668289086,109197584,387435848,419807505⟩,⟨7504224540,116489073,389714565,426762229⟩⟩,
  ⟨⟨6673168846,109268213,387490922,419712161⟩,⟨7517544972,116634982,389788175,426692142⟩⟩,
  ⟨⟨6678006532,109338536,387546036,419616399⟩,⟨7530917050,116781423,389862020,426621945⟩⟩,
  ⟨⟨6682801707,109408550,387601188,419520218⟩,⟨7544341549,116928404,389936100,426551640⟩⟩,
  ⟨⟨6687553930,109478251,387656377,419423616⟩,⟨7557819258,117075931,390010417,426481228⟩⟩,
  ⟨⟨6692262754,109547635,387711602,419326591⟩,⟨7571350977,117224012,390084971,426410712⟩⟩,
  ⟨⟨6696927729,109616698,387766861,419229141⟩,⟨7584937519,117372654,390159764,426340093⟩⟩,
  ⟨⟨6701548398,109685435,387822154,419131264⟩,⟨7598579711,117521865,390234797,426269372⟩⟩,
  ⟨⟨6706124296,109753843,387877479,419032958⟩,⟨7612278393,117671652,390310071,426198552⟩⟩,
  ⟨⟨6710654957,109821918,387932835,418934221⟩,⟨7626034419,117822023,390385587,426127634⟩⟩,
  ⟨⟨6715139908,109889655,387988221,418835051⟩,⟨7639848656,117972985,390461347,426056621⟩⟩,
  ⟨⟨6719578668,109957050,388043636,418735447⟩,⟨7653721984,118124547,390537352,425985514⟩⟩,
  ⟨⟨6723970752,110024099,388099078,418635406⟩,⟨7667655299,118276716,390613603,425914314⟩⟩,
  ⟨⟨6728315670,110090797,388154547,418534926⟩,⟨7681649510,118429501,390690101,425843024⟩⟩,
  ⟨⟨6732612926,110157141,388210041,418434005⟩,⟨7695705542,118582910,390766848,425771646⟩⟩,
  ⟨⟨6736862018,110223125,388265558,418332640⟩,⟨7709824334,118736952,390843845,425700182⟩⟩,
  ⟨⟨6741062437,110288745,388321098,418230830⟩,⟨7724006844,118891635,390921094,425628633⟩⟩,
  ⟨⟨6745213667,110353997,388376659,418128572⟩,⟨7738254042,119046968,390998596,425557001⟩⟩,
  ⟨⟨6749315189,110418876,388432240,418025864⟩,⟨7752566915,119202959,391076352,425485289⟩⟩,
  ⟨⟨6753366477,110483378,388487840,417922703⟩,⟨7766946466,119359618,391154364,425413498⟩⟩,
  ⟨⟨6757366998,110547497,388543457,417819087⟩,⟨7781393715,119516954,391232633,425341631⟩⟩,
  ⟨⟨6761316213,110611229,388599090,417715014⟩,⟨7795909699,119674976,391311161,425269689⟩⟩,
  ⟨⟨6765213577,110674569,388654738,417610481⟩,⟨7810495473,119833694,391389949,425197674⟩⟩,
  ⟨⟨6769058537,110737513,388710399,417505486⟩,⟨7825152109,119993118,391468999,425125589⟩⟩,
  ⟨⟨6772850537,110800055,388766072,417400026⟩,⟨7839880698,120153257,391548312,425053436⟩⟩,
  ⟨⟨6776589012,110862190,388821755,417294098⟩,⟨7854682349,120314121,391627890,424981216⟩⟩,
  ⟨⟨6780273390,110923914,388877447,417187700⟩,⟨7869558190,120475720,391707735,424908932⟩⟩,
  ⟨⟨6783903093,110985221,388933147,417080830⟩,⟨7884509368,120638065,391787848,424836586⟩⟩,
  ⟨⟨6787477538,111046106,388988854,416973484⟩,⟨7899537049,120801166,391868231,424764180⟩⟩,
  ⟨⟨6790996132,111106564,389044565,416865660⟩,⟨7914642419,120965034,391948886,424691716⟩⟩,
  ⟨⟨6794458277,111166589,389100280,416757355⟩,⟨7929826685,121129679,392029814,424619197⟩⟩,
  ⟨⟨6797863367,111226177,389155997,416648565⟩,⟨7945091074,121295113,392111017,424546624⟩⟩,
  ⟨⟨6801210791,111285322,389211714,416539288⟩,⟨7960436835,121461347,392192498,424474000⟩⟩,
  ⟨⟨6804499928,111344018,389267431,416429521⟩,⟨7975865239,121628392,392274258,424401327⟩⟩,
  ⟨⟨6807730151,111402260,389323145,416319261⟩,⟨7991377576,121796260,392356298,424328608⟩⟩,
  ⟨⟨6810900828,111460042,389378855,416208505⟩,⟨8006975163,121964963,392438621,424255845⟩⟩,
  ⟨⟨6814011316,111517359,389434560,416097250⟩,⟨8022659339,122134513,392521229,424183040⟩⟩,
  ⟨⟨6817060966,111574205,389490258,415985493⟩,⟨8038431465,122304922,392604124,424110195⟩⟩,
  ⟨⟨6820049122,111630574,389545947,415873230⟩,⟨8054292926,122476202,392687307,424037313⟩⟩,
  ⟨⟨6822975120,111686461,389601626,415760458⟩,⟨8070245133,122648366,392770781,423964396⟩⟩,
  ⟨⟨6825838290,111741859,389657293,415647173⟩,⟨8086289520,122821427,392854548,423891447⟩⟩,
  ⟨⟨6828637952,111796763,389712947,415533373⟩,⟨8102427549,122995398,392938610,423818468⟩⟩,
  ⟨⟨6831373419,111851166,389768586,415419053⟩,⟨8118660706,123170292,393022970,423745461⟩⟩,
  ⟨⟨6834043994,111905063,389824209,415304210⟩,⟨8134990504,123346123,393107629,423672429⟩⟩,
  ⟨⟨6836648976,111958447,389879814,415188841⟩,⟨8151418483,123522905,393192590,423599375⟩⟩,
  ⟨⟨6839187654,112011312,389935399,415072941⟩,⟨8167946211,123700652,393277855,423526301⟩⟩,
  ⟨⟨6841659308,112063651,389990962,414956507⟩,⟨8184575286,123879378,393363426,423453209⟩⟩,
  ⟨⟨6844063210,112115459,390046502,414839536⟩,⟨8201307335,124059098,393449306,423380102⟩⟩,
  ⟨⟨6846398625,112166729,390102017,414722023⟩,⟨8218144013,124239827,393535497,423306983⟩⟩,
  ⟨⟨6848664809,112217454,390157506,414603964⟩,⟨8235087007,124421579,393622002,423233855⟩⟩,
  ⟨⟨6850861009,112267628,390212966,414485356⟩,⟨8252138033,124604370,393708823,423160720⟩⟩,
  ⟨⟨6852986465,112317244,390268396,414366194⟩,⟨8269298839,124788216,393795963,423087581⟩⟩,
  ⟨⟨6855040406,112366295,390323794,414246474⟩,⟨8286571207,124973133,393883424,423014440⟩⟩,
  ⟨⟨6857022053,112414775,390379159,414126192⟩,⟨8303956952,125159137,393971209,422941300⟩⟩,
  ⟨⟨6858930620,112462676,390434488,414005343⟩,⟨8321457922,125346244,394059321,422868164⟩⟩,
  ⟨⟨6860765309,112509992,390489780,413883923⟩,⟨8339075998,125534472,394147762,422795035⟩⟩,
  ⟨⟨6862525316,112556716,390545033,413761928⟩,⟨8356813100,125723837,394236535,422721916⟩⟩,
  ⟨⟨6864209827,112602840,390600245,413639352⟩,⟨8374671181,125914357,394325643,422648809⟩⟩,
  ⟨⟨6865818018,112648358,390655414,413516192⟩,⟨8392652232,126106050,394415089,422575717⟩⟩,
  ⟨⟨6867349058,112693262,390710538,413392442⟩,⟨8410758282,126298934,394504876,422502644⟩⟩,
  ⟨⟨6868802104,112737544,390765616,413268098⟩,⟨8428991400,126493027,394595007,422429592⟩⟩,
  ⟨⟨6870176303,112781198,390820645,413143155⟩,⟨8447353692,126688349,394685485,422356564⟩⟩,
  ⟨⟨6871470796,112824215,390875623,413017608⟩,⟨8465847308,126884918,394776313,422283563⟩⟩,
  ⟨⟨6872684710,112866588,390930549,412891452⟩,⟨8484474437,127082754,394867495,422210592⟩⟩,
  ⟨⟨6873817165,112908310,390985420,412764681⟩,⟨8503237309,127281877,394959033,422137654⟩⟩,
  ⟨⟨6874867271,112949373,391040235,412637290⟩,⟨8522138202,127482308,395050931,422064753⟩⟩,
  ⟨⟨6875834129,112989769,391094991,412509274⟩,⟨8541179435,127684067,395143192,421991891⟩⟩,
  ⟨⟨6876716829,113029490,391149687,412380628⟩,⟨8560363375,127887175,395235820,421919072⟩⟩,
  ⟨⟨6877514450,113068528,391204320,412251345⟩,⟨8579692433,128091653,395328818,421846298⟩⟩,
  ⟨⟨6878226063,113106874,391258889,412121421⟩,⟨8599169067,128297524,395422190,421773573⟩⟩,
  ⟨⟨6878850725,113144521,391313391,411990849⟩,⟨8618795786,128504810,395515939,421700900⟩⟩,
  ⟨⟨6879387486,113181461,391367824,411859623⟩,⟨8638575149,128713533,395610069,421628283⟩⟩,
  ⟨⟨6879835385,113217685,391422186,411727738⟩,⟨8658509765,128923717,395704583,421555725⟩⟩,
  ⟨⟨6880193451,113253184,391476474,411595187⟩,⟨8678602295,129135386,395799486,421483229⟩⟩,
  ⟨⟨6880460700,113287950,391530687,411461964⟩,⟨8698855457,129348564,395894781,421410798⟩⟩,
  ⟨⟨6880636139,113321975,391584822,411328063⟩,⟨8719272022,129563275,395990473,421338436⟩⟩,
  ⟨⟨6880718764,113355250,391638877,411193477⟩,⟨8739854817,129779545,396086565,421266146⟩⟩,
  ⟨⟨6880707452,113387762,391692850,411058199⟩,⟨8760606728,129997399,396183062,421193932⟩⟩,
  ⟨⟨6880600346,113419479,391746736,410922223⟩,⟨8781530699,130216864,396279967,421121801⟩⟩,
  ⟨⟨6880396364,113450392,391800533,410785542⟩,⟨8802629740,130437966,396377285,421049756⟩⟩,
  ⟨⟨6880094412,113480492,391854238,410648149⟩,⟨8823906923,130660732,396475021,420977802⟩⟩,
  ⟨⟨6879693384,113509769,391907849,410510037⟩,⟨8845365383,130885191,396573179,420905941⟩⟩,
  ⟨⟨6879192162,113538215,391961364,410371198⟩,⟨8867008323,131111370,396671763,420834178⟩⟩,
  ⟨⟨6878589620,113565820,392014780,410231625⟩,⟨8888839010,131339299,396770778,420762516⟩⟩,
  ⟨⟨6877884619,113592575,392068094,410091311⟩,⟨8910860782,131569007,396870229,420690959⟩⟩,
  ⟨⟨6877076009,113618469,392121304,409950248⟩,⟨8933077048,131800524,396970120,420619511⟩⟩,
  ⟨⟨6876162628,113643494,392174408,409808427⟩,⟨8955491289,132033881,397070456,420548176⟩⟩,
  ⟨⟨6875143302,113667639,392227403,409665841⟩,⟨8978107059,132269110,397171243,420476957⟩⟩,
  ⟨⟨6874016845,113690895,392280287,409522482⟩,⟨9000927990,132506243,397272485,420405859⟩⟩,
  ⟨⟨6872782061,113713251,392333056,409378342⟩,⟨9023957793,132745312,397374188,420334886⟩⟩,
  ⟨⟨6871437739,113734698,392385709,409233411⟩,⟨9047200258,132986351,397476357,420264041⟩⟩,
  ⟨⟨6869982658,113755225,392438242,409087682⟩,⟨9070659257,133229394,397578997,420193329⟩⟩,
  ⟨⟨6868415584,113774821,392490653,408941145⟩,⟨9094338748,133474476,397682114,420122754⟩⟩,
  ⟨⟨6866735269,113793477,392542940,408793791⟩,⟨9118242777,133721633,397785713,420052320⟩⟩,
  ⟨⟨6864940455,113811181,392595099,408645611⟩,⟨9142375476,133970901,397889800,419982031⟩⟩,
  ⟨⟨6863029870,113827923,392647128,408496596⟩,⟨9166741073,134222318,397994381,419911891⟩⟩,
  ⟨⟨6861002229,113843692,392699024,408346736⟩,⟨9191343888,134475921,398099462,419841905⟩⟩,
  ⟨⟨6858856235,113858477,392750784,408196022⟩,⟨9216188338,134731750,398205049,419772077⟩⟩,
  ⟨⟨6856590577,113872267,392802405,408044443⟩,⟨9241278941,134989844,398311148,419702411⟩⟩,
  ⟨⟨6854203931,113885051,392853885,407891989⟩,⟨9266620316,135250244,398417765,419632912⟩⟩,
  ⟨⟨6851694960,113896818,392905220,407738650⟩,⟨9292217188,135512991,398524907,419563584⟩⟩,
  ⟨⟨6849062315,113907556,392956408,407584415⟩,⟨9318074389,135778128,398632581,419494432⟩⟩,
  ⟨⟨6846304630,113917253,393007445,407429273⟩,⟨9344196864,136045698,398740793,419425460⟩⟩,
  ⟨⟨6843420527,113925898,393058329,407273213⟩,⟨9370589671,136315745,398849550,419356673⟩⟩,
  ⟨⟨6840408615,113933480,393109057,407116224⟩,⟨9397257984,136588315,398958859,419288075⟩⟩,
  ⟨⟨6837267489,113939986,393159625,406958294⟩,⟨9424207099,136863455,399068727,419219671⟩⟩,
  ⟨⟨6833995730,113945404,393210031,406799411⟩,⟨9451442439,137141212,399179162,419151466⟩⟩,
  ⟨⟨6830591902,113949723,393260271,406639564⟩,⟨9478969554,137421634,399290171,419083465⟩⟩,
  ⟨⟨6827054559,113952930,393310343,406478740⟩,⟨9506794124,137704771,399401761,419015672⟩⟩,
  ⟨⟨6823382239,113955012,393360243,406316926⟩,⟨9534921964,137990674,399513941,418948092⟩⟩,
  ⟨⟨6819573463,113955958,393409968,406154110⟩,⟨9563359031,138279395,399626718,418880730⟩⟩,
  ⟨⟨6815626415,113955749,393459514,405990278⟩,⟨9592111424,138570987,399740100,418813591⟩⟩,
  ⟨⟨6811538000,113954350,393508879,405825417⟩,⟨9621185392,138865505,399854096,418746681⟩⟩,
  ⟨⟨6807306652,113951747,393558058,405659514⟩,⟨9650587335,139163004,399968714,418680004⟩⟩,
  ⟨⟨6802930788,113947927,393607049,405492554⟩,⟨9680323810,139463542,400083963,418613565⟩⟩,
  ⟨⟨6798408812,113942877,393655848,405324523⟩,⟨9710401537,139767177,400199851,418547370⟩⟩,
  ⟨⟨6793739112,113936584,393704452,405155406⟩,⟨9740827403,140073969,400316388,418481424⟩⟩,
  ⟨⟨6788920061,113929034,393752857,404985188⟩,⟨9771608465,140383979,400433582,418415732⟩⟩,
  ⟨⟨6783950018,113920213,393801060,404813854⟩,⟨9802751959,140697270,400551443,418350300⟩⟩,
  ⟨⟨6778827324,113910107,393849057,404641389⟩,⟨9834265302,141013906,400669981,418285133⟩⟩,
  ⟨⟨6773550305,113898703,393896845,404467776⟩,⟨9866156099,141333953,400789206,418220237⟩⟩,
  ⟨⟨6768117272,113885986,393944420,404292999⟩,⟨9898432150,141657479,400909127,418155617⟩⟩,
  ⟨⟨6762526520,113871943,393991778,404117041⟩,⟨9931101457,141984553,401029755,418091279⟩⟩,
  ⟨⟨6756776329,113856559,394038916,403939885⟩,⟨9964172228,142315246,401151101,418027228⟩⟩,
  ⟨⟨6750864961,113839819,394085830,403761513⟩,⟨9997652883,142649631,401273175,417963470⟩⟩,
  ⟨⟨6744790661,113821709,394132516,403581907⟩,⟨10031552065,142987782,401395988,417900011⟩⟩,
  ⟨⟨6738551660,113802214,394178970,403401049⟩,⟨10065878642,143329775,401519551,417836856⟩⟩,
  ⟨⟨6732146171,113781320,394225189,403218920⟩,⟨10100641717,143675690,401643876,417774012⟩⟩,
  ⟨⟨6725572391,113759011,394271168,403035501⟩,⟨10135850639,144025606,401768975,417711484⟩⟩,
  ⟨⟨6718828500,113735272,394316904,402850772⟩,⟨10171515004,144379606,401894860,417649279⟩⟩,
  ⟨⟨6711912659,113710089,394362393,402664713⟩,⟨10207644668,144737774,402021543,417587402⟩⟩,
  ⟨⟨6704823015,113683445,394407631,402477303⟩,⟨10244249752,145100198,402149036,417525859⟩⟩,
  ⟨⟨6697557697,113655326,394452613,402288521⟩,⟨10281340658,145466966,402277353,417464657⟩⟩,
  ⟨⟨6690114816,113625716,394497336,402098345⟩,⟨10318928072,145838170,402406507,417403802⟩⟩,
  ⟨⟨6682492465,113594599,394541796,401906753⟩,⟨10357022975,146213904,402536511,417343300⟩⟩,
  ⟨⟨6674688721,113561959,394585988,401713721⟩,⟨10395636655,146594264,402667379,417283157⟩⟩,
  ⟨⟨6666701641,113527780,394629908,401519227⟩,⟨10434780716,146979349,402799126,417223380⟩⟩,
  ⟨⟨6658529264,113492046,394673552,401323246⟩,⟨10474467090,147369261,402931766,417163975⟩⟩,
  ⟨⟨6650169611,113454741,394716916,401125754⟩,⟨10514708048,147764104,403065314,417104949⟩⟩,
  ⟨⟨6641620685,113415849,394759995,400926726⟩,⟨10555516210,148163986,403199785,417046308⟩⟩,
  ⟨⟨6632880472,113375353,394802785,400726135⟩,⟨10596904563,148569017,403335194,416988059⟩⟩,
  ⟨⟨6623946937,113333236,394845282,400523955⟩,⟨10638886469,148979310,403471558,416930209⟩⟩,
  ⟨⟨6614818027,113289482,394887481,400320159⟩,⟨10681475679,149394981,403608894,416872764⟩⟩,
  ⟨⟨6605491668,113244074,394929378,400114719⟩,⟨10724686347,149816151,403747218,416815731⟩⟩,
  ⟨⟨6595965769,113196995,394970969,399907606⟩,⟨10768533050,150242942,403886547,416759117⟩⟩,
  ⟨⟨6586238219,113148228,395012248,399698790⟩,⟨10813030794,150675481,404026899,416702929⟩⟩,
  ⟨⟨6576306888,113097755,395053211,399488241⟩,⟨10858195039,151113898,404168293,416647174⟩⟩,
  ⟨⟨6566169621,113045560,395093854,399275929⟩,⟨10904041712,151558327,404310747,416591859⟩⟩,
  ⟨⟨6555824249,112991625,395134172,399061821⟩,⟨10950587223,152008906,404454280,416536991⟩⟩,
  ⟨⟨6545268579,112935932,395174160,398845884⟩,⟨10997848485,152465777,404598912,416482577⟩⟩,
  ⟨⟨6534500398,112878464,395213813,398628085⟩,⟨11045842936,152929086,404744663,416428624⟩⟩,
  ⟨⟨6523517473,112819203,395253127,398408388⟩,⟨11094588556,153398984,404891553,416375140⟩⟩,
  ⟨⟨6512317550,112758131,395292096,398186759⟩,⟨11144103888,153875625,405039604,416322132⟩⟩,
  ⟨⟨6500898351,112695230,395330716,397963160⟩,⟨11194408062,154359169,405188838,416269607⟩⟩,
  ⟨⟨6489257578,112630482,395368982,397737554⟩,⟨11245520814,154849780,405339277,416217573⟩⟩,
  ⟨⟨6477392911,112563868,395406889,397509902⟩,⟨11297462513,155347627,405490944,416166038⟩⟩,
  ⟨⟨6465302006,112495371,395444432,397280164⟩,⟨11350254185,155852885,405643863,416115009⟩⟩,
  ⟨⟨6452982498,112424972,395481605,397048300⟩,⟨11403917542,156365734,405798059,416064494⟩⟩,
  ⟨⟨6440431997,112352652,395518404,396814266⟩,⟨11458475010,156886360,405953556,416014501⟩⟩,
  ⟨⟨6427648090,112278392,395554823,396578020⟩,⟨11513949755,157414953,406110380,415965037⟩⟩,
  ⟨⟨6414628339,112202174,395590858,396339516⟩,⟨11570365713,157951711,406268557,415916111⟩⟩,
  ⟨⟨6401370284,112123979,395626503,396098709⟩,⟨11627747623,158496838,406428115,415867730⟩⟩,
  ⟨⟨6387871439,112043787,395661752,395855550⟩,⟨11686121065,159050543,406589082,415819902⟩⟩,
  ⟨⟨6374129291,111961580,395696600,395609991⟩,⟨11745512489,159613044,406751486,415772636⟩⟩,
  ⟨⟨6360141303,111877338,395731042,395361981⟩,⟨11805949257,160184564,406915357,415725939⟩⟩,
  ⟨⟨6345904911,111791042,395765073,395111468⟩,⟨11867459677,160765335,407080726,415679820⟩⟩,
  ⟨⟨6331417524,111702673,395798687,394858398⟩,⟨11930073048,161355595,407247624,415634288⟩⟩,
  ⟨⟨6316676525,111612210,395831878,394602716⟩,⟨11993819701,161955591,407416084,415589350⟩⟩,
  ⟨⟨6301679265,111519635,395864641,394344364⟩,⟨12058731046,162565579,407586139,415545015⟩⟩,
  ⟨⟨6286423070,111424927,395896970,394083284⟩,⟨12124839621,163185821,407757823,415501292⟩⟩,
  ⟨⟨6270905235,111328066,395928859,393819414⟩,⟨12192179135,163816591,407931172,415458189⟩⟩,
  ⟨⟨6255123023,111229033,395960303,393552692⟩,⟨12260784532,164458170,408106222,415415715⟩⟩,
  ⟨⟨6239073670,111127807,395991295,393283052⟩,⟨12330692037,165110850,408283011,415373879⟩⟩,
  ⟨⟨6222754378,111024368,396021830,393010427⟩,⟨12401939222,165774933,408461578,415332689⟩⟩,
  ⟨⟨6206162316,110918696,396051902,392734747⟩,⟨12474565062,166450731,408641963,415292155⟩⟩,
  ⟨⟨6189294619,110810771,396081505,392455941⟩,⟨12548610005,167138568,408824207,415252285⟩⟩,
  ⟨⟨6172148391,110700572,396110633,392173933⟩,⟨12624116040,167838778,409008353,415213089⟩⟩,
  ⟨⟨6154720698,110588078,396139280,391888647⟩,⟨12701126766,168551709,409194446,415174575⟩⟩,
  ⟨⟨6137008568,110473268,396167440,391600004⟩,⟨12779687476,169277720,409382531,415136753⟩⟩,
  ⟨⟨6119008992,110356122,396195107,391307920⟩,⟨12859845233,170017184,409572655,415099632⟩⟩,
  ⟨⟨6100718923,110236619,396222274,391012310⟩,⟨12941648960,170770487,409764866,415063222⟩⟩,
  ⟨⟨6082135275,110114737,396248935,390713086⟩,⟨13025149527,171538030,409959216,415027532⟩⟩,
  ⟨⟨6063254916,109990456,396275084,390410156⟩,⟨13110399853,172320229,410155756,414992571⟩⟩,
  ⟨⟨6044074675,109863754,396300714,390103424⟩,⟨13197455003,173117516,410354540,414958350⟩⟩,
  ⟨⟨6024591334,109734610,396325819,389792792⟩,⟨13286372303,173930338,410555624,414924877⟩⟩,
  ⟨⟨6004801631,109603002,396350392,389478157⟩,⟨13377211444,174759161,410759066,414892163⟩⟩,
  ⟨⟨5984702253,109468909,396374427,389159412⟩,⟨13470034617,175604468,410964925,414860218⟩⟩,
  ⟨⟨5964289839,109332309,396397917,388836447⟩,⟨13564906632,176466762,411173264,414829051⟩⟩,
  ⟨⟨5943560976,109193180,396420856,388509147⟩,⟨13661895062,177346565,411384147,414798673⟩⟩,
  ⟨⟨5922512197,109051500,396443236,388177393⟩,⟨13761070385,178244419,411597640,414769093⟩⟩,
  ⟨⟨5901139978,108907247,396465051,387841060⟩,⟨13862506138,179160890,411813813,414740322⟩⟩,
  ⟨⟨5879440737,108760399,396486294,387500020⟩,⟨13966279089,180096565,412032737,414712371⟩⟩,
  ⟨⟨5857410831,108610933,396506958,387154138⟩,⟨14072469403,181052056,412254486,414685249⟩⟩,
  ⟨⟨5835046555,108458827,396527036,386803274⟩,⟨14181160833,182028000,412479138,414658968⟩⟩,
  ⟨⟨5812344134,108304058,396546520,386447282⟩,⟨14292440921,183025061,412706773,414633537⟩⟩,
  ⟨⟨5789299726,108146604,396565404,386086010⟩,⟨14406401209,184043931,412937474,414608968⟩⟩,
  ⟨⟨5765909417,107986442,396583680,385719300⟩,⟨14523137463,185085331,413171328,414585271⟩⟩,
  ⟨⟨5742169217,107823548,396601341,385346986⟩,⟨14642749915,186150013,413408425,414562458⟩⟩,
  ⟨⟨5718075053,107657900,396618380,384968896⟩,⟨14765343522,187238762,413648858,414540539⟩⟩,
  ⟨⟨5693622774,107489474,396634789,384584850⟩,⟨14891028238,188352397,413892726,414519525⟩⟩,
  ⟨⟨5668808137,107318246,396650561,384194660⟩,⟨15019919311,189491774,414140130,414499428⟩⟩,
  ⟨⟨5643626807,107144193,396665688,383798130⟩,⟨15152137597,190657786,414391176,414480259⟩⟩,
  ⟨⟨5618074354,106967291,396680163,383395053⟩,⟨15287809894,191851368,414645974,414462029⟩⟩,
  ⟨⟨5592146247,106787516,396693977,382985215⟩,⟨15427069309,193073496,414904639,414444750⟩⟩,
  ⟨⟨5565837848,106604843,396707123,382568390⟩,⟨15570055638,194325191,415167292,414428434⟩⟩,
  ⟨⟨5539144404,106419248,396719593,382144342⟩,⟨15716915779,195607523,415434058,414413093⟩⟩,
  ⟨⟨5512061045,106230707,396731379,381712824⟩,⟨15867804183,196921612,415705068,414398738⟩⟩,
  ⟨⟨5484582777,106039194,396742473,381273577⟩,⟨16022883330,198268629,415980458,414385382⟩⟩,
  ⟨⟨5456704474,105844684,396752866,380826329⟩,⟨16182324234,199649804,416260372,414373036⟩⟩,
  ⟨⟨5428420869,105647151,396762550,380370795⟩,⟨16346307004,201066425,416544959,414361713⟩⟩,
  ⟨⟨5399726548,105446570,396771517,379906674⟩,⟨16515021432,202519844,416834376,414351426⟩⟩,
  ⟨⟨5370615944,105242914,396779759,379433651⟩,⟨16688667632,204011479,417128787,414342187⟩⟩,
  ⟨⟨5341083322,105036157,396787267,378951395⟩,⟨16867456723,205542819,417428364,414334009⟩⟩,
  ⟨⟨5311122775,104826273,396794032,378459558⟩,⟨17051611575,207115429,417733287,414326905⟩⟩,
  ⟨⟨5280728212,104613234,396800045,377957772⟩,⟨17241367607,208730954,418043746,414320888⟩⟩,
  ⟨⟨5249893345,104397012,396805298,377445650⟩,⟨17436973652,210391124,418359938,414315971⟩⟩,
  ⟨⟨5218611679,104177580,396809781,376922785⟩,⟨17638692886,212097758,418682073,414312167⟩⟩,
  ⟨⟨5186876499,103954909,396813485,376388746⟩,⟨17846803831,213852773,419010369,414309491⟩⟩,
  ⟨⟨5154680857,103728970,396816401,375843080⟩,⟨18061601455,215658188,419345057,414307956⟩⟩,
  ⟨⟨5122017556,103499734,396818520,375285308⟩,⟨18283398346,217516129,419686379,414307575⟩⟩,
  ⟨⟨5088879136,103267171,396819832,374714924⟩,⟨18512526730,219428841,420034591,414308364⟩⟩,
  ⟨⟨5055257855,103031250,396820327,374131393⟩,⟨18749338794,221398691,420389962,414310338⟩⟩,
  ⟨⟨5021145673,102791941,396819995,373534148⟩,⟨18994208849,223428179,420752776,414313511⟩⟩,
  ⟨⟨4986534232,102549211,396818825,372922591⟩,⟨19247535033,225519947,421123333,414317898⟩⟩,
  ⟨⟨4951414833,102303028,396816807,372296088⟩,⟨19509739589,227676787,421501950,414323514⟩⟩,
  ⟨⟨4915778414,102053359,396813931,371653967⟩,⟨19781271869,229901651,421888961,414330374⟩⟩,
  ⟨⟨4879615528,101800169,396810186,370995516⟩,⟨20062610416,232197664,422284721,414338494⟩⟩,
  ⟨⟨4842916313,101543424,396805562,370319981⟩,⟨20354265244,234568134,422689604,414347890⟩⟩,
  ⟨⟨4805670468,101283088,396800047,369626562⟩,⟨20656780299,237016567,423104007,414358578⟩⟩,
  ⟨⟨4767867220,101019123,396793631,368914411⟩,⟨20970736158,239546680,423528351,414370574⟩⟩,
  ⟨⟨4729495289,100751492,396786302,368182628⟩,⟨21296752952,242162415,423963082,414383895⟩⟩,
  ⟨⟨4690542857,100480156,396778049,367430259⟩,⟨21635493556,244867956,424408675,414398558⟩⟩,
  ⟨⟨4650997525,100205074,396768860,366656291⟩,⟨21987667055,247667748,424865634,414414580⟩⟩,
  ⟨⟨4610846274,99926205,396758723,365859649⟩,⟨22354032542,250566512,425334495,414431979⟩⟩,
  ⟨⟨4570075419,99643505,396747625,365039195⟩,⟨22735403222,253569269,425815828,414450773⟩⟩,
  ⟨⟨4528670560,99356930,396735554,364193722⟩,⟨23132650917,256681361,426310242,414470981⟩⟩]

theorem verified : check 128 start firstBox = true ∧ rising start firstBox = true ∧
    above firstBox = true ∧ seq 128 firstBox rows = true ∧ rows.length = 511 := by
  decide +kernel

end HHMoving
#print axioms HHMoving.verified

````

### `formal/Exit.lean`

````lean
<!-- R6 formal/Exit.lean 5396 814b19f924a0addc9d8d80c365efa377e18ec1b7937cb16a3a6333600bbdcc2b -->
import Block
import Unchart

/-!
# Checking terminal enclosures in the chart

We evaluate the three affine output rows directly in the units of the
submitted tables. All four coefficients in each row are rational. The
identity with the inverse chart follows by exact arithmetic, including the
nonzero second-coordinate offset. The chart data and license are described
in Geometry.lean and Rows.lean.
-/
namespace HHBox
open HHTiles HHHit

structure Quotient where
  num : Int
  den : Int
  deriving Repr

def Quotient.round (x : Quotient) := I.frac x.num x.den
noncomputable def Quotient.real (x : Quotient) : ℝ := (x.num:ℝ) / x.den

structure OutRow where
  m : Quotient
  n : Quotient
  h : Quotient
  d : Quotient
  deriving Repr

def OutRow.good (c : OutRow) : Prop :=
  0 < c.m.den ∧ 0 < c.n.den ∧ 0 < c.h.den ∧ 0 < c.d.den

instance (c : OutRow) : Decidable c.good := by
  unfold OutRow.good
  infer_instance

def OutRow.eval (c : OutRow) (b : B) : I :=
  (((c.m.round.mul b.m).add (c.n.round.mul b.n)).add
    (c.h.round.mul b.h)).sub c.d.round

noncomputable def OutRow.real (c : OutRow) (y : State) : ℝ :=
  c.m.real * y.2.1 + c.n.real * y.2.2.1 + c.h.real * y.2.2.2 - c.d.real

theorem OutRow.holds {c : OutRow} {b : B} {y : State} (ok : c.good) (hy : b.Holds y) :
    (c.eval b).Holds (c.real y) := by
  have f (d : Quotient) (hd : 0 < d.den) : d.round.Holds d.real := I.hfrac _ _ hd
  exact I.hsub (I.hadd (I.hadd (I.hmul (f _ ok.1) hy.2.1)
    (I.hmul (f _ ok.2.1) hy.2.2.1)) (I.hmul (f _ ok.2.2.1) hy.2.2.2))
      (f _ ok.2.2.2)

def outA : OutRow :=
  ⟨⟨116914130852742799308050030720332500000000000000000000000000000, 110106483048738050895718746784712910244831989266227⟩,
   ⟨-4949085717311790135650994215026919150000000000000000000000000000, 330319449146214152687156240354138730734495967798681⟩,
   ⟨206075288929229983309449173552280800000000000000000000000000000, 110106483048738050895718746784712910244831989266227⟩,
   ⟨-521849725053523176517135825752915050278054875611261500000000000, 110106483048738050895718746784712910244831989266227⟩⟩

theorem outA_eq (y : State) : outA.real y = 1000000000000 * (unchart y).2.1 := by
  simp [OutRow.real,Quotient.real,outA,unchart,linear,physical,HHGeometry.gates,raw,
    HHGeometry.origin,HHGeometry.dot,HHGeometry.basis,rowA]
  ring

def outB : OutRow :=
  ⟨⟨119352561543835767381503727113286000000000000000000000000000000, 110106483048738050895718746784712910244831989266227⟩,
   ⟨-4896355629520650305085835130045874500000000000000000000000000000, 330319449146214152687156240354138730734495967798681⟩,
   ⟨314811204096930040422907161365134000000000000000000000000000000, 110106483048738050895718746784712910244831989266227⟩,
   ⟨-467468868190091999336906061787966597491727041888965000000000000, 110106483048738050895718746784712910244831989266227⟩⟩

theorem outB_eq (y : State) : outB.real y = (28 * (unchart y).2.2.1 - 20) * 100000000 := by
  simp [OutRow.real,Quotient.real,outB,unchart,linear,physical,HHGeometry.gates,raw,
    HHGeometry.origin,HHGeometry.dot,HHGeometry.basis,rowB]
  ring

def outC : OutRow :=
  ⟨⟨112412169805151609572106625983240000000000000000000000000000000, 110106483048738050895718746784712910244831989266227⟩,
   ⟨-29126164919692226099350014687763000000000000000000000000000000, 110106483048738050895718746784712910244831989266227⟩,
   ⟨1715180729362827295876002543264700000000000000000000000000000, 110106483048738050895718746784712910244831989266227⟩,
   ⟨-665681910622227624830154885728297254011664734832000000000000, 110106483048738050895718746784712910244831989266227⟩⟩

theorem outC_eq (y : State) : outC.real y = 1000000 * (unchart y).2.2.2 := by
  simp [OutRow.real,Quotient.real,outC,unchart,linear,physical,HHGeometry.gates,raw,
    HHGeometry.origin,HHGeometry.dot,HHGeometry.basis,rowC]
  ring

def within (x : I) (l h : Int) : Bool := decide (l*S ≤ x.lo ∧ x.hi ≤ h*S)

theorem within_sound {x : I} {l h : Int} {t : ℝ}
    (ht : x.Holds t) (ok : within x l h = true) : l ≤ t ∧ t ≤ h := by
  have k := of_decide_eq_true ok
  have e (a : Int) : val (a*S) = (a:ℝ) := by
    rw [val,Int.cast_mul,mul_div_cancel_right₀ _ cast_S_pos.ne']
  exact ⟨(e l).symm.trans_le ((val_le.mpr k.1).trans ht.1),
    (ht.2.trans (val_le.mpr k.2)).trans_eq (e h)⟩

def exitCheck (e : Bounds) (b : B) (rt : I) : Bool :=
  within (outA.eval b) e.al e.ah &&
  within (outB.eval b) e.bl e.bh &&
  within (outC.eval b) e.cl e.ch &&
  within ((I.frac 1000000000000 1).mul rt) e.tl e.th

theorem exit_sound {e : Bounds} {b : B} {rt : I} {y : State} {t : ℝ}
    (hy : b.Holds y) (ht : rt.Holds t) (ok : exitCheck e b rt = true) :
    e.contains (unchart y).2 t := by
  simp only [exitCheck,Bool.and_eq_true] at ok
  have a := within_sound (OutRow.holds (c := outA) (by decide +kernel) hy) ok.1.1.1
  have d := within_sound (OutRow.holds (c := outB) (by decide +kernel) hy) ok.1.1.2
  have c := within_sound (OutRow.holds (c := outC) (by decide +kernel) hy) ok.1.2
  have u := within_sound (I.hmul (I.hfrac 1000000000000 1 (by decide)) ht) ok.2
  rw [outA_eq] at a
  rw [outB_eq] at d
  rw [outC_eq] at c
  simp only [Int.cast_ofNat,Int.cast_one,div_one] at u
  exact ⟨a.1,a.2,d.1,d.2,c.1,c.2,u⟩

end HHBox
#print axioms HHBox.outA_eq
#print axioms HHBox.outB_eq
#print axioms HHBox.outC_eq
#print axioms HHBox.exit_sound

````

### `formal/ExpStability.lean`

````lean
<!-- R6 formal/ExpStability.lean 4562 453d3cb6eac90d5c218909b3cc113bda884088ad25b07b0b429e9a2bce16b54e -->
import FirstVoltage
import Hit

/-!
# Stability from a differential residual for an exponential

Here E is any proposed approximation to exp(arg). At a point maximizing
the discrepancy, use the derivative residual to bound the discrepancy by
at most a + d/16 plus half of its own maximum. The estimate has no
polynomial or Taylor assumptions. The second part of this module bounds
the actual trial polynomials on the same interval by coefficient sums.
-/
noncomputable section
namespace HHPacked.First
open Set Real

theorem exp_stable {E E' arg arg' : ℝ → ℝ} {a d s : ℝ} (init : |E 0 - exp (arg 0)| ≤ a)
    (de : ∀ t ∈ Icc (0:ℝ) (1/16), HasDerivAt E (E' t) t)
    (da : ∀ t ∈ Icc (0:ℝ) (1/16), HasDerivAt arg (arg' t) t)
    (slow : ∀ t ∈ Icc (0:ℝ) (1/16), |arg' t| ≤ 8)
    (res : ∀ t ∈ Icc (0:ℝ) (1/16), |E' t - arg' t * E t| ≤ d)
    (hs : s ∈ Icc (0:ℝ) (1/16)) : |E s - exp (arg s)| ≤ 2*a + d/8 := by
  let g := fun t => E t - exp (arg t)
  let dg := fun t => E' t - exp (arg t) * arg' t
  let S₀ := Icc (0:ℝ) (1/16)
  have dif : ∀ t ∈ S₀, HasDerivAt g (dg t) t :=
    fun t ht => (de t ht).sub (da t ht).exp
  have ct : ContinuousOn (fun t => |g t|) S₀ :=
    (HasDerivAt.continuousOn dif).abs
  have zero : (0:ℝ) ∈ S₀ := ⟨le_rfl,by norm_num⟩
  obtain ⟨t,ht,largest⟩ := isCompact_Icc.exists_isMaxOn ⟨0,zero⟩ ct
  have db (u : ℝ) (hu : u ∈ S₀) : |dg u| ≤ d + 8 * |g t| := by
    have split : dg u = (E' u - arg' u * E u) + arg' u * g u := by unfold g dg; ring
    rw [split]
    apply (abs_add_le _ _).trans
    rw [abs_mul]
    exact add_le_add (res u hu) (mul_le_mul (slow u hu) (largest hu) (abs_nonneg _) (by norm_num))
  have K : 0 ≤ d + 8 * |g t| := (abs_nonneg _).trans (db t ht)
  have diff := HHHit.two_sided (g := g) (z := dg) dif db zero ht
  rw [sub_zero,abs_of_nonneg ht.1] at diff
  have gap := diff.trans (mul_le_mul_of_nonneg_left ht.2 K)
  have back : |g t| ≤ |g t - g 0| + |g 0| := by
    simpa only [sub_add_cancel] using abs_add_le (g t - g 0) (g 0)
  have init' : |g 0| ≤ a := init
  apply (largest hs).trans
  change |g t| ≤ 2*a + d/8
  linarith only [back,gap,init']

private theorem scaled {s : ℝ} (hs : s ∈ Icc (0:ℝ) (1/16)) : |s*16| ≤ 1 :=
  abs_le.mpr ⟨by linarith [hs.1],by linarith [hs.2]⟩

private theorem step_box (p : List ℤ) (lo hi : ℤ)
    (small : lo * S ≤ 100 * (p.headD 0 - mass p.tail))
    (large : 100 * (p.headD 0 + mass p.tail) ≤ hi * S)
    {s : ℝ} (hs : s ∈ Icc (0:ℝ) (1/16)) :
    lo / 100 ≤ path p s ∧ path p s ≤ hi / 100 := by
  have diff : |curve (s*16) p - (p.headD 0 : ℤ)| ≤ (mass p.tail:ℝ) := by
    cases p with
    | nil => simp [curve,mass]
    | cons a q =>
      simp only [curve,List.headD_cons,List.tail_cons,add_sub_cancel_left]
      rw [abs_mul]
      exact (mul_le_of_le_one_right (abs_nonneg _) (scaled hs)).trans (curve_bound (scaled hs) q)
  have lower : (lo:ℝ) * S ≤ 100 * ((p.headD 0:ℤ) - (mass p.tail:ℝ)) := by exact_mod_cast small
  have upper : 100 * ((p.headD 0:ℤ) + (mass p.tail:ℝ)) ≤ (hi:ℝ) * S := by exact_mod_cast large
  have hp : (0:ℝ) < (S:ℝ) := by norm_num [S]
  unfold path
  rw [le_div_iff₀ hp,div_le_iff₀ hp]
  constructor <;> linarith [(abs_le.mp diff).1,(abs_le.mp diff).2]

variable {s : ℝ}

theorem u_box (hs : s ∈ Icc (0:ℝ) (1/16)) : 4 ≤ path u s ∧ path u s ≤ 5 := by
  have r := step_box u 400 500 (by decide +kernel) (by decide +kernel) hs
  norm_num at r
  exact r

theorem m_box (hs : s ∈ Icc (0:ℝ) (1/16)) : 8/100 ≤ path m s ∧ path m s ≤ 9/100 :=
  step_box m 8 9 (by decide +kernel) (by decide +kernel) hs

theorem n_box (hs : s ∈ Icc (0:ℝ) (1/16)) : 37/100 ≤ path n s ∧ path n s ≤ 38/100 :=
  step_box n 37 38 (by decide +kernel) (by decide +kernel) hs

theorem h_box (hs : s ∈ Icc (0:ℝ) (1/16)) : 43/100 ≤ path h s ∧ path h s ≤ 44/100 :=
  step_box h 43 44 (by decide +kernel) (by decide +kernel) hs

theorem u_speed (hs : s ∈ Icc (0:ℝ) (1/16)) : |deriv (path u) s| ≤ 80 := by
  have hp : (0:ℝ) < (S:ℝ) := by norm_num [S]
  rw [(path_deriv s).deriv,abs_div,abs_of_pos hp,abs_mul,abs_of_pos (by norm_num : (0:ℝ) < 16),
    div_le_iff₀ hp]
  apply (mul_le_mul_of_nonneg_right (curve_bound (scaled hs) (prime u)) (by norm_num : (0:ℝ) ≤ 16)).trans
  exact_mod_cast (show mass (prime u) * 16 ≤ 80 * S by decide +kernel)

end HHPacked.First
#print axioms HHPacked.First.exp_stable
#print axioms HHPacked.First.u_speed
#print axioms HHPacked.First.m_box

````

### `formal/Exponent.lean`

````lean
<!-- R6 formal/Exponent.lean 6073 71ffe67b67c4970eb0b887029f55863f2c24711c98a10ccf0e81980f491327ab -->
import Box
import HHRates

/-!
# Signed exponential and removable activation factor on dyadic intervals

Reduce the argument by 1024. Enclose the analytic quotient
η(x) = (exp x − 1) / x, η(0) = 1, by an integer Taylor polynomial.
Ten doublings advance both exp and η. Thus no division by x is needed,
even for intervals whose endpoints coincide with the singularity.
-/
namespace HHBox.I
open Real

noncomputable def eta (x : ℝ) := if x = 0 then (1:ℝ) else (exp x - 1)/x

theorem eta_exp (x : ℝ) : 1 + x * eta x = exp x := by
  by_cases h : x = 0
  · simp [h]
  · rw [eta,if_neg h]
    field_simp
    ring

theorem eta_mul (x : ℝ) : eta (x + x) = eta x * ((1 + exp x) * (1/2)) := by
  by_cases h : x = 0
  · simp [h,eta]
    norm_num
  · have h2 : x+x ≠ 0 := by intro e; exact h (by linarith)
    rw [eta,if_neg h2,eta,if_neg h,exp_add]
    field_simp
    ring

theorem inv_eta (x : ℝ) : 1 / eta x = HHHit.psi x := by
  by_cases h : x = 0
  · simp [eta,HHHit.psi,h]
  · simp [eta,HHHit.psi,h]

def reduction : ℤ := S * 1024
def denominator : ℤ := 3628800 * reduction^9
def numerator (a : ℤ) : ℤ :=
  3628800 * reduction^9 + 1814400 * a * reduction^8 +
  604800 * a^2 * reduction^7 + 151200 * a^3 * reduction^6 +
  30240 * a^4 * reduction^5 + 5040 * a^5 * reduction^4 +
  720 * a^6 * reduction^3 + 90 * a^7 * reduction^2 +
  10 * a^8 * reduction + a^9

theorem denominator_pos : 0 < denominator := by decide +kernel

noncomputable def poly (x : ℝ) : ℝ :=
  1 + x/2 + x^2/6 + x^3/24 + x^4/120 + x^5/720 +
  x^6/5040 + x^7/40320 + x^8/362880 + x^9/3628800

set_option maxHeartbeats 1200000 in
theorem poly_eq (a : ℤ) :
    poly (a / (reduction:ℝ)) = (numerator a:ℝ) / (denominator:ℝ) := by
  have hd : (0:ℝ) < (reduction:ℝ) := by norm_num [reduction,S]
  unfold poly numerator denominator
  push_cast
  field_simp
  ring

set_option maxHeartbeats 1200000 in
theorem eta_accurate {x : ℝ} (hx : |x| ≤ 1/64) :
    |eta x - poly x| ≤ (1:ℝ)/(S:ℝ) := by
  by_cases h : x = 0
  · norm_num [h,eta,poly,S]
  have expErr := Real.exp_bound (show |x| ≤ 1 by linarith) (n := 11) (by decide)
  have id : (∑ k ∈ Finset.range 11, x ^ k / (k.factorial:ℝ)) = 1 + x * poly x := by
    norm_num [poly,Finset.sum_range_succ,Nat.factorial]
    ring
  rw [id, ← eta_exp x, show 1+x*eta x - (1+x*poly x) = (eta x - poly x)*x by ring,
    abs_mul, show |x|^11 = |x|^10 * |x| by ring, mul_right_comm (|x|^10)] at expErr
  apply (le_of_mul_le_mul_right expErr (abs_pos.mpr h)).trans
  have h10 := pow_le_pow_left₀ (abs_nonneg x) hx 10
  apply (mul_le_mul_of_nonneg_right h10 (by positivity)).trans
  norm_num [Nat.factorial,S]


def nearOne (a : ℤ) := (frac (numerator a) denominator).add ⟨-1,1⟩
def expOK (a : ℤ) : Bool := decide (-16*S ≤ a ∧ a ≤ 16*S)

theorem nearOne_holds {a : ℤ} (ok : expOK a = true) :
    (nearOne a).Holds (eta ((a:ℝ) / reduction)) := by
  have ra : |(a:ℝ) / reduction| ≤ 1/64 := by
    simp only [expOK,decide_eq_true_eq] at ok
    have lo : -16*(S:ℝ) ≤ a := by exact_mod_cast ok.1
    have hi : (a:ℝ) ≤ 16*S := by exact_mod_cast ok.2
    have sp : 0 < (S:ℝ) := by norm_num [S]
    simp only [reduction,Int.cast_mul,Int.cast_ofNat]
    rw [abs_le,le_div_iff₀ (by positivity),div_le_iff₀ (by positivity)]
    constructor <;> linarith
  have er := abs_le.mp (eta_accurate ra)
  have he : Holds ⟨-1,1⟩ (eta ((a:ℝ) / reduction) - poly ((a:ℝ) / reduction)) := by
    simpa only [Holds,val,Int.cast_neg,Int.cast_one, neg_div] using er
  have hp := hfrac (numerator a) denominator denominator_pos
  rw [← poly_eq] at hp
  simpa only [nearOne,add_sub_cancel] using hadd hp he

theorem ptUnit : Holds (pt S) 1 := by
  simpa [val,S] using hpt S

def double (q : I × I) : I × I :=
  (q.1.mul q.1, q.2.mul (((pt S).add q.1).mul (frac 1 2)))

def series (a : ℤ) : ℕ → I × I
  | 0 => ((pt S).add ((frac a reduction).mul (nearOne a)), nearOne a)
  | n+1 => double (series a n)

theorem series_holds {a : ℤ} (ok : expOK a = true) (n : ℕ) :
    (series a n).1.Holds (exp (((a:ℝ) / reduction) * 2^n)) ∧
    (series a n).2.Holds (eta (((a:ℝ) / reduction) * 2^n)) := by
  induction n with
  | zero =>
    simp only [pow_zero,mul_one,series]
    have he := nearOne_holds ok
    exact ⟨eta_exp _ ▸ hadd ptUnit (hmul (hfrac a reduction (by decide +kernel)) he),he⟩
  | succ n ih =>
    have hx : ((a:ℝ) / reduction) * 2^(n+1) =
        ((a:ℝ) / reduction) * 2^n + ((a:ℝ) / reduction) * 2^n := by ring
    rw [hx,exp_add,eta_mul]
    have hhalf : (frac 1 2).Holds (1/2) := by
      simpa only [Int.cast_one,Int.cast_ofNat] using hfrac 1 2 (by decide)
    exact ⟨hmul ih.1 ih.1,hmul ih.2 (hmul (hadd ptUnit ih.1) hhalf)⟩

def exOK (a : I) : Bool := expOK a.lo && expOK a.hi
def ex (a : I) : I := ⟨(series a.lo 10).1.lo,(series a.hi 10).1.hi⟩

theorem end_holds {a : ℤ} (ok : expOK a = true) :
    (series a 10).1.Holds (exp (val a)) ∧ (series a 10).2.Holds (eta (val a)) := by
  have eq : ((a:ℝ)/reduction) * 2^10 = val a := by
    norm_num [reduction,val,S]
    ring
  simpa only [eq] using series_holds ok 10

theorem hex {x : ℝ} {a : I} (hx : a.Holds x) (ok : a.exOK = true) :
    a.ex.Holds (exp x) := by
  obtain ⟨hl,hh⟩ := Bool.and_eq_true_iff.mp ok
  exact ⟨(end_holds hl).1.1.trans (exp_le_exp.mpr hx.1),
    (exp_le_exp.mpr hx.2).trans (end_holds hh).1.2⟩

def psiOK (a : I) : Bool :=
  a.exOK && decide (0 < (series a.lo 10).2.lo ∧ 0 < (series a.hi 10).2.lo)

def psi (a : I) : I :=
  ⟨((pt S).div (series a.hi 10).2).lo, ((pt S).div (series a.lo 10).2).hi⟩

theorem hpsi {x : ℝ} {a : I} (hx : a.Holds x) (ok : a.psiOK = true) :
    a.psi.Holds (HHHit.psi x) := by
  simp only [psiOK,exOK,Bool.and_eq_true,decide_eq_true_eq] at ok
  have hl := hdiv ptUnit (end_holds ok.1.1).2 ok.2.1
  have hh := hdiv ptUnit (end_holds ok.1.2).2 ok.2.2
  rw [inv_eta] at hl hh
  exact ⟨hh.1.trans (HHRates.psi_anti hx.2), (HHRates.psi_anti hx.1).trans hl.2⟩

end HHBox.I
#print axioms HHBox.I.hex
#print axioms HHBox.I.hpsi

````

### `formal/FaceChecks.lean`

````lean
<!-- R6 formal/FaceChecks.lean 5640 7f035020e26e5818566967f6685f2e3b1fc97f728ec4bc33c29350d1e03509a2 -->
import StepRates
import Moving

/-!
# Integer face tests

A lower face uses the less favorable endpoint of that same moving
face, rather than the opposite face, for the diagonal feedback.
-/
namespace HHMoving
open HHField

def gateDiff (w p q g : ℕ) (a b : R) : ℤ :=
  (a.n : ℤ)*b.d*((S:ℤ)-g) - (b.n:ℤ)*a.d*g - (w:ℤ)*((q:ℤ)-p)*a.d*b.d

def gateLow (w p q g : ℕ) (a b : R) : Bool :=
  decide (0 < a.d ∧ 0 < b.d ∧ g ≤ S ∧ 0 < gateDiff w p q g a b)
def gateHigh (w p q g : ℕ) (a b : R) : Bool :=
  decide (0 < a.d ∧ 0 < b.d ∧ g ≤ S ∧ gateDiff w p q g a b < 0)

theorem gateDiff_eq {w p q g : ℕ} {a b : R} (pa : 0 < a.d) (pb : 0 < b.d) :
    (gateDiff w p q g a b : ℝ) =
    (gate a.v b.v (value g) - (w:ℝ) * (value q - value p)) * (S * (a.d:ℝ) * b.d) := by
  have h := sp'
  unfold gateDiff gate R.v value
  push_cast
  field_simp

theorem gate_mono {a b c d x y : ℝ} (ha : 0 ≤ a) (hd : 0 ≤ d) (ac : a ≤ c)
    (db : d ≤ b) (xy : x ≤ y) (hx : 0 ≤ x) (hy : y ≤ 1) :
    gate a b y ≤ gate c d x := by
  apply sub_le_sub
  · exact mul_le_mul ac (by linarith) (by linarith) (ha.trans ac)
  · exact mul_le_mul db xy hx (hd.trans db)

theorem R.pos (a : R) : 0 ≤ a.v := by unfold R.v; positivity

theorem lower_gate {w p q g : ℕ} {a b : R} {x c d : ℝ}
    (ok : gateLow w p q g a b = true) (ac : a.v ≤ c) (db : d ≤ b.v)
    (hd : 0 ≤ d) (hx : 0 ≤ x) (hg : x ≤ value g) :
    (w:ℝ)*(value q - value p) < gate c d x := by
  obtain ⟨pa,pb,pg,k⟩ := of_decide_eq_true ok
  have h : (0:ℝ) < gateDiff w p q g a b := by exact_mod_cast k
  rw [gateDiff_eq pa pb] at h
  have pos := sp'
  exact (sub_pos.mp ((mul_pos_iff_of_pos_right (by positivity)).mp h)).trans_le
    (gate_mono a.pos hd ac db hg hx (vtop pg))

private theorem neg_left {x y : ℝ} (h : x*y < 0) (p : 0 < y) : x < 0 :=
  lt_of_not_ge fun e => h.not_ge (mul_nonneg e p.le)

theorem upper_gate {w p q g : ℕ} {a b : R} {x c d : ℝ}
    (ok : gateHigh w p q g a b = true) (ac : c ≤ a.v) (db : b.v ≤ d)
    (hc : 0 ≤ c) (hx : x ≤ 1) (hg : value g ≤ x) :
    gate c d x < (w:ℝ)*(value q - value p) := by
  obtain ⟨pa,pb,_pg,k⟩ := of_decide_eq_true ok
  have h : (gateDiff w p q g a b : ℝ) < 0 := by exact_mod_cast k
  rw [gateDiff_eq pa pb] at h
  have pos := sp'
  exact (gate_mono hc b.pos ac db hg (vpos _) hx).trans_lt
    (sub_neg.mp (neg_left h (by positivity)))

def vDiff (w p q j u m n h : ℕ) : ℤ :=
  10*(j:ℤ)*S^4 + 1200*(m:ℤ)^3*h*(115*S-(u:ℤ)) -
  360*(n:ℤ)^4*((u:ℤ)+12*S) + 3*(10613000000-(u:ℤ))*S^4 -
  10*(w:ℤ)*((q:ℤ)-p)*S^4

noncomputable def volt (J u m n h : ℝ) : ℝ := HHHit.drive J u m n h

theorem voltage_eq (J : ℝ) (z : Vec) :
    voltage J z = volt J (z 0) (z 1) (z 2) (z 3) := by
  unfold voltage volt HHHit.drive
  ring

set_option maxHeartbeats 800000 in
theorem vDiff_eq (w p q j u m n h : ℕ) :
    (vDiff w p q j u m n h : ℝ) =
    (volt (value j) (value u) (value m) (value n) (value h) -
      (w:ℝ)*(value q - value p)) * (10 * (S:ℝ)^5) := by
  unfold vDiff volt HHHit.drive value S
  push_cast
  ring

theorem volt_mono {j u m n h J U M N H : ℝ}
    (hj : j ≤ J) (hu : U ≤ u) (hm : m ≤ M) (hn : N ≤ n) (hh : h ≤ H)
    (pu : 0 ≤ U) (qu : u ≤ 115) (pm : 0 ≤ m) (pn : 0 ≤ N) (ph : 0 ≤ h) :
    volt j u m n h ≤ volt J U M N H := by
  have sop := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ pm hm 3) (show (0:ℝ) ≤ 120 by norm_num)
  have sp := mul_le_mul sop hh ph (by have : 0 ≤ M := pm.trans hm; positivity)
  have sod := mul_le_mul sp (show 115-u ≤ 115-U by linarith) (by linarith)
    (by have : 0 ≤ M := pm.trans hm; have : 0 ≤ H := ph.trans hh; positivity)
  have pot := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ pn hn 4) (show (0:ℝ) ≤ 36 by norm_num)
  have pot' := mul_le_mul pot (show U+12 ≤ u+12 by linarith) (by linarith)
    (by have : 0 ≤ n := pn.trans hn; positivity)
  unfold volt HHHit.drive
  linarith only [hj,sod,pot',hu]

def jL : ℕ := 7856582740
def jH : ℕ := 7858582741

theorem current {J : ℝ} (hj : HHHit.Wide J) : value jL ≤ J ∧ J ≤ value jH := by
  unfold HHHit.Wide at hj
  norm_num [jL,jH,S,value]
  constructor <;> linarith [(abs_le.mp hj).1,(abs_le.mp hj).2]

theorem lower_voltage {w p q u m n h : ℕ} {J : ℝ} {z : Vec}
    (ok : 0 < vDiff w p q jL u m n h) (hj : HHHit.Wide J)
    (hu : z 0 ≤ value u) (hm : value m ≤ z 1) (hn : z 2 ≤ value n) (hh : value h ≤ z 3)
    (vu : 0 ≤ z 0) (pn : 0 ≤ z 2) (lu : u ≤ 115*S) :
    (w:ℝ)*(value q - value p) < voltage J z := by
  have test : (0:ℝ) < vDiff w p q jL u m n h := by exact_mod_cast ok
  rw [vDiff_eq] at test
  have pos := sp'
  have lim : value u ≤ 115 := (div_le_iff₀ sp').mpr (by exact_mod_cast lu)
  rw [voltage_eq]
  exact (sub_pos.mp ((mul_pos_iff_of_pos_right (by positivity)).mp test)).trans_le
    (volt_mono (current hj).1 hu hm hn hh vu lim (vpos _) pn (vpos _))

theorem upper_voltage {w p q u m n h : ℕ} {J : ℝ} {z : Vec}
    (ok : vDiff w p q jH u m n h < 0) (hj : HHHit.Wide J)
    (hu : value u ≤ z 0) (hm : z 1 ≤ value m) (hn : value n ≤ z 2) (hh : z 3 ≤ value h)
    (vu : z 0 ≤ 115) (pm : 0 ≤ z 1) (ph : 0 ≤ z 3) :
    voltage J z < (w:ℝ)*(value q - value p) := by
  have test : (vDiff w p q jH u m n h : ℝ) < 0 := by exact_mod_cast ok
  rw [vDiff_eq] at test
  have pos := sp'
  rw [voltage_eq]
  exact (volt_mono (current hj).2 hu hm hn hh (vpos _) vu pm (vpos _) ph).trans_lt
    (sub_neg.mp (neg_left test (by positivity)))

end HHMoving
#print axioms HHMoving.lower_voltage
#print axioms HHMoving.upper_gate

````

### `formal/FamilyStep.lean`

````lean
<!-- R6 formal/FamilyStep.lean 5191 0f55766f6f82131b843c6a47441ecf0eab6b994927d12d219f9f9df3d44b0101 -->
import Precise

/-!
# A family of nearby initial states and applied currents

The trial path stays fixed. A change in current contributes an additive
defect to voltage alone. The error scale δ covers all four initial errors,
along with the original residual of the polynomial approximation.
-/

noncomputable section
namespace HHPacked.First
open Set HHTight HHResidual

def familyBudget (δ : ℝ) : Budget (Fin 4) where
  h := 1/16
  a := fun _ => δ
  D := fun _ => 0
  ε := ![2201*δ,δ,δ,δ]
  r := ![300*δ,6*δ,2*δ,2*δ]
  L := B.L

set_option maxHeartbeats 1500000 in
private theorem family_good {δ : ℝ} (hd : 0 < δ) : (familyBudget δ).Good := by
  refine ⟨by norm_num [familyBudget],fun i => ⟨hd.le, le_rfl,?_,?_,(good.2 i).2.2.2.2.1,?_⟩⟩
  · fin_cases i <;> norm_num [familyBudget] <;> positivity
  · fin_cases i <;> norm_num [familyBudget] <;> positivity
  · fin_cases i <;>
      simp only [Budget.bound,Budget.drift,familyBudget,B,Fin.sum_univ_four,
        show (2 : Fin 4) = ⟨2,by decide⟩ from rfl,show (3 : Fin 4) = ⟨3,by decide⟩ from rfl,
        Matrix.cons_val_succ',Matrix.cons_val_zero',Matrix.cons_val_zero,Matrix.cons_val_one] <;>
      linarith

private theorem family_safe {δ : ℝ} {z : HHHit.State} (hd : δ ≤ 1/10^7)
    (hz : ∀ i, |HHLink.pack z i - p 0 i| ≤ δ) : HHHit.Safe z := by
  have a := abs_le.mp (hz 0)
  have b := abs_le.mp (hz 1)
  have c := abs_le.mp (hz 2)
  have d := abs_le.mp (hz 3)
  obtain ⟨e,f,g,k⟩ := in_box (show (0:ℝ) ∈ Icc (0:ℝ) (1/16) by norm_num)
  change (-20 < HHLink.pack z 0 ∧ HHLink.pack z 0 < 130) ∧
    (0 < HHLink.pack z 1 ∧ HHLink.pack z 1 < 1) ∧
    (0 < HHLink.pack z 2 ∧ HHLink.pack z 2 < 1) ∧ 0 < HHLink.pack z 3 ∧ HHLink.pack z 3 < 1
  exact ⟨by constructor <;> linarith only [hd,a.1,a.2,e.1,e.2],
    by constructor <;> linarith only [hd,b.1,b.2,f.1,f.2],
    by constructor <;> linarith only [hd,c.1,c.2,g.1,g.2],
    by constructor <;> linarith only [hd,d.1,d.2,k.1,k.2]⟩

private theorem family_residual {δ J t : ℝ} (hd : 1/10^22 ≤ δ)
    (hj : |J - center| ≤ 2200 * δ) (ht : t ∈ Icc (0:ℝ) (1/16)) (i : Fin 4) :
    |HHField.field J (p t) i - q t i| ≤ (familyBudget δ).ε i := by
  have h := (full_residual ht i).trans hd
  fin_cases i
  · apply (abs_sub_le (HHField.field J (p t) 0) (HHField.field center (p t) 0) (q t 0)).trans
    have dif : HHField.field J (p t) 0 - HHField.field center (p t) 0 = J - center := by
      simp only [HHField.field, Matrix.cons_val_zero, HHField.voltage]
      ring
    rw [dif]
    exact (add_le_add hj h).trans (show 2200*δ + δ ≤ 2201*δ by linarith)
  · exact h
  · exact h
  · exact h

/-- Uniform error on the physical HH solution over an interval of starting points
and applied currents. The input hypothesis uses absolute componentwise errors.
The output indices are voltage, m, n and h in that order. -/
theorem family_step {δ J s : ℝ} {z : HHHit.State}
    (lo : 1/10^22 ≤ δ) (hi : δ ≤ 1/10^7)
    (hj : |J - center| ≤ 2200 * δ) (hz : ∀ i, |HHLink.pack z i - p 0 i| ≤ δ)
    (hs : s ∈ Icc (0:ℝ) (1/16)) (i : Fin 4) :
    |HHLink.pack (HHHit.flow J (z,s)) i - p s i| < ![300*δ,6*δ,2*δ,2*δ] i := by
  have wide : HHHit.Wide J := hj.trans (show 2200 * δ ≤ 1/1000 by linarith)
  have fc := HHHit.flow_complete wide
  let x := fun t => HHLink.pack (HHHit.flow J (z,t))
  have de (t : ℝ) (ht : 0 ≤ t) (j : Fin 4) :
      HasDerivAt (fun v => x v j) (HHField.field J (x t) j) t := by
    unfold x
    rw [← HHLink.field_eq]
    exact HHLink.components (fc.solves _ (family_safe hi hz) t ht) j
  have maj : HHField.Majorizes (familyBudget δ) p := by
    intro t ht y hy
    apply matrix_near (in_box ⟨ht.1.le,ht.2.le⟩)
    intro j
    apply (hy j).le.trans
    fin_cases j <;> norm_num [familyBudget] <;> linarith
  suffices |x s i - p s i| ≤ (familyBudget δ).bound i s ∧
      (familyBudget δ).bound i s < (familyBudget δ).r i from this.1.trans_lt this.2
  refine Budget.validate (x := x) (d := fun _ _ => 0) (q := q) (family_good (by linarith : 0 < δ))
    (HHField.local_bound J maj) (fun j t ht => (de t ht.1 j).continuousAt.continuousWithinAt)
    (fun j t _ => (trial_deriv t j).continuousAt.continuousWithinAt)
    (fun _ => continuousOn_const) (fun t ht j => de t ht.1.le j) ?_ ?_ ?_
    (fun _ ht => family_residual lo hj ⟨ht.1.le,ht.2.le⟩) s hs i
  · intro t _ j
    simpa only [add_zero] using trial_deriv t j
  · intro j
    simp only [x,fc.start,add_zero]
    exact hz j
  · intro _ _ _
    rw [abs_zero]
    exact le_refl _

/-- A concrete specialization covering the required current band. -/
theorem band_step {J s : ℝ} {z : HHHit.State}
    (hj : |J - center| ≤ 22 / 10^8) (hz : ∀ i, |HHLink.pack z i - p 0 i| ≤ 1/10^10)
    (hs : s ∈ Icc (0:ℝ) (1/16)) (i : Fin 4) :
    |HHLink.pack (HHHit.flow J (z,s)) i - p s i| < ![3/10^8,6/10^10,2/10^10,2/10^10] i := by
  have h := family_step (δ := 1/10^10) (by norm_num) (by norm_num)
    (hj.trans (by norm_num)) hz hs i
  convert h using 1
  fin_cases i <;> norm_num

end HHPacked.First
#print axioms HHPacked.First.family_step
#print axioms HHPacked.First.band_step

````

### `formal/FirstExp.lean`

````lean
<!-- R6 formal/FirstExp.lean 4635 fe0c5128260ca3e3770dc6e2212683c72f94a3c5a666ae58e14196b9cdeb9f3e -->
import PackedExp

/-!
# High precision at the initial voltage

Use an integer recurrence to evaluate a Taylor polynomial at one quarter
of each signed argument. Bound the tail by 2/48! on the unit interval,
then raise both positive endpoints to the fourth power.
-/
namespace HHPacked.First
open Real
namespace InitialExp

def num (a b : ℤ) : ℕ → ℤ
  | 0 => 1
  | n+1 => (n+1 : ℤ)*b*num a b n + a^(n+1)

def den (b : ℤ) (k : ℕ) : ℤ := b^k * k.factorial

theorem partial_sum (a b : ℤ) (hb : 0 < b) (k : ℕ) :
    (∑ j ∈ Finset.range (k + 1), ((a : ℝ) / b)^j / j.factorial) =
      (num a b k : ℝ) / den b k := by
  have bp : (0 : ℝ) < b := by exact_mod_cast hb
  induction k with
  | zero => norm_num [num,den]
  | succ k ih =>
    have fp : (0 : ℝ) < k.factorial := by exact_mod_cast Nat.factorial_pos k
    rw [Finset.sum_range_succ, ih, num]
    simp only [den, Nat.factorial_succ, div_pow]
    push_cast
    field_simp
    ring

def lo (a b : ℤ) := num a b 48 - 2*b^48
def hi (a b : ℤ) := num a b 48 + 2*b^48

theorem bounds (a b : ℤ) (hb : 0 < b) (ha : |a| ≤ b) :
    (lo a b : ℝ) / den b 48 ≤ exp ((a:ℝ) / b) ∧
    exp ((a:ℝ) / b) ≤ (hi a b : ℝ) / den b 48 := by
  have bp : (0 : ℝ) < b := by exact_mod_cast hb
  have hx : |(a:ℝ) / b| ≤ 1 := by
    rw [abs_div, abs_of_pos bp]
    exact div_le_one_of_le₀ (by exact_mod_cast ha) bp.le
  have h := Real.exp_bound hx (n := 49) (by decide)
  rw [partial_sum a b hb 48] at h
  have hf := mul_le_of_le_one_left (show (0 : ℝ) ≤
      ((49:ℕ).succ:ℝ) / (((49:ℕ).factorial:ℝ) * (49:ℕ)) from by positivity)
    (pow_le_one₀ (abs_nonneg _) hx (n := 49))
  have tail : |exp ((a:ℝ) / b) - (num a b 48 : ℝ) / den b 48| ≤
      2 / ((48:ℕ).factorial:ℝ) := h.trans (hf.trans (by norm_num [Nat.factorial]))
  have rem : ((2*b^48:ℤ):ℝ) / den b 48 = 2 / ((48:ℕ).factorial:ℝ) := by
    unfold den
    push_cast
    field_simp
  rw [←rem] at tail
  rw [lo, hi, Int.cast_sub, Int.cast_add, sub_div, add_div]
  constructor <;> linarith only [(abs_le.mp tail).1, (abs_le.mp tail).2]

def Check (a b y : ℤ) : Prop :=
  0 < b ∧ |a| ≤ b ∧ 0 ≤ lo a b ∧
  (y*10^33 - S) * (den b 48)^4 ≤ (lo a b)^4 * (S*10^33) ∧
  (hi a b)^4 * (S*10^33) ≤ (y*10^33 + S) * (den b 48)^4

instance (a b y : ℤ) : Decidable (Check a b y) := by unfold Check; infer_instance

theorem close (a b y : ℤ) (c : Check a b y) :
    |(y:ℝ) / S - exp (4*((a:ℝ)/b))| ≤ 1/10^33 := by
  obtain ⟨hb, ha, hlo, lc, uc⟩ := c
  have bp : (0:ℝ) < b := by exact_mod_cast hb
  have dp : (0:ℝ) < den b 48 := by unfold den; positivity
  have sp : (0:ℝ) < S := by norm_num [S]
  have lp : (0:ℝ) ≤ lo a b := by exact_mod_cast hlo
  have h := bounds a b hb ha
  have l := pow_le_pow_left₀ (div_nonneg lp dp.le) h.1 4
  have r := pow_le_pow_left₀ (exp_pos _).le h.2 4
  rw [div_pow] at l r
  have cl : ((y:ℝ)*10^33 - S) / ((S:ℝ)*10^33) ≤ (lo a b : ℝ)^4 / (den b 48 : ℝ)^4 := by
    apply (div_le_div_iff₀ (by positivity) (by positivity)).mpr
    exact_mod_cast lc
  have cu : (hi a b : ℝ)^4 / (den b 48 : ℝ)^4 ≤ ((y:ℝ)*10^33 + S) / ((S:ℝ)*10^33) := by
    apply (div_le_div_iff₀ (by positivity) (by positivity)).mpr
    exact_mod_cast uc
  have hl : (y:ℝ)/S - 1/10^33 ≤ exp ((a:ℝ)/b)^4 :=
    le_trans (by field_simp; exact le_rfl) (cl.trans l)
  have hu : exp ((a:ℝ)/b)^4 ≤ (y:ℝ)/S + 1/10^33 :=
    le_trans (r.trans cu) (by field_simp; exact le_rfl)
  rw [show (4:ℝ) = ((4:ℕ):ℝ) from by norm_num, Real.exp_nat_mul]
  exact abs_le.mpr ⟨by linarith only [hu], by linarith only [hl]⟩

def quarter : Rate → ℤ × ℤ
  | .am => (41,80)
  | .bm => (-1,16)
  | .an => (11,80)
  | .bn => (-9,640)
  | .ah => (-9,160)
  | .bh => (51,80)

theorem check_all (i : Rate) :
    Check (quarter i).1 (quarter i).2 ((ecurve i).headD 0) := by
  cases i <;> decide +kernel

theorem at_zero (p : List ℤ) : path p 0 = ((p.headD 0 : ℤ):ℝ) / S := by
  cases p <;> simp [path, curve, List.headD]

theorem arg_zero (i : Rate) : arg i 0 = 4 * (((quarter i).1:ℝ) / (quarter i).2) := by
  have hu : path u 0 = 9/2 := by
    rw [at_zero]
    norm_num [u, S, List.headD]
  cases i <;> norm_num [arg, quarter, hu]

end InitialExp

/-- The six auxiliary exponential polynomials start within 10⁻³³ of
the exact values at the trial voltage. -/
theorem e_init (i : Rate) : |path (ecurve i) 0 - exp (arg i 0)| ≤ 1/10^33 := by
  rw [InitialExp.at_zero, InitialExp.arg_zero]
  exact InitialExp.close _ _ _ (InitialExp.check_all i)

end HHPacked.First
#print axioms HHPacked.First.e_init

````

### `formal/FirstVoltage.lean`

````lean
<!-- R6 formal/FirstVoltage.lean 13848 2cf13144290f762a862d3dce4a0f3371ec1f17ff58a116b0b0039e546ca877b5 -->
import Packed
import Model

/-!
# First voltage residual of the 18-cycle trial

The four time polynomials are the scalar central components of the trial
in the first 1/16 ms step, on departure from vertex zero. Their coefficients
are signed dyadics in units of 2^(-118), in increasing powers of normalized
time. The degree-90 integer remainder is an untrusted witness.

The voltage equation is checked against the exact decimal current, on the
entire step. This does not check the gating equations or prove that the
central polynomials coincide with a solution to the initial value problem.
-/

namespace HHPacked.First
open Expr
def u : List ℤ :=
  [1495381495258030357016782942815387648,
   26287465950626309959914936723800345,
   -65024047799253224364683873214442,
   333671962148252138095342164624,
   1457597794017621141233211040,
   -39367993424511512631104421,
   459839105647474630057346,
   -3687429752505494055522,
   23737370567817063878,
   -168866960162794849,
   1878240391327185,
   -25763450533417,
   298564763292,
   -2771478117,
   20418986,
   -135612,
   1023,
   -58,
   -46]

def m : List ℤ :=
  [28273801597345131394360430727398227,
   250821496072826692953305433491865,
   328975772865283877168497720975,
   -552517937397545247268448116,
   34964419860061591595346057,
   -257913500558640219385035,
   1341641008052690825686,
   -2625805342582979887,
   29690822923761788,
   -1203473026607722,
   21097572653086,
   -239230317841,
   1949737084,
   -14028361,
   124054,
   -1601,
   20,
   -1,
   0]

def n : List ℤ :=
  [125274337638892698632343596912223801,
   45398618951572285602590894046199,
   2277883505883002393986879430885,
   -11539429643690169171934333723,
   36596027753921611386662937,
   30730247050007676170045,
   -1342878233220978043871,
   11749195615575183909,
   -66077734679265799,
   278163126830882,
   -1817371932478,
   27392151478,
   -395299850,
   4083582,
   -31538,
   184,
   -2,
   0,
   0]

def h : List ℤ :=
  [145308811974929264750065427725666532,
   -4483161321191111068247823953202,
   -3687200521534788181091460829362,
   12258102405055720463716717286,
   -25436151399854922951917033,
   -39598707835097729004885,
   1224205233014101286576,
   -11745983779388393243,
   85481962235514740,
   -622949334031058,
   5967770567531,
   -66246524148,
   699703001,
   -6129924,
   45343,
   -298,
   2,
   -1,
   0]

def remainder : List ℤ :=
  [-1473555201731415598833452198569979647421754799743017379228696199901307581574370893332326407920944506971688096509656604027860308083485532253093501587026870272,
   -1827823366264551703234942220477033467078571993294856568999319702865099347423722715890108140021246976942476955719552882463783702619141177134468301720000000000,
   -1739741107186278866679838720872789189199414730495228055648478692480536821297192598840719993368996275658246082541254558011932039706535791915304152336000000000,
   -2131666693971676319862304777824829187050803601346565061163368287218223524308734546950030452783835796454615683883615056305790101523003379823184865328000000000,
   -114262847026680583703764631658339948577121550597115847264511563260793925450631558088085377674528459050056135061692144752150274456874870561021562560000000000,
   -1038873920626274908239292102501897732089373131679899968580879488051604131096176139086426320600293976229326592639090022789318374912308230073565737888000000000,
   -1543742537392627918590265624209304487878614834150326254979632940841226433779765759106305822788153550440656782313919520351582758686884385840358015072000000000,
   -1290177915249396345853877479558943552216557204652613121225108209354106996658172521867204093824823519340810517592035931591573593780378206299721724016000000000,
   -1319487936590398276931680802598855610683214268065413665001101003327414873978411792061635157996021431327885526158594904703541286979557294322441580976000000000,
   -1867574854565770582804250068371337284680741727032356116683163226311775331842914883760668728833927605764681618273583148807630710260392304375070060152000000000,
   -1671004409375768605712795936673833906907420921012531474254112312207657118841913329321688211462606523644803010454163613660324542018131567478073382120000000000,
   -933603245302347012458831981212817141570585685246439145358043477268749468088565705700327956413943075461212203835541396956038224122448921189923210536000000000,
   -982304446273892217052004847492365198929628536818180452531851055501050991328237159863203068750727658952937802992026164465349962087463987140752033344000000000,
   -1880434297949325884256159515468566904802849769122331751714437771047144071463131752007015553924149472964213159323241823703203840813151400061040057296000000000,
   -848865171964410092693712443183613909375740737894228910299541856258766867230738043977574411197314417021345836000063832585692117700590329941716769832000000000,
   -24528204586410491301110154576193960851812135541232209964096178140937547197654360772065633780458011108065404270601050564220091497927937308304000696000000000,
   -1586834061395085653091854669022650845405587188002376692113235499103354971912256011470708943334179814451638647729215084742328459559727079488140998776000000000,
   -1612493939094567069971696538766269672466678503609194479336839842286142393465158034031923713966837924061303325460668165631806943322464999012055113264000000000,
   -5676383732331612893043242766666974305746408215208881981028786228470849734000989792868400820436546737171876339298046065824107894929446404978242728000000000,
   -9895522831069830038979764198816753252445695251379071921092468991558523402282546986660345620848613094617513210582917320017190155994172811487080000000000,
   -345655939004121957513557110520062768198300693031469289603258864731794800609403195082503744183329953069553264683332850211510373614287967606200000000000,
   1069467131873340353405013036985112332977169642620761296161762941796876541654021773741881368707979399081604969642438362134586411940800211760000000000,
   -11399746662554487118213111865208881294794319340913037643879702493574043045297885897191171056346392944336026067379779790332784835894800440000000000,
   62380157091240642791584150451476780648849687070517048487147842683716379818301996140828320294909336375948823956165982969405599619237560000000000,
   -326807883157124427383349709214081269173009509650977776814122256978613834956840703088608202301551027822649421775644561690939919158680000000000,
   1142673217754191902033856863554033293874625496342099399526466392876557431995723263157537252884218334929107062016637671104926245760000000000,
   -971525123509459154245718651258422035845402750525833424556741785665183972578385858528883415374438567612743222161273470250360600000000000,
   -53928968759934059389584586260030095384266126775879350684647322650587836412172331022589770676136825532884162014854197254546840000000000,
   977518734176401030889129872651871682773506527286744699437587759585799332200719015168749885703768921375744240308674701494040000000000,
   -11557766929176026565501039384728164863790036071320286226908051138741710470397446528742446356199772642719471583270691578640000000000,
   107499274612964478411526078534005666725970485567225105516830186542834878774062061448966349082848320118125922409576215800000000000,
   -758932443454244019545187921737613207874520626885640222737055042114661519489084910942158269451259180986165154631363160000000000,
   4815452801006759489671108925910833625225257710735784843352576099716458180242972152007483255171778393301363584910520000000000,
   -35929365946858893666200156075436500216992085009157640700338344755365277495484691187758759564892553750133608954720000000000,
   148183705957066849936659265417208183856943456329118232314183647355620399013429021791719561990021941250186482920000000000,
   7718189291025041463254141001607622581297315342637992262037315914090399645313180048669261200727493826513059320000000000,
   363308178383450455133892570362678395970300290478972793972552463200355643102298938188960624318977081841649160000000000,
   1928849977179399190927097399689563331017247882969321278066892448815215804021884395545346008445477264535640000000000,
   -4021745557849491429498554940174522578007547890082979897411016838185120341655493993036765571550113605080000000000,
   36748877295385760613714450390980727676089542851791263612609856576882105728263451636513640644759218440000000000,
   56118523786537885139244283811254052314379324140257186081125096878325690839037396280445325881118760000000000,
   -981231917659995216019858458644243827019241193001031437712812385298659660304512805757850844069440000000000,
   -3160483124411246996024501838274298640563211278413154481849611759436568839544403488424224672680000000000,
   261967883923762148414339756382228933333440484418550599668917817591543335795829983728058813160000000000,
   -3715782095595734518529727582341715897187712384257162953949459693540965992965463190526249560000000000,
   29162077297498119600251247337861871796435191848956680851242780351648503093766234682458360000000000,
   -127739849645390943289291481012021129417412360263599043250032950800284195401398941238240000000000,
   174455328401544176665655398424583442882540044483104860121586031702709070009311597040000000000,
   -5292593441673488202407705028654427829349544321889025756485462770486913183789691000000000000,
   161931858505890480543540762182269738487203424230505491602083899876807810051237440000000000,
   -2392779656540801272201015991197204347739413857246107084475088222975551174303760000000000,
   24961865264695940737870155537944084887628757462672973567279806629654939830560000000000,
   -596963369785769756662295659978361911397868050378694110798739635157333099120000000000,
   -7557797312536356692793247779508249225493405910573390818069874312011094720000000000,
   -15794876618385039589728381830548581136468645931556746992438438006014000000000000,
   197741134977498238050297398531645733052172687299572647529152844223680000000000,
   -2100324642043863041349716518355101717111892294711133066823861022160000000000,
   11251698716509570789464220739580262042976178702913066051335142080000000000,
   -50803580517621212868983582712242385533264462529098706832647600000000000,
   288107875770856528301915707818163175324753123605893741204960000000000,
   -5534350795668526887393708634420217672918494362765597446880000000000,
   92451684215748886239362424797536732088393709277066972560000000000,
   -1044501107268516050599226725669765671090609799119835440000000000,
   8500490153085338291233184373091514177458218429383040000000000,
   -51726955633414517753208600742199804064259271073840000000000,
   327362569368954884435922361585439812458119558880000000000,
   -3509297411950024937660639181191712599780929200000000000,
   48451952040198621024471415113270007968007440000000000,
   -529942569877163885307586694668798947570720000000000,
   10826009337990107344442901716204814610800000000000,
   44391182900511358843147402682703705600000000000,
   -83428499585083457724078100437507840000000000,
   -490594761370653825415965648675840000000000,
   14244598805688175443416825250000000000000,
   -127666960272716346241980426480000000000,
   986973503323922927850430800000000000,
   -7496538064699465439252640000000000,
   71078416450614426553440000000000,
   -788833549030459864800000000000,
   8276973182301963360000000000,
   -74853668991132480000000000,
   576863345306400000000000,
   -4238280069360000000000,
   35056860000000000000,
   -348896400000000000,
   3352800000000000,
   -55200000000000,
   0,
   0,
   0,
   0]

def S : ℤ := 2^118
def D : ℤ := 10^10

/-- The residual multiplied by the common denominator D S⁵. -/
def residual : Expr :=
  let dU := mul (const (16 * D * S^4)) (data (prime u))
  let bias := const (-78575827403 * S^5)
  let U := data u
  let M := data m
  let N := data n
  let N2 := mul N N
  let Na := mul (const (-120 * D)) (mul (mul (mul M M) (mul M (data h)))
    (add (const (115*S)) (mul (const (-1)) U)))
  let K := mul (const (36 * D)) (mul (mul N2 N2) (add U (const (12*S))))
  let leak := mul (const (-3 * 10^6 * S^4)) (add (const (10613*S)) (mul (const (-1000)) U))
  add (add (add dU bias) Na) (add K leak)

def denom : ℤ := D * S^5
def budget : ℤ := denom / 10^30

theorem cert : verify (2^660) budget residual remainder = true := by decide +kernel

noncomputable def path (p : List ℤ) (s : ℝ) : ℝ := curve (s*16) p / S

theorem path_deriv (s : ℝ) : HasDerivAt (path u) (curve (s*16) (prime u) * 16 / S) s := by
  have hd := (prime_deriv u (s*16)).scomp s ((hasDerivAt_id' s).mul_const 16)
  unfold path
  simpa only [Function.comp_def,smul_eq_mul,one_mul,mul_comm (16:ℝ)] using hd.div_const (S:ℝ)

theorem expression (s : ℝ) :
    residual.value (s*16) = (deriv (path u) s -
      HHHit.drive (78575827403 / 10^10) (path u s) (path m s) (path n s) (path h s)) * denom := by
  rw [(path_deriv s).deriv]
  simp only [path,residual,denom,D,Expr.value,HHHit.drive]
  push_cast
  have pos : (0:ℝ) < (S:ℝ) := by norm_num [S]
  field_simp
  ring

/-- In physical units the entire central trial step satisfies the voltage
equation up to an absolute defect at most 10⁻³⁰. -/
theorem voltage {s : ℝ} (hs : s ∈ Set.Icc (0:ℝ) (1/16)) :
    |deriv (path u) s -
      HHHit.drive (78575827403 / 10^10) (path u s) (path m s) (path n s) (path h s)| ≤ 1/10^30 := by
  have ht : |s*16| ≤ 1 := abs_le.mpr ⟨by linarith [hs.1],by linarith [hs.2]⟩
  have hw := Expr.verified cert ht
  have pos : (0:ℝ) < (denom:ℝ) := by exact_mod_cast (show 0 < denom by decide +kernel)
  rw [expression,abs_mul,abs_of_pos pos] at hw
  apply le_of_mul_le_mul_right _ pos
  apply hw.trans
  rw [one_div,inv_mul_eq_div,le_div_iff₀ (by positivity)]
  exact_mod_cast (show budget * 10^30 ≤ denom by decide +kernel)

end HHPacked.First
#print axioms HHPacked.First.cert
#print axioms HHPacked.First.voltage

````

### `formal/Flow.lean`

````lean
<!-- R6 formal/Flow.lean 5934 86a991d0c86b00afb1d4def035cf02654d71c59cc7d119a78d4c564dae61eb14 -->
import Global
import Laws
import Unchart

/-!
# Jointly continuous forward HH flow in the parameter and state
Add the drive as a constant fifth state. Clipping is used only to construct a
continuous extension. The physical solutions starting in Safe never hit a
clipping face, so the final equation is the original, unmodified HH field.
-/
noncomputable section
namespace HHHit
open Set HHSection
open scoped NNReal

abbrev Aug := ℝ × State

def project (p : Aug) : Aug := (max 7 (min 9 p.1), clip p.2)
def lifted (p : Aug) : Aug := (0, field p.1 p.2)
def rhs := lifted ∘ project

def domain : Set Aug := Icc (7:ℝ) 9 ×ˢ Icc (-20:ℝ) 130 ×ˢ Icc (0:ℝ) 1 ×ˢ
  Icc (0:ℝ) 1 ×ˢ Icc (0:ℝ) 1

theorem proj_mem (x : Aug) : project x ∈ domain := by
  have c (a b x : ℝ) (ab : a ≤ b) : max a (min b x) ∈ Icc a b :=
    ⟨le_max_left _ _,max_le ab (min_le_left _ _)⟩
  exact ⟨c _ _ _ (by norm_num),c _ _ _ (by norm_num),c _ _ _ (by norm_num),
    c _ _ _ (by norm_num),c _ _ _ (by norm_num)⟩

theorem proj_lip : ∃ K, LipschitzWith K project := by
  have c {K : ℝ≥0} {f : Aug → ℝ} (a b : ℝ) (h : LipschitzWith K f) :=
    (LipschitzWith.const a).max ((LipschitzWith.const b).min h)
  have l : LipschitzWith 1 (@Prod.fst ℝ State) := LipschitzWith.prod_fst
  have r : LipschitzWith 1 (@Prod.snd ℝ State) := LipschitzWith.prod_snd
  have t := LipschitzWith.prod_snd.comp r
  have e := LipschitzWith.prod_snd.comp t
  exact ⟨_,(c 7 9 l).prodMk ((c (-20) 130 (LipschitzWith.prod_fst.comp r)).prodMk
    ((c 0 1 (LipschitzWith.prod_fst.comp t)).prodMk
      ((c 0 1 (LipschitzWith.prod_fst.comp e)).prodMk (c 0 1 (LipschitzWith.prod_snd.comp e)))))⟩

theorem lifted_C1 : ContDiff ℝ 1 lifted := by
  have h : lifted = fun p : Aug => ((0:ℝ),field 0 p.2 + (p.1,(0:Y))) := by
    funext p
    simp [lifted,field,drive,Prod.mk_add_mk]
    ring
  rw [h]
  exact contDiff_const.prodMk (((field_C1 0).comp contDiff_snd).add
    (contDiff_fst.prodMk contDiff_const))

theorem compact_domain : IsCompact domain :=
  isCompact_Icc.prod (isCompact_Icc.prod (isCompact_Icc.prod
    (isCompact_Icc.prod isCompact_Icc)))

theorem rhs_lip : ∃ K, LipschitzWith K rhs := by
  obtain ⟨L,hL⟩ := LocallyLipschitzOn.exists_lipschitzOnWith_of_compact compact_domain
    lifted_C1.locallyLipschitz.locallyLipschitzOn
  obtain ⟨K,hK⟩ := proj_lip
  refine ⟨L*K, LipschitzWith.of_dist_le_mul fun x y => ?_⟩
  have a := (hL.dist_le_mul _ (proj_mem x) _ (proj_mem y)).trans
    (mul_le_mul_of_nonneg_left (hK.dist_le_mul x y) (NNReal.coe_nonneg L))
  simpa only [NNReal.coe_mul,mul_assoc,rhs,Function.comp_apply] using a

theorem rhs_bounded : ∃ B : ℝ, ∀ x, ‖rhs x‖ ≤ B := by
  obtain ⟨B,hB⟩ := compact_domain.exists_bound_of_continuousOn lifted_C1.continuous.continuousOn
  exact ⟨B,fun x => hB _ (proj_mem x)⟩

def view (P : State × ℝ → State) : Obs :=
  fun q => unchart (P (physical (0,q.1),q.2))

theorem view_orbit (P : State × ℝ → State) (z : Y) (t : ℝ) :
    orbit (view P) z t = P (physical (0,z),t) := physical_unchart _

theorem Complete.evolves {J : ℝ} {P : State × ℝ → State} (p : Complete J P) :
    Evolves J (view P) where
  joint := unchart_cont.comp (p.joint.comp
    ((physical_cont.comp (continuous_const.prodMk continuous_fst)).prodMk continuous_snd))
  start := fun x _ => by rw [view,p.start,unchart_physical]
  solves := by
    intro x hx t ht
    rw [show orbit (view P) x = fun s => P (physical (0,x),s) from funext (view_orbit P x)]
    exact p.solves _ (safe_start hx) t ht.1

/-- One choice simultaneously works at every current in the wide band. -/
theorem family_exists :
    ∃ F : Aug × ℝ → State, Continuous F ∧
    ∀ J, Wide J → Complete J (fun q => F ((J,q.1),q.2)) := by
  obtain ⟨A,ca,start,sol⟩ := HHGlobal.bounded_flow rhs rhs_lip rhs_bounded
  have conserved (p : Aug) (t : ℝ) : (A (p,t)).1 = p.1 := by
    have d (r : ℝ) : HasDerivAt (fun s => (A (p,s)).1) 0 r :=
      by simpa [rhs,lifted] using (sol p r).hasFDerivAt.fst.hasDerivAt
    have e := is_const_of_deriv_eq_zero (f := fun s => (A (p,s)).1)
      (fun r => (d r).differentiableAt) (fun r => (d r).deriv) t 0
    simpa only [start] using e
  refine ⟨fun x => (A x).2,ca.snd,?_⟩
  intro J hj
  have fixed : max 7 (min 9 J) = J := by
    obtain ⟨h,k⟩ := abs_le.mp hj
    rw [min_eq_right (by linarith : J ≤ 9),max_eq_right (by linarith : 7 ≤ J)]
  have init (z : State) : (A ((J,z),0)).2 = z := by rw [start]
  have de (z : State) (t : ℝ) :
      HasDerivAt (fun u => (A ((J,z),u)).2) (field J (clip (A ((J,z),t)).2)) t := by
    have h := (sol (J,z) t).hasFDerivAt.snd.hasDerivAt
    simpa [rhs,lifted,project,conserved,fixed] using h
  have safe (z : State) (hz : Safe z) :=
    safe_forever hj _ (by rw [init];exact hz) (de z)
  refine ⟨ca.snd.comp ((continuous_const.prodMk continuous_fst).prodMk continuous_snd),
    init,safe,?_⟩
  intro z hz t ht
  have h := de z t
  rw [clip_eq (safe z hz t ht)] at h
  exact h

def family : Aug × ℝ → State := family_exists.choose
def flow (J : ℝ) : State × ℝ → State := fun q => family ((J,q.1),q.2)
def observed (J : ℝ) : Obs := view (flow J)

theorem family_cont : Continuous family := family_exists.choose_spec.1

theorem flow_complete {J : ℝ} (hj : Wide J) : Complete J (flow J) :=
  family_exists.choose_spec.2 J hj

theorem observed_evolves {J : ℝ} (hj : Wide J) : Evolves J (observed J) :=
  (flow_complete hj).evolves

theorem observed_joint : Continuous (fun z : ℝ × Y × ℝ => observed z.1 z.2) := by
  unfold observed view flow
  exact unchart_cont.comp (family_cont.comp
    ((continuous_fst.prodMk (physical_cont.comp
      (continuous_const.prodMk continuous_snd.fst))).prodMk continuous_snd.snd))

end HHHit
#print axioms HHHit.family_exists
#print axioms HHHit.flow_complete
#print axioms HHHit.observed_evolves
#print axioms HHHit.observed_joint

````

### `formal/GateError.lean`

````lean
<!-- R6 formal/GateError.lean 6299 ab5d62cc95911d8e87cebbc836104b1944c284572073c07ddfc708a078d00f06 -->
import PackedGates
import ExpStability

/-!
# From cleared polynomial identities to true gate residuals

Both activation quotients are evaluated away from their removable
singularities on this short step. The true denominator is at least 1/2.
The polynomial surrogate then has denominator at least 1/4. The proof
divides only after checking these inequalities and does not require any
upper bound on the surrogate derivative.
-/
namespace HHPacked.First
open Real

private theorem transfer {d e x y D B b : ℝ}
    (d0 : 1/2 ≤ d) (close : |e-d| ≤ 1/10^26) (small : |y| ≤ 4)
    (eq : x*d = y) (rate : |B-b| ≤ 4/10^26)
    (res : |(D+b)*e - y| ≤ 1/10^28) :
    |D - (x - B)| ≤ 1/10^22 := by
  have dp : 0 < d := by linarith only [d0]
  have ep : 1/4 ≤ e := by linarith only [d0,(abs_le.mp close).1]
  have xSmall : |x| ≤ 8 := by
    rw [← eq,abs_mul,abs_of_pos dp] at small
    exact le_of_mul_le_mul_right (by linarith only [small,d0]) dp
  have extra : |x*(e-d)| ≤ 8*(1/10^26) := by
    rw [abs_mul]
    exact mul_le_mul xSmall close (abs_nonneg _) (by norm_num)
  have bound : |(D+b-x)*e| ≤ 1/10^28 + 8*(1/10^26) := by
    rw [show (D+b-x)*e = ((D+b)*e-y)-x*(e-d) by rw [← eq];ring]
    exact (abs_sub _ _).trans (add_le_add res extra)
  rw [abs_mul,abs_of_pos (by linarith only [ep] : 0 < e)] at bound
  have lower := mul_le_mul_of_nonneg_left ep (abs_nonneg (D+b-x))
  have sum : |D-(x-B)| ≤ |D+b-x| + |B-b| := by
    rw [show D-(x-B) = (D+b-x)+(B-b) by ring]
    exact abs_add_le _ _
  linarith only [lower,bound,sum,rate]

private theorem activated {a M b B k g c D : ℝ}
    (apos : 1/2 ≤ a) (alim : a ≤ 3) (gates : 0 ≤ g ∧ g ≤ 1)
    (kap : 0 ≤ k ∧ k ≤ 4) (scale : 0 ≤ c ∧ c ≤ 1)
    (alpha : |M - exp a| ≤ 1/10^26) (beta : |B - exp b| ≤ 1/10^26)
    (res : |(D + k * B * g) * (M-1) - a * c * (1-g)| ≤ 1/10^28) :
    |D - (HHHit.psi a * c * (1-g) - k * exp b * g)| ≤ 1/10^22 := by
  have pa : 0 < a := by linarith only [apos]
  have d0 : 1/2 ≤ exp a - 1 := by linarith only [apos,add_one_le_exp a]
  refine transfer (d := exp a - 1) d0 ?_ ?_ ?_ ?_ res
  · simpa only [sub_sub_sub_cancel_right] using alpha
  · have p : 0 ≤ 1-g := by linarith only [gates.2]
    rw [abs_of_nonneg (mul_nonneg (mul_nonneg pa.le scale.1) p)]
    have q := mul_le_of_le_one_right (mul_nonneg pa.le scale.1)
      (show 1-g ≤ 1 by linarith only [gates.1])
    exact q.trans ((mul_le_of_le_one_right pa.le scale.2).trans
      (alim.trans (by norm_num)))
  · rw [HHHit.psi,if_neg pa.ne']
    have ne : exp a - 1 ≠ 0 := by linarith only [d0]
    rw [show a / (exp a - 1) * c * (1 - g) * (exp a - 1) =
      a / (exp a - 1) * (exp a - 1) * c * (1 - g) by ring,div_mul_cancel₀ _ ne]
  · rw [abs_sub_comm,← sub_mul,← mul_sub,abs_mul,abs_mul,
      abs_of_nonneg kap.1,abs_of_nonneg gates.1]
    exact (mul_le_of_le_one_right (mul_nonneg kap.1 (abs_nonneg _)) gates.2).trans
      ((mul_le_mul kap.2 beta (abs_nonneg _) (by norm_num)).trans (by norm_num))

private theorem inactivated {a A b B g D : ℝ}
    (gates : 0 ≤ g ∧ g ≤ 1)
    (alpha : |A - exp a| ≤ 1/10^26) (beta : |B - exp b| ≤ 1/10^26)
    (res : |(D - 7/100 * A * (1-g)) * (1+B) + g| ≤ 1/10^28) :
    |D - (7/100 * exp a * (1-g) - g / (1+exp b))| ≤ 1/10^22 := by
  have d0 : 1/2 ≤ 1 + exp b := by linarith only [exp_pos b]
  rw [show 7/100 * exp a * (1-g) - g / (1+exp b) =
    -(g / (1+exp b)) - -(7/100 * exp a * (1-g)) by ring]
  refine transfer (e := 1+B) (y := -g) (b := -(7/100 * A * (1-g))) d0 ?_ ?_ ?_ ?_ ?_
  · simpa only [add_sub_add_left_eq_sub] using beta
  · rw [abs_neg,abs_of_nonneg gates.1]
    linarith only [gates.2]
  · rw [neg_mul, div_mul_cancel₀]
    linarith only [d0]
  · have p : 0 ≤ 1-g := by linarith only [gates.2]
    rw [neg_sub_neg,← sub_mul,← mul_sub,abs_mul,abs_mul,abs_of_nonneg p,
      abs_of_pos (by norm_num : (0:ℝ) < 7/100)]
    exact (mul_le_of_le_one_right (mul_nonneg (by norm_num) (abs_nonneg _))
      (show 1-g ≤ 1 by linarith only [gates.1])).trans
      ((mul_le_mul_of_nonneg_left alpha (by norm_num)).trans (by norm_num))
  · simpa only [sub_neg_eq_add,sub_eq_add_neg,neg_neg] using res

variable {s : ℝ}

theorem m_true (hs : s ∈ Set.Icc (0:ℝ) (1/16))
    (acc : ∀ i, |path (ecurve i) s - exp (arg i s)| ≤ 1/10^26) :
    |deriv (path m) s - (HHHit.psi ((25-path u s)/10) * (1-path m s) -
      4 * exp (-path u s/18) * path m s)| ≤ 1/10^22 := by
  have g : 0 ≤ path m s ∧ path m s ≤ 1 := by
    constructor <;> linarith only [(m_box hs).1,(m_box hs).2]
  have a : 1/2 ≤ arg .am s ∧ arg .am s ≤ 3 := by
    simp only [arg]
    constructor <;> linarith only [(u_box hs).1,(u_box hs).2]
  have p := activated (k := 4) (c := 1) (D := deriv (path m) s)
    a.1 a.2 g (by norm_num) (by norm_num) (acc .am) (acc .bm)
    (by simpa only [mul_one] using m_defect hs)
  simpa only [mul_one,arg] using p

theorem n_true (hs : s ∈ Set.Icc (0:ℝ) (1/16))
    (acc : ∀ i, |path (ecurve i) s - exp (arg i s)| ≤ 1/10^26) :
    |deriv (path n) s - (HHHit.psi ((10-path u s)/10) / 10 * (1-path n s) -
      exp (-path u s/80) * path n s / 8)| ≤ 1/10^22 := by
  have g : 0 ≤ path n s ∧ path n s ≤ 1 := by
    constructor <;> linarith only [(n_box hs).1,(n_box hs).2]
  have a : 1/2 ≤ arg .an s ∧ arg .an s ≤ 3 := by
    simp only [arg]
    constructor <;> linarith only [(u_box hs).1,(u_box hs).2]
  have r (x y : ℝ) : 1 / 8 * x * y = x * y / 8 := by ring
  have q (x : ℝ) : x * (1/10) = x / 10 := by ring
  have p := activated (k := 1/8) (c := 1/10) (D := deriv (path n) s)
    a.1 a.2 g (by norm_num) (by norm_num) (acc .an) (acc .bn)
    (by simpa only [r,q] using n_defect hs)
  simpa only [arg,r,q] using p

theorem h_true (hs : s ∈ Set.Icc (0:ℝ) (1/16))
    (acc : ∀ i, |path (ecurve i) s - exp (arg i s)| ≤ 1/10^26) :
    |deriv (path h) s - (7/100 * exp (-path u s/20) * (1-path h s) -
      path h s / (1 + exp ((30-path u s)/10)))| ≤ 1/10^22 := by
  have g : 0 ≤ path h s ∧ path h s ≤ 1 := by
    constructor <;> linarith only [(h_box hs).1,(h_box hs).2]
  exact inactivated g (acc .ah) (acc .bh) (h_defect hs)
end HHPacked.First

#print axioms HHPacked.First.m_true
#print axioms HHPacked.First.n_true
#print axioms HHPacked.First.h_true

````

### `formal/Global.lean`

````lean
<!-- R6 formal/Global.lean 3775 06d6734b22459d4765647e88b70f51215953a3710db3a787ec893ccf6de5bc68 -->
import Mathlib.Analysis.ODE.ExistUnique

/-!
# Complete flow for a bounded globally Lipschitz vector field

Apply Picard–Lindelöf on time intervals of arbitrary finite length.
The solution ball grows with the chosen time bound. Uniqueness on the
intersection of two time intervals makes the resulting local definitions
agree. This gives joint continuity even where the chosen intervals change.
-/
namespace HHGlobal
open Metric Set Filter
open scoped NNReal Topology

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [CompleteSpace E]

theorem bounded_flow (f : E → E) (hl : ∃ K, LipschitzWith K f)
    (hb : ∃ B : ℝ, ∀ x, ‖f x‖ ≤ B) :
    ∃ X : E × ℝ → E, Continuous X ∧ (∀ x, X (x,0) = x) ∧
      ∀ x t, HasDerivAt (fun r => X (x,r)) (f (X (x,t))) t := by
  obtain ⟨K,hK⟩ := hl
  obtain ⟨B,hB⟩ := hb
  let L : ℝ≥0 := ⟨B,(norm_nonneg _).trans (hB 0)⟩
  have solve (a : E) (R : ℝ≥0) : ∃ F : E × ℝ → E,
      (∀ x ∈ closedBall a 1, F (x,0) = x ∧ ∀ t : ℝ, |t| < R →
        HasDerivAt (fun s => F (x,s)) (f (F (x,t))) t) ∧
      ContinuousOn F (closedBall a 1 ×ˢ Icc (-(R:ℝ)) (R:ℝ)) := by
    let t₀ : Icc (-(R:ℝ)) (R:ℝ) := ⟨0, neg_nonpos.mpr R.2, R.2⟩
    have h : IsPicardLindelof (fun _ => f) t₀ a (L * R + 1) 1 L K :=
      IsPicardLindelof.of_time_independent (fun x _ => hB x) hK.lipschitzOnWith
        (by simp [t₀])
    obtain ⟨F,hF,cF⟩ := h.exists_forall_mem_closedBall_eq_hasDerivWithinAt_continuousOn
    rw [NNReal.coe_one] at cF hF
    refine ⟨F, ?_, cF⟩
    intro x hx
    refine ⟨(hF x hx).1, fun t ht => ?_⟩
    have ht' := abs_lt.mp ht
    exact ((hF x hx).2 t ⟨ht'.1.le,ht'.2.le⟩).hasDerivAt (Icc_mem_nhds ht'.1 ht'.2)
  choose F sol cont using solve
  have self (x : E) : x ∈ closedBall x 1 := mem_closedBall_self zero_le_one
  let radius (t : ℝ) : ℝ≥0 := ⟨|t|+1,add_nonneg (abs_nonneg _) zero_le_one⟩
  have large (t : ℝ) : |t| < radius t := lt_add_one _
  let X : E × ℝ → E := fun p => F p.1 (radius p.2) p
  have agree (a : E) (R : ℝ≥0) (x : E) (hx : x ∈ closedBall a 1) (t : ℝ) (ht : |t| < R) :
      X (x,t) = F a R (x,t) := by
    let b := min (radius t : ℝ) (R : ℝ)
    have tb : |t| < b := lt_min (large t) ht
    have pos : 0 < b := (abs_nonneg _).trans_lt tb
    have same := ODE_solution_unique_of_mem_Ioo
      (v := fun _ => f) (s := fun _ => univ) (K := K)
      (f := fun u => F x (radius t) (x,u)) (g := fun u => F a R (x,u))
      (a := -b) (b := b) (t₀ := 0) (fun _ _ => hK.lipschitzOnWith)
      ⟨neg_lt_zero.mpr pos,pos⟩
      (fun u hu => ⟨(sol x (radius t) x (self x)).2 u
        (lt_of_lt_of_le (abs_lt.mpr hu) (min_le_left _ _)),mem_univ _⟩)
      (fun u hu => ⟨(sol a R x hx).2 u
        (lt_of_lt_of_le (abs_lt.mpr hu) (min_le_right _ _)),mem_univ _⟩)
      ((sol x (radius t) x (self x)).1.trans (sol a R x hx).1.symm)
    exact same (abs_lt.mp tb)
  refine ⟨X, continuous_iff_continuousAt.mpr ?_, fun x => (sol x _ x (self x)).1, ?_⟩
  · rintro ⟨x,t⟩
    let R := radius t
    obtain ⟨l,r⟩ := abs_lt.mp (large t)
    have mem : closedBall x 1 ×ˢ Icc (-(R:ℝ)) (R:ℝ) ∈ 𝓝 (x,t) :=
      prod_mem_nhds (closedBall_mem_nhds x one_pos) (Icc_mem_nhds l r)
    apply ((cont x R).continuousAt mem).congr_of_eventuallyEq
    filter_upwards [prod_mem_nhds (closedBall_mem_nhds x one_pos) (Ioo_mem_nhds l r)] with p hp
    exact agree x R p.1 hp.1 p.2 (abs_lt.mpr hp.2)
  · intro x t
    apply ((sol x _ x (self x)).2 t (large t)).congr_of_eventuallyEq
    obtain ⟨l,r⟩ := abs_lt.mp (large t)
    filter_upwards [Ioo_mem_nhds l r] with s hs
    exact agree x _ x (self x) s (abs_lt.mpr hs)

end HHGlobal
#print axioms HHGlobal.bounded_flow

````

### `formal/Growth.lean`

````lean
<!-- R6 formal/Growth.lean 6469 a2469bcade8ab48c00b582890781d5b089412edccfa14603a2101d62d325b44e -->
import Plan

/-!
# A lower bound for the width introduced by enclosing the whole vector field

If the input for the m gate is an interval, evaluating its whole derivative
interval and adding a multiple of that interval loses the negative
feedback in the m equation. The resulting width expansion is independent
of the time mesh and of the trajectories under consideration.
-/
noncomputable section
namespace HHBox
open Real HHHit

/-- The tangent of ψ at the origin is a global lower bound. -/
theorem psi_tangent (x : ℝ) : 1 - x/2 ≤ HHHit.psi x := by
  let f := fun z : ℝ => (z-2)*exp z + z + 2
  have mono : Monotone f := by
    have der (z : ℝ) : HasDerivAt f ((z-1)*exp z + 1) z := by
      have d := (((((hasDerivAt_id' z).sub_const 2).mul (hasDerivAt_exp z)).add
        (hasDerivAt_id' z)).add_const 2)
      rw [show (z-1)*exp z + 1 = (1 * exp z + (z-2)*exp z)+1 by ring]
      exact d
    refine monotone_of_hasDerivAt_nonneg der ?_
    intro z
    have a := HHRates.tangent 0 z
    rw [exp_zero] at a
    change 0 ≤ (z-1)*exp z + 1
    linarith only [a]
  rcases lt_trichotomy x 0 with hx | hx | hx
  · rw [HHHit.psi,if_neg hx.ne,le_div_iff_of_neg (sub_neg.mpr (exp_lt_one_iff.mpr hx))]
    have a := mono hx.le
    simp only [f,exp_zero] at a
    linarith only [a]
  · simp [HHHit.psi,hx]
  · rw [HHHit.psi,if_neg hx.ne',le_div_iff₀ (sub_pos.mpr (one_lt_exp_iff.mpr hx))]
    have a := mono hx.le
    simp only [f,exp_zero] at a
    linarith only [a]

private theorem log_bound : log (9/40) ≤ -(37/25) := by
  have hi : exp (37/50) ≤ 21/10 := by
    have h := (abs_le.mp (Real.exp_bound (x := 37/50) (by norm_num)
      (n := 6) (by decide))).2
    norm_num [Finset.sum_range_succ,Nat.factorial] at h
    linarith
  have h2 : exp (37/25) ≤ 40/9 := by
    rw [show (37:ℝ)/25 = 37/50 + 37/50 by norm_num, exp_add]
    exact (mul_self_le_mul_self (exp_pos _).le hi).trans (by norm_num)
  rw [log_le_iff_le_exp (by norm_num),exp_neg,← one_div,le_div_iff₀ (exp_pos _)]
  linarith only [h2]

/-- The two activation rates always sum to at least 1.98 per millisecond.
The tangent to exp was chosen to cancel the affine voltage term. -/
theorem m_rate (u : ℝ) :
    99/50 ≤ HHHit.psi ((25-u)/10) + 4 * exp (-u/18) := by
  have k := HHRates.tangent (-u/18) (log (9/40))
  rw [exp_log (by norm_num)] at k
  linarith only [k,psi_tangent ((25-u)/10),log_bound]

theorem growth_15 : (7000000000000:ℝ) ≤ exp (99/50*15) := by
  have lower : 269/100 ≤ exp (99/100) := by
    have h := (abs_le.mp (Real.exp_bound (x := 99/100) (by norm_num)
      (n := 7) (by decide))).1
    norm_num [Finset.sum_range_succ,Nat.factorial] at h
    linarith
  rw [show (99:ℝ)/50*15 = ((30:ℕ):ℝ)*(99/100) by norm_num,exp_nat_mul]
  exact le_trans (by norm_num : (7000000000000:ℝ) ≤ (269/100)^30)
    (pow_le_pow_left₀ (by norm_num) lower 30)

def I.diam (i : I) : ℝ := val i.hi - val i.lo

def mass (a : Int) (b : B) : ℝ := exp (-(99/50)*val a) * b.m.diam

variable {J : ℝ} {j : I} {b t v : B} {a dt : Int} {l : Leg}

theorem B.point (ord : b.ordered = true) :
    b.Holds (val b.u.lo,val b.m.lo,val b.n.lo,val b.h.lo) := by
  simp only [ordered,decide_eq_true_eq] at ord
  exact ⟨⟨le_rfl,val_le.mpr ord.1⟩,⟨le_rfl,val_le.mpr ord.2.1⟩,
    ⟨le_rfl,val_le.mpr ord.2.2.1⟩,⟨le_rfl,val_le.mpr ord.2.2.2⟩⟩

theorem m_spread {z : State} (ht : t.Holds z)
    (speed : ∀ y, t.Holds y → v.Holds (field J y)) :
    99/50 * t.m.diam ≤ v.m.diam := by
  have order : val t.m.lo ≤ val t.m.hi := ht.2.1.1.trans ht.2.1.2
  have lo := (speed (z.1,val t.m.hi,z.2.2)
    ⟨ht.1,⟨order,le_rfl⟩,ht.2.2⟩).2.1.1
  have hi := (speed (z.1,val t.m.lo,z.2.2)
    ⟨ht.1,⟨le_rfl,order⟩,ht.2.2⟩).2.1.2
  simp only [field] at lo hi
  unfold I.diam
  linarith only [lo,hi,mul_le_mul_of_nonneg_right (m_rate z.1) (sub_nonneg.mpr order)]

private theorem actual_width {x y p q : I} {d : ℝ}
    (hx : val x.lo ≤ val x.hi) (hy : val y.lo ≤ val y.hi)
    (hd : p.Holds d) (h : ∀ w, (x.add (p.mul y)).Holds w → q.Holds w) :
    x.diam + d * y.diam ≤ q.diam := by
  have lo := (h _ (I.hadd ⟨le_rfl,hx⟩ (I.hmul hd ⟨le_rfl,hy⟩))).1
  have hi := (h _ (I.hadd ⟨hx,le_rfl⟩ (I.hmul hd ⟨hy,le_rfl⟩))).2
  unfold I.diam
  linarith only [lo,hi]

private theorem retain {u w z v d : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v) (hd : 0 < d)
    (cover : u + d*v ≤ z) (endpt : u + d*v ≤ w) (growth : 99/50*z ≤ v) :
    u ≤ exp (-(99/50)*d) * w := by
  have vv := (mul_le_mul_of_nonneg_left cover (by norm_num : (0:ℝ) ≤ 99/50)).trans growth
  have rhs := mul_le_mul_of_nonneg_right (add_one_le_exp (-(99/50)*d))
    (add_nonneg hu (mul_nonneg hd.le hv))
  exact le_trans (by linarith only [mul_le_mul_of_nonneg_right vv hd.le]) (rhs.trans
    (mul_le_mul_of_nonneg_left endpt (exp_pos _).le))

/-- Every accepted step increases the exponentially discounted width,
including the effect of any outward rounding and optional enlargement. -/
theorem Leg.mass_step (ord : b.ordered = true) (hj : j.Holds J)
    (ok : l.check j a b = true) : mass a b ≤ mass (a+l.dt) l.next := by
  simp only [check,Bool.and_eq_true,B.slabOK] at ok
  have step := ok.1.2.1
  have pos := B.dt_pos step
  simp only [B.stepOK,B.inside,Bool.and_eq_true] at step
  have inner := B.mono (B.point ord)
    (show b.inside l.tube = true by simp only [B.inside,Bool.and_eq_true]; exact step.1.2)
  have speed := vel_sound hj ok.1.1.1
  have spread := m_spread inner.holds speed
  let v := vel j l.tube
  have vk := (speed _ inner.holds).2.1
  have le : val v.m.lo ≤ val v.m.hi := vk.1.trans vk.2
  have bk := (B.point ord).2.1
  have prev : val b.m.lo ≤ val b.m.hi := bk.1.trans bk.2
  have span : (I.mk 0 l.dt).Holds (val l.dt) := ⟨val_zero.trans_le pos.le,le_rfl⟩
  have tube : b.m.diam + val l.dt * v.m.diam ≤ l.tube.m.diam :=
    actual_width prev le span (fun _ h => (I.mono h step.2.1.1.2).holds)
  have sub := ok.2
  simp only [B.subset,Bool.and_eq_true] at sub
  have next : b.m.diam + val l.dt * v.m.diam ≤ l.next.m.diam :=
    actual_width prev le (I.hpt l.dt) (fun _ h => I.enlarge h sub.1.1.2)
  have growth := retain (sub_nonneg.mpr prev) (sub_nonneg.mpr le) pos tube next spread
  unfold mass
  rw [val_add,mul_add,exp_add,mul_assoc]
  exact mul_le_mul_of_nonneg_left growth (exp_pos _).le

end HHBox
#print axioms HHBox.m_rate
#print axioms HHBox.growth_15
#print axioms HHBox.m_spread
#print axioms HHBox.Leg.mass_step

````

### `formal/Input.lean`

````lean
<!-- R6 formal/Input.lean 6053 edc03b4abfd500747af9e0f03c429ca39f0952e61ff633813e3e882bd8640eea -->
import Block
import Tiles

/-!
# Enclosing the initial section

The two horizontal charts are Horner evaluations of the exact polynomials
in Geometry.lean. The integer lists below are checked against that file over
the reals. The affine gate map is evaluated with the same dyadic operations.
Data adapted from Chase Hendrick's hh-dynamics chart as in Geometry.lean.
-/
namespace HHBox
open HHSection HHTiles HHGeometry HHHit

/-- Project the integer grid of a tile into a real interval. -/
def span8192 (lo hi : Int) : I :=
  ⟨(I.frac lo 8192).lo,(I.frac hi 8192).hi⟩

theorem hspan8192 {lo hi : Int} {u : ℝ} (l : lo ≤ 8192*u) (h : 8192*u ≤ hi) :
    (span8192 lo hi).Holds u := by
  have l' : (lo:ℝ) / (8192 : Int) ≤ u := by push_cast; linarith
  have h' : u ≤ (hi:ℝ) / (8192 : Int) := by push_cast; linarith
  exact ⟨(I.hfrac lo 8192 (by decide)).1.trans l', h'.trans (I.hfrac hi 8192 (by decide)).2⟩

def centerCoeffs : Bool → List Int
  | false => [5835445253503095000000, -16456572362756090000000,
      11784435295728329000000, -302122643584361160000, 81331114719224020000,
      -432761625048681100, -14293962429941098000, -53773195424312610000,
      42690503230744070000]
  | true => [23418539444123060000000, -4337233511389157000000,
      12736080237999294000000, -50702307741685650000, -74733779412962090000,
      312216041875330140, 14296017451670677000, 53773201025085406000,
      -42690489644689510000]

def widthCoeffs : Bool → List Int
  | false => [2500000000000000000000]
  | true => [103256122555686810000, -91396304311969060000,
      56014633543602320000, -35800164614018240000, 23241044967206950000,
      -108452654927383400, -4288436207710840500, -16131986306516422000,
      12807108175894240000]

def eval27 (a : I) : List Int → I
  | [] => I.pt 0
  | b :: bs => (I.frac b (10^27)).add (a.mul (eval27 a bs))

noncomputable def exact27 (x : ℝ) : List Int → ℝ
  | [] => 0
  | b :: bs => (b:ℝ) / ((10^27 : Int):ℝ) + x * exact27 x bs

theorem eval27_holds {a : I} {x : ℝ} (hx : a.Holds x) (bs : List Int) :
    (eval27 a bs).Holds (exact27 x bs) := by
  induction bs with
  | nil => simpa only [eval27,exact27,val_zero] using I.hpt 0
  | cons b bs ih => exact I.hadd (I.hfrac b _ (by decide +kernel)) (I.hmul hx ih)

theorem center_holds {a : I} {x : ℝ} (hx : a.Holds x) (i : Bool) :
    (eval27 a (centerCoeffs i)).Holds (Z i x) := by
  have e : Z i x = exact27 x (centerCoeffs i) := by
    cases i <;> simp [Z,label,center,za,zb,exact27,centerCoeffs] <;> ring
  rw [e]
  exact eval27_holds hx _

theorem width_holds {a : I} {x : ℝ} (hx : a.Holds x) (i : Bool) :
    (eval27 a (widthCoeffs i)).Holds (HHSection.W i x) := by
  have e : HHSection.W i x = exact27 x (widthCoeffs i) := by
    cases i <;> simp [HHSection.W,label,width,wa,wb,exact27,widthCoeffs] <;> ring
  rw [e]
  exact eval27_holds hx _

def affine18 (k a b c : Int) (x y z : I) : I :=
  (I.frac k (10^18)).add ((((I.frac a (10^18)).mul x).add
    ((I.frac b (10^18)).mul y)).add ((I.frac c (10^18)).mul z))

theorem affine18_holds (k a b c : Int) {u v w : I} {x y z : ℝ}
    (hx : u.Holds x) (hy : v.Holds y) (hz : w.Holds z) :
    (affine18 k a b c u v w).Holds ((k + ((a:ℝ)*x+b*y+c*z)) / 10^18) := by
  have h (n : Int) := I.hfrac n (10^18) (by decide +kernel)
  have eq : (k + ((a:ℝ)*x+b*y+c*z)) / 10^18 =
      (k:ℝ) / ((10^18 : Int):ℝ) +
      ((a:ℝ) / ((10^18 : Int):ℝ)*x + (b:ℝ) / ((10^18 : Int):ℝ)*y +
       (c:ℝ) / ((10^18 : Int):ℝ)*z) := by push_cast; ring
  rw [eq]
  exact I.hadd (h k) (I.hadd (I.hadd (I.hmul (h a) hx) (I.hmul (h b) hy)) (I.hmul (h c) hz))

def gateInput (x y z : I) : B :=
  ⟨I.frac 9 2,
   affine18 85083376799979680 (-34711115636964710) 17288667914616557 997234163857721900 x y z,
   affine18 376983747223914870 (-191726581453197240) 125141631291760650 66537034152858360 x y z,
   affine18 437272801513277740 (-980834367472667600) 991988242913884100 (-33118658202464190) x y z⟩

set_option maxHeartbeats 500000 in
theorem gateInput_holds {u v w : I} {x y z : ℝ}
    (hx : u.Holds x) (hy : v.Holds y) (hz : w.Holds z) :
    (gateInput u v w).Holds
      (9/2,(gates ⟨x,y,z⟩).x,(gates ⟨x,y,z⟩).y,(gates ⟨x,y,z⟩).z) := by
  refine ⟨?_,?_,?_,?_⟩
  · simpa only [gateInput,Int.cast_ofNat] using I.hfrac 9 2 (by decide)
  · simpa only [gateInput,gates,origin,dot,basis,Int.cast_neg,Int.cast_ofNat] using
      affine18_holds 85083376799979680 (-34711115636964710) 17288667914616557 997234163857721900 hx hy hz
  · simpa only [gateInput,gates,origin,dot,basis,Int.cast_neg,Int.cast_ofNat] using
      affine18_holds 376983747223914870 (-191726581453197240) 125141631291760650 66537034152858360 hx hy hz
  · simpa only [gateInput,gates,origin,dot,basis,Int.cast_neg,Int.cast_ofNat] using
      affine18_holds 437272801513277740 (-980834367472667600) 991988242913884100 (-33118658202464190) hx hy hz

def input (i : Bool) (r : HHTiles.Rect) (z : I) : B :=
  let x := span8192 r.xl r.xh
  let s := span8192 r.sl r.sh
  let a := (eval27 s (centerCoeffs i)).add ((eval27 s (widthCoeffs i)).mul x)
  let b := (I.frac (-20) 10000).add ((I.frac 28 10000).mul s)
  let c := (I.frac 1 1000000).mul z
  gateInput a b c

theorem input_holds {i : Bool} {r : HHTiles.Rect} {z : I} {p : Y}
    (hr : r.has p) (hz : z.Holds p.2.2) :
    (input i r z).Holds (physical (0,strip i p)) := by
  have hx := hspan8192 hr.1 hr.2.1
  have hs := hspan8192 hr.2.2.1 hr.2.2.2
  have ha := I.hadd (center_holds hs i) (I.hmul (width_holds hs i) hx)
  have hb := I.hadd (I.hfrac (-20) 10000 (by decide)) (I.hmul (I.hfrac 28 10000 (by decide)) hs)
  have hc := I.hmul (I.hfrac 1 1000000 (by decide)) hz
  have eb : ((-20:Int):ℝ) / (10000:Int) + ((28:Int):ℝ) / (10000:Int)*p.2.1 =
      (-20 + 28*p.2.1)/10^4 := by push_cast; ring
  have ec : ((1:Int):ℝ) / (1000000:Int) * p.2.2 = p.2.2/10^6 := by push_cast; ring
  rw [eb] at hb
  rw [ec] at hc
  simpa only [input,physical,raw,strip,zero_add] using gateInput_holds ha hb hc

end HHBox
#print axioms HHBox.input_holds

````

### `formal/Invariant.lean`

````lean
<!-- R6 formal/Invariant.lean 7611 0943f1d8151c0af64aa1c09bbef43ae0ccb631cb46c14222fd1f1d095af572ad -->
import Segment

/-!
# A forward invariant voltage and gate box

First prove a one-dimensional barrier lemma for a curve whose derivative
points strictly into the desired interval at every boundary contact.
The clipped HH vector field satisfies these inequalities independently
for all four coordinates, even if other coordinates lie outside the box.
-/
noncomputable section
namespace HHHit
open Set HHGeometry HHSection Real

def Safe (z : State) : Prop :=
  (-20 < z.1 ∧ z.1 < 130) ∧ (0 < z.2.1 ∧ z.2.1 < 1) ∧
  (0 < z.2.2.1 ∧ z.2.2.1 < 1) ∧ (0 < z.2.2.2 ∧ z.2.2.2 < 1)

def clip (x : State) : State :=
  (max (-20) (min 130 x.1),max 0 (min 1 x.2.1),
   max 0 (min 1 x.2.2.1),max 0 (min 1 x.2.2.2))

theorem clip_eq {z : State} (h : Safe z) : clip z = z := by
  rcases h with ⟨⟨a,b⟩,⟨c,d⟩,⟨e,f⟩,⟨g,k⟩⟩
  simp only [clip,min_eq_right b.le,min_eq_right d.le,min_eq_right f.le,min_eq_right k.le,
    max_eq_right a.le,max_eq_right c.le,max_eq_right e.le,max_eq_right g.le]

theorem safe_start {x : HHSection.Y} (hx : x ∈ HH.unionBox HHSection.D) :
    Safe (physical (0,x)) := by
  have one (i : Bool) : ∀ x ∈ D i, Safe (physical (0,x)) := by
    rintro _ ⟨p,hp,rfl⟩
    have hj : InBand (78575827403 / 10^10 : ℝ) := by norm_num [InBand,Near]
    have gates := (initial_upward (label i) (p := ⟨p.1,p.2.1,p.2.2⟩) hp hj).1
    rcases gates with ⟨a,b,c,d,e,k⟩
    exact ⟨by norm_num [physical],⟨a,b⟩,⟨c,d⟩,⟨e,k⟩⟩
  exact hx.elim (one false x) (one true x)

theorem psi_pos (x : ℝ) : 0 < psi x := by
  rcases lt_trichotomy x 0 with h|h|h
  · rw [psi,if_neg h.ne]
    exact div_pos_of_neg_of_neg h (sub_neg.mpr (exp_lt_one_iff.mpr h))
  · simp [psi,h]
  · rw [psi,if_neg h.ne']
    exact div_pos h (sub_pos.mpr (one_lt_exp_iff.mpr h))

private theorem stays_pos {g d : ℝ → ℝ}
    (h0 : 0 < g 0) (dg : ∀ t, HasDerivAt g (d t) t)
    (inward : ∀ t, g t = 0 → 0 < d t) (t : ℝ) (ht : 0 ≤ t) : 0 < g t := by
  have hc : Continuous g := continuous_iff_continuousAt.mpr fun s => (dg s).continuousAt
  by_contra! neg
  have comp : IsCompact (Icc 0 t ∩ g ⁻¹' {0}) :=
    isCompact_Icc.inter_right (isClosed_singleton.preimage hc)
  obtain ⟨w, hw, hwg⟩ := intermediate_value_Icc' ht hc.continuousOn
    (show (0:ℝ) ∈ Icc (g t) (g 0) from ⟨neg,h0.le⟩)
  obtain ⟨s, hs, early⟩ := comp.exists_isLeast ⟨w,hw,hwg⟩
  have zero : g s = 0 := hs.2
  have pos : 0 < s := lt_of_le_of_ne hs.1.1 (fun eq => h0.ne' (eq.symm ▸ zero))
  have L := (hasDerivAt_iff_tendsto_slope_left_right.mp (dg s)).1
  have I : ∀ᶠ x in nhdsWithin s (Iio s), x ∈ Ioo 0 s := Ioo_mem_nhdsLT pos
  obtain ⟨a,ha,hl⟩ := (I.and (L.eventually (lt_mem_nhds (inward s zero)))).exists
  rw [slope_def_field,zero,sub_zero] at hl
  have low := ((div_pos_iff.mp hl).resolve_left (fun h => (sub_neg.mpr ha.2).not_gt h.2)).1
  obtain ⟨b,hb,hbg⟩ := intermediate_value_Icc' ha.1.le hc.continuousOn
    (show (0:ℝ) ∈ Icc (g a) (g 0) from ⟨low.le,h0.le⟩)
  exact (hb.2.trans_lt ha.2).not_ge (early ⟨⟨hb.1,hb.2.trans (ha.2.le.trans hs.1.2)⟩,hbg⟩)

private theorem stays_in {g d : ℝ → ℝ} {a b : ℝ}
    (h0 : a < g 0 ∧ g 0 < b) (dg : ∀ t, HasDerivAt g (d t) t)
    (lo : ∀ t, g t = a → 0 < d t) (hi : ∀ t, g t = b → d t < 0)
    (t : ℝ) (ht : 0 ≤ t) : a < g t ∧ g t < b := by
  constructor
  · exact sub_pos.mp (stays_pos (g := fun u => g u - a) (d := d)
      (sub_pos.mpr h0.1) (fun u => (dg u).sub_const a)
      (fun u hu => lo u (sub_eq_zero.mp hu)) t ht)
  · exact sub_pos.mp (stays_pos (g := fun u => b - g u) (d := fun u => -d u)
      (sub_pos.mpr h0.2) (fun u => (dg u).const_sub b)
      (fun u hu => neg_pos.mpr (hi u (sub_eq_zero.mp hu).symm)) t ht)

private theorem voltage_lo {J : ℝ} (hj : Wide J) (z : State) (hu : z.1 = -20) :
    0 < (field J (clip z)).1 := by
  have jp : 0 < J := by
    unfold Wide at hj
    linarith [(abs_le.mp hj).1]
  have m0 : 0 ≤ (clip z).2.1 := le_max_left _ _
  have h0 : 0 ≤ (clip z).2.2.2 := le_max_left _ _
  have u : (clip z).1 = -20 := by norm_num [clip,hu]
  simp only [field,drive,u]
  have a : 0 ≤ 120 * (clip z).2.1 ^ 3 * (clip z).2.2.2 := by positivity
  linarith only [jp, a, pow_nonneg (show 0 ≤ (clip z).2.2.1 from le_max_left _ _) 4]

private theorem voltage_hi {J : ℝ} (hj : Wide J) (z : State) (hu : z.1 = 130) :
    (field J (clip z)).1 < 0 := by
  have jp : J < 8 := by
    unfold Wide at hj
    linarith [(abs_le.mp hj).2]
  have m0 : 0 ≤ (clip z).2.1 := le_max_left _ _
  have h0 : 0 ≤ (clip z).2.2.2 := le_max_left _ _
  have u : (clip z).1 = 130 := by norm_num [clip,hu]
  simp only [field,drive,u]
  have a : 0 ≤ 120 * (clip z).2.1 ^ 3 * (clip z).2.2.2 := by positivity
  linarith only [jp, a, pow_nonneg (show 0 ≤ (clip z).2.2.1 from le_max_left _ _) 4]

private theorem m_lo (J : ℝ) (z : State) (hm : z.2.1 = 0) :
    0 < (field J (clip z)).2.1 := by
  have m : (clip z).2.1 = 0 := by norm_num [clip,hm]
  simp only [field,m,sub_zero,mul_one,mul_zero]
  exact psi_pos _

private theorem m_hi (J : ℝ) (z : State) (hm : z.2.1 = 1) :
    (field J (clip z)).2.1 < 0 := by
  have m : (clip z).2.1 = 1 := by norm_num [clip,hm]
  simp only [field,m,sub_self,mul_zero,mul_one,zero_sub,neg_lt_zero]
  positivity

private theorem n_lo (J : ℝ) (z : State) (hn : z.2.2.1 = 0) :
    0 < (field J (clip z)).2.2.1 := by
  have n : (clip z).2.2.1 = 0 := by norm_num [clip,hn]
  simp only [field,n,sub_zero,mul_one,mul_zero,zero_div]
  exact div_pos (psi_pos _) (by norm_num)

private theorem n_hi (J : ℝ) (z : State) (hn : z.2.2.1 = 1) :
    (field J (clip z)).2.2.1 < 0 := by
  have n : (clip z).2.2.1 = 1 := by norm_num [clip,hn]
  simp only [field,n,sub_self,mul_zero,mul_one,zero_sub,neg_lt_zero]
  positivity

private theorem h_lo (J : ℝ) (z : State) (hh : z.2.2.2 = 0) :
    0 < (field J (clip z)).2.2.2 := by
  have h : (clip z).2.2.2 = 0 := by norm_num [clip,hh]
  simp only [field,h,sub_zero,mul_one,zero_div]
  positivity

private theorem h_hi (J : ℝ) (z : State) (hh : z.2.2.2 = 1) :
    (field J (clip z)).2.2.2 < 0 := by
  have h : (clip z).2.2.2 = 1 := by norm_num [clip,hh]
  simp only [field,h,sub_self,mul_zero,zero_sub,neg_lt_zero]
  positivity

/-- For positive times a clipped trajectory started in the open box stays
in that box. Thus along the trajectory the field needs no clipping. -/
theorem safe_forever {J : ℝ} (hj : Wide J) (f : ℝ → State) (init : Safe (f 0))
    (df : ∀ t, HasDerivAt f (field J (clip (f t))) t) : ∀ t : ℝ, 0 ≤ t → Safe (f t) := by
  intro t ht
  let d := fun u => field J (clip (f u))
  have dv (u : ℝ) : HasDerivAt (fun s => (f s).1) (d u).1 u := by
    simpa [d] using (df u).hasFDerivAt.fst.hasDerivAt
  have dm (u : ℝ) : HasDerivAt (fun s => (f s).2.1) (d u).2.1 u := by
    simpa [d] using (df u).hasFDerivAt.snd.fst.hasDerivAt
  have dn (u : ℝ) : HasDerivAt (fun s => (f s).2.2.1) (d u).2.2.1 u := by
    simpa [d] using (df u).hasFDerivAt.snd.snd.fst.hasDerivAt
  have dh (u : ℝ) : HasDerivAt (fun s => (f s).2.2.2) (d u).2.2.2 u := by
    simpa [d] using (df u).hasFDerivAt.snd.snd.snd.hasDerivAt
  exact ⟨stays_in init.1 dv (fun u => voltage_lo hj (f u)) (fun u => voltage_hi hj (f u)) t ht,
    stays_in init.2.1 dm (fun u => m_lo J (f u)) (fun u => m_hi J (f u)) t ht,
    stays_in init.2.2.1 dn (fun u => n_lo J (f u)) (fun u => n_hi J (f u)) t ht,
    stays_in init.2.2.2 dh (fun u => h_lo J (f u)) (fun u => h_hi J (f u)) t ht⟩

end HHHit
#print axioms HHHit.clip_eq
#print axioms HHHit.safe_start
#print axioms HHHit.safe_forever

````

### `formal/Landing.lean`

````lean
<!-- R6 formal/Landing.lean 6684 f2243d293f506f31697e4b1d0172b069952edad8d6845b553e949d7d5e825131 -->
import Walk
import Last
import Replay

/-!
# Six physical tests of the final-slab checker

Each test initializes the HH flow just *below* the section, in a thin
four-dimensional box close to a numerical prediction, and verifies the
actual crossing and chart bounds for all initial points of that box and
all currents of the wide band. The times attached to these boxes are
clock offsets, not verified elapsed flight times from the original chart.

The inputs were obtained by taking the central point of the leftmost leaf
of each of the six trees, using the earlier long-double midpoint solver
at the central current with a maximum step of 1/16 ms, and subtracting
2⁻²¹ ms times the field at its approximate arrival. This guess has no
logical role beyond furnishing the integers below. Nothing here proves
that the departure boxes of the trees reach these initial conditions.
-/
namespace HHBox.Landing
open HHHit HHSection HHTiles Set

structure Trial where
  u : Int
  m : Int
  n : Int
  h : Int
  offset : Int

def trial : Bool → Part → Trial
  | false, .body => ⟨5312661576400923726051,100420901949404243388,444857168108136811225,
      514553981860465576391,19362713594450335784959⟩
  | false, .low => ⟨5312661576888267338802,100423966648035277787,444877521734440032961,
      514698691773184745286,19284062470895922716677⟩
  | false, .high => ⟨5312661574234306885958,100407399554377176061,444771101501954734859,
      513977777251883344196,19741207750128861487107⟩
  | true, .body => ⟨5312661571030409533762,100386708964319646991,444618220617327210134,
      512738559067023815708,20583098980123925979130⟩
  | true, .low => ⟨5312661570208210424881,100381084303814738974,444567858762259181084,
      512252264102579089592,20931743026314874118140⟩
  | true, .high => ⟨5312661571078074076343,100387028574451603282,444620911859670605080,
      512763297667148899936,20565713374144722116610⟩

def firstBounds : Tree → Bounds
  | .leaf _ e => e
  | .xcut _ left _ | .scut _ left _ => firstBounds left

noncomputable def target (i : Bool) (k : Part) := firstBounds (HHReplay.tables i k)

def dt : Int := 2^50

def initial (r : Trial) : B :=
  ⟨⟨r.u-2^46,r.u+2^46⟩,⟨r.m-2^39,r.m+2^39⟩,⟨r.n-2^39,r.n+2^39⟩,⟨r.h-2^39,r.h+2^39⟩⟩

def slab (r : Trial) : B :=
  ⟨⟨cut-2^50,cut+2^50⟩,⟨r.m-2^40,r.m+2^44⟩,⟨r.n-2^40,r.n+2^42⟩,⟨r.h-2^40,r.h+2^40⟩⟩

def domainBox : B :=
  ⟨⟨-20*S,130*S⟩,⟨0,S⟩,⟨0,S⟩,⟨0,S⟩⟩

def check (r : Trial) (e : Bounds) : Bool :=
  let b := initial r
  let t := slab r
  let v := vel drives t
  b.inside domainBox && velOK t && b.lastOK r.offset dt t v e &&
    decide (S < v.u.lo ∧ v.u.hi < 2*S)

set_option maxHeartbeats 6000000 in
set_option maxRecDepth 12000 in
theorem checked (i : Bool) (k : Part) :
    check (trial i k) (target i k) = true ∧ (target i k).pass i k = true := by
  cases i <;> cases k <;> decide +kernel

noncomputable def center (r : Trial) : State := (val r.u, val r.m, val r.n, val r.h)

theorem populated (r : Trial) : (initial r).Inner (center r) := by
  simp only [initial,center,B.Inner,I.Inner,val_lt]
  omega

theorem inside_safe {b : B} {z : State} (hz : b.Holds z) (hb : b.inside domainBox = true) :
    Safe z := by
  have h := B.mono hz hb
  have lo : val (-20*S) = -20 := by norm_num [val,S]
  have hi : val (130*S) = 130 := by norm_num [val,S]
  simpa only [domainBox,B.Inner,I.Inner,lo,hi,val_zero,val_one,Safe] using h

theorem duration : val dt = 1/1048576 := by norm_num [val,dt,S]

/-- The test certifies a short terminal segment for every point of
each initial box. The coordinate and clock bounds are the very same
integer inequalities used on the matching leaf by the full checker. -/
theorem lands {J : ℝ} (hj : band J) (i : Bool) (k : Part)
    {z : State} (hz : (initial (trial i k)).Holds z) :
    ∃ r ∈ Ioo (0:ℝ) (1/1048576),
      (flow J (z,r)).1 = 9/2 ∧
      (∀ s ∈ Icc (0:ℝ) (1/1048576),
         (1 < (field J (flow J (z,s))).1 ∧ (field J (flow J (z,s))).1 < 2) ∧
         ((flow J (z,s)).1 = 9/2 → s = r)) ∧
      (target i k).contains (unchart (flow J (z,r))).2 (val (trial i k).offset + r) := by
  let q := trial i k
  let t := slab q
  let v := vel drives t
  let x := fun s : ℝ => flow J (z,s)
  let w := fun s : ℝ => (field J (x s)).1
  have ok := (checked i k).1
  simp only [check,B.lastOK,Bool.and_eq_true,decide_eq_true_eq] at ok
  obtain ⟨⟨⟨safe,valid⟩,⟨⟨step,below,above,_⟩,out⟩⟩,lo,hi⟩ := ok
  have sol := flow_complete hj.wide
  have init : (initial q).Holds (x 0) := by simpa only [x,sol.start] using hz
  have der (s : ℝ) (hs : s ∈ Icc 0 (0+val dt)) :
      HasDerivAt x (field J (x s)) s := sol.solves z (inside_safe hz safe) s hs.1
  have velok (y : State) (hy : t.Holds y) : v.Holds (field J y) := vel_sound hj.holds valid y hy
  obtain ⟨encl,finish⟩ := B.tube (f := x) (g := fun s => field J (x s))
    step init der (fun _ _ => velok _)
  rw [zero_add] at der encl finish
  have lower : (x 0).1 < 9/2 := init.1.2.trans_lt ((val_lt.mpr below).trans_eq val_cut)
  have upper : 9/2 < (x (val dt)).1 := val_cut.symm.trans_lt
    ((val_lt.mpr above).trans_le finish.1.1)
  have slope (s : ℝ) (hs : s ∈ Icc 0 (val dt)) : 1 < w s ∧ w s < 2 := by
    have two : val (2*S) = 2 := by norm_num [val,S]
    exact ⟨val_one.symm.trans_lt ((val_lt.mpr lo).trans_le (encl s hs).2.1.1),
      (encl s hs).2.1.2.trans_lt ((val_lt.mpr hi).trans_eq two)⟩
  have dv (s : ℝ) (hs : s ∈ Icc 0 (val dt)) :
      HasDerivAt (fun u => (x u).1) (w s) s := by
    simpa only [w] using (show HasDerivAt (fun u => (x u).1) (field J (x s)).1 s by
      simpa using (der s hs).hasFDerivAt.fst.hasDerivAt)
  have mono := strictly_up (v := fun s => (x s).1) (w := w) dv
    (by norm_num : (0:ℝ) < 1) (fun s hs => (slope s hs).1.le)
  have cont : ContinuousOn (fun s => (x s).1) (Icc 0 (val dt)) :=
    fun s hs => (dv s hs).continuousAt.continuousWithinAt
  obtain ⟨r,hr,hit⟩ := intermediate_value_Icc (B.dt_pos step).le cont
    (show 9/2 ∈ Icc (x 0).1 (x (val dt)).1 from ⟨lower.le,upper.le⟩)
  change (x r).1 = 9/2 at hit
  have after := hr.1.lt_of_ne (fun e => lower.ne (e.symm ▸ hit))
  have before := hr.2.lt_of_ne (fun e => upper.ne' (e ▸ hit))
  rw [← duration]
  refine ⟨r,⟨after,before⟩,hit,fun s hs => ⟨slope s hs,
    fun eq => mono.injOn hs hr (eq.trans hit.symm)⟩,?_⟩
  exact exit_sound (encl r hr).1
    ⟨le_add_of_nonneg_right hr.1, by rw [val_add]; exact add_le_add_right hr.2 _⟩ out

end HHBox.Landing
#print axioms HHBox.Landing.checked
#print axioms HHBox.Landing.populated
#print axioms HHBox.Landing.lands

````

### `formal/Last.lean`

````lean
<!-- R6 formal/Last.lean 3700 afc20055fdac8a98d8bab869609a248f9544c0d2950037decfcd30af83197654 -->
import Tube
import Exit

/-!
# Certifying the final ascending crossing

Given a checked chain up to a time whose whole endpoint box is strictly
below section, verify a strictly increasing slab and an endpoint above
section. The projection is evaluated over this whole space-time tube.
-/
namespace HHBox
open Set HHHit HHSection HHTiles

variable {J : ℝ} {X : Obs} {x : Y} {start dt : Int} {b t v : B} {e : Bounds}

theorem Run.last_hit (prior : Run J X x (val start) b)
    (sol : Evolves J X) (hx : x ∈ HH.unionBox D)
    (below : b.u.hi < cut) (above : cut < (b.move dt v).u.lo) (up : 0 < v.u.lo)
    (ok : b.stepOK dt t v = true)
    (speed : ∀ y, t.Holds y → v.Holds (field J y))
    (stop : val start + val dt ≤ 19) :
    ∃ r, First J X x r ∧ t.Holds (orbit X x r) ∧ (I.mk start (start+dt)).Holds r := by
  have dpos := B.dt_pos ok
  have ls : val start < val start + val dt := lt_add_of_pos_right _ dpos
  have sub : Icc (val start) (val start + val dt) ⊆ Icc (0:ℝ) 19 :=
    Icc_subset_Icc prior.past.nonneg stop
  obtain ⟨all,finish⟩ := prior.enclose sol hx ok speed stop
  have left : V X (x,val start) < 0 := by
    have lo := prior.box.1.2.trans_lt (val_lt.mpr below)
    rw [val_cut] at lo
    change V X (x,val start) + 9/2 < 9/2 at lo
    linarith
  have right : 0 < V X (x,val start + val dt) := by
    have hi := (val_lt.mpr above).trans_le finish.1.1
    rw [val_cut] at hi
    change 9/2 < V X (x,val start + val dt) + 9/2 at hi
    linarith
  have der (u : ℝ) (hu : u ∈ Icc (val start) (val start + val dt)) :
      HasDerivAt (fun z => V X (x,z)) (HHHit.W J X (x,u)) u := sol.dV hx (sub hu)
  have lb (u : ℝ) (hu : u ∈ Icc (val start) (val start + val dt)) :
      val v.u.lo ≤ HHHit.W J X (x,u) := (all u hu).2.1.1
  have rise := strictly_up (v := fun z => V X (x,z)) (w := fun z => HHHit.W J X (x,z))
    der (val_pos.mpr up) lb
  have cont : ContinuousOn (fun z => V X (x,z)) (Icc (val start) (val start + val dt)) :=
    fun u hu => (der u hu).continuousAt.continuousWithinAt
  obtain ⟨r,hr,hit⟩ := intermediate_value_Icc ls.le cont
    (show (0:ℝ) ∈ Icc (V X (x,val start)) (V X (x,val start + val dt)) from
      ⟨left.le,right.le⟩)
  change V X (x,r) = 0 at hit
  have after : val start < r := hr.1.lt_of_ne (fun h => left.ne (h.symm ▸ hit))
  have earlier (u : ℝ) (hu : 0 < u) (ur : u < r) (hz : V X (x,u) = 0) :
      HHHit.W J X (x,u) < 0 := by
    rcases le_or_gt u (val start) with le|gt
    · exact prior.past.down (fun _ h => sol.dV hx ⟨h.1,h.2.trans (ls.le.trans stop)⟩) ⟨hu,le⟩ hz
    · exact (ur.ne (rise.injOn ⟨gt.le,ur.le.trans hr.2⟩ hr (hz.trans hit.symm))).elim
  exact ⟨r,⟨prior.past.nonneg.trans_lt after,hit,(val_pos.mpr up).trans_le (lb r hr),earlier⟩,
    (all r hr).1,hr.1,by simpa only [val_add] using hr.2⟩


def B.lastOK (b : B) (start dt : Int) (t v : B) (e : Bounds) : Bool :=
  b.stepOK dt t v &&
  decide (b.u.hi < cut ∧ cut < (b.move dt v).u.lo ∧ 0 < v.u.lo) &&
  exitCheck e t ⟨start,start+dt⟩

theorem Run.finish (prior : Run J X x (val start) b) (sol : Evolves J X)
    (hx : x ∈ HH.unionBox D) (ok : b.lastOK start dt t v e = true)
    (speed : ∀ y, t.Holds y → v.Holds (field J y))
    (stop : val start + val dt ≤ 19) :
    ∃ r, First J X x r ∧ e.contains (G X (x,r)) r := by
  simp only [B.lastOK,Bool.and_eq_true,decide_eq_true_eq] at ok
  obtain ⟨⟨step,below,above,up⟩,out⟩ := ok
  obtain ⟨r,hit,box,time⟩ := prior.last_hit sol hx below above up step speed stop
  refine ⟨r,hit,?_⟩
  simpa only [orbit,unchart_physical,G] using exit_sound box time out

end HHBox
#print axioms HHBox.Run.last_hit
#print axioms HHBox.Run.finish

````

### `formal/Laws.lean`

````lean
<!-- R6 formal/Laws.lean 3820 c35527a5d68b31f1eb0a293acdfda383a713c749db86100c6a224015d39be626 -->
import Invariant
import Mathlib.Analysis.ODE.ExistUnique

/-!
# Flow laws for the physical Hodgkin–Huxley equations

The field is only used on the physical part of the forward orbit.
Extension to arbitrary states and negative times is convenient for
joint continuity and two-sided derivatives at the initial time.
-/
noncomputable section
namespace HHHit
open Set HHSection

structure Complete (J : ℝ) (X : State × ℝ → State) : Prop where
  joint : Continuous X
  start : ∀ z, X (z,0) = z
  safe : ∀ z, Safe z → ∀ t : ℝ, 0 ≤ t → Safe (X (z,t))
  solves : ∀ z, Safe z → ∀ t : ℝ, 0 ≤ t →
    HasDerivAt (fun u => X (z,u)) (field J (X (z,t))) t

variable {J : ℝ} {X Y : State × ℝ → State} {z : State} {s t : ℝ}

/-- Every other solution segment starting at z agrees with the physical flow.
No bounds on the second trajectory, beyond being a solution, are required. -/
theorem Complete.agree (h : Complete J X) (hz : Safe z) {f : ℝ → State}
    (hf : f 0 = z) (ht : 0 ≤ t) (df : ∀ u ∈ Icc 0 t, HasDerivAt f (field J (f u)) u) :
    X (z,t) = f t := by
  let g := fun u => X (z,u)
  have cf : ContinuousOn f (Icc 0 t) := fun u hu => (df u hu).continuousAt.continuousWithinAt
  have cg : ContinuousOn g (Icc 0 t) :=
    fun u hu => (h.solves z hz u hu.1).continuousAt.continuousWithinAt
  let b := g '' Icc 0 t ∪ f '' Icc 0 t
  have hb : IsCompact b := (isCompact_Icc.image_of_continuousOn cg).union
    (isCompact_Icc.image_of_continuousOn cf)
  obtain ⟨K,lips⟩ := LocallyLipschitzOn.exists_lipschitzOnWith_of_compact hb
    (field_C1 J).locallyLipschitz.locallyLipschitzOn
  have eq : EqOn g f (Icc 0 t) := ODE_solution_unique_of_mem_Icc_right
    (v := fun _ => field J) (s := fun _ => b) (K := K) (fun _ _ => lips)
    cg (fun u hu => (h.solves z hz u hu.1).hasDerivWithinAt)
    (fun u hu => Or.inl ⟨u,Ico_subset_Icc_self hu,rfl⟩)
    cf (fun u hu => (df u (Ico_subset_Icc_self hu)).hasDerivWithinAt)
    (fun u hu => Or.inr ⟨u,Ico_subset_Icc_self hu,rfl⟩)
    ((h.start z).trans hf.symm)
  exact eq ⟨ht,le_rfl⟩

theorem Complete.unique (h : Complete J X) (k : Complete J Y) (hz : Safe z)
    (ht : 0 ≤ t) : X (z,t) = Y (z,t) :=
  h.agree hz (f := fun u => Y (z,u)) (k.start z) ht (fun u hu => k.solves z hz u hu.1)

/-- Restarting the experiment from a physical state on the orbit gives the
same future trajectory. -/
theorem Complete.add (h : Complete J X) (hz : Safe z) (hs : 0 ≤ s) (ht : 0 ≤ t) :
    X (z,s+t) = X (X (z,s),t) := by
  symm
  exact h.agree (h.safe z hz s hs) (f := fun u => X (z,s+u)) (by simp) ht
    (fun u hu => (h.solves z hz (s+u) (add_nonneg hs hu.1)).comp_const_add s u)

/-- Uniqueness over the common past makes each fixed-time map injective.
This does not require an inverse defined on the entire state box. -/
theorem Complete.injOn (h : Complete J X) (ht : 0 ≤ t) :
    Set.InjOn (fun z => X (z,t)) {z | Safe z} := by
  intro x hx y hy eq
  have back := shared_past (J := J) (a := t) (b := t)
    (f := fun u => X (x,u)) (g := fun u => X (y,u)) ht le_rfl
    (fun u hu => h.solves x hx u hu.1) (fun u hu => h.solves y hy u hu.1) eq
  simpa only [sub_self,h.start] using back

/-- The chart observation agrees with any complete physical flow throughout the
certification strip. -/
theorem Complete.orbit_eq (h : Complete J X) {A : Obs} (ha : Evolves J A)
    {x : HHSection.Y} (hx : x ∈ HH.unionBox D) (ht : t ∈ Icc (0:ℝ) 19) :
    X (physical (0,x),t) = orbit A x t :=
  h.agree (safe_start hx) (f := orbit A x) (congrArg physical (ha.start x hx))
    ht.1 (fun u hu => ha.solves x hx u ⟨hu.1,hu.2.trans ht.2⟩)

end HHHit
#print axioms HHHit.Complete.agree
#print axioms HHHit.Complete.unique
#print axioms HHHit.Complete.add
#print axioms HHHit.Complete.injOn
#print axioms HHHit.Complete.orbit_eq

````

### `formal/Margin.lean`

````lean
<!-- R6 formal/Margin.lean 6662 90a22208f8adbf43d9e7b152230d31a684c0316fd7dc7affe8bf7b7f9bd6fc85 -->
import Robust
import Replay
import Stitch

/-!
# Margin of the exact table and persistence on a strictly larger drive interval

The exact checks in this module only read tables of integers. Padding
concerns the three returned coordinates and time, in units of 10⁻¹².
No padding of a current interval follows by identifying these units.
Persistence with respect to current uses the separate continuity theorem.
-/
noncomputable section
namespace HHHit
open Set HHSection HHTiles Topology Filter

def expandBounds (n : Int) (e : Bounds) : Bounds :=
  ⟨e.al-n,e.ah+n,e.bl-n,e.bh+n,e.cl-n,e.ch+n,e.tl-n,e.th+n⟩

def expandTree (n : Int) : Tree → Tree
  | .leaf r e => .leaf r (expandBounds n e)
  | .xcut m a b => .xcut m (expandTree n a) (expandTree n b)
  | .scut m a b => .scut m (expandTree n a) (expandTree n b)

def expand (n : Int) (d : Tables) : Tables := fun i k => expandTree n (d i k)

variable {n : Int} {J : ℝ} {d : Tables}

private theorem inside_expand (hn : 0 < n) {e : Bounds} {y : Y} {t : ℝ}
    (h : e.contains y t) : strictBounds (expandBounds n e) y t := by
  have pos : 0 < (n : ℝ) := by exact_mod_cast hn
  obtain ⟨a,b,c,d',e',f,g,i⟩ := h
  simp only [strictBounds,expandBounds,Int.cast_sub,Int.cast_add]
  exact ⟨lt_of_lt_of_le (sub_lt_self _ pos) a,lt_of_le_of_lt b (lt_add_of_pos_right _ pos),
    lt_of_lt_of_le (sub_lt_self _ pos) c,lt_of_le_of_lt d' (lt_add_of_pos_right _ pos),
    lt_of_lt_of_le (sub_lt_self _ pos) e',lt_of_le_of_lt f (lt_add_of_pos_right _ pos),
    lt_of_lt_of_le (sub_lt_self _ pos) g,lt_of_le_of_lt i (lt_add_of_pos_right _ pos)⟩

theorem Hits.expand {i : Bool} {k : Part} {tree : Tree} {r : Rect}
    (h : Hits J (observed J) i tree) (hn : 0 < n) (ok : tree.check i k r = true) :
    StrictHits J i (expandTree n tree) := by
  induction tree generalizing r with
  | leaf b e =>
    simp only [Tree.check,Bool.and_eq_true] at ok
    intro p hp mem
    obtain ⟨t,hit,bound⟩ := h p hp mem
    have time := (Bounds.interpret ok.2 bound).2.1
    have stop : t < 19 := by cases i <;> simp [timing] at time <;> linarith
    exact ⟨t,hit,stop,inside_expand hn bound⟩
  | xcut m a b ia ib | scut m a b ia ib =>
    simp only [Tree.check,Bool.and_eq_true] at ok
    exact ⟨ia h.1 ok.1.2,ib h.2 ok.2⟩

theorem HitTests.expand (h : HitTests J (observed J) d) (ok : Checked d) (hn : 0 < n) :
    StrictTests J (HHHit.expand n d) :=
  fun i k => (h i k).expand hn (ok i k)

end HHHit

namespace HHReplay
open HHHit HHTiles Filter Topology

set_option maxHeartbeats 20000000
set_option maxRecDepth 24000

/-- The exact table still passes if every output bound is expanded
by 464724 integer units in both directions. -/
theorem padded_ok : Checked (expand 464724 tables) := by
  intro i k
  cases i <;> cases k <;> decide +kernel

/-- The same uniform padding test fails at the next integer. -/
theorem next_fails : ¬ Checked (expand 464725 tables) := by
  intro h
  exact (by decide +kernel : (expand 464725 tables true .body).check true .body
    (HHTiles.root true .body) ≠ true) (h true .body)

end HHReplay
#print axioms HHReplay.padded_ok
#print axioms HHReplay.next_fails

namespace HHHit
open HHTiles Topology

/-- If a strict finite test holds throughout an interval strictly within
Wide, the very same test holds on a slightly larger closed interval. -/
theorem StrictTests.larger {d : Tables} {r : ℝ} (hr : 0 ≤ r) (interior : r < 1/1000)
    (tests : ∀ J, |J - 78575827403 / 10^10| ≤ r → StrictTests J d) :
    ∃ R : ℝ, r < R ∧ R < 1/1000 ∧
      ∀ J, |J - 78575827403 / 10^10| ≤ R → StrictTests J d := by
  let c : ℝ := 78575827403 / 10^10
  have left : |c-r-c| ≤ r := abs_le.mpr ⟨by linarith,by linarith⟩
  have right : |c+r-c| ≤ r := abs_le.mpr ⟨by linarith,by linarith⟩
  obtain ⟨a,ha,L⟩ := Metric.eventually_nhds_iff.mp
    ((tests _ left).persist (left.trans interior.le))
  obtain ⟨b,hb,U⟩ := Metric.eventually_nhds_iff.mp
    ((tests _ right).persist (right.trans interior.le))
  let δ := min a (min b (1/1000-r)) / 2
  have pos : 0 < δ := half_pos (lt_min ha (lt_min hb (sub_pos.mpr interior)))
  have small : δ < a ∧ δ < b ∧ δ < 1/1000-r :=
    (and_congr_right fun _ => lt_min_iff).mp
      (lt_min_iff.mp (half_lt_self (lt_min ha (lt_min hb (sub_pos.mpr interior)))))
  have bound : r + δ < 1/1000 := by linarith [small.2.2]
  refine ⟨r+δ,lt_add_of_pos_right _ pos,bound,fun J hJ => ?_⟩
  have wide : Wide J := hJ.trans bound.le
  have low : -(r+δ) ≤ J-c := (abs_le.mp hJ).1
  have high : J-c ≤ r+δ := (abs_le.mp hJ).2
  rcases le_or_gt J (c-r) with lo|lo
  · apply L _ wide
    rw [Real.dist_eq,abs_lt]
    constructor <;> linarith [small.1]
  rcases le_or_gt (c+r) J with hi|hi
  · apply U _ wide
    rw [Real.dist_eq,abs_lt]
    constructor <;> linarith [small.2.1]
  exact tests J (show |J-c| ≤ r from abs_le.mpr ⟨by linarith,by linarith⟩)

end HHHit

namespace HHReplay
open HHHit HHTiles Filter Topology

/-- A table of inclusive hit enclosures at one drive implies the full
conclusion in a neighborhood, relative to the domain of the flow theorem.
The expanded bounds absorb possible equality at the original endpoints. -/
theorem persist {J : ℝ} (hj : Wide J) (hits : HitTests J (observed J) tables) :
    ∀ᶠ I in 𝓝 J, Wide I → Result I (observed I) ∧ Realization I := by
  have strict := hits.expand tables_ok (by decide : (0:Int) < 464724)
  filter_upwards [strict.persist hj] with I valid
  intro wide
  have a := observed_evolves wide
  have result := from_hits wide a padded_ok (valid wide).hits
  exact ⟨result, stitch wide (flow_complete wide) a result⟩

/-- A conditional enlargement of the entire reported closed band. The
additional width is existential and is not the coordinate margin. -/
theorem wider (hits : ∀ J : ℝ, |J - 78575827403 / 10^10| ≤ 22/10^8 →
    HitTests J (observed J) tables) :
    ∃ R : ℝ, 22/10^8 < R ∧ R < 1/1000 ∧ ∀ J : ℝ, |J - 78575827403 / 10^10| ≤ R →
      StrictTests J (expand 464724 tables) ∧ Result J (observed J) ∧ Realization J := by
  have strict (J : ℝ) (hj : |J - 78575827403 / 10^10| ≤ 22/10^8) :=
    (hits J hj).expand tables_ok (by decide : (0:Int) < 464724)
  obtain ⟨R,larger,small,tests⟩ := StrictTests.larger (by norm_num) (by norm_num) strict
  refine ⟨R,larger,small,fun J hj => ?_⟩
  have wide : Wide J := hj.trans small.le
  have a := observed_evolves wide
  have result := from_hits wide a padded_ok (tests J hj).hits
  exact ⟨tests J hj,result,stitch wide (flow_complete wide) a result⟩

end HHReplay
#print axioms HHReplay.persist
#print axioms HHReplay.wider

````

### `formal/Moving.lean`

````lean
<!-- R6 formal/Moving.lean 5255 4d66480ec55ced6f63a11dd6440413520ffd4f89a4740251eb6c60580cd9a955 -->
import HHLink
import Slab

/-!
# Time-dependent boxes with linear faces

Only bound a component of the field on the corresponding face.
Strict inward slope there excludes a first exit, simultaneously for
all coordinates. Endpoint boxes can then be chained without recentering.
-/
noncomputable section
namespace HHMoving
open Set HHLink HHHit
abbrev Vec := Fin 4 → ℝ

def line (p q w t : ℝ) := p + t * (w*(q-p))

theorem inline_bounds {p q w t l r : ℝ} (hw : 0 < w) (ht : t ∈ Icc 0 (1/w))
    (pl : l ≤ p) (pr : p ≤ r) (ql : l ≤ q) (qr : q ≤ r) :
    line p q w t ∈ Icc l r := by
  have ht' : 0 ≤ t*w := mul_nonneg ht.1 hw.le
  have wt := (le_div_iff₀ hw).mp ht.2
  have comp := sub_nonneg.mpr wt
  have l1 := mul_le_mul_of_nonneg_left pl comp
  have l2 := mul_le_mul_of_nonneg_left ql ht'
  have u1 := mul_le_mul_of_nonneg_left pr comp
  have u2 := mul_le_mul_of_nonneg_left qr ht'
  unfold line
  constructor <;> linarith only [l1,l2,u1,u2]

private theorem early {f : ℝ → ℝ} {d t : ℝ} (ht : 0 < t)
    (hd : HasDerivAt f d t) (pos : 0 < d) (nonpos : f t ≤ 0) :
    ∃ s ∈ Ioo 0 t, f s < 0 := by
  have L := (hasDerivAt_iff_tendsto_slope_left_right.mp hd).1
  have I : ∀ᶠ s in nhdsWithin t (Iio t), s ∈ Ioo 0 t := Ioo_mem_nhdsLT ht
  obtain ⟨s,hs,hl⟩ := (I.and (L.eventually (lt_mem_nhds pos))).exists
  rw [slope_def_field] at hl
  have low := ((div_pos_iff.mp hl).resolve_left (fun h => (sub_neg.mpr hs.2).not_gt h.2)).1
  exact ⟨s,hs,(sub_neg.mp low).trans_le nonpos⟩

def inside (a b c : Vec) : Prop := ∀ i, a i < b i ∧ b i < c i

def shift (p q : Vec) (w t : ℝ) : Vec := fun i => line (p i) (q i) w t

def Correct (f : Vec → Vec) (a b c d : Vec) (w : ℝ) : Prop :=
  ∀ t ∈ Icc 0 (1/w), ∀ z : Vec, (∀ i, z i ∈ Icc (shift a c w t i) (shift b d w t i)) →
  ∀ i, (z i = shift a c w t i → w*(c i-a i) < f z i) ∧
    (z i = shift b d w t i → f z i < w*(d i-b i))

variable {a b c d : Vec} {w : ℝ} {f : Vec → Vec} {x : ℝ → Vec}

theorem comparison (cert : Correct f a b c d w) (init : inside a (x 0) b)
    (der : ∀ s ∈ Icc 0 (1/w), ∀ i, HasDerivAt (fun t => x t i) (f (x s) i) s) :
    ∀ t ∈ Icc 0 (1/w), inside (shift a c w t) (x t) (shift b d w t) := by
  let lo := shift a c w
  let hi := shift b d w
  let T := Icc 0 (1/w)
  let bad := ⋃ i, {s : ℝ | s ∈ T ∧ (x s i ≤ lo s i ∨ hi s i ≤ x s i)}
  have compact : IsCompact bad := by
    refine (isCompact_Icc (a := 0) (b := 1/w)).of_isClosed_subset ?_ ?_
    · apply isClosed_iUnion_of_finite
      intro i
      have cx : ContinuousOn (fun s => x s i) T :=
        fun s hs => (der s hs i).continuousAt.continuousWithinAt
      have cl : ContinuousOn (fun s => lo s i) T := by unfold lo shift line; fun_prop
      have ch : ContinuousOn (fun s => hi s i) T := by unfold hi shift line; fun_prop
      convert (isClosed_Icc.isClosed_le cx cl).union (isClosed_Icc.isClosed_le ch cx) using 1
      ext s
      simp [and_or_left,T]
    · intro s hs
      obtain ⟨_,hs'⟩ := mem_iUnion.mp hs
      exact hs'.1
  intro t ht i
  by_contra e
  obtain ⟨s,least⟩ := compact.exists_isLeast
    ⟨t,mem_iUnion.mpr ⟨i,ht,by change x t i ≤ shift a c w t i ∨ shift b d w t i ≤ x t i;
                                exact (not_and_or.mp e).imp le_of_not_gt le_of_not_gt⟩⟩
  obtain ⟨j,hs,hj⟩ := mem_iUnion.mp least.1
  have pos : 0 < s := lt_of_le_of_ne hs.1 (by
    intro eq
    subst s
    simp only [lo,hi,shift,line,zero_mul,add_zero] at hj
    exact hj.elim (init j).1.not_ge (init j).2.not_ge)
  have prior (u : ℝ) (hu : u ∈ Ioo 0 s) (k : Fin 4) : lo u k < x u k ∧ x u k < hi u k := by
    have non : ¬ (x u k ≤ lo u k ∨ hi u k ≤ x u k) :=
      fun badu => hu.2.not_ge (least.2 (mem_iUnion.mpr ⟨k,⟨hu.1.le,hu.2.le.trans hs.2⟩,badu⟩))
    exact (not_or.mp non).imp lt_of_not_ge lt_of_not_ge
  have dl (k : Fin 4) : HasDerivAt (fun u => lo u k) (w*(c k-a k)) s := by
    simpa only [lo,shift,line,one_mul] using
      (((hasDerivAt_id' s).mul_const (w*(c k-a k))).const_add (a k))
  have dh (k : Fin 4) : HasDerivAt (fun u => hi u k) (w*(d k-b k)) s := by
    simpa only [hi,shift,line,one_mul] using
      (((hasDerivAt_id' s).mul_const (w*(d k-b k))).const_add (b k))
  have now (k : Fin 4) : x s k ∈ Icc (lo s k) (hi s k) := by
    have near : ∀ᶠ u in nhdsWithin s (Iio s), u ∈ Ioo 0 s := Ioo_mem_nhdsLT pos
    have dx := (der s hs k).continuousAt.continuousWithinAt (s := Iio s)
    exact ⟨le_of_tendsto_of_tendsto (dl k).continuousAt.continuousWithinAt dx
      (near.mono fun u hu => (prior u hu k).1.le),
      le_of_tendsto_of_tendsto dx (dh k).continuousAt.continuousWithinAt
      (near.mono fun u hu => (prior u hu k).2.le)⟩
  have inward := cert s hs (x s) now j
  rcases hj with hl|hh
  · obtain ⟨u,hu,bad⟩ := early pos ((der s hs j).sub (dl j))
      (sub_pos.mpr (inward.1 (le_antisymm hl (now j).1))) (sub_nonpos.mpr hl)
    exact (prior u hu j).1.not_ge (sub_neg.mp bad).le
  · obtain ⟨u,hu,bad⟩ := early pos ((dh j).sub (der s hs j))
      (sub_pos.mpr (inward.2 (le_antisymm (now j).2 hh))) (sub_nonpos.mpr hh)
    exact (prior u hu j).2.not_ge (sub_neg.mp bad).le

end HHMoving
#print axioms HHMoving.comparison

````

### `formal/MovingBox.lean`

````lean
<!-- R6 formal/MovingBox.lean 3684 9317816045fa19432052e2fe48a927b4742a9952cfa94a8593b59b7f8eb8c3f3 -->
import FaceChecks

/-!
# From integer faces to a step of the HH dynamics
-/
namespace HHMoving
open HHField Set
structure Point where
  u : ℕ
  m : ℕ
  n : ℕ
  h : ℕ

noncomputable def pt (p : Point) : Vec :=
  ![value p.u, value p.m, value p.n, value p.h]

structure Frame where
  l : Point
  r : Point

def check (w : ℕ) (a b : Frame) : Bool :=
  let u := min a.l.u b.l.u
  let U := max a.r.u b.r.u
  let l := down u
  let r := up U
  good u && good U &&
  decide (max a.r.m b.r.m ≤ S ∧ max a.r.n b.r.n ≤ S ∧ max a.r.h b.r.h ≤ S ∧
    max a.l.u b.l.u ≤ 115*S ∧ U ≤ 115*S) &&
  decide (0 < vDiff w a.l.u b.l.u jL (max a.l.u b.l.u) (min a.l.m b.l.m)
    (max a.r.n b.r.n) (min a.l.h b.l.h)) &&
  decide (vDiff w a.r.u b.r.u jH (min a.r.u b.r.u) (max a.r.m b.r.m)
    (min a.l.n b.l.n) (max a.r.h b.r.h) < 0) &&
  gateLow w a.l.m b.l.m (max a.l.m b.l.m) l.a l.b &&
  gateHigh w a.r.m b.r.m (min a.r.m b.r.m) r.a r.b &&
  gateLow w a.l.n b.l.n (max a.l.n b.l.n) l.c l.d &&
  gateHigh w a.r.n b.r.n (min a.r.n b.r.n) r.c r.d &&
  gateLow w a.l.h b.l.h (max a.l.h b.l.h) r.e r.f &&
  gateHigh w a.r.h b.r.h (min a.r.h b.r.h) l.e l.f

theorem segment {w : ℕ} {t : ℝ} (hw : (0:ℝ) < w) (ht : t ∈ Icc 0 (1/(w:ℝ))) (p q : ℕ) :
    line (value p) (value q) w t ∈ Icc (value (min p q)) (value (max p q)) :=
  inline_bounds hw ht (vmono (min_le_left _ _)) (vmono (le_max_left _ _))
    (vmono (min_le_right _ _)) (vmono (le_max_right _ _))

set_option maxHeartbeats 1200000 in
theorem face_ok {w : ℕ} {a b : Frame} {J : ℝ} (hj : HHHit.Wide J)
    (hw : (0:ℝ) < w) (ok : check w a b = true) :
    Correct (field J) (pt a.l) (pt a.r) (pt b.l) (pt b.r) w := by
  simp only [check,Bool.and_eq_true,decide_eq_true_eq] at ok
  obtain ⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨gu,gU⟩,pm,pn,ph,pu,pU⟩,vl⟩,vh⟩,ml⟩,mh⟩,nl⟩,nh⟩,hl⟩,hh⟩ := ok
  intro t ht z mem
  have lu := segment hw ht a.l.u b.l.u
  have lm := segment hw ht a.l.m b.l.m
  have ln := segment hw ht a.l.n b.l.n
  have lh := segment hw ht a.l.h b.l.h
  have ru := segment hw ht a.r.u b.r.u
  have rm := segment hw ht a.r.m b.r.m
  have rn := segment hw ht a.r.n b.r.n
  have rh := segment hw ht a.r.h b.r.h
  have ul := lu.1.trans (mem 0).1
  have ur := (mem 0).2.trans ru.2
  have xl := lm.1.trans (mem 1).1
  have xr := (mem 1).2.trans rm.2
  have yl := ln.1.trans (mem 2).1
  have yr := (mem 2).2.trans rn.2
  have zl := lh.1.trans (mem 3).1
  have zr := (mem 3).2.trans rh.2
  obtain ⟨⟨amL,bmH,anL,bnH,ahH,bhL⟩,⟨amH,bmL,anH,bnL,ahL,bhH⟩⟩ := gates _ _ _ gu gU ul ur
  intro i
  fin_cases i
  · exact ⟨fun e => lower_voltage vl hj (e.le.trans lu.2) xl yr zl
      ((vpos _).trans ul) ((vpos _).trans yl) pu,
      fun e => upper_voltage vh hj (ru.1.trans e.ge) xr yl zr
        (ur.trans ((div_le_iff₀ sp').mpr (by exact_mod_cast pU)))
        ((vpos _).trans xl) ((vpos _).trans zl)⟩
  · exact ⟨fun e => lower_gate ml amL bmH (by unfold bm; positivity)
        ((vpos _).trans xl) (e.le.trans lm.2),
      fun e => upper_gate mh amH bmL (HHRates.psi_pos _).le
        (xr.trans (vtop pm)) (rm.1.trans e.ge)⟩
  · exact ⟨fun e => lower_gate nl anL bnH (by unfold bn; positivity)
        ((vpos _).trans yl) (e.le.trans ln.2),
      fun e => upper_gate nh anH bnL (div_nonneg (HHRates.psi_pos _).le (by norm_num))
        (yr.trans (vtop pn)) (rn.1.trans e.ge)⟩
  · exact ⟨fun e => lower_gate hl ahL bhH (by unfold bh HHRates.logistic; positivity)
        ((vpos _).trans zl) (e.le.trans lh.2),
      fun e => upper_gate hh ahH bhL (by unfold ah; positivity)
        (zr.trans (vtop ph)) (rh.1.trans e.ge)⟩
end HHMoving
#print axioms HHMoving.face_ok

````

### `formal/MovingReplay.lean`

````lean
<!-- R6 formal/MovingReplay.lean 5147 e925c8f9c8b66fe217f05c24c0c12c952e71f38cb5521186db30b82e482b63e0 -->
import MovingBox

/-! Chain the moving boxes along a trajectory on its original time axis. -/
noncomputable section
namespace HHMoving
open Set HHLink HHHit HHSection

variable {J t : ℝ} {X : Obs} {x : Y} {a b : Frame} {w : ℕ}

def within (a : Frame) (X : Obs) (x : Y) (t : ℝ) :=
  inside (pt a.l) (pack (orbit X x t)) (pt a.r)

theorem local_bounds (hj : Wide J) (sol : Evolves J X) (hx : x ∈ HH.unionBox D)
    (hw : (0:ℝ) < w) (ht : 0 ≤ t) (stop : t+1/(w:ℝ) ≤ 19)
    (init : within a X x t) (ok : check w a b = true) :
    ∀ s ∈ Icc 0 (1/(w:ℝ)),
      inside (shift (pt a.l) (pt b.l) w s) (pack (orbit X x (t+s)))
        (shift (pt a.r) (pt b.r) w s) := by
  apply comparison (x := fun s => pack (orbit X x (t+s))) (face_ok hj hw ok)
  · simpa only [add_zero,within] using init
  · intro s hs i
    have h := components (sol.solves x hx (t+s)
      ⟨add_nonneg ht hs.1, (add_le_add_right hs.2 t).trans stop⟩) i
    have der := h.comp s ((hasDerivAt_id' s).const_add t)
    simpa only [field_eq,mul_one,Function.comp_def] using der

theorem last_face (q p : Vec) (hw : (0:ℝ) < w) :
    shift q p w (1/(w:ℝ)) = p := by
  ext i
  unfold shift line
  rw [← mul_assoc,one_div,inv_mul_cancel₀ hw.ne',one_mul,add_sub_cancel]

theorem transfer (hj : Wide J) (sol : Evolves J X) (hx : x ∈ HH.unionBox D)
    (hw : (0:ℝ) < w) (ht : 0 ≤ t) (stop : t+1/(w:ℝ) ≤ 19)
    (init : within a X x t) (ok : check w a b = true) :
    within b X x (t+1/(w:ℝ)) := by
  have e := local_bounds hj sol hx hw ht stop init ok (1/(w:ℝ)) ⟨by positivity,le_rfl⟩
  rwa [last_face _ _ hw,last_face _ _ hw] at e

def rising (a b : Frame) : Bool :=
  decide (0 < vDiff 1 0 S jL (max a.r.u b.r.u) (min a.l.m b.l.m)
    (max a.r.n b.r.n) (min a.l.h b.l.h) ∧ max a.r.u b.r.u ≤ 115*S)

theorem rise (hj : Wide J) (sol : Evolves J X) (hx : x ∈ HH.unionBox D)
    (hw : (0:ℝ) < w) (stop : 1/(w:ℝ) ≤ 19)
    (init : within a X x 0) (ok : check w a b = true) (test : rising a b = true) :
    ∀ s ∈ Icc 0 (1/(w:ℝ)), 1 ≤ W J X (x,s) := by
  obtain ⟨test,lim⟩ := of_decide_eq_true test
  intro s hs
  have bounds := local_bounds hj sol hx hw le_rfl (by simpa only [zero_add] using stop) init ok s hs
  rw [zero_add] at bounds
  have ru := segment hw hs a.r.u b.r.u
  have lm := segment hw hs a.l.m b.l.m
  have rn := segment hw hs a.r.n b.r.n
  have lh := segment hw hs a.l.h b.l.h
  have lu := segment hw hs a.l.u b.l.u
  have ln := segment hw hs a.l.n b.l.n
  have v := lower_voltage (z := pack (orbit X x s)) test hj
    ((bounds 0).2.le.trans ru.2) (lm.1.trans (bounds 1).1.le)
    ((bounds 2).2.le.trans rn.2) (lh.1.trans (bounds 3).1.le)
    ((vpos _).trans (lu.1.trans (bounds 0).1.le)) ((vpos _).trans (ln.1.trans (bounds 2).1.le)) lim
  rw [voltage_eq] at v
  have e : (1:ℝ) ≤ volt J (pack (orbit X x s) 0) (pack (orbit X x s) 1)
      (pack (orbit X x s) 2) (pack (orbit X x s) 3) := by
    simpa only [value,Nat.cast_one,Nat.cast_zero,zero_div,sub_zero,div_self sp'.ne',one_mul] using v.le
  exact e

def above (a : Frame) : Bool := decide (4500000000 ≤ a.l.u)

def seq (w : ℕ) (a : Frame) : List Frame → Bool
  | [] => true
  | b::bs => check w a b && above b && seq w b bs

theorem above_val (h : above a = true) : 9/2 ≤ value a.l.u :=
  le_trans (by norm_num [value,S]) (vmono (show 4500000000 ≤ a.l.u from of_decide_eq_true h))

theorem replay {bs : List Frame} (hj : Wide J) (sol : Evolves J X) (hx : x ∈ HH.unionBox D)
    (hw : (0:ℝ) < w) (ht : 0 ≤ t) (stop : t + (bs.length:ℝ)/w ≤ 19)
    (init : within a X x t) (ha : above a = true) (ok : seq w a bs = true) :
    ∀ s ∈ Icc t (t + (bs.length:ℝ)/w), 0 < V X (x,s) := by
  induction bs generalizing t a with
  | nil =>
    intro s hs
    simp only [List.length_nil,Nat.cast_zero,zero_div,add_zero] at hs
    have eq : s = t := le_antisymm hs.2 hs.1
    subst s
    have hu : 9/2 < (X (x,t)).1 + 9/2 := lt_of_le_of_lt (above_val ha) (init 0).1
    unfold V; linarith only [hu]
  | cons b bs ih =>
    simp only [seq,Bool.and_eq_true] at ok
    obtain ⟨⟨test,hb⟩,rest⟩ := ok
    rw [List.length_cons,Nat.cast_add,Nat.cast_one,add_div] at stop ⊢
    have next : t+1/(w:ℝ) ≤ 19 := by linarith [show 0 ≤ (bs.length:ℝ)/w by positivity]
    have end_step := transfer hj sol hx hw ht next init test
    have after := ih (t := t+1/(w:ℝ)) (by positivity) (by linarith) end_step hb rest
    intro s hs
    rcases le_total s (t+1/(w:ℝ)) with left|right
    · have h : s-t ∈ Icc 0 (1/(w:ℝ)) := ⟨sub_nonneg.mpr hs.1,by linarith⟩
      have step := local_bounds hj sol hx hw ht next init test (s-t) h
      rw [add_sub_cancel] at step
      have floor := (segment hw h a.l.u b.l.u).1
      have lim : 4500000000 ≤ min a.l.u b.l.u :=
        le_min (of_decide_eq_true ha) (of_decide_eq_true hb)
      have low : 9/2 < (X (x,s)).1 + 9/2 := lt_of_le_of_lt
        ((le_trans (by norm_num [value,S]) (vmono lim)).trans floor) (step 0).1
      unfold V; linarith only [low]
    · exact after s ⟨right,by linarith [hs.2]⟩

end HHMoving
#print axioms HHMoving.rise
#print axioms HHMoving.replay

````

### `formal/Packed.lean`

````lean
<!-- R6 formal/Packed.lean 7900 f4dfba9e6b8fa1b66334192e10f242d90b28f7ef23c45e5430a5c94b9a7148b2 -->
import Mathlib.Algebra.Polynomial.Eval.Coeff
import Mathlib.Algebra.Polynomial.Div
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Tactic.Linarith

/-! # A signed packed-integer test for polynomial residuals

Use Kronecker substitution at a positive integer base B. A packed integer
equality certifies a polynomial identity once a strict coefficient bound
rules out cancellation by carries. The coefficients may be signed.
-/
namespace HHPacked
open Polynomial

def mass : List ℤ → ℤ
  | [] => 0
  | a::p => |a| + mass p

def pack (B : ℤ) : List ℤ → ℤ
  | [] => 0
  | a::p => a + pack B p * B

noncomputable def curve (t : ℝ) : List ℤ → ℝ
  | [] => 0
  | a::p => a + curve t p * t

noncomputable def poly : List ℤ → ℤ[X]
  | [] => 0
  | a::p => C a + poly p * X

theorem pack_eq (B : ℤ) (p : List ℤ) : eval B (poly p) = pack B p := by
  induction p with
  | nil => simp [poly,pack]
  | cons a p ih => simp [poly,pack,ih]

theorem curve_eq (t : ℝ) (p : List ℤ) :
    eval₂ (Int.castRingHom ℝ) t (poly p) = curve t p := by
  induction p with
  | nil => simp [poly,curve]
  | cons a p ih => simp only [poly,curve,eval₂_mul,eval₂_add,eval₂_X,eval₂_C,Int.coe_castRingHom,ih]

theorem mass_nonneg (p : List ℤ) : 0 ≤ mass p := by
  induction p with
  | nil => exact le_rfl
  | cons a p ih => exact add_nonneg (abs_nonneg a) ih

theorem curve_bound {t : ℝ} (ht : |t| ≤ 1) (p : List ℤ) :
    |curve t p| ≤ (mass p:ℝ) := by
  induction p with
  | nil => simp [curve,mass]
  | cons a p ih =>
    rw [curve,mass,Int.cast_add,Int.cast_abs]
    apply (abs_add_le _ _).trans
    rw [abs_mul]
    exact add_le_add le_rfl ((mul_le_of_le_one_right (abs_nonneg _) ht).trans ih)

theorem coeff_bound (p : List ℤ) (n : ℕ) : |(poly p).coeff n| ≤ mass p := by
  induction p generalizing n with
  | nil => simp [poly,mass]
  | cons a p ih =>
    rw [poly,mass,coeff_add]
    cases n with
    | zero =>
      rw [coeff_C_zero,coeff_mul_X_zero,add_zero]
      exact le_add_of_nonneg_right (mass_nonneg p)
    | succ n =>
      rw [coeff_C_of_ne_zero (Nat.succ_ne_zero _),zero_add,coeff_mul_X]
      exact (ih n).trans (le_add_of_nonneg_left (abs_nonneg _))

theorem unpack {B : ℤ} (hB : 0 < B) (p : ℤ[X]) (bounds : ∀ n, |p.coeff n| < B)
    (e : eval B p = 0) : p = 0 := by
  have first (q : ℤ[X]) (e₀ : eval B q = 0) (b : |q.coeff 0| < B) : q.coeff 0 = 0 := by
    have d : B ∣ q.coeff 0 := by
      have h := congrArg (eval B) (divX_mul_X_add q)
      rw [eval_add,eval_mul,eval_X,eval_C,e₀] at h
      exact ⟨-eval B q.divX, by rw [mul_neg,mul_comm];linarith⟩
    exact Int.eq_zero_of_dvd_of_natAbs_lt_natAbs d (by
      have h : ((q.coeff 0).natAbs : ℤ) < (B.natAbs:ℤ) := by
        simpa only [Int.natCast_natAbs,abs_of_pos hB] using b
      exact_mod_cast h)
  ext n
  simp only [coeff_zero]
  induction n generalizing p with
  | zero => exact first p e (bounds 0)
  | succ n ih =>
    have h₀ := first p e (bounds 0)
    have h := congrArg (eval B) (divX_mul_X_add p)
    rw [eval_add,eval_mul,eval_X,eval_C,e,h₀,add_zero] at h
    rw [← coeff_divX]
    exact ih _ (fun k => by rw [coeff_divX];exact bounds (k+1))
      ((mul_eq_zero.mp h).resolve_right hB.ne')

/-- Integer polynomial expressions. Products are evaluated directly
at a single integer, avoiding an explicit coefficient convolution. -/
inductive Expr where
  | data (p : List ℤ)
  | const (a : ℤ)
  | add (f g : Expr)
  | mul (f g : Expr)

namespace Expr

def size : Expr → ℤ
  | .data p => mass p
  | .const a => |a|
  | .add f g => f.size + g.size
  | .mul f g => f.size * g.size

def code (B : ℤ) : Expr → ℤ
  | .data p => pack B p
  | .const a => a
  | .add f g => f.code B + g.code B
  | .mul f g => f.code B * g.code B

noncomputable def asPoly : Expr → ℤ[X]
  | .data p => poly p
  | .const a => C a
  | .add f g => f.asPoly + g.asPoly
  | .mul f g => f.asPoly * g.asPoly

noncomputable def value (t : ℝ) : Expr → ℝ
  | .data p => curve t p
  | .const a => a
  | .add f g => f.value t + g.value t
  | .mul f g => f.value t * g.value t

theorem code_eq (f : Expr) (B : ℤ) : eval B f.asPoly = f.code B := by
  induction f <;> simp only [asPoly,code,eval_C,eval_add,eval_mul,pack_eq, *]

theorem value_eq (f : Expr) (t : ℝ) : eval₂ (Int.castRingHom ℝ) t f.asPoly = f.value t := by
  induction f <;> simp only [asPoly,value,eval₂_C,eval₂_add,eval₂_mul,Int.coe_castRingHom,curve_eq, *]

theorem size_nonneg (f : Expr) : 0 ≤ f.size := by
  induction f with
  | data p => exact mass_nonneg p
  | const a => exact abs_nonneg a
  | add f g h k => exact add_nonneg h k
  | mul f g h k => exact mul_nonneg h k

theorem gain (f : Expr) {q : ℤ[X]} {m : ℤ} (hm : 0 ≤ m) (bound : ∀ j, |q.coeff j| ≤ m)
    (n : ℕ) : |(f.asPoly * q).coeff n| ≤ f.size * m := by
  induction f generalizing q m n with
  | data p =>
    simp only [asPoly,size]
    induction p generalizing n with
    | nil => simp [poly,mass]
    | cons a p ih =>
      rw [poly,mass,add_mul,add_mul,mul_right_comm (poly p),coeff_add,coeff_C_mul]
      apply (abs_add_le _ _).trans
      rw [abs_mul]
      refine add_le_add (mul_le_mul_of_nonneg_left (bound n) (abs_nonneg a)) ?_
      cases n with
      | zero => rw [coeff_mul_X_zero,abs_zero];exact mul_nonneg (mass_nonneg p) hm
      | succ n => rw [coeff_mul_X];exact ih n
  | const a =>
    rw [asPoly,size,coeff_C_mul,abs_mul]
    exact mul_le_mul_of_nonneg_left (bound n) (abs_nonneg a)
  | add f g h k =>
    rw [asPoly,size,add_mul,add_mul,coeff_add]
    exact (abs_add_le _ _).trans (add_le_add (h hm bound n) (k hm bound n))
  | mul f g h k =>
    rw [asPoly,size,mul_assoc,mul_assoc]
    exact h (mul_nonneg g.size_nonneg hm) (k hm bound) n

theorem size_bound (f : Expr) (n : ℕ) : |f.asPoly.coeff n| ≤ f.size := by
  have h : ∀ k, |(1:ℤ[X]).coeff k| ≤ 1 := by
    intro k
    cases k <;> simp [coeff_one]
  simpa only [mul_one] using f.gain zero_le_one h n

def verify (B err : ℤ) (f : Expr) (w : List ℤ) : Bool :=
  decide (0 < B ∧ f.size + mass w < B ∧ f.code B = pack B w ∧ mass w ≤ err)

/-- The L¹ bound on the supplied residual applies at every real time |t| ≤ 1. -/
theorem verified {B err : ℤ} {f : Expr} {w : List ℤ} (ok : verify B err f w = true)
    {t : ℝ} (ht : |t| ≤ 1) : |f.value t| ≤ (err:ℝ) := by
  simp only [verify,decide_eq_true_eq] at ok
  obtain ⟨base,bound,coded,sml⟩ := ok
  have van : f.asPoly - poly w = 0 := by
    apply unpack base
    · intro n
      rw [coeff_sub]
      exact ((abs_sub _ _).trans (add_le_add (f.size_bound n) (coeff_bound w n))).trans_lt bound
    · rw [eval_sub,code_eq,pack_eq,coded,sub_self]
  have h := congrArg (eval₂ (Int.castRingHom ℝ) t) (sub_eq_zero.mp van)
  rw [value_eq,curve_eq] at h
  rw [h]
  exact (curve_bound ht w).trans (by exact_mod_cast sml)

end Expr

/-- Coefficients of the exact time derivative, given in increasing powers. -/
def weighted (k : ℤ) : List ℤ → List ℤ
  | [] => []
  | a::p => (k*a)::weighted (k+1) p

def prime : List ℤ → List ℤ
  | [] => []
  | _::p => weighted 1 p

theorem weighted_eval (k : ℤ) (p : List ℤ) (t : ℝ) :
    curve t (weighted k p) = k * curve t p + curve t (prime p) * t := by
  induction p generalizing k with
  | nil => simp [weighted,prime,curve]
  | cons a p ih =>
    simp only [weighted,prime,curve]
    rw [ih,ih]
    push_cast
    ring

theorem prime_deriv (p : List ℤ) (t : ℝ) :
    HasDerivAt (fun u => curve u p) (curve t (prime p)) t := by
  induction p with
  | nil => exact hasDerivAt_const t (0:ℝ)
  | cons a p ih =>
    have h := (ih.mul (hasDerivAt_id' t)).const_add (a:ℝ)
    rw [prime,weighted_eval,Int.cast_one,one_mul,add_comm]
    simpa only [curve,mul_one,Pi.mul_apply] using h

end HHPacked
#print axioms HHPacked.Expr.verified
#print axioms HHPacked.prime_deriv

````

### `formal/PackedControls.lean`

````lean
<!-- R6 formal/PackedControls.lean 1696 d4fdf7ac9fa96f0f19fb15e7d918a3e471a6c38d0924cce1916d024671b20e69 -->
import PackedGates

/-!
# Negative tests of the signed packed residual checker

An unchecked one-point identity can conceal a carry, even with a
zero proposed residual. The size guard prevents this. All other
checks below perturb one feature of a submitted trial certificate.
-/
namespace HHPacked.First
open Expr

/-- -8 + X vanishes at X=8. It is not the zero polynomial. -/
theorem collision :
    code 8 (data [-8,1]) = pack 8 [] ∧
    verify 8 0 (data [-8,1]) [] = false := by decide +kernel

/-- Perturb the constant coefficient of the degree-90 residual
by one unit, retaining its mass allowance. -/
theorem wrong_constant :
    let bad := (remainder.headD 0 + 1) :: remainder.tail
    mass bad ≤ budget ∧ verify (2^660) budget residual bad = false := by decide +kernel

/-- The voltage residual is small, but a zero error claim is rejected. -/
theorem wrong_budget :
    verify (2^660) 0 residual remainder = false := by decide +kernel

/-- The packing width must be large enough. -/
theorem wrong_base :
    verify (2^600) budget residual remainder = false := by decide +kernel

/-- Gate rows are not interchangeable. -/
theorem wrong_gate :
    verify (2^400) (200*S^3 / 10^28) nres wm = false := by decide +kernel

/-- Discarding the highest time powers of a valid witness fails. -/
theorem trim_error :
    verify (2^280) ((divisor .am * S^2) / 10^28) (eres .am) ((ew .am).take 20) = false :=
  by decide +kernel

end HHPacked.First
#print axioms HHPacked.First.collision
#print axioms HHPacked.First.wrong_constant
#print axioms HHPacked.First.wrong_budget
#print axioms HHPacked.First.wrong_base
#print axioms HHPacked.First.wrong_gate
#print axioms HHPacked.First.trim_error

````

### `formal/PackedExp.lean`

````lean
<!-- R6 formal/PackedExp.lean 14519 9a7fd5dcd6ce967013d9dda64eac9104475c4a08f5b06c71759e5f6d65e51139 -->
import FirstVoltage

/-! # Packed differential defects for six auxiliary exponentials

For voltage U/S the six exponential arguments have the form (a − U/S) / d.
The degree-24 polynomials E/S are proposals for the corresponding exponential.
The residual E' − arg' E is checked identically on a whole time interval.
No estimate of the initial mismatch is assumed in this algebraic check.
-/

namespace HHPacked.First
open Expr

inductive Rate | am | bm | an | bn | ah | bh
  deriving DecidableEq, Repr

def divisor : Rate → ℤ
  | .am | .an | .bh => 10
  | .bm => 18
  | .bn => 80
  | .ah => 20

noncomputable def arg (i : Rate) (s : ℝ) : ℝ :=
  match i with
  | .am => (25 - path u s)/10
  | .bm => -path u s/18
  | .an => (10 - path u s)/10
  | .bn => -path u s/80
  | .ah => -path u s/20
  | .bh => (30 - path u s)/10

def ecurve : Rate → List ℤ
  | .am =>
    [2581327904747895258429157928580909867,
    -20419843583987170820446545247395747,
    131276609253737396460651448837014,
    -871728194583328708796621287559,
    3413878942904259873969840953,
    17612953518409273666645981,
    -554368206655171995112583,
    7193753822403229729713,
    -69581423141441831919,
    584577896951560358,
    -4853493370194228,
    44916109177145,
    -453028371650,
    4465984637,
    -39192064,
    297068,
    -1934,
    48,
    35,
    0,
    0,
    0,
    0,
    0,
    0]
  | .bm =>
    [258800950999431632828356769781176893,
    -1137372170406147921104795697733586,
    5312624505923610443300675166749,
    -30462259166353460504159763087,
    46864676928038816686757622,
    1573583783840646302425056,
    -27130017564014385375666,
    284506327260278552404,
    -2340819408235380185,
    17762647353150331,
    -152171321318812,
    1627550245268,
    -18108108380,
    180554900,
    -1510715,
    10845,
    -72,
    3,
    2,
    0,
    0,
    0,
    0,
    0,
    0]
  | .an =>
    [575972108782008687998972755979580212,
    -4556282969100944753129129464575200,
    29291770846529270524721937281688,
    -194508851663279734924704427086,
    761739355257579837854678108,
    3929981139249511856469813,
    -123696266732166370176866,
    1605143442461211883355,
    -15525714088905577321,
    130436959766033972,
    -1082960752970781,
    10022138633941,
    -101084293118,
    996495867,
    -8744932,
    66285,
    -431,
    11,
    8,
    0,
    0,
    0,
    0,
    0,
    0]
  | .bn =>
    [314130730134011241985141794932596824,
    -310620183242792310440646833949021,
    921917099039951340978424519183,
    -4753138414706702763824692206,
    -11996886311169627250769961,
    469587591026766734113984,
    -5907950855284908468258,
    50528377411941085841,
    -346285301632745030,
    2465100296670447,
    -25091280047249,
    326320515613,
    -3791905225,
    36072694,
    -275285,
    1857,
    -13,
    1,
    1,
    0,
    0,
    0,
    0,
    0,
    0]
  | .ah =>
    [265352528265819047244203820026857350,
    -1049548395582999695889769380265898,
    4671776314715045084491195773285,
    -26327212931264795086000612370,
    30210652614351498036878822,
    1488285624016623456669630,
    -24444981981627985395730,
    249855368447771134868,
    -2011806632522931807,
    15095394652612485,
    -130936503942135,
    1434012462214,
    -16108337224,
    160175679,
    -1327713,
    9455,
    -63,
    2,
    2,
    0,
    0,
    0,
    0,
    0,
    0]
  | .bh =>
    [4255890223209649222664153929697669720,
    -33666630461289187186189819586296025,
    216438538022026121700492366573521,
    -1437236816678554275023971611425,
    5628534828761521565682786494,
    29038851105654030566825426,
    -913998654112266409047747,
    11860494943176556904640,
    -114720372378881279591,
    963806013085185162,
    -8002057756641276,
    74054144597448,
    -746917512570,
    7363163865,
    -64616790,
    489783,
    -3188,
    79,
    58,
    0,
    0,
    0,
    0,
    0,
    0]

theorem dpath (p : List ℤ) (s : ℝ) :
    HasDerivAt (path p) (curve (s*16) (prime p) * 16 / S) s := by
  have hd := (prime_deriv p (s*16)).scomp s ((hasDerivAt_id' s).mul_const 16)
  unfold path
  simpa only [Function.comp_def,smul_eq_mul,one_mul,mul_comm (16:ℝ)] using hd.div_const (S:ℝ)

theorem diff_path (p : List ℤ) (s : ℝ) : DifferentiableAt ℝ (path p) s :=
  (dpath p s).differentiableAt

theorem darg (i : Rate) (s : ℝ) :
    HasDerivAt (arg i) (-(deriv (path u) s) / (divisor i:ℝ)) s := by
  have h := (diff_path u s).hasDerivAt
  cases i <;> simp only [divisor,Int.cast_ofNat]
  · exact (h.const_sub 25).div_const 10
  · exact h.neg.div_const 18
  · exact (h.const_sub 10).div_const 10
  · exact h.neg.div_const 80
  · exact h.neg.div_const 20
  · exact (h.const_sub 30).div_const 10

theorem diff_arg (i : Rate) (s : ℝ) : DifferentiableAt ℝ (arg i) s :=
  (darg i s).differentiableAt

def ew : Rate → List ℤ
  | .am =>
    [-6022678619429330855314048885500665040,
    7103982622092586841959510450482386832,
    56817748178037069791861373197070181152,
    -70132667688674498672081155964498345840,
    94126248241895636479593718416355628704,
    -52858698236896327110608378727717360128,
    -179814524899188271365196575458155887728,
    -60894636283854716581479718034455464096,
    11988059846018293610491831394809608592,
    196740654260549716050135112845982132544,
    -58485436045548607297012232672226390080,
    -172085921946998006212110622970411095776,
    88268912241854427084333832900107851952,
    353294108987849007287698245624465008480,
    -95452049429102750725866742683982195808,
    -167267162092771548067397805355946507328,
    12237100059686033728901993476045829296,
    -452099645241237478330897672782509896912,
    284795372088779175823540315400945231472,
    -1819077253865577791514834590023108672,
    12284507374799292693198840040863088,
    -44479420935510667896222380094464,
    -314456409175105584685587623376,
    8599578610296858389451352992,
    -107166336097361243188397504,
    1006214192782676796967408,
    -8409257783150805821904,
    73165609408485022528,
    -738934120658756656,
    7881170866544352,
    -78363142013296,
    672546027712,
    -5031616256,
    34030464,
    -1188064,
    -463680,
    0,
    0,
    0,
    0,
    0,
    0]
  | .bm =>
    [-38498714247415141262778669133074477232,
    20709451946593191985911561265373859744,
    20515441210276359089721591607115737808,
    -125040273931652769865940727277375749552,
    138746414120955825626220561237518957776,
    -130559647647171341653506849538697404576,
    -265446145123346810733220016384540557392,
    -29372014890113289146621896625482031184,
    -76750215365091855861013698299352406880,
    12122367864766906585570940043195317840,
    449463769846079584400647005007843803232,
    -569489016937478758627881478556855959696,
    -179808731103030702174858517384452329456,
    309656570393105121463114947210314174528,
    -39037145448275094956696164500529545952,
    -501246964072243732158822135172905503776,
    702096428121734084888856955190740389232,
    31358325687602263407935742331185482528,
    15893357261692703269475836867713674592,
    -74878791383375842401411762042664064,
    443598526890984565312482469863920,
    -544057699851988999709896079232,
    -25936529573448150097640715376,
    436361625703101001594227440,
    -4499382454911498611827376,
    36297623537088007566208,
    -276990560693790526160,
    2549815523659804704,
    -29985310103553504,
    348889326025232,
    -3502188062720,
    28874070752,
    -206846784,
    1430304,
    -71296,
    -26496,
    0,
    0,
    0,
    0,
    0,
    0]
  | .an =>
    [-20349274389628536566436819220152237760,
    -42259610322118399799987400262327455488,
    -54169773984102372506931768874396343936,
    81342945971814792803941500382854219808,
    -52985549577492304240984847397477591040,
    153410944813477670579363038143246031568,
    -63102986246359541597287860176001371744,
    -184610375510485703582661080893223575664,
    -80227761590079952006066950133955392592,
    -213839586385974010393348428572940324752,
    148990003930953110423142224709361315280,
    -8364140577084164297847209529264540704,
    -169837803154062782299746825806877499216,
    -280913074651432853106724535445724415392,
    113749433798278606474380872642168240560,
    416797016655810785602621743004339921344,
    264854474457267796954439142166829846240,
    81507390797420683978439614332248019744,
    63625943450300369753314113167722183392,
    -406282579890150466514382562408625744,
    2744119660363211276056151917012080,
    -9907823539155420954061946184848,
    -70751930946119333123517870032,
    1927114387404403504162312464,
    -23989826319472238443128176,
    225088490811095548524752,
    -1880905376400692539568,
    16381402853795546624,
    -165725730515847120,
    1769279437637488,
    -17593657452608,
    150927080480,
    -1128838496,
    7631456,
    -271936,
    -105984,
    0,
    0,
    0,
    0,
    0,
    0]
  | .bn =>
    [-105733073765294992491591243472001562240,
    145597159944522859274771515340921274544,
    186360964657013785383665540492169981872,
    -18078893628068176401905328930325875104,
    1055891725680233327067116221910868874480,
    949554875395721082751378141827840456336,
    -656569923009390964261273145397924884560,
    1084161703213540137379039857682394588048,
    -1392276592173127038956437379424530247856,
    -434161045655639811858292142149809829952,
    961326671553806197718464085690424916640,
    715679024791305843953804464910092388656,
    -2178981658935555078899213166493904778864,
    53802771259886481582021506162084540832,
    2002369609760697139443353144463939489504,
    2411267568063282617570968457410462566448,
    2260233612057130754842324549711688231376,
    3498948164936871511729563831213779406032,
    4534569532185368336709650817336039760,
    -14370037327678085118092625863821984,
    80805945755245547616241374444176,
    228354745761568884384374823536,
    -9118499120656651758625739296,
    120180843739480055906273184,
    -1064559749039915603490416,
    7479327056872735140576,
    -55580176099509572624,
    618003402025249728,
    -8705921558196864,
    106222051222512,
    -1044532313968,
    8155581088,
    -56681440,
    418336,
    -29024,
    -13248,
    0,
    0,
    0,
    0,
    0,
    0]
  | .ah =>
    [26799635182740411799131125271767032160,
    86913615468300684020662849484843030240,
    -27997905716358337461957851613355783088,
    37730937128118979740084870834488908704,
    76272120682440059307094665826460684160,
    126341946681944153004373983498473858432,
    -306707310424237603808025488096379734064,
    -253535722505309624003316697690561206688,
    348744931200147434222569492854202319856,
    198168094939259379694542694592561409104,
    302632719034024226486746929220351280128,
    339758506883109804032870218954333385024,
    439937258777014645268459393577835884608,
    -133067915928562497239707822347249429952,
    -252491363458922023651127198403478763280,
    -271693033388414720941354849506722461968,
    -653801696160780181828127633367677230496,
    325992935951356763728235332945139691552,
    14734074089622883678957540503945265872,
    -66369583656950387168282821526497088,
    387945821189193471001113239431248,
    -309337920874599654173001421536,
    -24975903825609879190580004960,
    402454772345024850366775040,
    -4054617704240162171021472,
    32057510439602350443360,
    -242725283917371812640,
    2279425512427785456,
    -27533033458042224,
    323428658656128,
    -3240321981568,
    26506492768,
    -188835936,
    1326848,
    -58048,
    -26496,
    0,
    0,
    0,
    0,
    0,
    0]
  | .bh =>
    [-26078619983007505113755454037051561600,
    15504553887017657852091059598728630000,
    33465819565544031943871533096386410960,
    56319733255550918497749301709680314416,
    -98428842748602080455040615686717663328,
    -61295680086956545661050415604234619216,
    170499800588914939122170839551243106944,
    210514461111016117974580148948732419056,
    209184954577119519979427324943483609872,
    -178526602390288277161427420314731747408,
    -208916931799229769815537749862806934016,
    -285133955911428034633176744008842611872,
    -298143476272579761609266398730334698048,
    254275466766548895882842464059962956560,
    376437484654738618048571124318236288064,
    257845063126835292612230653991724614400,
    -104858199304908614049723825057767796032,
    -463351845918750726599350647096672015840,
    469672460316521447183892894601727171168,
    -2999766843643400126636646743932865424,
    20258434612123927910662368944627664,
    -73306206788098975866133505073920,
    -519385661439482747410243480992,
    14191379162953595506981572928,
    -176809585765391148209584384,
    1659865878996758996106160,
    -13871734163801094312416,
    120718940102243190592,
    -1219641236893218464,
    13010833495637296,
    -129369550287968,
    1110193780960,
    -8305381184,
    56177824,
    -1961600,
    -768384,
    0,
    0,
    0,
    0,
    0,
    0]

def eres (i : Rate) : Expr :=
  add (mul (const (16*divisor i*S)) (data (prime (ecurve i))))
      (mul (const 16) (mul (data (prime u)) (data (ecurve i))))

theorem ecert (i : Rate) :
    verify (2^280) ((divisor i * S^2) / 10^28) (eres i) (ew i) = true := by
  cases i <;> decide +kernel

theorem scaled {f : Expr} {w : List ℤ} {B d : ℤ}
    (ok : verify B (d / 10^28) f w = true) (pos : 0 < d)
    {s r : ℝ} (hs : s ∈ Set.Icc (0:ℝ) (1/16)) (eq : f.value (s*16) = r * d) :
    |r| ≤ 1/10^28 := by
  have ht : |s*16| ≤ 1 := abs_le.mpr ⟨by linarith [hs.1],by linarith [hs.2]⟩
  have hw := Expr.verified ok ht
  have p : (0:ℝ) < d := by exact_mod_cast pos
  rw [eq,abs_mul,abs_of_pos p] at hw
  apply le_of_mul_le_mul_right _ p
  apply hw.trans
  rw [one_div,inv_mul_eq_div,le_div_iff₀ (by positivity)]
  exact_mod_cast (Int.ediv_mul_le d (show (10:ℤ)^28 ≠ 0 by decide +kernel))

theorem e_defect (i : Rate) {s : ℝ} (hs : s ∈ Set.Icc (0:ℝ) (1/16)) :
    |deriv (path (ecurve i)) s - deriv (arg i) s * path (ecurve i) s| ≤ 1/10^28 := by
  refine scaled (ecert i) (by cases i <;> decide +kernel) hs ?_
  rw [(darg i s).deriv,(dpath u s).deriv,(dpath (ecurve i) s).deriv]
  simp only [path,eres,Expr.value]
  push_cast
  have hS : (0:ℝ) < (S:ℝ) := by norm_num [S]
  have hd : (0:ℝ) < (divisor i:ℝ) := by exact_mod_cast (show 0 < divisor i by cases i <;> decide)
  field_simp
  ring

end HHPacked.First
#print axioms HHPacked.First.ecert
#print axioms HHPacked.First.e_defect

````

### `formal/PackedGates.lean`

````lean
<!-- R6 formal/PackedGates.lean 12452 5d02f9db6f5557b2228e37fc7915b424b80630d749eb98ca6b5c203759699968 -->
import PackedExp

/-!
# Packed gate equations on the first trial step

The equations below use polynomial approximations to the six exponentials.
The denominators in the rate formulas are cleared algebraically. To obtain
a physical gate defect, the denominator bounds and exponential approximation
errors must still be supplied.
-/
namespace HHPacked.First
open Expr
def wm : List ℤ :=
    [-67912902776049966519558993049217713616380029368745083622790737657279446776,
    -150688834868584646998556579476511444177639689854600338793533761271498903040,
    -58993515274537736164450921701709010190823762072699663883517973939794551096,
    -258375788116737821491893193051826364388695772856624449059900116296023353096,
    -59856319290232057867218761543972232336890325579935569484741049551790103544,
    -284281163233350943298732386299959789257477818227872052181440178737110792696,
    -268126966155075949085460799974733717634830082791117839684370911902314298552,
    -864939237898031296062554664549122217483458243336162676200329923594489882504,
    -258375126841174514170105132357393549488121437868856411012448492481176899008,
    -623859492768416971286145215928726439162439817033859391260406165304450599008,
    -593569301790295486315607218726118900226475080327319009459331133054269882632,
    -131145929862418800947511754229042085437790398601073078585959367125752557336,
    -169358867402348098314754182231269587402698125193579730378676718782595213264,
    -901702829701136228523996646296041297917832157403594641858576893757505219968,
    -1698992047158100962195853615259876162774070562417723507674483085045549230288,
    -1106097141952304102931684303914343521453027932191338607596744531788691792856,
    -1580566939835909940345925976405182608897335360382632183434288120657918294864,
    2995005325484460612784051482659970471856368272279784723980292155756457744,
    11403122547680030277674964563020723735636745148387722030926537133850367336,
    48362400000275306554195085621861084608102646722669294154774482742476968,
    -112424182976307774110545494415551382863567384311119929703337138124872,
    197570346590700327294919540116368205967872789440513454431165774336,
    5412537929397805427807778865943690942495119096779772605395221760,
    -85458861654468259610527035193719586325241675276734730680272784,
    710507820818468021373217706920727533616080589416611805278912,
    -3740091993846023558568968451976256942488849627373216689632,
    14074941059016858938204865867659657181701325575125046808,
    -189548915999519857410140319386944041909617786309180048,
    4408266568423689550405656830636710839653193673545704,
    -69598411351074132074488903155092330186727806165160,
    775941275284028197945733196949919035556526754880,
    -6879565986626199261689095424121224768247003640,
    55590453496048200571103323522488820360518576,
    -564039193187502491796943245253277070747912,
    -19400519401338376256594170658579239946912,
    -384693259754161109322571451129931143304,
    83768661946576118394471807849597569200,
    695383698718938520664952193342468560,
    930327959122325211845501573916640,
    -600989236677552885670337382520,
    82406908374427503922224392720,
    -537051862657886675926930320,
    1932838601934705799553000,
    8881843598675631527360,
    -57442128566327526120,
    -2123131639684503600,
    47588198285682560,
    -565205423454720,
    4549204517360,
    -31922262840,
    290905840,
    -4072240,
    47960,
    -2800,
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0]
def wn : List ℤ :=
    [-98690739751795007327339027299588978356044542082484643558786904857583466528,
    -163234843792049601024705284714981122759259805602069719098757943395358278916,
    -251965341573287862224891853034535035951086481388967273592281319865657446608,
    -912366000728032144012800467266220423077159815623274053328185550120410118688,
    -393226230106262197113372540793765262478293112124374174849187904898392787086,
    -238328173935083171202802483617159800129307400925267949754559748353371719272,
    -223631027111261141999327212152660256753831277590845733112170036286382587497,
    -1165185073465830216240332993748439513832424498023076081016010679836613403460,
    -154890398545031315248755204197528981785592252809623679611087207241207061383,
    -498844499764386671620246480116110792771799040199580484930280192575129029934,
    -398187636594247774774562314938027820010182715296699052161670922933047850831,
    -1173404938765628281106671775866969862919325684193998108499034087455911360569,
    -2173029757860638722834097981101281689969655943388843983275408983383213327999,
    -2418156179902413500596054672591797469039328430832060153933425465167810429002,
    -1005049450065507344530749577724572624086984813540647046337875949386710134398,
    -3948652141606420680490463494860820124530179364293406769187623686025718050461,
    31758825977347011138595879842656737523979495666091751700592705984642782981,
    3757336395687360115415532775560001209817567935664301057798479168548747709,
    2696828891388568964227181155782464409518841149036257676619487017096254813,
    21611616985450839458899134995821535951052551635693654813111145088383218,
    34250108380114576138940657192753391877283073739874364666815274741862,
    -947036448682997622082452138975300948263940000131843069935024340897,
    10564457407651740228164122668354429886893437555692200470888628055,
    -68806839006457595195811368361796555789919914856500680320613175,
    159907058988909887346680062415790234427357285900243000696011,
    3148349974972953320623347089552728865969947459991596457557,
    -55777617777915099485541582044740567746224398307919731990,
    530374613633456894124562299888701771723066692724603147,
    -3493902069829403785782908787264025766906696088172800,
    17228532700836757701555367877990309297599632806594,
    -118194927526114016879725247190008365368882436620,
    1701308341627641998567345052751621559482102331,
    -24324782189432788953177766948153172740795240,
    103172485439351878978910797810074985772449,
    -2793414349781974954693212441970532233146,
    67042845650389248457723445350566866575,
    25026567131180830033665629599943530625,
    10222078474242320563241954343875400,
    451382554881490388596100258874650,
    -2307201589536539563999233202225,
    7475310965194142533155760825,
    4450108376641045902892650,
    -255083609786510790532625,
    2254938073973532149125,
    -12544917541431940350,
    50285703821908950,
    -316167998895000,
    5060130251300,
    -75793767700,
    795297100,
    -6194000,
    35850,
    -400,
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0]
def wh : List ℤ :=
    [-8025800567255581261807361007039329190751862006643186974377981766217409600,
    -4526216121106448728974924402769344317589610360144137761917470022010326260552,
    -2485030832605098783033384916436132754270028195604762793206668835055907264652,
    -4447258246816766378332344578975264308044425803742237558647310132901566032520,
    -3256369727420180510087352817611005669304147256530437768719426272721657289834,
    -10023763766024047680476659644280586352851938758406011843635725534368529500290,
    -8646497034745814956083718379675525169006597539960612939506533770500140570576,
    -14113088067707184946915800481222705793331113501894774758524811676627567782145,
    -5264879228066811256189921767676111164365697588339467952940159408868876479348,
    33122804582885040702103232755273065777394160058325415818418962494810691270,
    -4463049180942670276415199453409142397239416349946908886797332852314871792706,
    -7727864388333009372206618225437142279963470731583831293145849910409990181697,
    -6743927335446755424960013757802442310768947076156196051876799491768967110642,
    -5459030809133310035845153770629778269252271712231705830994084158586236518983,
    -34104826354649575299696230530429261530083888203700122997312092227713010407527,
    -7401087826826375594180819873654674560957319012918546997587290051106983452403,
    -40581299353313231567574117236740986872480827663216800584970341347123749212293,
    239413305416256073074977717210724099224416542105043588218817570454855442612,
    -34121704701944763608683904431734735836236972111334178480713225060250536582,
    -49866337607974993355700611687823418939029121261068040727925627144568634,
    -443993304322467574623152366293524916072366668741004911334857729966097,
    7608786803290578237776664894769565189531355651180124138361499339923,
    -47782040120195343895061518638565137388542238694883092893529283197,
    122827079616137872793763523692089798772689240918808071647179636,
    2078444176068648216589514006458202993370690105901790911746092,
    -41819822049605934177525289879973192461686861923768770638926,
    469953035307090012659424138345611739361865666201792525341,
    -3996841874421493823349601732185597447041709589895851400,
    29727927767324971939211211908196912878728697182430045,
    -233796575610838556126913569839507903399692831223627,
    2331684767075363966813016487731872101028249813289,
    -25595828683376829593389987965891251948346656335,
    252285892246521595109441613411379853981066251,
    -2601719209788517307158158941583668558203852,
    -503804958616960082287225249668806855639339,
    -584733968821231189881406242079973585859,
    -150629382983698974188988951460514484809,
    -15593384553506795860873613630878036,
    -2950113326716478202078629032937686,
    9928985379079425265903947616168,
    -22739787203471385819799731550,
    919592511454164645801578,
    640314453864676676309595,
    -6433641477371481037735,
    44402918872388517693,
    -296904169480504929,
    2873626552659205,
    -34072248906087,
    381194468592,
    -3418509927,
    25492523,
    -169036,
    -294,
    -812,
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0]

def loss (p : List ℤ) : Expr := add (const S) (mul (const (-1)) (data p))
def raised (k : ℤ) : Expr := add (const (k*S)) (mul (const (-1)) (data u))
def zexp (i : Rate) : Expr := add (data (ecurve i)) (const (-S))

def mres : Expr :=
  let r := add (mul (const (160*S)) (data (prime m))) (mul (const 40) (mul (data (ecurve .bm)) (data m)))
  add (mul r (zexp .am)) (mul (const (-S)) (mul (raised 25) (loss m)))

def nres : Expr :=
  let r := add (mul (const (3200*S)) (data (prime n))) (mul (const 25) (mul (data (ecurve .bn)) (data n)))
  add (mul r (zexp .an)) (mul (const (-2*S)) (mul (raised 10) (loss n)))

def hres : Expr :=
  let r := add (mul (const (1600*S)) (data (prime h))) (mul (const (-7)) (mul (data (ecurve .ah)) (loss h)))
  add (mul r (add (const S) (data (ecurve .bh)))) (mul (const (100*S^2)) (data h))

theorem mcert : verify (2^400) (10*S^3 / 10^28) mres wm = true := by decide +kernel
theorem ncert : verify (2^400) (200*S^3 / 10^28) nres wn = true := by decide +kernel
theorem hcert : verify (2^400) (100*S^3 / 10^28) hres wh = true := by decide +kernel

theorem m_defect {s : ℝ} (hs : s ∈ Set.Icc (0:ℝ) (1/16)) :
    |(deriv (path m) s + 4 * path (ecurve .bm) s * path m s) * (path (ecurve .am) s - 1)
       - arg .am s * (1 - path m s)| ≤ 1/10^28 := by
  refine scaled mcert (by decide +kernel) hs ?_
  rw [(dpath m s).deriv]
  simp only [arg,path,mres,raised,loss,zexp,Expr.value]
  push_cast
  have hS : (0:ℝ) < (S:ℝ) := by norm_num [S]
  field_simp
  ring

theorem n_defect {s : ℝ} (hs : s ∈ Set.Icc (0:ℝ) (1/16)) :
    |(deriv (path n) s + path (ecurve .bn) s * path n s / 8) * (path (ecurve .an) s - 1)
       - arg .an s / 10 * (1 - path n s)| ≤ 1/10^28 := by
  refine scaled ncert (by decide +kernel) hs ?_
  rw [(dpath n s).deriv]
  simp only [arg,path,nres,raised,loss,zexp,Expr.value]
  push_cast
  have hS : (0:ℝ) < (S:ℝ) := by norm_num [S]
  field_simp
  ring

theorem h_defect {s : ℝ} (hs : s ∈ Set.Icc (0:ℝ) (1/16)) :
    |(deriv (path h) s - 7/100 * path (ecurve .ah) s * (1 - path h s))
      * (1 + path (ecurve .bh) s) + path h s| ≤ 1/10^28 := by
  refine scaled hcert (by decide +kernel) hs ?_
  rw [(dpath h s).deriv]
  simp only [path,hres,loss,Expr.value]
  push_cast
  have hS : (0:ℝ) < (S:ℝ) := by norm_num [S]
  field_simp
  ring

end HHPacked.First
#print axioms HHPacked.First.mcert
#print axioms HHPacked.First.ncert
#print axioms HHPacked.First.hcert
#print axioms HHPacked.First.m_defect
#print axioms HHPacked.First.n_defect
#print axioms HHPacked.First.h_defect

````

### `formal/Patch.lean`

````lean
<!-- R6 formal/Patch.lean 4060 99e7c458a280bdcc9fc08c4af4b72764a7f665429835b92862a9722e0291179f -->
import Anchor
import FamilyStep
import Walk

/-!
# A closed, nondegenerate three-dimensional parameter box in A

This binds the high-precision step to a continuum of actual section points.
It deals with just a small patch, not a full leaf.
-/
noncomputable section
namespace HHPatch
open HHSection HHHit HHBox HHPacked.First

def axis : I := ⟨-(2^56),-(2^54)⟩
def second : I := ⟨47934872*2^44,47934873*2^44⟩
def third : I := ⟨-(2^55),2^55⟩
def Patch (y : Y) : Prop := axis.Holds y.1 ∧ second.Holds y.2.1 ∧ third.Holds y.2.2

theorem populated : Patch ((-1/32768,95869745/134217728,0) : Y) := by
  norm_num [Patch,axis,second,third,I.Holds,val,HHBox.S]

theorem region {y : Y} (hp : Patch y) : strip false y ∈ HHSection.D false := by
  refine ⟨y,?_,rfl⟩
  simp only [Patch,axis,second,third,I.Holds,val,HHBox.S] at hp
  change (-1 ≤ y.1 ∧ y.1 ≤ 1) ∧ (-1 ≤ y.2.1 ∧ y.2.1 ≤ 1) ∧ (-1 ≤ y.2.2 ∧ y.2.2 ≤ 1)
  obtain ⟨⟨a,b⟩,⟨c,d⟩,e,f⟩ := hp
  norm_num at *
  repeat' first | constructor | linarith

def enc : B :=
  let a := (eval27 second (centerCoeffs false)).add ((eval27 second (widthCoeffs false)).mul axis)
  let b := (I.frac (-20) 10000).add ((I.frac 28 10000).mul second)
  let c := (I.frac 1 1000000).mul third
  gateInput a b c

def around (a : Int) : I := ⟨a-10^11,a+10^11⟩
def localBox : B := ⟨around 5312662293228350865408,around 100448721686579501246,
    around 445063852932366538909,around 516240603953581230989⟩

theorem included : enc.subset localBox = true := by decide +kernel

theorem enclose {y : Y} (hp : Patch y) :
    localBox.Holds (physical (0,strip false y)) := by
  apply B.enlarge _ included
  have ha := I.hadd (center_holds hp.2.1 false) (I.hmul (width_holds hp.2.1 false) hp.1)
  have hb := I.hadd (I.hfrac (-20) 10000 (by decide)) (I.hmul (I.hfrac 28 10000 (by decide)) hp.2.1)
  have hc := I.hmul (I.hfrac 1 1000000 (by decide)) hp.2.2
  have eb : ((-20:Int):ℝ) / (10000:Int) + ((28:Int):ℝ) / (10000:Int)*y.2.1 =
      (-20 + 28*y.2.1)/10^4 := by push_cast; ring
  have ec : ((1:Int):ℝ) / (1000000:Int) * y.2.2 = y.2.2/10^6 := by push_cast; ring
  rw [eb] at hb
  rw [ec] at hc
  simpa only [enc,physical,raw,strip,zero_add] using gateInput_holds ha hb hc

theorem near {z : State} (hz : localBox.Holds z) (i : Fin 4) :
    |HHLink.pack z i - p 0 i| ≤ 1/10^10 := by
  unfold p
  rw [trial_initial]
  norm_num [localBox,around,B.Holds,I.Holds,val,HHBox.S] at hz
  obtain ⟨⟨a,b⟩,⟨c,d⟩,⟨e,f⟩,g,h⟩ := hz
  fin_cases i <;> norm_num [HHLink.pack] <;> apply abs_le.mpr <;> constructor <;> linarith

theorem flight {y : Y} (hp : Patch y) {J s : ℝ} (hj : band J)
    (hs : s ∈ Set.Icc (0:ℝ) (1/16)) (i : Fin 4) :
    |HHLink.pack (flow J (physical (0,strip false y),s)) i - p s i| <
       ![3/10^8,6/10^10,2/10^10,2/10^10] i :=
  band_step hj (near (enclose hp)) hs i

end HHPatch
#print axioms HHPatch.region
#print axioms HHPatch.flight

namespace HHPatch
open HHHit HHBox HHSection HHPacked.First

def ends (z : State) : Prop :=
  (457891126/10^8 < z.1 ∧ z.1 < 457891134/10^8) ∧
  (85839153/10^9 < z.2.1 ∧ z.2.1 < 85839155/10^9) ∧
  (377127183/10^9 < z.2.2.1 ∧ z.2.2.1 < 377127184/10^9) ∧
  (437248250/10^9 < z.2.2.2 ∧ z.2.2.2 < 437248251/10^9)

set_option maxHeartbeats 2000000 in
theorem endpoint {y : Y} (hp : Patch y) {J : ℝ} (hj : band J) :
    ends (flow J (physical (0,strip false y),1/16)) := by
  have f := flight hp hj (show (1/16:ℝ) ∈ Set.Icc (0:ℝ) (1/16) by norm_num)
  have a := abs_lt.mp (f 0)
  have b := abs_lt.mp (f ⟨1,by decide⟩)
  have c := abs_lt.mp (f ⟨2,by decide⟩)
  have d := abs_lt.mp (f ⟨3,by decide⟩)
  norm_num [p,trial,HHPacked.First.path,HHLink.pack,HHPacked.First.S,u,m,n,h,HHPacked.curve,
    Matrix.cons_val_succ',Matrix.cons_val_zero'] at a b c d
  unfold ends
  exact ⟨by constructor <;> linarith [a.1,a.2],by constructor <;> linarith [b.1,b.2],
    by constructor <;> linarith [c.1,c.2],by constructor <;> linarith [d.1,d.2]⟩
end HHPatch
#print axioms HHPatch.endpoint

````

### `formal/Plan.lean`

````lean
<!-- R6 formal/Plan.lean 1268 81ad002b313b952f77aa2cc2a664bd0bec82c4a6a9cbccab0950fdd37daf1138 -->
import Walk
import Last

/-!
# A finite verifier from initial charts to first-return bounds

A certificate may request subdivisions at any shooting time. The two
children jointly contain the parent, including their shared boundary.
The checker takes neither a solution nor a continuous return as input.
-/
namespace HHBox
open HHHit HHSection HHTiles

inductive Plan where
  | finish (dt : Int) (t : B)
  | step (seg : Leg) (tail : Plan)
  | space (k : Axis) (m : Int) (left right : Plan)
  | current (m : Int) (left right : Plan)

def B.ordered (b : B) : Bool :=
  decide (b.u.lo ≤ b.u.hi ∧ b.m.lo ≤ b.m.hi ∧ b.n.lo ≤ b.n.hi ∧ b.h.lo ≤ b.h.hi)

def Plan.check (e : Bounds) (j : I) (a : Int) (b : B) : Plan → Bool
  | .finish dt t => b.ordered && velOK t && decide (a + dt ≤ 19*S) &&
      b.lastOK a dt t (vel j t) e
  | .step l r => b.ordered && l.check j a b && r.check e j (a+l.dt) l.next
  | .space k m l r => b.ordered &&
      l.check e j a (b.map k (·.lower m)) && r.check e j a (b.map k (·.upper m))
  | .current m l r => b.ordered && l.check e (j.lower m) a b && r.check e (j.upper m) a b

def Plan.leaves : Plan → Nat
  | .finish _ _ => 1
  | .step _ r => r.leaves
  | .space _ _ l r | .current _ l r => l.leaves + r.leaves

end HHBox

````

### `formal/Precise.lean`

````lean
<!-- R6 formal/Precise.lean 3285 d9533fc34fe65a66f6aadc1fa9f48fd0ce7e28c639ee971bc6378327ce0f4473 -->
import Tight
import RateAcc
import GateError

/-!
# From signed polynomial witnesses to an error bound on the physical solution
The initial state is the exact constant term of the specified four trial polynomials.
This is one central path, over one step. No numerical input box is assumed here.
-/
noncomputable section
namespace HHPacked.First
open Set HHTight

def center : ℝ := 78575827403 / 10^10
def trial (s : ℝ) : HHHit.State := (path u s, path m s, path n s, path h s)
def p (s : ℝ) := HHLink.pack (trial s)
def q (s : ℝ) := HHLink.pack (deriv (path u) s,deriv (path m) s,deriv (path n) s,deriv (path h) s)
def actual (s : ℝ) := HHLink.pack (HHHit.flow center (trial 0,s))

theorem in_box {s : ℝ} (hs : s ∈ Icc (0:ℝ) (1/16)) : central (p s) :=
  ⟨u_box hs,m_box hs,n_box hs,h_box hs⟩

theorem safe_init : HHHit.Safe (trial 0) := by
  have z : (0:ℝ) ∈ Icc (0:ℝ) (1/16) := by norm_num
  change (-20 < path u 0 ∧ path u 0 < 130) ∧ (0 < path m 0 ∧ path m 0 < 1) ∧
      (0 < path n 0 ∧ path n 0 < 1) ∧ (0 < path h 0 ∧ path h 0 < 1)
  exact ⟨by constructor <;> linarith [(u_box z).1,(u_box z).2],
         by constructor <;> linarith [(m_box z).1,(m_box z).2],
         by constructor <;> linarith [(n_box z).1,(n_box z).2],
         by constructor <;> linarith [(h_box z).1,(h_box z).2]⟩

theorem trial_deriv (s : ℝ) (i : Fin 4) :
    HasDerivAt (fun t => p t i) (q s i) s := by
  fin_cases i
  · exact (diff_path u s).hasDerivAt
  · exact (diff_path m s).hasDerivAt
  · exact (diff_path n s).hasDerivAt
  · exact (diff_path h s).hasDerivAt

theorem full_residual {s : ℝ} (hs : s ∈ Icc (0:ℝ) (1/16)) (i : Fin 4) :
    |HHField.field center (p s) i - q s i| ≤ 1/10^22 := by
  unfold p
  rw [← HHLink.field_eq,abs_sub_comm]
  fin_cases i
  · exact (voltage hs).trans (by norm_num)
  · exact m_true hs (acc hs)
  · exact n_true hs (acc hs)
  · exact h_true hs (acc hs)

theorem precise {s : ℝ} (hs : s ∈ Icc (0:ℝ) (1/16)) (i : Fin 4) :
    |actual s i - p s i| < B.r i := by
  have fc := HHHit.flow_complete (show HHHit.Wide center by norm_num [HHHit.Wide,center])
  have de (t : ℝ) (ht : 0 ≤ t) (j : Fin 4) :
      HasDerivAt (fun v => actual v j) (HHField.field center (actual t) j) t := by
    unfold actual
    rw [← HHLink.field_eq]
    exact HHLink.components (fc.solves _ safe_init t ht) j
  have maj : HHField.Majorizes B p :=
    fun _ ht _ hy => matrix_bound (in_box ⟨ht.1.le,ht.2.le⟩) hy
  suffices |actual s i - p s i| ≤ B.bound i s ∧ B.bound i s < B.r i from
    this.1.trans_lt this.2
  refine HHResidual.Budget.validate (x := actual) (d := fun _ _ => 0) (q := q) good
    (HHField.local_bound center maj) (fun j t ht => (de t ht.1 j).continuousAt.continuousWithinAt)
    (fun j t _ => (trial_deriv t j).continuousAt.continuousWithinAt)
    (fun _ => continuousOn_const) (fun t ht j => de t ht.1.le j) ?_ ?_ ?_
    (fun _ ht => full_residual ⟨ht.1.le,ht.2.le⟩) s hs i
  · intro t _ j
    simpa only [add_zero] using trial_deriv t j
  · intro j
    simp only [actual,fc.start,p,add_zero,sub_self,abs_zero]
    exact le_refl _
  · intro _ _ _
    rw [abs_zero]
    exact le_refl _

end HHPacked.First
#print axioms HHPacked.First.full_residual
#print axioms HHPacked.First.precise

````

### `formal/RateAcc.lean`

````lean
<!-- R6 formal/RateAcc.lean 1622 0827044f12be130fbc072860e002703fbf4df5a45b3cf7a2a377583a56b4861d -->
import ExpStability
import FirstExp

/-!
# Uniform accuracy of the six exponential approximants in the first flight step

The packed polynomial test controls a differential defect. The initial
exponential comparison controls the integration constant. Together they
bound the approximation at every real time on this physical step.
-/
noncomputable section
namespace HHPacked.First
open Set Real

theorem arg_speed (i : Rate) {s : ℝ} (hs : s ∈ Icc (0:ℝ) (1/16)) :
    |deriv (arg i) s| ≤ 8 := by
  have low : (10:ℝ) ≤ (divisor i : ℝ) := by cases i <;> norm_num [divisor]
  have pos : (0:ℝ) < (divisor i : ℝ) := by linarith
  rw [(darg i s).deriv, abs_div,abs_neg,abs_of_pos pos, div_le_iff₀ pos]
  exact (u_speed hs).trans (by linarith)

theorem from_defects {s : ℝ} (hs : s ∈ Icc (0:ℝ) (1/16))
    (init : ∀ i, |path (ecurve i) 0 - exp (arg i 0)| ≤ 1/10^33)
    (res : ∀ i, ∀ t ∈ Icc (0:ℝ) (1/16),
      |deriv (path (ecurve i)) t - deriv (arg i) t * path (ecurve i) t| ≤ 1/10^28) :
    ∀ i, |path (ecurve i) s - exp (arg i s)| ≤ 1/10^26 := by
  intro i
  have h := exp_stable (E := path (ecurve i)) (E' := deriv (path (ecurve i)))
    (arg := arg i) (arg' := deriv (arg i)) (init i)
    (fun t _ => (diff_path (ecurve i) t).hasDerivAt)
    (fun t _ => (diff_arg i t).hasDerivAt)
    (fun _ h => arg_speed i h) (res i) hs
  exact h.trans (by norm_num)


theorem acc {s : ℝ} (hs : s ∈ Icc (0:ℝ) (1/16)) :
    ∀ i, |path (ecurve i) s - exp (arg i s)| ≤ 1/10^26 :=
  from_defects hs e_init (fun i _ h => e_defect i h)

end HHPacked.First
#print axioms HHPacked.First.acc

````

### `formal/Replay.lean`

````lean
<!-- R6 formal/Replay.lean 37637 1f0da0494b069af8b4e0ff8e8a24617a0346850c11d90e0824475f8649b23ef2 -->
import ViaWindows
/-!
Outward bounds from a traced verifier, formatted by emit_windows.py.
Trace SHA-256: 17e9f9553ae0732ce7eefb6c058ba60a31a7ac3ed93b96b6b5e97f6342620439
Each record contains four exact domain endpoints (ξ then s), followed
by eight outward-rounded return endpoints (c₁, c₂, c₃, milliseconds).
-/
namespace HHReplay
open HHTiles
noncomputable section
set_option maxHeartbeats 6000000
set_option maxRecDepth 12000

-- 38 terminal boxes
def Abody : Tree :=
  (.xcut (0)
    (.xcut (-4096)
      (.scut (-2048)
        (.scut (-6144)
          (.scut (-7168)
            (.leaf ⟨-8192,-4096,-8192,-7168⟩ ⟨-104632738,-47030841,-1630398262,-1400544195,-11659,19184,16321997223187,16480122283625⟩)
            (.leaf ⟨-8192,-4096,-7168,-6144⟩ ⟨-104097059,-48806466,-1468610453,-1269910837,-1235,7586,16264592770576,16400962982893⟩))
          (.scut (-4096)
            (.leaf ⟨-8192,-4096,-6144,-4096⟩ ⟨-104772003,-46739200,-1323110843,-1014283958,-9937,15121,16156240798538,16333015046634⟩)
            (.leaf ⟨-8192,-4096,-4096,-2048⟩ ⟨-101446307,-45629805,-1057452516,-789207290,-15118,17364,16069936093031,16217470235975⟩)))
        (.scut (2048)
          (.scut (0)
            (.leaf ⟨-8192,-4096,-2048,0⟩ ⟨-97571075,-44015129,-815950840,-573828126,-2257,3546,15991532419055,16119359989010⟩)
            (.leaf ⟨-8192,-4096,0,2048⟩ ⟨-93582738,-42238302,-590363481,-366623462,-2520,3013,15919512627704,16032871383762⟩))
          (.scut (4096)
            (.leaf ⟨-8192,-4096,2048,4096⟩ ⟨-89635414,-40523847,-376234325,-166290475,-1260,1352,15852717167714,15954868311712⟩)
            (.scut (6144)
              (.leaf ⟨-8192,-4096,4096,6144⟩ ⟨-85835607,-38868195,-171824142,29251081,-886,925,15790318452174,15883449304469⟩)
              (.leaf ⟨-8192,-4096,6144,8192⟩ ⟨-82292942,-37250389,23951236,221370711,-3015,3288,15731638782439,15817357199047⟩)))))
      (.scut (-2048)
        (.scut (-6144)
          (.scut (-7168)
            (.leaf ⟨-4096,0,-8192,-7168⟩ ⟨-53537653,3660080,-1714595267,-1443199124,-15807,25485,16383024105658,16566638468744⟩)
            (.leaf ⟨-4096,0,-7168,-6144⟩ ⟨-53087228,2342553,-1532582780,-1304670609,-7526,15265,16319621026115,16474664224013⟩))
          (.scut (-4096)
            (.leaf ⟨-4096,0,-6144,-4096⟩ ⟨-54125604,3543884,-1373497866,-1033516325,-104746,109951,16200110561860,16397379095040⟩)
            (.leaf ⟨-4096,0,-4096,-2048⟩ ⟨-51965862,2664797,-1088804291,-801796616,-8667,11868,16107624856871,16268762270265⟩)))
        (.scut (2048)
          (.scut (0)
            (.leaf ⟨-4096,0,-2048,0⟩ ⟨-49949718,2421636,-835619816,-580984294,-4848,6661,16024240805197,16161797033225⟩)
            (.leaf ⟨-4096,0,0,2048⟩ ⟨-47857587,2254999,-602116278,-369653146,-1312,2134,15948200291946,16068852379960⟩))
          (.scut (4096)
            (.leaf ⟨-4096,0,2048,4096⟩ ⟨-45810950,2102796,-382398504,-166141257,-1724,1933,15878113238754,15985920448687⟩)
            (.scut (6144)
              (.leaf ⟨-4096,0,4096,6144⟩ ⟨-43833230,1970238,-173006780,30928673,-1025,1023,15812984713456,15910613634106⟩)
              (.leaf ⟨-4096,0,6144,8192⟩ ⟨-42027390,1905606,25959182,224870528,-3814,3910,15752010716975,15841380557794⟩))))))
    (.scut (-2048)
      (.scut (-6144)
        (.xcut (4096)
          (.scut (-7168)
            (.leaf ⟨0,4096,-8192,-7168⟩ ⟨-5651382,54600337,-1829143774,-1494701422,-248841,261211,16450897823451,16670041691179⟩)
            (.leaf ⟨0,4096,-7168,-6144⟩ ⟨-2852324,53116938,-1616190507,-1347891188,-3233,13030,16380426799325,16560186310862⟩))
          (.scut (-7168)
            (.xcut (6144)
              (.leaf ⟨4096,6144,-8192,-7168⟩ ⟨42009202,76652986,-1899197883,-1584213655,-37145,51979,16539662435092,16730406566916⟩)
              (.leaf ⟨6144,8192,-8192,-7168⟩ ⟨60848534,101023152,-1986400630,-1626924238,-200039,216778,16584162382062,16798639728348⟩))
            (.leaf ⟨4096,8192,-7168,-6144⟩ ⟨44143600,104031119,-1729100721,-1400488708,-163587,176104,16448085895784,16662155645431⟩)))
        (.xcut (4096)
          (.scut (-4096)
            (.leaf ⟨0,4096,-6144,-4096⟩ ⟨-5125224,55814359,-1439544289,-1055650996,-423258,430103,16247272161139,16470551243350⟩)
            (.leaf ⟨0,4096,-4096,-2048⟩ ⟨-2847923,52390279,-1128390494,-817675540,-3167,8277,16147882933719,16325441715587⟩))
          (.scut (-5120)
            (.leaf ⟨4096,8192,-6144,-5120⟩ ⟨47522557,103276240,-1519399967,-1251720733,-1132,12343,16377152890811,16555217468954⟩)
            (.scut (-4096)
              (.leaf ⟨4096,8192,-5120,-4096⟩ ⟨48253153,102781816,-1339209369,-1110926887,-4111,12266,16312783620792,16466036501256⟩)
              (.leaf ⟨4096,8192,-4096,-2048⟩ ⟨45736654,103293863,-1178717676,-837131038,-60124,65514,16191014661672,16388798190477⟩)))))
      (.xcut (4096)
        (.scut (2048)
          (.scut (0)
            (.leaf ⟨0,4096,-2048,0⟩ ⟨-2617144,50459210,-860481850,-590593124,-8652,11057,16058914539908,16207830282848⟩)
            (.leaf ⟨0,4096,0,2048⟩ ⟨-2431719,48389291,-617337221,-374506532,-2139,3397,15978404908139,16107370668292⟩))
          (.scut (4096)
            (.leaf ⟨0,4096,2048,4096⟩ ⟨-2297041,46325643,-390972131,-167357799,-2799,3235,15904697151212,16018834075247⟩)
            (.scut (6144)
              (.leaf ⟨0,4096,4096,6144⟩ ⟨-2126063,44300065,-176805221,32453522,-1308,1356,15836594419078,15939185042651⟩)
              (.leaf ⟨0,4096,6144,8192⟩ ⟨-2089355,42488401,26800255,227461349,-6023,5386,15773141839058,15866493042058⟩))))
        (.scut (2048)
          (.scut (0)
            (.leaf ⟨4096,8192,-2048,0⟩ ⟨44358917,99910879,-891679096,-603037387,-4944,8337,16095783251902,16258135721237⟩)
            (.leaf ⟨4096,8192,0,2048⟩ ⟨42606423,96079302,-636687563,-381425601,-4769,6595,16010287088275,16148817845118⟩))
          (.scut (4096)
            (.leaf ⟨4096,8192,2048,4096⟩ ⟨40848452,92064522,-402338522,-170123495,-1315,2124,15932582278144,16053850307839⟩)
            (.scut (6144)
              (.leaf ⟨4096,8192,4096,6144⟩ ⟨39174226,88113737,-182578274,32851246,-1745,1941,15861227980423,15969319970725⟩)
              (.leaf ⟨4096,8192,6144,8192⟩ ⟨37482581,84420536,26252901,229103112,-2514,2515,15795090848782,15892799274674⟩)))))))

theorem Abody_ok : Abody.check false .body (root false .body) = true := by
  decide +kernel

-- 8 terminal boxes
def Alow : Tree :=
  (.scut (0)
    (.scut (-4096)
      (.scut (-6144)
        (.leaf ⟨-8192,-8192,-8192,-6144⟩ ⟨-106128378,-97794317,-1567552815,-1267795900,-38389,44208,16263028416940,16405767562962⟩)
        (.leaf ⟨-8192,-8192,-6144,-4096⟩ ⟨-104124156,-97578787,-1283249595,-1024853022,-10468,14227,16163323152752,16275520753613⟩))
      (.scut (-2048)
        (.leaf ⟨-8192,-8192,-4096,-2048⟩ ⟨-101085495,-94454654,-1032430315,-795804055,-2681,4917,16074823172218,16170611385193⟩)
        (.leaf ⟨-8192,-8192,-2048,0⟩ ⟨-97337414,-90807921,-800509543,-578268900,-364,1479,15995131979852,16079989973096⟩)))
    (.scut (4096)
      (.scut (2048)
        (.leaf ⟨-8192,-8192,0,2048⟩ ⟨-93379643,-87086601,-581505317,-369791183,-727,1135,15922278272449,15999108461716⟩)
        (.leaf ⟨-8192,-8192,2048,4096⟩ ⟨-89457755,-83489526,-372136497,-168618964,-647,726,15854905619397,15925475219452⟩))
      (.scut (6144)
        (.leaf ⟨-8192,-8192,4096,6144⟩ ⟨-85677200,-80043506,-170380297,26620991,-586,678,15792089073725,15857557846887⟩)
        (.leaf ⟨-8192,-8192,6144,8192⟩ ⟨-82139960,-76746131,25063411,216812870,-1687,2084,15733098749239,15794329884182⟩))))

theorem Alow_ok : Alow.check false .low (root false .low) = true := by
  decide +kernel

-- 9 terminal boxes
def Ahigh : Tree :=
  (.scut (-2048)
    (.scut (-6144)
      (.scut (-7168)
        (.leaf ⟨8192,8192,-8192,-7168⟩ ⟨83008527,98874974,-1984475279,-1701588994,-10972,28757,16645028057198,16798604601995⟩)
        (.leaf ⟨8192,8192,-7168,-6144⟩ ⟨93297600,101510775,-1727146171,-1503583216,535,13947,16543807518319,16662118721288⟩))
      (.scut (-4096)
        (.leaf ⟨8192,8192,-6144,-4096⟩ ⟨96507299,104337734,-1520199503,-1154089938,-30598,40645,16372585794626,16555264797089⟩)
        (.leaf ⟨8192,8192,-4096,-2048⟩ ⟨96277987,102589882,-1177922362,-879006276,-14076,20357,16248328654816,16388781737696⟩)))
    (.scut (2048)
      (.scut (0)
        (.leaf ⟨8192,8192,-2048,0⟩ ⟨93168625,99678122,-891397197,-629014727,-215,4339,16142047927715,16258130793335⟩)
        (.leaf ⟨8192,8192,0,2048⟩ ⟨89507956,95981042,-636563444,-397250718,-557,2836,16048821190220,16148815511670⟩))
      (.scut (4096)
        (.leaf ⟨8192,8192,2048,4096⟩ ⟨85778301,92023008,-402282501,-179017703,-444,1496,15965393410074,16053849350774⟩)
        (.scut (6144)
          (.leaf ⟨8192,8192,4096,6144⟩ ⟨82179985,88089294,-182546270,28875265,-875,1204,15889634445247,15969319316472⟩)
          (.leaf ⟨8192,8192,6144,8192⟩ ⟨78651612,84397296,26286508,228663523,-1711,1751,15820007238950,15892797486037⟩)))))

theorem Ahigh_ok : Ahigh.check false .high (root false .high) = true := by
  decide +kernel

-- 129 terminal boxes
def Bbody : Tree :=
  (.xcut (0)
    (.xcut (-4096)
      (.xcut (-6144)
        (.scut (0)
          (.scut (-4096)
            (.scut (-6144)
              (.scut (-7168)
                (.leaf ⟨-8192,-6144,-8192,-7168⟩ ⟨29269904,66770498,-3061421373,-2831000060,-96875,137606,17350316315630,17521627306914⟩)
                (.leaf ⟨-8192,-6144,-7168,-6144⟩ ⟨35289079,76026808,-3152789467,-2930486160,-17245,61087,17450897949501,17612254067770⟩))
              (.scut (-5120)
                (.leaf ⟨-8192,-6144,-6144,-5120⟩ ⟨39058693,85064974,-3231800395,-3010332127,-19893,66645,17537102764869,17693469116128⟩)
                (.leaf ⟨-8192,-6144,-5120,-4096⟩ ⟨41504857,93233696,-3303030001,-3077080658,6467,42427,17613443107617,17768428685705⟩)))
            (.scut (-2048)
              (.scut (-3072)
                (.leaf ⟨-8192,-6144,-4096,-3072⟩ ⟨42952991,100922495,-3368592240,-3134606331,9220,41830,17682942324882,17838765647298⟩)
                (.leaf ⟨-8192,-6144,-3072,-2048⟩ ⟨43576736,108157620,-3429263199,-3185532465,21103,31927,17747295097053,17905225898428⟩))
              (.scut (-1024)
                (.leaf ⟨-8192,-6144,-2048,-1024⟩ ⟨43435308,115269995,-3485746698,-3230710121,21526,33333,17807324538784,17968364017324⟩)
                (.leaf ⟨-8192,-6144,-1024,0⟩ ⟨42835573,122330847,-3538777417,-3270893847,23421,33430,17863700661600,18028672875709⟩))))
          (.scut (4096)
            (.scut (2048)
              (.scut (1024)
                (.leaf ⟨-8192,-6144,0,1024⟩ ⟨41571401,129267194,-3589252479,-3306979721,25129,33029,17916993616297,18086761837223⟩)
                (.leaf ⟨-8192,-6144,1024,2048⟩ ⟨39166848,135957774,-3638036234,-3339806421,21472,38192,17967783206345,18143171689333⟩))
              (.scut (3072)
                (.leaf ⟨-8192,-6144,2048,3072⟩ ⟨36240632,142438199,-3685329400,-3370106071,24282,37012,18016526622892,18198125993282⟩)
                (.leaf ⟨-8192,-6144,3072,4096⟩ ⟨32949134,148971279,-3730819336,-3398152396,25750,36694,18063431745873,18251498085733⟩)))
            (.scut (6144)
              (.scut (5120)
                (.leaf ⟨-8192,-6144,4096,5120⟩ ⟨29487540,155711181,-3774088229,-3423629043,20581,43147,18108465538029,18303177005766⟩)
                (.leaf ⟨-8192,-6144,5120,6144⟩ ⟨25634380,162464149,-3815877843,-3446472107,22421,42667,18151660284904,18353610665033⟩))
              (.scut (7168)
                (.leaf ⟨-8192,-6144,6144,7168⟩ ⟨18201420,170539555,-3864567112,-3463003928,2162,63957,18191522044560,18406321374065⟩)
                (.leaf ⟨-8192,-6144,7168,8192⟩ ⟨7841955,180164870,-3917849230,-3475982748,-92647,159892,18229278703393,18460351742011⟩)))))
        (.scut (0)
          (.scut (-4096)
            (.scut (-6144)
              (.scut (-7168)
                (.leaf ⟨-6144,-4096,-8192,-7168⟩ ⟨17718989,55626012,-3122015372,-2881331748,-125105,167501,17379258950975,17554497404814⟩)
                (.leaf ⟨-6144,-4096,-7168,-6144⟩ ⟨20576883,63012152,-3215938185,-2982552669,-49199,93839,17479584299449,17645262688401⟩))
              (.scut (-5120)
                (.leaf ⟨-6144,-4096,-6144,-5120⟩ ⟨22309900,70469104,-3296476968,-3063753823,7590,39681,17565551464847,17726619621381⟩)
                (.leaf ⟨-6144,-4096,-5120,-4096⟩ ⟨22923294,77634494,-3369208658,-3131145486,2133,47472,17641656088257,17801741369563⟩)))
            (.scut (-2048)
              (.scut (-3072)
                (.leaf ⟨-6144,-4096,-4096,-3072⟩ ⟨22853129,84313236,-3436026759,-3189324535,12681,39603,17710928988884,17872255830493⟩)
                (.leaf ⟨-6144,-4096,-3072,-2048⟩ ⟨21925428,90661108,-3498102068,-3240773356,19733,33929,17775056835092,17938916111250⟩))
              (.scut (-1024)
                (.leaf ⟨-6144,-4096,-2048,-1024⟩ ⟨20280489,97030331,-3555780011,-3286317048,20975,34627,17834859328532,18002271278045⟩)
                (.leaf ⟨-6144,-4096,-1024,0⟩ ⟨17996578,103407475,-3610055367,-3326803342,25136,31991,17891011055831,18062820732771⟩))))
          (.scut (4096)
            (.scut (2048)
              (.scut (1024)
                (.leaf ⟨-6144,-4096,0,1024⟩ ⟨15112896,109778760,-3661711292,-3363053396,23255,35435,17944079486742,18121168706933⟩)
                (.leaf ⟨-6144,-4096,1024,2048⟩ ⟨11679800,115963164,-3711584298,-3395995203,21617,38645,17994644857631,18177856732533⟩))
              (.scut (3072)
                (.leaf ⟨-6144,-4096,2048,3072⟩ ⟨7668070,121986334,-3760072989,-3426384545,26117,35447,18043164272933,18233114366169⟩)
                (.leaf ⟨-6144,-4096,3072,4096⟩ ⟨3357251,128145554,-3806709875,-3454384373,21738,41152,18089843849281,18286809834998⟩)))
            (.scut (6144)
              (.scut (5120)
                (.leaf ⟨-6144,-4096,4096,5120⟩ ⟨-1005400,134542996,-3851007669,-3479814283,21648,42554,18134654312609,18338828539886⟩)
                (.leaf ⟨-6144,-4096,5120,6144⟩ ⟨-5901020,140987079,-3894037938,-3502567631,20546,44797,18177627210732,18389629653835⟩))
              (.scut (7168)
                (.leaf ⟨-6144,-4096,6144,7168⟩ ⟨-14556241,148803176,-3944393492,-3518865200,-9548,76038,18217153140638,18442932945193⟩)
                (.leaf ⟨-6144,-4096,7168,8192⟩ ⟨-25601041,158573609,-3998792027,-3531062898,-66829,134447,18254500471128,18497671204505⟩))))))
      (.xcut (-2048)
        (.scut (0)
          (.scut (-4096)
            (.scut (-6144)
              (.scut (-7168)
                (.leaf ⟨-4096,-2048,-8192,-7168⟩ ⟨3966452,42447323,-3188017876,-2936100742,-35197,77666,17409943079782,17589653011291⟩)
                (.leaf ⟨-4096,-2048,-7168,-6144⟩ ⟨4080502,48743982,-3283949446,-3038074498,-66199,111673,17509968833459,17680571155697⟩))
              (.scut (-5120)
                (.leaf ⟨-4096,-2048,-6144,-5120⟩ ⟨3668470,54699964,-3366102623,-3120485978,-1890,49947,17595671133118,17762097554006⟩)
                (.leaf ⟨-4096,-2048,-5120,-4096⟩ ⟨2360271,60673804,-3440425008,-3188694310,-6107,56454,17671519937729,17837411808486⟩)))
            (.scut (-2048)
              (.scut (-3072)
                (.leaf ⟨-4096,-2048,-4096,-3072⟩ ⟨33296,66245526,-3508660824,-3247604306,15879,36542,17740545284380,17908137985174⟩)
                (.leaf ⟨-4096,-2048,-3072,-2048⟩ ⟨-2920146,71793569,-3572127675,-3299441194,16327,37996,17804422097661,17975031357595⟩))
              (.scut (-1024)
                (.leaf ⟨-4096,-2048,-2048,-1024⟩ ⟨-6101847,77417260,-3631112535,-3345307972,22068,34430,17863973417618,18038641734728⟩)
                (.leaf ⟨-4096,-2048,-1024,0⟩ ⟨-9643557,83127366,-3686690073,-3386038688,23341,34374,17919876352622,18099472416225⟩))))
          (.scut (4096)
            (.scut (2048)
              (.scut (1024)
                (.leaf ⟨-4096,-2048,0,1024⟩ ⟨-13737534,88905658,-3739631496,-3422432251,18449,40798,17972696808900,18158123944907⟩)
                (.leaf ⟨-4096,-2048,1024,2048⟩ ⟨-18299322,94589475,-3790728366,-3455440302,23768,37197,18023013979026,18215138808844⟩))
              (.scut (3072)
                (.leaf ⟨-4096,-2048,2048,3072⟩ ⟨-23437072,100176763,-3840475369,-3485829799,21511,40548,18071285034002,18270750531602⟩)
                (.leaf ⟨-4096,-2048,3072,4096⟩ ⟨-28760269,105952575,-3888266793,-3513780378,22344,41062,18117715933219,18324822459733⟩)))
            (.scut (6144)
              (.scut (5120)
                (.leaf ⟨-4096,-2048,4096,5120⟩ ⟨-34237821,112021335,-3933882311,-3539111617,22661,42016,18162279565279,18377244339871⟩)
                (.leaf ⟨-4096,-2048,5120,6144⟩ ⟨-40197607,118105424,-3978205847,-3561805786,14860,50896,18205009664009,18428474718444⟩))
              (.scut (7168)
                (.leaf ⟨-4096,-2048,6144,7168⟩ ⟨-49885427,125869603,-4030032241,-3577561749,-2729,69621,18244155997361,18482462540161⟩)
                (.leaf ⟨-4096,-2048,7168,8192⟩ ⟨-62881223,135749601,-4087225471,-3588974476,-52189,120146,18281050875009,18538068379215⟩)))))
        (.scut (0)
          (.scut (-4096)
            (.scut (-6144)
              (.scut (-7168)
                (.leaf ⟨-2048,0,-8192,-7168⟩ ⟨-12262058,28441101,-3259437281,-2994101675,-57855,101508,17442557465906,17627421000002⟩)
                (.leaf ⟨-2048,0,-7168,-6144⟩ ⟨-15062917,33038248,-3356963981,-3097545704,-60417,107456,17542266510314,17718515491704⟩))
              (.scut (-5120)
                (.leaf ⟨-2048,0,-6144,-5120⟩ ⟨-18425323,37463939,-3441452687,-3181134316,-20046,68927,17627675277225,17800258596360⟩)
                (.leaf ⟨-2048,0,-5120,-4096⟩ ⟨-21917436,42190840,-3517178089,-3250140967,-1201,52877,17703239972251,17875797372160⟩)))
            (.scut (-2048)
              (.scut (-3072)
                (.leaf ⟨-2048,0,-4096,-3072⟩ ⟨-26060902,46701688,-3587173479,-3309681939,12112,41042,17771988440315,17946781197780⟩)
                (.leaf ⟨-2048,0,-3072,-2048⟩ ⟨-30445724,51387639,-3652032650,-3361946653,14307,40845,17835587326906,18013949401085⟩))
              (.scut (-1024)
                (.leaf ⟨-2048,0,-2048,-1024⟩ ⟨-35091060,56197022,-3712522262,-3408148069,22595,34140,17894859996423,18077864161831⟩)
                (.leaf ⟨-2048,0,-1024,0⟩ ⟨-39984844,61285718,-3769525693,-3449019016,17410,40923,17950484325282,18139028106469⟩))))
          (.scut (4096)
            (.scut (2048)
              (.scut (1024)
                (.leaf ⟨-2048,0,0,1024⟩ ⟨-45277774,66496269,-3823748407,-3485501412,20995,39004,18003028557547,18198036486156⟩)
                (.leaf ⟨-2048,0,1024,2048⟩ ⟨-51139824,71637592,-3876298938,-3518561725,22919,38323,18053070517068,18255440669818⟩))
              (.scut (3072)
                (.leaf ⟨-2048,0,2048,3072⟩ ⟨-57493722,76828865,-3927438113,-3548852121,17062,45518,18101063791550,18311471968137⟩)
                (.leaf ⟨-2048,0,3072,4096⟩ ⟨-63963621,82237214,-3976572844,-3576693114,22940,40983,18147217955839,18365991919579⟩)))
            (.scut (6144)
              (.scut (5120)
                (.leaf ⟨-2048,0,4096,5120⟩ ⟨-70611827,87988307,-4023601942,-3601870059,18105,46944,18191507093518,18418890947166⟩)
                (.leaf ⟨-2048,0,5120,6144⟩ ⟨-77753715,93771646,-4069401035,-3624392438,2532,63660,18233966144633,18470631719499⟩))
              (.scut (7168)
                (.leaf ⟨-2048,0,6144,7168⟩ ⟨-88875334,101490127,-4123272464,-3639548213,-24632,91910,18272688941409,18525441863355⟩)
                (.leaf ⟨-2048,0,7168,8192⟩ ⟨-103883891,111529062,-4183459653,-3650043974,-105320,173663,18309076132568,18582074555438⟩)))))))
    (.xcut (4096)
      (.xcut (2048)
        (.scut (0)
          (.scut (-4096)
            (.scut (-6144)
              (.scut (-7168)
                (.leaf ⟨0,2048,-8192,-7168⟩ ⟨-32778175,12840885,-3336889137,-3056538545,-72023,117138,17477377121244,17668220803306⟩)
                (.leaf ⟨0,2048,-7168,-6144⟩ ⟨-38432945,15248884,-3437025491,-3162066231,-24765,72035,17576745710419,17759552910260⟩))
              (.scut (-5120)
                (.leaf ⟨0,2048,-6144,-5120⟩ ⟨-43885629,18558974,-3523490690,-3246231747,-40455,90202,17661814830988,17841548199669⟩)
                (.leaf ⟨0,2048,-5120,-4096⟩ ⟨-49176952,21840175,-3600881201,-3316221381,3703,48237,17737066396275,17917362064518⟩)))
            (.scut (-2048)
              (.scut (-3072)
                (.leaf ⟨0,2048,-4096,-3072⟩ ⟨-55055608,25430780,-3672570594,-3376141454,2460,51464,17805500112187,17988651541379⟩)
                (.leaf ⟨0,2048,-3072,-2048⟩ ⟨-60997440,29222444,-3738977196,-3428773941,15278,40849,17868786695194,18056151136421⟩))
              (.scut (-1024)
                (.leaf ⟨0,2048,-2048,-1024⟩ ⟨-67156561,33235905,-3801038374,-3475226768,18341,39081,17927745830554,18120428908337⟩)
                (.leaf ⟨0,2048,-1024,0⟩ ⟨-73407140,37682092,-3859486060,-3516210702,16384,42678,17983058013830,18181989835058⟩))))
          (.scut (4096)
            (.scut (2048)
              (.scut (1024)
                (.leaf ⟨0,2048,0,1024⟩ ⟨-80145573,42291343,-3915314382,-3552759567,22834,37611,18035293256096,18241430292095⟩)
                (.leaf ⟨0,2048,1024,2048⟩ ⟨-87369628,46976370,-3969417497,-3585709396,14934,46890,18085024104782,18299299853671⟩))
              (.scut (3072)
                (.leaf ⟨0,2048,2048,3072⟩ ⟨-94916554,51754518,-4021942314,-3615879714,16914,46237,18132706697784,18355830857810⟩)
                (.leaf ⟨0,2048,3072,4096⟩ ⟨-102772233,56812098,-4072755502,-3643540956,18267,46100,18178550716776,18410893294509⟩)))
            (.scut (6144)
              (.scut (5120)
                (.leaf ⟨0,2048,4096,5120⟩ ⟨-110720147,62196236,-4121401155,-3668582328,7087,58453,18222534885585,18464367185330⟩)
                (.leaf ⟨0,2048,5120,6144⟩ ⟨-118903536,67779521,-4168533530,-3690769183,6115,60515,18264688498948,18516715166421⟩))
              (.scut (7168)
                (.leaf ⟨0,2048,6144,7168⟩ ⟨-131971687,75497370,-4225209099,-3705190914,-23067,90794,18302932596758,18572528106309⟩)
                (.leaf ⟨0,2048,7168,8192⟩ ⟨-148221070,85857748,-4287498787,-3714493728,-76070,144773,18338742982054,18630374324749⟩)))))
        (.scut (0)
          (.scut (-4096)
            (.scut (-6144)
              (.scut (-7168)
                (.leaf ⟨2048,4096,-8192,-7168⟩ ⟨-56475300,-2879730,-3422189778,-3124659036,-49460,95577,17514736737994,17712611829481⟩)
                (.leaf ⟨2048,4096,-7168,-6144⟩ ⟨-64956672,-2967880,-3524812165,-3231200039,-63060,111504,17613697925259,17804224991221⟩))
              (.scut (-5120)
                (.leaf ⟨2048,4096,-6144,-5120⟩ ⟨-72211017,-2083493,-3612855695,-3316347577,-37517,88717,17698393740530,17886519403661⟩)
                (.leaf ⟨2048,4096,-5120,-4096⟩ ⟨-79777358,-358123,-3692576949,-3387168535,-9884,62685,17773288888164,17962681287065⟩)))
            (.scut (-2048)
              (.scut (-3072)
                (.leaf ⟨2048,4096,-4096,-3072⟩ ⟨-87313105,2160930,-3765852728,-3447569874,1731,53264,17841370242546,18034338074499⟩)
                (.leaf ⟨2048,4096,-3072,-2048⟩ ⟨-95104722,4944414,-3834176887,-3500644637,14507,42005,17904305682173,18102246270947⟩))
              (.scut (-1024)
                (.leaf ⟨2048,4096,-2048,-1024⟩ ⟨-102915441,8258981,-3897991573,-3547155303,6091,52058,17962906850067,18166965369164⟩)
                (.leaf ⟨2048,4096,-1024,0⟩ ⟨-110667701,12082247,-3958083934,-3588159428,18869,41010,18017865085481,18229010223016⟩))))
          (.scut (4096)
            (.scut (2048)
              (.scut (1024)
                (.leaf ⟨2048,4096,0,1024⟩ ⟨-118940918,16118626,-4015655012,-3624647939,12736,48361,18069749673356,18288975141547⟩)
                (.leaf ⟨2048,4096,1024,2048⟩ ⟨-127504648,20342393,-4071314184,-3657457102,13953,48502,18119128991561,18347407069548⟩))
              (.scut (3072)
                (.leaf ⟨2048,4096,2048,3072⟩ ⟨-136608613,24734940,-4125722428,-3687414690,16347,47366,18166460033629,18404555052441⟩)
                (.leaf ⟨2048,4096,3072,4096⟩ ⟨-145923573,29388214,-4178355316,-3714909033,6324,58596,18211956164208,18460277736123⟩)))
            (.scut (6144)
              (.scut (5120)
                (.leaf ⟨2048,4096,4096,5120⟩ ⟨-155073392,34547799,-4228535862,-3739578552,8430,57591,18255592337604,18514447383599⟩)
                (.leaf ⟨2048,4096,5120,6144⟩ ⟨-164912041,39918495,-4277852938,-3761400929,2586,64566,18297403426989,18567556817949⟩))
              (.scut (7168)
                (.leaf ⟨2048,4096,6144,7168⟩ ⟨-179621704,47735921,-4337059581,-3774878630,-14937,83058,18335101117642,18624584593834⟩)
                (.leaf ⟨2048,4096,7168,8192⟩ ⟨-198395743,57805548,-4403102709,-3783679961,-151408,220608,18370273812491,18683941245996⟩))))))
      (.xcut (6144)
        (.scut (0)
          (.scut (-4096)
            (.scut (-6144)
              (.scut (-7168)
                (.leaf ⟨4096,6144,-8192,-7168⟩ ⟨-83770682,-20056722,-3516305677,-3198542525,-51534,98055,17555011411849,17761265592238⟩)
                (.leaf ⟨4096,6144,-7168,-6144⟩ ⟨-94700644,-22360590,-3621155182,-3306131784,-74629,124473,17653516746795,17853229965639⟩))
              (.scut (-5120)
                (.leaf ⟨4096,6144,-6144,-5120⟩ ⟨-104794439,-23931247,-3712049479,-3392829689,-31580,83212,17737799280539,17935923974390⟩)
                (.leaf ⟨4096,6144,-5120,-4096⟩ ⟨-114389683,-23828964,-3793757217,-3463901222,-26695,80542,17812275754345,18012505818112⟩)))
            (.scut (-2048)
              (.scut (-3072)
                (.leaf ⟨4096,6144,-4096,-3072⟩ ⟨-123862834,-23151694,-3869008285,-3524904845,7302,48301,17879958257618,18084624024043⟩)
                (.leaf ⟨4096,6144,-3072,-2048⟩ ⟨-133580149,-21594954,-3939332755,-3578079388,-7229,64558,17942484941116,18153035038240⟩))
              (.scut (-1024)
                (.leaf ⟨4096,6144,-2048,-1024⟩ ⟨-142955784,-19027148,-4004814270,-3624621697,9148,49897,18000677767627,18218293366118⟩)
                (.leaf ⟨4096,6144,-1024,0⟩ ⟨-152547206,-15901322,-4067029643,-3665615630,9077,51328,18055233114165,18280942812029⟩))))
          (.scut (4096)
            (.scut (2048)
              (.scut (1024)
                (.leaf ⟨4096,6144,0,1024⟩ ⟨-162338599,-12330917,-4126364340,-3701872976,10627,51172,18106714182873,18341552734148⟩)
                (.leaf ⟨4096,6144,1024,2048⟩ ⟨-172655975,-8532923,-4184146770,-3734425660,12523,50566,18155691409361,18400690367587⟩))
              (.scut (3072)
                (.leaf ⟨4096,6144,2048,3072⟩ ⟨-183331375,-4592177,-4240513857,-3764185879,14876,49463,18202624022065,18458600463503⟩)
                (.leaf ⟨4096,6144,3072,4096⟩ ⟨-194119309,-181220,-4295041763,-3791241206,5580,59874,18247719306837,18515139589757⟩)))
            (.scut (6144)
              (.scut (5120)
                (.leaf ⟨4096,6144,4096,5120⟩ ⟨-205001822,4746342,-4347510265,-3815485203,9657,56846,18290961235663,18570191714839⟩)
                (.leaf ⟨4096,6144,5120,6144⟩ ⟨-216321570,9951385,-4398873572,-3836821968,6046,61541,18332383115640,18624243716565⟩))
              (.scut (7168)
                (.leaf ⟨4096,6144,6144,7168⟩ ⟨-233343027,17612066,-4461538967,-3849596603,-58112,126817,18369463741873,18682795215772⟩)
                (.leaf ⟨4096,6144,7168,8192⟩ ⟨-255427977,28455264,-4532436487,-3856440181,-465591,535275,18403871066053,18744074625889⟩)))))
        (.scut (0)
          (.scut (-4096)
            (.scut (-6144)
              (.scut (-7168)
                (.leaf ⟨6144,8192,-8192,-7168⟩ ⟨-115525123,-39853423,-3621427032,-3279640689,-156935,204632,17598717963595,17815115179730⟩)
                (.leaf ⟨6144,8192,-7168,-6144⟩ ⟨-129298886,-44892874,-3729005431,-3388660319,-38123,89015,17696700225665,17907537652470⟩))
              (.scut (-5120)
                (.leaf ⟨6144,8192,-6144,-5120⟩ ⟨-141696955,-48070006,-3822059037,-3475698911,-39408,92357,17780478404220,17990715143692⟩)
                (.leaf ⟨6144,8192,-5120,-4096⟩ ⟨-153712686,-49551175,-3906234877,-3547280594,-34004,89047,17854478290216,18067836328422⟩)))
            (.scut (-2048)
              (.scut (-3072)
                (.leaf ⟨6144,8192,-4096,-3072⟩ ⟨-165452455,-50317767,-3983855190,-3608753140,-3913,60520,17921697016317,18140541354839⟩)
                (.leaf ⟨6144,8192,-3072,-2048⟩ ⟨-177115460,-50034391,-4056270537,-3662021698,-5095,63417,17983751441349,18209584774401⟩))
              (.scut (-1024)
                (.leaf ⟨6144,8192,-2048,-1024⟩ ⟨-188544921,-49099006,-4124066531,-3708550139,16709,43069,18041473920683,18275532418597⟩)
                (.leaf ⟨6144,8192,-1024,0⟩ ⟨-199921548,-46485513,-4188392878,-3749262975,8847,52344,18095557771774,18338939884618⟩))))
          (.scut (4096)
            (.scut (2048)
              (.scut (1024)
                (.leaf ⟨6144,8192,0,1024⟩ ⟨-211655755,-43388987,-4250084785,-3785209616,7982,54525,18146573158178,18400373290967⟩)
                (.leaf ⟨6144,8192,1024,2048⟩ ⟨-223743494,-40099873,-4310073052,-3817524637,10205,53553,18195089016946,18460400280521⟩))
              (.scut (3072)
                (.leaf ⟨6144,8192,2048,3072⟩ ⟨-236263747,-36412235,-4368822520,-3846753913,12720,52217,18241556803762,18519279432183⟩)
                (.leaf ⟨6144,8192,3072,4096⟩ ⟨-248936638,-32245801,-4425845590,-3873294049,4670,61319,18286192391055,18576869325528⟩)))
            (.scut (6144)
              (.scut (5120)
                (.leaf ⟨6144,8192,4096,5120⟩ ⟨-261672127,-27500135,-4480838471,-3896970935,-8438,75679,18328981281682,18633046543338⟩)
                (.leaf ⟨6144,8192,5120,6144⟩ ⟨-275025775,-22622586,-4535047135,-3917961113,-49670,117942,18369964063127,18688312160701⟩))
              (.scut (7168)
                (.leaf ⟨6144,8192,6144,7168⟩ ⟨-295048470,-14543192,-4602233516,-3929189596,-260888,330151,18406311354494,18748846752080⟩)
                (.scut (7680)
                  (.leaf ⟨6144,8192,7168,7680⟩ ⟨-304173229,-10503399,-4635581219,-3942912115,-10967,80950,18442691620149,18780285090793⟩)
                  (.leaf ⟨6144,8192,7680,8192⟩ ⟨-315240123,-4903198,-4670684038,-3945567488,-97205,167651,18459052229830,18811299369542⟩)))))))))

theorem Bbody_ok : Bbody.check true .body (root true .body) = true := by
  decide +kernel

-- 16 terminal boxes
def Blow : Tree :=
  (.scut (0)
    (.scut (-4096)
      (.scut (-6144)
        (.scut (-7168)
          (.leaf ⟨8192,8192,-8192,-7168⟩ ⟨-114580925,-67615184,-3620136974,-3377325249,-42851,91169,17649483714472,17815027884278⟩)
          (.leaf ⟨8192,8192,-7168,-6144⟩ ⟨-128524918,-75168591,-3727834894,-3487541253,-1213,52170,17746990652356,17907464412145⟩))
        (.scut (-5120)
          (.leaf ⟨8192,8192,-6144,-5120⟩ ⟨-141265212,-80051441,-3821362074,-3575014278,-7036,60252,17830309772159,17990666101156⟩)
          (.leaf ⟨8192,8192,-5120,-4096⟩ ⟨-153213781,-83099451,-3905485157,-3647023416,17079,38133,17903868252105,18067795382455⟩)))
      (.scut (-2048)
        (.scut (-3072)
          (.leaf ⟨8192,8192,-4096,-3072⟩ ⟨-165137554,-84799616,-3983371411,-3708255787,12844,44172,17970636709860,18140512646530⟩)
          (.leaf ⟨8192,8192,-3072,-2048⟩ ⟨-176799834,-85572144,-4055796890,-3761541755,23429,35389,18032244259471,18209559935517⟩))
        (.scut (-1024)
          (.leaf ⟨8192,8192,-2048,-1024⟩ ⟨-188280122,-85525855,-4123663628,-3807907799,25083,35111,18089509805953,18275510233644⟩)
          (.leaf ⟨8192,8192,-1024,0⟩ ⟨-199637581,-83920466,-4187971530,-3848449157,26985,34606,18143128778201,18338916903491⟩))))
    (.scut (4096)
      (.scut (2048)
        (.scut (1024)
          (.leaf ⟨8192,8192,0,1024⟩ ⟨-211353884,-81404742,-4249623113,-3884129014,27533,35406,18193667704915,18400349020032⟩)
          (.leaf ⟨8192,8192,1024,2048⟩ ⟨-223444599,-78498197,-4309606596,-3915947629,24043,40147,18241688542071,18460374184482⟩))
        (.scut (3072)
          (.leaf ⟨8192,8192,2048,3072⟩ ⟨-235862834,-75160553,-4368214498,-3944652704,24314,40961,18287644601147,18519251659969⟩)
          (.leaf ⟨8192,8192,3072,4096⟩ ⟨-248488458,-71272697,-4425174612,-3970590652,24033,42470,18331750455927,18576839353779⟩)))
      (.scut (6144)
        (.scut (5120)
          (.leaf ⟨8192,8192,4096,5120⟩ ⟨-261178529,-66783447,-4480102636,-3993658047,12159,55412,18373996486159,18633012147139⟩)
          (.leaf ⟨8192,8192,5120,6144⟩ ⟨-274204968,-61902190,-4533903119,-4013729189,12685,55722,18414417632643,18688267894432⟩))
        (.scut (7168)
          (.leaf ⟨8192,8192,6144,7168⟩ ⟨-293627623,-54103834,-4600457984,-4024445202,-32874,102438,18450202762761,18748793855888⟩)
          (.leaf ⟨8192,8192,7168,8192⟩ ⟨-318528613,-43266809,-4676480104,-4029421396,-235825,306331,18483169682668,18812519932686⟩)))))

theorem Blow_ok : Blow.check true .low (root true .low) = true := by
  decide +kernel

-- 17 terminal boxes
def Bhigh : Tree :=
  (.scut (0)
    (.scut (-4096)
      (.scut (-6144)
        (.scut (-7168)
          (.leaf ⟨-8192,-8192,-8192,-7168⟩ ⟨41895517,65460187,-3003335159,-2834559337,-16892,57211,17351192183261,17490686559255⟩)
          (.leaf ⟨-8192,-8192,-7168,-6144⟩ ⟨49727237,75018414,-3093493987,-2933445635,9340,34114,17451802889485,17581232037796⟩))
        (.scut (-5120)
          (.leaf ⟨-8192,-8192,-6144,-5120⟩ ⟨55122683,84050864,-3171282391,-3013157207,7064,39090,17538045038746,17662340103048⟩)
          (.leaf ⟨-8192,-8192,-5120,-4096⟩ ⟨59252434,92310685,-3241063722,-3079703001,19440,29111,17614420204989,17737166286150⟩)))
      (.scut (-2048)
        (.scut (-3072)
          (.leaf ⟨-8192,-8192,-4096,-3072⟩ ⟨62149548,99970474,-3305350531,-3137201264,20289,30436,17683956283599,17807352894972⟩)
          (.leaf ⟨-8192,-8192,-3072,-2048⟩ ⟨64047957,107201884,-3364882023,-3188085423,24543,28180,17748345022241,17873647099377⟩))
        (.scut (-1024)
          (.leaf ⟨-8192,-8192,-2048,-1024⟩ ⟨65144641,114270893,-3420196931,-3233290436,25659,28910,17808411952001,17936598417182⟩)
          (.leaf ⟨-8192,-8192,-1024,0⟩ ⟨65682000,121278542,-3472124822,-3273511108,26979,29609,17864822113594,17996701543416⟩))))
    (.scut (4096)
      (.scut (2048)
        (.scut (1024)
          (.leaf ⟨-8192,-8192,0,1024⟩ ⟨65602746,128184621,-3521493341,-3309608978,27839,30061,17918144393473,18054567122377⟩)
          (.leaf ⟨-8192,-8192,1024,2048⟩ ⟨64641206,134832943,-3569180397,-3342462387,27809,31612,17968959095309,18110735309644⟩))
        (.scut (3072)
          (.leaf ⟨-8192,-8192,2048,3072⟩ ⟨62668465,141272167,-3615450762,-3372779448,28388,32689,18017722086940,18165430057875⟩)
          (.leaf ⟨-8192,-8192,3072,4096⟩ ⟨60337968,147786266,-3659875940,-3400821210,29434,32794,18064640167986,18218523238167⟩)))
      (.scut (6144)
        (.scut (5120)
          (.leaf ⟨-8192,-8192,4096,5120⟩ ⟨57829035,154498068,-3702058394,-3426328524,28322,35203,18109680863753,18269905617579⟩)
          (.leaf ⟨-8192,-8192,5120,6144⟩ ⟨54856133,161223697,-3742823030,-3449204165,27348,37479,18152876436367,18320024319896⟩))
        (.scut (7168)
          (.leaf ⟨-8192,-8192,6144,7168⟩ ⟨48667302,169080257,-3789833016,-3466110583,22364,43576,18192843013745,18372218134547⟩)
          (.scut (7680)
            (.leaf ⟨-8192,-8192,7168,7680⟩ ⟨45080587,173082146,-3814132041,-3484041862,32049,34749,18232534820465,18398749732066⟩)
            (.leaf ⟨-8192,-8192,7680,8192⟩ ⟨41598646,178101017,-3837355148,-3490476464,31390,35961,18251109378121,18424505799797⟩))))))

theorem Bhigh_ok : Bhigh.check true .high (root true .high) = true := by
  decide +kernel

def tables : Bool → Part → Tree
  | false, .body => Abody
  | false, .low => Alow
  | false, .high => Ahigh
  | true, .body => Bbody
  | true, .low => Blow
  | true, .high => Bhigh

theorem tables_ok : Checked tables := by
  intro i k
  cases i <;> cases k
  · exact Abody_ok
  · exact Alow_ok
  · exact Ahigh_ok
  · exact Bbody_ok
  · exact Blow_ok
  · exact Bhigh_ok

end
theorem certificate {J : ℝ} {X : HHHit.Obs}
    (hj : |J - 78575827403 / 10^10| ≤ 22 / 10^8)
    (h : HHHit.Evolves J X) (tests : HHHit.AllTests J X tables) : HHHit.Result J X :=
  HHHit.from_windows (hj.trans (by norm_num : (22:ℝ) / 10^8 ≤ 1/1000)) h tables_ok tests
end HHReplay
#print axioms HHReplay.tables_ok
#print axioms HHReplay.certificate

````

### `formal/Robust.lean`

````lean
<!-- R6 formal/Robust.lean 10173 374d19dc936d3d25be559573ef6fcf33898c55ba5cab766e816783cf7d6763bc -->
import Flow
import ChainExists

/-!
# Stability of transverse first returns under a change in drive

Near the departure and the proposed return the slope is uniformly
positive. Between them the compact time interval admits a neighborhood
on which each contact is descending. These conditions allow arbitrary
open targets in the joint space of return point and flight time.
-/
noncomputable section
namespace HHHit
open Set HHSection HHTiles Filter Topology

private abbrev Input := ℝ × Y

private def volt (p : Input) (s : ℝ) := V (observed p.1) (p.2,s)
private def speedAt (p : Input) (s : ℝ) := W p.1 (observed p.1) (p.2,s)
private def reading (p : Input) (s : ℝ) := (G (observed p.1) (p.2,s),s)

private theorem obsCont :
    Continuous (fun q : Input × ℝ => observed q.1.1 (q.1.2,q.2)) :=
  observed_joint.comp (continuous_fst.fst.prodMk (continuous_fst.snd.prodMk continuous_snd))

private theorem voltCont : Continuous (fun q : Input × ℝ => volt q.1 q.2) := obsCont.fst
private theorem readingCont : Continuous (fun q : Input × ℝ => reading q.1 q.2) :=
  obsCont.snd.prodMk continuous_snd
private theorem speedCont : Continuous (fun q : Input × ℝ => speedAt q.1 q.2) :=
  (lifted_C1.continuous.comp
    (continuous_fst.fst.prodMk (physical_cont.comp obsCont))).snd.fst

/-- An open test at one time works on a closed time slab for every nearby input. -/
private theorem slab {p : Input} {s : ℝ} {P : Input → ℝ → Prop}
    (test : ∀ᶠ q : Input × ℝ in 𝓝 (p,s), P q.1 q.2) :
    ∃ δ : ℝ, 0 < δ ∧ ∀ᶠ q in 𝓝 p, ∀ u ∈ Icc (s-δ) (s+δ), P q u := by
  obtain ⟨d,hd,good⟩ := Metric.eventually_nhds_iff.mp test
  refine ⟨d/2,by linarith,Metric.eventually_nhds_iff.mpr ⟨d,hd,?_⟩⟩
  intro q hq u hu
  apply good (y := (q,u))
  rw [Prod.dist_eq, max_lt_iff]
  refine ⟨hq, ?_⟩
  rw [Real.dist_eq,abs_lt]
  constructor <;> linarith [hu.1,hu.2]

variable {J : ℝ} {x : Y} {t : ℝ} {O : Set (Y × ℝ)}

/-- A true transverse first return in an open target persists for all nearby
parameters and initial points in the physical domain. Both arguments vary. -/
theorem First.persist (f : First J (observed J) x t) (hj : Wide J)
    (hx : x ∈ HH.unionBox D) (ht : t < 19) (op : IsOpen O)
    (inside : (G (observed J) (x,t),t) ∈ O) :
    ∀ᶠ q : ℝ × Y in 𝓝 (J,x), Wide q.1 → q.2 ∈ HH.unionBox D →
      ∃ s, First q.1 (observed q.1) q.2 s ∧ s < 19 ∧ (G (observed q.1) (q.2,s),s) ∈ O := by
  let p : Input := (J,x)
  let m := speedAt p t / 2
  have speed : 0 < speedAt p t := f.up
  have hm : 0 < m := half_pos speed
  have up0 : 0 < speedAt p 0 := by
    change 0 < (field J (physical (observed J (x,0)))).1
    rw [(observed_evolves hj).start x hx]
    exact starts_wide hj hx
  obtain ⟨d,hd,start⟩ := slab (p := p) (s := 0)
    (P := fun q u => speedAt p 0 / 2 < speedAt q u)
    (speedCont.continuousAt.eventually (lt_mem_nhds (half_lt_self up0)))
  have target : ∀ᶠ q : Input × ℝ in 𝓝 (p,t), m < speedAt q.1 q.2 ∧
      reading q.1 q.2 ∈ O ∧ 0 < q.2 ∧ q.2 < 19 := by
    refine (speedCont.continuousAt.eventually (lt_mem_nhds (half_lt_self speed))).and ?_
    exact ((readingCont.continuousAt (x := (p,t))).eventually (op.mem_nhds inside)).and
      (continuous_snd.continuousAt.eventually (Ioo_mem_nhds f.pos ht))
  obtain ⟨r,hr,finish⟩ := slab (p := p) (s := t)
    (P := fun q u => m < speedAt q u ∧ reading q u ∈ O ∧ 0 < u ∧ u < 19) target
  have middle : ∀ᶠ q in 𝓝 p, ∀ u ∈ Icc d (t-r), volt q u ≠ 0 ∨ speedAt q u < 0 := by
    apply isCompact_Icc.eventually_forall_of_forall_eventually
    intro u hu
    by_cases hz : volt p u = 0
    · have neg : speedAt p u < 0 :=
        f.earlier u (hd.trans_le hu.1) (hu.2.trans_lt (sub_lt_self _ hr)) hz
      exact (speedCont.continuousAt.eventually (gt_mem_nhds neg)).mono
        (fun _ h => Or.inr h)
    · exact ((voltCont.continuousAt (x := (p,u))).eventually ((isOpen_ne (x := (0:ℝ))).mem_nhds hz)).mono
        (fun _ h => Or.inl h)
  have res : ∀ᶠ q in 𝓝 p, |volt q t| < m * (r/2) := by
    have c : Continuous (fun q => |volt q t|) :=
      (voltCont.comp (continuous_id.prodMk continuous_const)).abs
    have v0 : volt p t = 0 := f.hit
    exact c.continuousAt.eventually (gt_mem_nhds
      (show |volt p t| < m * (r/2) by rw [v0,abs_zero];exact mul_pos hm (half_pos hr)))
  filter_upwards [start,middle,finish,res] with q first mid last rem
  intro wide mem
  have h := observed_evolves wide
  have der (u : ℝ) (hu : u ∈ Icc (0:ℝ) 19) : HasDerivAt (volt q) (speedAt q u) u :=
    h.dV mem hu
  have span : Icc (t-r) (t+r) ⊆ Icc (0:ℝ) 19 :=
    fun u hu => ⟨(last u hu).2.2.1.le,(last u hu).2.2.2.le⟩
  obtain ⟨s,hs,_,zero,up,unique⟩ := HHHit.root (v := volt q) (w := speedAt q)
    (l := t-r) (r := t+r) (s := t) (ε := r/2)
    (fun u hu => der u (span hu)) hm (fun u hu => (last u hu).1.le)
    (half_pos hr).le (by linarith) (by linarith) rem.le
  have bounds := (last s (Ioo_subset_Icc_self hs)).2
  refine ⟨s,⟨bounds.2.1,zero,up,?_⟩,bounds.2.2,bounds.1⟩
  intro u hu us eq
  have vu : volt q u = 0 := eq
  rcases le_or_gt u d with ud|ud
  · have mono := strictly_up (v := volt q) (w := speedAt q) (l := 0) (r := u)
      (fun _ h' => der _ ⟨h'.1,h'.2.trans (us.trans bounds.2.2).le⟩)
      (half_pos up0) (fun v hv => (first v ⟨by linarith [hv.1],by linarith [hv.2]⟩).le)
    have init : volt q 0 = 0 := congrArg Prod.fst (h.start _ mem)
    exact ((mono ⟨le_rfl,hu.le⟩ ⟨hu.le,le_rfl⟩ hu).ne (init.trans vu.symm)).elim
  rcases le_or_gt u (t-r) with ul|ul
  · exact (mid u ⟨ud.le,ul⟩).resolve_left (fun ne => ne vu)
  · exact (us.ne (unique u ⟨ul.le,(us.trans hs.2).le⟩ vu)).elim

/-- A strict test uses the same units as Bounds.contains. -/
def strictBounds (e : Bounds) (y : Y) (t : ℝ) : Prop :=
  e.al < 1000000000000 * y.1 ∧ 1000000000000 * y.1 < e.ah ∧
  e.bl < (28 * y.2.1 - 20) * 100000000 ∧ (28 * y.2.1 - 20) * 100000000 < e.bh ∧
  e.cl < 1000000 * y.2.2 ∧ 1000000 * y.2.2 < e.ch ∧
  e.tl < 1000000000000 * t ∧ 1000000000000 * t < e.th

private theorem target_open (e : Bounds) :
    IsOpen {p : Y × ℝ | strictBounds e p.1 p.2} := by
  unfold strictBounds
  repeat' first | apply IsOpen.and | apply isOpen_lt | fun_prop

theorem strictBounds.contains {e : Bounds} {y : Y} (h : strictBounds e y t) :
    e.contains y t := by
  obtain ⟨a,b,c,d,f,g,i,j⟩ := h
  exact ⟨a.le,b.le,c.le,d.le,f.le,g.le,i.le,j.le⟩

theorem First.strict_persist {e : Bounds} (f : First J (observed J) x t) (hj : Wide J)
    (hx : x ∈ HH.unionBox D) (ht : t < 19) (inside : strictBounds e (G (observed J) (x,t)) t) :
    ∀ᶠ q : ℝ × Y in 𝓝 (J,x), Wide q.1 → q.2 ∈ HH.unionBox D →
      ∃ s, First q.1 (observed q.1) q.2 s ∧ s < 19 ∧
        strictBounds e (G (observed q.1) (q.2,s)) s :=
  f.persist hj hx ht (target_open e) inside

/-- A single compact collection of initial points admits a common drive neighborhood. -/
theorem target_persist {S : Set Y} (hj : Wide J) (op : IsOpen O) (comp : IsCompact S)
    (inc : S ⊆ HH.unionBox D)
    (tests : ∀ x ∈ S, ∃ t, First J (observed J) x t ∧ t < 19 ∧ (G (observed J) (x,t),t) ∈ O) :
    ∀ᶠ I in 𝓝 J, Wide I → ∀ x ∈ S, ∃ t, First I (observed I) x t ∧
      t < 19 ∧ (G (observed I) (x,t),t) ∈ O := by
  have ev : ∀ᶠ I in 𝓝 J, ∀ x ∈ S, Wide I → x ∈ HH.unionBox D →
      ∃ t, First I (observed I) x t ∧ t < 19 ∧ (G (observed I) (x,t),t) ∈ O := by
    apply comp.eventually_forall_of_forall_eventually
    intro x hx
    obtain ⟨t,hit,ht,inside⟩ := tests x hx
    exact hit.persist hj (inc hx) ht op inside
  exact ev.mono (fun _ ok wide x hx => ok x hx wide (inc hx))

def StrictHits (J : ℝ) (i : Bool) : Tree → Prop
  | .leaf r e => ∀ p ∈ cube, r.has p → ∃ t, First J (observed J) (strip i p) t ∧ t < 19 ∧
      strictBounds e (G (observed J) (strip i p,t)) t
  | .xcut _ a b => StrictHits J i a ∧ StrictHits J i b
  | .scut _ a b => StrictHits J i a ∧ StrictHits J i b

def StrictTests (J : ℝ) (d : Tables) := ∀ i k, StrictHits J i (d i k)

theorem StrictHits.hits {i : Bool} {tree : Tree} (h : StrictHits J i tree) :
    Hits J (observed J) i tree := by
  induction tree with
  | leaf r e =>
    intro p hp mem
    obtain ⟨t,hit,_,bound⟩ := h p hp mem
    exact ⟨t,hit,bound.contains⟩
  | xcut _ _ _ ia ib | scut _ _ _ ia ib =>
    exact ⟨ia h.1,ib h.2⟩

theorem StrictHits.persist {i : Bool} {tree : Tree} (h : StrictHits J i tree) (hj : Wide J) :
    ∀ᶠ I in 𝓝 J, Wide I → StrictHits I i tree := by
  induction tree with
  | leaf r e =>
    have C : IsCompact cube := isCompact_Icc.prod (isCompact_Icc.prod isCompact_Icc)
    have cls : IsClosed {p | r.has p} := by
      unfold Rect.has
      repeat' first | apply IsClosed.and | apply isClosed_le | fun_prop
    let S := strip i '' (cube ∩ {p | r.has p})
    have sub : S ⊆ HH.unionBox D := by
      rintro _ ⟨p,⟨hp,_⟩,rfl⟩
      exact HH.boxSub i ⟨p,hp,rfl⟩
    have ev := target_persist hj (target_open e)
      ((C.inter_right cls).image (strip_cont i)) sub (by
        rintro _ ⟨p,⟨hp,mem⟩,rfl⟩
        exact h p hp mem)
    exact ev.mono (fun _ h' wide p hp mem => h' wide _ ⟨p,⟨hp,mem⟩,rfl⟩)
  | xcut _ _ _ ia ib | scut _ _ _ ia ib =>
    filter_upwards [ia h.1,ib h.2] with _ a b
    exact fun wide => ⟨a wide,b wide⟩

theorem StrictTests.persist {d : Tables} (h : StrictTests J d) (hj : Wide J) :
    ∀ᶠ I in 𝓝 J, Wide I → StrictTests I d := by
  filter_upwards [(h false .body).persist hj,(h false .low).persist hj,
    (h false .high).persist hj,(h true .body).persist hj,(h true .low).persist hj,
    (h true .high).persist hj] with _ a b c d' e f
  intro wide i k
  cases i <;> cases k
  · exact a wide
  · exact b wide
  · exact c wide
  · exact d' wide
  · exact e wide
  · exact f wide

theorem StrictTests.hits {d : Tables} (h : StrictTests J d) :
    HitTests J (observed J) d := fun i k => (h i k).hits

end HHHit
#print axioms HHHit.First.persist
#print axioms HHHit.StrictTests.persist

````

### `formal/Sharp.lean`

````lean
<!-- R6 formal/Sharp.lean 1957 2b1ee5c67a729e7375c5af951f62dd77cae3e408e611907f6e40f516e7f8d80f -->
import Margin

/-!
# Exact maximal common outward padding of the 217-row certificate

The original validity test supplies the ordering of each pair of endpoints.
The remaining tests only get easier when nonnegative padding is reduced.
The result is about the finite table in its stated integer units.
-/
namespace HHHit
open HHTiles

variable {m n : Int} {i : Bool} {k : Part}

private theorem shrink_bounds {e : Bounds} (hm : 0 ≤ m) (le : m ≤ n)
    (old : e.pass i k = true) (large : (expandBounds n e).pass i k = true) :
    (expandBounds m e).pass i k = true := by
  cases i <;> cases k <;>
    simp only [Bounds.pass, Bool.and_eq_true, Bool.false_eq_true, ↓reduceIte,
      decide_eq_true_eq, and_true] at old large ⊢ <;>
    simp only [expandBounds] at large ⊢ <;> omega

private theorem shrink_tree {r : Rect} {tree : Tree} (hm : 0 ≤ m) (le : m ≤ n)
    (old : tree.check i k r = true) (large : (expandTree n tree).check i k r = true) :
    (expandTree m tree).check i k r = true := by
  induction tree generalizing r with
  | leaf box e =>
    simp only [expandTree,Tree.check,Bool.and_eq_true] at old large ⊢
    exact ⟨old.1,shrink_bounds hm le old.2 large.2⟩
  | xcut _ _ _ a b | scut _ _ _ a b =>
    simp only [expandTree,Tree.check,Bool.and_eq_true] at old large ⊢
    exact ⟨⟨old.1.1,a old.1.2 large.1.2⟩,b old.2 large.2⟩

theorem shrink_padding {d : Tables} (hm : 0 ≤ m) (le : m ≤ n)
    (old : Checked d) (large : Checked (expand n d)) : Checked (expand m d) :=
  fun i k => shrink_tree hm le (old i k) (large i k)

end HHHit

namespace HHReplay
open HHHit HHTiles

theorem padding_iff {n : Int} (hn : 0 ≤ n) : Checked (expand n tables) ↔ n ≤ 464724 := by
  constructor
  · intro large
    by_contra! bad
    exact next_fails (shrink_padding (by decide) (by omega) tables_ok large)
  · exact fun small => shrink_padding hn small tables_ok padded_ok

end HHReplay
#print axioms HHReplay.padding_iff

````

### `formal/ShortData.lean`

````lean
<!-- R6 formal/ShortData.lean 35959 e833977e6c2ce83f4a6c5f86e1eb5da8a665cbca0f698c32bb3089a6d793c173 -->
import Walk

/-!
# Untrusted dyadic test vector for an upward-to-upward flight

These integers represent a trial tube and an outward-rounded endpoint
for each advance. The integrator used to construct the guesses is not
trusted. The checks below recompute the field, time arithmetic, strict
tube inclusion, crossing tests and transfers from scratch in Lean.
-/
namespace HHBox.ShortFlight

def step : Int := 2^60

def initial : B := ⟨⟨5312662293228350865408,5312662293228350865408⟩,⟨11805847487697378,11805984926650850⟩,⟨421918174137146015744,421918175236657643520⟩,⟨1168785704235359272960,1168785704785115086848⟩⟩

def terminal : B := ⟨⟨5312509246125686915072,5313093212746361602048⟩,⟨19813853224776114176,22152634050290515968⟩,⟨422349374279386202112,422403918912712998912⟩,⟨1162987310246501023744,1163639023988159152128⟩⟩

def checkOne (b : B) (l : Leg) : Bool :=
  decide (l.dt = step) && l.check drives 0 b

def check : B → List Leg → Bool
  | b, [] =>
    let v := vel drives terminal
    velOK terminal && b.stepOK (8 * step) terminal v &&
      decide (b.u.hi < cut ∧ cut < (b.move (8 * step) v).u.lo ∧ 0 < v.u.lo)
  | b, l :: ls => checkOne b l && check l.next ls

set_option maxHeartbeats 4000000
set_option maxRecDepth 6000
def a0 : Leg :=
    ⟨step,⟨⟨5312662293227170168832,5312664599818338828288⟩,⟨11805846307105758,360987016359354560⟩,⟨421918174135965450240,421925061659090223104⟩,⟨1168703681625715113984,1168785704786295652352⟩⟩,
      ⟨⟨5312663867409023631360,5312664599817182248960⟩,⟨359821268832407808,360987015210821504⟩,⟨421925059251975290880,421925061657934561280⟩,⟨1168703681626869334016,1168703692470454059008⟩⟩⟩
def a1 : Leg :=
    ⟨step,⟨⟨5312663867407842934784,5312666178676258242560⟩,⟨359821267651816192,709006404990443520⟩,⟨421925059250794725376,421931946786395521024⟩,⟨1168621669284322213888,1168703692471634624512⟩⟩,
      ⟨⟨5312664711400707325952,5312666178675101663232⟩,⟨706675035204929920,709006403889137536⟩,⟨421931943072823574528,421931946785247330304⟩,⟨1168621669285460705280,1168621690422908026880⟩⟩⟩
def a2 : Leg :=
    ⟨step,⟨⟨5312664711399526629376,5312667035239526170624⟩,⟨706675034024338304,1055868015538739712⟩,⟨421931943071643009024,421938830617746276352⟩,⟨1168539667213450477568,1168621690424088592384⟩⟩,
      ⟨⟨5312664828319165841408,5312667035238370639872⟩,⟨1052370997045251072,1055868014529778816⟩,⟨421938825597683630080,421938830616612569088⟩,⟨1168539667214558167040,1168539698645952626688⟩⟩⟩
def a3 : Leg :=
    ⟨step,⟨⟨5312664223538980323328,5312667177709228523520⟩,⟨1052370995864659456,1401575699060512512⟩,⟨421938825596503064576,421945713151228051456⟩,⟨1168457675416378671104,1168539698647133192192⟩⟩,
      ⟨⟨5312664223539678674944,5312667177708082429952⟩,⟨1396912979989870080,1401575697913833216⟩,⟨421945706822693289984,421945713150072717312⟩,⟨1168457675417532104704,1168457717146986217472⟩⟩⟩
def a4 : Leg :=
    ⟨step,⟨⟨5312662904161195524096,5312667177709263126528⟩,⟨1396912978809278464,1746133304375623680⟩,⟨421945706821512724480,421952594386590564352⟩,⟨1168375693892866801664,1168457717148166782976⟩⟩,
      ⟨⟨5312662904162352103424,5312666616049573036032⟩,⟨1740304806531154176,1746133303218643968⟩,⟨421952586745533235200,421952594385433591808⟩,⟨1168375693894023774208,1168375745930143465472⟩⟩⟩
def a5 : Leg :=
    ⟨step,⟨⟨5312660879824142729216,5312666616050753732608⟩,⟨1740304805350562560,2089544659724896768⟩,⟨421952586744352669696,421959474322365874176⟩,⟨1168293722645250310144,1168375745931324030976⟩⟩,
      ⟨⟨5312660879825299308544,5312665362270863228928⟩,⟨2082550288778657536,2089544658567917056⟩,⟨421959465364274806784,421959474321208901632⟩,⟨1168293722646407282688,1168293784998732759040⟩⟩⟩
def a6 : Leg :=
    ⟨step,⟨⟨5312658162408406122496,5312665362272043925504⟩,⟨2082550287598065920,2431813577863328768⟩,⟨421959465363094241280,421966352956667396096⟩,⟨1168211761676749504512,1168293784999913324544⟩⟩,
      ⟨⟨5312658162409562701824,5312663430477373243392⟩,⟨2423653226259495424,2431813576706349056⟩,⟨421966342677026373632,421966352955510423552⟩,⟨1168211761677906477056,1168211834355984105472⟩⟩⟩
def a7 : Leg :=
    ⟨step,⟨⟨5312654765868369051648,5312663430478553939968⟩,⟨2423653225078903808,2772943859043081728⟩,⟨421966342675845808128,421973230287650684928⟩,⟨1168129810990495301632,1168211834357164670976⟩⟩,
      ⟨⟨5312654765869525630976,5312660836826140901376⟩,⟨2763617406003950080,2772943857886102016⟩,⟨421973218681939689472,421973230286493712384⟩,⟨1168129810991652274176,1168129894005035630592⟩⟩⟩
def a8 : Leg :=
    ⟨step,⟨⟨5312650706186289545216,5312660836827321597952⟩,⟨2763617404823358464,3112939291109291520⟩,⟨421973218680759123968,421980106313521627136⟩,⟨1168047870589512450048,1168129894006216196096⟩⟩,
      ⟨⟨5312650706187446124544,5312657599480696143872⟩,⟨3102446602630271488,3112939289952311808⟩,⟨421980093377216184320,421980106312364654592⟩,⟨1168047870590669422592,1168047963948920078336⟩⟩⟩
def a9 : Leg :=
    ⟨step,⟨⟨5312646001327490465792,5312657599481876840448⟩,⟨3102446601449679872,3451803649584815616⟩,⟨421980093376035618816,421986981032542470144⟩,⟨1167965940476706291712,1168047963950100643840⟩⟩,
      ⟨⟨5312646001328647045120,5312653738566586728448⟩,⟨3440144578428707328,3451803648427835904⟩,⟨421986966761112993792,421986981031385497600⟩,⟨1167965940477863264256,1167966044190552489984⟩⟩⟩
def a10 : Leg :=
    ⟨step,⟨⟨5312640671196198731776,5312653738567767425024⟩,⟨3440144577248115712,3789540697754210304⟩,⟨421986966759932428288,421993854443037786112⟩,⟨1167884020654850048000,1167966044191733055488⟩⟩,
      ⟨⟨5312640671197355311104,5312649276127552995328⟩,⟨3776715083444773888,3789540696597230592⟩,⟨421993838831949053952,421993854441880813568⟩,⟨1167884020656007020544,1167884134732717096960⟩⟩⟩
def a11 : Leg :=
    ⟨step,⟨⟨5312634737592024170496,5312649276128733691904⟩,⟨3776715082264182272,4126154186746946048⟩,⟨421993838830768488448,422000726543400566784⟩,⟨1167802111126572498944,1167884134733897662464⟩⟩,
      ⟨⟨5312634737593180749824,5312644236082331779072⟩,⟨4112161855561754112,4126154185589966336⟩,⟨422000709588110802944,422000726542243594240⟩,⟨1167802111127729471488,1167802235578055131136⟩⟩⟩
def a12 : Leg :=
    ⟨step,⟨⟨5312628224167066468352,5312644236083512475648⟩,⟨4112161854381162496,4461647855619855872⟩,⟨422000709586930237440,422007597332097859584⟩,⟨1167720211894345531392,1167802235579235696640⟩⟩,
      ⟨⟨5312628224168223047680,5312638644182090514432⟩,⟨4446488620582436352,4461647854462876160⟩,⟨422007579028057948160,422007597330940887040⟩,⟨1167720211895502503936,1167720346729053028352⟩⟩⟩
def a13 : Leg :=
    ⟨step,⟨⟨5312621156383650217984,5312638644183271211008⟩,⟨4446488619401844736,4796025431438817280⟩,⟨422007579026877382656,422014466807676469248⟩,⟨1167638322960472604672,1167720346730233593856⟩⟩,
      ⟨⟨5312621156384806797312,5312632527968484196352⟩,⟨4779699092310083584,4796025430281836544⟩,⟨422014447150329036800,422014466806519496704⟩,⟨1167638322961629577216,1167638468188030369792⟩⟩⟩
def a14 : Leg :=
    ⟨step,⟨⟨5312613561472677576704,5312632527969664892928⟩,⟨4779699091129491456,5129290629359671296⟩,⟨422014447149148471296,422021334968768331776⟩,⟨1167556444327076560896,1167638468189210935296⟩⟩,
      ⟨⟨5312613561473834156032,5312625916732323659776⟩,⟨5111796972628638720,5129290628202690560⟩,⟨422021313953546764288,422021334967611359232⟩,⟨1167556444328233533440,1167556599957128609792⟩⟩⟩
def a15 : Leg :=
    ⟨step,⟨⟨5312605468392584904704,5312625916733504356352⟩,⟨5111796971448046592,5461447152708377600⟩,⟨422021313952366198784,422028201814096019456⟩,⟨1167474575996089008128,1167556599958309175296⟩⟩,
      ⟨⟨5312605468393741484032,5312618841472847839232⟩,⟨5442785951582170112,5461447151551396864⟩,⟨422028179436423544832,422028201812939046912⟩,⟨1167474575997245980672,1167474742038299672576⟩⟩⟩
def a16 : Leg :=
    ⟨step,⟨⟨5312596907788905480192,5312618841474028535808⟩,⟨5442785950401577984,5792498693060406272⟩,⟨422028179435242979328,422035067342477983744⟩,⟨1167392717969238654976,1167474742039480238080⟩⟩,
      ⟨⟨5312596907790062059520,5312611334857595813888⟩,⟨5772669707453547520,5792498691903425536⟩,⟨422035043597766361088,422035067341321011200⟩,⟨1167392717970395627520,1167392894433295204352⟩⟩⟩
def a17 : Leg :=
    ⟨step,⟨⟨5312587911954421514240,5312611334858776510464⟩,⟨5772669706272955392,6122448930319365120⟩,⟨422035043596585795584,422041931552833732608⟩,⟨1167310870248040693760,1167392894434475769856⟩⟩,
      ⟨⟨5312587911955578093568,5312603431182868152320⟩,⟨6101451906842362880,6122448929162384384⟩,⟨422041906436482138112,422041931551676760064⟩,⟨1167310870249197666304,1167311057143655694336⟩⟩⟩
def a18 : Leg :=
    ⟨step,⟨⟨5312578514789910708224,5312603431184048848896⟩,⟨6101451905661770752,6451301532794868736⟩,⟨422041906435301572608,422048794444188549120⟩,⟨1167229032833786183680,1167311057144836259840⟩⟩,
      ⟨⟨5312578514791067287552,5312595166334771265536⟩,⟨6429136204742086656,6451301531637888000⟩,⟨422048767951582461952,422048794443031576576⟩,⟨1167229032834943156224,1167229230170700382208⟩⟩⟩
def a19 : Leg :=
    ⟨step,⟨⟨5312568751765464285184,5312595166335951962112⟩,⟨6429136203561494528,6779060157279648768⟩,⟨422048767950401896448,422055656015678799872⟩,⟨1167147205727532089344,1167229230171880947712⟩⟩,
      ⟨⟨5312568751766620864512,5312586577750840573952⟩,⟨6755726244616466432,6779060156122668032⟩,⟨422055628142188429312,422055656014521827328⟩,⟨1167147205728689061888,1167147413515516772352⟩⟩⟩
def a20 : Leg :=
    ⟨step,⟨⟨5312558659882382786560,5312586577752021270528⟩,⟨6755726243435874304,7105728449125902336⟩,⟨422055628141007863808,422062516266556325888⟩,⟨1167065388930090663936,1167147413516697337856⟩⟩,
      ⟨⟨5312558659883539365888,5312577704382230953984⟩,⟨7081225658475166720,7105728447968921600⟩,⟨422062487007535497216,422062516265399353344⟩,⟨1167065388931247636480,1167065607178950803456⟩⟩⟩
def a21 : Leg :=
    ⟨step,⟨⟨5312548277635634954240,5312577704383411650560⟩,⟨7081225657294574592,7431310042320889856⟩,⟨422062487006354931712,422069375196193226752⟩,⟨1166983582442020143104,1167065607180131368960⟩⟩,
      ⟨⟨5312548277636791533568,5312568586656467124224⟩,⟨7405638066948657152,7431310041163909120⟩,⟨422069344546977939456,422069375195036254208⟩,⟨1166983582443177115648,1166983811161597280256⟩⟩⟩
def a22 : Leg :=
    ⟨step,⟨⟨5312537644976874455040,5312568586657647820800⟩,⟨7405638065768065024,7755808559561772032⟩,⟨422069344545797373952,422076232804086513664⟩,⟨1166901786263614914560,1166983811162777845760⟩⟩,
      ⟨⟨5312537644978031034368,5312559266440753971200⟩,⟨7728967079362340864,7755808558404791296⟩,⟨422076200759993237504,422076232802929541120⟩,⟨1166901786264771887104,1166902025463790436352⟩⟩⟩
def a23 : Leg :=
    ⟨step,⟨⟨5312526803278014447616,5312559266441934667776⟩,⟨7728967078181748736,8079227612329699328⟩,⟨422076200758812672000,422083089089862303744⟩,⟨1166820000394896474112,1166902025464971001856⟩⟩,
      ⟨⟨5312526803279171026944,5312549787005832134656⟩,⟨8051216293809937408,8079227611172718592⟩,⟨422083055646186602496,422083089088705331200⟩,⟨1166820000396053446656,1166820250085594759168⟩⟩⟩
def a24 : Leg :=
    ⟨step,⟨⟨5312515795295337971712,5312549787007012831232⟩,⟨8051216292629345280,8401570800963149824⟩,⟨422083055645006036992,422089944053280210944⟩,⟨1166738224835603988480,1166820250086775324672⟩⟩,
      ⟨⟨5312515795296494551040,5312540192990376755200⟩,⟨8372389297226110976,8401570799806169088⟩,⟨422089909205295038464,422089944052123238400⟩,⟨1166738224836760961024,1166738485026795814912⟩⟩⟩
def a25 : Leg :=
    ⟨step,⟨⟨5312504665134153596928,5312540192991557451776⟩,⟨8372389296045518848,8722841714730517504⟩,⟨422089909204114472960,422096797694237540352⟩,⟨1166656459585185775616,1166738485027976380416⟩⟩,
      ⟨⟨5312504665135310176256,5312530530365928898560⟩,⟨8692489665458356224,8722841713573536768⟩,⟨422096761437191733248,422096797693080567808⟩,⟨1166656459586342748160,1166656730286891991040⟩⟩⟩
def a26 : Leg :=
    ⟨step,⟨⟨5312493458213979553792,5312530530367109595136⟩,⟨8692489664277764096,9043043931901958144⟩,⟨422096761436011167744,422103650012773482496⟩,⟨1166574704642790653952,1166656730288072556544⟩⟩,
      ⟨⟨5312493458215136133120,5312520846402359656448⟩,⟨9011520963338136576,9043043930744977408⟩,⟨422103612341889728512,422103650011616509952⟩,⟨1166574704643947626496,1166574985865085714432⟩⟩⟩
def a27 : Leg :=
    ⟨step,⟨⟨5312482221234252152832,5312520846403540353024⟩,⟨9011520962157544448,9362181019820488704⟩,⟨422103612340709163008,422110501009072848896⟩,⟨1166492960007259553792,1166574985866266279936⟩⟩,
      ⟨⟨5312482221235408732160,5312511189633850146816⟩,⟨9329486744751278080,9362181018663507968⟩,⟨422110461919546179584,422110501007915876352⟩,⟨1166492960008416526336,1166493251760275193856⟩⟩⟩
def a28 : Leg :=
    ⟨step,⟨⟨5312471002140557443072,5312511189635030843392⟩,⟨9329486743570685952,9680256534972350464⟩,⟨422110461918365614080,422117350683470200832⟩,⟨1166411225677117128704,1166493251761455759360⟩⟩,
      ⟨⟨5312471002141714022400,5312501609825393704960⟩,⟨9646390552707631104,9680256533815369728⟩,⟨422117310170465894400,422117350682313228288⟩,⟨1166411225678274101248,1166411527971046424576⟩⟩⟩
def a29 : Leg :=
    ⟨step,⟨⟨5312459850091369332736,5312501609826574401536⟩,⟨9646390551527038976,9997274023056625664⟩,⟨422117310169285328896,422124199036453322752⟩,⟨1166329501650564153344,1166411527972226990080⟩⟩,
      ⟨⟨5312459850092525912064,5312492157939804536832⟩,⟨9962235919409987584,9997274021899644928⟩,⟨422124157095105265664,422124199035296350208⟩,⟨1166329501651721125888,1166329814495665455104⟩⟩⟩
def a30 : Leg :=
    ⟨step,⟨⟨5312448815425297317888,5312492157940985233408⟩,⟨9962235918229395456,10313237019054133248⟩,⟨422124157093924700160,422131046068667154432⟩,⟨1166247787925469790208,1166329814496846020608⟩⟩,
      ⟨⟨5312448815426453897216,5312482886105225494528⟩,⟨10277026366322272256,10313237017897152512⟩,⟨422131002694075678720,422131046067510181888⟩,⟨1166247787926626762752,1166248111332070785024⟩⟩⟩
def a31 : Leg :=
    ⟨step,⟨⟨5312437949628832284672,5312482886106406191104⟩,⟨10277026365141680128,10628149047295582208⟩,⟨422131002692895113216,422137891780917198848⟩,⟨1166166084499363856384,1166248111333251350528⟩⟩,
      ⟨⟨5312437949629988864000,5312473847583139168256⟩,⟨10590765404236994560,10628149046138601472⟩,⟨422137846968147116032,422137891779760226304⟩,⟨1166166084500520828928,1166166418477865893888⟩⟩⟩
def a32 : Leg :=
    ⟨step,⟨⟨5312427305304587239424,5312473847584319864832⟩,⟨10590765403056402432,10942013621528999936⟩,⟨422137846966966550528,422144736174173061120⟩,⟨1166084391369429745664,1166166418479046459392⟩⟩,
      ⟨⟨5312427305305743818752,5312465096736864468992⟩,⟨10903456533341982720,10942013620372019200⟩,⟨422144689918251630592,422144736173016088576⟩,⟨1166084391370586718208,1166084735930312163328⟩⟩⟩
def a33 : Leg :=
    ⟨step,⟨⟨5312416936140023529472,5312465096738045165568⟩,⟨10903456532161390592,11254834244986435584⟩,⟨422144689917071065088,422151579249571725312⟩,⟨1166002708532497219584,1166084735931492728832⟩⟩,
      ⟨⟨5312416936141180108800,5312456689000539750400⟩,⟨11215103243286386688,11254834243829454848⟩,⟨422151531545486491648,422151579248414752768⟩,⟨1166002708533654192128,1166003063686321930240⟩⟩⟩
def a34 : Leg :=
    ⟨step,⟨⟨5312406896876658360320,5312456689001720446976⟩,⟨11215103242105794560,11566614410449938432⟩,⟨422151531544305926144,422158421008420962304⟩,⟨1165921035985035853824,1166003063687502495744⟩⟩,
      ⟨⟨5312406896877814939648,5312448680848586178560⟩,⟨11525709013245962240,11566614409292957696⟩,⟨422158371851117592576,422158421007263989760⟩,⟨1165921035986192826368,1165921401742451539968⟩⟩⟩
def a35 : Leg :=
    ⟨step,⟨⟨5312397243279750463488,5312448680849766875136⟩,⟨11525709012065370112,11877357600316823552⟩,⟨422158371849937027072,422165261452202278912⟩,⟨1165839373723147829248,1165921401743632105472⟩⟩,
      ⟨⟨5312397243280907042816,5312441129765638766592⟩,⟨11835277311987640320,11877357599159842816⟩,⟨422165210836582334464,422165261451045306368⟩,⟨1165839373724304801792,1165839750094895054848⟩⟩⟩
def a36 : Leg :=
    ⟨step,⟨⟨5312388032108454477824,5312441129766819463168⟩,⟨11835277310807048192,12187067286664216576⟩,⟨422165210835401768960,422172100582574194688⟩,⟨1165757721742561902592,1165839750096075620352⟩⟩,
      ⟨⟨5312388032109611057152,5312434094216948219904⟩,⟨12143811597933379584,12187067285507235840⟩,⟨422172048503492902912,422172100581417222144⟩,⟨1165757721743718875136,1165758108739477569536⟩⟩⟩
def a37 : Leg :=
    ⟨step,⟨⟨5312379321086434607104,5312434094218128916480⟩,⟨12143811596752787456,12495746931312896000⟩,⟨422172048502312337408,422178938401375191040⟩,⟨1165676080038626852864,1165758108740658135040⟩⟩,
      ⟨⟨5312379321087591186432,5312427633619243106304⟩,⟨12451315319223310336,12495746930155915264⟩,⟨422178884853639020544,422178938400218218496⟩,⟨1165676080039783825408,1165676477671649443840⟩⟩⟩
def a38 : Leg :=
    ⟨step,⟨⟨5312371168872942796800,5312427633620423802880⟩,⟨12451315318042718208,12803399985890410496⟩,⟨422178884852458455040,422185774910626594816⟩,⟨1165594448606305714176,1165676477672830009344⟩⟩,
      ⟨⟨5312371168874099376128,5312421808312047108096⟩,⟨12757791913778176000,12803399984733429760⟩,⟨422185719888990896128,422185774909469622272⟩,⟨1165594448607462686720,1165594856886480011264⟩⟩⟩
def a39 : Leg :=
    ⟨step,⟨⟨5312363635034343604224,5312421808313227804672⟩,⟨12757791912597583872,13110029891893516288⟩,⟨422185719887810330624,422192610112535265280⟩,⟨1165512827440169484288,1165594856887660576768⟩⟩,
      ⟨⟨5312363635035500183552,5312416679529445064704⟩,⟨13063244809361059840,13110029890736535552⟩,⟨422192553611701977088,422192610111378292736⟩,⟨1165512827441326456832,1165513246378651811840⟩⟩⟩
def a40 : Leg :=
    ⟨step,⟨⟨5312356780016091004928,5312416679530625761280⟩,⟨13063244808180467712,13415640080749889536⟩,⟨422192553610521411584,422199444009496543232⟩,⟨1165431216534391619584,1165513246379832377344⟩⟩,
      ⟨⟨5312356780017247584256,5312412309372292562944⟩,⟨13367677423638431744,13415640079592908800⟩,⟨422199386024111505408,422199444008339570688⟩,⟨1165431216535548592128,1165431646142454956032⟩⟩⟩
def a41 : Leg :=
    ⟨step,⟨⟨5312350665115140358144,5312412309373473259520⟩,⟨13367677422457839616,13720233973879166976⟩,⟨422199386022930939904,422206276604096675840⟩,⟨1165349615882742661120,1165431646143635521536⟩⟩,
      ⟨⟨5312350665116296937472,5312408760780865929216⟩,⟨13671093164240482304,13720233972722186240⟩,⟨422206217128747270144,422206276602939703296⟩,⟨1165349615883899633664,1165350056171782012928⟩⟩⟩
def a42 : Leg :=
    ⟨step,⟨⟨5312345352452800774144,5312408760782046625792⟩,⟨13671093163059890176,14023814982753271808⟩,⟨422206217127566704640,422213107899115503616⟩,⟨1165268025478584598528,1165350056172962578432⟩⟩,
      ⟨⟨5312345352453957353472,5312406097507944235008⟩,⟨13973495428820779008,14023814981596291072⟩,⟨422213046928327966720,422213107897958531072⟩,⟨1165268025479741571072,1165268476460122374144⟩⟩⟩
def a43 : Leg :=
    ⟨step,⟨⟨5312340904948015300608,5312406097509124931584⟩,⟨13973495427640186880,14326386508956073984⟩,⟨422213046927147401216,422219937897528819712⟩,⟨1165186445314865889280,1165268476461302939648⟩⟩,
      ⟨⟨5312340904949171879936,5312404384092317024256⟩,⟨14274887605115234304,14326386507799093248⟩,⟨422219875425765687296,422219937896371847168⟩,⟨1165186445316022861824,1165186907000557273088⟩⟩⟩
def a44 : Leg :=
    ⟨step,⟨⟨5312337386291067879424,5312404384093497720832⟩,⟨14274887603934642176,14627951944242343936⟩,⟨422219875424585121792,422226766602510860288⟩,⟨1165104875384116215808,1165186907001737838592⟩⟩,
      ⟨⟨5312337386292224458752,5312403685832719859712⟩,⟨14575273071000381440,14627951943085363200⟩,⟨422226702624168280064,422226766601353887744⟩,⟨1165104875385273188352,1165105347785755066368⟩⟩⟩
def a45 : Leg :=
    ⟨step,⟨⟨5312334860585724280832,5312404068763336441856⟩,⟨14575273069819789312,14928514678764535808⟩,⟨422226702622987714560,422233594018615197696⟩,⟨1165023315675953102848,1165105347786935631872⟩⟩,
      ⟨⟨5312334860586207674368,5312404068762518552576⟩,⟨14874655194516613120,14928514677621039104⟩,⟨422233528526840332288,422233594017460125696⟩,⟨1165023315677105881088,1165023798807968743424⟩⟩⟩
def a46 : Leg :=
    ⟨step,⟨⟨5312333392320949911552,5312405599625977790464⟩,⟨14874655193336020992,15228078101237659648⟩,⟨422233528525659766784,422240420151783981056⟩,⟨1164941766177062387712,1165023798809149308928⟩⟩,
      ⟨⟨5312333392322104393728,5312405599624822259712⟩,⟨15173037333890250752,15228078100080709632⟩,⟨422240353137284087808,422240420150627008512⟩,⟨1164941766178219360256,1164942260059033960448⟩⟩⟩
def a47 : Leg :=
    ⟨step,⟨⟨5312333047290387234816,5312408345848196366336⟩,⟨15173037332709658624,15526645575768823808⟩,⟨422240353136103522304,422247245006002192384⟩,⟨1164860226878263918592,1164942260060214525952⟩⟩,
      ⟨⟨5312333047291541716992,5312408345847040835584⟩,⟨15470422837652725760,15526645574611879936⟩,⟨422247176459203772416,422247245004845219840⟩,⟨1164860226879420891136,1164860731530360258560⟩⟩⟩
def a48 : Leg :=
    ⟨step,⟨⟨5312333047290361020416,5312412376250920730624⟩,⟨15470422836472133632,15824220456956561408⟩,⟨422247176458023206912,422254068585473900544⟩,⟨1164778697769914990592,1164860731531540824064⟩⟩,
      ⟨⟨5312333891955203244032,5312412376250061946880⟩,⟨15766815026514493440,15824220455799586816⟩,⟨422253998493903618048,422254068584316928000⟩,⟨1164778697771071963136,1164779213218424422400⟩⟩⟩
def a49 : Leg :=
    ⟨step,⟨⟨5312333891954022547456,5312417759916184305664⟩,⟨15766815025333901312,16120806089931272192⟩,⟨422253998492723052544,422260890894613938176⟩,⟨1164697178841928564736,1164779213219604987904⟩⟩,
      ⟨⟨5312335993418803052544,5312417759915348590592⟩,⟨16062217220832157696,16120806088774303744⟩,⟨422260819244227362816,422260890893456965632⟩,⟨1164697178843085537280,1164697705116452913152⟩⟩⟩
def a50 : Leg :=
    ⟨step,⟨⟨5312335993417622355968,5312424566238421712896⟩,⟨16062217219651565568,16416405810386196480⟩,⟨422260819243046797312,422267711938050457600⟩,⟨1164615670083768156160,1164697705117633478656⟩⟩,
      ⟨⟨5312339419409555652608,5312424566237609066496⟩,⟨16356632738824605696,16416405809229232128⟩,⟨422267638714288439296,422267711936893485056⟩,⟨1164615670084925128704,1164616207214991769600⟩⟩⟩
def a51 : Leg :=
    ⟨step,⟨⟨5312339419408374956032,5312432865201845436416⟩,⟨16356632737644013568,16711022944606482432⟩,⟨422267638713107873792,422274531720626634752⟩,⟨1164534171484443901952,1164616207216172335104⟩⟩,
      ⟨⟨5312344238252775964672,5312432865201056907264⟩,⟨16650064889213245440,16711022943449522176⟩,⟨422274456908408094720,422274531719469662208⟩,⟨1164534171485600874496,1164534719504148594688⟩⟩⟩
def a52 : Leg :=
    ⟨step,⟨⟨5312344238251595268096,5312442727357285924864⟩,⟨16650064888032653312,17004660809522540544⟩,⟨422274456907227529216,422281350247402176512⟩,⟨1164452683032509284352,1164534719505329160192⟩⟩,
      ⟨⟨5312350518848811696128,5312442727356523610112⟩,⟨16942516971275343872,17004660808365588480⟩,⟨422281273831117225984,422281350246245203968⟩,⟨1164452683033666256896,1164453241973588623360⟩⟩⟩
def a53 : Leg :=
    ⟨step,⟨⟨5312350518847630999552,5312454223799676567552⟩,⟨16942516970094751744,17297322712762720256⟩,⟨422281273829936660480,422288167523655090176⟩,⟨1164371204716057460736,1164453241974769188864⟩⟩,
      ⟨⟨5312358330650355302400,5312454223798941515776⟩,⟨17233992274896715776,17297322711605774336⟩,⟨422288089487158083584,422288167522498117632⟩,⟨1164371204717214433280,1164371774612531445760⟩⟩⟩
def a54 : Leg :=
    ⟨step,⟨⟨5312358330649174605824,5312467426145911963648⟩,⟨17233992273716123648,17589011952705331200⟩,⟨422288089485977518080,422294983554883190784⟩,⟨1164289736522718248960,1164371774613712011264⟩⟩,
      ⟨⟨5312367743640133435392,5312467426145206272000⟩,⟨17524494080623771648,17589011951548393472⟩,⟨422294903881485975552,422294983553726218240⟩,⟨1164289736523875221504,1164290317409747337216⟩⟩⟩
def a55 : Leg :=
    ⟨step,⟨⟨5312367743638952738816,5312482406513078435840⟩,⟨17524494079443179520,17879731818530056192⟩,⟨422294903880305410048,422301798346805673984⟩,⟨1164208278439654850560,1164290317410927902720⟩⟩,
      ⟨⟨5312378828308961296384,5312482406512402104320⟩,⟨17814025659714938880,17879731817373126656⟩,⟨422301717019270709248,422301798345648701440⟩,⟨1164208278440811823104,1164208870353553981440⟩⟩⟩
def a56 : Leg :=
    ⟨step,⟨⟨5312378828307780599808,5312499237497038962688⟩,⟨17814025658534346752,18169485590268727296⟩,⟨422301717018090143744,422308611905364492288⟩,⟨1164126830453560836096,1164208870354734546944⟩⟩,
      ⟨⟨5312391655634166087680,5312499237496393039872⟩,⟨18102590274191448064,18169485589111808000⟩,⟨422308528905898360832,422308611904207519744⟩,⟨1164126830454717808640,1164127433431813324800⟩⟩⟩
def a57 : Leg :=
    ⟨step,⟨⟨5312391655632985391104,5312517992151388258304⟩,⟨18102590273010855936,18458276538855481344⟩,⟨422308528904717795328,422315424236725600256⟩,⟨1164045392550657392640,1164127433432993890304⟩⟩,
      ⟨⟨5312406297058364882944,5312517992150775889920⟩,⟨18390191176887498752,18458276537698574336⟩,⟨422315339546972520448,422315424235568627712⟩,⟨1164045392551814365184,1164046006631928430592⟩⟩⟩
def a58 : Leg :=
    ⟨step,⟨⟨5312406297057184186368,5312538743966758076416⟩,⟨18390191175706906624,18746107926176296960⟩,⟨422315339545791954944,422322235347280527360⟩,⟨1163963964716690571264,1164046006633108996096⟩⟩,
      ⟨⟨5312422824468604256256,5312538743966178213888⟩,⟨18676831611499802624,18746107925019402240⟩,⟨422322148948315734016,422322235346123554816⟩,⟨1163963964717847543808,1163964589940840726528⟩⟩⟩
def a59 : Leg :=
    ⟨step,⟨⟨5312422824467423559680,5312561566850461204480⟩,⟨18676831610319212544,19032983005117923328⟩,⟨422322148947135168512,422329045243647426560⟩,⟨1163882546936928665600,1163964589942021292032⟩⟩,
      ⟨⟨5312441310175846989824,5312561566849916993536⟩,⟨18962514812636512256,19032983003961040896⟩,⟨422328957115970879488,422329045242490454016⟩,⟨1163882546938085638144,1163883183345027121152⟩⟩⟩
def a60 : Leg :=
    ⟨step,⟨⟨5312441310174666293248,5312586535106501410816⟩,⟨18962514811455922176,19318905019616198656⟩,⟨422328957114790313984,422335853932672319488⟩,⟨1163801139196159852544,1163883183346207686656⟩⟩,
      ⟨⟨5312461826894805860352,5312586535105993900032⟩,⟨19247244005865541632,19318905018459328512⟩,⟨422335764056202346496,422335853931515346944⟩,⟨1163801139197316825088,1163801786830497382400⟩⟩⟩
def a61 : Leg :=
    ⟨step,⟨⟨5312461826893625163776,5312613723415906353152⟩,⟨19247244004684951552,19603877204703768576⟩,⟨422335764055021780992,422342661421430145024⟩,⟨1163719741478689832960,1163801786831677947904⟩⟩,
      ⟨⟨5312484447724119261184,5312613723415437639680⟩,⟨19531022407762276352,19603877203546914816⟩,⟨422342569775497281536,422342661420273172480⟩,⟨1163719741479846674432,1163720400382791778304⟩⟩⟩
def a62 : Leg :=
    ⟨step,⟨⟨5312484447722938564608,5312643206817405468672⟩,⟨19531022406581686272,19887902786557218816⟩,⟨422342569774316716032,422349467717225873408⟩,⟨1163638353768339210240,1163720400383972343808⟩⟩,
      ⟨⟨5312509246126867611648,5312643206816975552512⟩,⟨19813853225956704256,19887902785400381440⟩,⟨422349374280566767616,422349467716068900864⟩,⟨1163638353769496182784,1163639023986978586624⟩⟩⟩
def history : List Leg := [a0,a1,a2,a3,a4,a5,a6,a7,a8,a9,a10,a11,a12,a13,a14,a15,a16,a17,a18,a19,a20,a21,a22,a23,a24,a25,a26,a27,a28,a29,a30,a31,a32,a33,a34,a35,a36,a37,a38,a39,a40,a41,a42,a43,a44,a45,a46,a47,a48,a49,a50,a51,a52,a53,a54,a55,a56,a57,a58,a59,a60,a61,a62]

theorem count : history.length = 63 := by decide +kernel
private theorem append {b : B} {l : Leg} {ls : List Leg}
    (h : checkOne b l = true) (k : check l.next ls = true) : check b (l :: ls) = true := by
  simp only [check,h,k,Bool.and_self]

private theorem ok0 : checkOne initial a0 = true := by decide +kernel
private theorem ok1 : checkOne a0.next a1 = true := by decide +kernel
private theorem ok2 : checkOne a1.next a2 = true := by decide +kernel
private theorem ok3 : checkOne a2.next a3 = true := by decide +kernel
private theorem ok4 : checkOne a3.next a4 = true := by decide +kernel
private theorem ok5 : checkOne a4.next a5 = true := by decide +kernel
private theorem ok6 : checkOne a5.next a6 = true := by decide +kernel
private theorem ok7 : checkOne a6.next a7 = true := by decide +kernel
private theorem ok8 : checkOne a7.next a8 = true := by decide +kernel
private theorem ok9 : checkOne a8.next a9 = true := by decide +kernel
private theorem ok10 : checkOne a9.next a10 = true := by decide +kernel
private theorem ok11 : checkOne a10.next a11 = true := by decide +kernel
private theorem ok12 : checkOne a11.next a12 = true := by decide +kernel
private theorem ok13 : checkOne a12.next a13 = true := by decide +kernel
private theorem ok14 : checkOne a13.next a14 = true := by decide +kernel
private theorem ok15 : checkOne a14.next a15 = true := by decide +kernel
private theorem ok16 : checkOne a15.next a16 = true := by decide +kernel
private theorem ok17 : checkOne a16.next a17 = true := by decide +kernel
private theorem ok18 : checkOne a17.next a18 = true := by decide +kernel
private theorem ok19 : checkOne a18.next a19 = true := by decide +kernel
private theorem ok20 : checkOne a19.next a20 = true := by decide +kernel
private theorem ok21 : checkOne a20.next a21 = true := by decide +kernel
private theorem ok22 : checkOne a21.next a22 = true := by decide +kernel
private theorem ok23 : checkOne a22.next a23 = true := by decide +kernel
private theorem ok24 : checkOne a23.next a24 = true := by decide +kernel
private theorem ok25 : checkOne a24.next a25 = true := by decide +kernel
private theorem ok26 : checkOne a25.next a26 = true := by decide +kernel
private theorem ok27 : checkOne a26.next a27 = true := by decide +kernel
private theorem ok28 : checkOne a27.next a28 = true := by decide +kernel
private theorem ok29 : checkOne a28.next a29 = true := by decide +kernel
private theorem ok30 : checkOne a29.next a30 = true := by decide +kernel
private theorem ok31 : checkOne a30.next a31 = true := by decide +kernel
private theorem ok32 : checkOne a31.next a32 = true := by decide +kernel
private theorem ok33 : checkOne a32.next a33 = true := by decide +kernel
private theorem ok34 : checkOne a33.next a34 = true := by decide +kernel
private theorem ok35 : checkOne a34.next a35 = true := by decide +kernel
private theorem ok36 : checkOne a35.next a36 = true := by decide +kernel
private theorem ok37 : checkOne a36.next a37 = true := by decide +kernel
private theorem ok38 : checkOne a37.next a38 = true := by decide +kernel
private theorem ok39 : checkOne a38.next a39 = true := by decide +kernel
private theorem ok40 : checkOne a39.next a40 = true := by decide +kernel
private theorem ok41 : checkOne a40.next a41 = true := by decide +kernel
private theorem ok42 : checkOne a41.next a42 = true := by decide +kernel
private theorem ok43 : checkOne a42.next a43 = true := by decide +kernel
private theorem ok44 : checkOne a43.next a44 = true := by decide +kernel
private theorem ok45 : checkOne a44.next a45 = true := by decide +kernel
private theorem ok46 : checkOne a45.next a46 = true := by decide +kernel
private theorem ok47 : checkOne a46.next a47 = true := by decide +kernel
private theorem ok48 : checkOne a47.next a48 = true := by decide +kernel
private theorem ok49 : checkOne a48.next a49 = true := by decide +kernel
private theorem ok50 : checkOne a49.next a50 = true := by decide +kernel
private theorem ok51 : checkOne a50.next a51 = true := by decide +kernel
private theorem ok52 : checkOne a51.next a52 = true := by decide +kernel
private theorem ok53 : checkOne a52.next a53 = true := by decide +kernel
private theorem ok54 : checkOne a53.next a54 = true := by decide +kernel
private theorem ok55 : checkOne a54.next a55 = true := by decide +kernel
private theorem ok56 : checkOne a55.next a56 = true := by decide +kernel
private theorem ok57 : checkOne a56.next a57 = true := by decide +kernel
private theorem ok58 : checkOne a57.next a58 = true := by decide +kernel
private theorem ok59 : checkOne a58.next a59 = true := by decide +kernel
private theorem ok60 : checkOne a59.next a60 = true := by decide +kernel
private theorem ok61 : checkOne a60.next a61 = true := by decide +kernel
private theorem ok62 : checkOne a61.next a62 = true := by decide +kernel
private theorem ok63 : check a62.next [] = true := by decide +kernel
theorem checked : check initial history = true := by
  exact (append ok0 (append ok1 (append ok2 (append ok3 (append ok4 (append ok5 (append ok6 (append ok7 (append ok8 (append ok9 (append ok10 (append ok11 (append ok12 (append ok13 (append ok14 (append ok15 (append ok16 (append ok17 (append ok18 (append ok19 (append ok20 (append ok21 (append ok22 (append ok23 (append ok24 (append ok25 (append ok26 (append ok27 (append ok28 (append ok29 (append ok30 (append ok31 (append ok32 (append ok33 (append ok34 (append ok35 (append ok36 (append ok37 (append ok38 (append ok39 (append ok40 (append ok41 (append ok42 (append ok43 (append ok44 (append ok45 (append ok46 (append ok47 (append ok48 (append ok49 (append ok50 (append ok51 (append ok52 (append ok53 (append ok54 (append ok55 (append ok56 (append ok57 (append ok58 (append ok59 (append ok60 (append ok61 (append ok62 ok63)))))))))))))))))))))))))))))))))))))))))))))))))))))))))))))))
end HHBox.ShortFlight
#print axioms HHBox.ShortFlight.checked

````

### `formal/ShortFlight.lean`

````lean
<!-- R6 formal/ShortFlight.lean 10393 af005385f31f6014f10957752ccbb132e3d600b3e64c469cce8f1129fd542f75 -->
import ShortData

/-!
# A complete short flight under the physical HH equations

This test uses a gate box outside the two proposed horseshoe regions.
It gives a full first upward return with one intermediate downward
contact. It does not give a periodic orbit or any entropy lower bound.
-/
noncomputable section
namespace HHBox.ShortFlight
open HHHit HHSection Set Filter
open scoped Topology

def vol (x : ℝ → State) (t : ℝ) := (x t).1 - 9/2
def speed (J : ℝ) (x : ℝ → State) (t : ℝ) := (field J (x t)).1

variable {J : ℝ} {x : ℝ → State} {b : B} {a : ℝ}

def Solves (J : ℝ) (x : ℝ → State) : Prop :=
  ∀ t, 0 ≤ t → HasDerivAt x (field J (x t)) t

theorem Solves.dv (sol : Solves J x) (t : ℝ) (ht : 0 ≤ t) :
    HasDerivAt (vol x) (speed J x t) t := by
  have der : HasDerivAt (fun s => (x s).1) (field J (x t)).1 t := by
    simpa using (sol t ht).hasFDerivAt.fst.hasDerivAt
  exact der.sub_const (9/2)

theorem jump {l : Leg} (sol : Solves J x) (hj : band J)
    (h : Chain (vol x) (speed J x) a) (hb : b.Holds (x a)) (ok : checkOne b l = true) :
    Chain (vol x) (speed J x) (a + val step) ∧ l.next.Holds (x (a + val step)) := by
  simp only [checkOne,Leg.check,Bool.and_eq_true,decide_eq_true_eq] at ok
  obtain ⟨eq,⟨⟨⟨valid,_⟩,ok⟩,inc⟩⟩ := ok
  rw [← eq]
  simp only [B.slabOK,Bool.and_eq_true,decide_eq_true_eq] at ok
  obtain ⟨all,fin⟩ := B.tube (f := x) (g := fun t => field J (x t))
    ok.1 hb (fun t ht => sol t (h.nonneg.trans ht.1))
    (fun _ _ => vel_sound hj.holds valid _)
  refine ⟨.step h (le_add_of_nonneg_right (B.dt_pos ok.1).le) ?_, B.enlarge fin inc⟩
  rcases ok.2 with above | below | fall | ⟨rise,side⟩
  · left
    intro u hu
    exact sub_pos.mpr (val_cut.symm.trans_lt ((val_lt.mpr above).trans_le (all u hu).1.1.1))
  · right; left
    intro u hu
    exact sub_neg.mpr ((all u hu).1.1.2.trans_lt ((val_lt.mpr below).trans_eq val_cut))
  · right; right; left
    intro u hu
    exact (all u hu).2.1.2.trans_lt ((val_lt.mpr fall).trans_eq val_zero)
  · right; right; right
    refine ⟨_, val_pos.mpr rise, fun u hu => (all u hu).2.1.1, ?_⟩
    rcases side with left | right
    · exact Or.inl (sub_nonneg.mpr (val_cut.symm.trans_le ((val_le.mpr left).trans hb.1.1)))
    · exact Or.inr (sub_neg.mpr (fin.1.2.trans_lt ((val_lt.mpr right).trans_eq val_cut)))

theorem walk {ls : List Leg} (sol : Solves J x) (hj : band J)
    (h : Chain (vol x) (speed J x) a) (hb : b.Holds (x a)) (ok : check b ls = true) :
    let u := a + ls.length * val step
    Chain (vol x) (speed J x) u ∧ ∃ c : B, c.Holds (x u) ∧ check c [] = true := by
  induction ls generalizing a b with
  | nil => simp only [List.length_nil,Nat.cast_zero,zero_mul,add_zero]; exact ⟨h,b,hb,ok⟩
  | cons l ls ih =>
    rw [check,Bool.and_eq_true] at ok
    obtain ⟨past,next⟩ := jump sol hj h hb ok.1
    have e := ih past next ok.2
    have eq : a + (l :: ls).length * val step =
        a + val step + ls.length * val step := by
      rw [List.length_cons,Nat.cast_succ]
      ring
    simpa only [eq] using e


theorem last (sol : Solves J x) (hj : band J)
    (h : Chain (vol x) (speed J x) a) (hb : b.Holds (x a)) (ok : check b [] = true) :
    vol x a < 0 ∧ ∃ r ∈ Ioo a (a + val (8*step)), vol x r = 0 ∧ 0 < speed J x r ∧
       ∀ t ∈ Ioo 0 r, vol x t = 0 → speed J x t < 0 := by
  simp only [check,Bool.and_eq_true,decide_eq_true_eq] at ok
  obtain ⟨⟨valid,safe⟩,below,above,up⟩ := ok
  obtain ⟨all,fin⟩ := B.tube (f := x) (g := fun t => field J (x t))
    safe hb (fun t ht => sol t (h.nonneg.trans ht.1)) (fun _ _ => vel_sound hj.holds valid _)
  let u := a + val (8*step)
  have neg : vol x a < 0 := sub_neg.mpr (hb.1.2.trans_lt ((val_lt.mpr below).trans_eq val_cut))
  have pos : 0 < vol x u := sub_pos.mpr (val_cut.symm.trans_lt
    ((val_lt.mpr above).trans_le fin.1.1))
  have dv (s : ℝ) (hs : s ∈ Icc a u) := sol.dv s (h.nonneg.trans hs.1)
  have slope (s : ℝ) (hs : s ∈ Icc a u) :
      val (vel drives terminal).u.lo ≤ speed J x s := (all s hs).2.1.1
  have mono := strictly_up (v := vol x) (w := speed J x)
    dv (val_pos.mpr up) slope
  have cont : ContinuousOn (vol x) (Icc a u) :=
    fun s hs => (dv s hs).continuousAt.continuousWithinAt
  obtain ⟨r,hr,hit⟩ := intermediate_value_Icc (le_add_of_nonneg_right (B.dt_pos safe).le)
    cont (show (0:ℝ) ∈ Icc (vol x a) (vol x u) from ⟨neg.le,pos.le⟩)
  change vol x r = 0 at hit
  have after := hr.1.lt_of_ne (fun e => neg.ne (e.symm ▸ hit))
  have before := hr.2.lt_of_ne (fun e => pos.ne' ((congrArg (vol x) e).symm.trans hit))
  refine ⟨neg,r,⟨after,before⟩,hit,(val_pos.mpr up).trans_le (slope r hr),?_⟩
  intro t ht z
  rcases le_or_gt t a with ta|at'
  · exact h.down (fun s hs => sol.dv s hs.1) ⟨ht.1,ta⟩ z
  · exact (ht.2.ne (mono.injOn ⟨at'.le,ht.2.le.trans hr.2⟩ hr (z.trans hit.symm))).elim

/-- Two descending zeros would force a negative-to-positive rebound. -/
theorem no_two {v w : ℝ → ℝ} {p q r : ℝ}
    (cv : Continuous v)
    (down : ∀ t ∈ Ioo 0 r, v t = 0 → HasDerivAt v (w t) t ∧ w t < 0)
    (hp : p ∈ Ioo 0 r) (hq : q ∈ Ioo 0 r)
    (zp : v p = 0) (zq : v q = 0) (pq : p < q) : False := by
  obtain ⟨dp,np⟩ := down p hp zp
  obtain ⟨dq,nq⟩ := down q hq zq
  have sr := (hasDerivAt_iff_tendsto_slope_left_right.mp dp).2.eventually (gt_mem_nhds np)
  have right : ∀ᶠ u in 𝓝[>] p, u ∈ Ioo p q := Ioo_mem_nhdsGT pq
  obtain ⟨a,ha,na⟩ := (right.and sr).exists
  rw [slope_def_field,zp,sub_zero] at na
  have va := ((div_neg_iff.mp na).resolve_left (fun h => (sub_pos.mpr ha.1).not_gt h.2)).1
  have sl := (hasDerivAt_iff_tendsto_slope_left_right.mp dq).1.eventually (gt_mem_nhds nq)
  have left : ∀ᶠ u in 𝓝[<] q, u ∈ Ioo a q := Ioo_mem_nhdsLT ha.2
  obtain ⟨b,hb,nb⟩ := (left.and sl).exists
  rw [slope_def_field,zq,sub_zero] at nb
  have vb := ((div_neg_iff.mp nb).resolve_right (fun h => (sub_neg.mpr hb.2).not_gt h.2)).1
  exact vb.not_ge (no_rebound cv (fun t t0 tr => down t ⟨t0,tr⟩)
    a b (hp.1.trans ha.1) hb.1 (hb.2.trans hq.2) va)

theorem descent {r : ℝ} (cv : Continuous (vol x)) (sol : Solves J x)
    (start : vol x 0 = 0) (up : 0 < speed J x 0)
    (positive : 0 < a) (before : a < r) (neg : vol x a < 0)
    (down : ∀ t ∈ Ioo 0 r, vol x t = 0 → speed J x t < 0) :
    ∃! t, t ∈ Ioo 0 r ∧ vol x t = 0 := by
  have sr := (hasDerivAt_iff_tendsto_slope_left_right.mp (sol.dv 0 le_rfl)).2.eventually
    (lt_mem_nhds up)
  have right : ∀ᶠ u in 𝓝[>] (0:ℝ), u ∈ Ioo 0 a := Ioo_mem_nhdsGT positive
  obtain ⟨p,hp,pos⟩ := (right.and sr).exists
  rw [slope_def_field,start,sub_zero] at pos
  have vp := ((div_pos_iff.mp pos).resolve_right (fun h => (sub_pos.mpr hp.1).not_gt h.2)).1
  obtain ⟨d,hd,zd⟩ := intermediate_value_Icc' hp.2.le cv.continuousOn
    (show (0:ℝ) ∈ Icc (vol x a) (vol x p) from ⟨neg.le,vp.le⟩)
  change vol x d = 0 at zd
  have middle : d ∈ Ioo 0 r := ⟨hp.1.trans_le hd.1,hd.2.trans_lt before⟩
  refine ⟨d,⟨middle,zd⟩,?_⟩
  rintro y ⟨hy,zy⟩
  have flip := fun t ht z => And.intro (sol.dv t (show t ∈ Ioo 0 r from ht).1.le) (down t ht z)
  rcases lt_trichotomy y d with l | e | g
  · exact (no_two cv flip hy middle zy zd l).elim
  · exact e
  · exact (no_two cv flip middle hy zd zy g).elim


theorem start_bounds : initial.u.lo = cut ∧ initial.u.hi = cut ∧
    (0 < initial.m.lo ∧ initial.m.hi < S) ∧
    (0 < initial.n.lo ∧ initial.n.hi < S) ∧
    (0 < initial.h.lo ∧ initial.h.hi < S) ∧
    velOK initial = true ∧ 0 < (vel drives initial).u.lo := by decide +kernel

theorem safe {z : State} (hz : initial.Holds z) : Safe z ∧ z.1 = 9/2 := by
  obtain ⟨l,r,m,n,h,_⟩ := start_bounds
  have gates {i : I} {y : ℝ} (hi : i.Holds y) (p : 0 < i.lo ∧ i.hi < S) :
      0 < y ∧ y < 1 := ⟨(val_pos.mpr p.1).trans_le hi.1,
      hi.2.trans_lt ((val_lt.mpr p.2).trans_eq val_one)⟩
  have eq : z.1 = 9/2 := by
    have v := hz.1
    simp only [I.Holds,l,r,val_cut] at v
    exact le_antisymm v.2 v.1
  exact ⟨⟨by rw [eq]; norm_num,gates hz.2.1 m,gates hz.2.2.1 n,gates hz.2.2.2 h⟩,eq⟩

def sample : State := (9/2, 1/100000, 357378595/1000000000, 99/100)

theorem populated : initial.Holds sample := by
  norm_num [initial,sample,B.Holds,I.Holds,val,S]

/-- The physical HH solution starts on the section with positive speed.
It has exactly one intervening contact, strictly descending. Its next
ascending contact occurs between 63/1024 and 71/1024 milliseconds. -/
theorem returns {J : ℝ} (hj : band J) {z : State} (hz : initial.Holds z) :
    z.1 = 9/2 ∧ 0 < (field J z).1 ∧
    ∃ r ∈ Ioo (63/1024:ℝ) (71/1024),
      (flow J (z,r)).1 = 9/2 ∧ 0 < (field J (flow J (z,r))).1 ∧
      (∀ t ∈ Ioo 0 r, (flow J (z,t)).1 = 9/2 → (field J (flow J (z,t))).1 < 0) ∧
      (∃! t, t ∈ Ioo 0 r ∧ (flow J (z,t)).1 = 9/2) := by
  let x := fun s => flow J (z,s)
  have sol := flow_complete hj.wide
  obtain ⟨hs,level⟩ := safe hz
  have ode : Solves J x := sol.solves z hs
  have init : initial.Holds (x 0) := by simpa only [x,sol.start] using hz
  have up : 0 < (field J z).1 := by
    obtain ⟨_,_,_,_,_,ok,s⟩ := start_bounds
    exact (val_pos.mpr s).trans_le (vel_sound hj.holds ok _ hz).1.1
  have initialUp : 0 < speed J x 0 := by simpa only [speed,x,sol.start] using up
  have dep : vol x 0 = 0 := by simp only [vol,x,sol.start,level,sub_self]
  have cv : Continuous (vol x) :=
    (sol.joint.comp (continuous_const.prodMk continuous_id)).fst.sub continuous_const
  have verified := walk ode hj Chain.start init checked
  have eq : 0 + (history.length:ℝ) * val step = 63/1024 := by
    rw [count]
    norm_num [step,val,S]
  simp only [eq] at verified
  obtain ⟨past,c,box,test⟩ := verified
  obtain ⟨neg,r,hr,zr,rise,earlier⟩ := last ode hj past box test
  have endtime : (63/1024:ℝ) + val (8*step) = 71/1024 := by norm_num [val,step,S]
  rw [endtime] at hr
  have unique := descent cv ode dep initialUp (by norm_num : (0:ℝ) < 63/1024) hr.1 neg earlier
  refine ⟨level,up,r,hr,sub_eq_zero.mp zr,rise,?_,?_⟩
  · intro t ht e
    exact earlier t ht (sub_eq_zero.mpr e)
  · simpa only [vol,sub_eq_zero,x] using unique

end HHBox.ShortFlight
#print axioms HHBox.ShortFlight.populated
#print axioms HHBox.ShortFlight.returns

````

### `formal/ShortMap.lean`

````lean
<!-- R6 formal/ShortMap.lean 7972 4ce7485bc42cf4af4f4fa57b55fade56d300cc052876cd640faef1941dc1c990 -->
import ShortFlight

/-!
# A jointly continuous first upward return time and map

Both the initial gates and the applied current can vary. On this test
domain the entire last time window has a uniform lower speed bound,
so a voltage residual directly bounds the error in the return time.
-/
noncomputable section
namespace HHBox.ShortFlight
open Set HHHit Filter
open scoped Topology

abbrev Source := {p : Aug // band p.1 ∧ initial.Holds p.2}

def point : Source := ⟨(78575827403 / 10^10,sample),by norm_num [band],populated⟩

def path (p : Source) (t : ℝ) := family (p.val,t)

def tau (p : Source) := (returns p.property.1 p.property.2).2.2.choose

def landing (p : Source) := path p (tau p)

theorem first (p : Source) :
    tau p ∈ Ioo (63/1024:ℝ) (71/1024) ∧ (landing p).1 = 9/2 ∧
    0 < (field p.val.1 (landing p)).1 ∧
    (∀ t ∈ Ioo 0 (tau p), (path p t).1 = 9/2 → (field p.val.1 (path p t)).1 < 0) ∧
    (∃! t, t ∈ Ioo 0 (tau p) ∧ (path p t).1 = 9/2) :=
  (returns p.property.1 p.property.2).2.2.choose_spec

theorem path_solves (p : Source) : Solves p.val.1 (path p) :=
  (flow_complete p.property.1.wide).solves _ (safe p.property.2).1

theorem window (p : Source) (t : ℝ) (ht : t ∈ Icc (63/1024:ℝ) (71/1024)) :
    terminal.Holds (path p t) ∧ 1/55 ≤ speed p.val.1 (path p) t := by
  have init : initial.Holds (path p 0) := by
    change initial.Holds (flow p.val.1 (p.val.2,0))
    rw [(flow_complete p.property.1.wide).start]
    exact p.property.2
  have verified := walk (path_solves p) p.property.1 Chain.start init checked
  have eq : 0 + (history.length:ℝ) * val step = 63/1024 := by
    rw [count]
    norm_num [step,val,S]
  simp only [eq] at verified
  obtain ⟨past,c,box,test⟩ := verified
  simp only [check,Bool.and_eq_true,decide_eq_true_eq] at test
  obtain ⟨⟨valid,ok⟩,_⟩ := test
  obtain ⟨all,_⟩ := B.tube (f := path p) (g := fun s => field p.val.1 (path p s))
    ok box (fun s hs => path_solves p s (past.nonneg.trans hs.1))
    (fun _ _ => vel_sound p.property.1.holds valid _)
  rw [show (63/1024:ℝ) + val (8*step) = 71/1024 by norm_num [val,step,S]] at all
  refine ⟨(all t ht).1, LE.le.trans ?_ (all t ht).2.1.1⟩
  have lo : (vel drives terminal).u.lo = 22106662792300379722 := by decide +kernel
  rw [lo]
  norm_num [val,S]

theorem residual (p : Source) {t : ℝ} (ht : t ∈ Icc (63/1024:ℝ) (71/1024)) :
    |tau p - t| ≤ 55 * |vol (path p) t| := by
  have htau := Ioo_subset_Icc_self (first p).1
  have zero : vol (path p) (tau p) = 0 := sub_eq_zero.mpr (first p).2.1
  have bound {a b : ℝ} := slope_lb (a := a) (b := b) (v := vol (path p)) (w := speed p.val.1 (path p))
    (l := 63/1024) (r := 71/1024) (m := 1/55)
    (fun s hs => (path_solves p).dv s ((by norm_num : (0:ℝ) ≤ 63/1024).trans hs.1))
    (fun s hs => (window p s hs).2)
  rcases le_total (tau p) t with le|le
  · rw [abs_of_nonpos (sub_nonpos.mpr le)]
    linarith [bound htau.1 ht.2 le, le_abs_self (vol (path p) t)]
  · rw [abs_of_nonneg (sub_nonneg.mpr le)]
    linarith [bound ht.1 htau.2 le, neg_le_abs (vol (path p) t)]

theorem tau_cont : Continuous tau := by
  apply continuous_iff_continuousAt.mpr
  intro p
  have cont : Continuous (fun q : Source => 55 * |vol (path q) (tau p)|) :=
    continuous_const.mul ((family_cont.comp
      (continuous_subtype_val.prodMk continuous_const)).fst.sub continuous_const).abs
  have zero : 55 * |vol (path p) (tau p)| = 0 := by
    rw [show vol (path p) (tau p) = 0 from sub_eq_zero.mpr (first p).2.1, abs_zero, mul_zero]
  have lim := cont.tendsto p
  rw [zero] at lim
  exact tendsto_iff_dist_tendsto_zero.mpr
    (tendsto_of_tendsto_of_tendsto_of_le_of_le tendsto_const_nhds lim (fun _ => dist_nonneg)
      (fun q => by simpa only [Real.dist_eq] using residual q (Ioo_subset_Icc_self (first p).1)))

theorem landing_cont : Continuous landing :=
  family_cont.comp (continuous_subtype_val.prodMk tau_cont)

theorem gates (p : Source) :
    (landing p).2.1 ∈ Ioo (16/1000:ℝ) (19/1000) ∧
    (landing p).2.2.1 ∈ Ioo (35774/100000:ℝ) (35780/100000) ∧
    (landing p).2.2.2 ∈ Ioo (985/1000:ℝ) (986/1000) := by
  have h : terminal.Holds (landing p) :=
    (window p _ (Ioo_subset_Icc_self (first p).1)).1
  have sub {i : I} {x a b : ℝ} (hx : i.Holds x)
      (lo : a < val i.lo) (hi : val i.hi < b) : x ∈ Ioo a b :=
    ⟨lo.trans_le hx.1,hx.2.trans_lt hi⟩
  exact ⟨sub h.2.1 (by norm_num [terminal,val,S]) (by norm_num [terminal,val,S]),
    sub h.2.2.1 (by norm_num [terminal,val,S]) (by norm_num [terminal,val,S]),
    sub h.2.2.2 (by norm_num [terminal,val,S]) (by norm_num [terminal,val,S])⟩

/-- This first-return image is disjoint from the test domain. -/
theorem outside (p : Source) : ¬ initial.Holds (landing p) := by
  intro h
  have bound : val initial.m.hi < 16/1000 := by norm_num [initial,val,S]
  exact (gates p).1.1.not_ge (h.2.1.2.trans bound.le)

/-- Half-width 2^-11 in the voltage coordinate. -/
def narrow : I := ⟨cut - 2 ^ 59, cut + 2 ^ 59⟩

theorem narrow_tests :
    history.all (fun l => l.tube.u.subset narrow) = true ∧ terminal.u.subset narrow = true := by
  decide +kernel

theorem narrow_walk {ls : List Leg} {b : B} {a J : ℝ} {x : ℝ → State}
    (sol : Solves J x) (hj : band J)
    (h : Chain (vol x) (speed J x) a) (hb : b.Holds (x a))
    (ok : check b ls = true) (small : ls.all (fun l => l.tube.u.subset narrow) = true)
    (t : ℝ) (ht : t ∈ Icc a (a + ls.length * val step)) :
    narrow.Holds (x t).1 := by
  induction ls generalizing a b with
  | nil =>
    simp only [List.length_nil,Nat.cast_zero,zero_mul,add_zero,mem_Icc] at ht
    rw [le_antisymm ht.2 ht.1]
    simp only [check,Bool.and_eq_true,decide_eq_true_eq] at ok
    obtain ⟨⟨valid,safe⟩,_⟩ := ok
    obtain ⟨all,_⟩ := B.tube (f := x) (g := fun u => field J (x u))
      safe hb (fun u hu => sol u (h.nonneg.trans hu.1))
      (fun _ _ => vel_sound hj.holds valid _)
    exact I.enlarge (all a ⟨le_rfl,le_add_of_nonneg_right (B.dt_pos safe).le⟩).1.1 narrow_tests.2
  | cons l ls ih =>
    rw [check,Bool.and_eq_true] at ok
    rw [List.all_cons,Bool.and_eq_true] at small
    rcases le_total t (a + val step) with before|after
    · have valid := ok.1
      simp only [checkOne,Leg.check,B.slabOK,Bool.and_eq_true,decide_eq_true_eq] at valid
      obtain ⟨eq,⟨⟨⟨speedOK,_⟩,safe,_⟩,_⟩⟩ := valid
      obtain ⟨all,_⟩ := B.tube (f := x) (g := fun u => field J (x u))
        safe hb (fun u hu => sol u (h.nonneg.trans hu.1))
        (fun _ _ => vel_sound hj.holds speedOK _)
      rw [eq] at all
      exact I.enlarge (all t ⟨ht.1,before⟩).1.1 small.1
    · obtain ⟨past,next⟩ := jump sol hj h hb ok.1
      refine ih past next ok.2 small.2 ⟨after,?_⟩
      have e := ht.2
      rw [List.length_cons,Nat.cast_succ] at e
      linarith

/-- The whole certified flight stays extremely close to the section. -/
theorem excursion (p : Source) {t : ℝ} (ht : t ∈ Icc 0 (tau p)) :
    |(path p t).1 - 9/2| ≤ 1/2048 := by
  have control : narrow.Holds (path p t).1 := by
    rcases le_total t (63/1024) with le|ge
    · have init : initial.Holds (path p 0) := by
        change initial.Holds (flow p.val.1 (p.val.2,0))
        rw [(flow_complete p.property.1.wide).start]
        exact p.property.2
      apply narrow_walk (path_solves p) p.property.1 Chain.start init checked narrow_tests.1
      rw [count,show 0 + ((63:ℕ):ℝ) * val step = 63/1024 by norm_num [step,val,S]]
      exact ⟨ht.1,le⟩
    · exact I.enlarge (window p t ⟨ge,ht.2.trans (first p).1.2.le⟩).1.1 narrow_tests.2
  norm_num [narrow,cut,I.Holds,val,S] at control
  rw [abs_le]
  constructor <;> linarith

end HHBox.ShortFlight
#print axioms HHBox.ShortFlight.first
#print axioms HHBox.ShortFlight.tau_cont
#print axioms HHBox.ShortFlight.landing_cont
#print axioms HHBox.ShortFlight.gates
#print axioms HHBox.ShortFlight.outside
#print axioms HHBox.ShortFlight.excursion

````

### `formal/SpeedPrefix.lean`

````lean
<!-- R6 formal/SpeedPrefix.lean 4247 64774cdf07322190fd0db570f6509a5bfb64f2181b3897bd8f34830d142e8fbf -->
import Departure

/-! Further quantitative slopes on certified prefixes. -/
noncomputable section
namespace HHMoving
open Set HHLink HHHit HHSection
variable {J t : ℝ} {X : Obs} {x : Y} {a b : Frame} {w : ℕ}

def rises (p : ℕ) (a b : Frame) : Bool :=
  decide (0 < vDiff 1 0 p jL (max a.r.u b.r.u) (min a.l.m b.l.m)
    (max a.r.n b.r.n) (min a.l.h b.l.h) ∧ max a.r.u b.r.u ≤ 115*S)

theorem rise_at {p : ℕ} (hj : Wide J) (sol : Evolves J X) (hx : x ∈ HH.unionBox D)
    (hw : (0:ℝ) < w) (ht : 0 ≤ t) (stop : t+1/(w:ℝ) ≤ 19)
    (init : within a X x t) (ok : check w a b = true) (test : rises p a b = true) :
    ∀ s ∈ Icc 0 (1/(w:ℝ)), value p ≤ W J X (x,t+s) := by
  obtain ⟨test,lim⟩ := of_decide_eq_true test
  intro s hs
  have bounds := local_bounds hj sol hx hw ht stop init ok s hs
  have ru := segment hw hs a.r.u b.r.u
  have lm := segment hw hs a.l.m b.l.m
  have rn := segment hw hs a.r.n b.r.n
  have lh := segment hw hs a.l.h b.l.h
  have lu := segment hw hs a.l.u b.l.u
  have ln := segment hw hs a.l.n b.l.n
  have v := lower_voltage (z := pack (orbit X x (t+s))) test hj
    ((bounds 0).2.le.trans ru.2) (lm.1.trans (bounds 1).1.le)
    ((bounds 2).2.le.trans rn.2) (lh.1.trans (bounds 3).1.le)
    ((vpos _).trans (lu.1.trans (bounds 0).1.le)) ((vpos _).trans (ln.1.trans (bounds 2).1.le)) lim
  rw [voltage_eq] at v
  have e : value p ≤ volt J (pack (orbit X x (t+s)) 0) (pack (orbit X x (t+s)) 1)
      (pack (orbit X x (t+s)) 2) (pack (orbit X x (t+s)) 3) := by
    simpa only [value,Nat.cast_one,Nat.cast_zero,zero_div,sub_zero,one_mul] using v.le
  exact e

def slopes (p : ℕ) (a : Frame) : List Frame → ℕ → Bool
  | _,0 => true
  | [],_+1 => false
  | b::bs,k+1 => rises p a b && slopes p b bs k

theorem prefix_sound {p k : ℕ} {bs : List Frame} (hj : Wide J) (sol : Evolves J X)
    (hx : x ∈ HH.unionBox D) (hw : (0:ℝ) < w) (ht : 0 ≤ t)
    (stop : t + ((k:ℝ)+1)/w ≤ 19) (init : within a X x t)
    (ok : seq w a bs = true) (test : slopes p a bs (k+1) = true) :
    ∀ s ∈ Icc t (t + ((k:ℝ)+1)/w), value p ≤ W J X (x,s) := by
  induction k generalizing a t bs with
  | zero =>
    cases bs with
    | nil => simp [slopes] at test
    | cons b bs =>
      simp only [seq,slopes,Bool.and_eq_true] at test ok
      simp only [Nat.cast_zero,zero_add] at stop ⊢
      intro s hs
      have h := rise_at hj sol hx hw ht stop init ok.1.1 test.1 (s-t)
        ⟨sub_nonneg.mpr hs.1,by linarith [hs.2]⟩
      rwa [add_sub_cancel] at h
  | succ k ih =>
    cases bs with
    | nil => simp [slopes] at test
    | cons b bs =>
      simp only [seq,slopes,Bool.and_eq_true] at test ok
      rw [Nat.cast_succ,add_div] at stop ⊢
      have next : t+1/(w:ℝ) ≤ 19 := by linarith [show 0 ≤ ((k:ℝ)+1)/w by positivity]
      intro s hs
      rcases le_total s (t+1/(w:ℝ)) with le|ge
      · have h := rise_at hj sol hx hw ht next init ok.1.1 test.1 (s-t)
          ⟨sub_nonneg.mpr hs.1,by linarith⟩
        rwa [add_sub_cancel] at h
      · exact ih (t := t+1/(w:ℝ)) (by positivity) (by linarith)
          (transfer hj sol hx hw ht next init ok.1.1) ok.2 test.2 s ⟨ge,by linarith [hs.2]⟩

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem prefix_ok :
    slopes S start (firstBox::rows) 64 = true ∧
    slopes 100000000 start (firstBox::rows) 240 = true := by decide +kernel
end HHMoving

namespace HHHit
open Set HHSection HHMoving
theorem speed_prefix {J : ℝ} {X : Obs} (hj : Wide J) (sol : Evolves J X)
    {x : Y} (hx : x ∈ HH.unionBox D) :
    (∀ t ∈ Icc (0:ℝ) (1/2), 1 ≤ W J X (x,t)) ∧
    (∀ t ∈ Icc (0:ℝ) (15/8), 1/10 ≤ W J X (x,t)) := by
  obtain ⟨first,_,abo,tail,_⟩ := verified
  have ok : seq 128 start (firstBox::rows) = true := by
    simp only [HHMoving.seq,Bool.and_eq_true]
    exact ⟨⟨first,abo⟩,tail⟩
  have one := prefix_sound (k := 63) hj sol hx (by norm_num) le_rfl (by norm_num) (initial sol hx)
    ok prefix_ok.1
  have two := prefix_sound (k := 239) hj sol hx (by norm_num) le_rfl (by norm_num) (initial sol hx)
    ok prefix_ok.2
  norm_num [value,S] at one two ⊢
  exact ⟨one,two⟩
end HHHit
#print axioms HHMoving.prefix_ok
#print axioms HHHit.speed_prefix

````

### `formal/StepExp.lean`

````lean
<!-- R6 formal/StepExp.lean 2469 6938bdd140de1867a651711cff3e357b4817cc35f708f121708eea3ce6e34190 -->
import Model
import HHRates

/-!
Integer enclosures of exp(a/b) on nonnegative arguments at most four.
Apply Taylor on [0,1], then recover the fourth power. All interval
endpoints are kept as fractions of naturals; there is no rounding.
-/
namespace HHStepExp
open Real

def den (b : ℕ) := 322560 * (4*b)^8

def poly (a b : ℕ) :=
  den b + (322560 * a * (4*b)^7 + 161280 * a^2 * (4*b)^6 +
  53760 * a^3 * (4*b)^5 + 13440 * a^4 * (4*b)^4 + 2688 * a^5 * (4*b)^3 +
  448 * a^6 * (4*b)^2 + 64 * a^7 * (4*b))

def elo (a b : ℕ) := (poly a b - 9*a^8)^4
def ehi (a b : ℕ) := (poly a b + 9*a^8)^4
def base (b : ℕ) := (den b)^4

theorem base_pos {b : ℕ} (hb : 0 < b) : 0 < base b := by
  unfold base den
  positivity

set_option maxHeartbeats 1200000 in
theorem accurate (a b : ℕ) (hb : 0 < b) (ha : a ≤ 4*b) :
    (elo a b : ℝ) / base b ≤ exp (a / (b : ℝ)) ∧
    exp (a / (b : ℝ)) ≤ (ehi a b : ℝ) / base b := by
  have bp : (0:ℝ) < b := by exact_mod_cast hb
  let x : ℝ := a / (4*(b:ℝ))
  have xp : 0 ≤ x := by unfold x; positivity
  have hx : |x| ≤ 1 := by
    rw [abs_of_nonneg xp]
    exact div_le_one_of_le₀ (by exact_mod_cast ha) (by positivity)
  have h := Real.exp_bound hx (n := 8) (by decide)
  rw [abs_of_nonneg xp] at h
  have eq : (∑ i ∈ Finset.range 8, x^i / (i.factorial : ℝ)) = (poly a b:ℝ) / den b := by
    norm_num [Finset.sum_range_succ, Nat.factorial, x, poly, den]
    field_simp
    ring
  have rem : x^8 * ((8:ℕ).succ / ((8:ℕ).factorial * ((8:ℕ):ℝ))) =
      (9 * (a:ℝ)^8) / den b := by
    norm_num [Nat.factorial, x, den]
    field_simp
    ring
  rw [eq,rem] at h
  have large : 9*a^8 ≤ poly a b := by
    have h₁ : 9*a^8 ≤ den b := Nat.mul_le_mul (by decide) (Nat.pow_le_pow_left ha 8)
    exact h₁.trans (Nat.le_add_right _ _)
  have lo : ((poly a b - 9*a^8 : ℕ) : ℝ) / den b ≤ exp x := by
    rw [Nat.cast_sub large, sub_div]
    push_cast
    linarith only [(abs_le.mp h).1]
  have hi : exp x ≤ ((poly a b + 9*a^8 : ℕ) : ℝ) / den b := by
    rw [Nat.cast_add, add_div]
    push_cast
    linarith only [(abs_le.mp h).2]
  have four : (a:ℝ) / b = (4:ℕ)*x := by unfold x; norm_num; ring
  rw [four, Real.exp_nat_mul]
  constructor
  · simpa only [elo,base,div_pow,Nat.cast_pow] using pow_le_pow_left₀ (by positivity) lo 4
  · simpa only [ehi,base,div_pow,Nat.cast_pow] using pow_le_pow_left₀ (exp_pos x).le hi 4

end HHStepExp
#print axioms HHStepExp.accurate

````

### `formal/StepRates.lean`

````lean
<!-- R6 formal/StepRates.lean 9935 a6b3722620dac33fea3242b1de34fcf0cce6dcaf77ea65bbb97b8ee00be2bcdb -->
import StepExp
import HHField

/-!
# Exact rational bounds on the gate coefficients

These formulas are restricted to 0 ≤ u < 25 mV. The potassium activation
argument may change sign. We reflect ψ about zero and handle zero separately. Monotonicity gives one-sided
comparisons from endpoints at different voltages.
-/
namespace HHMoving
open HHStepExp Real HHField

def S : ℕ := 1000000000
noncomputable def value (u : ℕ) : ℝ := u/(S : ℝ)
theorem sp : 0 < S := by decide
theorem sp' : (0:ℝ) < S := by exact_mod_cast sp

theorem vmono {a b : ℕ} (h : a ≤ b) : value a ≤ value b :=
  div_le_div_of_nonneg_right (by exact_mod_cast h) sp'.le

theorem vpos (a : ℕ) : 0 ≤ value a := div_nonneg (by positivity) sp'.le

theorem vtop {a : ℕ} (h : a ≤ S) : value a ≤ 1 :=
  (div_le_one sp').mpr (by exact_mod_cast h)

structure R where
  n : ℕ
  d : ℕ

noncomputable def R.v (r : R) : ℝ := (r.n : ℝ)/r.d

def alpha (a b e : ℕ) : R := ⟨a*base b,b*(e-base b)⟩
def αlo (a b : ℕ) := alpha a b (ehi a b)
def αhi (a b : ℕ) := alpha a b (elo a b)
def βlo (a b : ℕ) : R := ⟨base b,ehi a b⟩
def βhi (a b : ℕ) : R := ⟨base b,elo a b⟩
def γlo (a b : ℕ) : R := ⟨base b,base b + ehi a b⟩
def γhi (a b : ℕ) : R := ⟨base b,base b + elo a b⟩
def scale (p q : ℕ) (r : R) : R := ⟨p*r.n,q*r.d⟩

theorem vscale (p q : ℕ) (r : R) : (scale p q r).v = ((p:ℝ)/q)*r.v := by
  simp only [scale,R.v,Nat.cast_mul,div_mul_div_comm]

theorem alpha_val {a b e : ℕ} (h : base b ≤ e) :
    (alpha a b e).v = (a / (b:ℝ)) / ((e:ℝ) / base b - 1) := by
  by_cases hb : b = 0
  · simp [hb,alpha,R.v]
  have ep : (base b:ℝ) ≠ 0 := by exact_mod_cast (base_pos (Nat.pos_of_ne_zero hb)).ne'
  rw [show (e:ℝ) / base b - 1 = (e - (base b:ℝ)) / base b by rw [sub_div,div_self ep]]
  simp only [alpha,R.v,Nat.cast_mul,Nat.cast_sub h]
  simp only [div_eq_mul_inv,mul_inv_rev,inv_inv]
  ring
theorem alpha_sound {a b : ℕ} (hb : 0 < b) (ha : a ≤ 4*b) (ha' : 0 < a)
    (gt : base b < elo a b) :
    (αlo a b).v ≤ HHRates.ψ (a / (b:ℝ)) ∧ HHRates.ψ (a / (b:ℝ)) ≤ (αhi a b).v := by
  have dp : (0:ℝ) < base b := by exact_mod_cast base_pos hb
  obtain ⟨lo,hi⟩ := accurate a b hb ha
  have gt' : 1 < (elo a b : ℝ)/base b := (one_lt_div dp).mpr (by exact_mod_cast gt)
  have e := gt'.trans_le lo
  have le : base b ≤ ehi a b := by exact_mod_cast (one_le_div dp).mp (e.le.trans hi)
  rw [αlo,αhi,alpha_val le,alpha_val gt.le,HHRates.psi_ne (by positivity)]
  exact ⟨div_le_div_of_nonneg_left (by positivity) (sub_pos.mpr e) (by linarith only [hi]),
    div_le_div_of_nonneg_left (by positivity) (sub_pos.mpr gt') (by linarith only [lo])⟩

theorem beta_sound {a b : ℕ} (hb : 0 < b) (ha : a ≤ 4*b) (gt : 0 < elo a b) :
    (βlo a b).v ≤ exp (-(a / (b:ℝ))) ∧ exp (-(a / (b:ℝ))) ≤ (βhi a b).v := by
  have dp : (0:ℝ) < base b := by exact_mod_cast base_pos hb
  obtain ⟨lo,hi⟩ := accurate a b hb ha
  have gp : (0:ℝ) < elo a b := by exact_mod_cast gt
  rw [exp_neg]
  simpa only [βlo,βhi,R.v,one_div,inv_div] using And.intro (one_div_le_one_div_of_le
    (exp_pos _) hi) (one_div_le_one_div_of_le (div_pos gp dp) lo)

theorem gamma_sound {a b : ℕ} (hb : 0 < b) (ha : a ≤ 4*b) :
    (γlo a b).v ≤ HHRates.logistic (a / (b:ℝ)) ∧ HHRates.logistic (a / (b:ℝ)) ≤ (γhi a b).v := by
  have dp : (0:ℝ) < base b := by exact_mod_cast base_pos hb
  obtain ⟨lo,hi⟩ := accurate a b hb ha
  have bound := And.intro (one_div_le_one_div_of_le (by positivity) (add_le_add_right hi (1:ℝ)))
    (one_div_le_one_div_of_le (by positivity) (add_le_add_right lo (1:ℝ)))
  simpa only [HHRates.logistic, γlo,γhi,R.v,Nat.cast_add,one_div,add_div_eq_mul_add_div _ _ dp.ne',one_mul,inv_div] using bound


def translate (a b : ℕ) (r : R) : R := ⟨r.n*b+a*r.d, r.d*b⟩

theorem vtranslate {a b : ℕ} (r : R) (hr : 0 < r.d) (hb : 0 < b) :
    (translate a b r).v = r.v + a/(b:ℝ) := by
  simp only [translate,R.v,Nat.cast_add,Nat.cast_mul]
  field_simp

def ψN (u : ℕ) (approx : ℕ → ℕ → R) : R :=
  if u < 10*S then approx (10*S-u) (10*S)
  else if u = 10*S then ⟨1,1⟩
  else translate (u-10*S) (10*S) (approx (u-10*S) (10*S))

def ψNtest (u : ℕ) : Prop :=
  u = 10*S ∨ base (10*S) < elo (10*S-u+(u-10*S)) (10*S)

instance (u : ℕ) : Decidable (ψNtest u) := by unfold ψNtest; infer_instance

theorem reflect {u : ℕ} (hu : u < 25*S) (ht : ψNtest u) :
    (ψN u αlo).v ≤ HHRates.ψ ((10-value u)/10) ∧
      HHRates.ψ ((10-value u)/10) ≤ (ψN u αhi).v := by
  have hs := sp
  rcases lt_trichotomy u (10*S) with lo|eq|hi
  · have gt := ht.resolve_left lo.ne
    rw [Nat.sub_eq_zero_of_le lo.le,Nat.add_zero] at gt
    have C := alpha_sound (a := 10*S-u) (b := 10*S) (by positivity) (by omega) (by omega) gt
    rw [show ((10*S-u:ℕ):ℝ) / ((10*S:ℕ):ℝ) = (10-value u)/10 by
      rw [Nat.cast_sub lo.le]; push_cast; unfold value; field_simp] at C
    simpa only [ψN,if_pos lo] using C
  · subst u
    norm_num [ψN,HHRates.ψ,R.v,value,S]
  · have gt := ht.resolve_left hi.ne'
    rw [Nat.sub_eq_zero_of_le hi.le,Nat.zero_add] at gt
    have hb : 0 < 10*S := by positivity
    have C := alpha_sound (a := u-10*S) (b := 10*S) hb (by omega) (by omega) gt
    have ep : 0 < (αlo (u-10*S) (10*S)).d := by
      obtain ⟨r,t⟩ := accurate (u-10*S) (10*S) hb (by omega)
      have p : (0:ℝ) < base (10*S) := by exact_mod_cast base_pos hb
      have d : (elo (u-10*S) (10*S):ℝ) / base (10*S) ≤
          (ehi (u-10*S) (10*S):ℝ) / base (10*S) := r.trans t
      have h : elo (u-10*S) (10*S) ≤ ehi (u-10*S) (10*S) := by
        exact_mod_cast (div_le_div_iff_of_pos_right p).mp d
      exact Nat.mul_pos hb (Nat.sub_pos_of_lt (gt.trans_le h))
    have em : 0 < (αhi (u-10*S) (10*S)).d :=
      Nat.mul_pos hb (Nat.sub_pos_of_lt gt)
    have neg : (10-value u)/10 = -(((u-10*S:ℕ):ℝ) / ((10*S:ℕ):ℝ)) := by
      rw [Nat.cast_sub hi.le]
      push_cast
      unfold value
      field_simp
      ring
    simp only [ψN,if_neg hi.not_gt,if_neg hi.ne',neg,HHRates.psi_flip,
      vtranslate _ ep hb,vtranslate _ em hb]
    exact ⟨add_le_add_left C.1 _,add_le_add_left C.2 _⟩

structure Gates where
  a : R
  b : R
  c : R
  d : R
  e : R
  f : R

def down (u : ℕ) : Gates :=
  ⟨αlo (25*S-u) (10*S), scale 4 1 (βhi u (18*S)),
   scale 1 10 (ψN u αlo), scale 1 8 (βhi u (80*S)),
   scale 7 100 (βhi u (20*S)), γlo (30*S-u) (10*S)⟩

def up (u : ℕ) : Gates :=
  ⟨αhi (25*S-u) (10*S), scale 4 1 (βlo u (18*S)),
   scale 1 10 (ψN u αhi), scale 1 8 (βlo u (80*S)),
   scale 7 100 (βlo u (20*S)), γhi (30*S-u) (10*S)⟩

def good (u : ℕ) : Bool :=
  decide (u < 25*S ∧ base (10*S) < elo (25*S-u) (10*S) ∧
    ψNtest u ∧ 0 < elo u (18*S) ∧
    0 < elo u (80*S) ∧ 0 < elo u (20*S))

def low (r : Gates) (u : ℝ) : Prop :=
  r.a.v ≤ am u ∧ bm u ≤ r.b.v ∧ r.c.v ≤ an u ∧ bn u ≤ r.d.v ∧
    ah u ≤ r.e.v ∧ r.f.v ≤ bh u
def high (r : Gates) (u : ℝ) : Prop :=
  am u ≤ r.a.v ∧ r.b.v ≤ bm u ∧ an u ≤ r.c.v ∧ r.d.v ≤ bn u ∧
    r.e.v ≤ ah u ∧ bh u ≤ r.f.v

theorem eq_sub (c u : ℕ) (h : u ≤ c*S) :
    ((c*S-u:ℕ):ℝ) / ((10*S:ℕ):ℝ) = (c-value u)/10 := by
  simp only [Nat.cast_sub h,Nat.cast_mul,value]
  have sp0 := sp'.ne'
  norm_num
  field_simp

theorem eq_neg (c u : ℕ) :
    -((u:ℝ)/((c*S:ℕ):ℝ)) = -value u / c := by
  rw [Nat.cast_mul,mul_comm,← div_div,neg_div]
  rfl

set_option maxHeartbeats 1200000 in
theorem gate_bounds {u : ℕ} (tested : good u = true) :
    low (down u) (value u) ∧ high (up u) (value u) := by
  obtain ⟨hu,pa,pc,pb,pd,pe⟩ := of_decide_eq_true tested
  have hs := sp
  have A := alpha_sound (a := 25*S-u) (b := 10*S) (by positivity) (by omega) (by omega) pa
  have B := beta_sound (a := u) (b := 18*S) (by positivity) (by omega) pb
  have C := reflect hu pc
  have D := beta_sound (a := u) (b := 80*S) (by positivity) (by omega) pd
  have E := beta_sound (a := u) (b := 20*S) (by positivity) (by omega) pe
  have F := gamma_sound (a := 30*S-u) (b := 10*S) (by positivity) (by omega)
  rw [eq_sub 25 u (by omega)] at A
  rw [eq_sub 30 u (by omega)] at F
  rw [eq_neg] at B D E
  norm_num only [Nat.cast_ofNat] at A B C D E F
  simp only [low,high,down,up,vscale,am,bm,an,bn,ah,bh,Nat.cast_ofNat,Nat.cast_one,div_one]
  exact ⟨⟨A.1, by linarith only [B.2], by linarith only [C.1], by linarith only [D.2],
    by linarith only [E.2], F.1⟩,⟨A.2, by linarith only [B.1], by linarith only [C.2],
    by linarith only [D.1],by linarith only [E.1],F.2⟩⟩

theorem rate_mono {u v : ℝ} (h : u ≤ v) :
    am u ≤ am v ∧ bm v ≤ bm u ∧ an u ≤ an v ∧ bn v ≤ bn u ∧ ah v ≤ ah u ∧ bh u ≤ bh v := by
  refine ⟨HHRates.psi_anti (by linarith), ?_, ?_, ?_, ?_, ?_⟩
  · exact mul_le_mul_of_nonneg_left (exp_le_exp.mpr (by linarith)) (by norm_num)
  · exact div_le_div_of_nonneg_right (HHRates.psi_anti (by linarith)) (by norm_num)
  · exact div_le_div_of_nonneg_right (exp_le_exp.mpr (by linarith)) (by norm_num)
  · exact mul_le_mul_of_nonneg_left (exp_le_exp.mpr (by linarith)) (by norm_num)
  · unfold bh HHRates.logistic
    rw [← one_div,← one_div]
    exact one_div_le_one_div_of_le (by positivity) (add_le_add_right (exp_le_exp.mpr (by linarith)) 1)

theorem gates (l r : ℕ) (u : ℝ) (hl : good l = true) (hr : good r = true)
    (he : value l ≤ u) (he' : u ≤ value r) :
    low (down l) u ∧ high (up r) u := by
  obtain ⟨a,b,c,d,e,f⟩ := (gate_bounds hl).1
  obtain ⟨aa,bb,cc,dd,ee,ff⟩ := (gate_bounds hr).2
  obtain ⟨p,q,r,s,t,v⟩ := rate_mono he
  obtain ⟨pp,qq,rr,ss,tt,vv⟩ := rate_mono he'
  exact ⟨⟨a.trans p,q.trans b,c.trans r,s.trans d,t.trans e,f.trans v⟩,
    ⟨pp.trans aa,bb.trans qq,rr.trans cc,dd.trans ss,ee.trans tt,vv.trans ff⟩⟩

end HHMoving
#print axioms HHMoving.gates

````

### `formal/Stitch.lean`

````lean
<!-- R6 formal/Stitch.lean 6950 ec98c69ec171b1af216c1c53821f78730f5740556e79c3230d83233599dd90d1 -->
import Laws
import ViaWindows

/-!
# Realizing all prescribed short and long returns on full trajectories

The hypothesis Result concerns the discrete first-return problem. Here we
show how to take one actual two-sided solution for each bi-infinite word.
The proof uses only forward flow from earlier and earlier section points.
In particular it does not require negative-time completeness of the physical
vector field outside the invariant set.
-/
noncomputable section
namespace HHHit
open Set HHSection HHTiles

/-- Every binary word is realized by the exact list of upward contacts of
a solution defined at every real time. -/
def Realization (J : ℝ) : Prop :=
  ∀ w : ℤ → Bool, ∃ y : ℝ → State, ∃ T : ℤ → ℝ, T 0 = 0 ∧ StrictMono T ∧
    (∀ t, Safe (y t) ∧ HasDerivAt y (field J (y t)) t) ∧
    (∀ k, timing (w k) (T (k+1) - T k) ∧ ∃ x ∈ D (w k), y (T k) = physical (0,x)) ∧
    (∀ t, (y t).1 = 9/2 ∧ 0 < (field J (y t)).1 ↔ ∃ k, t = T k)

private def stamp (d : ℤ → ℝ) (k : ℤ) :=
  Int.inductionOn' (motive := fun _ => ℝ) k 0 0
    (fun i _ r => r + d i) (fun i _ r => r - d (i-1))

private theorem stamp_zero (d : ℤ → ℝ) : stamp d 0 = 0 := by
  unfold stamp
  rw [Int.inductionOn'_self]

private theorem stamp_step (d : ℤ → ℝ) (k : ℤ) : stamp d (k+1) - stamp d k = d k := by
  by_cases h : 0 ≤ k
  · unfold stamp
    rw [Int.inductionOn'_add_one h]
    exact add_sub_cancel_left _ _
  · have h' : k+1 ≤ 0 := by omega
    have dec : stamp d (k+1-1) = stamp d (k+1) - d (k+1-1) := by
      unfold stamp
      rw [Int.inductionOn'_sub_one h']
    rw [add_sub_cancel_right] at dec
    linarith

/-- Any times with increments at least one partition the real time axis. -/
private theorem clock_grid {T : ℤ → ℝ} (init : T 0 = 0)
    (step : ∀ k, 1 ≤ T (k+1) - T k) : StrictMono T ∧
      ∀ t, ∃ k, T k ≤ t ∧ t < T (k+1) := by
  have inc : StrictMono T := strictMono_int_of_lt_succ fun k => by linarith [step k]
  have mono : Monotone (fun k : ℤ => T k - (k : ℝ)) := by
    apply monotone_int_of_le_succ
    intro k
    push_cast
    linarith [step k]
  refine ⟨inc,fun t => ?_⟩
  obtain ⟨n,hn⟩ := exists_int_lt (min 0 t)
  obtain ⟨m,hm⟩ := exists_int_gt (max 0 t)
  obtain ⟨hn₀,hn₁⟩ := lt_min_iff.mp hn
  obtain ⟨hm₀,hm₁⟩ := max_lt_iff.mp hm
  have neg : n ≤ 0 := by exact_mod_cast hn₀.le
  have pos : 0 ≤ m := by exact_mod_cast hm₀.le
  have TN := mono neg
  have TM := mono pos
  simp only [init, Int.cast_zero] at TN TM
  have low : T n ≤ t := by linarith
  have high : t < T m := by linarith
  obtain ⟨k,hk,greatest⟩ := Int.exists_greatest_of_bdd (P := fun i => T i ≤ t)
    ⟨m,fun i hi => (inc.lt_iff_lt.mp (hi.trans_lt high)).le⟩ ⟨n,low⟩
  exact ⟨k,hk,lt_of_not_ge (fun h => (lt_add_one k).not_ge (greatest (k+1) h))⟩

variable {J : ℝ} {P : State × ℝ → State} {X : Obs}

private theorem glue (h : Complete J P) {T : ℤ → ℝ} {z : ℤ → State}
    (inc : StrictMono T) (grid : ∀ t, ∃ k, T k ≤ t ∧ t < T (k+1))
    (hz : ∀ k, Safe (z k)) (next : ∀ k, P (z k,T (k+1) - T k) = z (k+1)) :
    ∃ y : ℝ → State, (∀ t, Safe (y t) ∧ HasDerivAt y (field J (y t)) t) ∧
      ∀ k t, T k ≤ t → y t = P (z k,t - T k) := by
  have future {i j : ℤ} (hij : i ≤ j) : P (z i,T j - T i) = z j := by
    induction j,hij using Int.leInduction with
    | base => rw [sub_self,h.start]
    | succ j hij ih =>
      have a := sub_nonneg.mpr (inc.monotone hij)
      have b := sub_nonneg.mpr (inc.monotone (le_of_lt (lt_add_one j)))
      rw [← next j, ← ih, ← h.add (hz i) a b]
      congr 2
      ring
  have agree {i j : ℤ} (hij : i ≤ j) {t : ℝ} (ht : T j ≤ t) :
      P (z i,t-T i) = P (z j,t-T j) := by
    rw [← future hij, ← h.add (hz i) (sub_nonneg.mpr (inc.monotone hij)) (sub_nonneg.mpr ht)]
    congr 2
    ring
  choose index spec using fun t => grid t
  let y := fun t => P (z (index t),t-T (index t))
  have same (k : ℤ) (t : ℝ) (ht : T k ≤ t) : y t = P (z k,t-T k) := by
    rcases le_total (index t) k with hk|hk
    · exact agree hk ht
    · exact (agree hk (spec t).1).symm
  refine ⟨y,fun t => ?_,same⟩
  obtain ⟨i,hi,_⟩ := grid (t-1)
  have early : T i < t := by linarith
  rw [same i t early.le]
  have hn := sub_nonneg.mpr early.le
  refine ⟨h.safe _ (hz i) _ hn, ?_⟩
  apply ((h.solves _ (hz i) _ hn).comp_sub_const t (T i)).congr_of_eventuallyEq
  filter_upwards [Ioi_mem_nhds early] with r hr
  exact same i r (le_of_lt hr)


/-- Lift a discrete binary realization to one trajectory satisfying the unmodified
Hodgkin–Huxley equations for all real times, with no additional upward contacts. -/
theorem stitch (hj : Wide J) (h : Complete J P) (a : Evolves J X)
    (r : Result J X) : Realization J := by
  intro w
  obtain ⟨first,_,_,_,_,_,_,words,_⟩ := r
  obtain ⟨x,hx⟩ := words w
  let d := fun k => clock J X (x k)
  let T := stamp d
  let z := fun k => physical (0,x k)
  have mem (k : ℤ) : x k ∈ HH.unionBox D := HH.boxSub (w k) (hx k).2.2.1
  have hz (k : ℤ) : Safe (z k) := safe_start (mem k)
  have step (k : ℤ) : T (k+1) - T k = d k := stamp_step d k
  have bound (k : ℤ) : 1 ≤ d k ∧ d k ≤ 19 := by
    have times : timing (w k) (d k) := (hx k).2.2.2
    unfold timing at times
    split at times <;> constructor <;> linarith [times.1,times.2]
  obtain ⟨inc,grid⟩ := clock_grid (T := T) (stamp_zero d)
    (fun k => by rw [step];exact (bound k).1)
  have next (k : ℤ) : P (z k,T (k+1) - T k) = z (k+1) := by
    have ht : d k ∈ Icc (0:ℝ) 19 := ⟨zero_le_one.trans (bound k).1,(bound k).2⟩
    have eq : X (x k,d k) = (0,x (k+1)) :=
      Prod.ext (first (x k) (mem k)).hit (hx k).2.1
    rw [step]
    exact (h.orbit_eq a (mem k) ht).trans (congrArg physical eq)
  obtain ⟨y,solution,same⟩ := glue h inc grid hz next
  have hit (k : ℤ) : y (T k) = z k := by rw [same k _ le_rfl,sub_self,h.start]
  refine ⟨y,T,stamp_zero d,inc,solution,fun k => ⟨?_,x k,(hx k).2.2.1,hit k⟩,?_⟩
  · rw [step k]
    exact (hx k).2.2.2
  intro t
  constructor
  · rintro ⟨cross,up⟩
    obtain ⟨k,le,lt⟩ := grid t
    rcases le.eq_or_lt with eq|earlier
    · exact ⟨k,eq.symm⟩
    let u := t - T k
    have pos : 0 < u := sub_pos.mpr earlier
    have small : u < d k := by rw [← step k];unfold u;linarith
    have ht : u ∈ Icc (0:ℝ) 19 := ⟨pos.le,small.le.trans (bound k).2⟩
    have eq : y t = orbit X (x k) u := (same k t le).trans (h.orbit_eq a (mem k) ht)
    rw [eq] at cross up
    have zero : V X (x k,u) = 0 := by
      change V X (x k,u) + 9/2 = 9/2 at cross
      exact add_right_cancel (cross.trans (zero_add _).symm)
    exact (up.not_ge ((first (x k) (mem k)).earlier u pos small zero).le).elim
  · rintro ⟨k,rfl⟩
    rw [hit k]
    exact ⟨zero_add _,starts_wide hj (mem k)⟩

end HHHit
#print axioms HHHit.stitch

````

### `formal/Tight.lean`

````lean
<!-- R6 formal/Tight.lean 5993 a675c9b81d94f74f1c05e1769a7614dc566ed55e0457a95a5887f6d75ad6af10 -->
import HHLink
import Flow

/-!
# A small-step error budget near the central launch

The scale is in physical units. The voltage and three gate components
get separate radii. The Jacobian comparison uses actual interval slopes
of the HH rates, including the two removable singularities.
-/
noncomputable section
namespace HHTight
open HHResidual HHField

def err : ℝ := 1/10^23
def B : Budget (Fin 4) where
  h := 1/16
  a := fun _ => 0
  D := fun _ => 0
  ε := fun _ => 1/10^22
  r := ![100*err,3*err,err,err]
  L := ![![2,250,180,25],![15/100,5,0,0],![2/100,0,1,0],![3/100,0,0,2]]

set_option maxHeartbeats 1500000 in
theorem good : B.Good := by
  refine ⟨by norm_num [B],fun i => ⟨by simp [B],by simp [B],by norm_num [B],?_,?_,?_⟩⟩
  · fin_cases i <;> norm_num [B,err]
  · intro j
    fin_cases i <;> fin_cases j <;> norm_num [B]
  · fin_cases i <;>
      simp only [Budget.bound,Budget.drift,B,Fin.sum_univ_four,
        show (2 : Fin 4) = ⟨2,by decide⟩ from rfl,show (3 : Fin 4) = ⟨3,by decide⟩ from rfl,
        Matrix.cons_val_succ',Matrix.cons_val_zero',Matrix.cons_val_zero,Matrix.cons_val_one] <;>
      norm_num [err]

def central (p : State) :=
  (4 ≤ p 0 ∧ p 0 ≤ 5) ∧ (8/100 ≤ p 1 ∧ p 1 ≤ 9/100) ∧
  (37/100 ≤ p 2 ∧ p 2 ≤ 38/100) ∧ (43/100 ≤ p 3 ∧ p 3 ≤ 44/100)

private theorem decay_le {u a : ℝ} (hu : 0 < u) (ha : 0 < a) :
    Real.exp (-u/a) ≤ 1 := Real.exp_le_one_iff.mpr (div_nonpos_of_nonpos_of_nonneg
      (neg_nonpos.mpr hu.le) ha.le)

private theorem losses {v : ℝ} (hv : 0 < v) :
    |bm v| ≤ 4 ∧ |bn v| ≤ 1/8 ∧ |ah v| ≤ 7/100 := by
  unfold bm bn ah
  rw [abs_of_pos (by positivity : 0 < 4*Real.exp (-v/18)),
      abs_of_pos (by positivity : 0 < Real.exp (-v/80)/8),
      abs_of_pos (by positivity : 0 < 7/100*Real.exp (-v/20))]
  exact ⟨by linarith [decay_le hv (by norm_num : (0:ℝ)<18)],
    by linarith [decay_le hv (by norm_num : (0:ℝ)<80)],
    by linarith [decay_le hv (by norm_num : (0:ℝ)<20)]⟩

private theorem activation {v : ℝ} (hv : v ≤ 6) :
    |am v| ≤ 1 ∧ |an v| ≤ 1/10 ∧ |bh v| ≤ 1 := by
  have k {x : ℝ} (h : 0 ≤ x) : |HHRates.ψ x| ≤ 1 := by
    rw [abs_of_pos (HHRates.psi_pos x)]
    simpa [HHRates.ψ] using HHRates.psi_anti h
  exact ⟨k (by linarith),by
    unfold an
    rw [abs_div,abs_of_pos (by norm_num : (0:ℝ)<10)]
    exact div_le_div_of_nonneg_right (k (by linarith)) (by norm_num),by
    unfold bh HHRates.logistic
    rw [← one_div,abs_of_pos (by positivity : (0:ℝ) < 1/(1+Real.exp ((30-v)/10)))]
    exact div_le_one_of_le₀ (by linarith [Real.exp_pos ((30-v)/10)]) (by positivity)⟩

set_option maxHeartbeats 1600000 in
private theorem rates {x y : State} (hx : 0 < x 0) (hx' : x 0 ≤ 6) (hy : central y) :
    (1/10)*|1-y 1| + peak (bm (x 0)) (bm (y 0))/18 * |y 1| ≤ 15/100 ∧
    (1/100)*|1-y 2| + peak (bn (x 0)) (bn (y 0))/80 * |y 2| ≤ 2/100 ∧
    peak (ah (x 0)) (ah (y 0))/20 * |1-y 3| + (1/40)*|y 3| ≤ 3/100 ∧
    |am (x 0) + bm (x 0)| ≤ 5 ∧ |an (x 0) + bn (x 0)| ≤ 1 ∧ |ah (x 0) + bh (x 0)| ≤ 2 := by
  obtain ⟨a,b,c⟩ := losses hx
  obtain ⟨d,e,f⟩ := losses (show 0 < y 0 by linarith [hy.1.1])
  obtain ⟨i,j,k⟩ := activation hx'
  have m := max_le a d
  have n := max_le b e
  have h := max_le c f
  obtain ⟨_,⟨m₁,m₂⟩,⟨n₁,n₂⟩,⟨h₁,h₂⟩⟩ := hy
  unfold peak
  rw [abs_of_pos (by linarith : 0 < 1-y 1),abs_of_pos (by linarith : 0 < y 1),
    abs_of_pos (by linarith : 0 < 1-y 2),abs_of_pos (by linarith : 0 < y 2),
    abs_of_pos (by linarith : 0 < 1-y 3),abs_of_pos (by linarith : 0 < y 3)]
  exact ⟨by linarith [mul_le_mul_of_nonneg_right m (by linarith : 0 ≤ y 1)],
    by linarith [mul_le_mul_of_nonneg_right n (by linarith : 0 ≤ y 2)],
    by linarith [mul_le_mul_of_nonneg_right h (by linarith : 0 ≤ 1-y 3)],
    (abs_add_le _ _).trans (by linarith), (abs_add_le _ _).trans (by linarith),
    (abs_add_le _ _).trans (by linarith)⟩

set_option maxHeartbeats 1500000 in
theorem matrix_near {x y : State} (hy : central y) (hx : ∀ i, |x i - y i| ≤ 1/100) :
    ∀ i j, matrix x y i j ≤ B.L i j := by
  have near (i : Fin 4) : -1/100 ≤ x i - y i ∧ x i - y i ≤ 1/100 := by
    have h := hx i
    constructor <;> linarith [(abs_le.mp h).1,(abs_le.mp h).2]
  obtain ⟨a,b,c,d,e,f⟩ := rates (x := x) (by linarith [(near 0).1,hy.1.1])
    (by linarith [(near 0).2,hy.1.2]) hy
  have peakBound (i : Fin 4) {k : ℝ} (hl : 1/100 ≤ y i) (hu : y i ≤ k-1/100) :
      peak (x i) (y i) ≤ k := by
    obtain ⟨l,r⟩ := near i
    apply max_le <;> apply abs_le.mpr <;> constructor <;> linarith
  have m := peakBound 1 (k:=11/100) (by linarith [hy.2.1.1]) (by linarith [hy.2.1.2])
  have n := peakBound 2 (k:=41/100) (by linarith [hy.2.2.1.1]) (by linarith [hy.2.2.1.2])
  have h := peakBound 3 (k:=1/2) (by linarith [hy.2.2.2.1]) (by linarith [hy.2.2.2.2])
  have v : |115 - y 0| ≤ 112 := abs_le.mpr (by constructor <;> linarith [hy.1.1,hy.1.2])
  have w : |y 0+12| ≤ 18 := abs_le.mpr (by constructor <;> linarith [hy.1.1,hy.1.2])
  have hm := peak_nn (x 1) (y 1)
  have hn := peak_nn (x 2) (y 2)
  have hh := peak_nn (x 3) (y 3)
  intro i j
  fin_cases i <;> fin_cases j <;> norm_num [matrix,row,B, Matrix.cons_val, Fin.reduceFinMk]
  all_goals try assumption
  · exact le_trans (b := 120*(11/100:ℝ)^3*(1/2) + 36*(41/100:ℝ)^4 + 3/10)
        (by gcongr) (by norm_num)
  · exact le_trans (b := 360*(11/100:ℝ)^2*(1/2)*112) (by gcongr) (by norm_num)
  · exact le_trans (b := 144*(41/100:ℝ)^3*18) (by gcongr) (by norm_num)
  · exact le_trans (b := 120*(11/100:ℝ)^3*112) (by gcongr) (by norm_num)
  all_goals linarith only [a,b,c]

theorem matrix_bound {x y : State} (hy : central y) (hx : B.tube x y) :
    ∀ i j, matrix x y i j ≤ B.L i j :=
  matrix_near hy fun i => (hx i).le.trans (show B.r i ≤ 1/100 by fin_cases i <;> norm_num [B,err])

end HHTight
#print axioms HHTight.matrix_bound
#print axioms HHTight.good

````

### `formal/Tube.lean`

````lean
<!-- R6 formal/Tube.lean 8677 4262b4d1a08a7ad1e36e37af08db74d54852db516bf0f49f744f0a1cc79a2b67 -->
import Block
import Slab

/-!
# Enclosing a true trajectory by signed interval bounds on the field

The proposed box encloses its own image under a single integral step of
arbitrary duration between zero and dt. Strict interior containment
excludes a first exit, after which a point duration sharpens the endpoint.
No lower bound on the step size or smoothness of an approximate path is used.
-/
namespace HHBox
open HHHit HHSection Set

def I.inside (a t : I) : Bool := decide (t.lo < a.lo ∧ a.hi < t.hi)

def I.Inner (a : I) (x : ℝ) := val a.lo < x ∧ x < val a.hi

def B.inside (b t : B) : Bool :=
  b.u.inside t.u && b.m.inside t.m && b.n.inside t.n && b.h.inside t.h

def B.Inner (b : B) (x : State) : Prop :=
  b.u.Inner x.1 ∧ b.m.Inner x.2.1 ∧ b.n.Inner x.2.2.1 ∧ b.h.Inner x.2.2.2

def B.shift (b : B) (d : I) (v : B) : B :=
  ⟨b.u.add (d.mul v.u), b.m.add (d.mul v.m), b.n.add (d.mul v.n), b.h.add (d.mul v.h)⟩

def B.move (b : B) (dt : Int) (v : B) : B := b.shift (.pt dt) v

def B.stepOK (b : B) (dt : Int) (t v : B) : Bool :=
  decide (0 < dt) && b.inside t && (b.shift ⟨0,dt⟩ v).inside t

variable {b t v : B} {x : State} {dt : Int}

theorem I.mono {a z : I} {y : ℝ} (h : a.Holds y) (sub : a.inside z = true) :
    z.Inner y := by
  simp only [inside,decide_eq_true_eq] at sub
  exact ⟨(val_lt.mpr sub.1).trans_le h.1, h.2.trans_lt (val_lt.mpr sub.2)⟩

theorem B.mono (h : b.Holds x) (sub : b.inside t = true) : t.Inner x := by
  simp only [inside,Bool.and_eq_true] at sub
  exact ⟨I.mono h.1 sub.1.1.1, I.mono h.2.1 sub.1.1.2,
    I.mono h.2.2.1 sub.1.2, I.mono h.2.2.2 sub.2⟩

theorem I.Inner.holds {a : I} {y : ℝ} (h : a.Inner y) : a.Holds y := ⟨h.1.le,h.2.le⟩

theorem B.Inner.holds (h : b.Inner x) : b.Holds x :=
  ⟨h.1.holds,h.2.1.holds,h.2.2.1.holds,h.2.2.2.holds⟩

theorem B.open_inner (b : B) : IsOpen {x | b.Inner x} := by
  have one (q : I) (f : State → ℝ) (hf : Continuous f) : IsOpen {x | q.Inner (f x)} :=
    (isOpen_Ioo (a := val q.lo) (b := val q.hi)).preimage hf
  exact (one b.u _ continuous_fst).inter ((one b.m _ continuous_snd.fst).inter
    ((one b.n _ continuous_snd.snd.fst).inter (one b.h _ continuous_snd.snd.snd)))

private theorem scalar {a s : ℝ} {f g : ℝ → ℝ} {i j d : I}
    (start : i.Holds (f a)) (lt : a < s) (delta : d.Holds (s-a))
    (der : ∀ u ∈ Icc a s, HasDerivAt f (g u) u)
    (speed : ∀ u ∈ Ioo a s, j.Holds (g u)) : (i.add (d.mul j)).Holds (f s) := by
  obtain ⟨y,hy,m⟩ := exists_hasDerivAt_eq_slope f g lt
    (fun q hq => (der q hq).continuousAt.continuousWithinAt)
    (fun q hq => der q (Ioo_subset_Icc_self hq))
  have h := I.hadd start (I.hmul delta (speed y hy))
  rw [eq_div_iff (sub_pos.mpr lt).ne'] at m
  have eq : f a + (s-a) * g y = f s := by linarith
  rwa [eq] at h

theorem B.mean {a s : ℝ} {f g : ℝ → State} {d : I}
    (start : b.Holds (f a)) (lt : a < s) (delta : d.Holds (s-a))
    (der : ∀ u ∈ Icc a s, HasDerivAt f (g u) u)
    (speed : ∀ u ∈ Ioo a s, v.Holds (g u)) : (b.shift d v).Holds (f s) := by
  refine ⟨scalar (f := fun u => (f u).1) (g := fun u => (g u).1) start.1 lt delta
    (fun u hu => by simpa using (der u hu).hasFDerivAt.fst.hasDerivAt) (fun u hu => (speed u hu).1),
    scalar (f := fun u => (f u).2.1) (g := fun u => (g u).2.1) start.2.1 lt delta
    (fun u hu => by simpa using (der u hu).hasFDerivAt.snd.fst.hasDerivAt) (fun u hu => (speed u hu).2.1),
    scalar (f := fun u => (f u).2.2.1) (g := fun u => (g u).2.2.1) start.2.2.1 lt delta
    (fun u hu => by simpa using (der u hu).hasFDerivAt.snd.snd.fst.hasDerivAt) (fun u hu => (speed u hu).2.2.1),
    scalar (f := fun u => (f u).2.2.2) (g := fun u => (g u).2.2.2) start.2.2.2 lt delta
    (fun u hu => by simpa using (der u hu).hasFDerivAt.snd.snd.snd.hasDerivAt) (fun u hu => (speed u hu).2.2.2)⟩

theorem B.tube {a : ℝ} {f g : ℝ → State}
    (ok : b.stepOK dt t v = true) (start : b.Holds (f a))
    (der : ∀ u ∈ Icc a (a+val dt), HasDerivAt f (g u) u)
    (speed : ∀ u ∈ Icc a (a+val dt), t.Holds (f u) → v.Holds (g u)) :
    (∀ u ∈ Icc a (a+val dt), t.Holds (f u) ∧ v.Holds (g u)) ∧
    (b.move dt v).Holds (f (a+val dt)) := by
  simp only [stepOK,Bool.and_eq_true,decide_eq_true_eq] at ok
  have hdt : 0 < val dt := by rw [← val_zero]; exact val_lt.mpr ok.1.1
  have cont : ContinuousOn f (Icc a (a+val dt)) :=
    fun q hq => (der q hq).continuousAt.continuousWithinAt
  let bad := Icc a (a+val dt) ∩ f ⁻¹' {y | t.Inner y}ᶜ
  have compact : IsCompact bad := isCompact_Icc.of_isClosed_subset
    (cont.preimage_isClosed_of_isClosed isClosed_Icc t.open_inner.isClosed_compl) inter_subset_left
  have all (u : ℝ) (hu : u ∈ Icc a (a+val dt)) : t.Holds (f u) ∧ v.Holds (g u) := by
    suffices h : t.Inner (f u) from ⟨h.holds, speed u hu h.holds⟩
    by_contra hout
    obtain ⟨s,hs,hmin⟩ := compact.exists_isLeast (show bad.Nonempty from ⟨u,hu,hout⟩)
    have ends : a ≤ s ∧ s ≤ a + val dt := hs.1
    have lt : a < s := lt_of_le_of_ne ends.1 (by
      intro eq
      subst s
      exact hs.2 (B.mono start ok.1.2))
    have delta : (I.mk 0 dt).Holds (s-a) :=
      ⟨by simp only [val_zero]; exact sub_nonneg.mpr lt.le, by linarith [ends.2]⟩
    apply hs.2
    apply B.mono _ ok.2
    refine B.mean start lt delta (fun z hz => der z ⟨hz.1,hz.2.trans ends.2⟩) ?_
    intro z hz
    have mem : z ∈ Icc a (a+val dt) := ⟨hz.1.le,hz.2.le.trans ends.2⟩
    have inner : t.Inner (f z) := by
      by_contra out
      exact hz.2.not_ge (hmin ⟨mem,out⟩)
    exact speed z mem inner.holds
  exact ⟨all,B.mean start (lt_add_of_pos_right a hdt)
    (by rw [add_sub_cancel_left]; exact I.hpt dt) der
    (fun z hz => (all z (Ioo_subset_Icc_self hz)).2)⟩


def cut : Int := 9 * 2^69

theorem val_cut : val cut = 9/2 := by norm_num [val,cut,S]

def B.slabOK (b : B) (dt : Int) (t v : B) : Bool :=
  b.stepOK dt t v && decide
    (cut < t.u.lo ∨ t.u.hi < cut ∨ v.u.hi < 0 ∨
      (0 < v.u.lo ∧ (cut ≤ b.u.lo ∨ (b.move dt v).u.hi < cut)))

theorem B.dt_pos (ok : b.stepOK dt t v = true) : 0 < val dt := by
  simp only [stepOK,Bool.and_eq_true,decide_eq_true_eq] at ok
  exact val_pos.mpr ok.1.1

structure Run (J : ℝ) (X : Obs) (x : Y) (a : ℝ) (b : B) : Prop where
  past : Chain (fun u => V X (x,u)) (fun u => HHHit.W J X (x,u)) a
  box : b.Holds (orbit X x a)

variable {J : ℝ} {X : Obs} {z : Y} {a : ℝ}

theorem Run.start (sol : Evolves J X) (hx : z ∈ HH.unionBox D)
    (init : b.Holds (physical (0,z))) : Run J X z 0 b := by
  exact ⟨.start, by simpa only [orbit,sol.start z hx] using init⟩

theorem Run.enclose (prior : Run J X z a b) (sol : Evolves J X) (hx : z ∈ HH.unionBox D)
    (ok : b.stepOK dt t v = true) (speed : ∀ y, t.Holds y → v.Holds (field J y))
    (stop : a+val dt ≤ 19) :
    (∀ u ∈ Icc a (a+val dt), t.Holds (orbit X z u) ∧ v.Holds (field J (orbit X z u))) ∧
      (b.move dt v).Holds (orbit X z (a+val dt)) :=
  B.tube (f := orbit X z) (g := fun u => field J (orbit X z u)) ok prior.box
    (fun u hu => sol.solves z hx u ⟨prior.past.nonneg.trans hu.1,hu.2.trans stop⟩)
    (fun _ _ => speed _)

theorem orbit_voltage (X : Obs) (z : Y) (u : ℝ) :
    V X (z,u) = (orbit X z u).1 - val cut := by
  rw [val_cut]
  exact (add_sub_cancel_right _ _).symm

theorem Run.advance (prior : Run J X z a b) (sol : Evolves J X) (hx : z ∈ HH.unionBox D)
    (ok : b.slabOK dt t v = true) (speed : ∀ y, t.Holds y → v.Holds (field J y))
    (stop : a+val dt ≤ 19) : Run J X z (a+val dt) (b.move dt v) := by
  simp only [B.slabOK,Bool.and_eq_true,decide_eq_true_eq] at ok
  obtain ⟨bounds,final⟩ := prior.enclose sol hx ok.1 speed stop
  refine ⟨.step prior.past (le_add_of_nonneg_right (B.dt_pos ok.1).le) ?_, final⟩
  rcases ok.2 with above | below | fall | ⟨rise,side⟩
  · left
    intro u hu
    simp only [orbit_voltage]
    exact sub_pos.mpr ((val_lt.mpr above).trans_le (bounds u hu).1.1.1)
  · right; left
    intro u hu
    simp only [orbit_voltage]
    exact sub_neg.mpr ((bounds u hu).1.1.2.trans_lt (val_lt.mpr below))
  · right; right; left
    intro u hu
    exact (bounds u hu).2.1.2.trans_lt ((val_lt.mpr fall).trans_eq val_zero)
  · right; right; right
    refine ⟨val v.u.lo, val_pos.mpr rise, fun u hu => (bounds u hu).2.1.1, ?_⟩
    rcases side with l | r
    · left
      simp only [orbit_voltage]
      exact sub_nonneg.mpr ((val_le.mpr l).trans prior.box.1.1)
    · right
      simp only [orbit_voltage]
      exact sub_neg.mpr (final.1.2.trans_lt (val_lt.mpr r))

end HHBox
#print axioms HHBox.B.tube
#print axioms HHBox.Run.enclose
#print axioms HHBox.Run.advance

````

### `formal/Unchart.lean`

````lean
<!-- R6 formal/Unchart.lean 3283 c2cec97841831575514842ee568c83ef7ebffa04c9507e7ce123be7a8eb63b46 -->
import Rows

/-!
# Global inverse chart and uniqueness on the observation strip

The three exact projection rows read the normalized chart coordinates of
any physical state relative to physical zero in the chart. These formulas
also recover the numerical initial point from the solution of its physical
initial value problem. No coordinates or derivatives obtained by numerical
inversion are used.
-/
noncomputable section
namespace HHHit
open Set HHSection HHGeometry

/-- Physical state to coordinates (u − 4.5, c₁, s, ζ). -/
def unchart (z : State) : State :=
  (z.1 - 9/2, (linear rowA z - linear rowA (physical 0)) / 1000000000000,
   (linear rowB z - linear rowB (physical 0)) / 2800000000,
   (linear rowC z - linear rowC (physical 0)) / 1000000)

theorem unchart_cont : Continuous unchart := by
  unfold unchart linear
  fun_prop

theorem unchart_physical (z : State) : unchart (physical z) = z := by
  refine Prod.ext ?_ (Prod.ext ?_ (Prod.ext ?_ ?_))
  · exact add_sub_cancel_right z.1 (9/2)
  · change output rowA z / 1000000000000 = z.2.1
    rw [rowA_ok]
    ring
  · change output rowB z / 2800000000 = z.2.2.1
    linarith only [rowB_ok z]
  · change output rowC z / 1000000 = z.2.2.2
    rw [rowC_ok]
    ring

set_option maxHeartbeats 1000000 in
theorem physical_unchart (z : State) : physical (unchart z) = z := by
  refine Prod.ext ?_ (Prod.ext ?_ (Prod.ext ?_ ?_))
  · exact sub_add_cancel z.1 (9/2)
  all_goals
    simp [physical, unchart, linear, gates, raw, dot, origin, basis, rowA, rowB, rowC]
    ring

/-- All solution families agree on the closed strip. They may differ elsewhere. -/
theorem evolves_eq {J : ℝ} {X Y : Obs} (h : Evolves J X) (k : Evolves J Y)
    {x : HHSection.Y} (hx : x ∈ HH.unionBox HHSection.D)
    {t : ℝ} (ht : t ∈ Set.Icc (0:ℝ) 19) : X (x,t) = Y (x,t) := by
  let f := orbit X x
  let g := orbit Y x
  have cf : ContinuousOn f (Icc 0 19) :=
    fun u hu => (h.solves x hx u hu).continuousAt.continuousWithinAt
  have cg : ContinuousOn g (Icc 0 19) :=
    fun u hu => (k.solves x hx u hu).continuousAt.continuousWithinAt
  have hc := (isCompact_Icc.image_of_continuousOn cf).union
    (isCompact_Icc.image_of_continuousOn cg)
  obtain ⟨K,bound⟩ := LocallyLipschitzOn.exists_lipschitzOnWith_of_compact hc
    (field_C1 J).locallyLipschitz.locallyLipschitzOn
  let d := fun u => f u - g u
  let e := fun u => field J (f u) - field J (g u)
  have de (u : ℝ) (hu : u ∈ Icc 0 19) : HasDerivAt d (e u) u :=
    (h.solves x hx u hu).sub (k.solves x hx u hu)
  have small : ∀ u ∈ Ico 0 19, ‖e u‖ ≤ (K:ℝ) * ‖d u‖ := by
    intro u hu
    have hu' := Ico_subset_Icc_self hu
    have r := bound.dist_le_mul _ (Or.inl ⟨u,hu',rfl⟩) _ (Or.inr ⟨u,hu',rfl⟩)
    simpa only [d,e,dist_eq_norm] using r
  have zero : d 0 = 0 := by simp [d,f,g,orbit,h.start x hx,k.start x hx]
  have eq := eq_zero_of_abs_deriv_le_mul_abs_self_of_eq_zero_right
    (f := d) (f' := e) (fun u hu => (de u hu).continuousAt.continuousWithinAt)
    (fun u hu => (de u (Ico_subset_Icc_self hu)).hasDerivWithinAt)
    zero small t ht
  exact physical_inj (sub_eq_zero.mp eq)

end HHHit
#print axioms HHHit.unchart_cont
#print axioms HHHit.unchart_physical
#print axioms HHHit.physical_unchart
#print axioms HHHit.evolves_eq

````

### `formal/Vel.lean`

````lean
<!-- R6 formal/Vel.lean 3279 a4d9d7d967269ba58a67bbbd7a9aaac5bc117e25b12dd98e792b4fd8307b3d74 -->
import Block
import Exponent

/-! # An integer enclosure of the four physical HH derivatives -/
namespace HHBox
open Real
namespace I

/-- Exact integer constant in the dyadic grid. -/
def z (k : ℤ) := pt (k*S)
theorem hz (k : ℤ) : (z k).Holds k := by
  have h := hpt (k*S)
  rw [val,Int.cast_mul,mul_div_cancel_right₀ _ cast_S_pos.ne'] at h
  exact h

def square (a : I) := a.mul a
theorem hsquare {a : I} {x : ℝ} (h : a.Holds x) :
    a.square.Holds (x^2) := by rw [sq]; exact hmul h h

def arg (u : I) (k : ℤ) := ((z k).sub u).div (z 10)
theorem harg {u : I} {v : ℝ} (h : u.Holds v) (k : ℤ) :
    (u.arg k).Holds (((k:ℝ)-v)/10) := by
  simpa only [arg,Int.cast_ofNat] using hdiv (hsub (hz k) h) (hz 10) (by decide +kernel)

def invArg (u : I) (k : ℤ) := u.neg.div (z k)
theorem hinvArg {u : I} {v : ℝ} (h : u.Holds v) (k : ℤ) (hk : 0 < k) :
    (u.invArg k).Holds (-v/(k:ℝ)) := hdiv (hneg h) (hz k) (mul_pos hk S_pos)

end I

def velOK (b : B) : Bool :=
  let u := b.u
  (u.arg 25).psiOK && (u.arg 10).psiOK &&
  (u.invArg 18).exOK && (u.invArg 80).exOK &&
  (u.invArg 20).exOK && (u.arg 30).exOK &&
  decide (0 < ((I.pt S).add (u.arg 30).ex).lo)

def vel (j : I) (b : B) : B :=
  let u := b.u
  let m := b.m
  let n := b.n
  let h := b.h
  let one := I.pt S
  let na := (((I.z 120).mul (m.square.mul m)).mul h).mul ((I.z 115).sub u)
  let k := ((I.z 36).mul n.square.square).mul (u.add (I.z 12))
  let leak := (I.frac 3 10).mul ((I.frac 10613 1000).sub u)
  let mp := (u.arg 25).psi.mul (one.sub m)
  let mq := ((I.z 4).mul (u.invArg 18).ex).mul m
  let np := ((u.arg 10).psi.div (I.z 10)).mul (one.sub n)
  let nq := ((u.invArg 80).ex.mul n).div (I.z 8)
  let hp := ((I.frac 7 100).mul (u.invArg 20).ex).mul (one.sub h)
  let hq := h.div (one.add (u.arg 30).ex)
  ⟨((j.add na).sub k).add leak,mp.sub mq,np.sub nq,hp.sub hq⟩

open I in
set_option maxHeartbeats 1000000 in
theorem vel_sound {J : ℝ} {j : I} {b : B} (hj : j.Holds J) (ok : velOK b = true)
    (y : HHHit.State) (hy : b.Holds y) : (vel j b).Holds (HHHit.field J y) := by
  simp only [velOK,Bool.and_eq_true,decide_eq_true_eq] at ok
  obtain ⟨⟨⟨⟨⟨⟨am,an⟩,bm⟩,bn⟩,ah⟩,bh⟩,de⟩ := ok
  obtain ⟨u,m,n,h⟩ := hy
  have h₀ := hpsi (harg u 25) am
  have h₁ := hpsi (harg u 10) an
  have h₂ := hex (hinvArg u 18 (by decide)) bm
  have h₃ := hex (hinvArg u 80 (by decide)) bn
  have h₄ := hex (hinvArg u 20 (by decide)) ah
  have h₅ := hex (harg u 30) bh
  have m3 := hmul (hsquare m) m
  rw [← pow_succ] at m3
  have n4 := hsquare (hsquare n)
  rw [← pow_mul] at n4
  have na := hmul (hmul (hmul (hz 120) m3) h) (hsub (hz 115) u)
  have k := hmul (hmul (hz 36) n4) (hadd u (hz 12))
  have leak := hmul (hfrac 3 10 (by decide)) (hsub (hfrac 10613 1000 (by decide)) u)
  have hu := hadd (hsub (hadd hj na) k) leak
  have hm := hsub (hmul h₀ (hsub ptUnit m)) (hmul (hmul (hz 4) h₂) m)
  have hn := hsub (hmul (hdiv h₁ (hz 10) (by decide +kernel)) (hsub ptUnit n))
      (hdiv (hmul h₃ n) (hz 8) (by decide +kernel))
  have hh := hsub (hmul (hmul (hfrac 7 100 (by decide)) h₄) (hsub ptUnit h))
      (hdiv h (hadd ptUnit h₅) de)
  simp only [Int.cast_ofNat] at hu hm hn hh
  exact ⟨hu,hm,hn,hh⟩

end HHBox
#print axioms HHBox.vel_sound

````

### `formal/VelChecks.lean`

````lean
<!-- R6 formal/VelChecks.lean 4312 f4cc8a74d3c0b408968a208655f546107c292a42147c49f9f3783200f16cce57 -->
import Vel

/-! # Kernel regression checks for shifted rate formulas -/
namespace HHBox
open Real

/-- These two denominators are removable, and both transitions
    through zero must yield an extremely small enclosure. -/
def singularGuard (a : I) : Bool :=
  a.psiOK && a.exOK &&
  decide (S - 2048 ≤ a.psi.lo ∧ a.psi.hi ≤ S + 2048 ∧ S - 16384 ≤ a.ex.lo ∧ a.ex.hi ≤ S + 16384)

def sharpGuard (a : I) : Bool :=
  a.psiOK && a.exOK &&
  decide (0 < a.ex.lo ∧ 0 < a.psi.lo ∧ a.ex.hi - a.ex.lo ≤ 150000 ∧
    a.psi.hi - a.psi.lo ≤ 150000)

theorem near_singularity : singularGuard ⟨-1,1⟩ = true := by decide +kernel
theorem rate_precision :
    sharpGuard (.frac 4 1) = true ∧ sharpGuard (.frac (-4) 1) = true ∧
    sharpGuard (.frac 0 1) = true ∧ sharpGuard (.frac (-7) 18) = true := by decide +kernel
theorem domain_edges :
    (I.frac 16 1).psiOK = true ∧ (I.frac (-16) 1).psiOK = true ∧
    (I.pt (16*S+1)).exOK = false ∧ (I.pt (-16*S-1)).psiOK = false := by decide +kernel

/-- Analytic result on a whole neighborhood of the point singularity. -/
theorem sharp_at_zero (x : ℝ) (h : |x| ≤ 1 / (S:ℝ)) :
    |HHHit.psi x - 1| ≤ 2048 / (S:ℝ) ∧ |exp x - 1| ≤ 16384 / (S:ℝ) := by
  let a : I := ⟨-1,1⟩
  have hx : a.Holds x := by
    simpa only [a,I.Holds,val,Int.cast_neg,Int.cast_one,neg_div] using abs_le.mp h
  have ok : singularGuard a = true := near_singularity
  simp only [singularGuard,Bool.and_eq_true,decide_eq_true_eq] at ok
  have hp := I.hpsi hx ok.1.1
  have he := I.hex hx ok.1.2
  have hl := (val_le.mpr ok.2.1).trans hp.1
  have hu := hp.2.trans (val_le.mpr ok.2.2.1)
  have el := (val_le.mpr ok.2.2.2.1).trans he.1
  have eu := he.2.trans (val_le.mpr ok.2.2.2.2)
  norm_num [val,S] at hl hu el eu ⊢
  constructor <;> rw [abs_le] <;> constructor <;> linarith

/-- Boxes spanning the activation singularities, with gate values 1/2. -/
def crossingBox (k : ℤ) : B :=
  ⟨⟨(I.frac (100*k-1) 100).lo,(I.frac (100*k+1) 100).hi⟩,
    I.frac 1 2,I.frac 1 2,I.frac 1 2⟩

def driveRange : I := ⟨0,10*S⟩

theorem span10 :
    velOK (crossingBox 10) = true ∧
    let v := vel driveRange (crossingBox 10)
    0 < v.u.lo ∧ v.m.hi < 0 ∧ v.n.hi < 0 ∧ v.h.hi < 0 := by decide +kernel

theorem span25 :
    velOK (crossingBox 25) = true ∧
    let v := vel driveRange (crossingBox 25)
    0 < v.u.lo ∧ 0 < v.m.lo ∧ 0 < v.n.lo ∧ v.h.hi < 0 := by decide +kernel

theorem crossing {u : ℝ} {k : ℤ} (h : |u - k| ≤ 1/100) :
    (crossingBox k).Holds (u,1/2,1/2,1/2) := by
  have half : (I.frac 1 2).Holds (1/2) := by
    simpa only [Int.cast_one,Int.cast_ofNat] using I.hfrac 1 2 (by decide)
  refine ⟨⟨?_,?_⟩,half,half,half⟩
  · apply (I.hfrac (100*k-1) 100 (by decide)).1.trans
    push_cast
    linarith [(abs_le.mp h).1]
  · apply le_trans _ (I.hfrac (100*k+1) 100 (by decide)).2
    push_cast
    linarith [(abs_le.mp h).2]

theorem driveRange_holds {J : ℝ} (h : J ∈ Set.Icc (0:ℝ) 10) : driveRange.Holds J := by
  norm_num [I.Holds,driveRange,val,S]
  exact h

theorem signs10 {J u : ℝ} (hj : J ∈ Set.Icc (0:ℝ) 10) (hu : |u-10| ≤ 1/100) :
    let v := HHHit.field J (u,1/2,1/2,1/2)
    0 < v.1 ∧ v.2.1 < 0 ∧ v.2.2.1 < 0 ∧ v.2.2.2 < 0 := by
  have hx := crossing (k := 10) (u := u) (by norm_num; exact hu)
  obtain ⟨o,lu,hm,hn,hh⟩ := span10
  obtain ⟨a,b,c,d⟩ := vel_sound (driveRange_holds hj) o _ hx
  rw [← val_zero]
  exact ⟨(val_lt.mpr lu).trans_le a.1,b.2.trans_lt (val_lt.mpr hm),
    c.2.trans_lt (val_lt.mpr hn),d.2.trans_lt (val_lt.mpr hh)⟩

theorem signs25 {J u : ℝ} (hj : J ∈ Set.Icc (0:ℝ) 10) (hu : |u-25| ≤ 1/100) :
    let v := HHHit.field J (u,1/2,1/2,1/2)
    0 < v.1 ∧ 0 < v.2.1 ∧ 0 < v.2.2.1 ∧ v.2.2.2 < 0 := by
  have hx := crossing (k := 25) (u := u) (by norm_num; exact hu)
  obtain ⟨o,lu,hm,hn,hh⟩ := span25
  obtain ⟨a,b,c,d⟩ := vel_sound (driveRange_holds hj) o _ hx
  rw [← val_zero]
  exact ⟨(val_lt.mpr lu).trans_le a.1,(val_lt.mpr hm).trans_le b.1,
    (val_lt.mpr hn).trans_le c.1,d.2.trans_lt (val_lt.mpr hh)⟩

end HHBox
#print axioms HHBox.near_singularity
#print axioms HHBox.rate_precision
#print axioms HHBox.domain_edges
#print axioms HHBox.sharp_at_zero
#print axioms HHBox.signs10
#print axioms HHBox.signs25

````

### `formal/Walk.lean`

````lean
<!-- R6 formal/Walk.lean 4450 b692080ec8ea6dec1b8dc90022eab52b361373cabe1ba8e97aa7b83f1d48470d -->
import Tube
import Vel
import Flow
import ChainExists
import Stitch
import Input

/-!
# Reducing the analytic obligations to dyadic steps

All lengths, boxes and comparisons in the executable part are integers.
The current is an interval parameter fixed along each trajectory. The
replay accepts an explicit next box, so successive checks can be reduced
separately without expanding the entire computation.
-/
namespace HHBox
open HHHit HHSection HHTiles

def I.subset (i k : I) : Bool := decide (k.lo ≤ i.lo ∧ i.hi ≤ k.hi)
def B.subset (b t : B) : Bool :=
  b.u.subset t.u && b.m.subset t.m && b.n.subset t.n && b.h.subset t.h

theorem I.enlarge {i k : I} {x : ℝ} (h : i.Holds x) (ok : i.subset k = true) :
    k.Holds x := by
  simp only [subset,decide_eq_true_eq] at ok
  exact ⟨(val_le.mpr ok.1).trans h.1,h.2.trans (val_le.mpr ok.2)⟩

theorem B.enlarge {b t : B} {z : State} (h : b.Holds z) (ok : b.subset t = true) :
    t.Holds z := by
  simp only [subset,Bool.and_eq_true] at ok
  exact ⟨I.enlarge h.1 ok.1.1.1,I.enlarge h.2.1 ok.1.1.2,
    I.enlarge h.2.2.1 ok.1.2,I.enlarge h.2.2.2 ok.2⟩

/-- The intended wide trace has a current interval of radius 22/10^8.
Rounding to the dyadic grid always goes outwards. -/
def drives : I :=
  ⟨(I.frac 78575825203 10000000000).lo,(I.frac 78575829603 10000000000).hi⟩

def band (J : ℝ) : Prop := |J - 78575827403 / 10^10| ≤ 22 / 10^8

theorem band.wide {J : ℝ} (h : band J) : Wide J :=
  h.trans (by norm_num : (22:ℝ) / 10^8 ≤ 1/1000)

theorem band.holds {J : ℝ} (h : band J) : drives.Holds J := by
  obtain ⟨hl,hu⟩ := abs_le.mp h
  refine ⟨(I.hfrac 78575825203 10000000000 (by decide)).1.trans ?_,
    LE.le.trans ?_ (I.hfrac 78575829603 10000000000 (by decide)).2⟩ <;>
    push_cast <;> linarith

def fullZ : I := ⟨-S,S⟩
theorem fullZ_holds {p : Y} (hp : p ∈ cube) : fullZ.Holds p.2.2 := by
  simpa only [I.Holds,fullZ,val_neg,val_one] using
    (show (-1:ℝ) ≤ p.2.2 ∧ p.2.2 ≤ 1 from hp.2.2)

theorem before19 {a dt : Int} (h : a + dt ≤ 19*S) : val a + val dt ≤ 19 := by
  rw [← val_add]
  have e := val_le.mpr h
  rwa [show val (19*S) = 19 by norm_num [val,S]] at e

structure Leg where
  dt : Int
  tube : B
  next : B

def Leg.check (l : Leg) (j : I) (a : Int) (b : B) : Bool :=
  let v := vel j l.tube
  velOK l.tube && decide (a + l.dt ≤ 19*S) &&
    b.slabOK l.dt l.tube v && (b.move l.dt v).subset l.next

variable {J : ℝ} {X : Obs} {x : Y} {a : Int} {b : B} {j : I} {l : Leg}

theorem Leg.sound (sol : Evolves J X) (hx : x ∈ HH.unionBox D)
    (hj : j.Holds J) (prior : Run J X x (val a) b) (ok : l.check j a b = true) :
    Run J X x (val (a+l.dt)) l.next := by
  simp only [check,Bool.and_eq_true,decide_eq_true_eq] at ok
  have r := prior.advance sol hx ok.1.2 (vel_sound hj ok.1.1.1) (before19 ok.1.1.2)
  rw [val_add]
  exact ⟨r.past,B.enlarge r.box ok.2⟩

/-- One dyadic cut is a cover even at the cut and with no hypothesis
about which side of the cut the exact trajectory belongs to. -/
def I.lower (d : I) (m : Int) : I := ⟨d.lo,m⟩
def I.upper (d : I) (m : Int) : I := ⟨m,d.hi⟩

theorem I.sides {d : I} {u : ℝ} (h : d.Holds u) (m : Int) :
    (d.lower m).Holds u ∨ (d.upper m).Holds u := by
  rcases le_total u (val m) with hl|hu
  · exact Or.inl ⟨h.1,hl⟩
  · exact Or.inr ⟨hu,h.2⟩

inductive Axis where
  | voltage | m | n | h

def B.map (b : B) (k : Axis) (f : I → I) : B :=
  match k with
  | .voltage => {b with u := f b.u}
  | .m => {b with m := f b.m}
  | .n => {b with n := f b.n}
  | .h => {b with h := f b.h}

theorem B.sides {y : State} (h : b.Holds y) (k : Axis) (m : Int) :
    (b.map k (·.lower m)).Holds y ∨ (b.map k (·.upper m)).Holds y := by
  obtain ⟨hu,hm,hn,hh⟩ := h
  cases k
  · exact (I.sides hu m).imp (fun l => ⟨l,hm,hn,hh⟩) (fun u => ⟨u,hm,hn,hh⟩)
  · exact (I.sides hm m).imp (fun l => ⟨hu,l,hn,hh⟩) (fun u => ⟨hu,u,hn,hh⟩)
  · exact (I.sides hn m).imp (fun l => ⟨hu,hm,l,hh⟩) (fun u => ⟨hu,hm,u,hh⟩)
  · exact (I.sides hh m).imp (fun l => ⟨hu,hm,hn,l⟩) (fun u => ⟨hu,hm,hn,u⟩)

theorem launch {i : Bool} {p : Y} {r : Rect} {z : I}
    (sol : Evolves J X) (hp : p ∈ cube) (hr : r.has p) (hz : z.Holds p.2.2) :
    Run J X (strip i p) (val 0) (input i r z) := by
  rw [val_zero]
  exact Run.start sol (HH.boxSub i ⟨p,hp,rfl⟩) (input_holds hr hz)

end HHBox
#print axioms HHBox.Leg.sound
#print axioms HHBox.launch

````

### `formal/Width.lean`

````lean
<!-- R6 formal/Width.lean 9500 47b4429820814b8f0a7e6dbfe4fc6335da529029fb78b3fc0dd2313272b77df8 -->
import Certificate
import Growth
import WidthEnd

/-!
# A complexity obstruction for direct interval steps

The bound here applies only to Plan.check. A certified moving frame,
correlated coordinates or signed face tests change the enclosure rule
and need not have this defect. The growth proved in Growth.lean concerns
the interval representation, and says nothing about dynamical instability.
-/
namespace HHBox
open Real HHHit HHTiles HHSection

/-- Maximum sum of terminal branches when only m splits count.
At a split in any other coordinate choose the larger side. -/
def Plan.mLeaves : Plan → Nat
  | .finish _ _ => 1
  | .step _ p => p.mLeaves
  | .current _ l r => max l.mLeaves r.mLeaves
  | .space k _ l r =>
    match k with
    | .m => l.mLeaves + r.mLeaves
    | _ => max l.mLeaves r.mLeaves

/-- Maximum number of m splits on one path. -/
def Plan.mDepth : Plan → Nat
  | .finish _ _ => 0
  | .step _ p => p.mDepth
  | .current _ l r => max l.mDepth r.mDepth
  | .space k _ l r =>
    match k with
    | .m => max l.mDepth r.mDepth + 1
    | _ => max l.mDepth r.mDepth

theorem Plan.count (p : Plan) :
    p.mLeaves ≤ p.leaves ∧ p.mLeaves ≤ 2 ^ p.mDepth := by
  have both {l r : Plan}
      (hl : l.mLeaves ≤ l.leaves ∧ l.mLeaves ≤ 2 ^ l.mDepth)
      (hr : r.mLeaves ≤ r.leaves ∧ r.mLeaves ≤ 2 ^ r.mDepth) :
      max l.mLeaves r.mLeaves ≤ l.leaves + r.leaves ∧
      max l.mLeaves r.mLeaves ≤ 2 ^ max l.mDepth r.mDepth := by
    exact ⟨max_le (hl.1.trans (Nat.le_add_right _ _)) (hr.1.trans (Nat.le_add_left _ _)),
      max_le (hl.2.trans (Nat.pow_le_pow_right (by decide) (le_max_left _ _)))
        (hr.2.trans (Nat.pow_le_pow_right (by decide) (le_max_right _ _)))⟩
  induction p with
  | finish => exact ⟨le_rfl,le_rfl⟩
  | step _ _ ih => exact ih
  | current _ _ _ ih jh => exact both ih jh
  | space k _ l r ih jh =>
    have h := both ih jh
    cases k
    · exact h
    · refine ⟨Nat.add_le_add ih.1 jh.1,?_⟩
      simp only [Plan.mDepth,Plan.mLeaves,pow_succ,Nat.mul_two]
      exact Nat.add_le_add ((le_max_left _ _).trans h.2) ((le_max_right _ _).trans h.2)
    · exact h
    · exact h

private noncomputable def cap (e : Bounds) : ℝ :=
  (((e.ch:ℝ)-e.cl) / 1000000000000) / 7000000000000

private theorem extent {e : Bounds} {i : Bool} {k : Part}
    (pass : e.pass i k = true) : 0 ≤ (e.ch:ℝ) - e.cl ∧ (e.ch:ℝ) - e.cl ≤ 2000000 := by
  simp only [HHTiles.Bounds.pass,Bool.and_eq_true,decide_eq_true_eq] at pass
  have o := pass.1.1.1.2.2.1
  have lo := pass.1.1.2.2.2.1
  have hi := pass.1.1.2.2.2.2
  have tot : e.ch - e.cl ≤ 2000000 := by omega
  exact ⟨sub_nonneg.mpr (Int.cast_le.mpr o),by exact_mod_cast tot⟩

private theorem cap_nonneg {e : Bounds} {i : Bool} {k : Part}
    (pass : e.pass i k = true) : 0 ≤ cap e := by
  unfold cap
  exact div_nonneg (div_nonneg (extent pass).1 (by norm_num)) (by norm_num)

private theorem monotone_cap {c : ℝ} (cc : 0 ≤ c) {a b : Nat} (h : a ≤ b) : (a:ℝ)*c ≤ (b:ℝ)*c :=
  mul_le_mul_of_nonneg_right (by exact_mod_cast h) cc

private theorem same_m {c : ℝ} (cc : 0 ≤ c) {a : Int} {b u : B} {l r : Plan} (eq : b.m = u.m)
    (h : mass a u ≤ (l.mLeaves:ℝ)*c) :
    mass a b ≤ ((max l.mLeaves r.mLeaves : Nat):ℝ)*c := by
  rw [show mass a b = mass a u by rw [mass,mass,eq]]
  exact h.trans (monotone_cap cc (le_max_left _ _))

private theorem terminal_mass {e : Bounds} {i : Bool} {k : Part} {b t v : B} {a dt : Int}
    (ord : b.ordered = true) (ok : b.lastOK a dt t v e = true) (pass : e.pass i k = true) :
    mass a b ≤ cap e := by
  have start := B.point ord
  have time := (end_small start ok pass).1
  have small : b.m.diam ≤ ((e.ch:ℝ) - e.cl)/1000000000000 := by
    unfold I.diam
    linarith only [end_extent start ok,start.2.2.1.1,start.2.2.1.2,
      start.2.2.2.1,start.2.2.2.2]
  have h : (7000000000000:ℝ) ≤ exp (99/50 * val a) :=
    growth_15.trans (exp_le_exp.mpr (mul_le_mul_of_nonneg_left time (by norm_num)))
  rw [mass,neg_mul,exp_neg,inv_mul_eq_div]
  exact (div_le_div_of_nonneg_right small (exp_pos _).le).trans
    (div_le_div_of_nonneg_left (div_nonneg (extent pass).1 (by norm_num)) (by norm_num) h)

open Plan in
private theorem plan_mass {e : Bounds} {i : Bool} {k : Part} {J : ℝ}
    (pass : e.pass i k = true) {p : Plan} {a : Int} {j : I} {b : B}
    (hj : j.Holds J) (ok : p.check e j a b = true) :
    mass a b ≤ (p.mLeaves:ℝ)*cap e := by
  have cc := cap_nonneg pass
  induction p generalizing a j b with
  | finish dt t =>
    simp only [check,Bool.and_eq_true] at ok
    simpa only [mLeaves,Nat.cast_one,one_mul] using terminal_mass ok.1.1.1 ok.2 pass
  | step l r ih =>
    simp only [check,Bool.and_eq_true] at ok
    exact (Leg.mass_step ok.1.1 hj ok.1.2).trans (ih hj ok.2)
  | current d l r ih jh =>
    simp only [check,Bool.and_eq_true] at ok
    rcases I.sides hj d with hl | hr
    · exact (ih hl ok.1.2).trans (monotone_cap cc (le_max_left l.mLeaves r.mLeaves))
    · exact (jh hr ok.2).trans (monotone_cap cc (le_max_right l.mLeaves r.mLeaves))
  | space axis d l r ih jh =>
    simp only [check,Bool.and_eq_true] at ok
    have hl := ih hj ok.1.2
    have hr := jh hj ok.2
    cases axis
    · exact same_m cc (l := l) (r := r) rfl hl
    · simp only [mLeaves,Nat.cast_add,add_mul]
      have add := add_le_add hl hr
      simp only [mass,B.map,I.diam,I.lower,I.upper] at add ⊢
      linarith only [add]
    · exact same_m cc (l := l) (r := r) rfl hl
    · exact same_m cc (l := l) (r := r) rfl hl

def Start.leaves : Start → Nat
  | .launch p => p.leaves
  | .divide _ l r => l.leaves + r.leaves


/-- Count all initial splits in ζ and only subsequent splits in m. -/
def Start.mLeaves : Start → Nat
  | .launch p => p.mLeaves
  | .divide _ l r => l.mLeaves + r.mLeaves

def Start.mDepth : Start → Nat
  | .launch p => p.mDepth
  | .divide _ l r => max l.mDepth r.mDepth + 1

theorem Start.count (s : Start) :
    s.mLeaves ≤ s.leaves ∧ s.mLeaves ≤ 2 ^ s.mDepth := by
  induction s with
  | launch plan => exact plan.count
  | divide _ l r hl hr =>
    refine ⟨Nat.add_le_add hl.1 hr.1,?_⟩
    simp only [Start.mDepth,Start.mLeaves,pow_succ,Nat.mul_two]
    exact Nat.add_le_add
      (hl.2.trans (Nat.pow_le_pow_right (by decide) (le_max_left _ _)))
      (hr.2.trans (Nat.pow_le_pow_right (by decide) (le_max_right _ _)))

variable {e : Bounds} {i : Bool} {k : Part} {J : ℝ} {j : I} {w : Start} {r : Rect} {p : Y}

private theorem start_mass (hp : p ∈ cube) (hr : r.has p) (pass : e.pass i k = true)
    (hj : j.Holds J) {z : I} (ok : w.check e j i r z = true) :
    99 / 10^8 * (val z.hi - val z.lo) ≤ (w.mLeaves:ℝ)*cap e := by
  induction w generalizing z with
  | launch plan =>
    rw [Start.check] at ok
    by_cases hz : z.lo ≤ z.hi
    · have h := plan_mass pass hj ok
      rw [mass,val_zero,mul_zero,exp_zero,one_mul] at h
      exact (start_z (i := i) hp hr hz).trans h
    · exact le_trans (mul_nonpos_of_nonneg_of_nonpos (by norm_num)
        (sub_nonpos.mpr (val_le.mpr (le_of_not_ge hz))))
        (mul_nonneg (Nat.cast_nonneg _) (cap_nonneg pass))
  | divide m l r hl hr =>
    simp only [Start.check,Bool.and_eq_true] at ok
    have hlo := hl ok.1
    have hhi := hr ok.2
    simp only [I.lower,I.upper,Start.mLeaves,Nat.cast_add] at hlo hhi ⊢
    linarith only [hlo,hhi]

/-- A sharper estimate for the actual observed transverse width of one tile. -/
theorem Start.mCost (hp : p ∈ cube) (hr : r.has p)
    (pass : e.pass i k = true) (hj : j.Holds J) (ok : w.check e j i r fullZ = true) :
    13860000000000000000 ≤ (w.mLeaves : ℝ) * ((e.ch:ℝ) - e.cl) := by
  have h := start_mass hp hr pass hj ok
  simp only [fullZ,val_neg,val_one,cap] at h
  linarith only [h]

theorem Start.cost (hp : p ∈ cube) (hr : r.has p)
    (pass : e.pass i k = true) (hj : j.Holds J) (ok : w.check e j i r fullZ = true) :
    13860000000000000000 ≤ (w.leaves : ℝ) * ((e.ch:ℝ) - e.cl) :=
  (Start.mCost hp hr pass hj ok).trans
    (mul_le_mul_of_nonneg_right (Nat.cast_le.mpr w.count.1) (extent pass).1)

/-- Each input tile would require at least 6.93 trillion terminal leaves,
and some path would have at least 43 splits counting only the initial
ζ divisions and subsequent m divisions. Refining the time grid does
not remove this obstruction. -/
theorem Start.obstruction (hp : p ∈ cube) (hr : r.has p)
    (pass : e.pass i k = true) (hj : j.Holds J) (ok : w.check e j i r fullZ = true) :
    6930000000000 ≤ w.leaves ∧ 43 ≤ w.mDepth := by
  have h := (Start.mCost hp hr pass hj ok).trans
    (mul_le_mul_of_nonneg_left (extent pass).2 (Nat.cast_nonneg _))
  have h' : 6930000000000 ≤ w.mLeaves := by
    have : (6930000000000:ℝ) ≤ (w.mLeaves:ℝ) := by linarith only [h]
    exact_mod_cast this
  refine ⟨h'.trans w.count.1,?_⟩
  by_contra! small
  have low := (h'.trans w.count.2).trans
    (Nat.pow_le_pow_right (by decide : 0 < 2) (show w.mDepth ≤ 42 by omega))
  exact (by decide : ¬6930000000000 ≤ (2:ℕ)^42) low

/-- If initial ζ was not divided, these cuts must be m splits. -/
theorem Plan.obstruction (hp : p ∈ cube) (hr : r.has p) {plan : Plan}
    (pass : e.pass i k = true) (hj : j.Holds J)
    (ok : plan.check e j 0 (input i r fullZ) = true) :
    6930000000000 ≤ plan.leaves ∧ 43 ≤ plan.mDepth :=
  Start.obstruction (w := .launch plan) hp hr pass hj ok

end HHBox
#print axioms HHBox.Start.cost
#print axioms HHBox.Start.obstruction
#print axioms HHBox.Plan.obstruction

````

### `formal/WidthEnd.lean`

````lean
<!-- R6 formal/WidthEnd.lean 4169 f69af5c3aa7377ae5fa0992605bcc72c5fc88fcdf00e21dbcf894b2f2d5592a4 -->
import Walk
import Last

/-!
# Necessary terminal precision for a rectangular certificate

The third projection is linear in m, n and h and has large coefficients
of mixed signs. Since the projection test checks a full box, we can
evaluate it at two opposite corners even though neither corner need be
reached by the dynamics. This bounds the three admissible widths jointly.
-/
namespace HHBox
open HHHit HHSection HHTiles

variable {e : Bounds} {b t v : B} {a dt : Int} {y : State}

/-- In units of 10⁻¹² for the target and physical gate units for the source. -/
theorem end_extent (hy : b.Holds y) (ok : b.lastOK a dt t v e = true) :
    1000000000000 * (val b.m.hi - val b.m.lo) +
    260000000000 * (val b.n.hi - val b.n.lo) +
    15000000000 * (val b.h.hi - val b.h.lo) ≤ (e.ch:ℝ) - e.cl := by
  simp only [B.lastOK,B.stepOK,exitCheck,Bool.and_eq_true] at ok
  have bsub := ok.1.1.1.2
  have cutC := ok.2.1.2
  have hm := hy.2.1.1.trans hy.2.1.2
  have hn := hy.2.2.1.1.trans hy.2.2.1.2
  have hh := hy.2.2.2.1.trans hy.2.2.2.2
  have side (z : State) (hz : b.Holds z) :
      (e.cl:ℝ) ≤ outC.real z ∧ outC.real z ≤ e.ch :=
    within_sound (OutRow.holds (c := outC) (by decide +kernel) (B.mono hz bsub).holds) cutC
  have high := (side (y.1,val b.m.hi,val b.n.lo,val b.h.hi)
    ⟨hy.1,⟨hm,le_rfl⟩,⟨le_rfl,hn⟩,⟨hh,le_rfl⟩⟩).2
  have low := (side (y.1,val b.m.lo,val b.n.hi,val b.h.lo)
    ⟨hy.1,⟨le_rfl,hm⟩,⟨hn,le_rfl⟩,⟨le_rfl,hh⟩⟩).1
  norm_num [OutRow.real,outC,Quotient.real] at high low
  linarith only [hm,hn,hh,high,low]

theorem end_small {i : Bool} {k : HHTiles.Part} (hy : b.Holds y)
    (ok : b.lastOK a dt t v e = true) (pass : e.pass i k = true) :
    15 ≤ val a ∧ val b.m.hi - val b.m.lo ≤ 2 / 10^6 := by
  have extent := end_extent hy ok
  simp only [B.lastOK,Bool.and_eq_true] at ok
  have d := B.dt_pos ok.1.1
  have sub := ok.1.1
  simp only [B.stepOK,Bool.and_eq_true] at sub
  have time : (I.mk a (a+dt)).Holds (val a) :=
    ⟨le_rfl,by simpa only [val_add] using le_add_of_nonneg_right (a := val a) d.le⟩
  have tj := (Bounds.interpret pass (exit_sound (B.mono hy sub.1.2).holds time ok.2)).2.1
  constructor
  · cases i <;> simp [timing] at tj <;> linarith
  · simp only [Bounds.pass,Bool.and_eq_true,decide_eq_true_eq] at pass
    have low : (-1000000:ℝ) < e.cl := by exact_mod_cast pass.1.1.2.2.2.1
    have high : (e.ch:ℝ) < 1000000 := by exact_mod_cast pass.1.1.2.2.2.2
    linarith only [extent,low,high,hy.2.2.1.1.trans hy.2.2.1.2,hy.2.2.2.1.trans hy.2.2.2.2]

/-- Fix the horizontal and slow transverse parameters and vary ζ only.
Even with these two parameters fixed, the m gate has diameter > 10⁻⁶. -/
theorem start_wide {i : Bool} {r : HHTiles.Rect} {p : HHSection.Y}
    (_hp : p ∈ HHSection.cube) (hr : r.has p) :
    1 / 10^6 ≤ val (input i r fullZ).m.hi - val (input i r fullZ).m.lo := by
  have low := (input_holds (i := i) (p := (p.1,p.2.1,-1)) (r := r) (z := fullZ) hr
    (show fullZ.Holds (-1) by simp [I.Holds,fullZ,val_neg,val_one])).2.1.1
  have high := (input_holds (i := i) (p := (p.1,p.2.1,1)) (r := r) (z := fullZ) hr
    (show fullZ.Holds 1 by simp [I.Holds,fullZ,val_neg,val_one])).2.1.2
  simp only [strip,physical,raw,HHGeometry.gates,HHGeometry.dot,HHGeometry.origin,
    HHGeometry.basis] at high low
  linarith only [high,low]

theorem start_z {i : Bool} {r : HHTiles.Rect} {p : HHSection.Y}
    (_hp : p ∈ HHSection.cube) (hr : r.has p) {z : I} (hz : z.lo ≤ z.hi) :
    99 / 10^8 * (val z.hi - val z.lo) ≤
    val (input i r z).m.hi - val (input i r z).m.lo := by
  have order : val z.lo ≤ val z.hi := val_le.mpr hz
  have low := (input_holds (i := i) (p := (p.1,p.2.1,val z.lo)) (r := r) (z := z)
    hr ⟨le_rfl,order⟩).2.1.1
  have high := (input_holds (i := i) (p := (p.1,p.2.1,val z.hi)) (r := r) (z := z)
    hr ⟨order,le_rfl⟩).2.1.2
  simp only [strip,physical,raw,HHGeometry.gates,HHGeometry.dot,HHGeometry.origin,
    HHGeometry.basis] at high low
  linarith only [high,low,order]
end HHBox
#print axioms HHBox.end_extent
#print axioms HHBox.end_small
#print axioms HHBox.start_wide
#print axioms HHBox.start_z

````
