# A Lean proof of a full Hodgkin–Huxley first return and a 27-edge test for chaos

**Progress on the chaos stretch goal.** At the exact current $J_0=78575827403/10^{10}$, Lean proves a first upward return from a neighborhood in region 9 into region 10 of the proposed 26-cycle. It also proves that 27 explicit covering estimates suffice for positive entropy. We supply a computer-assisted argument for those estimates, including three integer calculations that agree on all 27 edges. **The whole-strip estimates are still open in Lean.** This work makes no new claim about the main fold question near 6.26.

Use the original space-clamped 1952 model, leak reversal $E_L=10.613$ mV, depolarization $u$, gates $m,n,h$, time in ms and current in µA/cm². The section is $u=9/2$ mV crossed upwards. All state and chart constants are rational. `HH26.First` requires a positive return time, equality on the section, strictly positive voltage speed and strictly negative voltage speed at every earlier positive-time contact. The flow and the physical differential equation are the ones constructed in [Round 6](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/292).

## 1. Unconditional theorem for the 9 to 10 flight

Let $c_i$ and $T_i$ be the exact centers and times of `Vertices.lean`. The first 26 rows are the trials from the [Round 5 graph calculation](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/287), rounded down onto its $2^{-118}$ grid. The value $J_0$ in the equation is exact, even in the integer calculation where a one-unit error allowance covers the grid rounding.

For every $x$ on the section with $\|x-c_9\|_\infty<2^{-220}$, `HHTrial.return9` proves that the first upward return time $r$ satisfies

$$
15.97993313483677222347 < r < 15.97993313483677222373,\qquad |r-T_9|<3\cdot10^{-19}.
$$

At that same return the state belongs to region 10. Its absolute gate errors relative to $c_{10}$ are strictly less than $(5,2,2)\cdot10^{-21}$. These numbers bound a solution of a specified differential equation. They have no experimental precision interpretation. Three corollaries in `RoundSeven.lean` clarify the scope.

* `near9` gives one $\delta>0$ such that the strict time and gate bounds and target membership persist whenever $|J-J_0|<\delta$, simultaneously on the closed section ball of radius $2^{-221}$. The current radius is existential.
* `embedded9` gives a homeomorphism of that closed ball onto its return image inside the next tilted patch at $J_0$. The return clock is continuous there and $|\nu_{10}|<2\cdot10^{-6}$ throughout the image.
* `central9` proves the covering inequalities below for $9\to10$ restricted to the central subcube $\|q\|_\infty\le10^{-57}$. This excludes the two faces needed for a crossing of the entire target. There is no claim that this small launch ball maps into a similarly small ball from which another verified step could start.

### How the trajectory is checked

The proof uses 256 successive windows of length $1/16$. Each contains degree-at-most-36 trial polynomials for the four physical variables, six rates and six exponentials, with coefficients on the $2^{-220}$ grid. Python proposes coefficients. Lean checks the differential residuals over the entire windows by exact integer reduction, including a no-carry check on packed polynomial products. See `PTrial`, `Certified` and the `audit` and `anOK` tests. On steps 78 and 143 (zero based), the activation formula encounters $u=10$. A derivative residual and a speed bound control the quotient across its removable point. See `expq/activation.md`.

`TightPhysical` proves the comparison with the physical solution, using the signs of the conductance loss and sodium-gate damping. `Journey` propagates it through matching endpoints and excludes earlier upward and tangential hits. `Horner` and `Arrival` bracket the return in the last window and evaluate the gates at the unknown common hit time. `TrialTight` assembles the proof. There is no parameter assuming the numerical checker succeeds in `return9`. Its axiom report contains `propext`, `Classical.choice` and `Quot.sound`.

## 2. What would suffice for chaos

Use the edges $0\to1\to\cdots\to25\to0$ and $0\to0$. Source 0 uses the same launch strip for both destinations. For $q=(\nu,b,c)\in[-1,1]^3$ set the first input coordinate to $a=\alpha_i\nu+\beta_i b+\gamma_i c$, with the coefficients in `TiltChart.lean`. They satisfy $\alpha_i\ne0$ and $|\alpha_i|+|\beta_i|+|\gamma_i|<1$. In the common gate chart of `Vertices.lean`, evaluate the true first upward return from $(a,b,c)$ in source $i$ and write its extended coordinates relative to target $j$ as $(a',b',c')$. Let $\eta=500\lfloor 2^{118}/10^{11}\rfloor/2^{118}$ ms and $\tau=(T_i-r)/\eta$.

`HH26.TiltedEdge i j` asks for this first hit and the four simultaneous strict inequalities

$$
|a'-1.5\nu|<1/2,\qquad |b'|<1,\qquad |c'|<1,\qquad |\tau|<1.
$$

The two opposite faces $\nu=\pm1$ therefore pass beyond opposite ends of the target. The intermediate value theorem gives crossing subpaths that can be used again. Compactness realizes every two-sided graph path. Overlap of some target regions is allowed. Vertex 7 is separated from the other regions by more than $10^{-6}$ in the $h$ coordinate. Observations of vertex 7 give distinguishable words with at least 26 steps between successive occurrences. Counting these words gives the growth inequality $\lambda^{26}\le\lambda^{25}+1$ used in the entropy bound.

Given these 27 hypotheses, `HH26.Tilted.realized` and `HH26.Tilted.chaos` prove realization, a compact invariant set with a continuous injective return map and continuous clock in $(15,19)$, and topological entropy at least

$$
\log(1097561494232327/10^{15}) \simeq 0.0930909
$$

per return. This is a statement about an invariant subset of the section. It gives no conclusion about attraction, typical firing, or entropy per millisecond.

## 3. Computer-assisted evidence for the hypotheses

The change from the earlier subdivision calculation is to keep the three signed input directions across an entire flight. For the local errors, a small matrix keeps track of bounds in every signed projection. In scaled coordinates the update is $V_{n+1}=M_nV_n$ and $C_{n+1}=M_nC_nM_n^\mathsf{T}+\operatorname{diag}(e_{n,k}^2)$. The directional error has square at most $4n\,s^\mathsf{T} C_n s$ for every row direction $s$. The estimates are deterministic. At the terminal time one projects through the inverse of the expanded chart containing a signed clock column. This lets contributions from the same uncertain return time cancel before absolute values are taken. See `replay/README.md` for the local Taylor bounds, tube argument, exclusion of earlier crossings and terminal projection.

Each row gives outward upper bounds maximized over the entire graph. All three computations pass 27 edges, with 6,655 distinct physical steps or 6,909 counting the common flight twice.

| Computation | Expansion error | Second coordinate | Third coordinate | Normalized time |
|---|---:|---:|---:|---:|
| Required strict limit | 0.5 | 1 | 1 | 1 |
| Signed matrix propagation | 0.023717 | 0.524302 | 0.000064 | 0.681246 |
| Separate column for each error | 0.023720 | 0.524301 | 0.000066 | 0.681246 |
| Real-variable rate remainders | 0.023735 | 0.524306 | 0.000074 | 0.681247 |

The column calculation also changes the inverse and terminal tube. The real-variable calculation replaces the complex-circle estimate. They share code, especially the local polynomial products. An extra interval check bounds the errors of all 760,452 rate coefficients. A separate degree-36 scalar calculation verifies 26 centers and small launch cubes against 27 destinations. These smaller cubes alone would be insufficient for concatenation.

**Remaining formal work.** `HH26.Gram.chaos` proves a more detailed sufficient condition. Its `Data.Linear` and `Data.Physical` premises describe exact signed matrix bounds, local endpoint enclosures and a first crossing with a short-arc error bound. `GramTrack` and `GramTilt` then derive the tilted inequalities and entropy. The Python computations have not been converted into proofs of these premises. The natural next target is the full $9\to10$ strip, including its faces, using validated affine step enclosures before scaling to the other edges.

## Credits

The numerical chart is adapted from [Chase Hendrick's hh-dynamics](https://github.com/ChaseHendrick/hh-dynamics/tree/7c19e93d2c24bfd289e62b82dcbe0047a17dfe5e), copyright 2026 Chase Hendrick, Apache-2.0. The entries have been rounded and rescaled. See `full/NOTICE.txt` for the notice and license. The graph trials and local Taylor solver build on [#287](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/287), following [#280](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/280) and [#275](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/275).

## Reproduction

Use Python 3.12 (standard library), Lean 4.33.1 and a built Mathlib checkout at `0df444a360eaa60ab8c11dca51a86af692955474`. Set `KIT` to the absolute path of the source directory. The public note uses deterministic generators for the large trajectory files. The standalone archive already contains the generated data. In either form, the first command checks all 141 Lean sources and the radius data against their manifest. Run the second command from the pinned Mathlib checkout with its dependencies available.

```sh
python3 -I "$KIT/regenerate.py"
lake env python3 -I "$KIT/check.py"
```

`check.py` builds from source with warnings as errors and replays the modules with `leanchecker`. No generated proof is accepted just because a Python program says it passed. The default build uses two workers. Set `JOBS=1` for lower memory use. For an interrupted local build, `--resume` can reuse unchanged outputs. Use a fresh directory for an independent verification. The large integer reductions take time. `imports.txt` lists direct Mathlib imports. `Negative7.lean` includes seven rejection tests. Inspect `RoundSeven.lean` and the hypotheses of the printed theorems, including `HH26.Tilted` and `HH26.Gram.Family`.

The following commands separately run the computer-assisted calculations. These transcripts are not assumptions supplied to Lean.

```sh
cd "$KIT/replay"
python3 -I verify.py
python3 -I verify_real.py
python3 -I columns.py
python3 -I rates.py
python3 -I controls.py
python3 -I controls.py real
cd "$KIT/numeric"
python3 -I centers.py
python3 -I centers.py --patch
python3 -I centers.py --controls
```

For a shorter test use `python3 -I verify.py 9` in `replay` or `python3 -I centers.py 9` in `numeric`. The full controls include wrong destinations, reversed orientation, altered crossing tests and corrupted scalar witnesses. See `replay/README.md`, `replay/RealRates.md` and `numeric/centers.md` for details.

## Extracting the review kit

Save [the pinned Round 5 note](https://raw.githubusercontent.com/bigdog69-lab/left-to-solve-biology/57fc0f28c803768bbd9a9071d11a893dcdf441b5/notes/hodgkin-huxley-fold-of-cycles/bigdog69-lab-5.md), [the pinned Round 6 note](https://raw.githubusercontent.com/bigdog69-lab/left-to-solve-biology/1241da58bc56a90627db06f5f3de34b2fa7adf78/notes/hodgkin-huxley-fold-of-cycles/bigdog69-lab-6.md) and this raw file as `R5.md`, `R6.md` and `R7.md` with their original UTF-8 bytes. Save the script below as `extract.py`. Run `python3 -I extract.py R5.md R6.md R7.md kit`. It checks both earlier notes against their pinned hashes and extracts only the 44 reused Lean modules and the license from them. Inspect the sources, then use `kit` as `KIT` above. The 49 generated Lean modules include 16 polynomial data files, 16 blocks of integer proofs, 16 linking proofs and the final `TrialTight` theorem. Extraction and regeneration are offline.

```python
"""Extract and checksum the review bundle without running any supplied program."""
from pathlib import Path
from hashlib import sha256
import re, sys
r5,r6,r7,root = map(Path,sys.argv[1:])
sha = lambda buf: sha256(buf).hexdigest()
pins = ('603d1028b056e4e4e1fabbe281200d9aeb03ec903a79d240c785198239c5d3e5',
        'f46e9924a125bdb25206f5f6f343899bda80c8d855bfae991e3f534f5eb6a554')
if (sha(r5.read_bytes()),sha(r6.read_bytes())) != pins:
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
for name,buf in read(r7,b'7'):
    put(name,buf)
wanted=set((root/'prior.txt').read_text().split())
for path,tag in [(r5,b'5'),(r6,b'6')]:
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

### `formal/RoundSeven.lean`

````lean
<!-- R7 formal/RoundSeven.lean 1007 d91134294e0c7607718b4a842adf404d4803db0990822dea249c0019954a9d68 -->
import TrialTight
import NineHomeo
import GramTilt
import Tilted
import Negative7

/-!
Unconditional first-return results for a tiny launch neighborhood.
The symbolic dynamics and entropy theorems at the end have an explicit
hypothesis HH26.Tilted requiring whole strips on all graph edges.
-/
noncomputable section
namespace HHTrial

theorem near9 : NearNine := near_nine full9 accurate9_255 last9
theorem central9 : Central9 := subcube_nine full9 accurate9_255 last9
theorem embedded9 : Embedded9 := embedded_nine full9 accurate9_255 last9

end HHTrial

#check HHTrial.return9
#check HHTrial.near9
#check HHTrial.central9
#check HHTrial.embedded9
#check HH26.Tilted.realized
#check HH26.Tilted.chaos

#print axioms HHTrial.return9
#print axioms HHTrial.center9
#print axioms HHTrial.near9
#print axioms HHTrial.central9
#print axioms HHTrial.embedded9
#print axioms HHGram.along
#print axioms HHGram.project
#print axioms HH26.Gram.chaos
#print axioms HH26.Tilted.realized
#print axioms HH26.Tilted.chaos

````

### `check.py`

````python
<!-- R7 check.py 2171 32839fdb3b2c2eb3f456b5f6b151582125062bed40184cb403ca80f570e4c130 -->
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

### `expq/activation.md`

````markdown
<!-- R7 expq/activation.md 3861 c1ffd741f92453f43d239675a6fa5075f7e5f78ec2c1eef689b5c35d04348633 -->
# Why the two 10 mV passages are safe

Let z = (10 − u)/10. The trial polynomial p represents αₙ, so the
physical target is ψ(z)/10 with ψ(z) = z/(exp(z) − 1) continued by
ψ(0) = 1. The simple division test would lose accuracy near 10 mV and
be undefined at that point. The exact current trajectory proposed for
edge 9 to 10 needs an alternative twice, on steps 78 and 143 indexed
from zero. Step 79 also requires care. The sign of its linear coefficient
keeps the trial strictly above 10 even when a symmetric time enclosure
would still contain 10.

## Error of the exponential

The decay factors and activated rates use six auxiliary polynomials E
approximating exp((k − u)/d), with k and d the corresponding integer
offset and divisor. Each initial value is checked against a degree-48
Taylor polynomial for a quarter of the argument, raised back to the
fourth power. The error is bounded by 10⁻⁵⁸. This and the packed
residual check |E′ + Eu′/d| ≤ 1/D give a uniform bound of 1/D on
the exponential error throughout the step. Here 1 ≤ D ≤ 10⁵⁵,
|u′| ≤ 75, d ≥ 10, and time runs from 0 to 1/16 ms. The comparison
uses the maximum discrepancy over this closed interval. Only an
upper bound on the derivative of the argument enters the estimate.

## Crossing the removable singularity

The true cleared residual is R = 10p(exp(z) − 1) − z. It vanishes
at every zero of z regardless of how accurately p was computed.
The kernel checks one of the following sufficient conditions.

* Away from 10 mV the argument has |z| ≥ 1/5000. Use the packed
  value residual 10p(E − 1) − z, where E is the polynomial for exp(z).
* On a crossing step verify both endpoint signs, |z′| ≥ 1/20, and
  the packed derivative of 10p(E − 1) − z. The exponential error,
  its differential residual, |p| ≤ 1 and |p′| ≤ 1 imply |R′| ≤ 200/D.
  If z(s)=0 then |t−s| ≤ 20|z(t)| by the mean value theorem. Thus
  |R(t)| ≤ 4000|z(t)|/D. At a zero itself the simpler identity
  R′ = (10p−1)z′ gives a direct bound.

Since z ≥ −1 here, |z| ≤ 2|exp(z)−1|. Both tests imply
|p−ψ(z)/10| ≤ 100000/D. The second test does not assume the trial
achieves any chosen voltage at a preset mesh point.

This is an estimate on the proposed polynomial path. Transfer to an
actual physical solution requires the separate trajectory comparison.

## Guide to the five modules

* **InitExp.lean** sets the grid denominator S = 2²²⁰. At an initial
  argument x/(dS), compare the proposed numerator to both endpoints of
  the order-48 enclosure at x/(4dS), each raised to the fourth power.
  The proof checks signs and clears every positive denominator.
* **ETrial.lean** tests a packed integer identity for dS² times
  E′ + Eu′/d. With U and Q the integer polynomials of u and E in
  normalized time 16t, this is 16dS Q′ + 16U′Q. The initial enclosure
  and the stability lemma from ExpStability give the error in E.
* **AnCore.lean** proves the real-variable lemmas in the preceding
  section. In particular, the derivative residual computed with E is
  transferred to exp(z) using the two exponential estimates.
* **AnTrial.lean** checks either the value or derivative of the integer
  polynomial 100P(Q−S) − S(10S−U), representing 10S²R with the exponential
  replaced by E. P is the proposed integer polynomial for αₙ. The slope
  test includes the factor 16 for physical time. Endpoint signs and a
  bound on the nonconstant terms of U′ certify the crossing.
* **RateSound.lean** combines all six rates in HHTrial.rate_sound.
  The other rational denominators stay above one because the certificate
  requires |u| ≤ 14. Linear exponential factors use scaled subtraction
  directly. The uniform bound is 100000/D on each of the six rates,
  allowing different D values on different steps.

````

### `formal/AnCore.lean`

````lean
<!-- R7 formal/AnCore.lean 5895 14a4d93ba94e2b5bb3a28792c3f3cd8cf2f2966166957ea51a7bd78eb714a14e -->
import ETrial

/-!
# Regular and removable activation arguments

To avoid dividing by a quantity that vanishes at u=10, let z=(10-u)/10.
Control R=10 p (exp z−1)−z, where p is a polynomial for αₙ.
When z crosses zero the true R vanishes there exactly, even though
each polynomial coefficient has finite precision. A derivative bound
controls the secant quotient. At z=0 use the derivative identity directly.
-/
noncomputable section
namespace HHTrial.An
open Real Set

theorem lower {z : ℝ} (l : -1 ≤ z) : |z| ≤ 2*|exp z-1| := by
  rcases le_total 0 z with h|h
  · rw [abs_of_nonneg h]
    linarith only [h,add_one_le_exp z,le_abs_self (exp z-1)]
  · rw [abs_of_nonpos h]
    have p := Real.add_one_le_exp (-z)
    rw [exp_neg,←one_div,le_div_iff₀ (exp_pos _)] at p
    have q := mul_le_mul_of_nonneg_left (neg_le_abs (exp z-1))
      (show (0:ℝ) ≤ 1-z by linarith)
    have r := mul_le_mul_of_nonneg_right (show 1-z ≤ (2:ℝ) by linarith) (abs_nonneg (exp z-1))
    linarith only [p,q,r]

theorem residual_to_rate {z p b : ℝ} (hb : 0 ≤ b) (l : -1 ≤ z) (nz : z ≠ 0)
    (h : |10*p*(exp z-1)-z| ≤ 5*b*|z|) : |p - HHHit.psi z / 10| ≤ b := by
  have pos : 0 < |exp z - 1| := by
    have p := abs_pos.mpr nz
    linarith only [p,lower l]
  have eq : (p - HHHit.psi z / 10)*(10*(exp z-1)) = 10*p*(exp z-1)-z := by
    rw [HHHit.psi,if_neg nz]
    have fn := (abs_pos.mp pos)
    field_simp
  have ph := h.trans (mul_le_mul_of_nonneg_left (lower l) (by positivity))
  rw [←eq,abs_mul,abs_mul,abs_of_pos (by norm_num : (0:ℝ)<10)] at ph
  apply le_of_mul_le_mul_right _ pos
  linarith only [ph]

theorem regular {z p e δ : ℝ} (l : -1 ≤ z) (away : 1/5000 ≤ |z|)
    (hp : |p| ≤ 1) (ha : |e - exp z| ≤ δ)
    (hr : |10*p*(e-1)-z| ≤ δ) : |p - HHHit.psi z / 10| ≤ 100000*δ := by
  have ds := (abs_nonneg _).trans ha
  have nz : z ≠ 0 := abs_pos.mp ((by norm_num : (0:ℝ)<1/5000).trans_le away)
  apply residual_to_rate (by positivity) l nz
  have eq : 10*p*(exp z-1)-z = 10*p*(e-1)-z + 10*p*(exp z-e) := by ring
  rw [eq]
  apply (abs_add_le _ _).trans
  rw [abs_mul,abs_mul,abs_of_pos (by norm_num : (0:ℝ)<10),abs_sub_comm (exp z)]
  have m := mul_le_mul_of_nonneg_left hp (show (0:ℝ) ≤ 10 by norm_num)
  have r := mul_le_mul m ha (abs_nonneg _) (by norm_num)
  linarith only [hr,r,ds,mul_le_mul_of_nonneg_left away ds]

theorem separated {z dz : ℝ → ℝ} {s t : ℝ}
    (diff : ∀ v ∈ Icc (0:ℝ) (1/16), HasDerivAt z (dz v) v)
    (fast : ∀ v ∈ Icc (0:ℝ) (1/16), 1/20 ≤ |dz v|)
    (hs : s ∈ Icc (0:ℝ) (1/16)) (ht : t ∈ Icc (0:ℝ) (1/16)) :
    |t-s| ≤ 20*|z t - z s| := by
  have one (a b : ℝ) (ha : a ∈ Icc (0:ℝ) (1/16)) (hb : b ∈ Icc (0:ℝ) (1/16)) (ab : a < b) :
      |b-a| ≤ 20*|z b - z a| := by
    have sub : Icc a b ⊆ Icc (0:ℝ) (1/16) := Icc_subset_Icc ha.1 hb.2
    have h := fun v hv => diff v (sub hv)
    obtain ⟨v,hv,slope⟩ := exists_hasDerivAt_eq_slope z dz ab (HasDerivAt.continuousOn h)
      (fun s h₁ => h s (Ioo_subset_Icc_self h₁))
    have lo := fast v (sub (Ioo_subset_Icc_self hv))
    rw [slope,abs_div,le_div_iff₀ (abs_pos.mpr (sub_ne_zero.mpr ab.ne'))] at lo
    linarith only [lo]
  rcases lt_trichotomy s t with h|h|h
  · exact one s t hs ht h
  · simp [h]
  · rw [abs_sub_comm,abs_sub_comm (z t)]
    exact one t s ht hs h

theorem cross {z dz p dp : ℝ → ℝ} {δ t : ℝ}
    (diff : ∀ v ∈ Icc (0:ℝ) (1/16), HasDerivAt z (dz v) v)
    (difp : ∀ v ∈ Icc (0:ℝ) (1/16), HasDerivAt p (dp v) v)
    (fast : ∀ v ∈ Icc (0:ℝ) (1/16), 1/20 ≤ |dz v|)
    (root : ∃ s ∈ Icc (0:ℝ) (1/16), z s = 0)
    (hd : 0 ≤ δ)
    (err : ∀ v ∈ Icc (0:ℝ) (1/16),
      |10*dp v*(exp (z v)-1) + 10*p v*(exp (z v)*dz v) - dz v| ≤ 200*δ)
    (l : -1 ≤ z t) (ht : t ∈ Icc (0:ℝ) (1/16)) :
    |p t - HHHit.psi (z t) / 10| ≤ 100000*δ := by
  by_cases nz : z t = 0
  · have eq : 10*dp t*(exp (z t)-1) + 10*p t*(exp (z t)*dz t) - dz t =
        (p t - HHHit.psi (z t) / 10) * (10 * dz t) := by
      rw [nz,exp_zero,HHHit.psi,if_pos rfl]
      ring
    have h := err t ht
    rw [eq,abs_mul,abs_mul,abs_of_pos (by norm_num : (0:ℝ)<10)] at h
    have r := mul_le_mul_of_nonneg_left (fast t ht) (abs_nonneg (p t - HHHit.psi (z t) / 10))
    linarith only [h,r,hd]
  apply residual_to_rate (by positivity) l nz
  obtain ⟨s,hs,he⟩ := root
  let R := fun u => 10*p u*(exp (z u)-1)-z u
  have dR := fun u hu => (((difp u hu).const_mul 10).mul ((diff u hu).exp.sub_const 1)).sub (diff u hu)
  have e := HHHit.two_sided (g := R) dR err hs ht
  have Rs : R s = 0 := by simp [R,he]
  rw [Rs,sub_zero] at e
  have r := separated diff fast hs ht
  rw [he,sub_zero] at r
  apply e.trans
  linarith only [mul_le_mul_of_nonneg_left r hd, mul_nonneg hd (abs_nonneg (z t))]

theorem transfer {p dp z dz e de δ : ℝ} (hp : |p| ≤ 1) (hdp : |dp| ≤ 1)
    (hz : |dz| ≤ 8) (ha : |e - exp z| ≤ δ) (hr : |de - dz * e| ≤ δ)
    (h : |10*dp*(e-1) + 10*p*de - dz| ≤ δ) :
    |10*dp*(exp z-1) + 10*p*(exp z*dz) - dz| ≤ 200*δ := by
  have ds := (abs_nonneg _).trans ha
  have hA : |exp z - e| ≤ δ := (abs_sub_comm _ _).trans_le ha
  have Q : |exp z * dz - de| ≤ 9*δ := by
    rw [show exp z*dz - de = (exp z-e)*dz - (de - dz*e) by ring]
    apply (abs_sub _ _).trans
    rw [abs_mul]
    linarith only [mul_le_mul hA hz (abs_nonneg _) ds,hr]
  rw [show 10*dp*(exp z-1) + 10*p*(exp z*dz) - dz =
      (10*dp*(e-1) + 10*p*de - dz) + (10*dp*(exp z-e) + 10*p*(exp z*dz-de)) by ring]
  apply (abs_add_le _ _).trans
  apply (add_le_add h (abs_add_le _ _)).trans
  rw [abs_mul,abs_mul,abs_mul,abs_mul,abs_of_pos (show (0:ℝ)<10 by norm_num)]
  linarith only [mul_le_mul hdp hA (abs_nonneg _) (by norm_num),mul_le_mul hp Q (abs_nonneg _) (by norm_num),ds]

end HHTrial.An
#print axioms HHTrial.An.cross
#print axioms HHTrial.An.transfer

````

### `formal/AnTrial.lean`

````lean
<!-- R7 formal/AnTrial.lean 8938 19dfc8d14c7dda050ee4ae83423d3bfc41f0b5bc17af01367713e8bd8e3b7a75 -->
import AnCore

/-!
# Scalar check of αₙ including both crossings of the removable point

The regular certificate uses a value residual. If the voltage can touch
10 mV, require a derivative residual, a genuine bracket and a speed floor.
The sign of the linear time coefficient sharpens the enclosure close to 10.
-/
namespace HHTrial
open HHPacked Set

namespace An

def upper (a : P) := a.headD 0 + max (a.tail.headD 0) 0 + mass a.tail.tail
def lowerP (a : P) := a.headD 0 + min (a.tail.headD 0) 0 - mass a.tail.tail

theorem range (a : P) {t : ℝ} (ht : t ∈ Icc (0:ℝ) (1/16)) :
    (lowerP a:ℝ) / S ≤ atP a t ∧ atP a t ≤ (upper a:ℝ) / S := by
  unfold atP
  rw [div_le_div_iff_of_pos_right pos, div_le_div_iff_of_pos_right pos]
  have tm := unit ht
  have nz : 0 ≤ t*16 := mul_nonneg ht.1 (by norm_num)
  have up := (abs_of_nonneg nz).symm.trans_le tm
  cases a with
  | nil => simp [curve,lowerP,upper,mass]
  | cons k a =>
    have r := abs_le.mp (approx a ht)
    have lo : ((min (a.headD 0) 0 - mass a.tail:ℤ):ℝ) ≤ curve (t*16) a := by
      push_cast
      linarith only [r.1, min_le_left (↑(a.headD 0) : ℝ) 0]
    have hi : curve (t*16) a ≤ ((max (a.headD 0) 0 + mass a.tail:ℤ):ℝ) := by
      push_cast
      linarith only [r.2,le_max_left (↑(a.headD 0) : ℝ) 0]
    have m : (0:ℝ) ≤ (mass a.tail:ℝ) := by exact_mod_cast mass_nonneg a.tail
    have L := mul_le_mul_of_nonneg_right lo nz
    have H := mul_le_mul_of_nonneg_right hi nz
    have lz : (((min (a.headD 0) 0 - mass a.tail:ℤ):ℝ)) ≤ 0 := by
      push_cast
      linarith only [m,min_le_right (↑(a.headD 0) : ℝ) 0]
    have hz : 0 ≤ (((max (a.headD 0) 0 + mass a.tail:ℤ):ℝ)) := by
      push_cast
      linarith only [m,le_max_right (↑(a.headD 0) : ℝ) 0]
    have U := mul_le_mul_of_nonneg_left up hz
    have V := mul_le_mul_of_nonpos_left up lz
    simp only [lowerP,upper,List.headD_cons,List.tail_cons,curve]
    push_cast at U V L H ⊢
    constructor
    · linarith only [V,L]
    · linarith only [U,H]

def far (u : P) := decide
    (500*(10*S-upper u) ≥ S ∨ 500*(lowerP u - 10*S) ≥ S)

theorem far_sound {u : P} (h : far u = true) {t : ℝ} (ht : t ∈ Icc (0:ℝ) (1/16)) :
    1/5000 ≤ |(10-atP u t)/10| := by
  simp only [far,decide_eq_true_eq] at h
  obtain ⟨lo,hi⟩ := range u ht
  rw [le_div_iff₀ pos] at hi
  rw [div_le_iff₀ pos] at lo
  rcases h with l|r
  · apply le_trans _ (le_abs_self _)
    have p : (S:ℝ) ≤ 500*(10*S - (upper u:ℝ)) := by exact_mod_cast l
    apply le_of_mul_le_mul_right _ pos
    linarith only [p,hi]
  · apply le_trans _ (neg_le_abs _)
    have p : (S:ℝ) ≤ 500*((lowerP u:ℝ)-10*S) := by exact_mod_cast r
    apply le_of_mul_le_mul_right _ pos
    linarith only [p,lo]

def bracket (u : P) := decide
    ((u.headD 0 ≤ 10*S ∧ 10*S ≤ u.sum) ∨ (u.sum ≤ 10*S ∧ 10*S ≤ u.headD 0))

theorem bracket_sound {u : P} (h : bracket u = true) :
    ∃ s ∈ Icc (0:ℝ) (1/16), (10-atP u s)/10 = 0 := by
  have c : ContinuousOn (atP u) (Icc (0:ℝ) (1/16)) :=
    fun s _ => (derivP u s).continuousAt.continuousWithinAt
  have sum (a : P) : curve 1 a = (a.sum:ℝ) := by
    induction a with
    | nil => simp [curve]
    | cons k a ih => simp [curve,ih]
  have q : atP u (1/16) = u.sum / (S:ℝ) := by norm_num [atP,sum]
  have h₀ : (0:ℝ) ≤ 1/16 := by norm_num
  have reached : (10:ℝ) ∈ atP u '' Icc (0:ℝ) (1/16) := by
    simp only [bracket,decide_eq_true_eq] at h
    rcases h with h|h
    · apply intermediate_value_Icc h₀ c
      rw [zero,q,mem_Icc,div_le_iff₀ pos,le_div_iff₀ pos]
      exact_mod_cast h
    · apply intermediate_value_Icc' h₀ c
      rw [zero,q,mem_Icc,div_le_iff₀ pos,le_div_iff₀ pos]
      exact_mod_cast h
  obtain ⟨s,hs,e⟩ := reached
  exact ⟨s,hs,by rw [e];norm_num⟩

def fast (u : P) := decide (S ≤ 32 * (|(prime u).headD 0| - mass (prime u).tail))

theorem fast_sound {u : P} (h : fast u = true) {t : ℝ} (ht : t ∈ Icc (0:ℝ) (1/16)) :
    1/20 ≤ |-dP u t/10| := by
  have ha := approx (prime u) ht
  have hc := (abs_sub_abs_le_abs_sub _ _).trans (by rw [abs_sub_comm];exact ha :
    |(((prime u).headD 0:ℤ):ℝ) - curve (t*16) (prime u)| ≤ ↑(mass (prime u).tail))
  simp only [fast,decide_eq_true_eq] at h
  have m : (S:ℝ) ≤ 32 * (|(((prime u).headD 0:ℤ):ℝ)| - ↑(mass (prime u).tail)) :=
    by exact_mod_cast h
  rw [abs_div,abs_neg,abs_of_pos (by norm_num : (0:ℝ)<10),dP,abs_div,abs_of_pos pos,
    abs_mul,abs_of_pos (by norm_num : (0:ℝ)<16),le_div_iff₀ (by norm_num),le_div_iff₀ pos]
  linarith only [hc,m]

def valueExpr (u e p : P) : Expr :=
  open Expr in
  add (mul (const 100) (mul (data p) (add (data e) (const (-S)))))
    (add (mul (const S) (data u)) (const (-10*S^2)))

def slopeExpr (u e p : P) : Expr :=
  open Expr in
  mul (const 16)
    (add (mul (const 100)
      (add (mul (data (prime p)) (add (data e) (const (-S))))
           (mul (data p) (data (prime e)))))
      (mul (const S) (data (prime u))))

theorem fromSmall {f : Expr} {D : ℤ} {x t : ℝ}
    (h : small f (10*S^2/D) = true) (hD : 0 < D)
    (ht : t ∈ Icc (0:ℝ) (1/16)) (hx : f.value (t*16) = x * ↑(10*S^2:ℤ)) :
    |x| ≤ 1/(D:ℝ) := by
  have ds : (0:ℝ) < D := by exact_mod_cast hD
  have ps : (0:ℝ) < ↑(10*S^2:ℤ) := by push_cast; have hs := pos; positivity
  have a := small_sound h ht
  rw [hx,abs_mul,abs_of_pos ps] at a
  apply le_of_mul_le_mul_right _ ps
  apply a.trans
  rw [one_div,inv_mul_eq_div,le_div_iff₀ ds]
  exact_mod_cast (Int.ediv_mul_le (10 * S^(2:ℕ)) hD.ne')

theorem valueBound {u e p : P} {D : ℤ} {t : ℝ}
    (h : small (valueExpr u e p) (10*S^2/D) = true) (hD : 0 < D)
    (ht : t ∈ Icc (0:ℝ) (1/16)) :
    |10 * atP p t * (atP e t - 1) - (10-atP u t)/10| ≤ 1/(D:ℝ) := by
  apply fromSmall h hD ht
  simp only [valueExpr,Expr.value,atP]
  push_cast
  have ps := pos
  field_simp
  ring

theorem slopeBound {u e p : P} {D : ℤ} {t : ℝ}
    (h : small (slopeExpr u e p) (10*S^2/D) = true) (hD : 0 < D)
    (ht : t ∈ Icc (0:ℝ) (1/16)) :
    |10*dP p t*(atP e t-1) + 10*atP p t*dP e t - (-dP u t/10)| ≤ 1/(D:ℝ) := by
  apply fromSmall h hD ht
  simp only [slopeExpr,Expr.value,dP,atP]
  push_cast
  have ps := pos
  field_simp
  ring

end An
open An

def anOK (u e p : P) (D : ℤ) : Bool :=
  decide (mass u ≤ 20*S ∧ mass p ≤ S) &&
    if far u then small (valueExpr u e p) (10*S^2/D)
    else bracket u && fast u && decide (16*mass (prime p) ≤ S) &&
      small (slopeExpr u e p) (10*S^2/D)

set_option maxHeartbeats 1000000 in
theorem an_sound {u e p : P} {D : ℤ} (ok : anOK u e p D = true)
    (h : expOK u e 10 10 D = true)
    (slow : ∀ t ∈ Icc (0:ℝ) (1/16), |dP u t| ≤ 75)
    {t : ℝ} (ht : t ∈ Icc (0:ℝ) (1/16)) :
    |atP p t - HHHit.psi ((10-atP u t)/10)/10| ≤ 100000/(D:ℝ) := by
  have q := h
  simp only [expOK,Bool.and_eq_true,decide_eq_true_eq] at q
  have dp : 0 < D := by linarith [q.1.1.1.1]
  have dr : (0:ℝ) < D := by exact_mod_cast dp
  simp only [anOK,Bool.and_eq_true,decide_eq_true_eq] at ok
  have l : -1 ≤ (10-atP u t)/10 := by
    have ht' : curve (t*16) u ≤ (20:ℝ) * S :=
      (le_abs_self _).trans ((curve_bound (unit ht) u).trans (by exact_mod_cast ok.1.1))
    have le := (div_le_iff₀ pos).mpr ht'
    unfold atP
    linarith only [le]
  have pb (s) (hs : s ∈ Icc (0:ℝ) (1/16)) : |atP p s| ≤ 1 := by
    rw [atP,abs_div,abs_of_pos pos]
    exact div_le_one_of_le₀ ((curve_bound (unit hs) p).trans (by exact_mod_cast ok.1.2)) pos.le
  have eb (s) (hs : s ∈ Icc (0:ℝ) (1/16)) :
      |atP e s - Real.exp ((10-atP u s)/10)| ≤ 1/(D:ℝ) := by
    simpa only [Int.cast_ofNat] using exp_sound h slow hs
  rw [show (100000:ℝ)/D = 100000*(1/(D:ℝ)) by ring]
  have checks := ok.2
  split at checks
  · exact regular l (far_sound (by assumption) ht) (pb t ht) (eb t ht)
      (valueBound checks dp ht)
  simp only [Bool.and_eq_true,decide_eq_true_eq] at checks
  refine cross (z := fun s => (10-atP u s)/10) (dz := fun s => -dP u s/10)
    (p := atP p) (dp := dP p)
    (fun s _ => ((derivP u s).const_sub 10).div_const 10) (fun s _ => derivP p s)
    (fun _ hs => fast_sound checks.1.1.2 hs) (bracket_sound checks.1.1.1)
    (by positivity) ?_ l ht
  intro s hs
  have rp : |dP p s| ≤ 1 := by
    rw [dP,abs_div,abs_of_pos pos,abs_mul,abs_of_pos (show (0:ℝ)<16 by norm_num),
      div_le_iff₀ pos,one_mul,mul_comm]
    exact (mul_le_mul_of_nonneg_left (curve_bound (unit hs) _) (by norm_num : (0:ℝ)≤16)).trans
      (by exact_mod_cast checks.1.2)
  have dz : |-dP u s/10| ≤ 8 := by
    rw [abs_div,abs_neg,abs_of_pos (show (0:ℝ)<10 by norm_num),div_le_iff₀ (by norm_num)]
    exact (slow s hs).trans (by norm_num)
  exact transfer (pb s hs) rp dz (eb s hs) (by simpa only [Int.cast_ofNat] using exp_defect h hs)
    (slopeBound checks.2 dp hs)

end HHTrial
#print axioms HHTrial.an_sound

````

### `formal/Arrival.lean`

````lean
<!-- R7 formal/Arrival.lean 4405 3e06121bca700b06b7a4edefb375df21b5369e90e42d2c1668110e39b2d786dc -->
import Horner

/-! # A signed time bracket and a simultaneous enclosure of all landing coordinates -/
noncomputable section
namespace HHTrial
open Set HHHit HHLink

variable {a b d j : ℤ} {x : State} {n : ℕ} {p : Packet}

theorem offset_exact (a : ℤ) (hd : 0 < d) : offset a d * 16 * d = (a:ℝ) := by
  have hr : 0 < (d:ℝ) := Int.cast_pos.mpr hd
  unfold offset
  rw [mul_assoc,div_mul_cancel₀ _ (by positivity)]

theorem offset_time (n : ℕ) (ha : 0 ≤ a) (ad : a ≤ d) (hd : 0 < d) :
    time n + offset a d ∈ Icc (time n) (time (n+1)) := by
  rw [time_next]
  have hr : 0 < (d:ℝ) := Int.cast_pos.mpr hd
  have l : (0:ℝ) ≤ a := by exact_mod_cast ha
  have r : (a:ℝ) ≤ d := Int.cast_le.mpr ad
  constructor
  · exact le_add_of_nonneg_right (by unfold offset; positivity)
  · apply add_le_add_right
    exact (div_le_iff₀ (by positivity : (0:ℝ) < 16*d)).mpr (by linarith only [r])

theorem refineHit (h : Motion x n p) (acc : Accurate p) (ok : last p = true)
    (good : bracket p a b d = true) :
    ∃ r ∈ Ioo (time n + offset a d) (time n + offset b d), HH26.First x r := by
  obtain ⟨r,hr,hit⟩ := h.finish acc ok
  have hr' : r ∈ Icc (time n) (time (n+1)) := by
    simpa only [time,Nat.cast_add,Nat.cast_one] using Ioo_subset_Icc_self hr
  have z : v x r = 0 := sub_eq_zero.mpr hit.hit
  have aux := along h acc
  unfold last at ok
  have up := aux.rise (of_decide_eq_true ok).1
  have strict := strictly_up (fun u (hu : u ∈ Icc (time n) (time (n+1))) => dv h.safe ((time_pos n).trans hu.1))
    (by norm_num : (0:ℝ) < 1) up
  unfold bracket at good
  obtain ⟨nn,ab,bd,low,high⟩ := of_decide_eq_true good
  have hd : 0 < d := (nn.trans_lt ab).trans_le bd
  have at_a := offset_time n nn (ab.le.trans bd) hd
  have at_b := offset_time n (nn.trans ab.le) bd hd
  have da := aux.vol at_a
  have db := aux.vol at_b
  rw [add_sub_cancel_left] at da db
  obtain ⟨pa,_,ue⟩ := tube_sound nn hd (offset_exact a hd).ge (offset_exact a hd).le da
  obtain ⟨pb,le,_⟩ := tube_sound (nn.trans ab.le) hd (offset_exact b hd).ge (offset_exact b hd).le db
  have neg : v x (time n + offset a d) < 0 := by
    have lk : 2*((tube a a d p.y.u p.b.u).hi:ℝ) < 9*((tube a a d p.y.u p.b.u).scale:ℝ) := by
      exact_mod_cast low
    apply sub_neg.mpr
    apply (mul_lt_mul_iff_left₀ pa).mp
    linarith only [ue,lk]
  have positive : 0 < v x (time n + offset b d) := by
    have uk : 9*((tube b b d p.y.u p.b.u).scale:ℝ) < 2*((tube b b d p.y.u p.b.u).lo:ℝ) := by
      exact_mod_cast high
    apply sub_pos.mpr
    apply (mul_lt_mul_iff_left₀ pb).mp
    linarith only [le,uk]
  exact ⟨r,⟨lt_of_not_ge (fun el => neg.not_ge (z ▸ strict.monotoneOn hr' at_a el)),
    lt_of_not_ge (fun er => positive.not_ge (z ▸ strict.monotoneOn at_b hr' er))⟩,hit⟩

def gateError (x y : State) (m g z : ℤ) : Prop :=
  |x.2.1 - y.2.1| < m/10^21 ∧ |x.2.2.1 - y.2.2.1| < g/10^21 ∧
  |x.2.2.2 - y.2.2.2| < z/10^21

theorem enter (h : Motion x n p) (acc : Accurate p) (ok : last p = true)
    (j a b d m g z : ℤ) (valid : arrivalOK p j a b d m g z = true) :
    ∃ r ∈ Ioo (time n + offset a d) (time n + offset b d),
      HH26.First x r ∧ gateError (traj x r) (HH26.center j) m g z := by
  simp only [arrivalOK,Bool.and_eq_true] at valid
  obtain ⟨⟨⟨test,w1⟩,w2⟩,w3⟩ := valid
  obtain ⟨r,hr,hit⟩ := refineHit h acc ok test
  unfold bracket at test
  obtain ⟨nn,ab,bd,_⟩ := of_decide_eq_true test
  have hd : 0 < d := (nn.trans_lt ab).trans_le bd
  have at_a := offset_time n nn (ab.le.trans bd) hd
  have at_b := offset_time n (nn.trans ab.le) bd hd
  have dp : (0:ℝ) < d := Int.cast_pos.mpr hd
  have low : (a:ℝ) ≤ (r-time n)*16*d := by
    rw [← offset_exact a hd]
    exact mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right
      (by linarith only [hr.1]) (by norm_num)) dp.le
  have high : (r-time n)*16*d ≤ (b:ℝ) := by
    rw [← offset_exact b hd]
    exact mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right
      (by linarith only [hr.2]) (by norm_num)) dp.le
  have rt : r ∈ Icc (time n) (time (n+1)) := ⟨at_a.1.trans hr.1.le,hr.2.le.trans at_b.2⟩
  have l := (along h acc _ (localTime rt)).1
  rw [add_sub_cancel] at l
  exact ⟨r,hr,hit,near_sound w1 nn hd low high (l 1),
    near_sound w2 nn hd low high (l 2),near_sound w3 nn hd low high (l 3)⟩

end HHTrial
#print axioms HHTrial.enter

````

### `formal/Audit.lean`

````lean
<!-- R7 formal/Audit.lean 2290 a462cdcc344e5b9f851b4be3abefb92896ce906f6dc3de0d26ba84bafec55111 -->
import Packet
import ETrial
import Envelope

/-! All numerical inputs are proposals. Evaluate only integer predicates here. -/
namespace HHTrial
open HHPacked
open HHPacked.Expr

def subE (a b : Expr) := add a (mul (const (-1)) b)
def times (k : ℤ) (a : Expr) := mul (const k) a

def voltExpr (p : Q P) : Expr :=
  let z := 10^10
  let u := data p.u
  let m := data p.m
  let n := data p.n
  let h := data p.h
  let n2 := mul n n
  let sodium := mul (mul (mul (mul m m) m) h) (subE (const (115*S)) u)
  let potassium := mul (mul n2 n2) (add (const (12*S)) u)
  let leak := subE (const (10613*S)) (times 1000 u)
  subE (add (subE (subE (times (16*z*S^4) (data (prime p.u))) (const (78575827403*S^5)))
    (times (120*z) sodium)) (times (36*z) potassium)) (times (3*10^6*S^4) leak)

def gateExpr (p a b : P) : Expr :=
  add (subE (times (16*S) (data (prime p)))
    (mul (data a) (subE (const S) (data p)))) (mul (data b) (data p))

def amExpr (u a e : P) :=
  subE (times 10 (mul (data a) (subE (data e) (const S)))) (times S (subE (const (25*S)) (data u)))

def linExpr (l r : ℤ) (a e : P) := subE (times l (data a)) (times r (data e))
def bhExpr (a e : P) := subE (mul (data a) (add (const S) (data e))) (const (S^2))

def expTests (p : Packet) : Bool :=
  let u := p.y.u
  let e := p.e
  expOK u e.am 25 10 p.D && expOK u e.bm 0 18 p.D &&
  expOK u e.an 10 10 p.D && expOK u e.bn 0 80 p.D &&
  expOK u e.ah 0 20 p.D && expOK u e.bh 30 10 p.D

def rateTests (p : Packet) : Bool :=
  let a := p.r
  let e := p.e
  small (amExpr p.y.u a.am e.am) (10*S^2 / p.D) &&
  small (linExpr 1 4 a.bm e.bm) (S / p.D) &&
  small (linExpr 8 1 a.bn e.bn) (S / p.D) &&
  small (linExpr 100 7 a.ah e.ah) (S / p.D) &&
  small (bhExpr a.bh e.bh) (S^2 / p.D)

def fieldTests (p : Packet) : Bool :=
  let a := p.r
  let y := p.y
  small (voltExpr y) (10^10*S^5 / p.D) &&
  small (gateExpr y.m a.am a.bm) (S^2 / p.D) &&
  small (gateExpr y.n a.an a.bn) (S^2 / p.D) &&
  small (gateExpr y.h a.ah a.bh) (S^2 / p.D)

def audit (p : Packet) : Bool :=
  decide (1 ≤ p.D ∧ mass (prime p.y.u)*16 ≤ 75*S ∧ mass p.y.u ≤ 14*S ∧
    mass p.y.m ≤ S ∧ mass p.y.n ≤ S ∧ mass p.y.h ≤ S ∧ mass p.r.am ≤ S ∧ mass p.r.bh ≤ S) &&
  envOK p && expTests p && rateTests p && fieldTests p
end HHTrial

````

### `formal/Certified.lean`

````lean
<!-- R7 formal/Certified.lean 1248 320899f79cdfa7bde4937dbfec6955605acd9f25ecebca0c17f2601f9e04f969 -->
import Residual
import RateSound
import Physical

/-!
# From integer tests to a one-step theorem about the Hodgkin-Huxley solution
-/
namespace HHTrial
open Set HHField

theorem audit_residual {p : Packet} (h : audit p = true)
    (ha : anOK p.y.u p.e.an p.r.an p.D = true) :
    ∀ t ∈ Icc (0:ℝ) (1/16), ∀ i, |field HH26.J0 (p.ref t) i - p.vel t i| ≤
      10^7/(p.D:ℝ) := by
  intro t ht i
  obtain ⟨am,bm,an,bn,ah,bh⟩ := rate_sound h ha ht
  simp only [audit,fieldTests,Bool.and_eq_true,decide_eq_true_eq] at h
  obtain ⟨⟨⟨⟨⟨d,_,_,m,n,z,_⟩,_⟩,_⟩,_⟩,⟨⟨u,mg⟩,ng⟩,hg⟩ := h
  have dp : 0 < p.D := by omega
  fin_cases i
  · apply (voltage_residual dp u ht).trans
    exact div_le_div_of_nonneg_right (by norm_num) (by exact_mod_cast dp.le)
  · exact gate_transfer dp mg m ht am bm
  · exact gate_transfer dp ng n ht an bn
  · exact gate_transfer dp hg z ht ah bh

theorem audit_env {p : Packet} (h : audit p = true) : envOK p = true := by
  simp only [audit,Bool.and_eq_true] at h
  exact h.1.1.1.2

theorem certify {p : Packet} (h : audit p = true)
    (ha : anOK p.y.u p.e.an p.r.an p.D = true) : Accurate p :=
  physical (audit_env h) (audit_residual h ha)
end HHTrial
#print axioms HHTrial.certify

````

### `formal/ETrial.lean`

````lean
<!-- R7 formal/ETrial.lean 3296 00c3629d72357aa0f06a89f31275129e2b71845a43eba5f65702a09f5feb8b90 -->
import PTrial
import ExpStability

/-!
# Checking an exponential along a dyadic trial

Write E for a proposed polynomial approximation of exp((k−u)/d).
The packed expression is d S² times E' + u'E/d, measured per ms.
A single signed Taylor evaluation fixes the integration constant.
-/
namespace HHTrial
open Set HHPacked

def expDefect (u e : P) (d : ℤ) : Expr :=
  .add (.mul (.const (16*d*S)) (.data (prime e)))
       (.mul (.const 16) (.mul (.data (prime u)) (.data e)))

def expOK (u e : P) (k d D : ℤ) : Bool :=
  decide (1 ≤ D ∧ D ≤ 10^55) &&
  decide (10 ≤ d) && initOK (k*S-u.headD 0) d (e.headD 0) &&
    small (expDefect u e d) (d * S^2 / D)

private theorem init (u e : P) (k d : ℤ) (h : initOK (k*S-u.headD 0) d (e.headD 0) = true) :
    |atP e 0 - Real.exp (((k:ℝ) - atP u 0)/d)| ≤ 1/10^58 := by
  have z (p : P) : atP p 0 = ((p.headD 0:ℤ):ℝ) / S := by
    cases p <;> simp [atP,curve,List.headD]
  have hc := init_sound h
  push_cast at hc
  rw [z,z,show ((k:ℝ) - ↑(u.headD 0) / S) / d =
    ((k:ℝ)*S - ↑(u.headD 0)) / (d*S) by
      rw [mul_comm (d:ℝ) (S:ℝ), div_mul_eq_div_div, sub_div _ _ (S:ℝ), mul_div_cancel_right₀ _ pos.ne']]
  exact hc

theorem exp_defect {u e : P} {k d D : ℤ} (ok : expOK u e k d D = true)
    {t : ℝ} (ht : t ∈ Icc (0:ℝ) (1/16)) :
    |dP e t - (-dP u t / d) * atP e t| ≤ 1/D := by
  simp only [expOK,Bool.and_eq_true,decide_eq_true_eq] at ok
  have dp : 0 < d := by linarith [ok.1.1.2]
  have hD : 0 < D := by linarith [ok.1.1.1.1]
  have dpos : (0:ℝ) < D := by exact_mod_cast hD
  have dr : (0:ℝ) < d := by exact_mod_cast dp
  have sr : (0:ℝ) < S := by norm_num [S]
  have den : (0:ℝ) < ↑(d * S^2 : ℤ) := by push_cast; positivity
  have eq : (expDefect u e d).value (t*16) =
      (dP e t - (-dP u t / d) * atP e t) * ↑(d * S^2 : ℤ) := by
    simp only [expDefect,Expr.value,dP,atP]
    push_cast
    field_simp
    ring
  have h := small_sound ok.2 ht
  rw [eq,abs_mul,abs_of_pos den] at h
  apply le_of_mul_le_mul_right _ den
  apply h.trans
  rw [one_div,inv_mul_eq_div,le_div_iff₀ (by positivity)]
  exact_mod_cast (Int.ediv_mul_le (d * S^(2:ℕ)) hD.ne')

theorem exp_sound {u e : P} {k d D : ℤ} (ok : expOK u e k d D = true)
    (slow : ∀ t ∈ Icc (0:ℝ) (1/16), |dP u t| ≤ 75)
    {t : ℝ} (ht : t ∈ Icc (0:ℝ) (1/16)) :
    |atP e t - Real.exp (((k:ℝ) - atP u t)/d)| ≤ 1/D := by
  have ck := ok
  simp only [expOK,Bool.and_eq_true,decide_eq_true_eq] at ck
  have dl : (10:ℝ) ≤ d := by exact_mod_cast ck.1.1.2
  have dp : (0:ℝ) < d := by linarith
  have hD : (1:ℝ) ≤ D := by exact_mod_cast ck.1.1.1.1
  have ds : (0:ℝ) < D := by linarith
  have hB : (D:ℝ) ≤ 10^55 := by exact_mod_cast ck.1.1.1.2
  apply le_trans _ (show (2:ℝ)*(1/10^58) + (1/D)/8 ≤ 1/D by
    field_simp
    linarith only [hB])
  refine HHPacked.First.exp_stable (E := atP e) (E' := dP e)
    (arg := fun t => ((k:ℝ) - atP u t)/d) (arg' := fun t => -dP u t / d)
    (init u e k d ck.1.2) (fun s _ => derivP e s) ?_ ?_ (fun _ h => exp_defect ok h) ht
  · intro s _
    exact ((derivP u s).const_sub (k:ℝ)).div_const d
  · intro s hs
    rw [abs_div,abs_neg,abs_of_pos dp,div_le_iff₀ dp]
    linarith only [slow s hs,dl]

end HHTrial
#print axioms HHTrial.exp_sound

````

### `formal/Edges.lean`

````lean
<!-- R7 formal/Edges.lean 5144 9502f509bccc56023a8ee90ecc41d3436fdc2f1f8053f0e6814b16beda8fd57a -->
import Gluing

/-! # Edgewise contraction implies simultaneous matching of all two-sided paths -/

noncomputable section
namespace HHGluing

structure EdgeSystem where
  slot : ℤ → ℤ → Type
  E : ∀ i j, EdgeData (slot i j)

namespace EdgeSystem
variable (A : EdgeSystem)

def Good := ∀ i j, HH.Edge i j → (A.E i j).Good

abbrev Index := Σ _k : ℤ, Σ i : ℤ, Σ j : ℤ, A.slot i j
abbrev Vector := A.Index → ℝ

def atEdge (x : A.Vector) (k i j : ℤ) : A.slot i j → ℝ :=
  fun a => x ⟨k,i,j,a⟩

def read (p : ℤ → ℤ) (x : A.Vector) (k : ℤ) : Ports :=
  let m := A.E (p k) (p (k+1))
  let v := A.atEdge x k (p k) (p (k+1))
  ![v m.a,v m.b,v m.c]

def neighbors (p : ℤ → ℤ) (x : A.Vector) (k : ℤ) : Ports :=
  ![A.read p x (k-1) 1,A.read p x (k-1) 2,A.read p x (k+1) 0]

def site (p : ℤ → ℤ) (x : A.Vector) (k : ℤ) : Ports :=
  ![A.read p x k 0,A.read p x (k-1) 1,A.read p x (k-1) 2]

def update (p : ℤ → ℤ) (x : A.Vector) : A.Vector
  | ⟨k,i,j,u⟩ =>
    if i = p k ∧ j = p (k+1) then
      (A.E i j).update (A.atEdge x k i j) (A.neighbors p x k) u
    else 0

variable {A} {x y : A.Vector} {p : ℤ → ℤ}

theorem atEdge_unit (ux : unit x) (k i j : ℤ) : unit (A.atEdge x k i j) :=
  fun a => ux ⟨k,i,j,a⟩

theorem read_unit (ux : unit x) (p : ℤ → ℤ) (k : ℤ) : unit (A.read p x k) := by
  intro i
  fin_cases i <;> exact ux _

theorem neighbors_unit (ux : unit x) (p : ℤ → ℤ) (k : ℤ) : unit (A.neighbors p x k) := by
  intro i
  fin_cases i
  · exact read_unit ux p (k-1) 1
  · exact read_unit ux p (k-1) 2
  · exact read_unit ux p (k+1) 0

theorem site_unit (ux : unit x) (p : ℤ → ℤ) (k : ℤ) : unit (A.site p x k) := by
  intro i
  fin_cases i
  · exact read_unit ux p k 0
  · exact read_unit ux p (k-1) 1
  · exact read_unit ux p (k-1) 2

theorem site_src (p : ℤ → ℤ) (x : A.Vector) (k : ℤ) :
    A.site p x k = src (A.E (p k) (p (k+1))) (A.atEdge x k (p k) (p (k+1)))
      (A.neighbors p x k) := rfl

theorem site_dst (p : ℤ → ℤ) (x : A.Vector) (k : ℤ) :
    A.site p x (k+1) = dst (A.E (p k) (p (k+1))) (A.atEdge x k (p k) (p (k+1)))
      (A.neighbors p x k) := by
  unfold site
  rw [add_sub_cancel_right]
  rfl

theorem Good.into (h : A.Good) (hp : HH.Path p) (x : A.Vector) (ux : unit x) :
    unit (A.update p x) := by
  rintro ⟨k,i,j,v⟩
  rw [update]
  split
  · obtain ⟨rfl,rfl⟩ := ‹i = p k ∧ j = p (k+1)›
    exact (h _ _ (hp k)).into _ _ (atEdge_unit ux _ _ _) (neighbors_unit ux p k) v
  · simp

theorem read_bound {d : ℝ} (h : ∀ i, |x i - y i| ≤ d) (p : ℤ → ℤ) (k : ℤ) (i : Fin 3) :
    |A.read p x k i - A.read p y k i| ≤ d := by
  fin_cases i <;> exact h _

theorem neighbors_bound {d : ℝ} (h : ∀ i, |x i - y i| ≤ d) (p : ℤ → ℤ) (k : ℤ) (i : Fin 3) :
    |A.neighbors p x k i - A.neighbors p y k i| ≤ d := by
  fin_cases i
  · exact read_bound h p (k-1) 1
  · exact read_bound h p (k-1) 2
  · exact read_bound h p (k+1) 0

theorem Good.bound (h : A.Good) (hp : HH.Path p) (x y : A.Vector)
    (ux : unit x) (uy : unit y) (d : ℝ) (hd : 0 ≤ d) (hxy : ∀ i, |x i - y i| ≤ d) :
    ∀ i, |A.update p x i - A.update p y i| ≤ 3/5*d := by
  rintro ⟨k,i,j,v⟩
  rw [update,update]
  split
  · obtain ⟨rfl,rfl⟩ := ‹i = p k ∧ j = p (k+1)›
    exact (h _ _ (hp k)).bound _ _ _ _ (atEdge_unit ux _ _ _) (neighbors_unit ux p k)
      (atEdge_unit uy _ _ _) (neighbors_unit uy p k) d hd (fun _ => hxy _)
      (neighbors_bound hxy p k) v
  · rw [sub_self,abs_zero]
    positivity

theorem Good.unique (h : A.Good) (hp : HH.Path p) :
    ∃! x, unit x ∧ A.update p x = x := solve (h.into hp) (h.bound hp)

theorem local_fixed (fix : A.update p x = x) (k : ℤ) :
    (A.E (p k) (p (k+1))).update (A.atEdge x k (p k) (p (k+1))) (A.neighbors p x k) =
      A.atEdge x k (p k) (p (k+1)) := by
  funext a
  have v := congrFun fix ⟨k,p k,p (k+1),a⟩
  rw [update,if_pos ⟨rfl,rfl⟩] at v
  exact v

/-- The local matching statement is only required at fixed points.
Its arguments are incoming b,c from one side and outgoing a from the other. -/
def Match (A : EdgeSystem) (R : ℤ → ℤ → Ports → Ports → Prop) :=
  ∀ i j, HH.Edge i j → ∀ v w, unit v → unit w → (A.E i j).update v w = v →
    R i j (src (A.E i j) v w) (dst (A.E i j) v w)

theorem matched {R : ℤ → ℤ → Ports → Ports → Prop} (m : A.Match R)
    (hp : HH.Path p) (ux : unit x) (fix : A.update p x = x) (k : ℤ) :
    R (p k) (p (k+1)) (A.site p x k) (A.site p x (k+1)) := by
  rw [site_src p x k,site_dst]
  exact m _ _ (hp k) _ _ (atEdge_unit ux _ _ _) (neighbors_unit ux p k) (local_fixed fix k)

theorem assemble {R : ℤ → ℤ → Ports → Ports → Prop} (h : A.Good) (m : A.Match R)
    (hp : HH.Path p) :
    ∃ z : ℤ → Ports, ∀ k, unit (z k) ∧ R (p k) (p (k+1)) (z k) (z (k+1)) := by
  obtain ⟨x,⟨ux,fx⟩,_⟩ := h.unique hp
  exact ⟨A.site p x,fun k => ⟨site_unit ux p k,matched m hp ux fx k⟩⟩

end EdgeSystem
end HHGluing
#print axioms HHGluing.EdgeSystem.Good.unique
#print axioms HHGluing.EdgeSystem.assemble

````

### `formal/Envelope.lean`

````lean
<!-- R7 formal/Envelope.lean 1379 a6a2f5822c0c87079b27bf0c38841ddea56c04d8710f5c37260f0ff8af18fa10 -->
import Packet

/-!
# Integer test for one moving symmetric error envelope

The coordinates and the two error boxes use the dyadic polynomial scale.
The residual budget is in units of 1/D. Intervals for the two states use
the constant term plus or minus the tail mass and a common outward pad.
-/
namespace HHTrial

def cushion : ℤ := -(-S / 1000)

def lowerP (y : P) : ℤ := y.headD 0 - HHPacked.mass y.tail - cushion
def upperP (y : P) : ℤ := y.headD 0 + HHPacked.mass y.tail + cushion

def vRate (y : Q P) (b : Q ℤ) : ℤ :=
  let m := upperP y.m
  let n := upperP y.n
  let h := upperP y.h
  let v := 115*S - lowerP y.u
  let k := 12*S + upperP y.u
  360*m^2*h*v*b.m + 144*n^3*k*b.n + 120*m^3*v*b.h

def envOK (p : Packet) : Bool :=
  let a := p.a
  let b := p.b
  let y := p.y
  let d := p.D
  decide (0 < d) &&
  decide (∀ i, 0 < a.get i ∧ a.get i ≤ b.get i ∧ 1000 * b.get i ≤ S) &&
  decide (-3*S ≤ lowerP y.u ∧ upperP y.u ≤ 14*S) &&
  decide (0 ≤ lowerP y.m ∧ 100*upperP y.m ≤ 21*S) &&
  decide (0 ≤ lowerP y.n ∧ 2*upperP y.n ≤ S) &&
  decide (0 ≤ lowerP y.h ∧ 100*upperP y.h ≤ 45*S) &&
  decide ((vRate y b)*d + 10^7*S^5 < 16*(b.u-a.u)*S^4*d) &&
  decide ((14*b.u-180*a.m)*d + 100*10^7*S < 1600*(b.m-a.m)*d) &&
  decide (b.u*d + 100*10^7*S < 1600*(b.n-a.n)*d) &&
  decide (14*b.u*d + 1000*10^7*S < 16000*(b.h-a.h)*d)

end HHTrial

````

### `formal/EnvelopeBound.lean`

````lean
<!-- R7 formal/EnvelopeBound.lean 5811 7d6276e0db5f8bf815f0a666397d8100eb104b1e88068c15b42f6c1294021b8b -->
import Envelope
import VoltageFace

/-! # The signed error face inequalities in physical units -/

noncomputable section
namespace HHTrial
open Set HHField

def lEdge (a : P) : ℝ := (lowerP a : ℝ) / S
def rEdge (a : P) : ℝ := (upperP a : ℝ) / S
def tol (p : Packet) : ℝ := 10^7/(p.D : ℝ)

def boost (y : Q P) (b : State) : ℝ :=
  let m := rEdge y.m
  let n := rEdge y.n
  let h := rEdge y.h
  let v := 115 - lEdge y.u
  let k := 12 + rEdge y.u
  360*m^2*h*v*b 1 + 144*n^3*k*b 2 + 120*m^3*v*b 3

structure VerifiedEnv (p : Packet) : Prop where
  small : ∀ i, 0 < p.a.real i ∧ p.a.real i ≤ p.b.real i ∧ p.b.real i ≤ 1/1000
  u : -3 ≤ lEdge p.y.u ∧ rEdge p.y.u ≤ 14
  m : 0 ≤ lEdge p.y.m ∧ rEdge p.y.m ≤ 21/100
  n : 0 ≤ lEdge p.y.n ∧ rEdge p.y.n ≤ 1/2
  h : 0 ≤ lEdge p.y.h ∧ rEdge p.y.h ≤ 45/100
  slope0 : boost p.y p.b.real + tol p < 16*(p.b.real 0-p.a.real 0)
  slope1 : (14/100)*p.b.real 0 - 18/10*p.a.real 1 + tol p < 16*(p.b.real 1-p.a.real 1)
  slope2 : (1/100)*p.b.real 0 + tol p < 16*(p.b.real 2-p.a.real 2)
  slope3 : (14/1000)*p.b.real 0 + tol p < 16*(p.b.real 3-p.a.real 3)

private theorem lower {a : P} {l : ℤ} (hl : l*S ≤ lowerP a) : (l:ℝ) ≤ lEdge a :=
  (le_div_iff₀ pos).mpr (by exact_mod_cast hl)

private theorem upper {a : P} {k n : ℤ} (hk : 0 < k) (hu : k*upperP a ≤ n*S) :
    rEdge a ≤ (n:ℝ) / k := by
  rw [rEdge,div_le_div_iff₀ pos (show (0:ℝ) < k by exact_mod_cast hk),mul_comm]
  exact_mod_cast hu

private theorem scale {a b : ℤ} (h : 0 < a ∧ a ≤ b ∧ 1000*b ≤ S) :
    0 < (a:ℝ)/S ∧ (a:ℝ)/S ≤ (b:ℝ)/S ∧ (b:ℝ)/S ≤ 1/1000 := by
  refine ⟨div_pos (by exact_mod_cast h.1) pos, div_le_div_of_nonneg_right
    (by exact_mod_cast h.2.1) pos.le,?_⟩
  rw [div_le_div_iff₀ pos (by norm_num),one_mul,mul_comm]
  exact_mod_cast h.2.2

private theorem boost_scale (y : Q P) (b : Q ℤ) :
    boost y b.real = (vRate y b : ℝ) / (S:ℝ)^5 := by
  unfold boost rEdge lEdge vRate
  change 360*((upperP y.m : ℝ)/S)^2*((upperP y.h : ℝ)/S)*
    (115-(lowerP y.u : ℝ)/S)*((b.m : ℝ)/S) +
    144*((upperP y.n : ℝ)/S)^3*(12+(upperP y.u : ℝ)/S)*((b.n : ℝ)/S) +
    120*((upperP y.m : ℝ)/S)^3*(115-(lowerP y.u : ℝ)/S)*((b.h : ℝ)/S) = _
  push_cast
  have hn := pos.ne'
  field_simp

private theorem slope0 {p : Packet} (hd : 0 < p.D)
    (h : vRate p.y p.b*p.D + 10^7*S^5 < 16*(p.b.u-p.a.u)*S^4*p.D) :
    boost p.y p.b.real + tol p < 16*(p.b.real 0-p.a.real 0) := by
  rw [boost_scale,tol]
  change _ < 16*((p.b.u:ℝ)/S-(p.a.u:ℝ)/S)
  have pd : (0:ℝ) < p.D := by exact_mod_cast hd
  have ps := pos
  have w : (vRate p.y p.b:ℝ)*p.D + 10^7*(S:ℝ)^5 <
      16*((p.b.u:ℝ)-p.a.u)*(S:ℝ)^4*p.D := by exact_mod_cast h
  field_simp
  linarith only [w]

private theorem slope1 {p : Packet} (hd : 0 < p.D)
    (h : (14*p.b.u-180*p.a.m)*p.D + 100*10^7*S < 1600*(p.b.m-p.a.m)*p.D) :
    (14/100)*p.b.real 0 - 18/10*p.a.real 1 + tol p < 16*(p.b.real 1-p.a.real 1) := by
  change 14/100*((p.b.u:ℝ)/S) - 18/10*((p.a.m:ℝ)/S) + 10^7/(p.D:ℝ) <
    16*((p.b.m:ℝ)/S-(p.a.m:ℝ)/S)
  have pd : (0:ℝ) < p.D := by exact_mod_cast hd
  have ps := pos
  have w : (14*(p.b.u:ℝ)-180*p.a.m)*p.D + 100*10^7*(S:ℝ) <
      1600*((p.b.m:ℝ)-p.a.m)*p.D := by exact_mod_cast h
  field_simp
  linarith only [w]

private theorem slope2 {p : Packet} (hd : 0 < p.D)
    (h : p.b.u*p.D + 100*10^7*S < 1600*(p.b.n-p.a.n)*p.D) :
    (1/100)*p.b.real 0 + tol p < 16*(p.b.real 2-p.a.real 2) := by
  change 1/100*((p.b.u:ℝ)/S) + 10^7/(p.D:ℝ) <
    16*((p.b.n:ℝ)/S-(p.a.n:ℝ)/S)
  have pd : (0:ℝ) < p.D := by exact_mod_cast hd
  have ps := pos
  have w : (p.b.u:ℝ)*p.D + 100*10^7*(S:ℝ) < 1600*((p.b.n:ℝ)-p.a.n)*p.D :=
    by exact_mod_cast h
  field_simp
  linarith only [w]

private theorem slope3 {p : Packet} (hd : 0 < p.D)
    (h : 14*p.b.u*p.D + 1000*10^7*S < 16000*(p.b.h-p.a.h)*p.D) :
    (14/1000)*p.b.real 0 + tol p < 16*(p.b.real 3-p.a.real 3) := by
  change 14/1000*((p.b.u:ℝ)/S) + 10^7/(p.D:ℝ) <
    16*((p.b.h:ℝ)/S-(p.a.h:ℝ)/S)
  have pd : (0:ℝ) < p.D := by exact_mod_cast hd
  have ps := pos
  have w : 14*(p.b.u:ℝ)*p.D + 1000*10^7*(S:ℝ) < 16000*((p.b.h:ℝ)-p.a.h)*p.D :=
    by exact_mod_cast h
  field_simp
  linarith only [w]

theorem env_sound {p : Packet} (ok : envOK p = true) : VerifiedEnv p := by
  simp only [envOK,Bool.and_eq_true,decide_eq_true_eq] at ok
  rcases ok with ⟨⟨⟨⟨⟨⟨⟨⟨⟨hd,hs⟩,u⟩,m⟩,n⟩,h⟩,a⟩,b⟩,c⟩,d⟩
  refine ⟨fun i => scale (hs i),?_,?_,?_,?_,slope0 hd a,slope1 hd b,slope2 hd c,slope3 hd d⟩
  · exact ⟨by simpa using lower u.1,by simpa using upper (k := 1) (n := 14) (a := p.y.u) (by decide) (by simpa using u.2)⟩
  · exact ⟨div_nonneg (by exact_mod_cast m.1) pos.le,by simpa using upper (by decide) m.2⟩
  · exact ⟨div_nonneg (by exact_mod_cast n.1) pos.le,by simpa using upper (k := 2) (n := 1) (a := p.y.n) (by decide) (by simpa using n.2)⟩
  · exact ⟨div_nonneg (by exact_mod_cast h.1) pos.le,by simpa using upper (by decide) h.2⟩

theorem on_range (a : P) {t x : ℝ} (ht : t ∈ Icc (0:ℝ) (1/16))
    (close : |x - atP a t| ≤ 1/1000) :
    lEdge a ≤ x ∧ x ≤ rEdge a := by
  have hd : (S:ℝ)/1000 ≤ cushion := by norm_num [S,cushion]
  have c := abs_le.mp close
  have h := abs_le.mp (approx a ht)
  unfold atP at c
  have hlo := (le_div_iff₀ pos).mp (show x - 1/1000 ≤ HHPacked.curve (t*16) a / S by linarith only [c.2])
  have hhi := (div_le_iff₀ pos).mp (show HHPacked.curve (t*16) a / S ≤ x + 1/1000 by linarith only [c.1])
  unfold lEdge rEdge lowerP upperP
  rw [div_le_iff₀ pos, le_div_iff₀ pos]
  push_cast
  constructor <;> linarith only [hlo,hhi,hd,h.1,h.2]

end HHTrial
#print axioms HHTrial.env_sound
#print axioms HHTrial.on_range

````

### `formal/ErrorFace.lean`

````lean
<!-- R7 formal/ErrorFace.lean 4331 509ec5e8dd4d02495f9d535e6601568cb80a7140115d5c68760466acd66a19fd -->
import Moving

/-!
# A posteriori error bounds by a moving pair of signed faces

Use the actual derivative of the error on each face, so the diagonal
feedback can have either sign. The derivative may depend on time.
-/
noncomputable section
namespace HHError
open Set HHField

private theorem earlier {f : ℝ → ℝ} {d t : ℝ} (ht : 0 < t)
    (hd : HasDerivAt f d t) (pos : 0 < d) (nonpos : f t ≤ 0) :
    ∃ s ∈ Ioo 0 t, f s < 0 := by
  have L := (hasDerivAt_iff_tendsto_slope_left_right.mp hd).1
  have I : ∀ᶠ s in nhdsWithin t (Iio t), s ∈ Ioo 0 t := Ioo_mem_nhdsLT ht
  obtain ⟨s,hs,hl⟩ := (I.and (L.eventually (lt_mem_nhds pos))).exists
  rw [slope_def_field] at hl
  have low := ((div_pos_iff.mp hl).resolve_left (fun h => (sub_neg.mpr hs.2).not_gt h.2)).1
  exact ⟨s,hs,(sub_neg.mp low).trans_le nonpos⟩

theorem signed {a b : State} {e g : ℝ → State} {w : ℝ} (hw : 0 < w)
    (hab : ∀ i, 0 < a i ∧ a i ≤ b i) (he : ∀ i, |e 0 i| < a i)
    (der : ∀ s ∈ Icc (0:ℝ) (1/w), ∀ i, HasDerivAt (fun t => e t i) (g s i) s)
    (cert : ∀ s ∈ Icc (0:ℝ) (1/w), (∀ i, |e s i| ≤ b i) →
      ∀ i, ∀ σ : ℝ, |σ| = 1 → a i ≤ σ*e s i → σ*g s i < w*(b i-a i)) :
    ∀ s ∈ Icc (0:ℝ) (1/w), ∀ i, |e s i| < b i := by
  let T := Icc (0:ℝ) (1/w)
  let u := fun (s : ℝ) (i : Fin 4) => HHMoving.line (a i) (b i) w s
  have range {s : ℝ} (hs : s ∈ T) (i : Fin 4) : u s i ∈ Icc (a i) (b i) :=
    HHMoving.inline_bounds hw hs le_rfl (hab i).2 (hab i).2 le_rfl
  let bad := ⋃ i, {s : ℝ | s ∈ T ∧ u s i ≤ |e s i|}
  have compact : IsCompact bad := by
    refine (isCompact_Icc (a := 0) (b := 1/w)).of_isClosed_subset ?_ ?_
    · apply isClosed_iUnion_of_finite
      intro i
      have ce : ContinuousOn (fun s => e s i) T :=
        fun s hs => (der s hs i).continuousAt.continuousWithinAt
      have cu : ContinuousOn (fun s => u s i) T := by unfold u HHMoving.line; fun_prop
      exact isClosed_Icc.isClosed_le cu ce.abs
    · intro s hs
      obtain ⟨_,hs'⟩ := mem_iUnion.mp hs
      exact hs'.1
  intro t ht i
  by_contra! fail
  obtain ⟨s,least⟩ := compact.exists_isLeast
    ⟨t,mem_iUnion.mpr ⟨i,ht,(range ht i).2.trans fail⟩⟩
  obtain ⟨j,hs,hj⟩ := mem_iUnion.mp least.1
  have pos : 0 < s := lt_of_le_of_ne hs.1 (by
    intro eq
    subst s
    exact (he j).not_ge ((range hs j).1.trans hj))
  have prior (v : ℝ) (hv : v ∈ Ioo 0 s) (k : Fin 4) : |e v k| < u v k :=
    lt_of_not_ge fun badv => hv.2.not_ge
      (least.2 (mem_iUnion.mpr ⟨k,⟨hv.1.le,hv.2.le.trans hs.2⟩,badv⟩))
  have du (k : Fin 4) : HasDerivAt (fun t => u t k) (w*(b k-a k)) s := by
    simpa only [u,HHMoving.line,one_mul] using
      (((hasDerivAt_id' s).mul_const (w*(b k-a k))).const_add (a k))
  have now (k : Fin 4) : |e s k| ≤ b k := by
    have near : ∀ᶠ t in nhdsWithin s (Iio s), t ∈ Ioo 0 s := Ioo_mem_nhdsLT pos
    have dx := (der s hs k).continuousAt.abs.continuousWithinAt (s := Iio s)
    exact (le_of_tendsto_of_tendsto dx (du k).continuousAt.continuousWithinAt
      (near.mono fun v hv => (prior v hv k).le)).trans (range hs k).2
  obtain ⟨σ,hσ,eq⟩ : ∃ σ : ℝ, |σ| = 1 ∧ σ*e s j = |e s j| := by
    rcases le_total 0 (e s j) with h|h
    · exact ⟨1,abs_one,by rw [one_mul,abs_of_nonneg h]⟩
    · exact ⟨-1,by norm_num,by rw [neg_one_mul,abs_of_nonpos h]⟩
  have face : u s j ≤ σ*e s j := eq.symm ▸ hj
  have good := cert s hs now j σ hσ ((range hs j).1.trans face)
  obtain ⟨t,ht,res⟩ := earlier pos ((du j).sub ((der s hs j).const_mul σ))
    (sub_pos.mpr good) (sub_nonpos.mpr face)
  have lim : σ*e t j ≤ |e t j| := by
    simpa only [abs_mul,hσ,one_mul] using le_abs_self (σ*e t j)
  exact (prior t ht j).not_ge ((sub_neg.mp res).le.trans lim)

theorem compare {a b : State} {e g : ℝ → State}
    (hab : ∀ i, 0 < a i ∧ a i ≤ b i) (he : ∀ i, |e 0 i| < a i)
    (der : ∀ s ∈ Icc (0:ℝ) (1/16), ∀ i, HasDerivAt (fun t => e t i) (g s i) s)
    (cert : ∀ s ∈ Icc (0:ℝ) (1/16), (∀ i, |e s i| ≤ b i) →
      ∀ i, ∀ σ : ℝ, |σ| = 1 → a i ≤ σ*e s i → σ*g s i < 16*(b i-a i)) :
    ∀ s ∈ Icc (0:ℝ) (1/16), ∀ i, |e s i| < b i :=
  signed (by norm_num : (0:ℝ) < 16) hab he der cert

end HHError
#print axioms HHError.compare

````

### `formal/ExtraFace.lean`

````lean
<!-- R7 formal/ExtraFace.lean 4378 a0832ebd90909901f2307b9dff09c62edec9003e13b4d1502ed458524ef82a12 -->
import VoltageFace
import GateFace

/-!
# Improved one-sided constants for small voltage excursions

The voltage loss retains the full passive conductance. At every positive
activation argument, the sodium-rate slope is at most half the global
bound. Neither inequality needs a complex enclosure.
-/
noncomputable section
namespace HHError
open Set Real HHRates HHField

private theorem twice_exp (z : ℝ) (hz : 0 < z) : 2*z*exp z ≤ (exp z)^2 - 1 := by
  let f := fun x : ℝ => exp x - exp (-x) - 2*x
  have mono : Monotone f := by
    have d (x : ℝ) : HasDerivAt f (exp x + exp (-x) - 2) x := by
      have dh := (hasDerivAt_exp x).sub ((hasDerivAt_id' x).neg.exp)
      rw [show exp x + exp (-x) - 2 = exp x - exp (-x)*(-1) - 2*1 by ring]
      exact dh.sub ((hasDerivAt_id' x).const_mul 2)
    refine monotone_of_hasDerivAt_nonneg d ?_
    intro x
    change 0 ≤ exp x + exp (-x) - 2
    linarith only [add_one_le_exp x,add_one_le_exp (-x)]
  have w := mono hz.le
  simp only [f,exp_zero,neg_zero,sub_self,mul_zero] at w
  have v := mul_le_mul_of_nonneg_right w (exp_pos z).le
  have e : exp (-z)*exp z = 1 := by rw [← exp_add,neg_add_cancel,exp_zero]
  linarith only [v,e]

theorem half_psi {x y : ℝ} (hx : 0 < x) (hy : 0 < y) :
    |ψ x - ψ y| ≤ (1/2)*|x-y| := by
  let f := fun z : ℝ => z/(exp z-1)
  let g := fun z : ℝ => ((exp z-1)-z*exp z)/(exp z-1)^2
  have deriv (z : ℝ) (h : 0 < z) : HasDerivAt f (g z) z := by
    have nz := (sub_pos.mpr (one_lt_exp_iff.mpr h)).ne'
    rw [show g z = (1*(exp z - 1)-z*exp z)/(exp z - 1)^2 by simp [g]]
    exact (hasDerivAt_id' z).div ((hasDerivAt_exp z).sub_const 1) nz
  have lo (z : ℝ) (h : 0 < z) : -(1/2) ≤ g z := by
    have ph := sub_pos.mpr (one_lt_exp_iff.mpr h)
    rw [show g z = _ from rfl,le_div_iff₀ (by positivity)]
    linarith only [twice_exp z h]
  have ord (u v : ℝ) (hu : 0 < u) (uv : u < v) :
      |ψ u - ψ v| ≤ (1/2)*|u-v| := by
    have cv : ContinuousOn f (Icc u v) :=
      fun z hz => (deriv z (hu.trans_le hz.1)).continuousAt.continuousWithinAt
    obtain ⟨z,hz,eq⟩ := exists_hasDerivAt_eq_slope f g uv cv (fun t ht => deriv t (hu.trans ht.1))
    rw [eq_div_iff (sub_pos.mpr uv).ne'] at eq
    have h := mul_le_mul_of_nonneg_right (lo z (hu.trans hz.1)) (sub_nonneg.mpr uv.le)
    rw [eq] at h
    rw [abs_of_nonneg (sub_nonneg.mpr (psi_anti uv.le)),abs_of_nonpos (sub_nonpos.mpr uv.le),
      psi_ne hu.ne',psi_ne (hu.trans uv).ne']
    unfold f at h
    linarith only [h]
  rcases lt_trichotomy x y with hv|hv|hv
  · exact ord x y hx hv
  · simp [hv]
  · rw [abs_sub_comm,abs_sub_comm x y]
    exact ord y x hy hv

theorem am_sharp {u v : ℝ} (hu : u ≤ 14) (hv : v ≤ 14) :
    |am u - am v| ≤ (1/20)*|u-v| := by
  refine (half_psi (x := (25-u)/10) (y := (25-v)/10) (by linarith) (by linarith)).trans ?_
  rw [show (25-u)/10 - (25-v)/10 = -(u-v)/10 by ring,abs_div,abs_neg]
  norm_num
  exact le_of_eq (by ring)

theorem vloss {J : ℝ} {x y b : State} {σ M N H V K L a : ℝ}
    (hs : |σ|=1) (near : ∀ i, |x i - y i| ≤ b i)
    (ha : 0 ≤ a) (dir : a ≤ σ*(x 0-y 0)) (mx : peak (x 1) (y 1) ≤ M)
    (nx : peak (x 2) (y 2) ≤ N) (hx : peak (x 3) (y 3) ≤ H)
    (v : |115-y 0| ≤ V) (k : |y 0+12| ≤ K) (mp : 0 ≤ x 1) (hp : 0 ≤ x 3)
    (loss : L ≤ 120*(x 1)^3*(x 3)+36*(x 2)^4+3/10) :
    σ*(field J x 0 - field J y 0) ≤
      360*M^2*H*V*b 1 + 144*N^3*K*b 2 + 120*M^3*V*b 3 - L*a := by
  let z : State := ![y 0,x 1,x 2,x 3]
  have close : ∀ i, |z i - y i| ≤ b i := by
    intro i
    fin_cases i
    · simpa [z] using (abs_nonneg _).trans (near 0)
    · exact near 1
    · exact near 2
    · exact near 3
  have w := vface (J := J) hs close (by simp [z]) mx nx hx v k mp hp
  have split :
      σ*(field J x 0 - field J y 0) =
        σ*(field J z 0 - field J y 0) -
          (120*(x 1)^3*(x 3)+36*(x 2)^4+3/10) * (σ*(x 0-y 0)) := by
    change σ*(voltage J x - voltage J y) =
      σ*(voltage J z - voltage J y) -
        (120*(x 1)^3*(x 3)+36*(x 2)^4+3/10) * (σ*(x 0-y 0))
    have z₀ : z 0 = y 0 := rfl
    have z₁ : z 1 = x 1 := rfl
    have z₂ : z 2 = x 2 := rfl
    have z₃ : z 3 = x 3 := rfl
    unfold voltage
    rw [z₀,z₁,z₂,z₃]
    ring
  rw [split]
  exact sub_le_sub w (mul_le_mul loss dir ha (by positivity))

end HHError
#print axioms HHError.am_sharp
#print axioms HHError.vloss

````

### `formal/GateFace.lean`

````lean
<!-- R7 formal/GateFace.lean 3776 493ec9ece0f9d1c3128e82a55462b62d40f618d61b9ae9e1c513a62bca8ff6ae -->
import HHField
import Growth

/-!
# Signed error bounds for the three HH gates

Use the actual derivative in each gate at a face of the error box to
retain its negative feedback. Only the voltage discrepancy is unsigned.
-/
noncomputable section
namespace HHError
open HHField

private theorem exp_bound {u d : ℝ} (hu : -3 ≤ u) (hd : 18 ≤ d) :
    Real.exp (-u/d) ≤ 6/5 := by
  have e := HHRates.tangent 0 (1/6)
  rw [Real.exp_zero] at e
  have h : -u/d ≤ 1/6 := (div_le_iff₀ (by linarith : 0 < d)).mpr (by linarith)
  exact (Real.exp_le_exp.mpr h).trans (by linarith)

private theorem peaks {u : ℝ} (hu : -3 ≤ u) :
    |bm u| ≤ 24/5 ∧ |bn u| ≤ 3/20 ∧ |ah u| ≤ 9/100 := by
  unfold bm bn ah
  rw [abs_of_pos (by positivity : 0 < 4 * Real.exp (-u/18)),
    abs_of_pos (by positivity : 0 < Real.exp (-u/80)/8),
    abs_of_pos (by positivity : 0 < 7/100 * Real.exp (-u/20))]
  exact ⟨by linarith [exp_bound hu (by norm_num : (18:ℝ) ≤ 18)],
    by linarith [exp_bound hu (by norm_num : (18:ℝ) ≤ 80)],
    by linarith [exp_bound hu (by norm_num : (18:ℝ) ≤ 20)]⟩

private theorem signed_gate {σ a b c d A B g k u v e p r : ℝ}
    (hs : |σ| = 1) (diff : |u-v| ≤ e) (hg : 0 ≤ σ*(g-k))
    (ha : |a-c| ≤ A * |u-v|) (hb : |b-d| ≤ B * |u-v|)
    (rate : r ≤ a+b) (pk : A*|1-k| + B*|k| ≤ p) (pos : 0 ≤ p) :
    σ*(gate a b g - gate c d k) ≤ p*e - r*(σ*(g-k)) := by
  have h : σ*(gate a b k - gate c d k) ≤ p*e := by
    apply (le_abs_self _).trans
    rw [abs_mul,hs,one_mul]
    have a₁ := gate_lip k k ha hb
    rw [sub_self,abs_zero,mul_zero,add_zero] at a₁
    exact a₁.trans (mul_le_mul pk diff (abs_nonneg _) pos)
  rw [show σ*(gate a b g - gate c d k) =
       σ*(gate a b k - gate c d k) - (a+b)*(σ*(g-k)) by unfold gate;ring]
  exact sub_le_sub h (mul_le_mul_of_nonneg_right rate hg)

theorem gates {J : ℝ} {x y b : State} {σ : ℝ} (hs : |σ|=1)
    (near : ∀ i, |x i - y i| ≤ b i) (xu : -3 ≤ x 0 ∧ x 0 ≤ 14)
    (yu : -3 ≤ y 0 ∧ y 0 ≤ 14) (m : 0 ≤ y 1 ∧ y 1 ≤ 21/100)
    (n : 0 ≤ y 2 ∧ y 2 ≤ 1) (h : 0 ≤ y 3 ∧ y 3 ≤ 45/100) :
    (0 ≤ σ*(x 1-y 1) → σ*(field J x 1 - field J y 1) ≤ (14/100)*b 0 - (18/10)*(σ*(x 1-y 1))) ∧
    (0 ≤ σ*(x 2-y 2) → σ*(field J x 2 - field J y 2) ≤ (1/100)*b 0) ∧
    (0 ≤ σ*(x 3-y 3) → σ*(field J x 3 - field J y 3) ≤ (14/1000)*b 0) := by
  obtain ⟨a,c,d⟩ := peaks xu.1
  obtain ⟨e,f,g⟩ := peaks yu.1
  refine ⟨fun w => ?_,fun w => ?_,fun w => ?_⟩
  · apply signed_gate hs (near 0) w (am_lip _ _) (bm_lip _ _) _ _ (by norm_num)
    · have r : 99/50 ≤ am (x 0) + bm (x 0) := HHBox.m_rate _
      exact le_trans (by norm_num) r
    · rw [abs_of_nonneg (by linarith [m.2] : 0 ≤ 1-y 1),abs_of_nonneg m.1]
      unfold peak
      linarith only [mul_le_mul_of_nonneg_right (max_le a e) m.1,m.2]
  · have r : 0 ≤ an (x 0) + bn (x 0) := by
      unfold an bn
      have := HHRates.psi_pos ((10-x 0)/10)
      positivity
    have aux := signed_gate (p:=1/100) hs (near 0) w (an_lip _ _) (bn_lip _ _) r
    simp only [zero_mul,sub_zero] at aux
    apply aux _ (by norm_num)
    rw [abs_of_nonneg (by linarith [n.2] : 0 ≤ 1-y 2),abs_of_nonneg n.1]
    unfold peak
    linarith only [mul_le_mul_of_nonneg_right (max_le c f) n.1,n.1]
  · have r : 0 ≤ ah (x 0) + bh (x 0) := by unfold ah bh HHRates.logistic; positivity
    have aux := signed_gate (p:=14/1000) hs (near 0) w (ah_lip _ _) (bh_lip _ _) r
    simp only [zero_mul,sub_zero] at aux
    apply aux _ (by norm_num)
    have pos : 0 ≤ 1-y 3 := by linarith [h.2]
    rw [abs_of_nonneg pos,abs_of_nonneg h.1]
    unfold peak
    linarith only [mul_le_mul_of_nonneg_right (max_le d g) pos,h.2]

end HHError
#print axioms HHError.gates

````

### `formal/Geometry26.lean`

````lean
<!-- R7 formal/Geometry26.lean 5402 7aa873d81e4817bb437118508e21fc8d6834b261034a51fb3374046735d2b509 -->
import Vertices

/-! Exact launch, time and marker bounds for the 26-vertex witness. -/
noncomputable section
namespace HH26
open HHHit HHSection Set

def inside (k a b : ℤ) : Prop :=
  a*S ≤ 10^6 * grid k ∧ 10^6 * grid k ≤ b*S

private theorem data : ∀ j : Fin 26,
    (let t := trial j.val
     inside t.m 85010 85090 ∧ inside t.n 376490 376990 ∧ inside t.h 433460 437280 ∧
     inside t.t 15850000 18346000 ∧
     (j.val ≠ 7 → 10^6 * grid t.h ≤ 437244*S ∨ 437249*S ≤ 10^6 * grid t.h)) := by
  unfold inside
  decide +kernel

private theorem ineq (x a b : ℤ) (h : inside x a b) :
    (a:ℝ)/10^6 ≤ val (grid x) ∧ val (grid x) ≤ (b:ℝ)/10^6 := by
  have pos : (0:ℝ) < (S:ℝ) := by norm_num [S]
  unfold val
  rw [div_le_div_iff₀ (by norm_num) pos,div_le_div_iff₀ pos (by norm_num)]
  rw [mul_comm _ ((10:ℝ)^6)]
  exact_mod_cast (show a*S ≤ 10^6 * grid x ∧ 10^6 * grid x ≤ b*S from h)

variable {i : ℤ} {x y : State} {q : Y}

theorem center_box (hi : Valid i) :
    (85010/10^6 ≤ (center i).2.1 ∧ (center i).2.1 ≤ 85090/10^6) ∧
    (376490/10^6 ≤ (center i).2.2.1 ∧ (center i).2.2.1 ≤ 376990/10^6) ∧
    (433460/10^6 ≤ (center i).2.2.2 ∧ (center i).2.2.2 ≤ 437280/10^6) ∧
    1585/100 ≤ T i ∧ T i ≤ 18346/1000 := by
  unfold Valid at hi
  have r := data ⟨i.toNat,by omega⟩
  obtain ⟨a,b,c,d,_⟩ := r
  refine ⟨?_,?_,?_,?_⟩
  · simpa only [center,Int.cast_ofNat] using ineq _ _ _ a
  · simpa only [center,Int.cast_ofNat] using ineq _ _ _ b
  · simpa only [center,Int.cast_ofNat] using ineq _ _ _ c
  · have k := ineq _ _ _ d
    norm_num [T] at k ⊢
    exact k

theorem eta_pos : 0 < eta ∧ eta ≤ 5/10^9 := by norm_num [eta,val,S,B]

theorem time_bounds (hi : Valid i) {τ : ℝ} (ht : |τ| ≤ 1) :
    15 < T i - eta*τ ∧ T i - eta*τ < 19 := by
  have h : |eta*τ| ≤ 5/10^9 := by
    rw [abs_mul,abs_of_pos eta_pos.1]
    exact (mul_le_of_le_one_right eta_pos.1.le ht).trans eta_pos.2
  obtain ⟨a,b⟩ := abs_le.mp h
  obtain ⟨_,_,_,d,e⟩ := center_box hi
  constructor <;> linarith

set_option maxHeartbeats 1000000 in
theorem point_inj (i : ℤ) : Function.Injective (point i) := by
  intro p q e
  have g := congrArg (fun z : State => z.2) e
  simp [point,dot,M,N,H,row,val,B,S] at g
  obtain ⟨h,k,l⟩ := g
  refine Prod.ext ?_ (Prod.ext ?_ ?_) <;> linarith

set_option maxHeartbeats 1500000 in
theorem small (hp : q ∈ cube) :
    |dot M q| ≤ 1/10^10 ∧ |dot N q| ≤ 1/10^10 ∧ |dot H q| ≤ 1/10^10 := by
  obtain ⟨⟨a,b⟩,⟨c,d⟩,e,f⟩ := hp
  norm_num [dot,M,N,H,row,val,B,S]
  refine ⟨?_,?_,?_⟩ <;> apply abs_le.mpr <;> constructor <;> linarith

theorem in_gate_box (hi : Valid i) (hx : x ∈ region i) :
    x.1 = 9/2 ∧ HHGeometry.GateBox (R := ℝ) ⟨x.2.1,x.2.2.1,x.2.2.2⟩ := by
  obtain ⟨q,hp,rfl⟩ := hx
  obtain ⟨⟨a,b⟩,⟨c,d⟩,⟨e,f⟩,_⟩ := center_box hi
  obtain ⟨m,n,h⟩ := small hp
  simp only [abs_le] at m n h
  refine ⟨rfl,?_⟩
  simp only [HHGeometry.GateBox,point]
  exact ⟨by linarith [m.1],by linarith [m.2],by linarith [n.1],by linarith [n.2],
    by linarith [h.1],by linarith [h.2]⟩

theorem launch (hi : Valid i) (hx : x ∈ region i) :
    Safe x ∧ x.1 = 9/2 ∧ 1203/1000 < (field J0 x).1 ∧ (field J0 x).1 < 1352/1000 := by
  obtain ⟨v,g⟩ := in_gate_box hi hx
  refine ⟨?_,v,?_⟩
  · obtain ⟨a,b,c,d,e,f⟩ := g
    simp only [Safe,v]
    exact ⟨by norm_num,by constructor <;> linarith,by constructor <;> linarith,
      by constructor <;> linarith⟩
  · have r := HHGeometry.v_bound g (show HHGeometry.InBand J0 by
      norm_num [HHGeometry.InBand,HHGeometry.Near,J0])
    simp only [HHGeometry.voltage_rate] at r
    have e : (field J0 x).1 = J0 + 120 * (1105/10) * x.2.1^3 * x.2.2.2 -
        36 * (165/10) * x.2.2.1^4 + (3/10)*(6113/1000) := by
      simp only [field,drive,v]; ring
    exact e.symm ▸ r

theorem apart (hi : Valid i) (ne : i ≠ 7) :
    (center i).2.2.2 ≤ 437244/10^6 ∨ 437249/10^6 ≤ (center i).2.2.2 := by
  unfold Valid at hi
  have a := (data ⟨i.toNat,by omega⟩).2.2.2.2 (by dsimp;omega)
  change 10^6 * grid (trial i.toNat).h ≤ 437244*S ∨
    437249*S ≤ 10^6 * grid (trial i.toNat).h at a
  have pos : (0:ℝ) < (S:ℝ) := by norm_num [S]
  simp only [center,val]
  rw [div_le_div_iff₀ pos (by norm_num),div_le_div_iff₀ (by norm_num) pos]
  rw [mul_comm _ ((10:ℝ)^6)]
  exact_mod_cast a

theorem separation (hi : Valid i) (ne : i ≠ 7) (hx : x ∈ region i)
    (hy : y ∈ region 7) : 1/10^6 < dist x y := by
  have c : 437246/10^6 ≤ (center 7).2.2.2 ∧ (center 7).2.2.2 ≤ 437247/10^6 := by
    simpa only [center,Int.cast_ofNat] using ineq _ 437246 437247 (show inside (trial (7:ℤ).toNat).h 437246 437247 by unfold inside; decide +kernel)
  obtain ⟨p,hp,rfl⟩ := hx
  obtain ⟨q,hq,rfl⟩ := hy
  have a := abs_le.mp (small hp).2.2
  have b := abs_le.mp (small hq).2.2
  simp only [Prod.dist_eq]
  apply lt_of_lt_of_le _ (le_max_right _ _)
  apply lt_of_lt_of_le _ (le_max_right _ _)
  apply lt_of_lt_of_le _ (le_max_right _ _)
  simp only [Real.dist_eq,point]
  rw [lt_abs]
  rcases apart hi ne with f|f
  · exact Or.inr (by linarith [c.1,a.2,b.1])
  · exact Or.inl (by linarith [c.2,a.1,b.2])

end HH26
#print axioms HH26.time_bounds
#print axioms HH26.point_inj
#print axioms HH26.launch
#print axioms HH26.separation

````

### `formal/Gluing.lean`

````lean
<!-- R7 formal/Gluing.lean 4576 e6360f19dc4364ee3bc26596c6750637b03fc3af1aedaaa219602949b0eab39f -->
import Marker
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith

/-!
# Simultaneous matching on the two-sided 26-vertex graph

The set of slots can depend on the edge, so different flight durations
may use different shooting dimensions. The product below has one copy at
every integer time and every edge. The inactive copies are set to zero.
No metric on the product topology or uniform bound on dimension is needed.
-/
noncomputable section
namespace HHGluing
open Filter Topology

abbrev Ports := Fin 3 → ℝ

def unit {ι : Type} (x : ι → ℝ) := ∀ a, |x a| ≤ 1

structure EdgeData (ι : Type) where
  a : ι
  b : ι
  c : ι
  update : (ι → ℝ) → Ports → ι → ℝ

structure EdgeData.Good {ι : Type} (E : EdgeData ι) : Prop where
  into : ∀ x p, unit x → unit p → unit (E.update x p)
  bound : ∀ x p y r, unit x → unit p → unit y → unit r →
    ∀ d : ℝ, 0 ≤ d → (∀ i, |x i - y i| ≤ d) → (∀ i, |p i - r i| ≤ d) →
      ∀ i, |E.update x p i - E.update y r i| ≤ 3/5*d

/-- Ports are normalized. The three local slots carry a,b',c', while
the neighboring unknowns carry b,c,a'. -/
def src {ι : Type} (E : EdgeData ι) (x : ι → ℝ) (p : Ports) : Ports :=
  ![x E.a,p 0,p 1]
def dst {ι : Type} (E : EdgeData ι) (x : ι → ℝ) (p : Ports) : Ports :=
  ![p 2,x E.b,x E.c]

section Picard
variable {ι : Type} {F : (ι → ℝ) → ι → ℝ}

/-- Row bounds with a common factor give a unique bounded solution,
including on an infinite product of normalized coordinates. -/
theorem solve (into : ∀ x, unit x → unit (F x))
    (bound : ∀ x y, unit x → unit y → ∀ d : ℝ, 0 ≤ d →
      (∀ i, |x i - y i| ≤ d) → ∀ i, |F x i - F y i| ≤ 3/5 * d) :
    ∃! z, unit z ∧ F z = z := by
  let q : ℝ := 3/5
  have lo : 0 ≤ q := by norm_num [q]
  have hi : q < 1 := by norm_num [q]
  have zero := tendsto_pow_atTop_nhds_zero_of_lt_one lo hi
  let x (n : ℕ) : ι → ℝ := F^[n] 0
  have next (n : ℕ) : x (n+1) = F (x n) := Function.iterate_succ_apply' F n 0
  have u (n : ℕ) : unit (x n) := by
    induction n with
    | zero => intro i; simp [x]
    | succ n ih => rw [next]; exact into _ ih
  have diff (n : ℕ) : ∀ i, |x n i - x (n+1) i| ≤ 1 * q^n := by
    induction n with
    | zero =>
      intro i
      change |0 - x 1 i| ≤ _
      simpa using u 1 i
    | succ n ih =>
      have h := bound _ _ (u n) (u (n+1)) (1*q^n) (by positivity) ih
      intro i
      rw [next (n+1), next n]
      rw [next n] at h
      simpa only [one_mul,pow_succ',q] using h i
  have geom (i : ι) (n : ℕ) : dist (x n i) (x (n+1) i) ≤ 1 * q^n := by
    rw [Real.dist_eq]
    exact diff n i
  choose z lim using fun i =>
    cauchySeq_tendsto_of_complete (cauchySeq_of_le_geometric q 1
      (f := fun n => x n i) hi (geom i))
  have uz : unit z := fun i => le_of_tendsto (lim i).abs (Eventually.of_forall fun n => u n i)
  have error (n : ℕ) (i : ι) : |x n i - z i| ≤ 1 * q^n / (1-q) := by
    rw [← Real.dist_eq]
    exact dist_le_of_le_geometric_of_tendsto q 1 hi (geom i) (lim i) n
  have fixed : F z = z := by
    funext i
    have lim₁ := (((lim i).comp (tendsto_add_atTop_nat 1)).sub
      (tendsto_const_nhds (x := F z i))).abs
    have lim₂ : Tendsto (fun n : ℕ => (3:ℝ)/5 * (1 * q^n / (1-q))) atTop (𝓝 0) := by
      simpa using ((zero.const_mul (1:ℝ)).div_const (1-q)).const_mul ((3:ℝ)/5)
    have h : |z i - F z i| ≤ 0 := by
      apply le_of_tendsto_of_tendsto lim₁ lim₂
      refine Eventually.of_forall ?_
      intro n
      change |x (n+1) i - F z i| ≤ _
      rw [next]
      exact bound _ _ (u n) uz _ (div_nonneg (by positivity) (sub_nonneg.mpr hi.le)) (error n) i
    exact (sub_eq_zero.mp (abs_nonpos_iff.mp h)).symm
  refine ⟨z,⟨uz,fixed⟩,?_⟩
  rintro y ⟨uy,fy⟩
  have close (n : ℕ) : ∀ i, |y i - z i| ≤ 2 * q^n := by
    induction n with
    | zero =>
      intro i
      rw [pow_zero,mul_one]
      exact (abs_sub _ _).trans (by linarith [uy i,uz i])
    | succ n ih =>
      have h := bound _ _ uy uz _ (mul_nonneg (by norm_num) (pow_nonneg lo n)) ih
      rw [fy,fixed] at h
      intro i
      rw [pow_succ',mul_left_comm]
      exact h i
  funext i
  apply sub_eq_zero.mp
  apply abs_nonpos_iff.mp
  exact le_of_tendsto_of_tendsto tendsto_const_nhds
    (show Tendsto (fun n : ℕ => 2 * q^n) atTop (𝓝 0) by simpa using zero.const_mul (2:ℝ))
    (Eventually.of_forall fun n => close n i)

end Picard

end HHGluing
#print axioms HHGluing.solve

````

### `formal/GramTilt.lean`

````lean
<!-- R7 formal/GramTilt.lean 6197 a571dcd1b3d92631f8f6acd19b815a1137b45163ac2871d69c0ec8c181a1d31b -->
import Tilted
import GramTrack
import HHLink

/-!
# A finite propagation criterion for the physical tilted cover

The real matrices in Data encode signed affine endpoint transfers in a
scaled chart. Linear checks are separated from two analytic obligations:
a local endpoint enclosure on each input box, and a first crossing with
a bound on the short arc from that hit to the nominal terminal time.
Neither obligation assumes any returned gate coordinate inequality.
This file proves the implication, not the individual numerical premises.
-/
noncomputable section
namespace HH26.Gram
open Set HHHit HHSection HHGram
open scoped Matrix

abbrev V4 := Fin 4 → ℝ
abbrev V3 := Fin 3 → ℝ

def params (q : Y) : V3 := ![q.1,q.2.1,q.2.2]
def aim : Fin 3 → V3 := ![Pi.single 0 (3/2),0,0]
def limit : V3 := ![1/2,1,1]

theorem unit {q : Y} (h : q ∈ cube) : ∀ k, |params q k| ≤ 1 := by
  intro k
  fin_cases k
  · exact abs_le.mpr h.1
  · exact abs_le.mpr h.2.1
  · exact abs_le.mpr h.2.2

structure Data where
  N : ℕ
  mesh : ℕ → ℝ
  W : V4
  c : ℕ → V4
  R : ℕ → V4
  u : ℕ → V4
  e : ℕ → V4
  V : ℕ → Matrix (Fin 4) (Fin 3) ℝ
  C : ℕ → Matrix (Fin 4) (Fin 4) ℝ
  M : ℕ → Matrix (Fin 4) (Fin 4) ℝ
  H : Matrix (Fin 3) (Fin 4) ℝ
  tick : V4
  arc : V4
  b : V3

namespace Data
variable (d : Data)

/-- Absolute physical coordinates with each component divided by W.
The centers c, box radii R, errors, and clock vector use these units. -/
def scale (x : State) : V4 := fun k => HHLink.pack x k / d.W k
def pos (i : ℤ) (q : Y) (n : ℕ) := flow J0 (tilt i q,d.mesh n)
def dev (i : ℤ) (q : Y) (n : ℕ) := d.scale (d.pos i q n) - d.c n
def offset (j : ℤ) := d.c d.N - d.scale (center j)
def correction (i : ℤ) (q : Y) (t : ℝ) : V4 :=
  d.scale (flow J0 (tilt i q,t)) + ((T i - t)/eta) • d.tick -
    d.scale (flow J0 (tilt i q,T i))

/-- R at the last index can also be used for bracketing the hit.
The inverse condition uses just the three rows reading the gate chart.
It is an affine identity on the chart plus the clock column. -/
structure Linear (i j : ℤ) : Prop where
  positive : ∀ k, 0 < d.W k
  start : d.mesh 0 = 0
  finish : d.mesh d.N = T i
  times : ∀ n < d.N, 0 ≤ d.mesh n ∧ d.mesh n < d.mesh (n+1)
  init : ∀ q, d.scale (tilt i q) - d.c 0 = d.V 0 *ᵥ params q
  base : d.C 0 = 0
  lin : ∀ n < d.N, d.V (n+1) = d.M n * d.V n
  prop : ∀ n < d.N, d.C (n+1) = update (d.M n) (d.C n) (d.e n)
  errors : ∀ n ≤ d.N, ∀ k, 0 ≤ d.u n k ∧
    (↑(n*Fintype.card (Fin 4)):ℝ)*d.C n k k ≤ (d.u n k)^2
  inputs : ∀ n ≤ d.N, ∀ k, (∑ l, |d.V n k l|) + d.u n k ≤ d.R n k
  inverse : ∀ (y : Y) (s : ℝ),
    d.H *ᵥ (d.scale (point j y) - d.scale (center j) + s • d.tick) = params y
  budget : ∀ k, 0 ≤ d.b k ∧
    (↑(d.N*Fintype.card (Fin 4)):ℝ)*energy (d.C d.N) (d.H k) ≤ (d.b k)^2
  rows : ∀ k, |d.H k ⬝ᵥ d.offset j| + d.b k + (∑ l, |d.H k l| * d.arc l) +
    (∑ l, |(d.H k ᵥ* d.V d.N - aim k) l|) < limit k

structure Physical (i : ℤ) : Prop where
  step : ∀ n < d.N, ∀ z : State, Safe z →
    (∀ k, |(d.scale z - d.c n) k| ≤ d.R n k) →
    ∀ k, |(d.scale (flow J0 (z,d.mesh (n+1) - d.mesh n)) - d.c (n+1) -
      d.M n *ᵥ (d.scale z - d.c n)) k| ≤ d.e n k
  crossing : ∀ q ∈ cube,
    (∀ n ≤ d.N, ∀ k, |d.dev i q n k| ≤ d.R n k) →
    ∃ t, First (tilt i q) t ∧ |t-T i| < eta ∧ ∀ k, |d.correction i q t k| ≤ d.arc k

variable {d} {i j : ℤ}

theorem trace (hi : Valid i) (a : d.Linear i j) (p : d.Physical i)
    {q : Y} (hq : q ∈ cube) : ∀ n ≤ d.N,
    Tracks (n*Fintype.card (Fin 4)) (d.C n) (d.dev i q n - d.V n *ᵥ params q) := by
  have hz := (launch hi (patch_sub hi (show tilt i q ∈ patch i from ⟨q,hq,rfl⟩))).1
  refine along d.N (unit hq) (d.dev i q) d.R d.u d.e d.V d.C d.M ?_ a.base a.lin a.prop
    (fun n hn => a.errors n hn.le) (fun n hn => a.inputs n hn.le) ?_
  · rw [dev,pos,a.start,HH26.complete.start,a.init]
  intro n hn box k
  obtain ⟨h0,h1⟩ := a.times n hn
  have s := p.step n hn (d.pos i q n) (HH26.complete.safe _ hz _ h0) box k
  unfold pos at s
  rw [← HH26.complete.add hz h0 (sub_nonneg.mpr h1.le),add_sub_cancel] at s
  exact s

theorem edge (hi : Valid i) (a : d.Linear i j) (p : d.Physical i) : TiltedEdge i j := by
  intro q hq
  have tr := trace hi a p hq
  obtain ⟨t,hit,near,arc⟩ := p.crossing q hq fun n hn =>
    (tr n hn).box (unit hq) (a.errors n hn) (a.inputs n hn)
  refine ⟨t,hit,near,?_⟩
  let y := HH26.inv j (flow J0 (tilt i q,t))
  have eq : d.H *ᵥ (d.offset j + d.dev i q d.N + d.correction i q t) = params y := by
    have h := a.inverse y ((T i - t)/eta)
    have r : point j y = flow J0 (tilt i q,t) := point_inv _ hit.hit
    rw [r] at h
    rw [← h]
    congr 1
    unfold offset dev pos correction
    rw [a.finish]
    abel
  have bound (k : Fin 3) : |params y k - aim k ⬝ᵥ params q| < limit k := by
    rw [← eq]
    exact lt_of_le_of_lt (project (tr d.N le_rfl) (unit hq) (d.offset j) (d.H k)
      (aim k) arc (a.budget k).1 (a.budget k).2) (a.rows k)
  have e0 := bound 0
  have e1 := bound 1
  have e2 := bound 2
  change |y.1 - (Pi.single 0 (3/2) : V3) ⬝ᵥ params q| < 1/2 at e0
  change |y.2.1 - (0 : V3) ⬝ᵥ params q| < 1 at e1
  change |y.2.2 - (0 : V3) ⬝ᵥ params q| < 1 at e2
  rw [single_dotProduct] at e0
  rw [zero_dotProduct,sub_zero] at e1 e2
  exact ⟨e0,e1,e2⟩

end Data

def Family : Prop :=
  ∀ i j, HH.Edge i j → ∃ d : Data, d.Linear i j ∧ d.Physical i

theorem tilted (f : Family) : Tilted := by
  intro i j e
  obtain ⟨d,a,p⟩ := f i j e
  have hi : Valid i := by unfold HH.Edge at e; unfold Valid; omega
  exact Data.edge hi a p

theorem chaos (f : Family) : IsCompact invariant ∧ P '' invariant = invariant ∧
    InjOn P invariant ∧ ContinuousOn P invariant ∧ ContinuousOn clock invariant ∧
    (∀ x ∈ invariant, Starts x ∧ 15 < clock x ∧ clock x < 19) ∧
    0 < (Real.log rate : EReal) ∧ (Real.log rate : EReal) ≤ Dynamics.coverEntropy P invariant :=
  (tilted f).chaos

end HH26.Gram
#print axioms HH26.Gram.Data.edge
#print axioms HH26.Gram.chaos

````

### `formal/GramTrack.lean`

````lean
<!-- R7 formal/GramTrack.lean 3829 06041bfdf297257fdb785b404c86d8a2ddd15f398b7684c378ee1edad9f1b524 -->
import Gramian

/-!
# From local endpoint defects to a terminal projection estimate

A finite chain transports both a signed input response and a Gram matrix
for the defects. Each next endpoint estimate only needs to hold inside the
local box admitted for that step. The terminal row can remove an explicit
linear function of the same three inputs before taking magnitudes.
-/
noncomputable section
namespace HHGram
open Matrix

variable {ι τ : Type} [Fintype ι] [Fintype τ]
variable {p : τ → ℝ}

theorem row_bound {x e : ι → ℝ} (b : ∀ i, |x i| ≤ e i) (r : ι → ℝ) :
    |r ⬝ᵥ x| ≤ ∑ i, |r i| * e i := by
  apply (Finset.abs_sum_le_sum_abs _ _).trans
  refine Finset.sum_le_sum fun i _ => ?_
  rw [abs_mul]
  exact mul_le_mul_of_nonneg_left (b i) (abs_nonneg _)

theorem cube_row (hp : ∀ i, |p i| ≤ 1) (r : τ → ℝ) :
    |r ⬝ᵥ p| ≤ ∑ i, |r i| := by
  simpa only [mul_one] using row_bound hp r

theorem Tracks.box [DecidableEq ι] {x R u : ι → ℝ} {n : ℕ} {C : Matrix ι ι ℝ}
    {V : Matrix ι τ ℝ} (h : Tracks n C (x - V *ᵥ p)) (hp : ∀ i, |p i| ≤ 1)
    (hu : ∀ i, 0 ≤ u i ∧ (n:ℝ)*C i i ≤ (u i)^2)
    (hR : ∀ i, (∑ k, |V i k|) + u i ≤ R i) : ∀ i, |x i| ≤ R i := by
  intro i
  have a := h.component i (hu i).1 (hu i).2
  change |x i - V i ⬝ᵥ p| ≤ u i at a
  calc
    |x i| = |V i ⬝ᵥ p + (x i - V i ⬝ᵥ p)| := by rw [add_sub_cancel]
    _ ≤ _ := (abs_add_le _ _).trans ((add_le_add (cube_row hp (V i)) a).trans (hR i))

/-- V, C and M are exact real matrices, R is the normalized step domain,
u the current accumulated defect bound, e the next local defect bound. -/
theorem along [DecidableEq ι] (N : ℕ) (hp : ∀ i, |p i| ≤ 1)
    (x R u e : ℕ → ι → ℝ) (V : ℕ → Matrix ι τ ℝ) (C M : ℕ → Matrix ι ι ℝ)
    (init : x 0 = (V 0) *ᵥ p) (base : C 0 = 0)
    (lin : ∀ t < N, V (t+1) = M t * V t)
    (prop : ∀ t < N, C (t+1) = update (M t) (C t) (e t))
    (errors : ∀ t < N, ∀ i, 0 ≤ u t i ∧ (↑(t*Fintype.card ι):ℝ)*C t i i ≤ (u t i)^2)
    (inputs : ∀ t < N, ∀ i, (∑ k, |V t i k|) + u t i ≤ R t i)
    (localStep : ∀ t < N, (∀ i, |x t i| ≤ R t i) →
      ∀ i, |(x (t+1) - M t *ᵥ x t) i| ≤ e t i) :
    ∀ t ≤ N, Tracks (t*Fintype.card ι) (C t) (x t - V t *ᵥ p) := by
  intro t
  induction t with
  | zero =>
    intro _
    rw [init,sub_self,base,zero_mul]
    exact start
  | succ k ih =>
    intro hk
    have prev := ih (Nat.le_of_succ_le hk)
    have b := prev.box hp (errors k hk) (inputs k hk)
    rw [Nat.succ_mul,lin k hk,prop k hk]
    exact advance prev (localStep k hk b)

/-- Projecting the unknown terminal error through a signed inverse row.
For the first row of the chart, take aim = (3/2,0,0). For other rows
use aim = 0. The separate term ρ covers clock displacement errors. -/
theorem project {x ρ e : ι → ℝ} {n : ℕ} {C : Matrix ι ι ℝ}
    {V : Matrix ι τ ℝ} (h : Tracks n C (x - V *ᵥ p)) (hp : ∀ i, |p i| ≤ 1)
    (δ r : ι → ℝ) (aim : τ → ℝ) (arc : ∀ i, |ρ i| ≤ e i)
    {b : ℝ} (hb : 0 ≤ b) (cost : (n:ℝ)*energy C r ≤ b^2) :
    |r ⬝ᵥ (δ+x+ρ) - aim ⬝ᵥ p| ≤
    |r ⬝ᵥ δ| + b + (∑ i, |r i| * e i) + ∑ k, |(r ᵥ* V - aim) k| := by
  have eq : r ⬝ᵥ (δ+x+ρ) - aim ⬝ᵥ p =
      r ⬝ᵥ δ + r ⬝ᵥ (x - V *ᵥ p) + r ⬝ᵥ ρ + (r ᵥ* V - aim) ⬝ᵥ p := by
    rw [dotProduct_add,dotProduct_add,dotProduct_sub,Matrix.dotProduct_mulVec,sub_dotProduct]
    ring
  rw [eq]
  apply (abs_add_le _ _).trans
  refine add_le_add ?_ (cube_row hp _)
  apply (abs_add_le _ _).trans
  refine add_le_add ?_ (row_bound arc r)
  exact (abs_add_le _ _).trans (add_le_add le_rfl (h.support r hb cost))

end HHGram
#print axioms HHGram.along
#print axioms HHGram.project

````

### `formal/Gramian.lean`

````lean
<!-- R7 formal/Gramian.lean 4814 fa9513808f6d8845c60f308e22337d80e5ecf0970e27c74ac28052e03de42b3f -->
import HHField
import Mathlib.Data.Matrix.Basic

/-!
# Signed propagation with a fixed-size Gram matrix

Given independently bounded defects, C stores an upper bound on the
outer products of all accumulated error columns. The invariant bounds
all real linear forms at once, retaining correlations. No assumptions
of statistical independence, differentiability or complex extension
are used. This module proves the real propagation rule. Applying it to
the individual polynomial steps requires their separate enclosures.
-/
noncomputable section
namespace HHGram
open Matrix

variable {ι κ τ : Type} [Fintype ι] [Fintype κ] [Fintype τ]

def energy (C : Matrix ι ι ℝ) (r : ι → ℝ) : ℝ := r ⬝ᵥ (C *ᵥ r)

/-- The integer n counts the number of defect components so far. -/
def Tracks (n : ℕ) (C : Matrix ι ι ℝ) (x : ι → ℝ) : Prop :=
  ∀ r : ι → ℝ, 0 ≤ energy C r ∧ (r ⬝ᵥ x)^2 ≤ n * energy C r

variable {n m : ℕ} {C D : Matrix ι ι ℝ} {x y : ι → ℝ}

theorem start : Tracks 0 (0 : Matrix ι ι ℝ) 0 := by
  intro r
  simp [energy]

private theorem pair {p q a b : ℝ} (hp : 0 ≤ p) (hq : 0 ≤ q)
    (ha : a^2 ≤ n*p) (hb : b^2 ≤ m*q) :
    (a+b)^2 ≤ (↑(n+m) : ℝ)*(p+q) := by
  have h : (2*a*b)^2 ≤ ((n:ℝ)*q+m*p)^2 := by
    have u := mul_le_mul ha hb (sq_nonneg _) (le_trans (sq_nonneg a) ha)
    nlinarith only [u,sq_nonneg ((n:ℝ)*q-m*p)]
  have t := (abs_le.mp (abs_le_of_sq_le_sq h (by positivity))).2
  push_cast
  nlinarith only [ha,hb,t]

theorem Tracks.add (hx : Tracks n C x) (hy : Tracks m D y) :
    Tracks (n+m) (C+D) (x+y) := by
  intro r
  have ident : energy (C+D) r = energy C r + energy D r := by
    simp only [energy,add_mulVec,dotProduct_add]
  rw [ident,dotProduct_add]
  obtain ⟨a,b⟩ := hx r
  obtain ⟨c,d⟩ := hy r
  exact ⟨add_nonneg a c,pair a c b d⟩

theorem Tracks.push (hx : Tracks n C x) (M : Matrix κ ι ℝ) :
    Tracks n (M*C*Mᵀ) (M *ᵥ x) := by
  intro r
  have ident : energy (M*C*Mᵀ) r = energy C (r ᵥ* M) := by
    rw [energy,energy,← mulVec_mulVec,← mulVec_mulVec,Matrix.mulVec_transpose,
      Matrix.dotProduct_mulVec]
  rw [ident,Matrix.dotProduct_mulVec]
  exact hx _

/-- A box of new errors contributes only a diagonal matrix. -/
theorem fresh [DecidableEq ι] {e : ι → ℝ} (h : ∀ i, |x i| ≤ e i) :
    Tracks (Fintype.card ι) (diagonal fun i => e i ^ 2) x := by
  intro r
  have eq : energy (diagonal fun i => e i ^ 2) r = ∑ i, (r i * e i)^2 := by
    simp only [energy,dotProduct,mulVec_diagonal]
    exact Finset.sum_congr rfl fun i _ => by ring
  rw [eq]
  refine ⟨by positivity,?_⟩
  have u : (∑ i, r i * x i)^2 ≤ (∑ i, (r i * x i)^2) * ∑ _i : ι, (1:ℝ)^2 := by
    simpa only [mul_one] using
      Finset.sum_mul_sq_le_sq_mul_sq Finset.univ (fun i => r i * x i) (fun _ => (1:ℝ))
  simp only [one_pow, Finset.sum_const, Finset.card_univ, nsmul_eq_mul, mul_one] at u
  rw [mul_comm (↑(Fintype.card ι):ℝ)]
  apply u.trans
  apply mul_le_mul_of_nonneg_right _ (by positivity)
  refine Finset.sum_le_sum fun i _ => ?_
  rw [mul_pow,mul_pow]
  exact mul_le_mul_of_nonneg_left
    (sq_le_sq' (abs_le.mp (h i)).1 (abs_le.mp (h i)).2) (sq_nonneg _)

def update [DecidableEq κ] (M : Matrix κ ι ℝ) (C : Matrix ι ι ℝ) (e : κ → ℝ) :=
  M*C*Mᵀ + diagonal fun i => e i ^ 2

/-- The signed columns for the common free parameters p are propagated
exactly. No common sign or correlation information is needed for the new
local error. This estimate applies to arbitrary actual endpoint y'. -/
theorem advance [DecidableEq κ] {p : τ → ℝ} {V : Matrix ι τ ℝ}
    {M : Matrix κ ι ℝ} {y' e : κ → ℝ}
    (hb : Tracks n C (x - V *ᵥ p)) (err : ∀ i, |(y' - M *ᵥ x) i| ≤ e i) :
    Tracks (n+Fintype.card κ) (update M C e) (y' - (M*V) *ᵥ p) := by
  have h := (hb.push M).add (fresh err)
  rw [Matrix.mulVec_sub,Matrix.mulVec_mulVec] at h
  unfold update
  convert h using 1
  abel

/-- A terminal row r evaluated on the propagated errors. -/
theorem Tracks.support (hx : Tracks n C x) (r : ι → ℝ) {b : ℝ}
    (hb : 0 ≤ b) (h : (n:ℝ)*energy C r ≤ b^2) : |r ⬝ᵥ x| ≤ b :=
  abs_le_of_sq_le_sq ((hx r).2.trans h) hb

/-- Component bounds used to admit the next step. -/
theorem Tracks.component [DecidableEq ι] (hx : Tracks n C x) (i : ι) {b : ℝ}
    (hb : 0 ≤ b) (h : (n:ℝ)*C i i ≤ b^2) : |x i| ≤ b := by
  have e : energy C (Pi.single i 1) = C i i := by
    rw [energy,single_dotProduct,one_mul]
    change C i ⬝ᵥ Pi.single i (1:ℝ) = _
    rw [dotProduct_single,mul_one]
  have h' := hx.support (Pi.single i 1) hb (by rwa [e])
  rwa [single_dotProduct,one_mul] at h'

end HHGram
#print axioms HHGram.advance
#print axioms HHGram.Tracks.component
#print axioms HHGram.Tracks.support

````

### `formal/GraphEntropy.lean`

````lean
<!-- R7 formal/GraphEntropy.lean 6551 50867c03af03b45e78b959303dfa80ea52287dbb2a352869caf2a0539632edd0 -->
import Geometry26
import MarkerGrowth

/-!
# Consequences of realizing the 27 directed transitions

These are conditional on the existence of an orbit for every admissible
path, not merely on a separate orbit for each of the 27 arrows.
-/
noncomputable section
namespace HH26
open HH HHHit Dynamics Set Uniformity UniformSpace ExpGrowth
open scoped ENNReal ENat

variable {x y : State} {t s : ℝ}

def Starts (x : State) : Prop :=
  Safe x ∧ x.1 = 9/2 ∧ 0 < (field J0 x).1 ∧ ∃ t, First x t

theorem starts_of_region {i : ℤ} (hi : Valid i) (hx : x ∈ region i)
    (ht : First x t) : Starts x :=
  have l := launch hi hx
  ⟨l.1,l.2.1,lt_trans (by norm_num) l.2.2.1,t,ht⟩

private theorem ordered (a : Starts x) (b : Starts y) (f : First x t) (g : First y s)
    (e : P x = P y) : t ≤ s := by
  by_contra! lt
  rw [f.value,g.value] at e
  have pos : 0 < t-s := sub_pos.mpr lt
  have same : flow J0 (x,t-s) = y := by
    apply complete.injOn g.pos.le (complete.safe x a.1 _ pos.le) b.1
    change flow J0 (flow J0 (x,t-s),s) = flow J0 (y,s)
    rw [← complete.add a.1 pos.le g.pos.le,sub_add_cancel,e]
  have bad := f.earlier (t-s) pos (by linarith [g.pos]) (by rw [same,b.2.1])
  rw [same] at bad
  exact b.2.2.1.not_ge bad.le

theorem injective : InjOn P {x | Starts x} := by
  intro x hx y hy e
  change Starts x at hx
  change Starts y at hy
  obtain ⟨t,f⟩ := hx.2.2.2
  obtain ⟨s,g⟩ := hy.2.2.2
  have eq := le_antisymm (ordered hx hy f g e) (ordered hy hx g f e.symm)
  rw [f.value,g.value,← eq] at e
  exact complete.injOn f.pos.le hx.1 hy.1 e

def Covered (K : Set State) : Prop :=
  ∀ p, HH.Path p → ∃ x ∈ K, ∀ k : ℕ, P^[k] x ∈ region (p k)

def locus : Set State :=
  {z | ∃ p : ℤ → ℤ, HH.Path p ∧ ∃ f : ℤ → State,
    (∀ k, f k ∈ region (p k) ∧ ∃ t, First (f k) t ∧ flow J0 (f k,t) = f (k+1)) ∧
    ∃ k, f k = z}

theorem locus_starts : locus ⊆ {x | Starts x} := by
  rintro x ⟨p,hp,f,hf,k,rfl⟩
  obtain ⟨h,t,ht,_⟩ := hf k
  exact starts_of_region (hp.bounds k) h ht

theorem locus_invariant : P '' locus = locus := by
  ext z
  constructor
  · rintro ⟨_,⟨p,hp,f,hf,k,rfl⟩,rfl⟩
    obtain ⟨_,t,ht,e⟩ := hf k
    exact ⟨p,hp,f,hf,k+1,(ht.value.trans e).symm⟩
  · rintro ⟨p,hp,f,hf,k,rfl⟩
    refine ⟨f (k-1),⟨p,hp,f,hf,k-1,rfl⟩,?_⟩
    obtain ⟨_,t,ht,e⟩ := hf (k-1)
    rw [ht.value,e,sub_add_cancel]

theorem covered (live : Realized) : Covered locus := by
  intro p hp
  obtain ⟨f,hf⟩ := live p hp
  refine ⟨f 0,⟨p,hp,f,hf,0,rfl⟩,fun k => ?_⟩
  have it : P^[k] (f 0) = f k := by
    induction k with
    | zero => simp
    | succ k ih =>
      obtain ⟨_,t,ht,e⟩ := hf k
      rw [Function.iterate_succ_apply',ih,ht.value,e,Int.natCast_succ]
  rw [it]
  exact (hf k).1

private theorem detect {p q : ℤ → ℤ} (hp : HH.Path p) (hq : HH.Path q) {k : ℤ}
    (a : x ∈ region (p k)) (b : y ∈ region (q k)) (h : markers p k ≠ markers q k) :
    1/10^6 < dist x y := by
  by_cases j : p k = 7
  · have f : q k ≠ 7 := fun e => h (by simp [markers,j,e])
    rw [j] at a
    rw [dist_comm]
    exact separation (hq.bounds k) f b a
  · have f : q k = 7 := by
      by_contra e
      exact h (by simp [markers,j,e])
    rw [f] at b
    exact separation (hp.bounds k) j a b

theorem net {K : Set State} (h : Covered K) {r : ℝ} (hr : 1 ≤ r)
    (eq : r^26 ≤ r^25 + 1) (n : ℕ) :
    ENNReal.ofReal r ^ n ≤
      (netMaxcard P K {p : State × State | dist p.1 p.2 < (1/10^6)/2} n : ℝ≥0∞) := by
  classical
  obtain ⟨F,good,bound⟩ := words hr eq n
  have coded (w : F) : ∃ x ∈ K, ∀ k : ℕ, P^[k] x ∈ region (HH.decode w.val k) :=
    h _ (good w.val w.property).1.path
  choose y hy hit using coded
  have diff (u v : F) (ne : u ≠ v) :
      ∃ k < n, 1/10^6 < dist (P^[k] (y u)) (P^[k] (y v)) := by
    have a := good u.val u.property
    have b := good v.val v.property
    obtain ⟨k,hk,d⟩ := a.distinguish b (fun eq => ne (Subtype.ext eq))
    refine ⟨k,hk,detect a.1.path b.1.path (hit u k) (hit v k) ?_⟩
    rw [a.1.marked,b.1.marked]
    exact d
  have inj : Function.Injective y := by
    intro u v uv
    by_contra ne
    obtain ⟨k,_,d⟩ := diff u v ne
    rw [uv,dist_self] at d
    norm_num at d
  have large : IsDynNetIn P K {p : State × State | dist p.1 p.2 < (1/10^6)/2} n
      (Finset.univ.image y) := by
    constructor
    · intro z hz
      obtain ⟨u,_,rfl⟩ := Finset.mem_image.mp hz
      exact hy u
    · intro z hz x hx ne
      obtain ⟨u,_,rfl⟩ := Finset.mem_image.mp hz
      obtain ⟨v,_,rfl⟩ := Finset.mem_image.mp hx
      obtain ⟨k,hk,d⟩ := diff u v (fun e => ne (congrArg y e))
      apply disjoint_left.mpr
      intro t ht₁ ht₂
      have a : dist (P^[k] (y u)) (P^[k] t) < (1/10^6)/2 := mem_ball_dynEntourage.mp ht₁ k hk
      have b : dist (P^[k] (y v)) (P^[k] t) < (1/10^6)/2 := mem_ball_dynEntourage.mp ht₂ k hk
      linarith only [a,b,d,dist_triangle_right (P^[k] (y u)) (P^[k] (y v)) (P^[k] t)]
  have cnt := large.card_le_netMaxcard
  rw [Finset.card_image_of_injective _ inj,Finset.card_univ,Fintype.card_coe] at cnt
  have hreal := ENNReal.ofReal_le_ofReal bound
  rw [ENNReal.ofReal_pow (by linarith : 0 ≤ r),ENNReal.ofReal_natCast] at hreal
  exact hreal.trans (by simpa using ENat.toENNReal_mono cnt)

theorem entropy {K : Set State} (h : Covered K) {r : ℝ} (hr : 1 ≤ r)
    (eq : r^26 ≤ r^25 + 1) : (Real.log r : EReal) ≤ coverEntropy P K := by
  have hu : {p : State × State | dist p.1 p.2 < (1/10^6)/2} ∈ 𝓤 State :=
    Metric.dist_mem_uniformity (by norm_num)
  apply le_trans _ (netEntropyEntourage_le_coverEntropy P K hu)
  rw [← ENNReal.log_ofReal_of_pos (by linarith : 0 < r),← expGrowthSup_pow,netEntropyEntourage]
  exact expGrowthSup_monotone (net h hr eq)

def rate : ℝ := 1097561494232327/10^15

theorem entropy_rate {K : Set State} (h : Covered K) :
    0 < (Real.log rate : EReal) ∧ (Real.log rate : EReal) ≤ coverEntropy P K := by
  have gt : 1 < rate := by norm_num [rate]
  exact ⟨by exact_mod_cast Real.log_pos gt,entropy h gt.le (by norm_num [rate])⟩

theorem physical_entropy (live : Realized) :
    P '' locus = locus ∧ InjOn P locus ∧ locus ⊆ {x | Starts x} ∧
    0 < (Real.log rate : EReal) ∧ (Real.log rate : EReal) ≤ coverEntropy P locus :=
  ⟨locus_invariant,injective.mono locus_starts,locus_starts,entropy_rate (covered live)⟩

end HH26
#print axioms HH26.net
#print axioms HH26.entropy
#print axioms HH26.physical_entropy

````

### `formal/Horner.lean`

````lean
<!-- R7 formal/Horner.lean 5073 7ef0c89d0fa06ee2bc82c17cd8070142f2b9eac00c7ca76b8828e4724ccd48df -->
import Journey

/-!
# Certifying a clock bracket and the three arrival gates

The Horner recursion keeps a common positive denominator. It is applied
on singleton subintervals for the two speed-separated voltage tests
and on the whole bracket for the other coordinates.
-/
namespace HHTrial
open Set HHPacked HHHit HHLink

structure Range where
  scale : ℤ
  lo : ℤ
  hi : ℤ

def horner (a b d : ℤ) : P → Range
  | [] => ⟨1,0,0⟩
  | c::cs =>
    let r := horner a b d cs
    let D := d*r.scale
    ⟨D,c*D + r.lo*(if 0 ≤ r.lo then a else b),
       c*D + r.hi*(if 0 ≤ r.hi then b else a)⟩

variable {a b d : ℤ} {t : ℝ}

private theorem bot {x y : ℝ} {l : ℤ} (ha : a ≤ x) (hb : x ≤ b)
    (hn : 0 ≤ x) (hl : l ≤ y) :
    ((l * (if 0 ≤ l then a else b) : ℤ) : ℝ) ≤ y*x := by
  rw [Int.cast_mul]
  apply le_trans _ (mul_le_mul_of_nonneg_right hl hn)
  split
  next h => exact mul_le_mul_of_nonneg_left ha (by exact_mod_cast h)
  next h => exact mul_le_mul_of_nonpos_left hb (Int.cast_nonpos.mpr (le_of_not_ge h))

private theorem top {x y : ℝ} {u : ℤ} (ha : a ≤ x) (hb : x ≤ b)
    (hn : 0 ≤ x) (hu : y ≤ u) :
    y*x ≤ ((u * (if 0 ≤ u then b else a) : ℤ) : ℝ) := by
  rw [Int.cast_mul]
  apply le_trans (mul_le_mul_of_nonneg_right hu hn)
  split
  next h => exact mul_le_mul_of_nonneg_left hb (by exact_mod_cast h)
  next h => exact mul_le_mul_of_nonpos_left ha (Int.cast_nonpos.mpr (le_of_not_ge h))

theorem horner_sound (u : P) (ha : 0 ≤ a) (hd : 0 < d)
    (l : (a:ℝ) ≤ t*d) (r : t*d ≤ b) :
    let z := horner a b d u
    (0:ℝ) < z.scale ∧ z.lo ≤ curve t u * z.scale ∧ curve t u * z.scale ≤ z.hi := by
  have nn : 0 ≤ t*d := (show (0:ℝ) ≤ a by exact_mod_cast ha).trans l
  induction u with
  | nil => norm_num [horner,curve]
  | cons y ys ih =>
    have low := bot l r nn ih.2.1
    have high := top l r nn ih.2.2
    simp only [horner,curve,Int.cast_add,Int.cast_mul]
    have dp : (0:ℝ) < d := Int.cast_pos.mpr hd
    refine ⟨mul_pos dp ih.1,?_,?_⟩
    · convert add_le_add_right low ((y:ℝ)*((d:ℝ) * (horner a b d ys).scale)) using 1 <;>
        push_cast <;> ring
    · convert add_le_add_right high ((y:ℝ)*((d:ℝ) * (horner a b d ys).scale)) using 1 <;>
        push_cast <;> ring

def tube (a b d : ℤ) (u : P) (e : ℤ) : Range :=
  let z := horner a b d u
  ⟨S*z.scale,z.lo-e*z.scale,z.hi+e*z.scale⟩

theorem tube_sound {u : P} {x : ℝ} {e : ℤ}
    (ha : 0 ≤ a) (hd : 0 < d) (l : (a:ℝ) ≤ t*16*d) (r : t*16*d ≤ b)
    (err : |x - atP u t| < (e:ℝ)/S) :
    let z := tube a b d u e
    (0:ℝ) < z.scale ∧ z.lo < x*z.scale ∧ x*z.scale < z.hi := by
  obtain ⟨scale,low,high⟩ := horner_sound u ha hd l r
  unfold atP at err
  obtain ⟨le,ge⟩ := scaled err
  simp only [tube,Int.cast_mul,Int.cast_add,Int.cast_sub]
  refine ⟨mul_pos pos scale,?_,?_⟩
  · linarith only [low,mul_lt_mul_of_pos_right le scale]
  · linarith only [high,mul_lt_mul_of_pos_right ge scale]

def bracket (p : Packet) (a b d : ℤ) : Bool :=
  let l := tube a a d p.y.u p.b.u
  let r := tube b b d p.y.u p.b.u
  decide (0 ≤ a ∧ a < b ∧ b ≤ d ∧ 2*l.hi < 9*l.scale ∧ 9*r.scale < 2*r.lo)

def near (p : Packet) (j a b d : ℤ) (k : Fin 4) (m : ℤ) : Bool :=
  let z := tube a b d (p.y.get k) (p.b.get k)
  let c := launchCoord j k
  decide ((10^21*c - m*HH26.S)*z.scale ≤ 10^21*z.lo*HH26.S ∧
    10^21*z.hi*HH26.S ≤ (10^21*c + m*HH26.S)*z.scale)

def arrivalOK (p : Packet) (j a b d m g z : ℤ) : Bool :=
  bracket p a b d && near p j a b d 1 m && near p j a b d 2 g && near p j a b d 3 z

noncomputable section
def offset (a d : ℤ) : ℝ := (a:ℝ) / (16*d)
variable {p : Packet} {i j : ℤ} {n : ℕ}

theorem near_sound {k : Fin 4} {m : ℤ} {x : ℝ}
    (ok : near p j a b d k m = true)
    (ha : 0 ≤ a) (hd : 0 < d) (l : (a:ℝ) ≤ t*16*d) (r : t*16*d ≤ b)
    (err : |x - atP (p.y.get k) t| < (p.b.get k:ℝ)/S) :
    |x - pack (HH26.center j) k| < (m:ℝ)/10^21 := by
  let z := tube a b d (p.y.get k) (p.b.get k)
  obtain ⟨sp,lo,hi⟩ := tube_sound ha hd l r err
  let c := launchCoord j k
  unfold near at ok
  have lc : (10^21*(c:ℝ) - m*HH26.S)*z.scale ≤ 10^21*(z.lo:ℝ)*HH26.S := by
    exact_mod_cast (of_decide_eq_true ok).1
  have hc : 10^21*(z.hi:ℝ)*HH26.S ≤ (10^21*(c:ℝ) + m*HH26.S)*z.scale := by
    exact_mod_cast (of_decide_eq_true ok).2
  have ss : (0:ℝ) < HH26.S := by norm_num [HH26.S]
  have pp : (0:ℝ) < (z.scale:ℝ) := sp
  have mul : (0:ℝ) < 10^21*(HH26.S:ℝ) := by positivity
  rw [launchCoord_eq,abs_lt]
  change -(m/10^21:ℝ) < x - c/(HH26.S:ℝ) ∧ x - c/(HH26.S:ℝ) < m/10^21
  have ab : z.lo < x*(z.scale:ℝ) := lo
  have ac : x*(z.scale:ℝ) < z.hi := hi
  constructor
  · field_simp
    apply (mul_lt_mul_iff_left₀ pp).mp
    linarith only [lc,mul_lt_mul_of_pos_left ab mul]
  · field_simp
    apply (mul_lt_mul_iff_left₀ pp).mp
    linarith only [hc,mul_lt_mul_of_pos_left ac mul]

end
end HHTrial
#print axioms HHTrial.horner_sound
#print axioms HHTrial.near_sound

````

### `formal/InitExp.lean`

````lean
<!-- R7 formal/InitExp.lean 2312 99047ead739ce58b22b596d25ddaa7490c9a634f01410ee311071b5fc0bf3827 -->
import FirstExp

/-!
# Dyadic high-precision exponential checks for the 26-cycle candidate

Divide the input by four, use the signed Taylor estimate of order 48,
then raise both verified positive endpoints to the fourth power.
All arithmetic of the test is integer.
-/
namespace HHTrial
open Real HHPacked.First.InitialExp

def S : ℤ := 2^220

def Check (a b y : ℤ) : Prop :=
  0 < b ∧ |a| ≤ b ∧ 0 ≤ lo a b ∧
  (y*10^58 - S) * (den b 48)^4 ≤ (lo a b)^4 * (S*10^58) ∧
  (hi a b)^4 * (S*10^58) ≤ (y*10^58 + S) * (den b 48)^4

instance (a b y : ℤ) : Decidable (Check a b y) := by unfold Check; infer_instance

theorem close (a b y : ℤ) (c : Check a b y) :
    |(y:ℝ) / S - exp (4*((a:ℝ)/b))| ≤ 1/10^58 := by
  obtain ⟨hb, ha, hlo, lc, uc⟩ := c
  have bp : (0:ℝ) < b := by exact_mod_cast hb
  have dp : (0:ℝ) < den b 48 := by unfold den; positivity
  have sp : (0:ℝ) < S := by norm_num [S]
  have lp : (0:ℝ) ≤ lo a b := by exact_mod_cast hlo
  have h := bounds a b hb ha
  have l := pow_le_pow_left₀ (div_nonneg lp dp.le) h.1 4
  have r := pow_le_pow_left₀ (exp_pos _).le h.2 4
  rw [div_pow] at l r
  have cl : ((y:ℝ)*10^58 - S) / ((S:ℝ)*10^58) ≤ (lo a b : ℝ)^4 / (den b 48 : ℝ)^4 := by
    apply (div_le_div_iff₀ (by positivity) (by positivity)).mpr
    exact_mod_cast lc
  have cu : (hi a b : ℝ)^4 / (den b 48 : ℝ)^4 ≤ ((y:ℝ)*10^58 + S) / ((S:ℝ)*10^58) := by
    apply (div_le_div_iff₀ (by positivity) (by positivity)).mpr
    exact_mod_cast uc
  have hl : (y:ℝ)/S - 1/10^58 ≤ exp ((a:ℝ)/b)^4 :=
    le_trans (by field_simp; exact le_rfl) (cl.trans l)
  have hu : exp ((a:ℝ)/b)^4 ≤ (y:ℝ)/S + 1/10^58 :=
    le_trans (r.trans cu) (by field_simp; exact le_rfl)
  rw [show (4:ℝ) = ((4:ℕ):ℝ) from by norm_num, Real.exp_nat_mul]
  exact abs_le.mpr ⟨by linarith only [hu], by linarith only [hl]⟩


def initOK (x d p : ℤ) : Bool := decide (Check x (4*(d*S)) p)

theorem init_sound {x d p : ℤ} (h : initOK x d p = true) :
    |(p:ℝ) / S - Real.exp ((x:ℝ) / ((d:ℝ)*S))| ≤ 1/10^58 := by
  have hc := close _ _ _ (of_decide_eq_true h : Check x (4*(d*S)) p)
  push_cast at hc
  rw [show (4:ℝ) * (x / (4 * (d * (S : ℝ)))) = x / (d * (S : ℝ)) by ring] at hc
  exact hc

end HHTrial
#print axioms HHTrial.init_sound

````

### `formal/Interior.lean`

````lean
<!-- R7 formal/Interior.lean 1342 9bd8d81339bf83ee9e683a0f604399c6707e54a936fadd7d6a23b97f35165831 -->
import TiltChart

/-! # A small coordinate neighborhood inside each affine box -/
noncomputable section
namespace HH26
open HHHit HHSection

private theorem small_row {a b c : ℝ} (e : (|a|+|b|+|c|)*(1/10^15) < |determinant|)
    {f g h : ℝ} (x : |f| < 1/10^15) (y : |g| < 1/10^15) (z : |h| < 1/10^15) :
    (f*a + g*b + h*c)/determinant ∈ U := by
  apply abs_le.mp
  rw [abs_div,div_le_one (abs_pos.mpr nonzero)]
  apply le_trans (abs_add_le _ _)
  apply le_trans (add_le_add (abs_add_le _ _) le_rfl)
  rw [abs_mul,abs_mul,abs_mul]
  calc
    _ ≤ (1/10^15)*|a| + (1/10^15)*|b| + (1/10^15)*|c| :=
      add_le_add (add_le_add (mul_le_mul_of_nonneg_right x.le (abs_nonneg _))
        (mul_le_mul_of_nonneg_right y.le (abs_nonneg _)))
        (mul_le_mul_of_nonneg_right z.le (abs_nonneg _))
    _ = (|a|+|b|+|c|)*(1/10^15) := by ring
    _ ≤ _ := e.le

set_option maxHeartbeats 2200000 in
theorem interior (j : ℤ) (x : State) (v : x.1 = 9/2)
    (m : |x.2.1 - (center j).2.1| < 1/10^15)
    (n : |x.2.2.1 - (center j).2.2.1| < 1/10^15)
    (h : |x.2.2.2 - (center j).2.2.2| < 1/10^15) : x ∈ region j := by
  refine ⟨inv j x, ⟨small_row ?_ m n h, small_row ?_ m n h, small_row ?_ m n h⟩, point_inv j v⟩ <;>
    norm_num [determinant,cross,dot,M,N,H,row,val,S,B,abs_of_pos,abs_of_neg]

end HH26

#print axioms HH26.interior

````

### `formal/Journey.lean`

````lean
<!-- R7 formal/Journey.lean 8901 75807ed4ceeb9dc09e3147305f227a53b124afa2099c7c408b1b5c466124cf9c -->
import StepSigns
import Interior
import Slab

/-!
# Chaining true trajectories from sections around the graph centers

The analytic estimate Accurate p is the input at one step. All checks
here only read the state polynomials and radii. The list can be cut
at any step because Run carries the incoming error bound and all
earlier crossing information.
-/
namespace HHTrial
open Set HHHit HHLink

def launchCoord (i : ℤ) : Fin 4 → ℤ :=
  let k := HH26.trial i.toNat
  ![9*HH26.S/2,HH26.grid k.m,HH26.grid k.n,HH26.grid k.h]

def seed (i : ℤ) (p : Packet) : Bool :=
  decide (∀ j : Fin 4, launchCoord i j * S = (p.y.get j).headD 0 * HH26.S ∧
    0 < p.a.get j)

def link (p q : Packet) : Bool :=
  sides p && decide (2*axis q ≠ 9*S ∧ ∀ j : Fin 4,
    (p.y.get j).sum = (q.y.get j).headD 0 ∧ p.b.get j ≤ q.a.get j)

noncomputable section
def traj (x : State) (t : ℝ) := flow HH26.J0 (x,t)
def v (x : State) (t : ℝ) := (traj x t).1 - 9/2
def w (x : State) (t : ℝ) := (field HH26.J0 (traj x t)).1
def time (n : ℕ) : ℝ := n/16

variable {i : ℤ} {x : State} {n : ℕ} {p : Packet}

structure Motion (x : State) (n : ℕ) (p : Packet) : Prop where
  safe : Safe x
  prior : Chain (v x) (w x) (time n)
  anchor : 2*axis p = 9*S → v x (time n) = 0
  err : ∀ j, |pack (traj x (time n)) j - p.ref 0 j| < p.a.real j

theorem launchCoord_eq (i : ℤ) (j : Fin 4) :
    pack (HH26.center i) j = (launchCoord i j : ℝ) / HH26.S := by
  fin_cases j
  · norm_num [pack,HH26.center,launchCoord,HH26.S]
  · rfl
  · rfl
  · rfl

def Patch (i : ℤ) (x : State) : Prop :=
  x.1 = 9/2 ∧ dist x (HH26.center i) < 1/(S:ℝ)

theorem Patch.near (h : Patch i x) (j : Fin 4) :
    |pack x j - pack (HH26.center i) j| < 1/(S:ℝ) := by
  have d := h.2
  simp only [Prod.dist_eq,Real.dist_eq,max_lt_iff] at d
  fin_cases j
  · exact d.1
  · exact d.2.1
  · exact d.2.2.1
  · exact d.2.2.2

theorem Patch.mem (h : Patch i x) : x ∈ HH26.region i := by
  have e : 1/(S:ℝ) ≤ 1/10^15 := by norm_num [S]
  exact HH26.interior i x h.1 ((h.near 1).trans_le e)
    ((h.near 2).trans_le e) ((h.near 3).trans_le e)

theorem Patch.center (i : ℤ) : Patch i (HH26.center i) := by
  exact ⟨rfl,by rw [dist_self]; exact one_div_pos.mpr pos⟩

/-- All launches in a relative open ball about the center share this data. -/
def Run (i : ℤ) (n : ℕ) (p : Packet) : Prop :=
  ∀ x, Patch i x → Motion x n p

theorem start (i : ℤ) (hi : HH26.Valid i) (p : Packet) (ok : seed i p = true) :
    Run i 0 p := by
  intro x hx
  have launch := HH26.launch hi hx.mem
  have t0 : time 0 = 0 := by norm_num [time]
  have e : traj x (time 0) = x := by rw [t0,traj,HH26.complete.start]
  refine ⟨launch.1,by rw [t0]; exact .start,fun _ => ?_,?_⟩
  · rw [v,e,hx.1,sub_self]
  · intro j
    unfold seed at ok
    obtain ⟨a,b⟩ := of_decide_eq_true ok j
    have eq : (launchCoord i j : ℝ) / HH26.S = ((p.y.get j).headD 0 : ℝ) / S := by
      apply (div_eq_div_iff (by norm_num [HH26.S]) pos.ne').mpr
      exact_mod_cast a
    rw [e,Packet.ref,zero,← eq,← launchCoord_eq]
    exact (hx.near j).trans_le (div_le_div_of_nonneg_right
      (show (1:ℝ) ≤ p.a.get j by exact_mod_cast (show 1 ≤ p.a.get j by omega)) pos.le)

theorem time_next (n : ℕ) : time (n+1) = time n + 1/16 := by
  simp only [time,Nat.cast_add,Nat.cast_one,add_div]

theorem time_pos (n : ℕ) : 0 ≤ time n := by unfold time; positivity
theorem time_lt (n : ℕ) : time n < time (n+1) := by
  rw [time_next]
  exact lt_add_of_pos_right _ (by norm_num)

theorem dv (safe : Safe x) {u : ℝ} (hu : 0 ≤ u) :
    HasDerivAt (v x) (w x u) u := by
  have der : HasDerivAt (fun s => (traj x s).1) (w x u) u := by
    exact components (HH26.complete.solves _ safe u hu) 0
  exact der.sub_const (9/2)

def Along (x : State) (n : ℕ) (p : Packet) :=
  ∀ s ∈ Icc (0:ℝ) (1/16),
   (∀ j, |pack (traj x (time n+s)) j - p.ref s j| < p.b.real j) ∧
   |w x (time n+s) - dP p.y.u s| ≤ 1/8

theorem along (h : Motion x n p) (acc : Accurate p) : Along x n p := by
  have der (s : ℝ) (hs : s ∈ Icc 0 (1/16)) (j : Fin 4) :
      HasDerivAt (fun r => pack (traj x (time n+r)) j)
        (HHField.field HH26.J0 (pack (traj x (time n+s))) j) s := by
    rw [← field_eq]
    have a := components (HH26.complete.solves _ h.safe _
      (add_nonneg (time_pos n) hs.1)) j
    simpa only [traj,mul_one,Function.comp_def] using a.comp s ((hasDerivAt_id' s).const_add (time n))
  intro s hs
  have b := acc (fun r => pack (traj x (time n+r))) (by rw [add_zero]; exact h.err) der s hs
  rw [← field_eq] at b
  exact b

theorem localTime {t : ℝ} (ht : t ∈ Icc (time n) (time (n+1))) :
    t-time n ∈ Icc (0:ℝ) (1/16) := by
  rw [time_next] at ht
  exact ⟨sub_nonneg.mpr ht.1,by linarith [ht.2]⟩

theorem Along.vol (a : Along x n p) {t : ℝ} (ht : t ∈ Icc (time n) (time (n+1))) :
    |(traj x t).1 - atP p.y.u (t-time n)| < (p.b.u:ℝ)/S := by
  have k := (a _ (localTime ht)).1 0
  rw [add_sub_cancel] at k
  exact k

theorem Along.speed (a : Along x n p) {t : ℝ} (ht : t ∈ Icc (time n) (time (n+1))) :
    |w x t - dP p.y.u (t-time n)| ≤ 1/8 := by
  have k := (a _ (localTime ht)).2
  rw [add_sub_cancel] at k
  exact k

theorem Along.rise (a : Along x n p) (r : rising p) :
    ∀ t ∈ Icc (time n) (time (n+1)), 1 ≤ w x t :=
  fun _ ht => up r (localTime ht) (a.speed ht)

theorem Along.initial (a : Along x n p) :
    |(traj x (time n)).1 - atP p.y.u 0| < (p.b.u:ℝ)/S := by
  have k := (a 0 ⟨le_rfl,by norm_num⟩).1 0
  rw [add_zero] at k
  exact k

theorem Along.final (a : Along x n p) :
    |(traj x (time (n+1))).1 - atP p.y.u (1/16)| < (p.b.u:ℝ)/S := by
  rw [time_next]
  exact (a _ ⟨by norm_num,le_rfl⟩).1 0

theorem piece (h : Motion x n p) (a : Along x n p) (ok : sides p = true) :
    Piece (v x) (w x) (time n) (time (n+1)) := by
  unfold sides at ok
  rcases of_decide_eq_true ok with ah | bh | dh | ⟨rise,edge⟩
  · left
    exact fun _ ht => above ah.le (span (localTime ht) (a.vol ht)).1
  · right; left
    exact fun _ ht => below bh (span (localTime ht) (a.vol ht)).2
  · right; right; left
    exact fun _ ht => down dh (localTime ht) (a.speed ht)
  · right; right; right
    refine ⟨1,by norm_num,a.rise rise,?_⟩
    rcases edge with e|e|e
    · exact Or.inl (h.anchor e).ge
    · exact Or.inl (above e (early a.initial).1).le
    · exact Or.inr (below e (late a.final).2)

theorem Motion.advance (h : Motion x n p) (acc : Accurate p) (q : Packet) (ok : link p q = true) :
    Motion x (n+1) q := by
  simp only [link,Bool.and_eq_true,decide_eq_true_eq] at ok
  have a := along h acc
  refine ⟨h.safe,.step h.prior (time_lt n).le (piece h a ok.1),
    fun e => (ok.2.1 e).elim,?_⟩
  intro j
  obtain ⟨glue,le⟩ := ok.2.2 j
  have k := (a _ ⟨by norm_num,le_rfl⟩).1 j
  rw [Packet.ref,finishP,glue,← zero,← time_next] at k
  exact k.trans_le (div_le_div_of_nonneg_right (Int.cast_le.mpr le) pos.le)

theorem Motion.finish (h : Motion x n p) (acc : Accurate p) (ok : last p = true) :
    ∃ r ∈ Ioo ((n:ℝ)/16) (((n:ℝ)+1)/16), HH26.First x r := by
  have a := along h acc
  unfold last at ok
  obtain ⟨rise,below0,above1⟩ := of_decide_eq_true ok
  have l : v x (time n) < 0 := below below0 (early a.initial).2
  have r : 0 < v x (time (n+1)) := above above1.le (late a.final).1
  have d := fun t (ht : t ∈ Icc (time n) (time (n+1))) => dv h.safe ((time_pos n).trans ht.1)
  have up := a.rise rise
  have strict := strictly_up d (by norm_num : (0:ℝ) < 1) up
  have cont : ContinuousOn (v x) (Icc (time n) (time (n+1))) :=
    fun t ht => (d t ht).continuousAt.continuousWithinAt
  obtain ⟨s,hs,z⟩ := intermediate_value_Icc (time_lt n).le cont
    (show (0:ℝ) ∈ Icc (v x (time n)) (v x (time (n+1))) from ⟨l.le,r.le⟩)
  change v x s = 0 at z
  have lo := hs.1.lt_of_ne (fun e => l.ne (e.symm ▸ z))
  have hi := hs.2.lt_of_ne (fun e => r.ne' ((congrArg (v x) e).symm.trans z))
  refine ⟨s,⟨lo,?_⟩,(time_pos n).trans_lt lo,sub_eq_zero.mp z,
    lt_of_lt_of_le (by norm_num : (0:ℝ) < 1) (up s hs),?_⟩
  · simpa only [time,Nat.cast_add,Nat.cast_one] using hi
  · intro t ht ts zero
    have zt : v x t = 0 := sub_eq_zero.mpr zero
    rcases le_or_gt t (time n) with below | after
    · exact h.prior.down (fun _ ht => dv h.safe ht.1) ⟨ht,below⟩ zt
    · exact (ts.ne (strict.injOn ⟨after.le,ts.le.trans hs.2⟩ hs (zt.trans z.symm))).elim

theorem advance (h : Run i n p) (acc : Accurate p) (q : Packet) (ok : link p q = true) :
    Run i (n+1) q := fun x hx => (h x hx).advance acc q ok

theorem finish (h : Run i n p) (acc : Accurate p) (ok : last p = true) :
    ∃ r ∈ Ioo ((n:ℝ)/16) (((n:ℝ)+1)/16), HH26.First (HH26.center i) r :=
  (h _ (Patch.center i)).finish acc ok

end
end HHTrial
#print axioms HHTrial.start
#print axioms HHTrial.advance
#print axioms HHTrial.finish

````

### `formal/Land9.lean`

````lean
<!-- R7 formal/Land9.lean 2248 10f97ac6c8a56ee921f6d6b92723089019ef4104e00af4a035376e064ff83d72 -->
import Arrival
import Interior

/-! # The last slab of the flight from the center of vertex nine -/
namespace HHTrial
open Set

/-- The normalized phase variables correspond to the two time endpoints below. -/
def landing (p : Packet) : Bool :=
  last p && arrivalOK p 10 67893015738835557552 67893015738835557968 (10^20) 5 2 2

private theorem close_nine {r : ℝ}
    (hr : r ∈ Ioo (1597993313483677222347/10^20 : ℝ) (1597993313483677222373/10^20)) :
    |r - HH26.T 9| < 3/10^19 := by
  rw [abs_lt]
  change -((3:ℝ)/10^19) < r - HH26.val (HH26.grid 15979933134836772223501442) ∧
    r - HH26.val (HH26.grid 15979933134836772223501442) < 3/10^19
  norm_num [HH26.val, HH26.grid, HH26.S]
  constructor <;> linarith only [hr.1,hr.2]

/-- A precise, simultaneous bound on the first upward return time and its landing.
The gate tolerances are given in units of 10⁻²¹. -/
theorem uniform_nine {p : Packet} (h : Run 9 255 p) (acc : Accurate p) (ok : landing p = true) :
    ∀ x, Patch 9 x → ∃ r ∈ Ioo (1597993313483677222347/10^20 : ℝ) (1597993313483677222373/10^20),
      HH26.First x r ∧ HH26.P x ∈ HH26.region 10 ∧
      gateError (HH26.P x) (HH26.center 10) 5 2 2 ∧ |r - HH26.T 9| < 3/10^19 := by
  intro x hx
  simp only [landing,Bool.and_eq_true] at ok
  obtain ⟨r,hr,f,g⟩ := enter (h x hx) acc ok.1 10 67893015738835557552 67893015738835557968 (10^20) 5 2 2 ok.2
  have interval : r ∈ Ioo (1597993313483677222347/10^20 : ℝ) (1597993313483677222373/10^20) := by
    norm_num [time,offset] at hr ⊢
    exact hr
  rw [f.value]
  refine ⟨r,interval,f,?_,g,close_nine interval⟩
  exact HH26.interior 10 (traj x r) f.hit (g.1.trans_le (by norm_num))
    (g.2.1.trans_le (by norm_num)) (g.2.2.trans_le (by norm_num))

theorem return_nine {p : Packet} (h : Run 9 255 p) (acc : Accurate p) (ok : landing p = true) :
    ∃ r ∈ Ioo (1597993313483677222347/10^20 : ℝ) (1597993313483677222373/10^20),
      HH26.First (HH26.center 9) r ∧ HH26.P (HH26.center 9) ∈ HH26.region 10 ∧
      gateError (HH26.P (HH26.center 9)) (HH26.center 10) 5 2 2 ∧ |r - HH26.T 9| < 3/10^19 :=
  uniform_nine h acc ok _ (Patch.center 9)

end HHTrial
#print axioms HHTrial.uniform_nine
#print axioms HHTrial.return_nine

````

### `formal/MarkerGrowth.lean`

````lean
<!-- R7 formal/MarkerGrowth.lean 3861 39ed4f2528f0a10eb44bfef3c19362177322af65514d5d9c75ddf8a9956ad5b5 -->
import Marker
import Entropy

/-!
# Counting all finite words with separated markers

Starting with any valid length-n prefix, one can append a zero. Starting
with a prefix of length max(n-25,0), one can append enough zeros, then one.
These disjoint constructions give a growth rate up to the positive root of
r^26 = r^25 + 1. This uses all admissible positions of the marker.
-/
namespace HH26
open HH

def Word (n : ℕ) (w : ℤ → Bool) : Prop :=
  Spaced w ∧ ∀ t, w t = true → 0 ≤ t ∧ t < (n:ℤ)

def mark (n : ℕ) (w : ℤ → Bool) : ℤ → Bool :=
  fun t => if t = (n:ℤ) then true else w t

variable {u v : ℤ → Bool} {n : ℕ}

theorem Word.distinguish (a : Word n u) (b : Word n v) (h : u ≠ v) :
    ∃ k : ℕ, k < n ∧ u k ≠ v k := by
  obtain ⟨t, ht⟩ := Function.ne_iff.mp h
  have g : 0 ≤ t ∧ t < (n:ℤ) := by
    rcases Bool.eq_false_or_eq_true (u t) with e|e
    · exact a.2 t e
    · exact b.2 t (by rw [e] at ht;exact Bool.eq_true_of_not_eq_false (Ne.symm ht))
  exact ⟨t.toNat, by omega, by rwa [Int.toNat_of_nonneg g.1]⟩

theorem Word.append (a : Word n u) : Word (n+1) u :=
  ⟨a.1, fun t ht => ⟨(a.2 t ht).1,by have := (a.2 t ht).2;omega⟩⟩

theorem Word.insert (a : Word (n-25) u) : Word (n+1) (mark n u) := by
  constructor
  · intro i j h hi hj
    unfold mark at hi hj
    split at hi <;> split at hj
    · omega
    · have := a.2 j hj
      omega
    · have := a.2 i hi
      omega
    · exact a.1 i j h hi hj
  · intro i hi
    unfold mark at hi
    split at hi
    · omega
    · have := a.2 i hi
      omega

theorem Word.absent (a : Word n u) (k : ℕ) (hk : n ≤ k) : u k = false := by
  rcases Bool.eq_false_or_eq_true (u k) with r|r
  · have := a.2 k r
    omega
  · exact r

theorem Word.inj (a : Word (n-25) u) (b : Word (n-25) v) (h : mark n u = mark n v) :
    u = v := by
  funext t
  by_cases e : t = (n:ℤ)
  · rw [e,a.absent n (by omega),b.absent n (by omega)]
  · simpa only [mark,if_neg e] using congrFun h t

private theorem recurrence {r : ℝ} (hr : 1 ≤ r) (eq : r^26 ≤ r^25 + 1) (n : ℕ) :
    r^(n+1) ≤ r^n + r^(n-25) := by
  have nonneg : 0 ≤ r := by linarith
  rcases le_total 25 n with le|le
  · have m := mul_le_mul_of_nonneg_left eq (pow_nonneg nonneg (n-25))
    rw [mul_add,mul_one,← pow_add,← pow_add,show n-25+26 = n+1 by omega,
      show n-25+25 = n by omega] at m
    exact m
  · have mul := mul_le_mul_of_nonneg_right (pow_le_pow_right₀ hr le) (sub_nonneg.mpr hr)
    rw [Nat.sub_eq_zero_of_le le,pow_zero,pow_succ]
    linarith only [mul,eq]

theorem words {r : ℝ} (hr : 1 ≤ r) (eq : r^26 ≤ r^25 + 1) (n : ℕ) :
    ∃ f : Finset (ℤ → Bool), (∀ w ∈ f, Word n w) ∧ r^n ≤ (f.card:ℝ) := by
  classical
  induction n using Nat.strong_induction_on with
  | h n ih =>
    cases n with
    | zero =>
      refine ⟨{fun _ => false},?_,by simp⟩
      intro w hw
      rw [Finset.mem_singleton] at hw
      subst w
      simp [Word,Spaced]
    | succ n =>
      obtain ⟨f,hf,a⟩ := ih n (by omega)
      obtain ⟨g,hg,b⟩ := ih (n-25) (by omega)
      have dis : Disjoint f (g.image (mark n)) := by
        refine Finset.disjoint_left.mpr ?_
        intro w wf wg
        obtain ⟨v,_,rfl⟩ := Finset.mem_image.mp wg
        simpa [mark] using (hf _ wf).absent n le_rfl
      have card : (g.image (mark n)).card = g.card :=
        Finset.card_image_of_injOn fun u hu v hv => (hg u hu).inj (hg v hv)
      refine ⟨f ∪ g.image (mark n),?_,?_⟩
      · intro w hw
        rcases Finset.mem_union.mp hw with h|h
        · exact (hf w h).append
        · obtain ⟨v,hv,rfl⟩ := Finset.mem_image.mp h
          exact (hg v hv).insert
      · rw [Finset.card_union_of_disjoint dis,card,Nat.cast_add]
        exact (recurrence hr eq n).trans (add_le_add a b)

end HH26
#print axioms HH26.words

````

### `formal/Near26.lean`

````lean
<!-- R7 formal/Near26.lean 5351 7a2b4301c36c8fbc27c58ac55d477db549affec2bd4df2b386d5243bee23f259 -->
import GraphEntropy

/-! # Persistence on the physical section as both current and launch vary -/
noncomputable section
namespace HH26
open Set Filter Topology HHHit

/-- The same first-return condition, allowing the current to vary. -/
structure FirstAt (J : ℝ) (x : State) (t : ℝ) : Prop where
  pos : 0 < t
  hit : (flow J (x,t)).1 = 9/2
  up : 0 < (field J (flow J (x,t))).1
  earlier : ∀ s, 0 < s → s < t → (flow J (x,s)).1 = 9/2 →
    (field J (flow J (x,s))).1 < 0

theorem FirstAt.fixed {x : State} {t : ℝ} (f : FirstAt J0 x t) : HH26.First x t :=
  ⟨f.pos,f.hit,f.up,f.earlier⟩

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
theorem persist {x : State} {t : ℝ} (hp : Starts x) (f : HH26.First x t)
    {R : Aug → ℝ → Prop} (op : ∀ᶠ z : Aug × ℝ in 𝓝 ((J0,x),t), R z.1 z.2) :
    ∀ᶠ q : Aug in 𝓝 (J0,x), Wide q.1 → Safe q.2 → q.2.1 = 9/2 →
      ∃ s, FirstAt q.1 q.2 s ∧ R q s := by
  let p : Aug := (J0,x)
  let m := speed p t / 2
  have up : 0 < speed p t := f.up
  have hm : 0 < m := half_pos up
  have up0 : 0 < speed p 0 := by
    change 0 < (field J0 (flow J0 (x,0))).1
    rw [complete.start]
    exact hp.2.2.1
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

end HH26
#print axioms HH26.persist


````

### `formal/Near9.lean`

````lean
<!-- R7 formal/Near9.lean 3084 923891ac6c21250a28d5c99473d7897c6f6b6fa1f9edfa1d835a246dfb45ff88 -->
import Near26
import Land9

/-!
# A joint neighborhood of the ninth flight

The strict estimates extend to a uniform current neighborhood for a
closed relative ball of launches. The launch radius is explicit. The
current radius is existential.
-/
noncomputable section
namespace HHTrial
open Set Filter Topology HHHit HH26

def closedNine : Set State := Metric.closedBall (center 9) (1/2^221) ∩ {x | x.1 = 9/2}

theorem closedNine_compact : IsCompact closedNine :=
  (isCompact_closedBall _ _).inter_right (isClosed_eq continuous_fst continuous_const)

theorem closedNine_patch : closedNine ⊆ {x | Patch 9 x} :=
  fun _ hx => ⟨hx.2,(Metric.mem_closedBall.mp hx.1).trans_lt (by norm_num [HHTrial.S])⟩

/-- A common strict time and gate target. -/
def ninthTarget (y : State) (r : ℝ) : Prop :=
  r ∈ Ioo (1597993313483677222347/10^20 : ℝ) (1597993313483677222373/10^20) ∧
    gateError y (center 10) 5 2 2 ∧ |r - T 9| < 3/10^19

private theorem target_open : IsOpen {z : State × ℝ | ninthTarget z.1 z.2} := by
  simp only [ninthTarget,gateError,mem_Ioo]
  repeat' first | apply IsOpen.and | apply isOpen_lt | fun_prop

def NearNine : Prop :=
  ∃ δ : ℝ, 0 < δ ∧ δ ≤ 1/1000 ∧ ∀ J, |J - J0| < δ → ∀ x ∈ closedNine,
    0 < (field J x).1 ∧ ∃ r, FirstAt J x r ∧ flow J (x,r) ∈ region 10 ∧
    ninthTarget (flow J (x,r)) r

theorem near_nine {p : Packet} (h : Run 9 255 p) (acc : Accurate p) (ok : landing p = true) :
    NearNine := by
  have ev : ∀ᶠ J in 𝓝 J0, ∀ x ∈ closedNine, Wide J → Safe x → x.1 = 9/2 →
      ∃ r, FirstAt J x r ∧ ninthTarget (flow J (x,r)) r := by
    apply closedNine_compact.eventually_forall_of_forall_eventually
    intro x hx
    have patch : Patch 9 x := closedNine_patch hx
    obtain ⟨t,ht,f,_,g,a⟩ := uniform_nine h acc ok x patch
    rw [f.value] at g
    have start := starts_of_region (by unfold Valid; omega : Valid 9) patch.mem f
    have inside : (family ((J0,x),t),t) ∈ {z : State × ℝ | ninthTarget z.1 z.2} :=
      ⟨ht,g,a⟩
    apply HH26.persist start f (R := fun q s => ninthTarget (family (q,s)) s)
    exact ((family_cont.prodMk continuous_snd).continuousAt (x := ((J0,x),t))).eventually
      (target_open.mem_nhds inside)
  obtain ⟨d,hd,good⟩ := Metric.eventually_nhds_iff.mp ev
  refine ⟨min d (1/1000),lt_min hd (by norm_num),min_le_right _ _,?_⟩
  intro J hj x hx
  have w : Wide J := (lt_min_iff.mp hj).2.le
  have patch : Patch 9 x := closedNine_patch hx
  obtain ⟨safe,v,a,_⟩ := launch (by unfold Valid; omega : Valid 9) patch.mem
  have up : 0 < (field J x).1 := by
    have e : (field J x).1 = (field J0 x).1 + (J-J0) := by simp only [field,drive]; ring
    linarith only [e,a,(abs_lt.mp (lt_min_iff.mp hj).2).1]
  obtain ⟨r,f,g⟩ := good (y := J) (by rw [Real.dist_eq];exact (lt_min_iff.mp hj).1) x hx w safe v
  refine ⟨up,r,f,?_,g⟩
  obtain ⟨m,n,b⟩ := g.2.1
  exact HH26.interior 10 _ f.hit (m.trans_le (by norm_num))
    (n.trans_le (by norm_num)) (b.trans_le (by norm_num))

end HHTrial
#print axioms HHTrial.near_nine


````

### `formal/Negative7.lean`

````lean
<!-- R7 formal/Negative7.lean 820 2ce64fb90e718141fba8a45d728f5c975ac8a7c729232771cd339b64d8553dda -->
import Set9A
import Set9E
import Journey
import Audit
import AnTrial
import TightEnvelope

/-! Corrupt scalar data, clock inputs, tube budgets and restart links. -/
namespace HHTrial.Negative
set_option maxHeartbeats 0
set_option maxRecDepth 16000

theorem wrongSource : seed 8 p0 = false := by decide +kernel
theorem wrongOrder : link p0 p2 = false := by decide +kernel
theorem falseReturn : last p0 = false := by decide +kernel
theorem zeroTolerance : audit {p0 with D := 0} = false := by decide +kernel
theorem missingTube : envTightOK p0 p0.a p0.a = false := by decide +kernel
theorem emptyVoltage : fieldTests {p0 with y := {p0.y with u := []}} = false := by
  decide +kernel
theorem badGate : anOK p78.y.u p78.e.an [] p78.D = false := by decide +kernel

end HHTrial.Negative
#print axioms HHTrial.Negative.badGate

````

### `formal/NineHomeo.lean`

````lean
<!-- R7 formal/NineHomeo.lean 2001 da9b34f2d6f5c0c329533026167e13512119c3f4a15bf56ada6be9e8e97905b6 -->
import Near9
import Return26
import Tilt9

/-!
# The return of a compact launch set

Every launch in the closed section ball has a first upward contact
in the next tilted patch. The return maps this ball homeomorphically
onto its image. Only the image is asserted as the range.
-/
noncomputable section
namespace HHTrial
open HH26 HHHit Set

def Embedded9 : Prop :=
  IsCompact (HH26.P '' closedNine) ∧ HH26.P '' closedNine ⊆ patch 10 ∧
    ContinuousOn HH26.clock closedNine ∧
    (∀ x ∈ closedNine, |ν 10 (HH26.P x)| < 2/10^6) ∧
    ∃ f : closedNine ≃ₜ (HH26.P '' closedNine), ∀ x, (f x).val = HH26.P x.val

theorem embedded_nine {p : Packet} (h : Run 9 255 p) (acc : Accurate p) (ok : landing p = true) :
    Embedded9 := by
  have paths := fun x hx => uniform_nine h acc ok x (closedNine_patch hx)
  have starts9 : closedNine ⊆ {x | Starts x} := by
    intro x hx
    obtain ⟨_,_,f,_⟩ := paths x hx
    have d : Patch 9 x := closedNine_patch hx
    exact starts_of_region (by norm_num [Valid] : Valid 9) d.mem f
  have nu (x : State) (hx : x ∈ closedNine) : |ν 10 (HH26.P x)| < 2/10^6 := by
    obtain ⟨_,_,_,_,g,_⟩ := paths x hx
    exact tilted_ten g
  have cont := return_cont.mono starts9
  let : CompactSpace closedNine := isCompact_iff_compactSpace.mp closedNine_compact
  have bij : BijOn HH26.P closedNine (HH26.P '' closedNine) :=
    ⟨mapsTo_iff_image_subset.mpr (Subset.refl _),injective.mono starts9,Subset.refl _⟩
  let F : closedNine ≃ₜ (HH26.P '' closedNine) :=
    (Equiv.ofBijective _ bij.bijective).toHomeomorphOfContinuousClosed
      (cont.mapsToRestrict bij.1) (cont.mapsToRestrict bij.1).isClosedMap
  refine ⟨closedNine_compact.image_of_continuousOn cont,?_,clock_cont.mono starts9,nu,F,fun _ => rfl⟩
  rintro _ ⟨x,hx,rfl⟩
  obtain ⟨_,_,_,r,_⟩ := paths x hx
  exact HH26.restrict (by norm_num [Valid] : Valid 10) r
    (abs_le.mp ((nu x hx).trans_le (by norm_num)).le)

end HHTrial
#print axioms HHTrial.embedded_nine

````

### `formal/PTrial.lean`

````lean
<!-- R7 formal/PTrial.lean 1817 d9367d2cde52e4f916c2bfadc9a9658616e49a0b7ca4400459ad6aa33a2c7533 -->
import InitExp
import Packed

/-! Dyadic scalar time polynomials and a packed residual verifier. -/
namespace HHTrial
open HHPacked
abbrev P := List ℤ

noncomputable def atP (a : P) (t : ℝ) := curve (t*16) a / (S:ℝ)
noncomputable def dP (a : P) (t : ℝ) := curve (t*16) (prime a)*16 / (S:ℝ)
theorem derivP (a : P) (t : ℝ) : HasDerivAt (atP a) (dP a t) t := by
  have h := (prime_deriv a (t*16)).scomp t ((hasDerivAt_id' t).mul_const 16)
  unfold atP dP
  simpa only [Function.comp_def,smul_eq_mul,one_mul,mul_comm (16:ℝ)] using h.div_const (S:ℝ)

theorem unit {t : ℝ} (ht : t ∈ Set.Icc (0:ℝ) (1/16)) : |t*16| ≤ 1 :=
  abs_le.mpr ⟨by linarith [ht.1],by linarith [ht.2]⟩

theorem pos : (0:ℝ) < S := by norm_num [S]

theorem zero (a : P) : atP a 0 = (a.headD 0 : ℤ) / (S:ℝ) := by
  cases a <;> simp [atP,curve]

theorem approx (a : P) {t : ℝ} (ht : t ∈ Set.Icc (0:ℝ) (1/16)) :
    |curve (t*16) a - (a.headD 0 : ℤ)| ≤ (mass a.tail:ℝ) := by
  cases a with
  | nil => simp [curve,mass]
  | cons a q =>
    simp only [curve,List.headD_cons,List.tail_cons,add_sub_cancel_left]
    rw [abs_mul]
    exact (mul_le_of_le_one_right (abs_nonneg _) (unit ht)).trans (curve_bound (unit ht) q)

def digits (B : ℤ) : ℕ → ℤ → P
  | 0,_ => []
  | n+1,z =>
    if z = 0 then [] else
      let a := (z + B / 2) % B - B / 2
      a :: digits B n ((z-a) / B)

def radix (f : Expr) := if f.size < 2^504 then (2:ℤ)^512 else 2^1216

def small (e : Expr) (budget : ℤ) : Bool :=
  let B := radix e
  e.verify B budget (digits B 200 (e.code B))

theorem small_sound {e : Expr} {budget : ℤ} (ok : small e budget = true) {t : ℝ}
    (ht : t ∈ Set.Icc (0:ℝ) (1/16)) : |e.value (t*16)| ≤ (budget:ℝ) :=
  Expr.verified ok (unit ht)

end HHTrial
#print axioms HHTrial.small_sound

````

### `formal/Packet.lean`

````lean
<!-- R7 formal/Packet.lean 1019 84bf27ce4affdb0383e51358e0f056d61b8aa6d2baac7f7378df6a20349fcdce -->
import PTrial
import Vertices
import HHLink

namespace HHTrial
open Set HHField
structure Q (α : Type) where
  u : α
  m : α
  n : α
  h : α
deriving DecidableEq

structure Rates where
  am : P
  bm : P
  an : P
  bn : P
  ah : P
  bh : P

structure Packet where
  y : Q P
  r : Rates
  e : Rates
  a : Q ℤ
  b : Q ℤ
  D : ℤ

def Q.get {α : Type} (x : Q α) : Fin 4 → α := ![x.u,x.m,x.n,x.h]
noncomputable def Q.real (x : Q ℤ) : State := fun i => (x.get i : ℝ) / S
noncomputable def Packet.ref (p : Packet) (t : ℝ) : State := fun i => atP (p.y.get i) t
noncomputable def Packet.vel (p : Packet) (t : ℝ) : State := fun i => dP (p.y.get i) t
def Accurate (p : Packet) : Prop :=
  ∀ (x : ℝ → State),
    (∀ i, |x 0 i - p.ref 0 i| < p.a.real i) →
    (∀ s ∈ Icc (0:ℝ) (1/16), ∀ i, HasDerivAt (fun t => x t i) (field HH26.J0 (x s) i) s) →
    ∀ s ∈ Icc (0:ℝ) (1/16), (∀ i, |x s i - p.ref s i| < p.b.real i) ∧
      |field HH26.J0 (x s) 0 - p.vel s 0| ≤ 1/8
end HHTrial

````

### `formal/Physical.lean`

````lean
<!-- R7 formal/Physical.lean 5261 27df37fb31765ba4741334c0e3fb05407491fa8de2e26e184be89c7bfe3513bd -->
import EnvelopeBound
import GateFace

/-!
# From verified polynomial defects to the true four-dimensional trajectory

For any solution starting inside the first error box, use the signed face
estimate at the first possible escape. The voltage-speed conclusion is
absolute and uses the full diagonal bound.
-/
noncomputable section
namespace HHTrial
open Set HHField HHError

private structure Pair (p : Packet) (x y : State) : Prop where
  near : ∀ i, |x i - y i| ≤ p.b.real i
  xu : -3 ≤ x 0 ∧ x 0 ≤ 14
  yu : -3 ≤ y 0 ∧ y 0 ≤ 14
  ym : 0 ≤ y 1 ∧ y 1 ≤ 21/100
  yn : 0 ≤ y 2 ∧ y 2 ≤ 1
  yh : 0 ≤ y 3 ∧ y 3 ≤ 45/100
  mp : 0 ≤ x 1
  hp : 0 ≤ x 3
  mx : peak (x 1) (y 1) ≤ rEdge p.y.m
  nx : peak (x 2) (y 2) ≤ rEdge p.y.n
  hx : peak (x 3) (y 3) ≤ rEdge p.y.h
  v : |115-y 0| ≤ 115-lEdge p.y.u
  k : |y 0+12| ≤ 12+rEdge p.y.u

private theorem pair_peak {x y u l : ℝ} (hl : 0 ≤ l) (hx : l ≤ x ∧ x ≤ u)
    (hy : l ≤ y ∧ y ≤ u) : peak x y ≤ u := by
  unfold peak
  rw [abs_of_nonneg (hl.trans hx.1), abs_of_nonneg (hl.trans hy.1)]
  exact max_le hx.2 hy.2

variable {p : Packet} {x y : State}

private theorem pair (env : VerifiedEnv p) {s : ℝ} (hs : s ∈ Icc (0:ℝ) (1/16))
    (near : ∀ i, |x i - p.ref s i| ≤ p.b.real i) : Pair p x (p.ref s) := by
  have X (i : Fin 4) : lEdge (p.y.get i) ≤ x i ∧ x i ≤ rEdge (p.y.get i) :=
    on_range (p.y.get i) hs ((near i).trans (env.small i).2.2)
  have Y (i : Fin 4) : lEdge (p.y.get i) ≤ p.ref s i ∧ p.ref s i ≤ rEdge (p.y.get i) :=
    on_range (p.y.get i) hs (by simp [Packet.ref])
  have yu : -3 ≤ p.ref s 0 ∧ p.ref s 0 ≤ 14 :=
    ⟨env.u.1.trans (Y 0).1, (Y 0).2.trans env.u.2⟩
  refine ⟨near,⟨env.u.1.trans (X 0).1,(X 0).2.trans env.u.2⟩,yu,
    ⟨env.m.1.trans (Y 1).1,(Y 1).2.trans env.m.2⟩,
    ⟨env.n.1.trans (Y 2).1,(Y 2).2.trans (env.n.2.trans (by norm_num))⟩,
    ⟨env.h.1.trans (Y 3).1,(Y 3).2.trans env.h.2⟩,
    env.m.1.trans (X 1).1,env.h.1.trans (X 3).1,
    pair_peak env.m.1 (X 1) (Y 1),pair_peak env.n.1 (X 2) (Y 2),
    pair_peak env.h.1 (X 3) (Y 3),?_,?_⟩
  · rw [abs_of_nonneg (by linarith only [yu.2] : 0 ≤ 115 - p.ref s 0)]
    exact sub_le_sub_left (Y 0).1 _
  · rw [abs_of_nonneg (by linarith only [yu.1] : 0 ≤ p.ref s 0 + 12), add_comm]
    exact add_le_add le_rfl (Y 0).2

private theorem diagonal (env : VerifiedEnv p) (r : Pair p x y) :
    120*(rEdge p.y.m)^3*rEdge p.y.h+36*(rEdge p.y.n)^4+3/10 ≤ 5 := by
  have a := (peak_nn _ _).trans r.mx
  have b := (peak_nn _ _).trans r.nx
  have c := (peak_nn _ _).trans r.hx
  have m := env.m.2
  have n := env.n.2
  have h := env.h.2
  apply le_trans (b := (120*(21/100:ℝ)^3*(45/100)+36*(1/2:ℝ)^4+3/10))
  · gcongr
  · norm_num

private theorem speed {J : ℝ} {v : State} (env : VerifiedEnv p) (r : Pair p x y)
    (ok : |field J y 0 - v 0| ≤ tol p) : |field J x 0 - v 0| ≤ 1/8 := by
  have z : |field J x 0 - field J y 0| ≤
      (120*(rEdge p.y.m)^3*rEdge p.y.h+36*(rEdge p.y.n)^4+3/10)*p.b.real 0 +
      boost p.y p.b.real := vabs r.near r.mx r.nx r.hx r.v r.k
  obtain ⟨a,b,c⟩ := env.small 0
  have d := mul_le_mul_of_nonneg_right (diagonal env r) (a.le.trans b)
  refine (abs_sub_le _ (field J y 0) _).trans ((add_le_add z ok).trans ?_)
  linarith only [d,a,c,env.slope0]

private theorem outward {J : ℝ} {v : State} (env : VerifiedEnv p) (r : Pair p x y)
    (ok : ∀ i, |field J y i - v i| ≤ tol p) (i : Fin 4) (σ : ℝ) (hs : |σ| = 1)
    (dir : p.a.real i ≤ σ*(x i-y i)) :
    σ*(field J x i - v i) < 16*(p.b.real i - p.a.real i) := by
  have active := (env.small i).1.le.trans dir
  have charge : σ*(field J y i - v i) ≤ tol p := by
    apply (le_abs_self _).trans
    rw [abs_mul,hs,one_mul]
    exact ok i
  rw [← sub_add_sub_cancel (field J x i) (field J y i) (v i),mul_add]
  apply lt_of_le_of_lt (add_le_add le_rfl charge)
  have rates := HHError.gates (J := J) hs r.near r.xu r.yu r.ym r.yn r.yh
  fin_cases i
  · exact lt_of_le_of_lt (add_le_add
      (vface (J := J) hs r.near active r.mx r.nx r.hx r.v r.k r.mp r.hp) le_rfl) env.slope0
  · have rate := rates.1 active
    have loss := mul_le_mul_of_nonneg_left dir (by norm_num : (0:ℝ) ≤ 18/10)
    exact lt_of_le_of_lt (add_le_add
      (rate.trans (sub_le_sub_left loss _)) le_rfl) env.slope1
  · exact lt_of_le_of_lt (add_le_add (rates.2.1 active) le_rfl) env.slope2
  · exact lt_of_le_of_lt (add_le_add (rates.2.2 active) le_rfl) env.slope3

theorem physical {p : Packet} (e : envOK p = true)
    (ok : ∀ t ∈ Icc (0:ℝ) (1/16), ∀ i, |field HH26.J0 (p.ref t) i - p.vel t i| ≤
      10^7/(p.D:ℝ)) : Accurate p := by
  intro X init der
  have env := env_sound e
  have close := HHError.compare (a := p.a.real) (b := p.b.real)
    (e := fun s => X s - p.ref s) (g := fun s => field HH26.J0 (X s) - p.vel s)
    (fun i => ⟨(env.small i).1,(env.small i).2.1⟩) init
    (fun s hs i => (der s hs i).sub (derivP (p.y.get i) s))
    (fun s hs near => outward env (pair env hs near) (ok s hs))
  intro s hs
  have bounds : ∀ i, |X s i - p.ref s i| < p.b.real i := close s hs
  exact ⟨bounds,speed env (pair env hs fun i => (bounds i).le) (ok s hs 0)⟩

end HHTrial
#print axioms HHTrial.physical

````

### `formal/RateSound.lean`

````lean
<!-- R7 formal/RateSound.lean 5752 5892dfe7f70e44378bf0fd926ca891588854a56326396e069625e5e546f596c8 -->
import TestTools
import AnTrial

/-!
# Pointwise residuals for all six gating coefficients

Convert the scaled polynomial tests to physical units. The denominator
of αₘ stays above one and that of βₕ exceeds one. The potentially
removable denominator of αₙ uses the separate time-dependent proof.
-/
namespace HHTrial
open Set Real HHPacked
namespace Rate

theorem divide {a b c d δ : ℝ} (ha : |a| ≤ 1) (hb : 1 ≤ b)
    (he : |c - b| ≤ δ) (h : |a*c - d| ≤ δ) : |a - d/b| ≤ 2*δ := by
  have dp := (abs_nonneg _).trans he
  have bp : 0 < b := by linarith only [hb]
  have e : (a - d/b)*b = (a*c - d) + a*(b-c) := by
    rw [sub_mul,div_mul_cancel₀ _ bp.ne']
    ring
  calc
    _ ≤ |a - d/b| * b := le_mul_of_one_le_right (abs_nonneg _) hb
    _ = |(a-d/b)*b| := by rw [abs_mul,abs_of_pos bp]
    _ ≤ 2*δ := by
      rw [e]
      apply (abs_add_le _ _).trans
      rw [abs_mul,abs_sub_comm b c]
      linarith only [h,mul_le_mul ha he (abs_nonneg _) (by norm_num)]

theorem linear {a e : P} {l r D : ℤ} (hD : 0 < D) {t : ℝ} (ht : t ∈ Icc (0:ℝ) (1/16))
    (h : small (linExpr l r a e) (S/D) = true) :
    |(l:ℝ)*atP a t - (r:ℝ)*atP e t| ≤ 1/(D:ℝ) := by
  refine limit hD (show 0 < S by decide +kernel) ht h ?_
  simp only [linExpr,subE,times,Expr.value,atP]
  push_cast
  have sp := pos
  field_simp
  ring

theorem sodium {a e u : P} {D : ℤ} (hD : 0 < D) {t : ℝ} (ht : t ∈ Icc (0:ℝ) (1/16))
    (h : small (amExpr u a e) (10*S^2/D) = true) :
    |atP a t * (atP e t - 1) - (25-atP u t)/10| ≤ 1/(D:ℝ) := by
  refine limit hD (show 0 < 10*S^(2:ℕ) by decide +kernel) ht h ?_
  simp only [amExpr,subE,times,Expr.value,atP]
  push_cast
  have sp := pos
  field_simp
  ring

theorem inhibitor {a e : P} {D : ℤ} (hD : 0 < D) {t : ℝ} (ht : t ∈ Icc (0:ℝ) (1/16))
    (h : small (bhExpr a e) (S^2/D) = true) :
    |atP a t * (1+atP e t) - 1| ≤ 1/(D:ℝ) := by
  refine limit hD (show 0 < S^(2:ℕ) by decide +kernel) ht h ?_
  simp only [bhExpr,subE,Expr.value,atP]
  push_cast
  have sp := pos
  field_simp
  ring

theorem slow {a : P} (h : mass (prime a)*16 ≤ 75*S) :
    ∀ t ∈ Icc (0:ℝ) (1/16), |dP a t| ≤ 75 := by
  intro s hs
  rw [dP,abs_div,abs_of_pos pos,abs_mul,abs_of_pos (show (0:ℝ)<16 by norm_num),
    div_le_iff₀ pos]
  exact (mul_le_mul_of_nonneg_right (curve_bound (unit hs) _) (by norm_num : (0:ℝ)≤16)).trans
      (by exact_mod_cast h)
end Rate

set_option maxHeartbeats 1500000 in
theorem rate_sound {p : Packet} (ok : audit p = true)
    (an : anOK p.y.u p.e.an p.r.an p.D = true)
    {t : ℝ} (ht : t ∈ Set.Icc (0:ℝ) (1/16)) :
    let u := atP p.y.u t
    let E := 100000/(p.D:ℝ)
    |atP p.r.am t - HHField.am u| ≤ E ∧
    |atP p.r.bm t - HHField.bm u| ≤ E ∧
    |atP p.r.an t - HHField.an u| ≤ E ∧
    |atP p.r.bn t - HHField.bn u| ≤ E ∧
    |atP p.r.ah t - HHField.ah u| ≤ E ∧
    |atP p.r.bh t - HHField.bh u| ≤ E := by
  dsimp only
  simp only [audit,expTests,rateTests,Bool.and_eq_true,decide_eq_true_eq] at ok
  obtain ⟨⟨⟨⟨⟨hd,slow,uv,_,_,_,pa,ph⟩,_⟩,⟨⟨⟨⟨⟨ea,eb⟩,ec⟩,ed⟩,ee⟩,ef⟩⟩,
    ⟨⟨⟨⟨a,b⟩,c⟩,d⟩,f⟩⟩,_⟩ := ok
  have dp : 0 < p.D := by linarith only [hd]
  have dr : (0:ℝ) < p.D := by exact_mod_cast dp
  have diff := Rate.slow slow
  have gap : (0:ℝ) ≤ 1/p.D := by positivity
  have ample : 2 * (1/(p.D:ℝ)) ≤ 100000/p.D := by
    rw [←mul_div_assoc,mul_one]
    exact div_le_div_of_nonneg_right (by norm_num) dr.le
  refine ⟨?_,?_,an_sound an ec diff ht,?_,?_,?_⟩
  · have up : atP p.y.u t ≤ 14 := (le_abs_self _).trans (by
      simpa only [Int.cast_ofNat] using mass_le uv ht)
    have dz : (1:ℝ) ≤ (25-atP p.y.u t)/10 := by linarith only [up]
    have sep : 1 ≤ exp ((25-atP p.y.u t)/10)-1 := by
      linarith only [dz,add_one_le_exp ((25-atP p.y.u t)/10)]
    rw [HHField.am,HHRates.psi_ne (by linarith only [dz])]
    apply le_trans _ ample
    apply Rate.divide _ sep _ (Rate.sodium dp ht a)
    · simpa only [Int.cast_one] using
        (mass_le (n:=1) (a:=p.r.am) (by simpa using pa) ht)
    · rw [sub_sub_sub_cancel_right]
      simpa only [Int.cast_ofNat] using exp_sound ea diff ht
  · have v := Rate.linear dp ht b
    have expV := exp_sound eb diff ht
    simp only [Int.cast_ofNat,Int.cast_zero,Int.cast_one,zero_sub,one_mul] at v expV
    rw [HHField.bm]
    rw [show (100000:ℝ)/p.D = 100000*(1/(p.D:ℝ)) by ring]
    apply abs_le.mpr
    constructor <;> linarith only [gap,(abs_le.mp v).1,(abs_le.mp v).2,
      (abs_le.mp expV).1,(abs_le.mp expV).2]
  · have v := Rate.linear dp ht c
    have expV := exp_sound ed diff ht
    simp only [Int.cast_ofNat,Int.cast_zero,Int.cast_one,zero_sub,one_mul] at v expV
    rw [HHField.bn]
    rw [show (100000:ℝ)/p.D = 100000*(1/(p.D:ℝ)) by ring]
    apply abs_le.mpr
    constructor <;> linarith only [gap,(abs_le.mp v).1,(abs_le.mp v).2,
      (abs_le.mp expV).1,(abs_le.mp expV).2]
  · have v := Rate.linear dp ht d
    have expV := exp_sound ee diff ht
    simp only [Int.cast_ofNat,Int.cast_zero,zero_sub] at v expV
    rw [HHField.ah]
    rw [show (100000:ℝ)/p.D = 100000*(1/(p.D:ℝ)) by ring]
    apply abs_le.mpr
    constructor <;> linarith only [gap,(abs_le.mp v).1,(abs_le.mp v).2,
      (abs_le.mp expV).1,(abs_le.mp expV).2]
  · rw [HHField.bh,HHRates.logistic,←one_div]
    apply le_trans _ ample
    apply Rate.divide _ _ _ (Rate.inhibitor dp ht f)
    · simpa only [Int.cast_one] using
        (mass_le (n:=1) (a:=p.r.bh) (by simpa using ph) ht)
    · exact le_add_of_nonneg_right (exp_pos _).le
    · rw [add_sub_add_left_eq_sub]
      simpa only [Int.cast_ofNat] using exp_sound ef diff ht

end HHTrial
#print axioms HHTrial.rate_sound

````

### `formal/Residual.lean`

````lean
<!-- R7 formal/Residual.lean 2625 70a26d2e3aaa61548ea8ba341fe8e366acc10a1f45891b4d7181a4480a0430f1 -->
import TestTools
import HHField

/-!
# Physical-time residuals of the proposed curves

The arithmetic uses the exact decimal current. The dyadic coefficients are
chosen by an untrusted program. Each defect test checks a polynomial on
the full time interval, including all powers that arise from products.
-/
namespace HHTrial
open Set HHPacked HHField

theorem voltage_residual {p : Packet} (hD : 0 < p.D)
    (v : small (voltExpr p.y) (10^10*S^5 / p.D) = true) {t : ℝ}
    (ht : t ∈ Icc (0:ℝ) (1/16)) :
    |field HH26.J0 (p.ref t) 0 - p.vel t 0| ≤ 1/(p.D:ℝ) := by
  rw [abs_sub_comm]
  refine limit hD (by norm_num [S]) ht v ?_
  change _ = _ * (dP p.y.u t - voltage HH26.J0 (p.ref t))
  have sp := pos
  let x := p.y
  change (voltExpr x).value _ = _ * (dP x.u t - (HH26.J0 +
    120 * (atP x.m t ^ 3 * atP x.h t * (115-atP x.u t)) -
    36 * (atP x.n t ^ 4 * (atP x.u t + 12)) + (3/10)*(10613/1000 - atP x.u t)))
  simp only [voltExpr,subE,times,Expr.value,dP,atP,HH26.J0]
  push_cast
  field_simp
  ring

theorem gate_residual {u a b : P} {D : ℤ} (hD : 0 < D)
    (ok : small (gateExpr u a b) (S^2 / D) = true)
    {t : ℝ} (ht : t ∈ Icc (0:ℝ) (1/16)) :
    |gate (atP a t) (atP b t) (atP u t) - dP u t| ≤ 1/(D:ℝ) := by
  rw [abs_sub_comm]
  refine limit hD (by norm_num [S]) ht ok ?_
  have sp := pos
  simp only [gateExpr,subE,times,Expr.value,dP,atP,gate]
  push_cast
  field_simp
  ring

theorem gate_transfer {u a b : P} {D : ℤ} (hD : 0 < D)
    (ok : small (gateExpr u a b) (S^2 / D) = true)
    (sz : mass u ≤ S)
    {t : ℝ} (ht : t ∈ Icc (0:ℝ) (1/16))
    {A B : ℝ} (ha : |atP a t - A| ≤ 100000/(D:ℝ)) (hb : |atP b t - B| ≤ 100000/(D:ℝ)) :
    |gate A B (atP u t) - dP u t| ≤ 10^7/(D:ℝ) := by
  have norm : |atP u t| ≤ 1 := by
    simpa using mass_le (n := 1) (a := u) (by simpa using sz) ht
  have comp : |1 - atP u t| ≤ 2 :=
    (abs_sub _ _).trans (by rw [abs_one]; linarith only [norm])
  have da := mul_le_mul ha comp (abs_nonneg _) ((abs_nonneg _).trans ha)
  have db := mul_le_mul hb norm (abs_nonneg _) ((abs_nonneg _).trans hb)
  have eq : gate A B (atP u t) - dP u t =
      (gate (atP a t) (atP b t) (atP u t) - dP u t) -
      (atP a t - A)*(1-atP u t) + (atP b t - B)*atP u t := by unfold gate; ring
  have dp : (0:ℝ) < D := by exact_mod_cast hD
  rw [eq]
  apply (abs_add_le _ _).trans
  rw [abs_mul]
  apply (add_le_add (abs_sub _ _) db).trans
  rw [abs_mul]
  apply (add_le_add (add_le_add (gate_residual hD ok ht) da) le_rfl).trans
  field_simp
  norm_num

end HHTrial
#print axioms HHTrial.voltage_residual
#print axioms HHTrial.gate_transfer

````

### `formal/Return26.lean`

````lean
<!-- R7 formal/Return26.lean 1467 ef0b7afcae0e11ef5cc18a763cb5165575b6b9f0ed6e5061dd7dff0eb77dd757 -->
import Near26
import ShootGluing

/-! # Continuity on the domain of transverse first returns -/
noncomputable section
namespace HH26
open Set Filter Topology HHHit

theorem clock_cont : ContinuousOn clock {x | Starts x} := by
  intro p hp
  change Starts p at hp
  obtain ⟨t,f⟩ := hp.2.2.2
  change Tendsto clock _ (𝓝 (clock p))
  rw [f.time]
  apply tendsto_def.mpr
  intro O op
  have near := persist hp f (R := fun _ s => s ∈ O)
    ((continuous_snd.continuousAt (x := ((J0,p),t))).eventually
      (show ∀ᶠ s in 𝓝 t, s ∈ O from op))
  have pull : Continuous (fun q : State => (J0,q)) :=
    continuous_const.prodMk continuous_id
  apply mem_nhdsWithin_iff_exists_mem_nhds_inter.mpr
  refine ⟨_,(pull.continuousAt (x := p)).eventually near,?_⟩
  rintro q ⟨h,hq⟩
  change Starts q at hq
  obtain ⟨s,g,sub⟩ := h wide hq.1 hq.2.1
  change clock q ∈ O
  rwa [g.fixed.time]

theorem return_cont : ContinuousOn P {x | Starts x} :=
  complete.joint.comp_continuousOn (continuousOn_id.prodMk clock_cont)

theorem shooting_entropy (h : HHGluing.AllFlights) :
    P '' locus = locus ∧ InjOn P locus ∧ ContinuousOn P locus ∧
    0 < (Real.log rate : EReal) ∧ (Real.log rate : EReal) ≤ Dynamics.coverEntropy P locus := by
  obtain ⟨a,b,c,e⟩ := physical_entropy (HHGluing.realized h)
  exact ⟨a,b,return_cont.mono c,e⟩

end HH26
#print axioms HH26.clock_cont
#print axioms HH26.return_cont
#print axioms HH26.shooting_entropy


````

### `formal/ShootGluing.lean`

````lean
<!-- R7 formal/ShootGluing.lean 3444 2d14f79ce21d0cbc7d74e159abc16f79c9ff287ae9cb2ebd761f210940027ffb -->
import Edges
import Shooting
import Vertices

/-! # From 27 local shooting tests to the physical itinerary hypothesis -/
noncomputable section
namespace HHGluing

def coords (s : Ports) : HHSection.Y := (s 0,s 1,s 2)
def state (i : ℤ) (s : Ports) : HHHit.State := HH26.point i (coords s)

theorem mem_region {s : Ports} (hs : unit s) (i : ℤ) : state i s ∈ HH26.region i :=
  ⟨coords s,⟨abs_le.mp (hs 0),abs_le.mp (hs 1),abs_le.mp (hs 2)⟩,rfl⟩

def FlightRelation (i j : ℤ) (v w : Ports) : Prop :=
  ∃ t, HH26.First (state i v) t ∧ HHHit.flow HH26.J0 (state i v,t) = state j w

/-- Arbitrary local dimension. The three port selectors read a,b',c'. -/
structure Flight where
  slot : Type
  finite : Fintype slot
  equality : DecidableEq slot
  a : slot
  b : slot
  c : slot
  data : HHShooting.Data slot (Fin 3)

namespace Flight
variable (f : Flight)

def edge : EdgeData f.slot :=
  letI := f.finite
  ⟨f.a,f.b,f.c,f.data.update⟩

/-- The unproved local tasks are row and remainder estimates, plus the
connection from the exact shooting equations to the first upward return. -/
def Verified (i j : ℤ) : Prop :=
  letI := f.finite
  letI := f.equality
  f.data.Good (3/5) ∧
  ∀ x p, unit x → unit p → f.data.F x p = 0 →
    FlightRelation i j (src f.edge x p) (dst f.edge x p)

variable {f} {i j : ℤ}

theorem Verified.good (h : f.Verified i j) : f.edge.Good := by
  let _ := f.finite
  let _ := f.equality
  refine ⟨fun _ _ ux up a => (h.1.into ux up a).trans (by norm_num),?_⟩
  intro x p y r ux up uy ur
  exact h.1.contract ux up uy ur

theorem Verified.matching (h : f.Verified i j) {x p} (ux : unit x) (up : unit p)
    (fix : f.edge.update x p = x) :
    FlightRelation i j (src f.edge x p) (dst f.edge x p) := by
  let _ := f.finite
  let _ := f.equality
  exact h.2 x p ux up (h.1.fixed fix)

end Flight

/-- Exactly the 27 allowed pairs require certificates. Other pairs
are absent from the antecedent, even if assigned arbitrary dimensions. -/
def AllFlights := ∀ i j, HH.Edge i j → ∃ f : Flight, f.Verified i j

theorem characterize : AllFlights ↔ (∃ f : Flight, f.Verified 0 0) ∧
    (∃ f : Flight, f.Verified 25 0) ∧
    ∀ i : ℤ, 0 ≤ i → i < 25 → ∃ f : Flight, f.Verified i (i+1) := by
  constructor
  · intro h
    exact ⟨h 0 0 (by unfold HH.Edge; decide +kernel),h 25 0 (by unfold HH.Edge; decide +kernel),
      fun i l r => h i (i+1) (Or.inl ⟨l,r,rfl⟩)⟩
  · rintro ⟨a,b,c⟩ _ _ (⟨l,r,rfl⟩ | ⟨rfl,rfl⟩ | ⟨rfl,rfl⟩)
    · exact c _ l r
    · exact b
    · exact a

theorem system (h : AllFlights) :
    ∃ A : EdgeSystem, A.Good ∧ A.Match FlightRelation := by
  classical
  have each (i j : ℤ) : ∃ f : Flight, HH.Edge i j → f.Verified i j := by
    by_cases e : HH.Edge i j
    · obtain ⟨f,hf⟩ := h i j e
      exact ⟨f,fun _ => hf⟩
    · exact ⟨(characterize.mp h).1.choose,fun a => (e a).elim⟩
  choose f hf using each
  refine ⟨⟨fun i j => (f i j).slot,fun i j => (f i j).edge⟩,?_,?_⟩
  · exact fun i j e => (hf i j e).good
  · exact fun i j e _ _ => (hf i j e).matching

theorem realized (h : AllFlights) : HH26.Realized := by
  obtain ⟨A,g,m⟩ := system h
  intro p hp
  obtain ⟨v,hv⟩ := EdgeSystem.assemble g m hp
  exact ⟨fun k => state (p k) (v k),fun k => ⟨mem_region (hv k).1 _,(hv k).2⟩⟩

end HHGluing
#print axioms HHGluing.characterize
#print axioms HHGluing.realized

````

### `formal/Shooting.lean`

````lean
<!-- R7 formal/Shooting.lean 8209 5e79840d547faffe78a3462a670ef07797fd424ff8acd7d8c11cca6169b3f297 -->
import HHField
import Mathlib.LinearAlgebra.FiniteDimensional.Basic

/-!
# Rigorous matching with an approximate inverse

The coordinates in ι are all the local shooting unknowns for one flight.
The coordinates in κ come from the neighboring flights. The exact matching
equations F are decomposed into their supplied affine model and the true
remainder, including the error of the terminal clock. A single row bound
gives strict inclusion, joint contraction, and nonsingularity. The last fact
uses only the nominal square linear map A. There is no assumption that the
computed preconditioner inverts the derivative of the true flow.
-/
noncomputable section
namespace HHShooting

variable {ι κ : Type}

/-- The exact equations need only have the stated estimates on the unit cube. -/
structure Data (ι κ : Type) where
  F : (ι → ℝ) → (κ → ℝ) → ι → ℝ
  A : ι → ι → ℝ
  B : ι → κ → ℝ
  c : ι → ℝ
  G : ι → ι → ℝ
  rad : ι → ℝ

def dot [Fintype ι] (a x : ι → ℝ) : ℝ := ∑ j, a j * x j

def linear [Fintype ι] (M : ι → ι → ℝ) : (ι → ℝ) →ₗ[ℝ] (ι → ℝ) where
  toFun x i := dot (M i) x
  map_add' := by
    intro x y
    ext i
    simp [dot, mul_add, Finset.sum_add_distrib]
  map_smul' := by
    intro r x
    ext i
    simp [dot, Finset.mul_sum,mul_left_comm r]

def cube (x : ι → ℝ) : Prop := ∀ i, |x i| ≤ 1

variable [Fintype ι] [Fintype κ]

theorem dot_add (u x y : ι → ℝ) : dot u (x+y) = dot u x + dot u y := by
  simp [dot, mul_add, Finset.sum_add_distrib]

theorem dot_sub (u x y : ι → ℝ) : dot u (x-y) = dot u x - dot u y := by
  simp [dot, mul_sub, Finset.sum_sub_distrib]

theorem combine (u : ι → ℝ) (M : ι → κ → ℝ) (p : κ → ℝ) :
    dot u (fun i => dot (M i) p) = dot (fun j => dot u (fun i => M i j)) p := by
  simp only [dot, Finset.mul_sum, Finset.sum_mul, mul_assoc]
  exact Finset.sum_comm

def mass (u : ι → ℝ) : ℝ := ∑ i, |u i|

theorem dot_bound (u : ι → ℝ) {x r : ι → ℝ} {d : ℝ} (h : ∀ i, |x i| ≤ r i * d) :
    |dot u x| ≤ (∑ i, |u i| * r i) * d := by
  rw [Finset.sum_mul]
  apply (Finset.abs_sum_le_sum_abs _ _).trans
  refine Finset.sum_le_sum fun i _ => ?_
  rw [abs_mul,mul_assoc]
  exact mul_le_mul_of_nonneg_left (h i) (abs_nonneg _)

theorem mass_bound (u : ι → ℝ) {x : ι → ℝ} {d : ℝ} (h : ∀ i, |x i| ≤ d) :
    |dot u x| ≤ mass u * d := by
  simpa only [mass,mul_one] using dot_bound (x := x) (d := d) (r := fun _ => 1) u
    (fun i => (one_mul d).symm ▸ h i)

namespace Data
variable (D : Data ι κ)

def rem (x : ι → ℝ) (p : κ → ℝ) (i : ι) :=
  D.F x p i - (D.c i + dot (D.A i) x + dot (D.B i) p)

def update (x : ι → ℝ) (p : κ → ℝ) (i : ι) := x i + dot (D.G i) (D.F x p)

def params (i : ι) (j : κ) : ℝ := dot (D.G i) (fun k => D.B k j)
def cost (i : ι) : ℝ := ∑ k, |D.G i k| * D.rad k

variable [DecidableEq ι]

def localRow (i j : ι) : ℝ := (if i = j then 1 else 0) + dot (D.G i) (fun k => D.A k j)

def weight (i : ι) : ℝ := mass (D.localRow i) + mass (D.params i) + D.cost i

def bound (i : ι) : ℝ := |dot (D.G i) D.c| + D.weight i

/-- Control of the affine row and of its remainder in value and increments. -/
structure Good (q : ℝ) : Prop where
  small : q < 1
  rows : ∀ i, D.bound i ≤ q
  error : ∀ {x p}, cube x → cube p → ∀ i, |D.rem x p i| ≤ D.rad i
  variation : ∀ {x p y r}, cube x → cube p → cube y → cube r → ∀ d : ℝ, 0 ≤ d →
    (∀ j, |x j - y j| ≤ d) → (∀ j, |p j - r j| ≤ d) →
    ∀ i, |D.rem x p i - D.rem y r i| ≤ D.rad i * d

omit [Fintype κ] in
theorem row_id (x : ι → ℝ) (i : ι) :
    dot (D.localRow i) x = x i + dot (D.G i) ((linear D.A) x) := by
  change _ = x i + dot (D.G i) (fun k => dot (D.A k) x)
  rw [combine]
  simp [dot,localRow,add_mul,Finset.sum_add_distrib,ite_mul]

theorem expand (x : ι → ℝ) (p : κ → ℝ) (i : ι) :
    D.update x p i = dot (D.G i) D.c +
      (dot (D.localRow i) x + dot (D.params i) p + dot (D.G i) (D.rem x p)) := by
  have hf : D.F x p = D.c + ((linear D.A) x) + (fun k => dot (D.B k) p) + D.rem x p := by
    ext j
    change _ = D.c j + dot (D.A j) x + dot (D.B j) p + D.rem x p j
    unfold rem
    ring
  unfold update
  rw [hf,dot_add,dot_add,dot_add,row_id,combine (D.G i) D.B]
  unfold params
  ring

variable {D} {q : ℝ} {x y : ι → ℝ} {p r : κ → ℝ}

theorem Good.rad_nonneg (g : D.Good q) (i : ι) : 0 ≤ D.rad i := by
  have c (α : Type) : cube (0 : α → ℝ) := by simp [cube]
  exact (abs_nonneg _).trans (g.error (c ι) (c κ) i)

theorem Good.local_bound (g : D.Good q) (i : ι) : mass (D.localRow i) ≤ q := by
  refine le_trans ?_ (g.rows i)
  have hp : 0 ≤ mass (D.params i) := Finset.sum_nonneg fun _ _ => abs_nonneg _
  have he : 0 ≤ D.cost i :=
    Finset.sum_nonneg fun j _ => mul_nonneg (abs_nonneg _) (g.rad_nonneg j)
  unfold bound weight
  linarith only [hp,he,abs_nonneg (dot (D.G i) D.c)]

theorem Good.into (g : D.Good q) (hx : cube x) (hp : cube p) (i : ι) :
    |D.update x p i| ≤ q := by
  rw [expand]
  apply le_trans _ (g.rows i)
  refine (abs_add_le _ _).trans (add_le_add le_rfl ?_)
  refine (abs_add_le _ _).trans (add_le_add ?_ ?_)
  · apply (abs_add_le _ _).trans
    exact add_le_add (by simpa using mass_bound (D.localRow i) hx)
      (by simpa using mass_bound (D.params i) hp)
  · simpa only [cost,mul_one] using dot_bound (x := D.rem x p) (d := 1) (r := D.rad)
      (D.G i) (fun j => by simpa using g.error hx hp j)

theorem Good.contract (g : D.Good q) (hx : cube x) (hp : cube p) (hy : cube y) (hr : cube r)
    (d : ℝ) (hd : 0 ≤ d) (hxy : ∀ j, |x j - y j| ≤ d) (hpr : ∀ j, |p j - r j| ≤ d)
    (i : ι) : |D.update x p i - D.update y r i| ≤ q*d := by
  have hw : D.weight i ≤ q := (le_add_of_nonneg_left (abs_nonneg _)).trans (g.rows i)
  rw [expand,expand,add_sub_add_left_eq_sub,add_sub_add_comm,add_sub_add_comm,← dot_sub,← dot_sub,
      ← dot_sub]
  apply le_trans _ (mul_le_mul_of_nonneg_right hw hd)
  rw [weight,add_mul,add_mul]
  refine (abs_add_le _ _).trans (add_le_add ?_ ?_)
  · exact (abs_add_le _ _).trans
      (add_le_add (mass_bound (D.localRow i) (x := x-y) hxy)
                  (mass_bound (D.params i) (x := p-r) hpr))
  · exact dot_bound (x := D.rem x p - D.rem y r) (r := D.rad) (D.G i)
      (g.variation hx hp hy hr d hd hxy hpr)

theorem Good.nominal (g : D.Good q) :
    Function.Injective ((linear D.G).comp (linear D.A)) := by
  apply LinearMap.ker_eq_bot.mp
  apply LinearMap.ker_eq_bot'.mpr
  intro z hz
  by_contra nz
  have pos : 0 < ‖z‖ := norm_pos_iff.mpr nz
  have nonneg : 0 ≤ q := by
    obtain ⟨i⟩ := Classical.byContradiction (fun e : ¬ Nonempty ι =>
      nz (funext fun j => (e ⟨j⟩).elim))
    exact (Finset.sum_nonneg (fun _ _ => abs_nonneg _)).trans (g.local_bound i)
  have h : ‖z‖ ≤ q*‖z‖ := by
    refine (pi_norm_le_iff_of_nonneg (mul_nonneg nonneg pos.le)).mpr fun i => ?_
    have eq : dot (D.localRow i) z = z i := by
      rw [D.row_id]
      change z i + ((linear D.G).comp (linear D.A) z) i = z i
      rw [hz,Pi.zero_apply,add_zero]
    rw [Real.norm_eq_abs,← eq]
    apply le_trans _ (mul_le_mul_of_nonneg_right (g.local_bound i) pos.le)
    exact mass_bound _ (fun j => by simpa only [Real.norm_eq_abs] using norm_le_pi_norm z j)
  exact (mul_lt_of_lt_one_left pos g.small).not_ge h

theorem Good.nonsingular (g : D.Good q) : Function.Bijective (linear D.G) := by
  have onto := LinearMap.injective_iff_surjective.mp g.nominal
  have ontoG : Function.Surjective (linear D.G) := fun z => by
    obtain ⟨x,hx⟩ := onto z
    exact ⟨_,hx⟩
  exact ⟨LinearMap.injective_iff_surjective.mpr ontoG,ontoG⟩

theorem Good.fixed (g : D.Good q) (he : D.update x p = x) : D.F x p = 0 := by
  apply g.nonsingular.1
  rw [map_zero]
  ext i
  have h : x i + dot (D.G i) (D.F x p) = x i := congrFun he i
  exact add_left_cancel (h.trans (add_zero _).symm)

end Data
end HHShooting

#print axioms HHShooting.Data.Good.nonsingular
#print axioms HHShooting.Data.Good.into
#print axioms HHShooting.Data.Good.contract
#print axioms HHShooting.Data.Good.fixed

````

### `formal/StepSigns.lean`

````lean
<!-- R7 formal/StepSigns.lean 3871 ee13f39ca596ff5e986442ddd1190000445b1080bdc953811ebc9044465472fd -->
import Packet

/-!
# Integer comparisons with u = 9/2 on a 1/16 ms interval

Inside the tube, a voltage sign excludes any section contact. Near
the section use a speed sign and, on ascending pieces, the actual
departure or a strict endpoint sign. No crossing is inferred from samples.
-/
namespace HHTrial
open Set HHPacked

def axis (p : Packet) := p.y.u.headD 0
def delta (p : Packet) := mass p.y.u.tail + p.b.u
def rising (p : Packet) := 9*S ≤ 128*((prime p.y.u).headD 0 - mass (prime p.y.u).tail)
instance (p : Packet) : Decidable (rising p) := by unfold rising; infer_instance
def sides (p : Packet) : Bool :=
  decide (9*S < 2*(axis p - delta p) ∨ 2*(axis p + delta p) < 9*S ∨
    128*((prime p.y.u).headD 0 + mass (prime p.y.u).tail) < -S ∨
    (rising p ∧ (2*axis p = 9*S ∨ 9*S ≤ 2*(axis p - p.b.u) ∨
      2*(p.y.u.sum + p.b.u) < 9*S)))
def last (p : Packet) : Bool :=
  decide (rising p ∧ 2*(axis p + p.b.u) < 9*S ∧ 9*S < 2*(p.y.u.sum - p.b.u))

theorem curve_one (u : P) : curve 1 u = (u.sum : ℝ) := by
  induction u with
  | nil => simp [curve]
  | cons _ _ ih => simp [curve,ih]

theorem finishP (u : P) : atP u (1/16) = (u.sum:ℝ) / (S:ℝ) := by
  unfold atP
  rw [show ((1:ℝ)/16)*16 = 1 by norm_num,curve_one]

theorem scaled {x y r : ℝ} (h : |x - y/S| < r/S) :
    y - r < x*S ∧ x*S < y + r := by
  rw [abs_lt] at h
  have k : x - y/S = (x*S - y)/S := by rw [sub_div,mul_div_cancel_right₀ _ pos.ne']
  rw [k,← neg_div] at h
  exact ⟨by linarith only [(div_lt_div_iff_of_pos_right pos).mp h.1],
    by linarith only [(div_lt_div_iff_of_pos_right pos).mp h.2]⟩

variable {p : Packet} {s x : ℝ}

theorem early (hx : |x - atP p.y.u 0| < (p.b.u:ℝ)/S) :
    ((axis p - p.b.u : ℤ):ℝ) < x*S ∧ x*S < ((axis p + p.b.u : ℤ):ℝ) := by
  rw [zero] at hx
  simpa only [Int.cast_add,Int.cast_sub,axis] using scaled hx

theorem late (hx : |x - atP p.y.u (1/16)| < (p.b.u:ℝ)/S) :
    ((p.y.u.sum - p.b.u : ℤ):ℝ) < x*S ∧ x*S < ((p.y.u.sum + p.b.u : ℤ):ℝ) := by
  rw [finishP] at hx
  simpa only [Int.cast_add,Int.cast_sub] using scaled hx

theorem span (hs : s ∈ Icc (0:ℝ) (1/16)) (hx : |x - atP p.y.u s| < (p.b.u:ℝ)/S) :
    ((axis p - delta p : ℤ):ℝ) < x*S ∧ x*S < ((axis p + delta p : ℤ):ℝ) := by
  unfold atP at hx
  have hy := scaled hx
  have k := abs_le.mp (approx p.y.u hs)
  simp only [axis,delta,Int.cast_add,Int.cast_sub]
  constructor <;> linarith only [hy.1,hy.2,k.1,k.2]

theorem above {a : ℤ} (h : 9*S ≤ 2*a) (k : (a:ℝ) < x*S) : 0 < x-9/2 := by
  have q : 9*(S:ℝ) ≤ 2*(a:ℝ) := by exact_mod_cast h
  exact sub_pos.mpr ((mul_lt_mul_iff_left₀ pos).mp (by linarith only [q,k]))

theorem below {a : ℤ} (h : 2*a < 9*S) (k : x*S < a) : x-9/2 < 0 := by
  have q : 2*(a:ℝ) < 9*(S:ℝ) := by exact_mod_cast h
  exact sub_neg.mpr ((mul_lt_mul_iff_left₀ pos).mp (by linarith only [q,k]))

theorem up (h : rising p) (hs : s ∈ Icc (0:ℝ) (1/16))
    (hx : |x - dP p.y.u s| ≤ 1/8) : 1 ≤ x := by
  have hr : 9*(S:ℝ) ≤ 128*((((prime p.y.u).headD 0):ℝ) - mass (prime p.y.u).tail) := by
    unfold rising at h
    exact_mod_cast h
  have k := (abs_le.mp (approx (prime p.y.u) hs)).1
  have bound : 9/8 ≤ dP p.y.u s :=
    (le_div_iff₀ pos).mpr (by linarith only [hr,k])
  linarith only [bound,(abs_le.mp hx).1]

theorem down (h : 128*((prime p.y.u).headD 0 + mass (prime p.y.u).tail) < -S)
    (hs : s ∈ Icc (0:ℝ) (1/16)) (hx : |x - dP p.y.u s| ≤ 1/8) : x < 0 := by
  have hr : 128*((((prime p.y.u).headD 0):ℝ) + mass (prime p.y.u).tail) < -(S:ℝ) := by
    exact_mod_cast h
  have k := (abs_le.mp (approx (prime p.y.u) hs)).2
  have bound : dP p.y.u s < -(1/8) :=
    (div_lt_iff₀ pos).mpr (by linarith only [hr,k])
  linarith only [bound,(abs_le.mp hx).2]

end HHTrial
#print axioms HHTrial.span
#print axioms HHTrial.up
#print axioms HHTrial.down

````

### `formal/TestTools.lean`

````lean
<!-- R7 formal/TestTools.lean 842 ad72bdb6f79bbd6bcb62cd45ff2e84a176ca234ab25fdd53bc154bf7223ac704 -->
import Audit

namespace HHTrial
open HHPacked

theorem limit {e : HHPacked.Expr} {D T : ℤ} {t r : ℝ} (hD : 0 < D) (hT : 0 < T)
    (ht : t ∈ Set.Icc (0:ℝ) (1/16)) (ok : small e (T/D) = true)
    (eq : e.value (t*16) = (T:ℝ)*r) : |r| ≤ 1/(D:ℝ) := by
  have h := small_sound ok ht
  have tp : (0:ℝ) < T := by exact_mod_cast hT
  have dp : (0:ℝ) < D := by exact_mod_cast hD
  rw [eq,abs_mul,abs_of_pos tp] at h
  apply le_of_mul_le_mul_left _ tp
  apply h.trans
  rw [← mul_div_assoc,mul_one,le_div_iff₀ dp]
  exact_mod_cast (Int.ediv_mul_le T hD.ne')

theorem mass_le {a : P} {n : ℤ} (h : HHPacked.mass a ≤ n*S) {t : ℝ}
    (ht : t ∈ Set.Icc (0:ℝ) (1/16)) : |atP a t| ≤ (n:ℝ) := by
  rw [atP,abs_div,abs_of_pos pos,div_le_iff₀ pos]
  exact (curve_bound (unit ht) _).trans (by exact_mod_cast h)
end HHTrial

````

### `formal/TightBound.lean`

````lean
<!-- R7 formal/TightBound.lean 4870 55e15eea932490b98b6bd2d09fa4f419c2cd96927683b5b9bf8ff9f371a231f3 -->
import TightEnvelope
import EnvelopeBound

/-! # Conductance and sodium bounds in physical units -/
noncomputable section
namespace HHTrial.Tight
open Set HHField

def damping (y : Q P) : ℝ :=
  120*(lEdge y.m)^3*lEdge y.h + 36*(lEdge y.n)^4 + 3/10

structure SharpEnv (p : Packet) : Prop where
  small : ∀ i, 0 < p.a.real i ∧ p.a.real i ≤ p.b.real i ∧ p.b.real i ≤ 1/1000
  u : -3 ≤ lEdge p.y.u ∧ rEdge p.y.u ≤ 14
  m : 0 ≤ lEdge p.y.m ∧ rEdge p.y.m ≤ 21/100
  n : 0 ≤ lEdge p.y.n ∧ rEdge p.y.n ≤ 1/2
  h : 0 ≤ lEdge p.y.h ∧ rEdge p.y.h ≤ 45/100
  slope0 : boost p.y p.b.real - damping p.y*p.a.real 0 + tol p < 16*(p.b.real 0-p.a.real 0)
  slope1 : ((5+22*rEdge p.y.m)/100)*p.b.real 0 - 198/100*p.a.real 1 + tol p < 16*(p.b.real 1-p.a.real 1)
  slope2 : (1/100)*p.b.real 0 + tol p < 16*(p.b.real 2-p.a.real 2)
  slope3 : (14/1000)*p.b.real 0 + tol p < 16*(p.b.real 3-p.a.real 3)

private theorem scale {a b : ℤ} (h : 0 < a ∧ a ≤ b ∧ 1000*b ≤ S) :
    0 < (a:ℝ)/S ∧ (a:ℝ)/S ≤ (b:ℝ)/S ∧ (b:ℝ)/S ≤ 1/1000 := by
  refine ⟨div_pos (by exact_mod_cast h.1) pos, div_le_div_of_nonneg_right
    (by exact_mod_cast h.2.1) pos.le,?_⟩
  rw [div_le_div_iff₀ pos (by norm_num),one_mul,mul_comm]
  exact_mod_cast h.2.2

private theorem boost_scale (y : Q P) (b : Q ℤ) :
    boost y b.real = (vRate y b : ℝ) / (S:ℝ)^5 := by
  unfold boost rEdge lEdge vRate
  change 360*((upperP y.m : ℝ)/S)^2*((upperP y.h : ℝ)/S)*
    (115-(lowerP y.u : ℝ)/S)*((b.m : ℝ)/S) +
    144*((upperP y.n : ℝ)/S)^3*(12+(upperP y.u : ℝ)/S)*((b.n : ℝ)/S) +
    120*((upperP y.m : ℝ)/S)^3*(115-(lowerP y.u : ℝ)/S)*((b.h : ℝ)/S) = _
  push_cast
  have hn := pos.ne'
  field_simp


private theorem damp_scale (y : Q P) :
    damping y = (lowDamp y : ℝ) / (S:ℝ)^4 + 3/10 := by
  unfold damping lEdge lowDamp
  push_cast
  have hn := pos.ne'
  field_simp

private theorem slope0 {p : Packet} (hd : 0 < p.D)
    (h : 10*(vRate p.y p.b*p.D + 10^7*S^5) <
      160*(p.b.u-p.a.u)*S^4*p.D + (10*lowDamp p.y + 3*S^4)*p.a.u*p.D) :
    boost p.y p.b.real - damping p.y*p.a.real 0 + tol p < 16*(p.b.real 0-p.a.real 0) := by
  rw [boost_scale,damp_scale,tol]
  change (vRate p.y p.b:ℝ)/(S:ℝ)^5 - ((lowDamp p.y:ℝ)/(S:ℝ)^4+3/10)*((p.a.u:ℝ)/S) +
    10^7/(p.D:ℝ) < 16*((p.b.u:ℝ)/S-(p.a.u:ℝ)/S)
  have pd : (0:ℝ) < p.D := by exact_mod_cast hd
  have ps := pos
  have w : 10*((vRate p.y p.b:ℝ)*p.D + 10^7*(S:ℝ)^5) <
      160*((p.b.u:ℝ)-p.a.u)*(S:ℝ)^4*p.D + (10*(lowDamp p.y : ℝ)+3*(S:ℝ)^4)*p.a.u*p.D :=
    by exact_mod_cast h
  field_simp
  linarith only [w]

private theorem slope1 {p : Packet} (hd : 0 < p.D)
    (h : ((5*S+22*upperP p.y.m)*p.b.u-198*S*p.a.m)*p.D + 100*10^7*S^2 <
      1600*(p.b.m-p.a.m)*S*p.D) :
    ((5+22*rEdge p.y.m)/100)*p.b.real 0 - 198/100*p.a.real 1 + tol p <
      16*(p.b.real 1-p.a.real 1) := by
  change ((5+22*((upperP p.y.m:ℝ)/S))/100)*((p.b.u:ℝ)/S)-198/100*((p.a.m:ℝ)/S) +
    10^7/(p.D:ℝ) < 16*((p.b.m:ℝ)/S-(p.a.m:ℝ)/S)
  have pd : (0:ℝ) < p.D := by exact_mod_cast hd
  have ps := pos
  have w : ((5*(S:ℝ)+22*(upperP p.y.m:ℝ))*p.b.u-198*(S:ℝ)*p.a.m)*p.D +
      100*10^7*(S:ℝ)^2 < 1600*((p.b.m:ℝ)-p.a.m)*(S:ℝ)*p.D := by exact_mod_cast h
  field_simp
  linarith only [w]

private theorem slope2 {p : Packet} (hd : 0 < p.D)
    (h : p.b.u*p.D + 100*10^7*S < 1600*(p.b.n-p.a.n)*p.D) :
    (1/100)*p.b.real 0 + tol p < 16*(p.b.real 2-p.a.real 2) := by
  change 1/100*((p.b.u:ℝ)/S) + 10^7/(p.D:ℝ) <
    16*((p.b.n:ℝ)/S-(p.a.n:ℝ)/S)
  have pd : (0:ℝ) < p.D := by exact_mod_cast hd
  have ps := pos
  have w : (p.b.u:ℝ)*p.D + 100*10^7*(S:ℝ) < 1600*((p.b.n:ℝ)-p.a.n)*p.D :=
    by exact_mod_cast h
  field_simp
  linarith only [w]

private theorem slope3 {p : Packet} (hd : 0 < p.D)
    (h : 14*p.b.u*p.D + 1000*10^7*S < 16000*(p.b.h-p.a.h)*p.D) :
    (14/1000)*p.b.real 0 + tol p < 16*(p.b.real 3-p.a.real 3) := by
  change 14/1000*((p.b.u:ℝ)/S) + 10^7/(p.D:ℝ) <
    16*((p.b.h:ℝ)/S-(p.a.h:ℝ)/S)
  have pd : (0:ℝ) < p.D := by exact_mod_cast hd
  have ps := pos
  have w : 14*(p.b.u:ℝ)*p.D + 1000*10^7*(S:ℝ) < 16000*((p.b.h:ℝ)-p.a.h)*p.D :=
    by exact_mod_cast h
  field_simp
  linarith only [w]


theorem tight_sound {p : Packet} {a b : Q ℤ} (old : envOK p = true)
    (e : envTightOK p a b = true) : SharpEnv (shrink p a b) := by
  have base := env_sound old
  simp only [envOK,Bool.and_eq_true,decide_eq_true_eq] at old
  have hd : 0 < p.D := old.1.1.1.1.1.1.1.1.1
  simp only [envTightOK,Bool.and_eq_true,decide_eq_true_eq] at e
  rcases e with ⟨⟨⟨⟨h,u⟩,m⟩,n⟩,l⟩
  let q := shrink p a b
  exact ⟨fun i => scale (h i),base.u,base.m,base.n,base.h,slope0 (p:=q) hd u,
    slope1 (p:=q) hd m, slope2 (p:=q) hd n,slope3 (p:=q) hd l⟩

end HHTrial.Tight
#print axioms HHTrial.Tight.tight_sound

````

### `formal/TightEnvelope.lean`

````lean
<!-- R7 formal/TightEnvelope.lean 922 856d947e96ffaa3cf60d7b59e443113546dcf42082a4e6f5546f27db8f7e3ce0 -->
import Envelope

/-!
# Tighter error budget on the same trajectory

Replace only the initial and final errors. Keep the original polynomial
data and defect tolerances, while retaining the conductance loss and
using the sharper dependence of the sodium gate on voltage.
-/
namespace HHTrial

def lowDamp (y : Q P) : ℤ :=
  120*(lowerP y.m)^3*lowerP y.h + 36*(lowerP y.n)^4

def envTightOK (p : Packet) (a b : Q ℤ) : Bool :=
  let y := p.y
  let d := p.D
  decide (∀ i, 0 < a.get i ∧ a.get i ≤ b.get i ∧ 1000 * b.get i ≤ S) &&
  decide (10*(vRate y b*d + 10^7*S^5) <
    160*(b.u-a.u)*S^4*d + (10*lowDamp y + 3*S^4)*a.u*d) &&
  decide (((5*S+22*upperP y.m)*b.u-198*S*a.m)*d + 100*10^7*S^2 < 1600*(b.m-a.m)*S*d) &&
  decide (b.u*d + 100*10^7*S < 1600*(b.n-a.n)*d) &&
  decide (14*b.u*d + 1000*10^7*S < 16000*(b.h-a.h)*d)

def shrink (p : Packet) (a b : Q ℤ) : Packet := { p with a := a, b := b }

end HHTrial

````

### `formal/TightPhysical.lean`

````lean
<!-- R7 formal/TightPhysical.lean 6706 d4e394a785db7c4638a6de89c1fa28d6b0575656b299898aedaa007b72bac745 -->
import TightBound
import TightSodium
import GateFace

/-!
# From verified polynomial defects to the true four-dimensional trajectory

For any solution starting inside the first error box, use the signed face
estimate at the first possible escape. The voltage-speed conclusion is
absolute and uses the full diagonal bound.
-/
noncomputable section
namespace HHTrial.Tight
open Set HHField HHError

private structure Pair (p : Packet) (x y : State) : Prop where
  near : ∀ i, |x i - y i| ≤ p.b.real i
  xu : -3 ≤ x 0 ∧ x 0 ≤ 14
  yu : -3 ≤ y 0 ∧ y 0 ≤ 14
  ym : 0 ≤ y 1 ∧ y 1 ≤ 21/100
  yn : 0 ≤ y 2 ∧ y 2 ≤ 1
  yh : 0 ≤ y 3 ∧ y 3 ≤ 45/100
  mp : 0 ≤ x 1
  hp : 0 ≤ x 3
  ml : lEdge p.y.m ≤ x 1
  nl : lEdge p.y.n ≤ x 2
  hl : lEdge p.y.h ≤ x 3
  mx : peak (x 1) (y 1) ≤ rEdge p.y.m
  nx : peak (x 2) (y 2) ≤ rEdge p.y.n
  hx : peak (x 3) (y 3) ≤ rEdge p.y.h
  v : |115-y 0| ≤ 115-lEdge p.y.u
  k : |y 0+12| ≤ 12+rEdge p.y.u

private theorem pair_peak {x y u l : ℝ} (hl : 0 ≤ l) (hx : l ≤ x ∧ x ≤ u)
    (hy : l ≤ y ∧ y ≤ u) : peak x y ≤ u := by
  unfold peak
  rw [abs_of_nonneg (hl.trans hx.1), abs_of_nonneg (hl.trans hy.1)]
  exact max_le hx.2 hy.2

variable {p : Packet} {x y : State}

private theorem pair (env : SharpEnv p) {s : ℝ} (hs : s ∈ Icc (0:ℝ) (1/16))
    (near : ∀ i, |x i - p.ref s i| ≤ p.b.real i) : Pair p x (p.ref s) := by
  have X (i : Fin 4) : lEdge (p.y.get i) ≤ x i ∧ x i ≤ rEdge (p.y.get i) :=
    on_range (p.y.get i) hs ((near i).trans (env.small i).2.2)
  have Y (i : Fin 4) : lEdge (p.y.get i) ≤ p.ref s i ∧ p.ref s i ≤ rEdge (p.y.get i) :=
    on_range (p.y.get i) hs (by simp [Packet.ref])
  have yu : -3 ≤ p.ref s 0 ∧ p.ref s 0 ≤ 14 :=
    ⟨env.u.1.trans (Y 0).1, (Y 0).2.trans env.u.2⟩
  refine ⟨near,⟨env.u.1.trans (X 0).1,(X 0).2.trans env.u.2⟩,yu,
    ⟨env.m.1.trans (Y 1).1,(Y 1).2.trans env.m.2⟩,
    ⟨env.n.1.trans (Y 2).1,(Y 2).2.trans (env.n.2.trans (by norm_num))⟩,
    ⟨env.h.1.trans (Y 3).1,(Y 3).2.trans env.h.2⟩,
    env.m.1.trans (X 1).1,env.h.1.trans (X 3).1,(X 1).1,(X 2).1,(X 3).1,
    pair_peak env.m.1 (X 1) (Y 1),pair_peak env.n.1 (X 2) (Y 2),
    pair_peak env.h.1 (X 3) (Y 3),?_,?_⟩
  · rw [abs_of_nonneg (by linarith only [yu.2] : 0 ≤ 115 - p.ref s 0)]
    exact sub_le_sub_left (Y 0).1 _
  · rw [abs_of_nonneg (by linarith only [yu.1] : 0 ≤ p.ref s 0 + 12), add_comm]
    exact add_le_add le_rfl (Y 0).2

private theorem diagonal (env : SharpEnv p) (r : Pair p x y) :
    120*(rEdge p.y.m)^3*rEdge p.y.h+36*(rEdge p.y.n)^4+3/10 ≤ 5 := by
  have a := (peak_nn _ _).trans r.mx
  have b := (peak_nn _ _).trans r.nx
  have c := (peak_nn _ _).trans r.hx
  have m := env.m.2
  have n := env.n.2
  have h := env.h.2
  apply le_trans (b := (120*(21/100:ℝ)^3*(45/100)+36*(1/2:ℝ)^4+3/10))
  · gcongr
  · norm_num

private theorem damp_lower (env : SharpEnv p) (r : Pair p x y) :
    damping p.y ≤ 120*(x 1)^3*(x 3)+36*(x 2)^4+3/10 := by
  have a := env.m.1
  have b := env.n.1
  have c := env.h.1
  have l := r.ml
  have m := r.nl
  have n := r.hl
  have h := r.mp
  have k := r.hp
  have j := b.trans m
  unfold damping
  gcongr

private theorem damp_upper (env : SharpEnv p) (r : Pair p x y) :
    damping p.y ≤ 5 := by
  have a := env.m.1
  have b := env.n.1
  have c := env.h.1
  have h := (peak_nn _ _).trans r.hx
  have j := (peak_nn _ _).trans r.nx
  have k := (peak_nn _ _).trans r.mx
  have m := r.ml.trans ((le_abs_self _).trans ((peak_left _ _).trans r.mx))
  have n := r.nl.trans ((le_abs_self _).trans ((peak_left _ _).trans r.nx))
  have l := r.hl.trans ((le_abs_self _).trans ((peak_left _ _).trans r.hx))
  unfold damping
  apply le_trans _ (diagonal env r)
  gcongr

private theorem speed {J : ℝ} {v : State} (env : SharpEnv p) (r : Pair p x y)
    (ok : |field J y 0 - v 0| ≤ tol p) : |field J x 0 - v 0| ≤ 1/8 := by
  have z : |field J x 0 - field J y 0| ≤
      (120*(rEdge p.y.m)^3*rEdge p.y.h+36*(rEdge p.y.n)^4+3/10)*p.b.real 0 +
      boost p.y p.b.real := vabs r.near r.mx r.nx r.hx r.v r.k
  obtain ⟨a,b,c⟩ := env.small 0
  have d := mul_le_mul_of_nonneg_right (diagonal env r) (a.le.trans b)
  refine (abs_sub_le _ (field J y 0) _).trans ((add_le_add z ok).trans ?_)
  have loss := mul_le_mul_of_nonneg_right (damp_upper env r) a.le
  linarith only [d,a,c,env.slope0,loss]

private theorem outward {J : ℝ} {v : State} (env : SharpEnv p) (r : Pair p x y)
    (ok : ∀ i, |field J y i - v i| ≤ tol p) (i : Fin 4) (σ : ℝ) (hs : |σ| = 1)
    (dir : p.a.real i ≤ σ*(x i-y i)) :
    σ*(field J x i - v i) < 16*(p.b.real i - p.a.real i) := by
  have active := (env.small i).1.le.trans dir
  have charge : σ*(field J y i - v i) ≤ tol p := by
    apply (le_abs_self _).trans
    rw [abs_mul,hs,one_mul]
    exact ok i
  rw [← sub_add_sub_cancel (field J x i) (field J y i) (v i),mul_add]
  apply lt_of_le_of_lt (add_le_add le_rfl charge)
  have rates := HHError.gates (J := J) hs r.near r.xu r.yu r.ym r.yn r.yh
  fin_cases i
  · exact lt_of_le_of_lt (add_le_add
      (vloss (J := J) hs r.near (env.small 0).1.le dir r.mx r.nx r.hx r.v r.k r.mp r.hp
        (damp_lower env r)) le_rfl) env.slope0
  · have high : y 1 ≤ rEdge p.y.m := (le_abs_self _).trans ((peak_right _ _).trans r.mx)
    exact lt_of_le_of_lt (add_le_add
      (mface (J := J) hs r.near (env.small 1).1.le dir r.xu r.yu r.ym high) le_rfl) env.slope1
  · exact lt_of_le_of_lt (add_le_add (rates.2.1 active) le_rfl) env.slope2
  · exact lt_of_le_of_lt (add_le_add (rates.2.2 active) le_rfl) env.slope3

theorem from_env {p : Packet} (env : SharpEnv p)
    (ok : ∀ t ∈ Icc (0:ℝ) (1/16), ∀ i, |field HH26.J0 (p.ref t) i - p.vel t i| ≤
      10^7/(p.D:ℝ)) : Accurate p := by
  intro X init der
  have close := HHError.compare (a := p.a.real) (b := p.b.real)
    (e := fun s => X s - p.ref s) (g := fun s => field HH26.J0 (X s) - p.vel s)
    (fun i => ⟨(env.small i).1,(env.small i).2.1⟩) init
    (fun s hs i => (der s hs i).sub (derivP (p.y.get i) s))
    (fun s hs near => outward env (pair env hs near) (ok s hs))
  intro s hs
  have bounds : ∀ i, |X s i - p.ref s i| < p.b.real i := close s hs
  exact ⟨bounds,speed env (pair env hs fun i => (bounds i).le) (ok s hs 0)⟩

end HHTrial.Tight

namespace HHTrial
open Set HHField

theorem physicalTight {p : Packet} {a b : Q ℤ} (old : envOK p = true)
    (e : envTightOK p a b = true)
    (ok : ∀ t ∈ Icc (0:ℝ) (1/16), ∀ i, |field HH26.J0 (p.ref t) i - p.vel t i| ≤
      10^7/(p.D:ℝ)) : Accurate {p with a:=a, b:=b} :=
  Tight.from_env (Tight.tight_sound old e) ok

end HHTrial
#print axioms HHTrial.physicalTight

````

### `formal/TightSodium.lean`

````lean
<!-- R7 formal/TightSodium.lean 1883 2deb0c31ae8218cf2ca35a864e5ded1afd95ec5464ca22c3fedc95591cd6b385 -->
import ExtraFace

/-! # Inward sodium slope on a positive-activation region -/
namespace HHError
open HHField Real

private theorem bm_high {u : ℝ} (hu : -3 ≤ u) : |bm u| ≤ 24/5 := by
  have exp_upper := HHRates.tangent 0 (1/6)
  rw [exp_zero] at exp_upper
  have h := exp_le_exp.mpr (show -u/18 ≤ 1/6 by linarith only [hu])
  unfold bm
  rw [abs_of_pos (by positivity)]
  linarith only [exp_upper,h]

theorem mface {J : ℝ} {x y b : State} {σ a M : ℝ}
    (hs : |σ|=1) (near : ∀ i, |x i - y i| ≤ b i) (ha : 0 ≤ a)
    (dir : a ≤ σ*(x 1-y 1)) (xu : -3 ≤ x 0 ∧ x 0 ≤ 14) (yu : -3 ≤ y 0 ∧ y 0 ≤ 14)
    (m : 0 ≤ y 1 ∧ y 1 ≤ 21/100) (hm : y 1 ≤ M) :
    σ*(field J x 1 - field J y 1) ≤ ((5+22*M)/100)*b 0 - (198/100)*a := by
  let u := x 0
  let v := y 0
  have p : (1/20)*|1-y 1| + peak (bm u) (bm v)/18*|y 1| ≤ (5+22*M)/100 := by
    have limit : peak (bm u) (bm v) ≤ 24/5 := max_le (bm_high xu.1) (bm_high yu.1)
    rw [abs_of_nonneg (by linarith only [m.2] : 0 ≤ 1-y 1),abs_of_nonneg m.1]
    linarith only [mul_le_mul_of_nonneg_right limit m.1, m.1, hm]
  have off : σ*(gate (am u) (bm u) (y 1) - gate (am v) (bm v) (y 1)) ≤
      ((5+22*M)/100)*b 0 := by
    apply (le_abs_self _).trans
    rw [abs_mul,hs,one_mul]
    have est := gate_lip (y 1) (y 1) (am_sharp xu.2 yu.2) (bm_lip u v)
    rw [sub_self,abs_zero,mul_zero,add_zero] at est
    exact est.trans (mul_le_mul p (near 0) (abs_nonneg _) (by linarith only [hm,m.1]))
  have damping : 198/100 ≤ am u + bm u :=
    le_trans (by norm_num : (198:ℝ)/100 ≤ 99/50) (HHBox.m_rate u)
  have loss := mul_le_mul damping dir ha ((by norm_num : (0:ℝ) ≤ 198/100).trans damping)
  refine le_trans ?_ (sub_le_sub off loss)
  change σ*(gate (am u) (bm u) (x 1)-gate (am v) (bm v) (y 1)) ≤ _
  unfold gate
  exact le_of_eq (by ring)
end HHError
#print axioms HHError.mface

````

### `formal/Tilt9.lean`

````lean
<!-- R7 formal/Tilt9.lean 4056 3cf29a3cbfc18658e12136d79948b8158faec18aa49b0c4d11d6cf5deb64a7ee -->
import Land9

/-!
# A central subcube of the ninth tilted transition

These are the exact local chart inequalities used in the tilted covering
argument, restricted to a very small subcube of launches. The exit faces
of the unit cube are not included.
-/

noncomputable section
namespace HHTrial
open HHHit HH26 HHSection Set

def sub9 (q : Y) : Prop :=
  |q.1| ≤ 1/10^57 ∧ |q.2.1| ≤ 1/10^57 ∧ |q.2.2| ≤ 1/10^57

theorem sub9_launch {q : Y} (h : sub9 q) : Patch 9 (tilt 9 q) := by
  let z : Y := (10^57*q.1,10^57*q.2.1,10^57*q.2.2)
  have mul {s : ℝ} (hs : |s| ≤ 1/10^57) : 10^57*s ∈ U := by
    apply abs_le.mp
    rw [abs_mul,abs_of_pos (show (0:ℝ) < 10^57 by norm_num)]
    linarith only [hs]
  have hz : z ∈ cube := ⟨mul h.1,mul h.2.1,mul h.2.2⟩
  have big : tilt 9 z ∈ region 9 :=
    patch_sub (by norm_num [Valid]) ⟨z,hz,rfl⟩
  obtain ⟨r,hr,e⟩ := big
  have eq := point_inj 9 e
  change r = expand 9 z at eq
  rw [eq] at hr
  obtain ⟨m,n,b⟩ := HH26.small hr
  have narrow (R : Y) (ne : |dot R (expand 9 z)| ≤ 1/10^10) :
      |dot R (expand 9 q)| < 1/(HHTrial.S:ℝ) := by
    have lin : dot R (expand 9 z) = 10^57*dot R (expand 9 q) := by
      simp only [dot,expand,z]; ring
    rw [lin,abs_mul,abs_of_pos (show (0:ℝ) < 10^57 by norm_num)] at ne
    norm_num [HHTrial.S] at ne ⊢
    linarith only [ne]
  refine ⟨rfl,?_⟩
  simp only [Prod.dist_eq,Real.dist_eq,max_lt_iff,tilt,point,add_sub_cancel_left]
  exact ⟨by change |(9:ℝ)/2 - 9/2| < _; rw [sub_self,abs_zero]; exact one_div_pos.mpr pos,
    narrow M m,narrow N n,narrow H b⟩

private theorem tiny {a b c : ℝ}
    (e : |a| *(5/10^21) + |b| *(2/10^21) + |c| *(2/10^21) < |determinant| *(5/10^8))
    {f g h : ℝ} (x : |f| < 5/10^21) (y : |g| < 2/10^21) (z : |h| < 2/10^21) :
    |(f*a + g*b + h*c)/determinant| < 5/10^8 := by
  rw [abs_div,div_lt_iff₀ (abs_pos.mpr nonzero),mul_comm _ |determinant|]
  apply lt_of_le_of_lt (abs_add_le _ _)
  apply lt_of_le_of_lt (add_le_add (abs_add_le _ _) le_rfl)
  rw [abs_mul,abs_mul,abs_mul]
  apply lt_of_le_of_lt _ e
  rw [mul_comm |a|,mul_comm |b|,mul_comm |c|]
  exact add_le_add (add_le_add (mul_le_mul_of_nonneg_right x.le (abs_nonneg _))
    (mul_le_mul_of_nonneg_right y.le (abs_nonneg _))) (mul_le_mul_of_nonneg_right z.le (abs_nonneg _))

set_option maxHeartbeats 2400000 in
theorem tiny_ten {x : State} (g : gateError x (center 10) 5 2 2) :
    |(inv 10 x).1| < 5/10^8 ∧ |(inv 10 x).2.1| < 5/10^8 ∧ |(inv 10 x).2.2| < 5/10^8 := by
  obtain ⟨m,n,h⟩ := g
  simp only [Int.cast_ofNat] at m n h
  refine ⟨tiny ?_ m n h,tiny ?_ m n h,tiny ?_ m n h⟩ <;>
    norm_num [determinant,cross,dot,M,N,H,row,val,HH26.S,B,abs_of_pos,abs_of_neg]

theorem tilted_ten {x : State} (h : gateError x (center 10) 5 2 2) :
    |ν 10 x| < 2/10^6 := by
  obtain ⟨a,b,c⟩ := tiny_ten h
  simp only [ν]
  rw [abs_div,div_lt_iff₀ (abs_pos.mpr (coeffs (by norm_num [Valid] : Valid 10)).1)]
  apply lt_of_le_of_lt (abs_sub _ _)
  apply lt_of_le_of_lt (add_le_add (abs_sub _ _) le_rfl)
  rw [abs_mul,abs_mul]
  apply lt_of_le_of_lt (add_le_add (add_le_add a.le
    (mul_le_mul_of_nonneg_left b.le (abs_nonneg _))) (mul_le_mul_of_nonneg_left c.le (abs_nonneg _)))
  simp only [α,β,γ,show (10:ℤ).toNat = 10 from rfl]
  norm_num [tilts]

def Central9 : Prop :=
  ∀ q, sub9 q → ∃ t, First (tilt 9 q) t ∧ |t-T 9| < eta ∧
    let y := inv 10 (flow J0 (tilt 9 q,t))
    |y.1 - 3/2*q.1| < 1/2 ∧ |y.2.1| < 1 ∧ |y.2.2| < 1

theorem subcube_nine {p : Packet} (h : Run 9 255 p) (acc : Accurate p) (ok : landing p = true) :
    Central9 := by
  intro q hq
  obtain ⟨r,_,f,_,g,k⟩ := uniform_nine h acc ok _ (sub9_launch hq)
  rw [f.value] at g
  obtain ⟨u,v,w⟩ := tiny_ten g
  refine ⟨r,f,k.trans (by norm_num [eta,val,B,HH26.S]),?_,v.trans (by norm_num),w.trans (by norm_num)⟩
  apply lt_of_le_of_lt (abs_sub _ _)
  rw [abs_mul,abs_of_pos (show (0:ℝ) < 3/2 by norm_num)]
  linarith only [u,hq.1]

end HHTrial
#print axioms HHTrial.subcube_nine
#print axioms HHTrial.tilted_ten

````

### `formal/TiltChart.lean`

````lean
<!-- R7 formal/TiltChart.lean 6118 1e7fe69e69131b8aa279dbc1b43e0ef72c71af6d240f198afdf8d651703859bd -->
import Geometry26

/-! # Tilted input charts in the 26-cycle boxes -/
noncomputable section
namespace HH26
open HHHit HHSection Set

def cross (u v : Y) : Y :=
  (u.2.1*v.2.2 - u.2.2*v.2.1, u.2.2*v.1 - u.1*v.2.2, u.1*v.2.1 - u.2.1*v.1)
def determinant : ℝ := dot M (cross N H)

def inv (i : ℤ) (x : State) : Y :=
  let z := x.2 - (center i).2
  let d := determinant
  ((z.1*(cross N H).1 + z.2.1*(cross H M).1 + z.2.2*(cross M N).1)/d,
    (z.1*(cross N H).2.1 + z.2.1*(cross H M).2.1 + z.2.2*(cross M N).2.1)/d,
    (z.1*(cross N H).2.2 + z.2.1*(cross H M).2.2 + z.2.2*(cross M N).2.2)/d)

theorem inv_cont (i : ℤ) : Continuous (inv i) := by unfold inv; fun_prop

set_option maxHeartbeats 800000 in
theorem nonzero : determinant ≠ 0 := by norm_num [determinant,cross,dot,M,N,H,row,val,S,B]

set_option maxHeartbeats 2500000 in
theorem point_inv (i : ℤ) {x : State} (v : x.1 = 9/2) : point i (inv i x) = x := by
  refine Prod.ext v.symm (Prod.ext ?_ (Prod.ext ?_ ?_)) <;>
    simp only [point,inv,Prod.fst_sub,Prod.snd_sub,dot] <;>
    have hn := nonzero <;> field_simp <;> simp only [determinant,dot,cross] <;> ring

theorem inv_point (i : ℤ) (q : Y) : inv i (point i q) = q :=
  point_inj i (point_inv i rfl)

def tilts : ℕ → ℤ × ℤ × ℤ
  | 0 => (45351540899,-22,1)
  | 1 => (45351540891,9,0)
  | 2 => (45351540575,494,0)
  | 3 => (45351530118,16364,26)
  | 4 => (45351184244,541250,878)
  | 5 => (45339744954,17901834,29071)
  | 6 => (44962011142,592069237,961967)
  | 7 => (-719280858,58762684960,31933383)
  | 8 => (37020919177,-138241316759,7216807333)
  | 9 => (41987095352,-43825190561,2330558251)
  | 10 => (44338617113,-12752258913,680458793)
  | 11 => (45059656225,-3643318795,194583433)
  | 12 => (45268349530,-1035949218,55342313)
  | 13 => (45327901545,-294175913,15716545)
  | 14 => (45344829323,-83505364,4461420)
  | 15 => (45349635838,-23701505,1266301)
  | 16 => (45351000191,-6727047,359407)
  | 17 => (45351387436,-1909279,102007)
  | 18 => (45351497345,-541892,28951)
  | 19 => (45351528539,-153800,8217)
  | 20 => (45351537393,-43651,2332)
  | 21 => (45351539906,-12389,661)
  | 22 => (45351540619,-3516,187)
  | 23 => (45351540821,-997,53)
  | 24 => (45351540879,-283,15)
  | 25 => (45351540895,-80,4)
  | _ => (0,0,0)

def α (i : ℤ) : ℝ := ((tilts i.toNat).1:ℝ)/10^12
def β (i : ℤ) : ℝ := ((tilts i.toNat).2.1:ℝ)/10^12
def γ (i : ℤ) : ℝ := ((tilts i.toNat).2.2:ℝ)/10^12

def expand (i : ℤ) (q : Y) : Y :=
  (α i*q.1 + β i*q.2.1 + γ i*q.2.2,q.2)
def tilt (i : ℤ) (q : Y) := point i (expand i q)
def patch (i : ℤ) := tilt i '' cube

def ν (i : ℤ) (x : State) :=
  let q := inv i x
  (q.1 - β i*q.2.1 - γ i*q.2.2) / α i

private theorem check : ∀ j : Fin 26, (tilts j.val).1 ≠ 0 ∧
    |(tilts j.val).1| + |(tilts j.val).2.1| + |(tilts j.val).2.2| < (10:ℤ)^12 := by
  decide +kernel

theorem coeffs {i : ℤ} (hi : Valid i) : α i ≠ 0 ∧ |α i| + |β i| + |γ i| < 1 := by
  unfold Valid at hi
  obtain ⟨a,b⟩ := check ⟨i.toNat,by omega⟩
  constructor
  · exact div_ne_zero (by exact_mod_cast a) (by norm_num)
  · rw [α,β,γ,abs_div,abs_div,abs_div,← add_div,← add_div,abs_of_pos (by norm_num : (0:ℝ) < 10^12),
      div_lt_one (by norm_num)]
    exact_mod_cast b

theorem tilt_cont (i : ℤ) : Continuous (tilt i) :=
  (point_cont i).comp (show Continuous (expand i) by unfold expand; fun_prop)

theorem nu_cont (i : ℤ) : Continuous (ν i) := by
  have := inv_cont i
  unfold ν
  fun_prop

theorem patch_compact (i : ℤ) : IsCompact (patch i) := by
  have h : IsCompact HHSection.U := isCompact_Icc
  exact (h.prod (h.prod h)).image (tilt_cont i)

private theorem mul_unit {x : ℝ} (hx : x ∈ U) (a : ℝ) : |a*x| ≤ |a| := by
  rw [abs_mul]
  exact mul_le_of_le_one_right (abs_nonneg _) (abs_le.mpr hx)

theorem patch_sub {i : ℤ} (hi : Valid i) : patch i ⊆ region i := by
  rintro x ⟨q,hq,rfl⟩
  refine ⟨expand i q,⟨abs_le.mp ?_,hq.2⟩,rfl⟩
  change |α i*q.1 + β i*q.2.1 + γ i*q.2.2| ≤ 1
  exact (abs_add_le _ _).trans ((add_le_add ((abs_add_le _ _).trans
    (add_le_add (mul_unit hq.1 _) (mul_unit hq.2.1 _))) (mul_unit hq.2.2 _)).trans
      (coeffs hi).2.le)

theorem read_tilt {i : ℤ} (hi : Valid i) (q : Y) : ν i (tilt i q) = q.1 := by
  simp only [ν,tilt,inv_point,expand]
  field_simp [(coeffs hi).1]
  ring

theorem restrict {i : ℤ} (hi : Valid i) {x : State} (hx : x ∈ region i)
    (hn : ν i x ∈ U) : x ∈ patch i := by
  obtain ⟨q,hq,rfl⟩ := hx
  refine ⟨(ν i (point i q),q.2),⟨hn,hq.2⟩,?_⟩
  apply congrArg (point i)
  refine Prod.ext ?_ rfl
  simp only [expand,ν,inv_point]
  field_simp [(coeffs hi).1]
  ring

private theorem sign {i : ℤ} (hi : Valid i) {x : State} (hx : x ∈ region i) :
    ((inv i x).1 = -1 → α i * ν i x ≤ - |α i|) ∧
    ((inv i x).1 = 1 → |α i| ≤ α i * ν i x) := by
  obtain ⟨q,hq,rfl⟩ := hx
  obtain ⟨a,b⟩ := coeffs hi
  have r := abs_le.mp (mul_unit hq.2.1 (β i))
  have s := abs_le.mp (mul_unit hq.2.2 (γ i))
  simp only [ν,inv_point,mul_div_cancel₀ _ a]
  constructor <;> intro e <;> linarith [r.1,r.2,s.1,s.2]

theorem strip_spans {i : ℤ} (hi : Valid i) {x y : State} (hx : x ∈ region i)
    (hy : y ∈ region i) (ends : HH.Ends (inv i x).1 (inv i y).1) :
    HH.Spans (ν i x) (ν i y) := by
  have one {u v : State} (hu : u ∈ region i) (hv : v ∈ region i)
      (l : (inv i u).1 = -1) (r : (inv i v).1 = 1) : HH.Spans (ν i u) (ν i v) := by
    have a := (sign hi hu).1 l
    have b := (sign hi hv).2 r
    rcases lt_or_gt_of_ne (coeffs hi).1 with neg|pos
    · rw [abs_of_neg neg] at a b
      exact Or.inr ⟨le_of_mul_le_mul_left (by linarith) (neg_pos.mpr neg),
        le_of_mul_le_mul_left (by linarith) (neg_pos.mpr neg)⟩
    · rw [abs_of_pos pos] at a b
      exact Or.inl ⟨le_of_mul_le_mul_left (by linarith) pos,le_of_mul_le_mul_left (by linarith) pos⟩
  rcases ends with ⟨l,r⟩|⟨r,l⟩
  · exact one hx hy l r
  · exact Or.symm (one hy hx l r)

end HH26
#print axioms HH26.point_inv
#print axioms HH26.strip_spans
#print axioms HH26.patch_sub

````

### `formal/Tilted.lean`

````lean
<!-- R7 formal/Tilted.lean 9692 a59fd0c593804d71f92d439231d660551788b96eb87eb5c7400f89791cb92917 -->
import TiltChart
import Return26
import Cover

/-!
# From tilted first-return bounds to a compact invariant set and entropy

The only dynamical estimates assumed in Tilted.chaos are the 27
TiltedEdge assertions. A path crossing the tilted patch is sent across
the full next box. Restrict twice by the intermediate value theorem,
first to the box, then to its tilted patch. The second restriction allows
either sign of α. This proof uses no derivative estimates for P or
uniqueness of the realized orbit for a prescribed path.
-/
noncomputable section
namespace HH26
open HHHit HHSection Set Function

def TiltedEdge (i j : ℤ) : Prop :=
  ∀ q ∈ cube, ∃ t, First (tilt i q) t ∧ |t-T i| < eta ∧
    let y := inv j (flow J0 (tilt i q,t))
    |y.1 - 3/2*q.1| < 1/2 ∧ |y.2.1| < 1 ∧ |y.2.2| < 1

def Tilted : Prop := ∀ i j, HH.Edge i j → TiltedEdge i j

private theorem valid {i j : ℤ} (e : HH.Edge i j) : Valid i ∧ Valid j := by
  unfold HH.Edge at e
  unfold Valid
  omega

private theorem successor {i : ℤ} (hi : Valid i) : ∃ j, HH.Edge i j := by
  unfold Valid at hi
  by_cases eq : i = 25
  · exact ⟨0,Or.inr (Or.inl ⟨eq,rfl⟩)⟩
  · exact ⟨i+1,Or.inl ⟨hi.1,by omega,rfl⟩⟩

namespace Tilted
variable (h : Tilted)
include h
variable {i j : ℤ} {x y : State}

theorem timing (hi : Valid i) (hx : x ∈ patch i) :
    First x (clock x) ∧ |clock x - T i| < eta := by
  obtain ⟨j,e⟩ := successor hi
  obtain ⟨q,hq,rfl⟩ := hx
  obtain ⟨t,ht,near,_⟩ := h i j e q hq
  rw [ht.time]
  exact ⟨ht,near⟩

theorem starts (hi : Valid i) : patch i ⊆ {x | Starts x} :=
  fun _ hx => starts_of_region hi (patch_sub hi hx) (h.timing hi hx).1

theorem target (e : HH.Edge i j) (hx : x ∈ patch i) :
    |(inv j (P x)).1 - 3/2*ν i x| < 1/2 ∧
    |(inv j (P x)).2.1| < 1 ∧ |(inv j (P x)).2.2| < 1 := by
  obtain ⟨q,hq,rfl⟩ := hx
  obtain ⟨t,ht,_,b⟩ := h i j e q hq
  rw [ht.value,read_tilt (valid e).1]
  exact b

theorem entry (e : HH.Edge i j) (hx : x ∈ patch i) (hx' : (inv j (P x)).1 ∈ U) :
    P x ∈ region j := by
  obtain ⟨_,b,c⟩ := h.target e hx
  exact ⟨inv j (P x),⟨hx',abs_le.mp b.le,abs_le.mp c.le⟩,point_inv j (h.timing (valid e).1 hx).1.hit⟩

theorem crosses (e : HH.Edge i j) (hx : x ∈ patch i) (hy : y ∈ patch i)
    (ends : HH.Ends (ν i x) (ν i y)) :
    HH.Spans (inv j (P x)).1 (inv j (P y)).1 := by
  obtain ⟨a,b⟩ := abs_lt.mp (h.target e hx).1
  obtain ⟨c,d⟩ := abs_lt.mp (h.target e hy).1
  rcases ends with ⟨l,r⟩|⟨r,l⟩
  · exact Or.inl ⟨by linarith only [b,l],by linarith only [c,r]⟩
  · exact Or.inr ⟨by linarith only [d,l],by linarith only [a,r]⟩

/-- Make the two consecutive restrictions and retain the tilted crossing. -/
theorem step (e : HH.Edge i j) {a b : ℝ} (hab : a ≤ b) {g : ℝ → State}
    (gc : ContinuousOn g (Icc a b)) (gm : MapsTo g (Icc a b) (patch i))
    (ends : HH.Ends (ν i (g a)) (ν i (g b))) :
    ∃ u w, a ≤ u ∧ u ≤ w ∧ w ≤ b ∧ ContinuousOn (P ∘ g) (Icc u w) ∧
      MapsTo (P ∘ g) (Icc u w) (patch j) ∧ HH.Ends (ν j (P (g u))) (ν j (P (g w))) := by
  obtain ⟨hi,hj⟩ := valid e
  have cp := (return_cont.mono (h.starts hi)).comp gc gm
  have sp := h.crosses e (gm (left_mem_Icc.mpr hab)) (gm (right_mem_Icc.mpr hab)) ends
  obtain ⟨l,r,al,lr,rb,ee,me⟩ :=
    HH.subcross hab ((inv_cont j).fst.comp_continuousOn cp) sp
  have sub := Icc_subset_Icc al rb
  have mg : MapsTo (P ∘ g) (Icc l r) (region j) :=
    fun _ ht => h.entry e (gm (sub ht)) (me ht)
  have ns := strip_spans hj (mg (left_mem_Icc.mpr lr)) (mg (right_mem_Icc.mpr lr)) ee
  obtain ⟨u,w,lu,uw,wr,ee',me'⟩ :=
    HH.subcross lr ((nu_cont j).comp_continuousOn (cp.mono sub)) ns
  have sub' := Icc_subset_Icc lu wr
  exact ⟨u,w,al.trans lu,uw,wr.trans rb,(cp.mono sub).mono sub',
    fun _ ht => restrict hj (mg (sub' ht)) (me' ht),ee'⟩

theorem finite (v : ℕ → ℤ) (hv : ∀ n, HH.Edge (v n) (v (n+1))) (n : ℕ) :
    ∃ x, ∀ k ≤ n, P^[k] x ∈ patch (v k) := by
  have aux : ∀ m : ℕ, ∀ w : ℕ → ℤ, (∀ k, HH.Edge (w k) (w (k+1))) →
      ∀ (a b : ℝ), a ≤ b → ∀ g : ℝ → State, ContinuousOn g (Icc a b) →
      MapsTo g (Icc a b) (patch (w 0)) → HH.Ends (ν (w 0) (g a)) (ν (w 0) (g b)) →
      ∃ t ∈ Icc a b, ∀ k ≤ m, P^[k] (g t) ∈ patch (w k) := by
    intro m
    induction m with
    | zero =>
      intro w _ a b hab g _ gm _
      refine ⟨a,left_mem_Icc.mpr hab,?_⟩
      intro k hk
      obtain rfl : k = 0 := by omega
      exact gm (left_mem_Icc.mpr hab)
    | succ m ih =>
      intro w hw a b hab g gc gm ends
      obtain ⟨u,r,au,ur,rb,pc,pm,ee⟩ := h.step (hw 0) hab gc gm ends
      obtain ⟨t,ht,hit⟩ := ih (fun k => w (k+1)) (fun k => hw (k+1)) u r ur _ pc pm ee
      have sub := Icc_subset_Icc au rb ht
      refine ⟨t,sub,?_⟩
      rintro (_|k) hk
      · exact gm sub
      · exact hit k (Nat.le_of_succ_le_succ hk)
  let g : ℝ → State := fun t => tilt (v 0) (t,0,0)
  have gc : Continuous g :=
    (tilt_cont _).comp (continuous_id.prodMk (continuous_const.prodMk continuous_const))
  have z : (0:ℝ) ∈ U := by exact ⟨by norm_num,by norm_num⟩
  have gm : MapsTo g U (patch (v 0)) := fun t ht => ⟨(t,0,0),⟨ht,z,z⟩,rfl⟩
  have e : HH.Ends (ν (v 0) (g (-1))) (ν (v 0) (g 1)) :=
    Or.inl ⟨read_tilt (valid (hv 0)).1 _,read_tilt (valid (hv 0)).1 _⟩
  obtain ⟨t,_,ht⟩ := aux n v hv (-1) 1 (by norm_num) g gc.continuousOn gm e
  exact ⟨g t,ht⟩


end Tilted

def domain : Set State := ⋃ i : Fin 26, patch (i.val : ℤ)
def invariant : Set State := HH.core P domain

theorem compact_domain : IsCompact domain := isCompact_iUnion fun _ => patch_compact _

theorem subset_domain {i : ℤ} (hi : Valid i) : patch i ⊆ domain := by
  unfold Valid at hi
  intro x hx
  exact mem_iUnion.mpr ⟨⟨i.toNat, by omega⟩,by simpa only [Int.toNat_of_nonneg hi.1] using hx⟩

namespace Tilted
variable (h : Tilted)
include h

theorem domain_starts : domain ⊆ {x | Starts x} := by
  intro x hx
  obtain ⟨i,hx⟩ := mem_iUnion.mp hx
  exact h.starts (by unfold Valid; omega) hx

theorem clock_bounds {x : State} (hx : x ∈ domain) : 15 < clock x ∧ clock x < 19 := by
  obtain ⟨i,hi⟩ := mem_iUnion.mp hx
  have v : Valid (i.val:ℤ) := by unfold Valid; omega
  obtain ⟨a,b⟩ := abs_lt.mp (h.timing v hi).2
  obtain ⟨_,_,_,c,d⟩ := center_box v
  constructor <;> linarith only [a,b,c,d,eta_pos.2]

/-- Match a bi-infinite graph path by compactness of a countable product. -/
theorem biInfinite (p : ℤ → ℤ) (hp : HH.Path p) :
    ∃ x : ℤ → State, ∀ k, x k ∈ patch (p k) ∧ P (x k) = x (k+1) := by
  let W : Set (ℤ → State) := {x | ∀ k, x k ∈ domain}
  have cw : IsCompact W :=
    isCompact_pi_infinite (s := fun _ : ℤ => domain) (fun _ => compact_domain)
  let C : ℤ → Set (ℤ → State) := fun k => HH.edgeSet P (patch (p k)) k
  have cc : ∀ k, IsClosed (C k) := fun k =>
    HH.edgeClosed (patch_compact _) (return_cont.mono (h.starts (hp.bounds k))) k
  have localMatch : ∀ u : Finset ℤ, (W ∩ ⋂ k ∈ u, C k).Nonempty := by
    intro u
    let n := u.sup Int.natAbs
    let v : ℕ → ℤ := fun i => p ((i : ℤ) - n)
    have hv (i : ℕ) : HH.Edge (v i) (v (i+1)) := by
      unfold v
      rw [show ((i+1:ℕ) : ℤ) - n = i - (n:ℤ) + 1 by omega]
      exact hp _
    obtain ⟨z,hz⟩ := h.finite v hv (2*n+1)
    let idx := fun k : ℤ => min (k+(n : ℤ)).toNat (2*n+1)
    let x : ℤ → State := fun k => P^[idx k] z
    refine ⟨x, ?_, mem_iInter₂.mpr ?_⟩
    · intro k
      exact subset_domain (valid (hv _)).1 (hz (idx k) (min_le_right _ _))
    · intro k hk
      have hkn : k.natAbs ≤ n := Finset.le_sup (f := Int.natAbs) hk
      have hi : (idx k : ℤ) - n = k := by dsimp [idx]; omega
      have hj : idx (k+1) = (idx k).succ := by dsimp [idx]; omega
      change x k ∈ patch (p k) ∧ P (x k) = x (k+1)
      constructor
      · have hzk := hz (idx k) (min_le_right _ _)
        simpa only [v,hi] using hzk
      · dsimp only [x]
        rw [hj,iterate_succ_apply']
  obtain ⟨x,_,hx⟩ := cw.inter_iInter_nonempty C cc localMatch
  exact ⟨x,mem_iInter.mp hx⟩

theorem realized : Realized := by
  intro p hp
  obtain ⟨f,hf⟩ := h.biInfinite p hp
  exact ⟨f,fun k => ⟨patch_sub (hp.bounds k) (hf k).1,clock (f k),
    (h.timing (hp.bounds k) (hf k).1).1,(hf k).2⟩⟩

theorem covered : Covered invariant := by
  intro p hp
  obtain ⟨x,hx⟩ := h.biInfinite p hp
  have hf : x ∈ HH.full P domain :=
    mem_iInter.mpr fun k => ⟨subset_domain (hp.bounds k) (hx k).1,(hx k).2⟩
  have it : ∀ n : ℕ, P^[n] (x 0) = x n := by
    intro n
    induction n with
    | zero => simp
    | succ n ih => rw [iterate_succ_apply',ih,(hx _).2]; simp
  refine ⟨x 0,HH.coreShift hf 0,?_⟩
  intro n
  rw [it]
  exact patch_sub (hp.bounds n) (hx n).1

theorem chaos : IsCompact invariant ∧ P '' invariant = invariant ∧
    InjOn P invariant ∧ ContinuousOn P invariant ∧ ContinuousOn clock invariant ∧
    (∀ x ∈ invariant, Starts x ∧ 15 < clock x ∧ clock x < 19) ∧
    0 < (Real.log rate : EReal) ∧ (Real.log rate : EReal) ≤ Dynamics.coverEntropy P invariant := by
  have sub : invariant ⊆ domain := HH.coreSub domain
  have st := sub.trans h.domain_starts
  exact ⟨HH.coreCompact compact_domain (return_cont.mono h.domain_starts),HH.coreInvariant _ _,
    injective.mono st,return_cont.mono st,clock_cont.mono st,
    fun _ hx => ⟨st hx,h.clock_bounds (sub hx)⟩,entropy_rate h.covered⟩

end Tilted
end HH26
#print axioms HH26.Tilted.realized
#print axioms HH26.Tilted.chaos


````

### `formal/Vertices.lean`

````lean
<!-- R7 formal/Vertices.lean 6321 cb187fa673095befe70536742120e69481bc61f07335b0df4605d2a4508cad7d -->
import Marker
import Flow

/-!
# The 26 trial centers and the physical return problem

The inputs are the exact integers from TRIALS[26] and E3 in the Round 5
graph verifier. Its chart is adapted from Chase Hendrick's hh-dynamics,
Apache 2.0, see the source notice in the kit. The trial centers and times
are guesses. The statements below make no assertion of a connecting orbit.
-/
noncomputable section
namespace HH26
open HHHit HHSection Set

def J0 : ℝ := 78575827403/10^10
def S : ℤ := 2^118
def B : ℤ := S/10^11
def val (a : ℤ) : ℝ := a/(S:ℝ)
def eta : ℝ := val (500*B)

structure Trial where
  m : ℤ
  n : ℤ
  h : ℤ
  t : ℤ

def trial : ℕ → Trial
  | 0 => ⟨85083376799968278081044,376983747223832166648049,437272801512622602182217,15850307654632102090508994⟩
  | 1 => ⟨85083376799975770857121,376983747223887577356260,437272801513072480259701,15850307654980828392578626⟩
  | 2 => ⟨85083376799955424070875,376983747223779172452431,437272801512565132723835,15850307668004433246213228⟩
  | 3 => ⟨85083376799206343017033,376983747219642758703530,437272801491417482343808,15850308099182452297356790⟩
  | 4 => ⟨85083376774408915068881,376983747082674669707336,437272800790720205240349,15850322360685320374232295⟩
  | 5 => ⟨85083375954221924222094,376983742552371387672838,437272777614526754537338,15850794268261707563380869⟩
  | 6 => ⟨85083348818759105053369,376983592662396077640235,437272010719861600204707,15866635881281329172530966⟩
  | 7 => ⟨85082442623242096303375,376978578933781648172662,437246262854515421809993,18345191915479643520839039⟩
  | 8 => ⟨85016669032606160372809,376501942678061160236544,433465214232640659452326,16342832979398501281422795⟩
  | 9 => ⟨85061637502738129839301,376826501272135473617802,436027553853521701061062,15979933134836772223501442⟩
  | 10 => ⟨85077010614973800686851,376937675983572315579994,436907703587594514999755,15886363644965947464325623⟩
  | 11 => ⟨85081554740821214936789,376970559279608469827153,437168270301336530039872,15860483600978539178593556⟩
  | 12 => ⟨85082858450682900444611,376979995287264148221809,437243060893301780288137,15853191201845960888710705⟩
  | 13 => ⟨85083229584596638919862,376982681630812106333085,437264354693674540532917,15851125694676245041163267⟩
  | 14 => ⟨85083335009431919781925,376983444729224990031117,437270403665294961025692,15850539801232258131004020⟩
  | 15 => ⟨85083364938343030928559,376983661365131515387269,437272120917563850991720,15850373540102240550624747⟩
  | 16 => ⟨85083373433355619611458,376983722855074738705303,437272608343355345357014,15850326354018994234707504⟩
  | 17 => ⟨85083375844459363509171,376983740307513234379921,437272746687487761396583,15850312961827945591356053⟩
  | 18 => ⟨85083376528783315005813,376983745260897303001046,437272785952586314870877,15850309160866542973966246⟩
  | 19 => ⟨85083376723008647377263,376983746666770489789206,437272797096836521161374,15850308082077687623231685⟩
  | 20 => ⟨85083376778133763896883,376983747065786019398977,437272800259802420329392,15850307775895603729526823⟩
  | 21 => ⟨85083376793779392971333,376983747179034741210163,437272801157516468479726,15850307688994920293064986⟩
  | 22 => ⟨85083376798219940267118,376983747211177028575188,437272801412305948414398,15850307664330742862485366⟩
  | 23 => ⟨85083376799480257744894,376983747220299662308216,437272801484620375790373,15850307657330549000265897⟩
  | 24 => ⟨85083376799837961411759,376983747222888850854811,437272801505144677792254,15850307655343762682191213⟩
  | 25 => ⟨85083376799939484352763,376983747223623711694713,437272801510969873797484,15850307654780229601113322⟩
  | _ => ⟨0,0,0,0⟩

def grid (x : ℤ) := x*S/10^24
def center (i : ℤ) : State :=
  let k := trial i.toNat
  (9/2,val (grid k.m),val (grid k.n),val (grid k.h))
def T (i : ℤ) : ℝ := val (grid (trial i.toNat).t)

def row (a b c : ℤ) : Y :=
  (val (a*(B/12)/10^16),val (b*B/10^16),val (c*(B/12)/10^16))
def M := row (-347111156369647) 172886679146166 9972341638577220
def N := row (-1917265814531972) 1251416312917606 665370341528584
def H := row (-9808343674726676) 9919882429138840 (-331186582024642)

def dot (r q : Y) := r.1*q.1 + r.2.1*q.2.1 + r.2.2*q.2.2

def point (i : ℤ) (q : Y) : State :=
  (9/2,(center i).2.1 + dot M q,(center i).2.2.1 + dot N q,(center i).2.2.2 + dot H q)

def region (i : ℤ) := point i '' cube
def Valid (i : ℤ) := 0 ≤ i ∧ i ≤ 25

/-- A first upward hit of the physical section, with all intervening
contacts strictly descending. -/
structure First (x : State) (t : ℝ) : Prop where
  pos : 0 < t
  hit : (flow J0 (x,t)).1 = 9/2
  up : 0 < (field J0 (flow J0 (x,t))).1
  earlier : ∀ s, 0 < s → s < t → (flow J0 (x,s)).1 = 9/2 →
    (field J0 (flow J0 (x,s))).1 < 0

def clock (x : State) : ℝ := by
  classical
  exact if h : ∃ t, First x t then h.choose else 0
def P (x : State) : State := flow J0 (x,clock x)

def Realized : Prop :=
  ∀ p : ℤ → ℤ, HH.Path p → ∃ x : ℤ → State, ∀ k,
    x k ∈ region (p k) ∧ ∃ t, First (x k) t ∧ flow J0 (x k,t) = x (k+1)

theorem wide : HHHit.Wide J0 := by norm_num [HHHit.Wide,J0]
theorem complete : Complete J0 (flow J0) := flow_complete wide

theorem First.unique {x : State} {t s : ℝ} (ht : First x t) (hs : First x s) : t = s := by
  rcases lt_trichotomy t s with lt | eq | gt
  · exact (ht.up.not_ge (hs.earlier t ht.pos lt ht.hit).le).elim
  · exact eq
  · exact (hs.up.not_ge (ht.earlier s hs.pos gt hs.hit).le).elim

theorem First.time {x : State} {t : ℝ} (ht : First x t) : clock x = t := by
  have a : ∃ t, First x t := ⟨t,ht⟩
  unfold clock
  rw [dif_pos a]
  exact First.unique a.choose_spec ht

theorem First.value {x : State} {t : ℝ} (ht : First x t) : P x = flow J0 (x,t) := by
  rw [P,ht.time]

theorem point_cont (i : ℤ) : Continuous (point i) := by unfold point dot; fun_prop

theorem region_compact (i : ℤ) : IsCompact (region i) := by
  have h : IsCompact HHSection.U := isCompact_Icc
  exact (h.prod (h.prod h)).image (point_cont i)

theorem center_mem (i : ℤ) : center i ∈ region i := by
  refine ⟨(0,0,0),?_,?_⟩
  · norm_num [cube,U]
  · simp [point,center,dot]

end HH26
#print axioms HH26.complete
#print axioms HH26.First.value

````

### `formal/VoltageFace.lean`

````lean
<!-- R7 formal/VoltageFace.lean 2887 b4da7235f0e83facfcf6fc1ce6eb4bec728ab9453d19b62b8d69526ea31466d7 -->
import ErrorFace

/-!
# Signed voltage face and absolute speed comparison

The passive voltage conductance has the correct sign at either error
face. Only the off-diagonal terms must be charged for outward motion.
-/
namespace HHError
open HHField

theorem vabs {J : ℝ} {x y b : State} {M N H V K : ℝ}
    (near : ∀ i, |x i - y i| ≤ b i)
    (mx : peak (x 1) (y 1) ≤ M) (nx : peak (x 2) (y 2) ≤ N)
    (hx : peak (x 3) (y 3) ≤ H) (v : |115-y 0| ≤ V) (k : |y 0+12| ≤ K) :
    |field J x 0 - field J y 0| ≤
      (120*M^3*H+36*N^4+3/10)*b 0 +
      (360*M^2*H*V*b 1 + 144*N^3*K*b 2 + 120*M^3*V*b 3) := by
  have m := peak_nn (x 1) (y 1)
  have n := peak_nn (x 2) (y 2)
  have h := peak_nn (x 3) (y 3)
  have hm := m.trans mx
  have hn := n.trans nx
  have hh := h.trans hx
  have hv := (abs_nonneg _).trans v
  have hk := (abs_nonneg _).trans k
  refine (voltage_lip J x y).trans ?_
  simp only [Fin.sum_univ_four,row,show (2 : Fin 4) = ⟨2,by decide⟩ from rfl,
    show (3 : Fin 4) = ⟨3,by decide⟩ from rfl, Matrix.cons_val_succ',Matrix.cons_val_zero',
    Matrix.cons_val_zero,Matrix.cons_val_one]
  simp only [add_assoc]
  gcongr <;> first | exact hx | exact nx | apply near

theorem vface {J : ℝ} {x y b : State} {σ M N H V K : ℝ}
    (hs : |σ|=1) (near : ∀ i, |x i - y i| ≤ b i)
    (dir : 0 ≤ σ*(x 0-y 0)) (mx : peak (x 1) (y 1) ≤ M)
    (nx : peak (x 2) (y 2) ≤ N) (hx : peak (x 3) (y 3) ≤ H)
    (v : |115-y 0| ≤ V) (k : |y 0+12| ≤ K) (mp : 0 ≤ x 1) (hp : 0 ≤ x 3) :
    σ*(field J x 0 - field J y 0) ≤
      360*M^2*H*V*b 1 + 144*N^3*K*b 2 + 120*M^3*V*b 3 := by
  let z : State := ![y 0,x 1,x 2,x 3]
  let c : State := ![0,b 1,b 2,b 3]
  have close : ∀ i, |z i - y i| ≤ c i := by
    intro i
    fin_cases i
    · simp [z,c]
    · exact near 1
    · exact near 2
    · exact near 3
  have comparison := vabs (J := J) close mx nx hx v k
  change |field J z 0 - field J y 0| ≤ (120*M^3*H+36*N^4+3/10)*0 +
    (360*M^2*H*V*b 1 + 144*N^3*K*b 2 + 120*M^3*V*b 3) at comparison
  rw [mul_zero,zero_add] at comparison
  have loss : 0 ≤ (120*(x 1)^3*(x 3)+36*(x 2)^4+3/10) * (σ*(x 0-y 0)) :=
    mul_nonneg (by positivity) dir
  have split :
      σ*(field J x 0 - field J y 0) =
        σ*(field J z 0 - field J y 0) -
          (120*(x 1)^3*(x 3)+36*(x 2)^4+3/10) * (σ*(x 0-y 0)) := by
    change σ*(voltage J x - voltage J y) =
      σ*(voltage J z - voltage J y) -
        (120*(x 1)^3*(x 3)+36*(x 2)^4+3/10) * (σ*(x 0-y 0))
    have z₀ : z 0 = y 0 := rfl
    have z₁ : z 1 = x 1 := rfl
    have z₂ : z 2 = x 2 := rfl
    have z₃ : z 3 = x 3 := rfl
    unfold voltage
    rw [z₀,z₁,z₂,z₃]
    ring
  rw [split]
  refine (sub_le_self _ loss).trans ?_
  apply (le_abs_self _).trans
  rw [abs_mul,hs,one_mul]
  exact comparison

end HHError
#print axioms HHError.vface
#print axioms HHError.vabs

````

### `imports.txt`

````text
<!-- R7 imports.txt 1014 ffe9e225d0f66fb6d032636981df76c75d5d59c13f93695ad3d30536e158050f -->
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

### `numeric/centers.log`

````text
<!-- R7 numeric/centers.log 1296 9819b45b7d9973cb8bcbe015196eddb5e43c80681b5226b234ade1bad884aaeb -->
0 254 151 253 1 54270 {1: [4535, 369, 1608], 0: [23693265225, 47303388402, 1607]}
1 254 151 253 1 86627 {2: [7229, 587, 2566]}
2 254 151 253 1 31002 {3: [2587, 210, 919]}
3 254 151 253 1 24697 {4: [2059, 168, 732]}
4 254 151 253 1 49919 {5: [4161, 338, 1479]}
5 254 151 253 1 98167 {6: [8199, 666, 2907]}
6 254 151 253 1 135028 {7: [11167, 908, 3998]}
7 294 182 293 3 7573530 {8: [636774, 51939, 228587]}
8 262 157 261 1 383749 {9: [32212, 2617, 11435]}
9 256 152 255 1 95775 {10: [7983, 649, 2841]}
10 255 151 254 1 134556 {11: [11494, 936, 3988]}
11 254 151 253 1 122372 {12: [10155, 826, 3624]}
12 254 151 253 1 3448 {13: [293, 24, 103]}
13 254 151 253 1 86506 {14: [7226, 587, 2561]}
14 254 151 253 1 143122 {15: [11944, 970, 4238]}
15 254 151 253 1 7519 {16: [632, 52, 224]}
16 254 151 253 1 61787 {17: [5153, 419, 1829]}
17 254 151 253 1 72028 {18: [6017, 489, 2133]}
18 254 151 253 1 69698 {19: [5823, 473, 2065]}
19 254 151 253 1 92584 {20: [7723, 627, 2742]}
20 254 151 253 1 89972 {21: [7517, 611, 2664]}
21 254 151 253 1 120043 {22: [10027, 815, 3555]}
22 254 151 253 1 114830 {23: [9584, 779, 3401]}
23 254 151 253 1 14019 {24: [1167, 95, 416]}
24 254 151 253 1 60842 {25: [5071, 412, 1802]}
25 254 151 253 1 130591 {0: [10897, 885, 3867]}
PASS 26 true center returns 27 target tests

````

### `numeric/centers.md`

````markdown
<!-- R7 numeric/centers.md 12519 e4dcdc1e8a1b9da02274c36fb57ec01a3b162711743e4a2914ef11e38c9dc2cd -->
# Physical first returns of the 26 centers

For the space-clamped Hodgkin–Huxley equations use the exact current $J=78575827403/10^{10}$, leak reversal $10.613$ and the upward section $u=9/2$. The 26 dyadic starting points, trial clocks and common gate chart are the same as those in Vertices.lean. They come from Round 5, graph/run.py. The chart is adapted from Chase Hendrick's hh-dynamics using the rounded three-by-three basis E3. See the kit's Apache 2.0 notice.

The integers in centers.py serve two purposes. The first part generates degree-36 trial curves in 16 variables on each time step. The second part checks those curves by direct integer convolution, bounds the actual first upward return, and checks the destination against the inverse chart. No derivative of the initial-state return map or matching contraction is used. This supplements the Lean proof. Verification of the Python arithmetic and the accompanying argument is by inspection.

Run from this directory under CPython 3.12 with no dependencies.

```sh
python3 -I centers.py 9
python3 -I centers.py
python3 -I centers.py --patch
python3 -I centers.py --controls
```

Each row gives the source vertex, number of steps, zero-based indices of the downward and return steps, upper bound on the final voltage error in units of $10^{-25}$ mV, upper bound on the clock error in units of $10^{-24}$ ms, then a dictionary of absolute normalized chart-coordinate bounds in units of $10^{-12}$ indexed by destination. Displayed upper bounds are rounded up. There are 26 distinct flights and 27 destination tests. The flight from 0 lands in the intersection of 0 and 1. Checking those two memberships does not establish a branching orbit.

The default calculation takes each exact center as initial data. The optional patch check uses closed three-dimensional chart cubes about these centers, with half-width $10^{-26}$ in all three coordinates except at vertex 7 where all three half-widths are $10^{-33}$. These small initial neighborhoods address sensitivity to initial data. They do not suffice for graph covering. In particular, landing inside a full target box need not put the next state inside its much smaller verified starting neighborhood.

The two full runs each check 6,655 time steps. Their largest rounded upper bounds appear below. A normalized landing bound applies to all three absolute chart coordinates.

| Run | Clock error (ms) | Cycle edge landing | Extra landing at 0 from 0 |
| --- | ---: | ---: | ---: |
| Centers | 7.57353 × 10⁻¹⁸ | 0.000000636774 | 0.047303388402 |
| Patches | 7.45896732 × 10⁻¹⁵ | 0.001723190425 | 0.047307199018 |

The optional controls require seven invalid cases to be rejected for the expected reasons. They change a launch gate, change an exponential, corrupt a highest-degree voltage or gate-rate coefficient, exceed the allowed pad, truncate a flight or supply a landing enclosure wider than the chart.

## Exact inputs

Set $S_0=2^{118}, S=2^{220}$. The first three trial integers in row $i$ give the gate centers and the fourth gives the nominal duration $T_i$. Each integer $q$ is converted to $\lfloor qS_0/10^{24}\rfloor/S_0$. Set $B=\lfloor S_0/10^{11}\rfloor$. Multiply the integer columns of E3 by $(\lfloor B/12\rfloor,B,\lfloor B/12\rfloor)$ respectively, divide each entry by $10^{16}$ with floor, and divide by $S_0$. Write $M$ for this exact real matrix. A chart point with normalized triple $p$ has section state $(9/2,g_i+Mp)$, where $g_i$ is the center. The code uses the equivalent denominator $S$.

## Polynomial identities and true rates

The physical duration of a step is $1/16$ ms. Write $s=16t$ for the local time in $[0,1]$. Every polynomial list is in increasing powers of $s$, with denominator $S$. The derivative operator differentiates with respect to physical time and therefore includes the factor 16. Generation uses extra bits, but all that is assumed about these lists is checked. The code compares the initial state coefficients of each step with the exact terminal sums of the preceding step or the specified launch.

Let $p$ be the four state polynomials, $a$ the six rate polynomials in order $a_m,b_m,a_n,b_n,a_h,b_h$, $E$ the corresponding six auxiliary exponential polynomials, and $z=(k-p_u)/d$. The pairs $(k,d)$ in order are $(25,10),(0,18),(10,10),(0,80),(0,20),(30,10)$. The trial exponentials approximate $\exp z$.

Let $\rho$ denote the integer rho divided by $S$. The code chooses it at least $10^{-61}$ and verifies the following residuals to absolute accuracy $\rho$ on the entire step by summing absolute coefficients after clearing denominators. The integer products include every power, even terms beyond degree 36.

- The four derivatives minus the physical field evaluated on the trial state with trial rates. In particular the voltage residual uses the exact rational current and all powers through degree 180.
- The six residuals $E'-z'E$.
- The six rate identities
  $$a_m(E_1-1)-z_1,\quad b_m-4E_2,\quad
  10a_n(E_3-1)-z_3,\quad b_n-E_4/8,\quad
  a_h-7E_5/100,\quad b_h(1+E_6)-1.$$

For each exponential, the initial numerator divided by $S$ is within $10^{-61}$ of the exact exponential. The test bounds Taylor terms recursively on the $2^{-280}$ grid at the signed quarter argument, rounding each endpoint outwards. The omitted Taylor tail for absolute argument at most 1 is below $2/56!$ by the factorial series. The lower and upper bounds are positive and raised to the fourth power. For the error $e=E-\exp z$, $|e'|\le4|e|+\rho$ because $|p_u'|\le40$. Over the step its supremum $V$ satisfies $V\le\rho+(4V+\rho)/16$. Hence $V\le 2\rho$ and $|e'|\le9\rho$.

The physical domain used below has $-4\le u\le16$. Thus $\exp z_1-1>1$ and $1+\exp z_6\ge1$. Direct substitution with the checked rate bounds gives absolute errors below $10\rho$ for every rate except $a_n$. For this rate set $z=z_3$ and $R=10a_n(\exp z-1)-z$. We have $|R|\le5\rho$ since $|a_n|\le1/5$. For $z\ge-1$, $|z|\le2|\exp z-1|$ by the tangent bound for the exponential, applied at $-z$ for negative $z$. If $|10-p_u|>1/500$ throughout the step, then $|z|>1/5000$ and the rate error is at most $5000\rho$. Separation is tested either by coefficient bounds or by checking the endpoints of a monotone polynomial.

On a crossing step the actual $R$ vanishes at the unique zero of $z$. The polynomial surrogate residual has degree at most 72 and derivative bounded by $16\cdot72\rho$. Restoring the true exponential increases the derivative bound by at most $10(2+9/5)\rho$ since $|a_n'|\le1$. Hence $|R'|\le1200\rho$. The code requires $|z'|\ge1/20$, so $|R|\le24000\rho|z|$ by the mean value theorem. The rate error is at most $4800\rho$ away from the zero and by continuity also at the zero. The true vector field on the trial curve therefore differs from the trial derivative by less than $\epsilon=10^6\rho$ in every coordinate. Here the gate factors lie in $[0,1]$.

## Signed comparison

For each component take the constant term plus or minus the absolute tail sum and an additional outward pad at least $10^{-6}$. Denote lower and upper endpoints by subscripts $-$ and $+$. The code verifies the padded voltage domain and physical gate ranges. For each step let $a_i,b_i$ now denote the starting and ending **error radii** for state component $i$. The initial radii strictly dominate the starting errors. Each next start uses the preceding endpoint radii. In patch mode the initial radii use the absolute row sums of $M$ times the normalized half-width, rounded strictly upwards.

Consider a hypothetical first contact of the error $x-p$ with the linear faces $\pm(a_i+16t(b_i-a_i))$. All components then have error at most $b_i$ and remain in the padded box. At contact in the $i$th component, the signed outward derivative of that error is at most
$$
\sum_{j\ne i}L_{ij}b_j-d_i a_i +\epsilon.
$$
The check requires this to be strictly below $16(b_i-a_i)$, with all radii nondecreasing and strictly smaller than the pad. Such contact is impossible by the left derivative test. The bounds also supply continuation on the step, or one may use the global solution theorem. The proposed radii are obtained iteratively. Only the final inequalities matter.

Here are the coefficients in real units. Each lower bound is rounded down and each upper bound rounded up when appropriate.

- For voltage use $d_u=0.3+120m_-^3h_-+36n_-^4$. The three off-diagonal bounds are $360m_+^2h_+(115-u_-)$, $144n_+^3(12+u_+)$ and $120m_+^3(115-u_-)$.
- For $m$ use the sum of the lower coefficient bounds on $a_m,b_m$, minus twice the pad, as $d_m$. This is a lower bound on the true loss at any admissible voltage. The change in the loss over a pad is at most $(0.05+5/18)$ times the pad, and the rate errors on the trial are smaller than one pad. For $n,h$ use zero lower loss.
- The sole off-diagonal bounds for $m,n,h$ are $0.05+0.23m_+$, $0.01-0.008n_-$, and $0.0043+0.0207h_+$. These follow from the gate equation and the rate derivatives. Specifically $\psi(z)=z/(\exp z-1)$ has derivative between $-1$ and 0 and, for $z\ge0$, between $-1/2$ and 0. For $z>0$ this follows from $\exp(z)-\exp(-z)\ge2z$ together with the tangent inequality. Extend at zero by the series and at negative arguments by $\psi(-z)=z+\psi(z)$. Also $4\exp(4/18)<5$, $\exp(4/80)/640<0.002$, $0.07\exp(4/20)/20<0.0043$ and the logistic derivative bound after voltage scaling is $1/40$. The three exponential inequalities follow, for instance, by summing terms through degree four and bounding the tail by a geometric series with ratio $x/6$ starting at $x^5/120$.

## First upward return and projection

For absolute voltage derivative error the damping coefficient is replaced by the upper conductance and used with a positive sign and the endpoint voltage radius. Any step not excluded by the voltage enclosure must have strictly signed physical speed throughout. Departure is upward. Subsequent potential crossing steps require definite endpoint signs. Exactly one crossing downward is followed by exactly one crossing upward, with the latter in the last step. No other contact is possible.

At the nominal clock inside the last step, the code evaluates each trial polynomial by integer Horner iteration with truncation error less than 37 grid units because the scaled time is in $[0,1]$. Divide the absolute voltage discrepancy, including evaluation and enclosure errors, by the proven lower speed on the last step. This bounds the true clock error by the mean value theorem. It must be less than the chart clock radius $500 B/S_0$. The gate values at the true hit are enclosed by adding their step radii, the Horner errors and the absolute derivative bounds of their polynomials times the clock error. Finally Cramer's rule with the exact chart matrix bounds the normalized landing coordinates for each tested target. The three absolute bounds must all be strictly below one.

These checks establish sampled transitions with neighborhood estimates in the separate patch run. The source sets are smaller than the destination boxes. Repeated visits in an arbitrary symbolic sequence still require solving the matching problem.

## Regenerate the vertex 9 data

The standalone generator uses the same trial coefficients as the Python verifier. Its error radii are selected separately to meet the test formulas in Lean. From this directory, the first command checks all 17 files by direct byte comparison. The second command writes copies into a new directory named `generated`.

```sh
python3 -I emit9.py --check ../formal sharp9.json
python3 -I emit9.py generated
```

The 16 Lean files `Set9A.lean` through `Set9P.lean` contain 16 consecutive steps each. The auxiliary file `sharp9.json` gives 256 lists of **end** radii in order $u,m,n,h$, in units of $2^{-220}$. Both sets use initial radii $2^{-220}$ and carry the final radii of one step to the next. The polynomials and the defect budgets are shared. The budget for each coordinate is $10^7/D$, with $D=10^{55}$ for steps 0 through 111 and $D=10^{38}$ thereafter. The pad is $10^{-3}$ rounded up to the grid.

For the first set, use zero voltage damping, $m$ loss $1.8$ and gate slopes $0.14,0.01,0.014$. The second set retains the voltage damping given above, uses $m$ loss $1.98$ and gate slopes $0.05+0.23m_+,0.01,0.014$. The slight extra margin in the generator also covers the $0.05+0.22m_+$ slope in `TightEnvelope.lean`. Both omit $n,h$ losses. The generator supplies candidate integers. Their validity is checked separately.

````

### `numeric/centers.py`

````python
<!-- R7 numeric/centers.py 14987 61ec410004dfb21ac83a510c4ec8f763aa1835c59e3b0baf49b2342657c21132 -->
"""Exact scalar checks for physical first returns of all 26 box centers.

Requires only Python integers. All decimal approximations in summaries are
rounded outwards from exact integer comparisons. The centers and the E3
matrix are copied from Round 5 graph/run.py. Adapted chart data copyright
2026 Chase Hendrick, Apache 2.0. See NOTICE.txt. Each vertex gives one
sample. The one flight from center 0 is tested against both 0 and 1.
"""
from math import factorial
from operator import mul
from itertools import zip_longest
import sys

S=2**220
S0=2**118
U=9*S//2
names='u m n h am bm an bn ah bh eam ebm ean ebn eah ebh'.split()

def need(ok,msg):
    if not ok: raise ArithmeticError(msg)

def ceil(a,b):
    return -(-a//b)

tr=[
    [85083376799968278081044, 376983747223832166648049, 437272801512622602182217, 15850307654632102090508994],
    [85083376799975770857121, 376983747223887577356260, 437272801513072480259701, 15850307654980828392578626],
    [85083376799955424070875, 376983747223779172452431, 437272801512565132723835, 15850307668004433246213228],
    [85083376799206343017033, 376983747219642758703530, 437272801491417482343808, 15850308099182452297356790],
    [85083376774408915068881, 376983747082674669707336, 437272800790720205240349, 15850322360685320374232295],
    [85083375954221924222094, 376983742552371387672838, 437272777614526754537338, 15850794268261707563380869],
    [85083348818759105053369, 376983592662396077640235, 437272010719861600204707, 15866635881281329172530966],
    [85082442623242096303375, 376978578933781648172662, 437246262854515421809993, 18345191915479643520839039],
    [85016669032606160372809, 376501942678061160236544, 433465214232640659452326, 16342832979398501281422795],
    [85061637502738129839301, 376826501272135473617802, 436027553853521701061062, 15979933134836772223501442],
    [85077010614973800686851, 376937675983572315579994, 436907703587594514999755, 15886363644965947464325623],
    [85081554740821214936789, 376970559279608469827153, 437168270301336530039872, 15860483600978539178593556],
    [85082858450682900444611, 376979995287264148221809, 437243060893301780288137, 15853191201845960888710705],
    [85083229584596638919862, 376982681630812106333085, 437264354693674540532917, 15851125694676245041163267],
    [85083335009431919781925, 376983444729224990031117, 437270403665294961025692, 15850539801232258131004020],
    [85083364938343030928559, 376983661365131515387269, 437272120917563850991720, 15850373540102240550624747],
    [85083373433355619611458, 376983722855074738705303, 437272608343355345357014, 15850326354018994234707504],
    [85083375844459363509171, 376983740307513234379921, 437272746687487761396583, 15850312961827945591356053],
    [85083376528783315005813, 376983745260897303001046, 437272785952586314870877, 15850309160866542973966246],
    [85083376723008647377263, 376983746666770489789206, 437272797096836521161374, 15850308082077687623231685],
    [85083376778133763896883, 376983747065786019398977, 437272800259802420329392, 15850307775895603729526823],
    [85083376793779392971333, 376983747179034741210163, 437272801157516468479726, 15850307688994920293064986],
    [85083376798219940267118, 376983747211177028575188, 437272801412305948414398, 15850307664330742862485366],
    [85083376799480257744894, 376983747220299662308216, 437272801484620375790373, 15850307657330549000265897],
    [85083376799837961411759, 376983747222888850854811, 437272801505144677792254, 15850307655343762682191213],
    [85083376799939484352763, 376983747223623711694713, 437272801510969873797484, 15850307654780229601113322],
]
E3=[[-347111156369647, 172886679146166, 9972341638577220], [-1917265814531972, 1251416312917606, 665370341528584], [-9808343674726676, 9919882429138840, -331186582024642]]

# Generate the trial polynomials.
def trajectory(i, bits=220, order=36, step=16, guard=48):
    P=bits+guard
    S=1<<P
    C=1<<bits
    x=[9*C//2]+[q*2**118//10**24 * (C//2**118) for q in tr[i][:3]]
    def table(u):
        def seq(c,d):
            t=[S]
            for k in range(1,100):
                t.append(t[-1]*(c*S-u)//(k*d*S))
            return t
        def inv(l):
            r=[]
            for k,x in enumerate(l):
                p=S*S if k==0 else 0
                r.append((p-sum(map(mul,r,l[k:0:-1]))) // l[0])
            return r
        def psi(c):
            t=seq(c,10)
            return inv([sum(x//j for j,x in enumerate(t,k+1))//(factorial(k)*(-10)**k)
                        for k in range(order+1)])
        def exp(c,d):
            z=sum(seq(c,d))
            return [z//(factorial(k)*(-d)**k) for k in range(order+1)]
        E=[exp(c,d) for c,d in ((25,10),(0,18),(10,10),(0,80),(0,20),(30,10))]
        return [psi(25),[4*x for x in E[1]],[x//10 for x in psi(10)],[x//8 for x in E[3]],
                [7*x//100 for x in E[4]],inv([S+E[5][0]]+E[5][1:]),*E]
    def conv(a,b,k):
        return sum(map(mul,a,b[k::-1]))>>P
    def rounded(q):
        return (q+2**(guard-1))>>guard
    J=78575827403*S//10**10
    K=10613*S//1000
    for j in range((tr[i][3]*step+10**24-1)//10**24):
        z=[[q<<guard] for q in x]
        u,m,n,h=z
        rates=table(u[0])
        w=[[] for _ in rates]
        a,b,c,d,e,f=w[:6]
        m2,m3,mh,n2,n4,es,ek=[],[],[],[],[],[],[]
        power=[[S],[0]] + [[] for k in range(order-1)]
        for k in range(order+1):
            if k:
                power[0].append(0)
                power[1].append(u[k])
            for v in range(2,order+1):
                power[v].append(conv(power[v-1],power[1],k) if v<=k else 0)
            cols=[p[k] for p in power[:k+1]]
            for p,v in zip(w,rates):
                p.append(sum(map(mul,v,cols))>>P)
            if k==order: break
            m2.append(conv(m,m,k))
            m3.append(conv(m,m2,k))
            mh.append(conv(m3,h,k))
            n2.append(conv(n,n,k))
            n4.append(conv(n2,n2,k))
            es.append((115*S if k==0 else 0)-u[k])
            ek.append((12*S if k==0 else 0)+u[k])
            du=(J if k==0 else 0)+120*conv(mh,es,k)-36*conv(n4,ek,k)+3*((K if k==0 else 0)-u[k])//10
            u.append(du//(step*(k+1)))
            for y,l,r in [(m,a,b),(n,c,d),(h,e,f)]:
                y.append((l[k]-conv(y,l,k)-conv(y,r,k))//(step*(k+1)))
        record={k:list(map(rounded,r)) for k,r in zip(names,z+w)}
        yield record
        x=[sum(record[k]) for k in names[:4]]

# Check all residual coefficients without truncated products.
def add(*arrs):return [sum(t) for t in zip_longest(*arrs,fillvalue=0)]
def scale(c,a):return [c*x for x in a]
def diff(a,b):return add(a,scale(-1,b))
def prod(a,b,*args):
    z=[0]*(len(a)+len(b)-1)
    for k,x in enumerate(a):
        for j,y in enumerate(b):z[k+j]+=x*y
    return prod(z,*args) if args else z
def prime(p):return [i*x for i,x in enumerate(p) if i]
def norm(p):return sum(map(abs,p))
def residuals(t,bits=220,step=16):
    S=1<<bits
    u,m,n,h,a,b,c,d,e,f,*E=[t[x] for x in names]
    v=scale(step,prime(u))
    def loss(g):return diff([S],g)
    # integer numerator, denominator
    out={}
    out['u']=add(scale(10**10*S**4,v),[-78575827403*S**5],
                 scale(-120*10**10,prod(m,m,m,h,diff([115*S],u))),
                 scale(36*10**10,prod(n,n,n,n,add([12*S],u))),
                 scale(-3*10**6*S**4,diff([10613*S],scale(1000,u)))),10**10*S**5
    for y,l,r,k in [(m,a,b,'m'),(n,c,d,'n'),(h,e,f,'h')]:
        out[k]=add(scale(step*S,prime(y)),scale(-1,prod(l,loss(y))),prod(r,y)),S**2
    out['am']=diff(scale(10,prod(a,diff(E[0],[S]))),scale(S,diff([25*S],u))),10*S**2
    out['bm']=diff(b,scale(4,E[1])),S
    out['an']=diff(scale(100,prod(c,diff(E[2],[S]))),scale(S,diff([10*S],u))),10*S**2
    out['bn']=diff(scale(8,d),E[3]),8*S
    out['ah']=diff(scale(100,e),scale(7,E[4])),100*S
    out['bh']=diff(prod(f,add([S],E[5])),[S**2]),S**2
    for key,z,q in zip(names[-6:],E,[10,18,10,80,20,10]):
        out[key]=add(scale(step*S*q,prime(z)),prod(v,z)),S**2*q
    return out
def exp_start(y,a,b):
    # Endpoints for exp(a/b) at the quarter argument. Work on a finer
    # grid to avoid unnecessarily charging the S-grid after exponentiation.
    need(abs(a)<=b,'initial exponent')
    F=1<<280
    l=h=u=v=F
    for k in range(1,57):
        x,z=l*a,h*a
        l=min(x,z)//(b*k)
        h=ceil(max(x,z),b*k)
        u+=l
        v+=h
    mag=ceil(2*F,factorial(56))
    u-=mag
    v+=mag
    need(0<u and (y*10**61-S)*F**4<=u**4*S*10**61 and
         v**4*S*10**61<=(y*10**61+S)*F**4,'initial exponential')

def lo(a):return a[0]-norm(a[1:])
def hi(a):return a[0]+norm(a[1:])
def velocity(a):return scale(16,prime(a))
def separated(a,x,gap):
    if lo(a)>x+gap or hi(a)<x-gap:return True
    v=velocity(a)
    if lo(v)<=0<=hi(v):return False
    start,stop=a[0]-x,sum(a)-x
    return min(start,stop)>gap or max(start,stop)<-gap

def check_defect(t):
    need(all(len(t[k])==37 for k in names),'degree')
    u=t['u']
    need(norm(velocity(u))<=40*S,'u speed')
    for key,k,d in zip(names[10:],(25,0,10,0,0,30),(10,18,10,80,20,10)):
        exp_start(t[key][0],k*S-u[0],4*d*S)
    rho=max(ceil(S,10**61),*(ceil(S*norm(z),d) for z,d in residuals(t).values()))
    need(10**20*rho<S,'raw defect')
    need(norm(t['am'])<=S and norm(t['bh'])<=S and 5*norm(t['an'])<=S,'rates')
    need(norm(velocity(t['an']))<=S,'rate speed')
    cross=0
    if not separated(u,10*S,ceil(S,500)):
        du=velocity(u)
        need((u[0]-10*S)*(sum(u)-10*S)<=0 and (2*lo(du)>=S or 2*hi(du)<=-S),'u=10')
        cross=1
    return 10**6*rho,cross

def margin(t,a):
    # Bounds on this step, including the allowed padding.
    pad=ceil(S,10**6)
    (u,v),(m,M),(n,N),(h,H)=[(lo(t[k])-pad,hi(t[k])+pad) for k in names[:4]]
    need(-4*S<=u and v<=16*S,'voltage range')
    need(min(m,n,h)>0 and max(M,N,H)<S,'gate range')
    X=360*M*M*H*(115*S-u)
    Y=144*N*N*N*(12*S+v)
    Z=120*M*M*M*(115*S-u)
    A=3*S**4//10+120*m**3*h+36*n**4
    B=lo(t['bm'])+lo(t['am'])-2*pad
    P=ceil(S*5+23*M,100)
    Q=ceil(S*5-4*n,500)
    R=ceil(43*S+207*H,10000)
    eps,cross=check_defect(t)
    need(eps*10**12<S and B>0,'smallness')
    b=a.copy()
    def rhs(b):
        f,g,j,q=b
        return [X*g+Y*j+Z*q-A*a[0]+eps*S**4,
                P*f-B*a[1]+S*eps,
                Q*f+S*eps,
                R*f+S*eps]
    scale=(S**4,S,S,S)
    for _ in range(512):
        d=[x+y//(16*s)+1 for x,y,s in zip(a,rhs(b),scale)]
        if all(i<=j for i,j in zip(d,b)):break
        b=list(map(max,b,d))
    need(all(0<x<=y<pad and 16*(y-x)*s>r for x,y,s,r in zip(a,b,scale,rhs(b))),'face check')
    D=ceil(3*S**4,10)+120*M**3*H+36*N**4
    err=eps+ceil(D*b[0]+X*b[1]+Y*b[2]+Z*b[3],S**4)
    return b,err,cross,eps

def launch(i):
    return [U]+[q*S0//10**24*(S//S0) for q in tr[i][:3]]

def projection(i,y,r):
    # Return an upper bound on absolute normalized coordinates, scaled by 10^12.
    B=S0//10**11
    M=[[v*w//10**16*(S//S0) for v,w in zip(row,[B//12,B,B//12])] for row in E3]
    a,b,c=M
    def cross(x,y):
        return [x[j-2]*y[j-1]-x[j-1]*y[j-2] for j in range(3)]
    def dot(x,y):return sum(map(mul,x,y))
    det=dot(a,cross(b,c))
    need(det!=0,'chart singular')
    d=diff(y,launch(i)[1:])
    out=[]
    for row in zip(cross(b,c),cross(c,a),cross(a,b)):
        extent=abs(dot(row,d))+dot(map(abs,row),r)
        need(extent<abs(det),'outside chart')
        out.append(ceil(extent*10**12,abs(det)))
    return out

def evaluate(t,z):
    u=0
    for a in reversed(t):
        u=a+z*u//S
    return u

def landing(i,t,b,speed,k):
    delta=tr[i][3]*S0//10**24*(S//S0)-k*S//16
    point=delta*16
    need(0<point<S and speed>0,'arrival clock')
    # Horner evaluation at grid point costs less than 37 grid units.
    errU=b[0]+37+abs(evaluate(t['u'],point)-U)
    dr=ceil(S*errU,speed)
    need(dr<min(delta,S//16-delta,500*(S0//10**11)*(S//S0)),'clock window')
    y=[evaluate(t[g],point) for g in names[1:4]]
    r=[a+37+ceil(dr*norm(velocity(t[g])),S) for a,g in zip(b[1:],names[1:4])]
    dest=[(i+1)%26]+([0] if i==0 else [])
    return ceil(dr*10**24,S),{j:projection(j,y,r) for j in dest}

def box_radii(i):
    # A closed source cube in the chart coordinates. Convert its image
    # into strict initial radii in the physical coordinates.
    D=10**33 if i==7 else 10**26
    B=S0//10**11
    M=[[v*w//10**16*(S//S0) for v,w in zip(row,[B//12,B,B//12])] for row in E3]
    return [1]+[norm(row)//D+1 for row in M]

def check(i,tables=None,patch=False):
    if tables is None:tables=trajectory(i)
    a=box_radii(i) if patch else [1]*4
    x=launch(i)
    n=zero=down=up=through=0
    for k,t in enumerate(tables):
        need(not up and [t[g][0] for g in names[:4]]==x,'state transfer')
        b,err,cross,eps=margin(t,a)
        through+=cross
        u=t['u']
        x=[sum(t[g]) for g in names[:4]]
        du=velocity(u)
        if not (lo(u)>U+b[0] or hi(u)<U-b[0]):
            dl=lo(du)-err
            dh=hi(du)+err
            need(dl>0 or dh<0,'uncertain speed')
            if k==0:
                need(dl>0 and x[0]>U+b[0],'launch speed')
            else:
                need(abs(u[0]-U)>a[0] and abs(x[0]-U)>b[0],'ambiguous sign')
                if (u[0]-U)*(x[0]-U)<0:
                    if dh<0:
                        need(not down,'double descent')
                        down=k
                    else:
                        need(down and dl>0,'rise before descent')
                        up=k
                        clock,arrive=landing(i,t,b,dl,k)
        a=b
        n+=1
    need(up and through==2,'missing return or singular crossing')
    return i,n,down,up,ceil(a[0]*10**25,S),clock,arrive

def controls():
    t=next(trajectory(9))

    def reject(expected,test):
        try:
            test()
        except ArithmeticError as e:
            if str(e)!=expected:
                raise
            return
        raise ArithmeticError('accepted invalid data for '+expected)

    def modified(key,i):
        v=t[key].copy()
        v[i]+=S//10**8
        return {**t,key:v}

    reject('state transfer',lambda:check(9,[modified('m',0)]))
    reject('initial exponential',lambda:check(9,[modified('eah',0)]))
    reject('raw defect',lambda:check(9,[modified('u',36)]))
    reject('raw defect',lambda:check(9,[modified('an',36)]))
    reject('face check',lambda:margin(t,[S//10**5]*4))
    reject('missing return or singular crossing',lambda:check(9,[t]))
    reject('outside chart',lambda:projection(10,launch(10)[1:],[S]*3))
    print('PASS 7 invalid cases rejected')

if __name__=='__main__':
    if sys.argv[1:]==['--controls']:
        controls()
        sys.exit(0)
    patch='--patch' in sys.argv
    ids=[int(j) for j in sys.argv[1:] if j!='--patch'] or list(range(26))
    for i in ids:
        need(0<=i<26,'vertex')
        print(*check(i,patch=patch),flush=True)
    print('PASS',len(ids),'source patches' if patch else 'true center returns',
          len(ids)+ids.count(0),'target tests')

````

### `numeric/chain.py`

````python
<!-- R7 numeric/chain.py 3853 788dcc7952788666169117e9b99b60012bc9121da27b9c9edbc0409cc7d85e37 -->
"""Write independent 16-packet trajectory lemmas and the final return theorem.

Requires sharp9.json from emit9.py and the corresponding Run9A ... Run9P
proof files. The emitted Lean files check all radius and trajectory links
again with kernel reduction. No Python output is trusted as evidence.
"""
from pathlib import Path
import json
import string

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "formal"
BLOCKS = string.ascii_uppercase[:16]


def vec(numbers):
    return "⟨" + ",".join(str(x) for x in numbers) + "⟩"


def write_chain():
    errors = json.loads((HERE / "sharp9.json").read_text())
    assert len(errors) == 256 and all(len(r) == 4 for r in errors)
    errors = [[1, 1, 1, 1]] + errors

    def packet(i):
        return f"shrink p{i} {vec(errors[i])} {vec(errors[i + 1])}"

    for k, letter in enumerate(BLOCKS):
        first = k * 16
        last = first + 15
        lines = ["import Certified", "import TightPhysical", "import Journey",
                 "import Run9" + letter]
        if k:
            lines.append("import Set9" + BLOCKS[k - 1])
        lines += ["", "set_option maxHeartbeats 0", "set_option maxRecDepth 16000",
                  "namespace HHTrial", ""]
        for i in range(first, last + 1):
            lines += [
                f"def q9_{i} : Packet := {packet(i)}",
                f"theorem accurate9_{i} : Accurate q9_{i} :=",
                f"  physicalTight (a := q9_{i}.a) (b := q9_{i}.b) (audit_env audit{i})",
                f"    (by decide +kernel) (audit_residual audit{i} an{i})", ""]
        if k:
            prior = first - 1
            lines += [
                f"theorem pass9{letter} (h : Run 9 {prior} ({packet(prior)}))",
                f"    (a : Accurate ({packet(prior)})) : Run 9 {last} q9_{last} := by",
                f"  have h{first} := advance h a q9_{first} (by decide +kernel)"]
        else:
            lines += [
                "theorem pass9A : Run 9 15 q9_15 := by",
                "  have h0 := start 9 (by norm_num [HH26.Valid]) q9_0 (by decide +kernel)"]
        for i in range(first + 1, last + 1):
            lines.append(f"  have h{i} := advance h{i-1} accurate9_{i-1} q9_{i} (by decide +kernel)")
        lines += [f"  exact h{last}", "", "end HHTrial", ""]
        (OUT / f"Pass9{letter}.lean").write_text("\n".join(lines))

    lines = ["import Land9"] + ["import Pass9" + b for b in BLOCKS]
    lines += ["", "/-! # First return from a neighborhood of vertex nine -/",
              "namespace HHTrial", "open Set", "",
              "theorem full9 : Run 9 255 q9_255 := by", "  have h15 := pass9A"]
    for k, letter in enumerate(BLOCKS[1:], 1):
        i = 16 * k - 1
        lines.append(f"  have h{i+16} := pass9{letter} h{i} accurate9_{i}")
    lines += ["  exact h255", "", "set_option maxRecDepth 40000 in",
              "set_option maxHeartbeats 2000000 in",
              "theorem last9 : landing q9_255 = true := by decide +kernel", "",
              """theorem return9 :
    ∀ x, Patch 9 x → ∃ r ∈ Ioo (1597993313483677222347/10^20 : ℝ) (1597993313483677222373/10^20),
      HH26.First x r ∧ HH26.P x ∈ HH26.region 10 ∧
      gateError (HH26.P x) (HH26.center 10) 5 2 2 ∧ |r - HH26.T 9| < 3/10^19 :=
  uniform_nine full9 accurate9_255 last9

theorem center9 :
    ∃ r ∈ Ioo (1597993313483677222347/10^20 : ℝ) (1597993313483677222373/10^20),
      HH26.First (HH26.center 9) r ∧ HH26.P (HH26.center 9) ∈ HH26.region 10 ∧
      gateError (HH26.P (HH26.center 9)) (HH26.center 10) 5 2 2 ∧ |r - HH26.T 9| < 3/10^19 :=
  return9 _ (Patch.center 9)

end HHTrial
#print axioms HHTrial.full9
#print axioms HHTrial.last9
#print axioms HHTrial.return9
#print axioms HHTrial.center9
"""]
    (OUT / "TrialTight.lean").write_text("\n".join(lines))


if __name__ == "__main__":
    write_chain()

````

### `numeric/emit9.py`

````python
<!-- R7 numeric/emit9.py 3620 34fdb7af225ec4bb310483000d56a071a92e613169480a8dd446ae958b986488 -->
"""Regenerate the vertex 9 Lean data with integer arithmetic.

The output is written only into a *new* directory. Check mode reads
existing files and performs byte-for-byte comparisons in memory.
"""
import json
from pathlib import Path
import runpy
import sys

code = runpy.run_path(str(Path(__file__).resolve().with_name('centers.py')))
S, names, trajectory, norm, ceil, need = (
    code[key] for key in ('S', 'names', 'trajectory', 'norm', 'ceil', 'need')
)


def radii(t, a, eps, sharp):
    pad = ceil(S, 1000)

    def bounds(p):
        width = norm(p[1:]) + pad
        return (p[0]-width, p[0]+width)

    (u, v), (m, M), (n, N), (h, H) = map(lambda k: bounds(t[k]), names[:4])
    X = 360*M*M*H*(115*S-u)
    Y = 144*N*N*N*(12*S+v)
    Z = 120*M*M*M*(115*S-u)
    A = ((3*S**4//10 + 120*m**3*h + 36*n**4)//S**3)*S**3
    B = 198*S//100
    P = ceil(5*S+23*M, 100)
    Q = ceil(S, 100)
    R = ceil(14*S, 1000)

    # Find nondecreasing endpoint radii satisfying all four strict
    # differential inequalities. Products retain their full precision.
    b = a.copy()
    for _ in range(500):
        f, g, j, q = b
        V = X*g+Y*j+Z*q+eps*S**4
        if sharp:
            e = [(V-A*a[0], S**4), (P*f-B*a[1]+S*eps, S),
                 (Q*f+S*eps, S), (R*f+S*eps, S)]
        else:
            e = [(V, S**4), (14*f-180*a[1]+100*eps, 100),
                 (f+100*eps, 100), (14*f+1000*eps, 1000)]
        proposals = [x+y//(16*z)+1 for x, (y, z) in zip(a, e)]
        if all(p <= w for p, w in zip(proposals, b)):
            need(max(b) < pad, 'radii too large')
            return b
        b = list(map(max, b, proposals))
    raise ArithmeticError('no radii found')


def record(values):
    return '⟨' + ','.join(map(str, values)) + '⟩'


def packet(j, t, a, b, exponent):
    def group(keys):
        return record('[' + ','.join(map(str, t[k])) + ']' for k in keys)

    fields = [group(names[:4]), group(names[4:10]), group(names[10:]),
              f'{record(a)},{record(b)},10^{exponent}']
    return f'def p{j} : Packet :=\n  ⟨' + ',\n    '.join(fields) + '⟩\n\n'


def data(tables):
    normal = tight = [1]*4
    packets, sharpened = [], []
    for k, t in enumerate(tables):
        exp = 55 if k < 112 else 38
        eps = ceil(S*10**7, 10**exp)
        b = radii(t, normal, eps, False)
        packets.append(packet(k, t, normal, b, exp))
        normal = b
        tight = radii(t, tight, eps, True)
        sharpened.append(tight)
    need(len(packets) == 256, 'flight length')
    files = {}
    for i, letter in enumerate('ABCDEFGHIJKLMNOP'):
        body = ''.join(packets[16*i:16*(i+1)])
        lean = 'import Packet\nnamespace HHTrial\n\n' + body + 'end HHTrial\n'
        files[f'Set9{letter}.lean'] = lean.encode('utf-8')
    files['sharp9.json'] = json.dumps(sharpened).encode('ascii')
    return files


if __name__ == '__main__':
    if len(sys.argv) == 4 and sys.argv[1] == '--check':
        for name, body in data(trajectory(9)).items():
            path = Path(sys.argv[3]) if name == 'sharp9.json' else Path(sys.argv[2])/name
            need(body == path.read_bytes(), 'mismatch in ' + str(path))
        print('PASS 16 Lean files and sharp9.json match byte for byte')
    elif len(sys.argv) == 2 and sys.argv[1] != '--check':
        directory = Path(sys.argv[1])
        directory.mkdir()
        for name, body in data(trajectory(9)).items():
            (directory/name).write_bytes(body)
        print('Generated 16 Lean files and sharp9.json in', directory)
    else:
        raise SystemExit('usage: emit9.py OUTPUT_DIR | --check LEAN_DIR SHARP_JSON')

````

### `numeric/patch.log`

````text
<!-- R7 numeric/patch.log 1924 6469dfa70f366ad1297bc20b79c308bd003818d45906bb0c081d55e1c07647d3 -->
0 254 151 253 2429608006 192401993 {1: [43034861, 3810985, 7817495], 0: [23736295550, 47307199018, 7817494]}
1 254 151 253 2429608010 192434351 {2: [43037554, 3811204, 7818453]}
2 254 151 253 2429608174 192378739 {3: [43032915, 3810827, 7816806]}
3 254 151 253 2429613590 192372855 {4: [43032480, 3810793, 7816636]}
4 254 151 253 2429792724 192412000 {5: [43037656, 3811236, 7817953]}
5 254 151 253 2435727932 192921528 {6: [43145666, 3820853, 7838255]}
6 254 151 253 2643790631 209116279 {7: [46802560, 4148076, 8500732]}
7 294 182 293 95678854287 7458967320 {8: [1723190425, 152794070, 308879089]}
8 262 157 261 87749813577 6913289201 {9: [1563030338, 138436659, 282652693]}
9 256 152 255 6069346074 479639701 {10: [107644294, 9536252, 19526777]}
10 255 151 254 3286691478 260758305 {11: [58486793, 5178830, 10595775]}
11 254 151 253 2564905908 202991439 {12: [45418879, 4024188, 8249892]}
12 254 151 253 2467189688 195274689 {13: [43691075, 3869697, 7935561]}
13 254 151 253 2440210432 193259083 {14: [43223622, 3827831, 7852181]}
14 254 151 253 2432612043 192724562 {15: [43094730, 3816265, 7829681]}
15 254 151 253 2430460176 192421543 {16: [43045595, 3811964, 7818819]}
16 254 151 253 2429849835 192428325 {17: [43039632, 3811403, 7818485]}
17 254 151 253 2429676639 192425092 {18: [43037521, 3811210, 7818238]}
18 254 151 253 2429627485 192418937 {19: [43036483, 3811120, 7818014]}
19 254 151 253 2429613534 192440738 {20: [43038143, 3811253, 7818647]}
20 254 151 253 2429609574 192437817 {21: [43037870, 3811230, 7818556]}
21 254 151 253 2429608450 192467801 {22: [43040360, 3811432, 7819443]}
22 254 151 253 2429608132 192462564 {23: [43039912, 3811395, 7819288]}
23 254 151 253 2429608041 192361745 {24: [43031493, 3810712, 7816303]}
24 254 151 253 2429608015 192408567 {25: [43035396, 3811029, 7817689]}
25 254 151 253 2429608008 192478315 {0: [43041223, 3811502, 7819754]}
PASS 26 source patches 27 target tests

````

### `prior.txt`

````text
<!-- R7 prior.txt 868 4e7c21e695b01917e7e7850e29406ad0e86d3c15f8c83a60a7f47503ec0a9e38 -->
formal/Block.lean
formal/Box.lean
formal/ChainExists.lean
formal/Cover.lean
formal/Entropy.lean
formal/Exit.lean
formal/ExpStability.lean
formal/Exponent.lean
formal/Factor.lean
formal/FirstExp.lean
formal/FirstVoltage.lean
formal/Flow.lean
formal/Geometry.lean
formal/Global.lean
formal/Growth.lean
formal/HHField.lean
formal/HHIntegral.lean
formal/HHLink.lean
formal/HHRates.lean
formal/HHResidual.lean
formal/Hit.lean
formal/Input.lean
formal/Invariant.lean
formal/Last.lean
formal/Laws.lean
formal/Marker.lean
formal/Model.lean
formal/Moving.lean
formal/Packed.lean
formal/PackedExp.lean
formal/Plan.lean
formal/Returns.lean
formal/Rows.lean
formal/Segment.lean
formal/Slab.lean
formal/Stitch.lean
formal/Tiles.lean
formal/Trace.lean
formal/Tube.lean
formal/Unchart.lean
formal/Vel.lean
formal/Verified.lean
formal/ViaWindows.lean
formal/Walk.lean
full/NOTICE.txt

````

### `proofs.sha256`

````text
<!-- R7 proofs.sha256 12167 cd37eb74dd3f37db6717cf601565de7d429422cdefe40cd781ceac5809da6453 -->
14a4d93ba94e2b5bb3a28792c3f3cd8cf2f2966166957ea51a7bd78eb714a14e  formal/AnCore.lean
19dfc8d14c7dda050ee4ae83423d3bfc41f0b5bc17af01367713e8bd8e3b7a75  formal/AnTrial.lean
3e06121bca700b06b7a4edefb375df21b5369e90e42d2c1668110e39b2d786dc  formal/Arrival.lean
a462cdcc344e5b9f851b4be3abefb92896ce906f6dc3de0d26ba84bafec55111  formal/Audit.lean
8e0c56841ad2707fb44e070d7f59fa8ff5b2f996f96d8a5a07de408d3c98dab5  formal/Block.lean
d9e0ccdca9b1e67602ead5230c0d49ce681787321ae33cb955779dc1a21aa8d8  formal/Box.lean
320899f79cdfa7bde4937dbfec6955605acd9f25ecebca0c17f2601f9e04f969  formal/Certified.lean
db1add54a850354b41a2cdc8c21f95ecc8ef07e2f6125cd14de6ded6939a053d  formal/ChainExists.lean
b1c65555c93f5f2a437ce63bf75019a4eee2762bbc7c5b71b351edd2e45f8b91  formal/Cover.lean
00c3629d72357aa0f06a89f31275129e2b71845a43eba5f65702a09f5feb8b90  formal/ETrial.lean
9502f509bccc56023a8ee90ecc41d3436fdc2f1f8053f0e6814b16beda8fd57a  formal/Edges.lean
c1c560589748978b560e1ef1af188b7a5632e8620851d7961b352907161b5f20  formal/Entropy.lean
a6a2f5822c0c87079b27bf0c38841ddea56c04d8710f5c37260f0ff8af18fa10  formal/Envelope.lean
7d6276e0db5f8bf815f0a666397d8100eb104b1e88068c15b42f6c1294021b8b  formal/EnvelopeBound.lean
509ec5e8dd4d02495f9d535e6601568cb80a7140115d5c68760466acd66a19fd  formal/ErrorFace.lean
814b19f924a0addc9d8d80c365efa377e18ec1b7937cb16a3a6333600bbdcc2b  formal/Exit.lean
453d3cb6eac90d5c218909b3cc113bda884088ad25b07b0b429e9a2bce16b54e  formal/ExpStability.lean
71ffe67b67c4970eb0b887029f55863f2c24711c98a10ccf0e81980f491327ab  formal/Exponent.lean
a0832ebd90909901f2307b9dff09c62edec9003e13b4d1502ed458524ef82a12  formal/ExtraFace.lean
6897792fda53e87643f4b349d2b08dd94c56b0007f079da840387c630fa289ef  formal/Factor.lean
fe0c5128260ca3e3770dc6e2212683c72f94a3c5a666ae58e14196b9cdeb9f3e  formal/FirstExp.lean
2cf13144290f762a862d3dce4a0f3371ec1f17ff58a116b0b0039e546ca877b5  formal/FirstVoltage.lean
86a991d0c86b00afb1d4def035cf02654d71c59cc7d119a78d4c564dae61eb14  formal/Flow.lean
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
7ef0c89d0fa06ee2bc82c17cd8070142f2b9eac00c7ca76b8828e4724ccd48df  formal/Horner.lean
99047ead739ce58b22b596d25ddaa7490c9a634f01410ee311071b5fc0bf3827  formal/InitExp.lean
edc03b4abfd500747af9e0f03c429ca39f0952e61ff633813e3e882bd8640eea  formal/Input.lean
9bd8d81339bf83ee9e683a0f604399c6707e54a936fadd7d6a23b97f35165831  formal/Interior.lean
0943f1d8151c0af64aa1c09bbef43ae0ccb631cb46c14222fd1f1d095af572ad  formal/Invariant.lean
75807ed4ceeb9dc09e3147305f227a53b124afa2099c7c408b1b5c466124cf9c  formal/Journey.lean
10f97ac6c8a56ee921f6d6b92723089019ef4104e00af4a035376e064ff83d72  formal/Land9.lean
afc20055fdac8a98d8bab869609a248f9544c0d2950037decfcd30af83197654  formal/Last.lean
c35527a5d68b31f1eb0a293acdfda383a713c749db86100c6a224015d39be626  formal/Laws.lean
5cc1342a011df09370bd0109c564d4212ec0a4b809157ce70bf989c8fca900a9  formal/Marker.lean
39ed4f2528f0a10eb44bfef3c19362177322af65514d5d9c75ddf8a9956ad5b5  formal/MarkerGrowth.lean
10d38437b26f336bb9d5271924102e884ddf9a150edc3afa7d9406669048c2e3  formal/Model.lean
4d66480ec55ced6f63a11dd6440413520ffd4f89a4740251eb6c60580cd9a955  formal/Moving.lean
7a2b4301c36c8fbc27c58ac55d477db549affec2bd4df2b386d5243bee23f259  formal/Near26.lean
923891ac6c21250a28d5c99473d7897c6f6b6fa1f9edfa1d835a246dfb45ff88  formal/Near9.lean
2ce64fb90e718141fba8a45d728f5c975ac8a7c729232771cd339b64d8553dda  formal/Negative7.lean
da9b34f2d6f5c0c329533026167e13512119c3f4a15bf56ada6be9e8e97905b6  formal/NineHomeo.lean
d9367d2cde52e4f916c2bfadc9a9658616e49a0b7ca4400459ad6aa33a2c7533  formal/PTrial.lean
f4dfba9e6b8fa1b66334192e10f242d90b28f7ef23c45e5430a5c94b9a7148b2  formal/Packed.lean
9a7fd5dcd6ce967013d9dda64eac9104475c4a08f5b06c71759e5f6d65e51139  formal/PackedExp.lean
84bf27ce4affdb0383e51358e0f056d61b8aa6d2baac7f7378df6a20349fcdce  formal/Packet.lean
d022509361e927bb5d92179f082897ddf79ffd012d0a85bd3e2bd8be80f78682  formal/Pass9A.lean
540d33eb2085f16156b62f0c4cdbee8734f3359f03c7e84a3e930de0121e8fcd  formal/Pass9B.lean
f8face135f26ac1183f2ed59977a41e573a1e2d6d0426397963f65fe68c5499d  formal/Pass9C.lean
1cc765dddee1a8c0ebd9e01de5c07a8777d4ab14f9373ea9e88e63eda7494a75  formal/Pass9D.lean
76e78dce86cd62a231b064dcc34d42f5c512b968d35b8237d587e4e521f15a87  formal/Pass9E.lean
64eaaf71a133fa93ba633b3373e7c39b0cac44dc3b1f3a0a11b516a1417325c2  formal/Pass9F.lean
75784cc02ac2e4748e43c9bab88c849bd6118169ff34add4e2e8c77eb806942f  formal/Pass9G.lean
75132e0ee1333cdaf5ca46b0506ee4a039f12502846821104d83923e5362e77e  formal/Pass9H.lean
f9ee3254637b834a7dbb8752f135e4b49dedb05a2414229910c04930c2324a32  formal/Pass9I.lean
1a3e1f16ad3fdc5ac324b334a30d2c6eac1cd2689751383d7242dcddc63243c0  formal/Pass9J.lean
31d820aca3e6890af18ef1dc06f11cd8c7d9a47fd03a044d67045c791848db6c  formal/Pass9K.lean
153fcbb4e64234055c36757790c5140639f88b85d15b1f52e13aecdb5e003b99  formal/Pass9L.lean
af8696f4e29979b17f0b2f7a8f0bba91c63b807f8a4e91a4a0a4d2552cd5b22c  formal/Pass9M.lean
3a95795ca61092caf75a31a11968f8564fa76a27154ac1b0023abc7b325f4403  formal/Pass9N.lean
125783115bc4a440907c764e9401ea887d95903f4c891684fdc6b01d207e9dab  formal/Pass9O.lean
06a13b20cf43c58809a54778c5727b2f60409082f554822f04beba48e52a2466  formal/Pass9P.lean
27df37fb31765ba4741334c0e3fb05407491fa8de2e26e184be89c7bfe3513bd  formal/Physical.lean
81ad002b313b952f77aa2cc2a664bd0bec82c4a6a9cbccab0950fdd37daf1138  formal/Plan.lean
5892dfe7f70e44378bf0fd926ca891588854a56326396e069625e5e546f596c8  formal/RateSound.lean
70a26d2e3aaa61548ea8ba341fe8e366acc10a1f45891b4d7181a4480a0430f1  formal/Residual.lean
ef0b7afcae0e11ef5cc18a763cb5165575b6b9f0ed6e5061dd7dff0eb77dd757  formal/Return26.lean
aab3a9bf4985d7c94e44c5eceb1a74e852009c22aabff6230ed0b0701c367abb  formal/Returns.lean
d91134294e0c7607718b4a842adf404d4803db0990822dea249c0019954a9d68  formal/RoundSeven.lean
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
ad72bdb6f79bbd6bcb62cd45ff2e84a176ca234ab25fdd53bc154bf7223ac704  formal/TestTools.lean
55e15eea932490b98b6bd2d09fa4f419c2cd96927683b5b9bf8ff9f371a231f3  formal/TightBound.lean
856d947e96ffaa3cf60d7b59e443113546dcf42082a4e6f5546f27db8f7e3ce0  formal/TightEnvelope.lean
d4e394a785db7c4638a6de89c1fa28d6b0575656b299898aedaa007b72bac745  formal/TightPhysical.lean
2deb0c31ae8218cf2ca35a864e5ded1afd95ec5464ca22c3fedc95591cd6b385  formal/TightSodium.lean
b7f17d2a429a61e1cbdd14d1998fee644d033e7abc32cc3aa9915e1a09b422e6  formal/Tiles.lean
3cf29a3cbfc18658e12136d79948b8158faec18aa49b0c4d11d6cf5deb64a7ee  formal/Tilt9.lean
1e7fe69e69131b8aa279dbc1b43e0ef72c71af6d240f198afdf8d651703859bd  formal/TiltChart.lean
a59fd0c593804d71f92d439231d660551788b96eb87eb5c7400f89791cb92917  formal/Tilted.lean
740879e91b290805e791099ced2bf84cd2dbd74b91ad6de5197bce0f8263acbe  formal/Trace.lean
85f73150e75c86a93be5a50f86773fada3d8f2dbb87f856302980c118fba09fa  formal/TrialTight.lean
4262b4d1a08a7ad1e36e37af08db74d54852db516bf0f49f744f0a1cc79a2b67  formal/Tube.lean
c2cec97841831575514842ee568c83ef7ebffa04c9507e7ce123be7a8eb63b46  formal/Unchart.lean
a4d9d7d967269ba58a67bbbd7a9aaac5bc117e25b12dd98e792b4fd8307b3d74  formal/Vel.lean
13169c5540faf0aba661bb92674ee2f52eb6724fd636ed0f5e88afee16315113  formal/Verified.lean
cb187fa673095befe70536742120e69481bc61f07335b0df4605d2a4508cad7d  formal/Vertices.lean
92714c432c30123b72b9fec535b7ac1e12ccf4e1cc473bc5a06d0f81547e4928  formal/ViaWindows.lean
b4da7235f0e83facfcf6fc1ce6eb4bec728ab9453d19b62b8d69526ea31466d7  formal/VoltageFace.lean
b692080ec8ea6dec1b8dc90022eab52b361373cabe1ba8e97aa7b83f1d48470d  formal/Walk.lean
ab81e239ee9c6c05e476a4e7d99b77cbf47f0765b64bb38e157142c80c3cd17c  numeric/sharp9.json

````

### `regenerate.py`

````python
<!-- R7 regenerate.py 2222 443d9b5fcc51ede1ff0923a04002f6f15e28f39233237b870ef46055e27edfcc -->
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
        numbers = path/'numeric'
        run(numeric/'emit9.py',formal)
        numbers.mkdir()
        (formal/'sharp9.json').rename(numbers/'sharp9.json')
        for k,c in enumerate('ABCDEFGHIJKLMNOP'):
            (formal/f'Run9{c}.lean').write_text(runfile(k,c))
        copyfile(numeric/'chain.py',numbers/'chain.py')
        run(numbers/'chain.py')
        hashes = {name:val for val,name in (s.split() for s in (root/'proofs.sha256').read_text().splitlines())}
        count = 0
        for f in [*formal.glob('*.lean'),numbers/'sharp9.json']:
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

### `replay/README.md`

````markdown
<!-- R7 replay/README.md 21133 b362379c8e178bc80d6af50b85494fab6dc7b98e40b116692f48eb4a5a97defa -->
# Direct tilted covers of the 26-vertex return graph

The result here is a computer-assisted argument. Its numerical part needs review. The Python program does not call Lean. The real algebra in `Gramian.lean` and `GramTrack.lean` and the symbolic arguments in the accompanying Lean sources do not by themselves verify these numerical inputs.

## Claim and computation

For the 1952 space-clamped Hodgkin–Huxley equations with $E_L=10.613$ mV in the depolarization convention, fix the exact real current $J_0=78575827403/10^{10}$ µA/cm². The section is $u=9/2$ mV crossed upwards. The physical coordinates are $u,m,n,h$. Time is in milliseconds. Use precisely the 26 centers, affine gate chart with columns $A,B,C$, trial times $T_i$ and clock radius $\eta$ of `Vertices.lean`. A vertex chart point is
$$
x_i + A a + B b + C c,
$$
where the three gate columns have zero voltage component. Write $i\to j$ for $j=(i+1)\bmod 26$ or $i=j=0$.

Each row of `tilts`, divided by $10^{12}$, gives $(\alpha_i,\beta_i,\gamma_i)$. For every $\nu,b,c\in[-1,1]$ put
$$
a=\alpha_i\nu+\beta_i b+\gamma_i c .
$$
The script checks $\alpha_i\ne0$ and $|\alpha_i|+|\beta_i|+|\gamma_i|<1$. Use the same launch strip for both edges out of 0. For each edge and every point of its strip the solution has a first upward return at $T_i-\eta\tau$, with precisely one earlier contact after departure, strictly downward. Express the return in the extended chart of $j$ as $(a',b',c')$. The maxima of the computed upper bounds, rounded away from zero, are

$$
|a'-1.5\nu|\le0.023717,\quad |b'|\le0.524302,\quad
|c'|\le0.000064,\quad |\tau|\le0.681246 .
$$

Thus each pair of opposite $\nu$ faces straddles the whole next chart in its first coordinate. The other two coordinates are strictly interior throughout. On the single central launch $(\nu,b,c)=(0,0,0)$ the maxima of the four upper bounds are $0.023717,0.047306,0.000012,0.000019$. The two target boxes for source 0 overlap. Their simultaneous membership at a single hit is consistent. Chart centers are trial points, with no assertion of exact periodicity.

Run in this directory with CPython 3.12, standard library only.

```sh
python3 -I verify.py
python3 -I verify.py 9
python3 -I controls.py
python3 -I columns.py
python3 -I rates.py
```

A successful full run reports 27 edges, 6655 distinct physical steps, and 6909 with the shared departure counted twice. The second command runs just the edge $9\to10$ with 256 steps. For that edge the four upper bounds in millionths are $(28,324174,21,403644)$ for the whole strip and $(28,3,9,1)$ for its center. The transcript is in `cover.log`. The control script checks signed operations against rational arithmetic and rejects eight alterations, including a reversed face orientation, a wrong destination, and three bad time or crossing checks. No input files or third-party packages are required for `verify.py`.

The two final commands use explicit columns and exact rational elimination for the terminal projection, then check the shared rate coefficients by independent intervals. Sections 5 and 6 explain these checks. A second way to compute the ODE rate remainders and derivative bounds appears in `RealRates.md`.

## 1. The physical step and its proof obligations

The local solver through `one_step` follows [the pinned Round 5 graph verifier](https://github.com/bigdog69-lab/left-to-solve-biology/blob/57fc0f28c803768bbd9a9071d11a893dcdf441b5/evidence/hodgkin-huxley-fold-of-cycles/bigdog69-lab-5/run.py) with the integer product helper renamed. That file's SHA-256 is `baf50858bf5b874880d42e23f4c162a012cd6f0733d2be9e1c048a74b8e56d26`. The new proof uses only that verifier's local endpoint and all-times bounds. The proof here does not call its multi-step shooting routine, inversion or edge tests. Reuse of the step arithmetic means this check is not an independent validation of that kernel. The new parts concern the specific tilted strips, direct propagation, signed terminal projection and graph covering.

The grid denominator of the local solver is $S=2^{118}$. All quantities in the following formulas are physical real values unless integer units are specified. The current numerator is $\lfloor SJ_0\rfloor$, with one grid unit allowed for its rounding. For a positive integer vector of radii, use $R$ for the corresponding diagonal matrix in physical units. For center $x$, duration $d$ and $\|v\|_\infty\le1$, the local estimate is

$$
\phi_d(x+Rv)=y+Av+\epsilon(v),\qquad |\epsilon_i(v)|\le e_i .
$$

Here $A$ is a local four-column matrix, distinct from the first chart column. The launch box applies to all four inputs. Each scalar defect can have any sign and can depend on the initial condition. The same step verifies either the sign of the section displacement throughout or a strictly signed voltage derivative throughout. The final unit input domain is real. The inherited kernel also bounds the polynomial calculation on a doubled domain.

### Rates

Write $\psi(z)=1/\int_0^1 e^{tz}\,dt$. With this nonsingular expression the forward and backward rates in the three gate equations $g'=\alpha_g-(\alpha_g+\beta_g)g$ are
$$
(\psi((25-u)/10),4e^{-u/18}),\quad
(\psi((10-u)/10)/10,e^{-u/80}/8),\quad
(7e^{-u/20}/100,1/(1+e^{(30-u)/10})).
$$

In `rates`, $D=2^{208}$ is the temporary denominator. The exponential arguments at the center have absolute value at most 4. Multiplying an exponential series term by the argument and dividing by its new index costs less than $1/D$ per floor. Across all preceding floors, any single term has error at most $e^4/D<55/D$, by bounding each consecutive product of divisors below by the corresponding factorial. The tail is at most $2\cdot4^{85}/85!<1/D$. For the integral denominator of $\psi$, the coefficient of the $k$-th voltage displacement power is the sum of the exponential terms with each term $j$ divided by $j+k+1$, followed by division by $k!(-10)^k$. This gives the extra divisions in `psi`. Across summation and floors the direct rate and denominator coefficients have errors below $2^{15}/D$ each.

For a reciprocal through degree $q$ in the truncated polynomial algebra, use the absolute coefficient sum norm. The computed polynomial $Q_0$ has this norm at most 10 by a checked inequality. Triangular floor division using the computed denominator leaves at most $56/D$ residual in each coefficient because the positive constant coefficient is below 56. The exact denominator $T$ therefore satisfies $\|1-TQ_0\|\le s=(q+1)(56+10\cdot2^{15})/D<1/2$. A geometric series gives $\|T^{-1}-Q_0\|\le10s/(1-s)$. This allows the extra division of the potassium rate and final floor to the state grid. Each returned coefficient has absolute error at most $2/S$.

For the Taylor tail only, use the closed complex disk of voltage radius 24. The argument of the integral denominator there has real part at least $-6.4$ and imaginary part at most $2.4$ in magnitude. Rotating its exponential integrand by minus half the argument's imaginary part gives real part at least $e^{-6.4}\cos(1.2)>1/2000$. The same rotation bounds $1+e^z$ away from zero. The direct rates have magnitude at most $4e^{4+24/18}<2000$. Thus the six rates are holomorphic there and the absolute value of coefficient $k$ is at most $2000/24^k$. For a voltage displacement $w\le3$ and $r=w/24$, geometric summation bounds the value tail by $2000r^{q+1}/(1-r)$ and the derivative tail by $(2000/24)(q+2)r^q/(1-3/24)^2$.

### Polynomial and tube bounds

On normalized time $t\in[0,1]$, `polyfield` constructs degree-18 polynomials $X$ affine in the four scaled inputs. For each polynomial store the norm given by the sum of absolute coefficients and a uniform remainder. On multiplication, charge the propagated old errors, the product of the two linear-part norms, and all products of time degree above $q$ involving at most one linear part. `Poly.prod` implements the latter via suffix sums. There are five floors per retained time degree. For powers of the voltage displacement, time degree is at least the power minus one when at most one input-linear factor is retained, since the constant part of the initial displacement vanishes. This justifies skipping structurally zero coefficients. The six rate series then use the coefficient errors, the discarded-power bounds, the analytic tail and fresh floors. Subsequent multiplications give errors $E_i$ for the physical field, with the leak and ionic terms included.

Writing $F_{i,q}$ for the highest retained time coefficient of the field, the integral defect has componentwise bound
$$
D_i=5q/S+d(E_i+\|F_{i,q}\|/(q+1)).
$$
This follows by integrating all earlier coefficients with at most five floors per order. Include the current allowance for voltage. The box centered at the step start has radii $w_i$ equal to the polynomial variations plus $\lfloor S/10^8\rfloor/S$. `lipschitz` bounds the absolute Jacobian $L$ there by the product rule applied to the ionic currents and rates, using the preceding derivative tail estimate. The voltage equation is
$$
u'=J_0+120m^3h(115-u)-36n^4(u+12)+0.3(10.613-u).
$$
`error_budget` exhibits positive radii $r$ smaller than the padding with $D+dLr<r$. A first-contact argument gives $|\phi_{dt}-X(t)|<r$ throughout. In this estimate the input radius was doubled in `one_step`. Halving its output linear columns to obtain the real unit-domain estimate costs one state-grid unit per odd coefficient sum, covered in the returned error.

The voltage field at the nominal state is covered by the constant term computed by `polyfield` plus $(10^9+1)/S$. In fact the rate-center test implies $|u|\le65$, and the gates are in $[0,1]$. Computing the powers and the product with the driving force costs fewer than $3\cdot200+1$ grid units per ionic term before multiplication by the conductance. The forward and backward rate errors and one floor for each gate's loss term cost fewer than ten units. The same estimates apply at the terminal center. For the speed sign add the Jacobian bound times $w$.

## 2. Keeping correlations throughout a flight

From here the interval grid denominator is $Q=2^{144}$. `Box` uses lower and upper integer endpoints, exact signed addition and negation, and all four products with outward floors and ceilings. Reciprocals require strict separation from zero and reverse endpoints. Input rational coefficients are enclosed by `rat`. All local solver outputs are converted with their own grid and coordinate factors accounted for.

Let $W$ be a fixed positive diagonal scaling for one flight. The current center is $x_j$, and the normalized state at step $j$ is $y_j=W^{-1}(x_{\rm true}-x_j)$. The three input coordinates $p=(\nu,b,c)$ persist throughout. Set $V_0$ to the physical gate chart composed with the tilt and scaled by $W^{-1}$, and $C_0=0$. The exact invariant is
$$
y_j=V_j p + z_j,\qquad
|r^T z_j|^2\le4j\,r^T C_j r
\quad\text{for every real row }r^T .
$$
There is no probabilistic interpretation. For the next step, choose each physical radius $R_{ii}$ large enough to contain
$$
W_{ii}\left(\sum_k |V_{j,ik}|+\sqrt{4j\, C_{j,ii}}\right).
$$
The code chooses a 1 percent margin and a small floor and checks inclusion by integer comparison. This legitimizes the local step even though some states of its input box are unreachable.

With $M=W^{-1}A R^{-1}W$ and $u=W^{-1}e$, update
$$
V_{j+1}=M V_j,\qquad C_{j+1}=M C_j M^T + {\rm diag}(u_i^2).
$$
Indeed $z_{j+1}=M z_j+\varepsilon$ with $|\varepsilon_i|\le u_i$. The old term in direction $r$ is bounded by $\sqrt{4j\, r^TM C_j M^Tr}$ and the new one by $\sqrt{4\sum_i r_i^2u_i^2}$. Cauchy–Schwarz in two dimensions proves the invariant for $j+1$. Keeping the signs in $M C M^T$ preserves cancellations even when the box radii are very different. Entrywise interval operations enclose the exact matrices. Every square root is an outward integer square root. This part costs a fixed number of small matrix operations per time step.

The distinct consecutive event tags must be rise, high, fall, low, rise. High and low are strict section-displacement signs on entire time slabs. Rise and fall are strict speed signs there. Since the trajectory starts exactly on the section this certifies the initial departure and precisely one earlier downward hit, with no grazing, provided the final upward hit is in the last increasing piece or its verified extension.

## 3. Clock elimination at the next upward hit

Use $T=T_i$, $x_*=x_j$ for the destination vertex center, $x_N$ for the final nominal state, and $\Delta=W^{-1}(x_N-x_*)$. The preceding bounds give a physical box of radii $z$ about $x_*$ at time $T$. With $f$ the grid approximation to the central vector field, the script exhibits $w,s$ with $s$ bounding the field variation from $f$ throughout the $w$ box and
$$
w_i>z_i+\eta(|f_i|+s_i),\qquad
\eta(f_0-s_0)>z_0.
$$
By first exit, the true solution stays in that box on $[T-\eta,T+\eta]$. The voltage increases strictly and crosses the section there, by integration of the lower speed bound in both directions. Since $\eta$ is shorter than the last step, the bracket overlaps only the final increasing piece when going backwards from $T$. This is the first upward return, at $T-\eta\tau$ for some $|\tau|<1$.

Let $F$ be $\eta f$ floored to the physical grid and $K=W^{-1}[A,B,C,F]$ using the chart columns. The inverse $H=K^{-1}$ is enclosed by signed cofactor expansions with a determinant interval excluding zero. This also proves the gate chart is nonsingular. At the return,
$$
(a',b',c',\tau)^T = H(\Delta+V_N p+z_N+\rho),\qquad
|\rho_i|\le W_{ii}^{-1}(\eta s_i+1/S).
$$
This identity follows by integrating from the actual hit to $T$, allowing either time orientation. In row $h$ of $H$ the constant and error allowance is
$$
|h\Delta|+\sqrt{4N\,h C_N h^T}+\sum_i |h_i|\,|\rho_i|_{\rm upper}.
$$
This gives the center bound. Add the row sum of absolute values in $H V_N$ to cover the whole strip. In the first row subtract $3/2$ from the first coefficient before taking that sum. This final signed projection is important because large contributions representing the same uncertain crossing time cancel.

## 4. From the cover to chaos

For any path across the source chart from $a=-1$ to $a=1$, the continuous coordinate $(a-\beta b-\gamma c)/\alpha$ goes from beyond one end of the unit interval to beyond the other. Choose a closed subpath crossing that interval without leaving it. On this subpath the verified first return is continuous by strict transversality and exclusion of earlier tangencies. The first output coordinate crosses the destination cube, while the other two remain strictly inside. Another restriction gives a complete path across the target. Iterate this argument for each finite word, then use compactness and diagonal limits to realize every two-sided admissible path. The closed strip restrictions matter at the limit. Transversality and the time brackets ensure that limiting matches use the same first-return map.

Vertex 7 is separated in the physical $h$ coordinate from every other vertex by more than $10^{-6}$, checked on the whole charts. Each block of 26 transitions can either wait at zero or go once around the cycle. Its bit is read at offset 7. Thus distinct binary words give separated orbits and entropy at least $(\log 2)/26$ per return on the compact set of realized section states. The proof requires neither uniqueness of an orbit with a given code nor uniform hyperbolicity. It does not establish attraction or describe typical trajectories.

The stronger symbolic result in `HH26.Tilted.chaos` uses the full graph growth bound $\log(1097561494232327/10^{15})$ per return. The formal implication assumes the physical covering inequalities. The calculation above provides numerical evidence for that premise outside Lean.

## 5. Alternate check without a Gram matrix

`columns.py` calls the same local ODE kernel and uses the main program to propose a sequence of input radii $R$. It rechecks each input inclusion, the timing, the crossing sequence and the four terminal bounds independently of the Gram recurrence. Keep a matrix $Z$ in physical units whose columns represent the three launch inputs and a separate scalar in $[-1,1]$ for every local error. Its grid denominator is $Q'=2^{160}$. Floor each initial column, allowing three units in each row for the three floors. At each step require the absolute row sums to fit inside the proposed radii. Floor the exact transfer $A R^{-1}$ entrywise to the grid of denominator $2^{120}$ before multiplying $Z$. On the true input this costs at most $\sum_i R_{ii}/2^{120}$ in each row. Floor all resulting columns to the $Q'$ grid, charging one unit for each. Append a diagonal block with the local error bound plus both floor allowances rounded upwards. This preserves every earlier error direction separately.

At the final section, repeat the time bracket proof using a wider trial tube. Instead of interval cofactors, use exact rational Gauss–Jordan elimination on $[A,B,C,\eta f]$ in physical units. This clock column needs no rounding allowance. Apply the exact inverse to the offset and all columns, subtract $3/2$ from the first response coefficient, sum absolute values and charge the field variation through the absolute inverse. This alternate implementation is more expensive and shares local ODE arithmetic. It tests whether the main proof relies on an error in the propagation, scaling, or clock inversion.

The independent projection test in `columns.log` accepts all 27 edges. Its four maximum bounds, in millionths, are $(23720,524301,66,681246)$. The largest explicit matrix uses 1183 error and parameter columns.

## 6. Recomputing rate coefficients by intervals

Both versions of the local solver use the same `rates` function. To check this dependency, `rates.py` reruns the main verifier and independently encloses every Taylor coefficient requested at a step center or target. It uses denominator $2^{176}$ and interval recurrence for each exponential series through term 100. For $|z|\le4$, the omitted absolute tail satisfies
$$
2\cdot 4^{101}/101! < 2^{-176}.
$$
The same estimate applies after multiplying each term $j$ by $1/(j+k+1)$ to integrate against $t^k$ for a forward gate denominator. One grid unit is therefore added in both directions. Apply the exact rational factors of each rate with outward rounding.

For coefficients $d_i$ of a denominator and numerator $1/a$, compute interval enclosures of
$$
q_k=\frac{\mathbf1_{k=0}/a-\sum_{j=0}^{k-1}q_j d_{k-j}}{d_0}.
$$
The program checks a strictly positive lower bound on $d_0$, takes all four endpoints in each product, and keeps full integer precision in the products before division. It compares both endpoints with the coefficient returned by the main verifier, requiring error at most $2/S$. The total number of comparisons is $6(6655\cdot19+27\cdot11)=760452$, counting one per coefficient. The transcript is `rates.log`. This is an arithmetic check of the center coefficients. The remainder over a finite displacement still uses the estimates of Section 1 or `RealRates.md`.

## 7. Scope of the Lean connection

The theorem `HH26.Gram.chaos` in `GramTilt.lean` accepts a family of witnesses indexed by the 27 edges. The `Data.Linear` hypotheses describe the exact real objects enclosed in this calculation. Use the cumulative step durations for `mesh` and the scaled nominal centers $W^{-1}x_n$ for `c`. The radii `R` and errors `e` are divided componentwise by $W$. At the terminal index choose `R` to enclose the output of `total`. The first three rows of the exact inverse in Section 3 give `H` and the scaled clock column $W^{-1}F$ gives `tick`. The inverse identity is affine in the three chart coordinates and a scalar. The quantities `arc` and `b` bound the short-arc error and the projected Gram error, respectively.

The two `Data.Physical` hypotheses are the one-step endpoint estimate on each admitted box and a first-return bracket with a bound on the difference between the actual short arc and the signed clock column. The latter may use membership in all admitted boxes. No returned gate inequality is a hypothesis. `Data.trace` proves the Gram bound along the actual HH flow by induction. Then `Data.edge` derives the domain inclusions and obtains the three covering inequalities from the signed projection. The family theorem then applies `Tilted.chaos`. The outstanding formal work includes proving those hypotheses for the concrete data and checking the finite arithmetic in Lean.

## Sources

The numerical chart is adapted from Chase Hendrick's [hh-dynamics](https://github.com/ChaseHendrick/hh-dynamics/tree/7c19e93d2c24bfd289e62b82dcbe0047a17dfe5e) data, copyright 2026 Chase Hendrick, Apache-2.0, see the accompanying notice. Chart entries are rounded and rescaled. The centers and nominal times are the Round 5 26-cycle guesses. The new tilt coefficients were proposed by approximately inverting the first unstable output row of the linearized central return, using a gain of 1.5. The proposal need not be trusted. The proof uses only the displayed integer inequalities tested on the final data.

````

### `replay/RealRates.md`

````markdown
<!-- R7 replay/RealRates.md 2963 c848c28084984fcfebfdc70c8622fc7ca375b58ce452416e916826c9adc74dcd -->
# A second rate and tail calculation using only real analysis

`verify_real.py` uses the same tilted strips, centers and defect propagation as `verify.py`. It replaces the complex circle estimate and all derivative tails of the six rates. This is a second check of those parts. It shares the polynomial product code and the rest of the calculation. The file `real.patch` records the changes for review. The full alternate checker runs directly.

```sh
python3 -I verify_real.py
python3 -I controls.py real
```

This run also accepts all 27 transitions, with maxima in millionths of $(23735,524306,74,681247)$ for $(|a'-1.5\nu|,|b'|,|c'|,|\tau|)$. The log is `real.log`. The control run matches `controls.log` using the separately computed baseline for edge 9 to 10.

Write $w$ for the real voltage variation in physical units, at most 3. Every rate center has its absolute exponential argument bounded by 4. For the direct exponentials a Taylor remainder of degree $q$ is at most
$$
400 (w/18)^{q+1}/(q+1)!,
$$
by the real Taylor theorem, since the largest coefficient in front is 4 and $\exp(4+3/18)<100$.

For the other rates write $g=N/D$ with $N\in\{1,1/10\}$, and denominator either $1+\exp(z)$ or $\int_0^1 \exp(tz)\,dt$. The argument varies by at most $w/10$. In both cases $D>1/100$. For a Taylor polynomial of degree $k-1$ in voltage, $k\ge1$, the absolute denominator remainder is bounded by $100(w/10)^k/k!$. This follows termwise for each fixed $t$ from $\exp(4+3/10)<100$ and remains true after integrating.

Let $P(v)=\sum_{j=0}^q a_j v^j$ be the exact Taylor polynomial of $g$ in the displacement $v$, and $D_{q-j}$ the degree $q-j$ polynomial of the denominator. By the product rule for Taylor polynomials,
$$
\sum_{j=0}^q a_jv^j D_{q-j}(v)=N .
$$
Subtract $P(v)D(v)$ and divide by $D(v)$. Applying the bounds above, with $|v|\le w$, gives
$$
|g-P|\le 10^4\sum_{j=0}^q |a_j|\, w^j (w/10)^{q+1-j}/(q+1-j)!.
$$
The integer code substitutes the absolute value of each rounded coefficient plus two grid units, using the rounded-coefficient argument from the main proof. The estimate simultaneously covers the two removable singularities.

For the gate Jacobian, the voltage slopes of sodium activation, potassium activation and sodium inactivation's backward rate are globally bounded by $1/10,1/100,1/40$, respectively. Indeed the slope of $\psi$ is between $-1$ and zero, including at the removable singularity. This follows from monotonicity and $\psi(-x)=\psi(x)+x$. The logistic slope has magnitude at most $1/4$ before argument scaling. These real inequalities are also proved in the Round 6 Lean modules HHRates and HHField. Bound the rate values by their center enclosures plus the slope allowances. Each direct exponential is bounded by the center upper value times $6/5$ since $\exp(3/18)<6/5$, with slope bounded by this value divided by the denominator in its exponent. This supplies all quantities needed in `lipschitz` on the real tube.

````

### `replay/columns.log`

````text
<!-- R7 replay/columns.log 998 4dbc59b894491bb17b08cfae5a9f7aa4b79d31cd0545123a403ea12cd5589999 -->
edge cols | |a'-1.5nu| |b'| |c'| |tau| (upper ppm)
0->0 1023 | 23720 331126 12 346501
0->1 1023 | 26 283823 12 346501
1->2 1023 | 26 283823 12 346501
2->3 1023 | 26 283823 12 346501
3->4 1023 | 26 283823 12 346501
4->5 1023 | 26 283828 12 346507
5->6 1023 | 26 283982 12 346705
6->7 1023 | 27 289255 14 353434
7->8 1183 | 72 403758 42 553693
8->9 1055 | 40 524301 66 681246
9->10 1031 | 28 324174 24 403644
10->11 1027 | 27 294068 15 361074
11->12 1023 | 27 286646 13 350521
12->13 1023 | 26 284618 12 347633
13->14 1023 | 26 284048 12 346822
14->15 1023 | 26 283887 12 346592
15->16 1023 | 26 283841 12 346527
16->17 1023 | 26 283828 12 346508
17->18 1023 | 26 283825 12 346503
18->19 1023 | 26 283823 12 346502
19->20 1023 | 26 283823 12 346501
20->21 1023 | 26 283823 12 346501
21->22 1023 | 26 283823 12 346501
22->23 1023 | 26 283823 12 346501
23->24 1023 | 26 283823 12 346501
24->25 1023 | 26 283823 12 346501
25->0 1023 | 26 283823 12 346501
PASS 27 edges, worst ppm 23720 524301 66 681246

````

### `replay/columns.py`

````python
<!-- R7 replay/columns.py 4300 b296dcaacf13b374bb2ceb320f50df2d33475153bdc0b3008ec708931f5cd79a -->
"""Cross-check the 26 flights without a Gram matrix or dyadic inverse.

Uses verify.py for each local ODE transfer, input box guesses and field
evaluation. No use of its Gram/interval propagation results to certify the
guesses. Instead keep one column for every independent local error, and
project them by exact rational elimination with an unrounded clock column.
"""
from fractions import Fraction as F
from pathlib import Path
from math import ceil, lcm
import runpy
import re

v=runpy.run_path(str(Path(__file__).with_name('verify.py')))['flight'].__globals__
S=v['S']
Q=1<<160
M=1<<120
I=range(4)
D=10**12
E=v['eta']
B=v['chartbox']
X=v['centers']


def check(condition):
    if not condition:
        raise ValueError('column replay rejected')


# Treat each row returned to verify.flight as an untrusted proposal,
# except for the same one_step local ODE proof used by the main checker.
tape=[]
kernel=v['one_step']


def observed(x,r,dt,n):
    out=kernel(x,r,dt,n)
    tape.append((x,r,dt,*out))
    return out


v['one_step']=observed


def emit(rows,errors):
    return [row+[errors[k] if k==j else 0 for j in I] for k,row in enumerate(rows)]


def launch(tilt):
    a,b,c=tilt
    check(a!=0 and abs(a)+abs(b)+abs(c)<D)
    rows=[[Q*z//(S*D) for z in (u*a,u*b+h*D,u*c+w*D)] for u,h,w in B]
    return emit(rows,[3]*4)


def replay(i):
    rows=launch(v['tilts'][i])
    t=0
    x=X[i]
    word=''
    for x0,r,dt,y,A,e,w,sign in tape:
        check(x==x0 and dt>0)
        for row,b in zip(rows,r,strict=True):
            check(b>0 and S*sum(map(abs,row))<=Q*b)
        if x[0]-w>v['U']:
            word+='H'
        elif x[0]+w<v['U']:
            word+='L'
        else:
            word+={1:'R',-1:'F'}[sign]
        # Directed flooring at two places. Truncating the matrix costs
        # sum(r)/(M*S) on the true input. Truncating each column costs 1/Q.
        transition=[[M*z//b for z,b in zip(row,r,strict=True)] for row in A]
        new=[[(a*u+b*u1+c*u2+d*u3)//M for u,u1,u2,u3 in zip(*rows,strict=True)]
             for a,b,c,d in transition]
        rows=emit(new,[len(rows[0])+ceil(F(Q*(M*z+sum(r)),M*S)) for z in e])
        x=y
        t+=dt
    check(re.fullmatch('R+H+F+L+R+',word) and dt>E)
    check(t==v['times'][i] and 15*S<t-E<t+E<19*S)
    return x,rows


def inverse(f):
    ext=[[F(z,S) for z in B[k]]+[F(E*f[k],S*S)]+[F(k==j) for j in I] for k in I]
    for k in I:
        j=next(j for j in range(k,4) if ext[j][k])
        ext[j],ext[k]=ext[k],ext[j]
        pivot=ext[k][k]
        ext[k]=[z/pivot for z in ext[k]]
        for j in I:
            if j!=k:
                ext[j]=[z-ext[j][k]*w for z,w in zip(ext[j],ext[k],strict=True)]
    return [row[4:] for row in ext]


def project(x,rows,y):
    diff=[x[k]-y[k] for k in I]
    z=[abs(diff[k])+ceil(F(S*sum(map(abs,rows[k])),Q)) for k in I]
    field=v['polyfield'](y,[0]*4,v['J'],0,10)
    f=[row[0][0] for row in field[1]]
    w=[z[k]+ceil(F(3*E*(abs(f[k])+S//10**5),S)) for k in I]
    jac=v['lipschitz'](y,w,field[4])
    sigma=[ceil(F(sum(a*b for a,b in zip(r,w,strict=True)),S))+10**9+1 for r in jac]
    check(all(S*(w[k]-z[k])>E*(abs(f[k])+sigma[k]) for k in I))
    check(E*(f[0]-sigma[0])>S*z[0])
    bound=[]
    for k,row in enumerate(inverse(f)):
        H=lcm(*(a.denominator for a in row))
        a,b,c,d=[int(H*t) for t in row]
        values=[a*u+b*r+c*s+d*t for u,r,s,t in zip(*rows,strict=True)]
        if k==0:
            values[0]-=3*Q*H//2
        bound.append(F(sum(map(abs,values)),Q*H)
                     +abs(sum(row[j]*diff[j] for j in I))/S
                     +sum(abs(row[j])*sigma[j] for j in I)*E/(S*S))
    check(2*bound[0]<1 and max(bound[1:])<1)
    return [ceil(10**6*z) for z in bound]


def main():
    check(v['J']==78575827403*S//10**10 and v['dJ']==1)
    print("edge cols | |a'-1.5nu| |b'| |c'| |tau| (upper ppm)")
    all_bounds=[]
    for i in range(26):
        tape.clear()
        v['flight'](i,v['tilts'][i])
        x,rows=replay(i)
        for j in ([0,1] if i==0 else [(i+1)%26]):
            bound=project(x,rows,X[j])
            print(f'{i}->{j}',len(rows[0]),'|',*bound,flush=True)
            all_bounds.append(bound)
    print('PASS',len(all_bounds),'edges, worst ppm',*map(max,zip(*all_bounds)))


if __name__=='__main__':
    main()

````

### `replay/controls.log`

````text
<!-- R7 replay/controls.log 524 fab686be4e2cdbcd32d2ac0363042b3a784381b3d5b8bb9d813357a75a467e8d -->
PASS interval corner comparison with fractions 2025 pairs
PASS rejected missing descent by first crossing
PASS rejected extra ascent by first crossing
PASS rejected zero width strip by tilted strip
PASS rejected singular clock by terminal pivot determinant
PASS unmodified 9->10
PASS rejected wrong destination by covering
PASS rejected opposite strip orientation by covering
PASS rejected enlarged terminal uncertainty by bracket and transversality
PASS rejected shifted voltage by bracket and transversality
PASS controls

````

### `replay/controls.py`

````python
<!-- R7 replay/controls.py 2430 80848fbb36007388bcc5dd49c386aa97f39b88a54f5ae84abb4223731355b364 -->
"""Check scalar interval corner cases and reject altered transition data."""
import itertools
import runpy
import sys
from fractions import Fraction
from pathlib import Path

if sys.argv[1:] not in ([],['real']):
    raise SystemExit('usage: controls.py [real]')
real=bool(sys.argv[1:])
g=runpy.run_path(str(Path(__file__).with_name('verify_real.py' if real else 'verify.py')))
Q=g['Q']
Box=g['Box']
I=g['I']
def guard(v):
    if not v:
        raise ArithmeticError("control was unexpectedly accepted")


def reject(name,thunk,reason):
    try:
        thunk()
    except ArithmeticError as ex:
        if str(ex)!=reason:
            raise
        print("PASS rejected",name,"by",reason)
        return
    raise ArithmeticError("accepted altered "+name)


def has(a,f):
    return a.l<=Q*f<=a.r


def corners(a):
    return (Fraction(a.l,Q),Fraction(a.r,Q))


ns=[-3*Q-1,-2*Q,-Q+1,-1,0,1,Q-1,2*Q,3*Q+1]
xs=[Box(a,b) for a,b in itertools.combinations_with_replacement(ns,2)]
for a,b in itertools.product(xs,repeat=2):
    for x,y in itertools.product(corners(a),corners(b)):
        guard(has(a+b,x+y) and has(a-b,x-y) and has(a*b,x*y))
for a in xs:
    if a.l>0 or a.r<0:
        guard(all(has(a.reciprocal(),1/x) for x in corners(a)))
print("PASS interval corner comparison with fractions",len(xs)**2,"pairs")

reject('missing descent',lambda:g['phase_word'](['rise','high','low','rise']),'first crossing')
reject('extra ascent',lambda:g['phase_word'](['rise','high','fall','rise','low','rise']),'first crossing')
reject('zero width strip',lambda:g['flight'](9,(0,1,1)),'tilted strip')
reject('singular clock',lambda:g['adj_inverse']([[g['zero']]*4]*4),'terminal pivot determinant')
base=g['flight'](9,g['tilts'][9])
W,V,C,x,n,events=base
row,zero=g['crossing'](base,10)
expected=[47,324176,29,403644] if real else [28,324174,21,403644]
guard(list(map(g['ppm'],row))==expected)
print('PASS unmodified 9->10')
reject('wrong destination',lambda:g['crossing'](base,7),'covering')
flip=[[-v[0],v[1],v[2]] for v in V]
reject('opposite strip orientation',lambda:g['crossing']((W,flip,C,x,n,events),10),'covering')
bad=[list(a) for a in C]
bad[0][0]=g['one']
reject('enlarged terminal uncertainty',lambda:g['crossing']((W,V,bad,x,n,events),10),'bracket and transversality')
badx=x[:]
badx[0]+=g['S']//10**7
reject('shifted voltage',lambda:g['crossing']((W,V,C,badx,n,events),10),'bracket and transversality')
print('PASS controls')


````

### `replay/cover.log`

````text
<!-- R7 replay/cover.log 1363 baa2cb31d9de874f4e56cca55bbf1edf7699a61b240a7ca6fc6d717541905fcc -->
edge steps | |a'-1.5nu| |b'| |c'| |tau| | center estimates (same order), upper ppm
0->0 254 | 23717 331126 9 346501 | 23717 47306 9 1
0->1 254 | 24 283823 9 346501 | 24 3 9 1
1->2 254 | 24 283823 9 346501 | 24 3 9 1
2->3 254 | 24 283823 9 346501 | 24 3 9 1
3->4 254 | 24 283823 9 346501 | 24 3 9 1
4->5 254 | 24 283828 9 346507 | 24 3 9 1
5->6 254 | 24 283982 9 346705 | 24 3 9 1
6->7 254 | 24 289255 11 353434 | 24 3 9 1
7->8 294 | 119 403769 40 553704 | 119 22 11 19
8->9 262 | 53 524302 64 681246 | 53 6 12 1
9->10 256 | 28 324174 21 403644 | 28 3 9 1
10->11 255 | 25 294068 12 361074 | 25 3 9 1
11->12 254 | 24 286646 10 350522 | 24 3 9 1
12->13 254 | 24 284618 9 347633 | 24 3 9 1
13->14 254 | 24 284048 9 346822 | 24 3 9 1
14->15 254 | 24 283887 9 346592 | 24 3 9 1
15->16 254 | 24 283841 9 346527 | 24 3 9 1
16->17 254 | 24 283828 9 346509 | 24 3 9 1
17->18 254 | 24 283824 9 346503 | 24 3 9 1
18->19 254 | 24 283823 9 346502 | 24 3 9 1
19->20 254 | 24 283823 9 346501 | 24 3 9 1
20->21 254 | 24 283823 9 346501 | 24 3 9 1
21->22 254 | 24 283823 9 346501 | 24 3 9 1
22->23 254 | 24 283823 9 346501 | 24 3 9 1
23->24 254 | 24 283823 9 346501 | 24 3 9 1
24->25 254 | 24 283823 9 346501 | 24 3 9 1
25->0 254 | 24 283823 9 346501 | 24 3 9 1
PASS 27 edges, 6655 distinct steps, 6909 with multiplicities
worst ppm 23717 524302 64 681246 center 23717 47306 12 19

````

### `replay/rates.log`

````text
<!-- R7 replay/rates.log 1404 a3a6b486db8d1924071c78b3b264abdbce2eddc6404595e7f439819ff92f2e0b -->
edge steps | |a'-1.5nu| |b'| |c'| |tau| | center estimates (same order), upper ppm
0->0 254 | 23717 331126 9 346501 | 23717 47306 9 1
0->1 254 | 24 283823 9 346501 | 24 3 9 1
1->2 254 | 24 283823 9 346501 | 24 3 9 1
2->3 254 | 24 283823 9 346501 | 24 3 9 1
3->4 254 | 24 283823 9 346501 | 24 3 9 1
4->5 254 | 24 283828 9 346507 | 24 3 9 1
5->6 254 | 24 283982 9 346705 | 24 3 9 1
6->7 254 | 24 289255 11 353434 | 24 3 9 1
7->8 294 | 119 403769 40 553704 | 119 22 11 19
8->9 262 | 53 524302 64 681246 | 53 6 12 1
9->10 256 | 28 324174 21 403644 | 28 3 9 1
10->11 255 | 25 294068 12 361074 | 25 3 9 1
11->12 254 | 24 286646 10 350522 | 24 3 9 1
12->13 254 | 24 284618 9 347633 | 24 3 9 1
13->14 254 | 24 284048 9 346822 | 24 3 9 1
14->15 254 | 24 283887 9 346592 | 24 3 9 1
15->16 254 | 24 283841 9 346527 | 24 3 9 1
16->17 254 | 24 283828 9 346509 | 24 3 9 1
17->18 254 | 24 283824 9 346503 | 24 3 9 1
18->19 254 | 24 283823 9 346502 | 24 3 9 1
19->20 254 | 24 283823 9 346501 | 24 3 9 1
20->21 254 | 24 283823 9 346501 | 24 3 9 1
21->22 254 | 24 283823 9 346501 | 24 3 9 1
22->23 254 | 24 283823 9 346501 | 24 3 9 1
23->24 254 | 24 283823 9 346501 | 24 3 9 1
24->25 254 | 24 283823 9 346501 | 24 3 9 1
25->0 254 | 24 283823 9 346501 | 24 3 9 1
PASS 27 edges, 6655 distinct steps, 6909 with multiplicities
worst ppm 23717 524302 64 681246 center 23717 47306 12 19
PASS 760452 coefficients to 2 grid units

````

### `replay/rates.py`

````python
<!-- R7 replay/rates.py 2857 f6e4e02df99497cffc1d08e9009e59f99de0283018de561ebe55b7db9823736b -->
"""Recompute every used Taylor coefficient by interval series and division.

The independent arithmetic uses denominator 2^176, through degree 100
in the exponential arguments, with one unit charged to the omitted tail.
No complex estimates or Python floats occur in this comparison.
"""
from math import factorial
from pathlib import Path
import runpy

v=runpy.run_path(str(Path(__file__).with_name('verify.py')))['flight'].__globals__
S=v['S']
W=1<<176
N=100
count=0


def check(condition):
    if not condition:
        raise ArithmeticError('rate interval mismatch')


def scale(z,a,b):
    # [zlo,zhi] times the rational a/b, outward on a common grid.
    if b<0:
        a,b=-a,-b
    l,r=z if a>=0 else z[::-1]
    return l*a//b,-(-r*a//b)


def series(u,c,d):
    # Terms in exp((c-u)/d) through N. The true sum differs from
    # the corresponding finite sum by <=1 grid unit, including if
    # each term j is multiplied by a number in [0,1].
    a=c*S-u
    check(abs(a)<=4*d*S)
    terms=[(W,W)]
    for j in range(1,N+1):
        terms.append(scale(terms[-1],a,j*d*S))
    return terms


def total(seq):
    lo,hi=zip(*seq)
    return sum(lo)-1,sum(hi)+1


def invert(t,a=1):
    # Exact numerator 1/a divided by the interval polynomial t.
    # Retain exact integer intermediate products at denominator W^2.
    l0,r0=t[0]
    check(l0>0)
    q=[]
    for n in range(len(t)):
        l,r=(W**2//a,-(-W**2//a)) if n==0 else (0,0)
        for j in range(n):
            x,y=q[j]
            p,w=t[n-j]
            corners=(x*p,x*w,y*p,y*w)
            l-=max(corners)
            r-=min(corners)
        q.append((l//(r0 if l>=0 else l0),-(-r//(l0 if r>=0 else r0))))
    return q


def enclose(u,n):
    def direct(c,d,a,b):
        z=total(series(u,c,d))
        return [scale(z,a,b*(-d)**k*factorial(k)) for k in range(n+1)]

    def activation(c,a):
        # Integrate each exponential term times t^k on [0,1].
        terms=series(u,c,10)
        den=[]
        for k in range(n+1):
            z=total((l//j,-(-r//j)) for j,(l,r) in enumerate(terms,k+1))
            den.append(scale(z,1,(-10)**k*factorial(k)))
        return invert(den,a)

    t=direct(30,10,1,1)
    t[0]=tuple(a+W for a in t[0])
    return [activation(25,1),direct(0,18,4,1),activation(10,10),
            direct(0,80,1,8),direct(0,20,7,100),invert(t)]


original=v['rates']


def audited(u,n):
    global count
    z=original(u,n)
    bounds=enclose(u,n)
    for approx,intervals in zip(z,bounds,strict=True):
        for a,(l,r) in zip(approx,intervals,strict=True):
            check((a-2)*W <= l*S <= r*S <= (a+2)*W)
            count+=1
    return z


if __name__=='__main__':
    check(2*W*4**(N+1) < factorial(N+1))
    v['rates']=audited
    v['check_all'](range(26))
    check(count==6*(6655*19+27*11))
    print('PASS',count,'coefficients to 2 grid units')

````

### `replay/real.log`

````text
<!-- R7 replay/real.log 1409 401d282d0a8773f6e464157817cd6fbc6a8e99e77b544d5a621a8deddd245575 -->
edge steps | |a'-1.5nu| |b'| |c'| |tau| | center estimates (same order), upper ppm
0->0 254 | 23735 331128 17 346501 | 23735 47308 17 1
0->1 254 | 42 283825 17 346501 | 42 4 17 1
1->2 254 | 42 283825 17 346501 | 42 4 17 1
2->3 254 | 42 283825 17 346501 | 42 4 17 1
3->4 254 | 42 283825 17 346501 | 42 4 17 1
4->5 254 | 42 283830 17 346507 | 42 4 17 1
5->6 254 | 42 283984 17 346705 | 42 4 17 1
6->7 254 | 42 289257 19 353435 | 42 4 17 1
7->8 294 | 171 403777 49 553710 | 171 30 20 25
8->9 262 | 85 524306 74 681247 | 85 9 21 1
9->10 256 | 47 324176 29 403644 | 47 5 18 1
10->11 255 | 43 294070 20 361074 | 43 5 17 1
11->12 254 | 42 286648 18 350522 | 42 4 17 1
12->13 254 | 42 284619 17 347633 | 42 4 17 1
13->14 254 | 42 284050 17 346822 | 42 4 17 1
14->15 254 | 42 283889 17 346592 | 42 4 17 1
15->16 254 | 42 283843 17 346527 | 42 4 17 1
16->17 254 | 42 283830 17 346509 | 42 4 17 1
17->18 254 | 42 283826 17 346503 | 42 4 17 1
18->19 254 | 42 283825 17 346502 | 42 4 17 1
19->20 254 | 42 283825 17 346501 | 42 4 17 1
20->21 254 | 42 283825 17 346501 | 42 4 17 1
21->22 254 | 42 283825 17 346501 | 42 4 17 1
22->23 254 | 42 283825 17 346501 | 42 4 17 1
23->24 254 | 42 283825 17 346501 | 42 4 17 1
24->25 254 | 42 283825 17 346501 | 42 4 17 1
25->0 254 | 42 283825 17 346501 | 42 4 17 1
PASS 27 edges, 6655 distinct steps, 6909 with multiplicities
worst ppm 23735 524306 74 681247 center 23735 47308 21 25

````

### `replay/real.patch`

````diff
<!-- R7 replay/real.patch 3127 7ca6d219a63a15292f766f6ce9c70aedb9d5a335157f4fed172d993bdc9f1ee9 -->
--- verify.py
+++ verify_real.py
@@ -61,7 +61,7 @@
              exponential(0,80,1,8),exponential(0,20,7,100),invert(e)]]
 
 # Each column of the affine part has its physical input radius built in.
-# The input variables are allowed in the closed complex unit polydisc.
+# The input variables are real and in the closed unit cube.
 def conv(a,b,k):
     s0=s1=s2=s3=s4=0
     for i in range(k+1):
@@ -149,12 +149,20 @@
     pp = [Poly(powers[0]),Poly(delta)]
     for seq in powers[2:]:
         pp.append(pp[-1].prod(pp[1],seq))
-    # Complex Cauchy bound on the radius-24 voltage circle.
+    # Real Taylor bounds on the remainders of the six rates.
     w = pp[1].norm
     need(w<3*S, "voltage variation")
-    tail = ceildiv(2000*S*w**(n+1), (24*S)**n*(24*S-w))
+    def real_tail(i,t):
+        fac=factorial(n+1)
+        if i in (1,3,4):
+            return ceildiv(400*S*w**(n+1),fac*(18*S)**(n+1))
+        # For reciprocal rates, use the tail in D*Q. The constant in
+        # D*Q is 1/10 for potassium and 1 for the two other reciprocals.
+        num=sum((abs(z)+2)*10**j*(fac//factorial(n+1-j)) for j,z in enumerate(t))
+        return ceildiv(10000*w**(n+1)*num,fac*(10*S)**(n+1))
     rp=[]
-    for seq,t in zip(rg,T):
+    for i,(seq,t) in enumerate(zip(rg,T)):
+        tail=real_tail(i,t)
         err = up(sum(2*(p.norm+p.e)+abs(q)*p.e for q,p in zip(t,pp)))
         rp.append(Poly(seq,tail+err+5*(n+1)))
     vs = [Poly(z) for z in v]
@@ -180,32 +188,34 @@
 
 
 def lipschitz(x,w,T):
-    # Bounds on |Df| throughout a complex box of polyradius w.
+    # Real mean value estimates. The activation and logistic slopes
+    # here are the global ones proved in HHRates.lean and HHField.lean.
     a,b,c,d=w
-    need(0<a<=3*S, "rate derivative range")
-    q = len(T[0])-1
+    need(0<a<=3*S,"voltage span")
     m,y,h = (abs(x[i])+w[i] for i in (1,2,3))
     def pm(*terms):
         v=S
         for r in terms:
             v=up(v*r)
         return v
-    def derivative(t):
-        r=0
-        for k in range(q,0,-1):
-            r = up(r*a)+k*(abs(t[k])+2)
-        return r+ceildiv(2000*S*(q+2)*24*a**q,21**2*(24*S)**q)
-    def gate(t):
-        return abs(t[0])+2+up(a*derivative(t))
+    # Each entry is (absolute value, absolute slope), in units 1/S.
+    def gate(i):
+        v=abs(T[i][0])+2
+        if i in (0,2,5):
+            r=(10 if i==0 else 100 if i==2 else 40)
+            return v+ceildiv(a,r),ceildiv(S,r)
+        u=ceildiv(6*v,5)
+        return u,ceildiv(u,{1:18,3:80,4:20}[i])
     sodium=abs(115*S-x[0])+a
     potassium=abs(x[0]+12*S)+a
     rows=[[120*pm(m,m,m,h)+36*pm(y,y,y,y)+ceildiv(3*S,10),
            360*pm(m,m,h,sodium),144*pm(y,y,y,potassium),120*pm(m,m,m,sodium)]]
     for i in (1,2,3):
-        alpha,beta = T[2*i-2:2*i]
+        alpha,da=gate(2*i-2)
+        beta,db=gate(2*i-1)
         r = [0]*4
-        r[0]=pm(derivative(alpha),abs(S-x[i])+w[i])+pm(derivative(beta),abs(x[i])+w[i])
-        r[i]=gate(alpha)+gate(beta)
+        r[0]=pm(da,abs(S-x[i])+w[i])+pm(db,abs(x[i])+w[i])
+        r[i]=alpha+beta
         rows.append(r)
     return rows
 

````

### `replay/verify.py`

````python
<!-- R7 replay/verify.py 19478 603e6db6e99ff3e2cb0d42b3a29d952d04f1f72eb366ac8a8453862e2a8cbf94 -->
"""Exact-current 26-vertex tilted covers for the Hodgkin-Huxley Poincare map.

The local ODE kernel (P through one_step), chart, E3 and trial data are
adapted from the Round 5 graph verifier at commit 57fc0f28c803768bbd9a9071d11a893dcdf441b5.
The numerical chart is adapted from Chase Hendrick, hh-dynamics, Apache-2.0.
See the accompanying notice and proof for sources, arithmetic and scope.
"""
from math import factorial,isqrt
from operator import mul as product
from itertools import permutations
import sys

P = 118
S = 1 << P
U = 9*S//2
IDX = range(4)

def need(test, message):
    if not test:
        raise ArithmeticError(message)

def up(n):
    return -((-n) >> P)

def ceildiv(n,d):
    return -(-n//d)

def rates(u, n):
    """Taylor coefficients in delta-u at the actual dyadic voltage.
    Each returned numerator has error <= 2 (denominator S).
    """
    B = 1 << (P+90)
    def sequence(c,d):
        # exp(z), z=(c-u)/d. Also use its terms for the integral.
        a = c*S-u
        need(abs(a) <= 4*d*S, "rate center")
        t = [B]
        for k in range(1,85):
            t.append(t[-1]*a//(k*d*S))
        return t
    def exponential(c,d,b,f=1):
        v = sum(sequence(c,d))
        return [v*b//(f*factorial(i)*(-d)**i) for i in range(n+1)]
    def invert(t):
        # Residual of the triangular division vs exact coefficients.
        need(t[0] >= B//10, "reciprocal")
        q = []
        for k in range(n+1):
            target = B*B if k==0 else 0
            q.append((target-sum(t[k-i]*q[i] for i in range(k)))//t[0])
        need(sum(map(abs,q)) <= 10*B, "inverse norm")
        return q
    def psi(c):
        t = sequence(c,10)
        return invert([sum(x//j for j,x in enumerate(t,k+1))//(factorial(k)*(-10)**k)
                       for k in range(n+1)])
    e = exponential(30,10,1)
    e[0] += B
    return [[x >> 90 for x in row] for row in
            [psi(25),exponential(0,18,4),[x//10 for x in psi(10)],
             exponential(0,80,1,8),exponential(0,20,7,100),invert(e)]]

# Each column of the affine part has its physical input radius built in.
# The input variables are allowed in the closed complex unit polydisc.
def conv(a,b,k):
    s0=s1=s2=s3=s4=0
    for i in range(k+1):
        u,v,w,x,y = a[i]
        j,l,m,o,p = b[k-i]
        s0 += u*j
        s1 += u*l+v*j
        s2 += u*m+w*j
        s3 += u*o+x*j
        s4 += u*p+y*j
    return s0>>P,s1>>P,s2>>P,s3>>P,s4>>P

def constant(t):
    return t,0,0,0,0

def size(v):
    return sum(map(abs,v))

class Poly:
    """Approximation as a time polynomial, affine in four scaled inputs.
    e bounds the whole discarded part uniformly in both arguments.
    """
    def __init__(self,seq,e=0):
        self.seq = seq
        self.e = e
        self.c = list(map(abs,(a[0] for a in seq)))
        self.l = [size(v)-c for v,c in zip(seq,self.c)]
        self.lin = sum(self.l)
        self.norm = sum(self.c) + self.lin
    def prod(self,b,seq):
        # Discard the full quadratic part. For time degree > n, also
        # discard center-center, center-linear and linear-center.
        err = self.e*(b.norm+b.e) + self.norm*b.e + self.lin*b.lin
        tail = tlin = 0
        for i in range(1,len(seq)):
            tail += b.c[-i]
            tlin += b.l[-i]
            err += (self.c[i]+self.l[i])*tail + self.c[i]*tlin
        return Poly(seq,up(err)+5*len(seq))
    def diff(self):
        return self.norm-self.c[0]+self.e


def polyfield(x,R,J,dt,n):
    """Compute trial curves and enclose f on these curves. dt is exact in units 1/S."""
    v = [[(x[i],*(R[i] if i==j else 0 for j in IDX))] for i in IDX]
    u,m,y,h = v
    delta = []
    powers = [[constant(S)],delta]+[[] for _ in range(n-1)]
    T = rates(x[0],n)
    a,b,c,d,e,f = rg = [[] for _ in range(6)]
    m2,m3,mh,y2,y4,sod,pot,M,N,H = prods = [[] for _ in range(10)]
    negm,negn,negh,es,ek = extra = [[] for _ in range(5)]
    force = [[] for _ in IDX]
    # Sodium and potassium driving forces. The three remaining products
    # are each gate times the sum of its forward and backward rates.
    args = [(m,m),(m2,m),(m3,h),(y,y),(y2,y2),(mh,es),(y4,ek),
            (m,negm),(y,negn),(h,negh)]
    for k in range(n+1):
        if k:
            powers[0].append(constant(0))
            delta.append(u[k])
        else:
            delta.append((0,*u[0][1:]))
        for j in range(2,n+1):
            # At most one linear input may occur without a time power.
            powers[j].append(conv(powers[j-1],delta,k) if j<=k+1 else constant(0))
        cols = list(zip(*(p[k] for p in powers[:k+2])))
        for g,t in zip(rg,T):
            g.append(tuple(sum(map(product,t,col))>>P for col in cols))
        es.append(tuple(q-(115*S if k==l==0 else 0) for l,q in enumerate(u[k])))
        ek.append(tuple(q+(12*S if k==l==0 else 0) for l,q in enumerate(u[k])))
        for g,l,r in [(negm,a,b),(negn,c,d),(negh,e,f)]:
            g.append(tuple(i+j for i,j in zip(l[k],r[k])))
        for out,(l,r) in zip(prods,args):
            out.append(conv(l,r,k))
        force[0].append(tuple((J if k==l==0 else 0)-120*i-36*j+
            (3*((10613*S if k==l==0 else 0)-1000*q))//10000
            for l,(i,j,q) in enumerate(zip(sod[k],pot[k],u[k]))))
        for i,(alpha,z) in enumerate([(a,M),(c,N),(e,H)],1):
            force[i].append(tuple(j-r for j,r in zip(alpha[k],z[k])))
        if k<n:
            for i in IDX:
                v[i].append(tuple((q*dt>>P)//(k+1) for q in force[i][k]))
    pp = [Poly(powers[0]),Poly(delta)]
    for seq in powers[2:]:
        pp.append(pp[-1].prod(pp[1],seq))
    # Complex Cauchy bound on the radius-24 voltage circle.
    w = pp[1].norm
    need(w<3*S, "voltage variation")
    tail = ceildiv(2000*S*w**(n+1), (24*S)**n*(24*S-w))
    rp=[]
    for seq,t in zip(rg,T):
        err = up(sum(2*(p.norm+p.e)+abs(q)*p.e for q,p in zip(t,pp)))
        rp.append(Poly(seq,tail+err+5*(n+1)))
    vs = [Poly(z) for z in v]
    ref = {id(z):p for z,p in zip(v,vs)}
    for z,err in zip(extra,[rp[0].e+rp[1].e,rp[2].e+rp[3].e,rp[4].e+rp[5].e,0,0]):
        ref[id(z)]=Poly(z,err)
    for out,(l,r) in zip(prods,args):
        ref[id(out)]=ref[id(l)].prod(ref[id(r)],out)
    defects = [120*ref[id(sod)].e+36*ref[id(pot)].e+5*(n+1)+1]
    defects.extend(p.e+ref[id(t)].e for p,t in zip(rp[::2],[M,N,H]))
    # X(t)-x0-integral of f(X(t)). No derivative of an unknown tail is taken.
    errors = [5*n + up(dt*(defects[i]+ceildiv(size(force[i][-1]),n+1))) for i in IDX]
    return vs,force,errors,rp,T


# Trial chart from Chase Hendrick, rounded. 
# These define exact dyadics after flooring below. They are not assumed to be periodic.
E3 = [
    [-347111156369647, 172886679146166, 9972341638577220],
    [-1917265814531972, 1251416312917606, 665370341528584],
    [-9808343674726676, 9919882429138840, -331186582024642],
]


def lipschitz(x,w,T):
    # Bounds on |Df| throughout a complex box of polyradius w.
    a,b,c,d=w
    need(0<a<=3*S, "rate derivative range")
    q = len(T[0])-1
    m,y,h = (abs(x[i])+w[i] for i in (1,2,3))
    def pm(*terms):
        v=S
        for r in terms:
            v=up(v*r)
        return v
    def derivative(t):
        r=0
        for k in range(q,0,-1):
            r = up(r*a)+k*(abs(t[k])+2)
        return r+ceildiv(2000*S*(q+2)*24*a**q,21**2*(24*S)**q)
    def gate(t):
        return abs(t[0])+2+up(a*derivative(t))
    sodium=abs(115*S-x[0])+a
    potassium=abs(x[0]+12*S)+a
    rows=[[120*pm(m,m,m,h)+36*pm(y,y,y,y)+ceildiv(3*S,10),
           360*pm(m,m,h,sodium),144*pm(y,y,y,potassium),120*pm(m,m,m,sodium)]]
    for i in (1,2,3):
        alpha,beta = T[2*i-2:2*i]
        r = [0]*4
        r[0]=pm(derivative(alpha),abs(S-x[i])+w[i])+pm(derivative(beta),abs(x[i])+w[i])
        r[i]=gate(alpha)+gate(beta)
        rows.append(r)
    return rows

def dot(a,b):
    return sum(map(product,a,b))

def error_budget(g,L,dt):
    # Find a positive supersolution; certify the strict inequalities directly.
    r=[t+1 for t in g]
    for _ in range(60):
        z=[b+up(dt*up(dot(row,r))) for b,row in zip(g,L)]
        if all(a<b for a,b in zip(z,r)):
            return r
        r=[max(a,b+b//32+2) for a,b in zip(r,z)]
    raise ArithmeticError("no tube")

def one_step(x,R,dt,n):
    v,F,defect,_,T=polyfield(x,[2*r for r in R],J,dt,n)
    defect[0] += up(dt*dJ)
    pad=S//10**8
    w=[p.diff()+pad for p in v]
    L=lipschitz(x,w,T)
    err=error_budget(defect,L,dt)
    need(max(err)<pad,"state padding")
    need(all(w[i]<x[i]<S-w[i] for i in (1,2,3)), "physical gates")
    end = [list(map(sum,zip(*p.seq))) for p in v]
    Y = [row[0] for row in end]
    M = [[q//2 for q in row[1:]] for row in end]
    for i in IDX:
        err[i]+=sum(q%2 for q in end[i][1:])
    speed=0
    if abs(x[0]-U)<=w[0]:
        r = up(dot(L[0],w))+dJ+10**9
        speed = (F[0][0][0]>r)-(F[0][0][0]<-r)
        need(speed,"crossing speed")
    return Y,M,err,w[0],speed

def chart(B):
    return [[0,0,0]]+[[q*r//10**16 for q,r in zip(row,[B//12,B,B//12])] for row in E3]
J=78575827403*S//10**10

# Numerical guesses from high-precision cyclic shooting, units 10^-24.
# Each row gives m,n,h and an approximate flight duration in milliseconds.
# See README for the origin and the validation of these data.
TRIALS = {
    26: [
        [85083376799968278081044, 376983747223832166648049, 437272801512622602182217, 15850307654632102090508994],
        [85083376799975770857121, 376983747223887577356260, 437272801513072480259701, 15850307654980828392578626],
        [85083376799955424070875, 376983747223779172452431, 437272801512565132723835, 15850307668004433246213228],
        [85083376799206343017033, 376983747219642758703530, 437272801491417482343808, 15850308099182452297356790],
        [85083376774408915068881, 376983747082674669707336, 437272800790720205240349, 15850322360685320374232295],
        [85083375954221924222094, 376983742552371387672838, 437272777614526754537338, 15850794268261707563380869],
        [85083348818759105053369, 376983592662396077640235, 437272010719861600204707, 15866635881281329172530966],
        [85082442623242096303375, 376978578933781648172662, 437246262854515421809993, 18345191915479643520839039],
        [85016669032606160372809, 376501942678061160236544, 433465214232640659452326, 16342832979398501281422795],
        [85061637502738129839301, 376826501272135473617802, 436027553853521701061062, 15979933134836772223501442],
        [85077010614973800686851, 376937675983572315579994, 436907703587594514999755, 15886363644965947464325623],
        [85081554740821214936789, 376970559279608469827153, 437168270301336530039872, 15860483600978539178593556],
        [85082858450682900444611, 376979995287264148221809, 437243060893301780288137, 15853191201845960888710705],
        [85083229584596638919862, 376982681630812106333085, 437264354693674540532917, 15851125694676245041163267],
        [85083335009431919781925, 376983444729224990031117, 437270403665294961025692, 15850539801232258131004020],
        [85083364938343030928559, 376983661365131515387269, 437272120917563850991720, 15850373540102240550624747],
        [85083373433355619611458, 376983722855074738705303, 437272608343355345357014, 15850326354018994234707504],
        [85083375844459363509171, 376983740307513234379921, 437272746687487761396583, 15850312961827945591356053],
        [85083376528783315005813, 376983745260897303001046, 437272785952586314870877, 15850309160866542973966246],
        [85083376723008647377263, 376983746666770489789206, 437272797096836521161374, 15850308082077687623231685],
        [85083376778133763896883, 376983747065786019398977, 437272800259802420329392, 15850307775895603729526823],
        [85083376793779392971333, 376983747179034741210163, 437272801157516468479726, 15850307688994920293064986],
        [85083376798219940267118, 376983747211177028575188, 437272801412305948414398, 15850307664330742862485366],
        [85083376799480257744894, 376983747220299662308216, 437272801484620375790373, 15850307657330549000265897],
        [85083376799837961411759, 376983747222888850854811, 437272801505144677792254, 15850307655343762682191213],
        [85083376799939484352763, 376983747223623711694713, 437272801510969873797484, 15850307654780229601113322],
    ],
}


tilts = [
    (45351540899, -22, 1),
    (45351540891, 9, 0),
    (45351540575, 494, 0),
    (45351530118, 16364, 26),
    (45351184244, 541250, 878),
    (45339744954, 17901834, 29071),
    (44962011142, 592069237, 961967),
    (-719280858, 58762684960, 31933383),
    (37020919177, -138241316759, 7216807333),
    (41987095352, -43825190561, 2330558251),
    (44338617113, -12752258913, 680458793),
    (45059656225, -3643318795, 194583433),
    (45268349530, -1035949218, 55342313),
    (45327901545, -294175913, 15716545),
    (45344829323, -83505364, 4461420),
    (45349635838, -23701505, 1266301),
    (45351000191, -6727047, 359407),
    (45351387436, -1909279, 102007),
    (45351497345, -541892, 28951),
    (45351528539, -153800, 8217),
    (45351537393, -43651, 2332),
    (45351539906, -12389, 661),
    (45351540619, -3516, 187),
    (45351540821, -997, 53),
    (45351540879, -283, 15),
    (45351540895, -80, 4),
]

Q = 1 << 144
I = range(4)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


class Box:
    __slots__ = ("l", "r")
    def __init__(self, l, r):
        self.l, self.r = l, r

    def __add__(a,b):
        return Box(a.l+b.l,a.r+b.r)

    def __neg__(a):
        return Box(-a.r,-a.l)

    def __sub__(a,b):
        return Box(a.l-b.r,a.r-b.l)

    def __mul__(a,b):
        w = a.l*b.l, a.l*b.r, a.r*b.l, a.r*b.r
        return Box(min(w)//Q,-(-max(w)//Q))

    def reciprocal(a):
        require(a.l > 0 or a.r < 0, "terminal pivot determinant")
        return Box(Q**2//a.r,-(-Q**2//a.l))

    def mag(a):
        return max(-a.l,a.r)


def rat(x,y):
    require(y > 0, "positive denominator")
    return Box(x*Q//y,-(-x*Q//y))


zero,one = Box(0,0),Box(Q,Q)


def contract(a,b):
    return sum((x*y for x,y in zip(a,b,strict=True)),zero)


def tr(a):
    return list(zip(*a,strict=True))


def mul(a,b):
    cols=tr(b)
    return [[contract(r,c) for c in cols] for r in a]


def det(a):
    d=zero
    for p in permutations(range(len(a))):
        v=one
        for j,k in enumerate(p):
            if sum(t>k for t in p[:j])%2:
                v=-v
            v=v*a[j][k]
        d=d+v
    return d


def adj_inverse(a):
    r=det(a).reciprocal()
    def entry(i,j):
        w=det([[a[k][l] for l in I if l!=i] for k in I if k!=j])
        return r*(w if (i+j)%2==0 else -w)
    return [[entry(i,j) for j in I] for i in I]


def ceil_root(a):
    require(a>=0, "negative variance upper bound")
    return 0 if a==0 else 1+isqrt(a-1)


def upQ(a):
    return -(-a//Q)


def ppm(a):
    return upQ(10**6*a)


def gram(C,M,u):
    g=mul(mul(M,C),tr(M))
    for k in I:
        g[k][k]=g[k][k]+u[k]*u[k]
    return g


def support(r,C,n):
    # sqrt(4n r C r^t), rounded outwards in units 1/Q
    return ceil_root(4*n*contract(mul([r],C)[0],r).r*Q)


def total(V,C,n):
    return [sum(v.mag() for v in row)+ceil_root(4*n*C[k][k].r*Q)
            for k,row in enumerate(V)]


def phase_word(events):
    word=[]
    for t in events:
        if not word or word[-1]!=t:
            word.append(t)
    require(word==['rise','high','fall','low','rise'],"first crossing")


L=26
B=S//10**11
eta=500*B
dJ=1
chartbox=chart(B)
centers=[[U]+[a*S//10**24 for a in v[:3]] for v in TRIALS[26]]
times=[v[3]*S//10**24 for v in TRIALS[26]]


def flight(i,tilt):
    require(tilt[0]!=0 and size(tilt)<10**12,"tilted strip")
    P0=[[rat(x,10**12) for x in tilt],[zero,one,zero],[zero,zero,one]]
    W=[b*B for b in ([8500,88,18,30] if i in (7,8) else [8000,80,9,20])]
    V=mul([[rat(x,r) for x in v] for v,r in zip(chartbox,W,strict=True)],P0)
    C=[[zero]*4 for _ in I]
    x=centers[i]
    T=times[i]
    dt=S//16
    N=ceildiv(T,dt)
    require(x[0]==U and 15*S<T-eta<T+eta<19*S and T-(N-1)*dt>eta,"clock")
    events=[]
    for j in range(N):
        sizes=total(V,C,j)
        R=[max(ceildiv(101*t*r,100*Q),r//65536)
           for t,r in zip(sizes,W,strict=True)]
        require(all(0<a and t*r<=a*Q for a,t,r in zip(R,sizes,W,strict=True)),"input bound")
        y,A,e,w,sign=one_step(x,R,min(dt,T-j*dt),18)
        if abs(x[0]-U)>w:
            events.append('high' if x[0]>U else 'low')
        else:
            require(sign in (-1,1),"contact speed")
            events.append('rise' if sign==1 else 'fall')
        M=[[rat(z*col,a*r) for z,col,a in zip(v,W,R,strict=True)]
           for v,r in zip(A,W,strict=True)]
        u=[rat(z,r) for z,r in zip(e,W,strict=True)]
        V=mul(M,V)
        C=gram(C,M,u)
        x=y
    phase_word(events)
    return W,V,C,x,N,events


def crossing(data,j):
    W,V,C,x,N,events=data
    y=centers[j]
    dt=[a-b for a,b in zip(x,y,strict=True)]
    z=[abs(d)+upQ(r*t) for d,r,t in zip(dt,W,total(V,C,N),strict=True)]
    # Center field rounded at the *destination*, including current rounding.
    result=polyfield(y,[0]*4,J,0,10)
    f=[v[0][0] for v in result[1]]
    require(y[0]==U and all(0<=y[k]<=S for k in [1,2,3]),"target center")
    w=[a+up(2*eta*(abs(v)+S//100000)) for a,v in zip(z,f,strict=True)]
    jac=lipschitz(y,w,result[4])
    s=[up(dot(v,w))+10**9+dJ for v in jac]
    require(all((w[k]-z[k])*S>eta*(abs(f[k])+s[k]) for k in I),"terminal tube")
    require(eta*(f[0]-s[0])>S*z[0],"bracket and transversality")
    clock=[v*eta//S for v in f]
    err=[1+up(eta*v) for v in s]
    K=[[rat(a,r) for a in row+[v]] for row,v,r in zip(chartbox,clock,W,strict=True)]
    H=adj_inverse(K)
    end=mul(H,V)
    d=[rat(a,r) for a,r in zip(dt,W,strict=True)]
    t=[rat(a,r) for a,r in zip(err,W,strict=True)]
    base=[]
    bound=[]
    for k,row in enumerate(H):
        base.append(contract(row,d).mag()+support(row,C,N)+
                    upQ(sum(u.mag()*v.r for u,v in zip(row,t,strict=True))))
        if k==0:
            end[k][0]=end[k][0]-rat(3,2)
        bound.append(base[-1]+sum(a.mag() for a in end[k]))
    require(2*bound[0]<Q and max(bound[1:3])<Q,"covering")
    return bound,base


def check_all(vertices):
    require(10**10*J<=78575827403*S<10**10*(J+dJ) and dJ==1,"current")
    require(len(centers)==len(tilts)==26,"vertices")
    for i in range(26):
        if i!=7:
            require((abs(centers[i][3]-centers[7][3])-2*size(chartbox[3]))*10**6>S,"marker")
    worst=[0]*4
    base_max=[0]*4
    count=steps=tests=0
    print("edge steps | |a'-1.5nu| |b'| |c'| |tau| | center estimates (same order), upper ppm")
    for i in vertices:
        data=flight(i,tilts[i])
        steps+=data[4]
        for j in ([0,1] if i==0 else [(i+1)%26]):
            bound,base=crossing(data,j)
            worst=list(map(max,worst,bound))
            base_max=list(map(max,base_max,base))
            tests+=data[4]
            count+=1
            print(f"{i}->{j}",data[4],"|",*map(ppm,bound),"|",*map(ppm,base),flush=True)
    print("PASS",count,"edges,",steps,"distinct steps,",tests,"with multiplicities")
    print("worst ppm",*map(ppm,worst),"center",*map(ppm,base_max))


if __name__=="__main__":
    require(len(sys.argv)<3,"optional argument is a single vertex index")
    if len(sys.argv)==2:
        i=int(sys.argv[1])
        require(0<=i<26,"vertex index")
        check_all([i])
    else:
        check_all(range(26))


````

### `replay/verify_real.py`

````python
<!-- R7 replay/verify_real.py 19979 ba863e2ce0486843cd6d76294445b6200b7f7b019b288d1dc9675918401b6df9 -->
"""Exact-current 26-vertex tilted covers for the Hodgkin-Huxley Poincare map.

The local ODE kernel (P through one_step), chart, E3 and trial data are
adapted from the Round 5 graph verifier at commit 57fc0f28c803768bbd9a9071d11a893dcdf441b5.
The numerical chart is adapted from Chase Hendrick, hh-dynamics, Apache-2.0.
See the accompanying notice and proof for sources, arithmetic and scope.
"""
from math import factorial,isqrt
from operator import mul as product
from itertools import permutations
import sys

P = 118
S = 1 << P
U = 9*S//2
IDX = range(4)

def need(test, message):
    if not test:
        raise ArithmeticError(message)

def up(n):
    return -((-n) >> P)

def ceildiv(n,d):
    return -(-n//d)

def rates(u, n):
    """Taylor coefficients in delta-u at the actual dyadic voltage.
    Each returned numerator has error <= 2 (denominator S).
    """
    B = 1 << (P+90)
    def sequence(c,d):
        # exp(z), z=(c-u)/d. Also use its terms for the integral.
        a = c*S-u
        need(abs(a) <= 4*d*S, "rate center")
        t = [B]
        for k in range(1,85):
            t.append(t[-1]*a//(k*d*S))
        return t
    def exponential(c,d,b,f=1):
        v = sum(sequence(c,d))
        return [v*b//(f*factorial(i)*(-d)**i) for i in range(n+1)]
    def invert(t):
        # Residual of the triangular division vs exact coefficients.
        need(t[0] >= B//10, "reciprocal")
        q = []
        for k in range(n+1):
            target = B*B if k==0 else 0
            q.append((target-sum(t[k-i]*q[i] for i in range(k)))//t[0])
        need(sum(map(abs,q)) <= 10*B, "inverse norm")
        return q
    def psi(c):
        t = sequence(c,10)
        return invert([sum(x//j for j,x in enumerate(t,k+1))//(factorial(k)*(-10)**k)
                       for k in range(n+1)])
    e = exponential(30,10,1)
    e[0] += B
    return [[x >> 90 for x in row] for row in
            [psi(25),exponential(0,18,4),[x//10 for x in psi(10)],
             exponential(0,80,1,8),exponential(0,20,7,100),invert(e)]]

# Each column of the affine part has its physical input radius built in.
# The input variables are real and in the closed unit cube.
def conv(a,b,k):
    s0=s1=s2=s3=s4=0
    for i in range(k+1):
        u,v,w,x,y = a[i]
        j,l,m,o,p = b[k-i]
        s0 += u*j
        s1 += u*l+v*j
        s2 += u*m+w*j
        s3 += u*o+x*j
        s4 += u*p+y*j
    return s0>>P,s1>>P,s2>>P,s3>>P,s4>>P

def constant(t):
    return t,0,0,0,0

def size(v):
    return sum(map(abs,v))

class Poly:
    """Approximation as a time polynomial, affine in four scaled inputs.
    e bounds the whole discarded part uniformly in both arguments.
    """
    def __init__(self,seq,e=0):
        self.seq = seq
        self.e = e
        self.c = list(map(abs,(a[0] for a in seq)))
        self.l = [size(v)-c for v,c in zip(seq,self.c)]
        self.lin = sum(self.l)
        self.norm = sum(self.c) + self.lin
    def prod(self,b,seq):
        # Discard the full quadratic part. For time degree > n, also
        # discard center-center, center-linear and linear-center.
        err = self.e*(b.norm+b.e) + self.norm*b.e + self.lin*b.lin
        tail = tlin = 0
        for i in range(1,len(seq)):
            tail += b.c[-i]
            tlin += b.l[-i]
            err += (self.c[i]+self.l[i])*tail + self.c[i]*tlin
        return Poly(seq,up(err)+5*len(seq))
    def diff(self):
        return self.norm-self.c[0]+self.e


def polyfield(x,R,J,dt,n):
    """Compute trial curves and enclose f on these curves. dt is exact in units 1/S."""
    v = [[(x[i],*(R[i] if i==j else 0 for j in IDX))] for i in IDX]
    u,m,y,h = v
    delta = []
    powers = [[constant(S)],delta]+[[] for _ in range(n-1)]
    T = rates(x[0],n)
    a,b,c,d,e,f = rg = [[] for _ in range(6)]
    m2,m3,mh,y2,y4,sod,pot,M,N,H = prods = [[] for _ in range(10)]
    negm,negn,negh,es,ek = extra = [[] for _ in range(5)]
    force = [[] for _ in IDX]
    # Sodium and potassium driving forces. The three remaining products
    # are each gate times the sum of its forward and backward rates.
    args = [(m,m),(m2,m),(m3,h),(y,y),(y2,y2),(mh,es),(y4,ek),
            (m,negm),(y,negn),(h,negh)]
    for k in range(n+1):
        if k:
            powers[0].append(constant(0))
            delta.append(u[k])
        else:
            delta.append((0,*u[0][1:]))
        for j in range(2,n+1):
            # At most one linear input may occur without a time power.
            powers[j].append(conv(powers[j-1],delta,k) if j<=k+1 else constant(0))
        cols = list(zip(*(p[k] for p in powers[:k+2])))
        for g,t in zip(rg,T):
            g.append(tuple(sum(map(product,t,col))>>P for col in cols))
        es.append(tuple(q-(115*S if k==l==0 else 0) for l,q in enumerate(u[k])))
        ek.append(tuple(q+(12*S if k==l==0 else 0) for l,q in enumerate(u[k])))
        for g,l,r in [(negm,a,b),(negn,c,d),(negh,e,f)]:
            g.append(tuple(i+j for i,j in zip(l[k],r[k])))
        for out,(l,r) in zip(prods,args):
            out.append(conv(l,r,k))
        force[0].append(tuple((J if k==l==0 else 0)-120*i-36*j+
            (3*((10613*S if k==l==0 else 0)-1000*q))//10000
            for l,(i,j,q) in enumerate(zip(sod[k],pot[k],u[k]))))
        for i,(alpha,z) in enumerate([(a,M),(c,N),(e,H)],1):
            force[i].append(tuple(j-r for j,r in zip(alpha[k],z[k])))
        if k<n:
            for i in IDX:
                v[i].append(tuple((q*dt>>P)//(k+1) for q in force[i][k]))
    pp = [Poly(powers[0]),Poly(delta)]
    for seq in powers[2:]:
        pp.append(pp[-1].prod(pp[1],seq))
    # Real Taylor bounds on the remainders of the six rates.
    w = pp[1].norm
    need(w<3*S, "voltage variation")
    def real_tail(i,t):
        fac=factorial(n+1)
        if i in (1,3,4):
            return ceildiv(400*S*w**(n+1),fac*(18*S)**(n+1))
        # For reciprocal rates, use the tail in D*Q. The constant in
        # D*Q is 1/10 for potassium and 1 for the two other reciprocals.
        num=sum((abs(z)+2)*10**j*(fac//factorial(n+1-j)) for j,z in enumerate(t))
        return ceildiv(10000*w**(n+1)*num,fac*(10*S)**(n+1))
    rp=[]
    for i,(seq,t) in enumerate(zip(rg,T)):
        tail=real_tail(i,t)
        err = up(sum(2*(p.norm+p.e)+abs(q)*p.e for q,p in zip(t,pp)))
        rp.append(Poly(seq,tail+err+5*(n+1)))
    vs = [Poly(z) for z in v]
    ref = {id(z):p for z,p in zip(v,vs)}
    for z,err in zip(extra,[rp[0].e+rp[1].e,rp[2].e+rp[3].e,rp[4].e+rp[5].e,0,0]):
        ref[id(z)]=Poly(z,err)
    for out,(l,r) in zip(prods,args):
        ref[id(out)]=ref[id(l)].prod(ref[id(r)],out)
    defects = [120*ref[id(sod)].e+36*ref[id(pot)].e+5*(n+1)+1]
    defects.extend(p.e+ref[id(t)].e for p,t in zip(rp[::2],[M,N,H]))
    # X(t)-x0-integral of f(X(t)). No derivative of an unknown tail is taken.
    errors = [5*n + up(dt*(defects[i]+ceildiv(size(force[i][-1]),n+1))) for i in IDX]
    return vs,force,errors,rp,T


# Trial chart from Chase Hendrick, rounded. 
# These define exact dyadics after flooring below. They are not assumed to be periodic.
E3 = [
    [-347111156369647, 172886679146166, 9972341638577220],
    [-1917265814531972, 1251416312917606, 665370341528584],
    [-9808343674726676, 9919882429138840, -331186582024642],
]


def lipschitz(x,w,T):
    # Real mean value estimates. The activation and logistic slopes
    # here are the global ones proved in HHRates.lean and HHField.lean.
    a,b,c,d=w
    need(0<a<=3*S,"voltage span")
    m,y,h = (abs(x[i])+w[i] for i in (1,2,3))
    def pm(*terms):
        v=S
        for r in terms:
            v=up(v*r)
        return v
    # Each entry is (absolute value, absolute slope), in units 1/S.
    def gate(i):
        v=abs(T[i][0])+2
        if i in (0,2,5):
            r=(10 if i==0 else 100 if i==2 else 40)
            return v+ceildiv(a,r),ceildiv(S,r)
        u=ceildiv(6*v,5)
        return u,ceildiv(u,{1:18,3:80,4:20}[i])
    sodium=abs(115*S-x[0])+a
    potassium=abs(x[0]+12*S)+a
    rows=[[120*pm(m,m,m,h)+36*pm(y,y,y,y)+ceildiv(3*S,10),
           360*pm(m,m,h,sodium),144*pm(y,y,y,potassium),120*pm(m,m,m,sodium)]]
    for i in (1,2,3):
        alpha,da=gate(2*i-2)
        beta,db=gate(2*i-1)
        r = [0]*4
        r[0]=pm(da,abs(S-x[i])+w[i])+pm(db,abs(x[i])+w[i])
        r[i]=alpha+beta
        rows.append(r)
    return rows

def dot(a,b):
    return sum(map(product,a,b))

def error_budget(g,L,dt):
    # Find a positive supersolution; certify the strict inequalities directly.
    r=[t+1 for t in g]
    for _ in range(60):
        z=[b+up(dt*up(dot(row,r))) for b,row in zip(g,L)]
        if all(a<b for a,b in zip(z,r)):
            return r
        r=[max(a,b+b//32+2) for a,b in zip(r,z)]
    raise ArithmeticError("no tube")

def one_step(x,R,dt,n):
    v,F,defect,_,T=polyfield(x,[2*r for r in R],J,dt,n)
    defect[0] += up(dt*dJ)
    pad=S//10**8
    w=[p.diff()+pad for p in v]
    L=lipschitz(x,w,T)
    err=error_budget(defect,L,dt)
    need(max(err)<pad,"state padding")
    need(all(w[i]<x[i]<S-w[i] for i in (1,2,3)), "physical gates")
    end = [list(map(sum,zip(*p.seq))) for p in v]
    Y = [row[0] for row in end]
    M = [[q//2 for q in row[1:]] for row in end]
    for i in IDX:
        err[i]+=sum(q%2 for q in end[i][1:])
    speed=0
    if abs(x[0]-U)<=w[0]:
        r = up(dot(L[0],w))+dJ+10**9
        speed = (F[0][0][0]>r)-(F[0][0][0]<-r)
        need(speed,"crossing speed")
    return Y,M,err,w[0],speed

def chart(B):
    return [[0,0,0]]+[[q*r//10**16 for q,r in zip(row,[B//12,B,B//12])] for row in E3]
J=78575827403*S//10**10

# Numerical guesses from high-precision cyclic shooting, units 10^-24.
# Each row gives m,n,h and an approximate flight duration in milliseconds.
# See README for the origin and the validation of these data.
TRIALS = {
    26: [
        [85083376799968278081044, 376983747223832166648049, 437272801512622602182217, 15850307654632102090508994],
        [85083376799975770857121, 376983747223887577356260, 437272801513072480259701, 15850307654980828392578626],
        [85083376799955424070875, 376983747223779172452431, 437272801512565132723835, 15850307668004433246213228],
        [85083376799206343017033, 376983747219642758703530, 437272801491417482343808, 15850308099182452297356790],
        [85083376774408915068881, 376983747082674669707336, 437272800790720205240349, 15850322360685320374232295],
        [85083375954221924222094, 376983742552371387672838, 437272777614526754537338, 15850794268261707563380869],
        [85083348818759105053369, 376983592662396077640235, 437272010719861600204707, 15866635881281329172530966],
        [85082442623242096303375, 376978578933781648172662, 437246262854515421809993, 18345191915479643520839039],
        [85016669032606160372809, 376501942678061160236544, 433465214232640659452326, 16342832979398501281422795],
        [85061637502738129839301, 376826501272135473617802, 436027553853521701061062, 15979933134836772223501442],
        [85077010614973800686851, 376937675983572315579994, 436907703587594514999755, 15886363644965947464325623],
        [85081554740821214936789, 376970559279608469827153, 437168270301336530039872, 15860483600978539178593556],
        [85082858450682900444611, 376979995287264148221809, 437243060893301780288137, 15853191201845960888710705],
        [85083229584596638919862, 376982681630812106333085, 437264354693674540532917, 15851125694676245041163267],
        [85083335009431919781925, 376983444729224990031117, 437270403665294961025692, 15850539801232258131004020],
        [85083364938343030928559, 376983661365131515387269, 437272120917563850991720, 15850373540102240550624747],
        [85083373433355619611458, 376983722855074738705303, 437272608343355345357014, 15850326354018994234707504],
        [85083375844459363509171, 376983740307513234379921, 437272746687487761396583, 15850312961827945591356053],
        [85083376528783315005813, 376983745260897303001046, 437272785952586314870877, 15850309160866542973966246],
        [85083376723008647377263, 376983746666770489789206, 437272797096836521161374, 15850308082077687623231685],
        [85083376778133763896883, 376983747065786019398977, 437272800259802420329392, 15850307775895603729526823],
        [85083376793779392971333, 376983747179034741210163, 437272801157516468479726, 15850307688994920293064986],
        [85083376798219940267118, 376983747211177028575188, 437272801412305948414398, 15850307664330742862485366],
        [85083376799480257744894, 376983747220299662308216, 437272801484620375790373, 15850307657330549000265897],
        [85083376799837961411759, 376983747222888850854811, 437272801505144677792254, 15850307655343762682191213],
        [85083376799939484352763, 376983747223623711694713, 437272801510969873797484, 15850307654780229601113322],
    ],
}


tilts = [
    (45351540899, -22, 1),
    (45351540891, 9, 0),
    (45351540575, 494, 0),
    (45351530118, 16364, 26),
    (45351184244, 541250, 878),
    (45339744954, 17901834, 29071),
    (44962011142, 592069237, 961967),
    (-719280858, 58762684960, 31933383),
    (37020919177, -138241316759, 7216807333),
    (41987095352, -43825190561, 2330558251),
    (44338617113, -12752258913, 680458793),
    (45059656225, -3643318795, 194583433),
    (45268349530, -1035949218, 55342313),
    (45327901545, -294175913, 15716545),
    (45344829323, -83505364, 4461420),
    (45349635838, -23701505, 1266301),
    (45351000191, -6727047, 359407),
    (45351387436, -1909279, 102007),
    (45351497345, -541892, 28951),
    (45351528539, -153800, 8217),
    (45351537393, -43651, 2332),
    (45351539906, -12389, 661),
    (45351540619, -3516, 187),
    (45351540821, -997, 53),
    (45351540879, -283, 15),
    (45351540895, -80, 4),
]

Q = 1 << 144
I = range(4)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


class Box:
    __slots__ = ("l", "r")
    def __init__(self, l, r):
        self.l, self.r = l, r

    def __add__(a,b):
        return Box(a.l+b.l,a.r+b.r)

    def __neg__(a):
        return Box(-a.r,-a.l)

    def __sub__(a,b):
        return Box(a.l-b.r,a.r-b.l)

    def __mul__(a,b):
        w = a.l*b.l, a.l*b.r, a.r*b.l, a.r*b.r
        return Box(min(w)//Q,-(-max(w)//Q))

    def reciprocal(a):
        require(a.l > 0 or a.r < 0, "terminal pivot determinant")
        return Box(Q**2//a.r,-(-Q**2//a.l))

    def mag(a):
        return max(-a.l,a.r)


def rat(x,y):
    require(y > 0, "positive denominator")
    return Box(x*Q//y,-(-x*Q//y))


zero,one = Box(0,0),Box(Q,Q)


def contract(a,b):
    return sum((x*y for x,y in zip(a,b,strict=True)),zero)


def tr(a):
    return list(zip(*a,strict=True))


def mul(a,b):
    cols=tr(b)
    return [[contract(r,c) for c in cols] for r in a]


def det(a):
    d=zero
    for p in permutations(range(len(a))):
        v=one
        for j,k in enumerate(p):
            if sum(t>k for t in p[:j])%2:
                v=-v
            v=v*a[j][k]
        d=d+v
    return d


def adj_inverse(a):
    r=det(a).reciprocal()
    def entry(i,j):
        w=det([[a[k][l] for l in I if l!=i] for k in I if k!=j])
        return r*(w if (i+j)%2==0 else -w)
    return [[entry(i,j) for j in I] for i in I]


def ceil_root(a):
    require(a>=0, "negative variance upper bound")
    return 0 if a==0 else 1+isqrt(a-1)


def upQ(a):
    return -(-a//Q)


def ppm(a):
    return upQ(10**6*a)


def gram(C,M,u):
    g=mul(mul(M,C),tr(M))
    for k in I:
        g[k][k]=g[k][k]+u[k]*u[k]
    return g


def support(r,C,n):
    # sqrt(4n r C r^t), rounded outwards in units 1/Q
    return ceil_root(4*n*contract(mul([r],C)[0],r).r*Q)


def total(V,C,n):
    return [sum(v.mag() for v in row)+ceil_root(4*n*C[k][k].r*Q)
            for k,row in enumerate(V)]


def phase_word(events):
    word=[]
    for t in events:
        if not word or word[-1]!=t:
            word.append(t)
    require(word==['rise','high','fall','low','rise'],"first crossing")


L=26
B=S//10**11
eta=500*B
dJ=1
chartbox=chart(B)
centers=[[U]+[a*S//10**24 for a in v[:3]] for v in TRIALS[26]]
times=[v[3]*S//10**24 for v in TRIALS[26]]


def flight(i,tilt):
    require(tilt[0]!=0 and size(tilt)<10**12,"tilted strip")
    P0=[[rat(x,10**12) for x in tilt],[zero,one,zero],[zero,zero,one]]
    W=[b*B for b in ([8500,88,18,30] if i in (7,8) else [8000,80,9,20])]
    V=mul([[rat(x,r) for x in v] for v,r in zip(chartbox,W,strict=True)],P0)
    C=[[zero]*4 for _ in I]
    x=centers[i]
    T=times[i]
    dt=S//16
    N=ceildiv(T,dt)
    require(x[0]==U and 15*S<T-eta<T+eta<19*S and T-(N-1)*dt>eta,"clock")
    events=[]
    for j in range(N):
        sizes=total(V,C,j)
        R=[max(ceildiv(101*t*r,100*Q),r//65536)
           for t,r in zip(sizes,W,strict=True)]
        require(all(0<a and t*r<=a*Q for a,t,r in zip(R,sizes,W,strict=True)),"input bound")
        y,A,e,w,sign=one_step(x,R,min(dt,T-j*dt),18)
        if abs(x[0]-U)>w:
            events.append('high' if x[0]>U else 'low')
        else:
            require(sign in (-1,1),"contact speed")
            events.append('rise' if sign==1 else 'fall')
        M=[[rat(z*col,a*r) for z,col,a in zip(v,W,R,strict=True)]
           for v,r in zip(A,W,strict=True)]
        u=[rat(z,r) for z,r in zip(e,W,strict=True)]
        V=mul(M,V)
        C=gram(C,M,u)
        x=y
    phase_word(events)
    return W,V,C,x,N,events


def crossing(data,j):
    W,V,C,x,N,events=data
    y=centers[j]
    dt=[a-b for a,b in zip(x,y,strict=True)]
    z=[abs(d)+upQ(r*t) for d,r,t in zip(dt,W,total(V,C,N),strict=True)]
    # Center field rounded at the *destination*, including current rounding.
    result=polyfield(y,[0]*4,J,0,10)
    f=[v[0][0] for v in result[1]]
    require(y[0]==U and all(0<=y[k]<=S for k in [1,2,3]),"target center")
    w=[a+up(2*eta*(abs(v)+S//100000)) for a,v in zip(z,f,strict=True)]
    jac=lipschitz(y,w,result[4])
    s=[up(dot(v,w))+10**9+dJ for v in jac]
    require(all((w[k]-z[k])*S>eta*(abs(f[k])+s[k]) for k in I),"terminal tube")
    require(eta*(f[0]-s[0])>S*z[0],"bracket and transversality")
    clock=[v*eta//S for v in f]
    err=[1+up(eta*v) for v in s]
    K=[[rat(a,r) for a in row+[v]] for row,v,r in zip(chartbox,clock,W,strict=True)]
    H=adj_inverse(K)
    end=mul(H,V)
    d=[rat(a,r) for a,r in zip(dt,W,strict=True)]
    t=[rat(a,r) for a,r in zip(err,W,strict=True)]
    base=[]
    bound=[]
    for k,row in enumerate(H):
        base.append(contract(row,d).mag()+support(row,C,N)+
                    upQ(sum(u.mag()*v.r for u,v in zip(row,t,strict=True))))
        if k==0:
            end[k][0]=end[k][0]-rat(3,2)
        bound.append(base[-1]+sum(a.mag() for a in end[k]))
    require(2*bound[0]<Q and max(bound[1:3])<Q,"covering")
    return bound,base


def check_all(vertices):
    require(10**10*J<=78575827403*S<10**10*(J+dJ) and dJ==1,"current")
    require(len(centers)==len(tilts)==26,"vertices")
    for i in range(26):
        if i!=7:
            require((abs(centers[i][3]-centers[7][3])-2*size(chartbox[3]))*10**6>S,"marker")
    worst=[0]*4
    base_max=[0]*4
    count=steps=tests=0
    print("edge steps | |a'-1.5nu| |b'| |c'| |tau| | center estimates (same order), upper ppm")
    for i in vertices:
        data=flight(i,tilts[i])
        steps+=data[4]
        for j in ([0,1] if i==0 else [(i+1)%26]):
            bound,base=crossing(data,j)
            worst=list(map(max,worst,bound))
            base_max=list(map(max,base_max,base))
            tests+=data[4]
            count+=1
            print(f"{i}->{j}",data[4],"|",*map(ppm,bound),"|",*map(ppm,base),flush=True)
    print("PASS",count,"edges,",steps,"distinct steps,",tests,"with multiplicities")
    print("worst ppm",*map(ppm,worst),"center",*map(ppm,base_max))


if __name__=="__main__":
    require(len(sys.argv)<3,"optional argument is a single vertex index")
    if len(sys.argv)==2:
        i=int(sys.argv[1])
        require(0<=i<26,"vertex index")
        check_all([i])
    else:
        check_all(range(26))


````

### `source.sha256`

````text
<!-- R7 source.sha256 10100 6609b7addaf831ab6f1fa06de457ecc2979112208eb6ccce133a614409b7f06a -->
32839fdb3b2c2eb3f456b5f6b151582125062bed40184cb403ca80f570e4c130  check.py
c1ffd741f92453f43d239675a6fa5075f7e5f78ec2c1eef689b5c35d04348633  expq/activation.md
14a4d93ba94e2b5bb3a28792c3f3cd8cf2f2966166957ea51a7bd78eb714a14e  formal/AnCore.lean
19dfc8d14c7dda050ee4ae83423d3bfc41f0b5bc17af01367713e8bd8e3b7a75  formal/AnTrial.lean
3e06121bca700b06b7a4edefb375df21b5369e90e42d2c1668110e39b2d786dc  formal/Arrival.lean
a462cdcc344e5b9f851b4be3abefb92896ce906f6dc3de0d26ba84bafec55111  formal/Audit.lean
8e0c56841ad2707fb44e070d7f59fa8ff5b2f996f96d8a5a07de408d3c98dab5  formal/Block.lean
d9e0ccdca9b1e67602ead5230c0d49ce681787321ae33cb955779dc1a21aa8d8  formal/Box.lean
320899f79cdfa7bde4937dbfec6955605acd9f25ecebca0c17f2601f9e04f969  formal/Certified.lean
db1add54a850354b41a2cdc8c21f95ecc8ef07e2f6125cd14de6ded6939a053d  formal/ChainExists.lean
b1c65555c93f5f2a437ce63bf75019a4eee2762bbc7c5b71b351edd2e45f8b91  formal/Cover.lean
00c3629d72357aa0f06a89f31275129e2b71845a43eba5f65702a09f5feb8b90  formal/ETrial.lean
9502f509bccc56023a8ee90ecc41d3436fdc2f1f8053f0e6814b16beda8fd57a  formal/Edges.lean
c1c560589748978b560e1ef1af188b7a5632e8620851d7961b352907161b5f20  formal/Entropy.lean
a6a2f5822c0c87079b27bf0c38841ddea56c04d8710f5c37260f0ff8af18fa10  formal/Envelope.lean
7d6276e0db5f8bf815f0a666397d8100eb104b1e88068c15b42f6c1294021b8b  formal/EnvelopeBound.lean
509ec5e8dd4d02495f9d535e6601568cb80a7140115d5c68760466acd66a19fd  formal/ErrorFace.lean
814b19f924a0addc9d8d80c365efa377e18ec1b7937cb16a3a6333600bbdcc2b  formal/Exit.lean
453d3cb6eac90d5c218909b3cc113bda884088ad25b07b0b429e9a2bce16b54e  formal/ExpStability.lean
71ffe67b67c4970eb0b887029f55863f2c24711c98a10ccf0e81980f491327ab  formal/Exponent.lean
a0832ebd90909901f2307b9dff09c62edec9003e13b4d1502ed458524ef82a12  formal/ExtraFace.lean
6897792fda53e87643f4b349d2b08dd94c56b0007f079da840387c630fa289ef  formal/Factor.lean
fe0c5128260ca3e3770dc6e2212683c72f94a3c5a666ae58e14196b9cdeb9f3e  formal/FirstExp.lean
2cf13144290f762a862d3dce4a0f3371ec1f17ff58a116b0b0039e546ca877b5  formal/FirstVoltage.lean
86a991d0c86b00afb1d4def035cf02654d71c59cc7d119a78d4c564dae61eb14  formal/Flow.lean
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
7ef0c89d0fa06ee2bc82c17cd8070142f2b9eac00c7ca76b8828e4724ccd48df  formal/Horner.lean
99047ead739ce58b22b596d25ddaa7490c9a634f01410ee311071b5fc0bf3827  formal/InitExp.lean
edc03b4abfd500747af9e0f03c429ca39f0952e61ff633813e3e882bd8640eea  formal/Input.lean
9bd8d81339bf83ee9e683a0f604399c6707e54a936fadd7d6a23b97f35165831  formal/Interior.lean
0943f1d8151c0af64aa1c09bbef43ae0ccb631cb46c14222fd1f1d095af572ad  formal/Invariant.lean
75807ed4ceeb9dc09e3147305f227a53b124afa2099c7c408b1b5c466124cf9c  formal/Journey.lean
10f97ac6c8a56ee921f6d6b92723089019ef4104e00af4a035376e064ff83d72  formal/Land9.lean
afc20055fdac8a98d8bab869609a248f9544c0d2950037decfcd30af83197654  formal/Last.lean
c35527a5d68b31f1eb0a293acdfda383a713c749db86100c6a224015d39be626  formal/Laws.lean
5cc1342a011df09370bd0109c564d4212ec0a4b809157ce70bf989c8fca900a9  formal/Marker.lean
39ed4f2528f0a10eb44bfef3c19362177322af65514d5d9c75ddf8a9956ad5b5  formal/MarkerGrowth.lean
10d38437b26f336bb9d5271924102e884ddf9a150edc3afa7d9406669048c2e3  formal/Model.lean
4d66480ec55ced6f63a11dd6440413520ffd4f89a4740251eb6c60580cd9a955  formal/Moving.lean
7a2b4301c36c8fbc27c58ac55d477db549affec2bd4df2b386d5243bee23f259  formal/Near26.lean
923891ac6c21250a28d5c99473d7897c6f6b6fa1f9edfa1d835a246dfb45ff88  formal/Near9.lean
2ce64fb90e718141fba8a45d728f5c975ac8a7c729232771cd339b64d8553dda  formal/Negative7.lean
da9b34f2d6f5c0c329533026167e13512119c3f4a15bf56ada6be9e8e97905b6  formal/NineHomeo.lean
d9367d2cde52e4f916c2bfadc9a9658616e49a0b7ca4400459ad6aa33a2c7533  formal/PTrial.lean
f4dfba9e6b8fa1b66334192e10f242d90b28f7ef23c45e5430a5c94b9a7148b2  formal/Packed.lean
9a7fd5dcd6ce967013d9dda64eac9104475c4a08f5b06c71759e5f6d65e51139  formal/PackedExp.lean
84bf27ce4affdb0383e51358e0f056d61b8aa6d2baac7f7378df6a20349fcdce  formal/Packet.lean
27df37fb31765ba4741334c0e3fb05407491fa8de2e26e184be89c7bfe3513bd  formal/Physical.lean
81ad002b313b952f77aa2cc2a664bd0bec82c4a6a9cbccab0950fdd37daf1138  formal/Plan.lean
5892dfe7f70e44378bf0fd926ca891588854a56326396e069625e5e546f596c8  formal/RateSound.lean
70a26d2e3aaa61548ea8ba341fe8e366acc10a1f45891b4d7181a4480a0430f1  formal/Residual.lean
ef0b7afcae0e11ef5cc18a763cb5165575b6b9f0ed6e5061dd7dff0eb77dd757  formal/Return26.lean
aab3a9bf4985d7c94e44c5eceb1a74e852009c22aabff6230ed0b0701c367abb  formal/Returns.lean
d91134294e0c7607718b4a842adf404d4803db0990822dea249c0019954a9d68  formal/RoundSeven.lean
e71753e5a3f05c501eec9b7d403e83c47a2efb2ea4293d6830ac6b4586a4071a  formal/Rows.lean
3e211bae0e88235fe843283c7c97a262d9342af18f81cd89cd56b9ea1484493c  formal/Segment.lean
2d14f79ce21d0cbc7d74e159abc16f79c9ff287ae9cb2ebd761f210940027ffb  formal/ShootGluing.lean
5e79840d547faffe78a3462a670ef07797fd424ff8acd7d8c11cca6169b3f297  formal/Shooting.lean
5cd44ca630717f9db087fb3eeb228ff6dd7e7ff5dfddb6254a8bbe7d76179ab5  formal/Slab.lean
ee13f39ca596ff5e986442ddd1190000445b1080bdc953811ebc9044465472fd  formal/StepSigns.lean
ec98c69ec171b1af216c1c53821f78730f5740556e79c3230d83233599dd90d1  formal/Stitch.lean
ad72bdb6f79bbd6bcb62cd45ff2e84a176ca234ab25fdd53bc154bf7223ac704  formal/TestTools.lean
55e15eea932490b98b6bd2d09fa4f419c2cd96927683b5b9bf8ff9f371a231f3  formal/TightBound.lean
856d947e96ffaa3cf60d7b59e443113546dcf42082a4e6f5546f27db8f7e3ce0  formal/TightEnvelope.lean
d4e394a785db7c4638a6de89c1fa28d6b0575656b299898aedaa007b72bac745  formal/TightPhysical.lean
2deb0c31ae8218cf2ca35a864e5ded1afd95ec5464ca22c3fedc95591cd6b385  formal/TightSodium.lean
b7f17d2a429a61e1cbdd14d1998fee644d033e7abc32cc3aa9915e1a09b422e6  formal/Tiles.lean
3cf29a3cbfc18658e12136d79948b8158faec18aa49b0c4d11d6cf5deb64a7ee  formal/Tilt9.lean
1e7fe69e69131b8aa279dbc1b43e0ef72c71af6d240f198afdf8d651703859bd  formal/TiltChart.lean
a59fd0c593804d71f92d439231d660551788b96eb87eb5c7400f89791cb92917  formal/Tilted.lean
740879e91b290805e791099ced2bf84cd2dbd74b91ad6de5197bce0f8263acbe  formal/Trace.lean
4262b4d1a08a7ad1e36e37af08db74d54852db516bf0f49f744f0a1cc79a2b67  formal/Tube.lean
c2cec97841831575514842ee568c83ef7ebffa04c9507e7ce123be7a8eb63b46  formal/Unchart.lean
a4d9d7d967269ba58a67bbbd7a9aaac5bc117e25b12dd98e792b4fd8307b3d74  formal/Vel.lean
13169c5540faf0aba661bb92674ee2f52eb6724fd636ed0f5e88afee16315113  formal/Verified.lean
cb187fa673095befe70536742120e69481bc61f07335b0df4605d2a4508cad7d  formal/Vertices.lean
92714c432c30123b72b9fec535b7ac1e12ccf4e1cc473bc5a06d0f81547e4928  formal/ViaWindows.lean
b4da7235f0e83facfcf6fc1ce6eb4bec728ab9453d19b62b8d69526ea31466d7  formal/VoltageFace.lean
b692080ec8ea6dec1b8dc90022eab52b361373cabe1ba8e97aa7b83f1d48470d  formal/Walk.lean
e557ebae80939420484e19f5aaeba7860b3a1d2a280c08d084f6d4be5dae5870  full/NOTICE.txt
ffe9e225d0f66fb6d032636981df76c75d5d59c13f93695ad3d30536e158050f  imports.txt
9819b45b7d9973cb8bcbe015196eddb5e43c80681b5226b234ade1bad884aaeb  numeric/centers.log
e4dcdc1e8a1b9da02274c36fb57ec01a3b162711743e4a2914ef11e38c9dc2cd  numeric/centers.md
61ec410004dfb21ac83a510c4ec8f763aa1835c59e3b0baf49b2342657c21132  numeric/centers.py
788dcc7952788666169117e9b99b60012bc9121da27b9c9edbc0409cc7d85e37  numeric/chain.py
34fdb7af225ec4bb310483000d56a071a92e613169480a8dd446ae958b986488  numeric/emit9.py
6469dfa70f366ad1297bc20b79c308bd003818d45906bb0c081d55e1c07647d3  numeric/patch.log
4e7c21e695b01917e7e7850e29406ad0e86d3c15f8c83a60a7f47503ec0a9e38  prior.txt
cd37eb74dd3f37db6717cf601565de7d429422cdefe40cd781ceac5809da6453  proofs.sha256
443d9b5fcc51ede1ff0923a04002f6f15e28f39233237b870ef46055e27edfcc  regenerate.py
b362379c8e178bc80d6af50b85494fab6dc7b98e40b116692f48eb4a5a97defa  replay/README.md
c848c28084984fcfebfdc70c8622fc7ca375b58ce452416e916826c9adc74dcd  replay/RealRates.md
4dbc59b894491bb17b08cfae5a9f7aa4b79d31cd0545123a403ea12cd5589999  replay/columns.log
b296dcaacf13b374bb2ceb320f50df2d33475153bdc0b3008ec708931f5cd79a  replay/columns.py
fab686be4e2cdbcd32d2ac0363042b3a784381b3d5b8bb9d813357a75a467e8d  replay/controls.log
80848fbb36007388bcc5dd49c386aa97f39b88a54f5ae84abb4223731355b364  replay/controls.py
baa2cb31d9de874f4e56cca55bbf1edf7699a61b240a7ca6fc6d717541905fcc  replay/cover.log
a3a6b486db8d1924071c78b3b264abdbce2eddc6404595e7f439819ff92f2e0b  replay/rates.log
f6e4e02df99497cffc1d08e9009e59f99de0283018de561ebe55b7db9823736b  replay/rates.py
401d282d0a8773f6e464157817cd6fbc6a8e99e77b544d5a621a8deddd245575  replay/real.log
7ca6d219a63a15292f766f6ce9c70aedb9d5a335157f4fed172d993bdc9f1ee9  replay/real.patch
603e6db6e99ff3e2cb0d42b3a29d952d04f1f72eb366ac8a8453862e2a8cbf94  replay/verify.py
ba863e2ce0486843cd6d76294445b6200b7f7b019b288d1dc9675918401b6df9  replay/verify_real.py

````
