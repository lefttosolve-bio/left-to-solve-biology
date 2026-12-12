# Binary itineraries on a wider current interval in the Hodgkin–Huxley equations

This note accompanies the integer graph verifier in `evidence/hodgkin-huxley-fold-of-cycles/bigdog69-lab-5`. The model and section are the same. Voltage is in the depolarization convention, $E_L=10.613$, the section is the first upward return to $u=4.5$, and $J_0=7.8575827403$. All current intervals below are closed, in µA/cm². Each orbit uses a single fixed current.

## What changed

* A fresh calculation encloses the first return of both full regions A and B from Chase Hendrick's construction over $|J-J_0|\le2.2\cdot10^{-7}$. This widens the band from [#275](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/275) by a factor of 22. The code uses new time propagation and stores the entire matrix of accumulated error columns. The degree-four input models, chart, some table arithmetic and the floating-point assumptions have precedents in [#275](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/275) and [#280](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/280). It does not use their trajectories or partitions as inputs.
* For every such current the covering gives a compact invariant set on which the return map factors onto the full two-sided binary shift. Its topological entropy is at least $\log 2$ per return. There is a periodic realization of every periodic binary word. The coding need not be injective. See the separate evidence README for a different, uniformly hyperbolic subsystem with unique coding on a narrower band.
* Exact calculations of transition times and growth give an entropy bound **above 0.040252 nats** for the time-one-millisecond map on the wider band, and **above 0.040507** on the original $10^{-8}$ band. These estimates require the respective first-return enclosures. They do not measure a firing rate or establish attraction.
* At $J_0+2.231\cdot10^{-7}$ one sufficient inequality already fails. At $J_0+2.486\cdot10^{-7}$ a point of B's designated exit face returns strictly inside B. This excludes the same covering on a band containing that point in parameter space. It does not exclude chaos.
* The Lean proof now reaches the explicit HH equations, with a conditional first-return theorem and a separate result turning integrated defects into bounds on true solutions throughout a step. The geometric tests for 217 leaves are fully checked. Supplying solutions and all the pointwise estimates required for the concrete flights is still open in Lean. This is a computer-assisted proof with a numerical part subject to review.

## Why the covering suffices

The compact regions are disjoint, have a common transverse rectangle and use a horizontal coordinate from −1 to 1 between their respective continuous graph boundaries. The first return is continuous on each of them. For a chosen destination, express the returned state in that region's chart, extending the horizontal coordinate linearly beyond the boundaries. The transverse coordinates are strictly interior on the entire source. On the two horizontal faces the new horizontal coordinate is strictly beyond the destination in opposite senses. The order may depend on the source.

For any cyclic word put one independent point in the closed coordinate cube per letter, and let $F_i$ denote the return in the next letter's chart. Form a continuous self-map of the product of cubes. For each transverse coordinate update the point at index $i+1$ by the corresponding output of $F_i$. For the horizontal coordinate $x_i$ update by clipping

$$
x_i-\sigma_i(F_i^1-x_{i+1})
$$

to $[-1,1]$, where $\sigma_i=1$ for left-to-right crossing and $-1$ otherwise. At either face the unprojected update points strictly inward from that face, so no fixed point lies on it. Brouwer's fixed point theorem now gives all matching equalities. Thus the word is realized with the prescribed period, which is least if the word is primitive.

Full bi-infinite matching sequences form a compact closed subset of the product of the union of the regions. Periodic realizations and compactness give every bi-infinite binary itinerary. Projecting to the point at index zero is injective by forward and backward uniqueness and the first-return property. Indeed two different preceding flight times would give an intermediate upward crossing on the longer flight. This projection is a homeomorphism onto its compact image. Reading the region labels gives a continuous factor, and distinct words of length $n$ give $2^n$ trajectories separated at some iterate before $n$ by the positive distance between the regions. The union of the flights from this invariant set is compact by continuity of the flow and of the bounded return time. The finite growth argument below applies on that lift.

## Reproduction guide

The numerical proof, limitations, exact growth argument and Lean guides are followed by the sources. The supplied `run.py` and `claim.json` concern the site's certified format. Only the separate final JSON interval concerns the fold near 6.26. The project runner does not check the material in this note.

Download the **raw** UTF-8 note as `round5.md` with LF line endings. In the repository checkout set `E` to the path of the submitted evidence folder. Run the following in a clean directory containing `round5.md`, using an unused destination `r5`. This copies the three evidence files and extracts the supplied sources. Each file is marked with its byte length and SHA-256. The code does not run any extracted program. The trace and its Lean data module are generated during replay. The in-place commands below create the reference output files required for any subsequent comparison with `full/replay.sh`.

```sh
E=evidence/hodgkin-huxley-fold-of-cycles/bigdog69-lab-5
python3 -I - round5.md r5 "$E" <<'PY'
from pathlib import Path
import hashlib,re,shutil,sys
data=Path(sys.argv[1]).read_bytes()
out=Path(sys.argv[2])
out.mkdir(exist_ok=False)
for m in re.finditer(rb'(?m)^<!-- R5 ([a-z]+/[A-Za-z0-9_.-]+) (\d+) ([0-9a-f]{64}) -->\n',data):
    name,n,digest=m.groups()
    if name.split(b'/')[1] in (b'.',b'..'):
        raise ValueError(name)
    block=data[m.end():m.end()+int(n)]
    if hashlib.sha256(block).hexdigest().encode()!=digest:
        raise ValueError(name)
    target=out/name.decode()
    target.parent.mkdir(exist_ok=True)
    with target.open('xb') as f:
        f.write(block)
for file in ('README.md','claim.json','run.py'):
    (out/'graph').mkdir(exist_ok=True)
    shutil.copyfile(Path(sys.argv[3])/file,out/'graph'/file)
print('Extracted',sum(p.is_file() for p in out.rglob('*')),'files including the graph verifier')
PY
cd r5
```

Use Linux x86-64, CPython 3.12, GCC 14 with IEEE binary64 and no fast math. Keep Python assertions enabled. Review the sources before executing them. In the replay root, `graph` contains the submitted checker. One command `python3 -I graph/run.py` runs both graphs and the fold. Flags `--graphs` and `--fold` run the two stages separately. The complete run took 306 seconds locally with the project's no-network `unshare` runner, one CPU and a 2 GB address-space limit. The program exited 0. The project compared the interval successfully and returned 3 for maintainer review. The problem has no machine-readable target.

For the full regions use the following commands. They generate a header, all 217 output rows and the logs. The expected SHA-256 of `full.csv` is `17e9f9553ae0732ce7eefb6c058ba60a31a7ac3ed93b96b6b5e97f6342620439`. An architecture-dependent change needs investigation before relying on this trace.

```sh
set -eu
(
  cd full
  python3 -I make.py >model.h
  python3 -I drive.py
  g++ -std=c++17 -O3 -march=native -ffp-contract=off -fno-fast-math full.cpp -o full
  ./full >full.csv 2>full.log
  cat full.log
  g++ -std=c++17 -O3 -march=native -ffp-contract=off -fno-fast-math shoot.cpp -o shoot
  python3 -I probes.py full.csv
)
(cd limit && python3 -I limit.py)
python3 -I entropy/extended.py full full
python3 -I entropy/pressure.py formal
```

For the audit run the following from the same root. Each Python audit of the graphs loads the checker as code. `adjoint.py` independently multiplies the sparse matching matrices on three edges (3,216 rows), reusing the step enclosures and inverse guess. `audit_rates.py` recalculates both graphs. The last three numerical tests use the generated header.

```sh
python3 -I tests/controls.py
python3 -I tests/check_cauchy.py
python3 -I tests/check_rates.py graph/run.py
python3 -I tests/adjoint.py graph/run.py
python3 -I tests/audit_rates.py graph/run.py
python3 -I tests/rates.py full/model.h
python3 -I tests/jets.py full/full.cpp
python3 -I tests/steps.py full/full.cpp
```

For Lean use version 4.33.1 with Mathlib at commit `0df444a360eaa60ab8c11dca51a86af692955474`. Set `MATHLIB` to the absolute path of that checkout. From the replay root, run the following. The cache command can be skipped if dependencies are already built. The compilation and kernel check use no network once dependencies are present.

```sh
D="$PWD/formal"
(
  cd "$MATHLIB"
  lake exe cache get $(awk '{print $2}' "$D/imports.txt")
  lake env bash "$D/check.sh"
)
```

The script regenerates `Replay.lean` from the wider trace at band 22, compiles all 25 modules, runs `leanchecker`, and then checks six negative controls. `HHReplay.tables_ok` has no axiom dependencies. `HHReplay.certificate` uses only `propext`, `Classical.choice` and `Quot.sound`. Its two unproved inputs concern solutions and trajectory estimates. The Lean checks do not certify the Python contraction bounds, the C++ arithmetic, or the time-one entropy improvements.


## Checks that could have failed

The first experimental four-way split of the current had an incorrect decimal conversion in its center offsets. We discarded those results, corrected the formula, checked all four closed intervals against rational endpoints and reran the solver from scratch. The corrected source has the hashes given in the audit. Two builds agreed byte for byte on all 217 leaves. The extra trajectory probes are diagnostics. The proof uses the enclosure of the whole cell. The graph recomputation uses a fourth power in the potassium contribution to the voltage derivative. All 1,280,856 rate coefficients for distinct voltage and order inputs were independently enclosed within one $2^{-118}$ unit. The analytic allowance was two. Four deliberately damaged graph inputs and six deliberately damaged Lean tables were rejected.

The nine earlier Lean modules are reproduced from [the pinned Round 4 note](https://github.com/bigdog69-lab/left-to-solve-biology/blob/f4d7429498601454c2150c9ea460d5772d80e1b8/notes/hodgkin-huxley-fold-of-cycles/bigdog69-lab-4.md). The other sixteen include the regenerated data module. The credit and license for the adapted chart data are in `full/NOTICE.txt`. Changes since the prior calculation are described in the individual sections.

## Time-one entropy on the wider band

Apply the proof in `entropy/pressure.md` below to the wider trace. The script `extended.py` obtains the degree-eight Bernstein coefficients by the polar form. For a monomial of degree $k$ use the average product over the $k$-subsets of eight arguments, with $j$ copies of the upper endpoint and $8-j$ of the lower. This symmetric multi-affine extension agrees with the monomial on the diagonal, hence expansion by affine interpolation gives exactly the Bernstein coefficients. The script uses rational chart data from `make.py` and rounds times outwards from the binary64 trace. From 167 body cells and 1,713 candidate transitions it retains 67 cells and 604 transitions after pruning. The 128 seven-letter costs take 60 distinct values. With $r=0.040252$, degree 15 and 20 matrix iterations, the minimum lower row ratio is at least 1.000008632142, strictly above one. All remaining steps are identical to the original-band growth proof.


---

**full/README.md**

<!-- R5 full/README.md 16643 954e5444a55ea8414420eaa19e2010425592d7939426e93c753d7f182408b70c -->
# Validating one upward return on the two full Hendrick regions

For **each fixed current** $J\in[7.8575825203,7.8575829603]$ with $E_L=10.613$, this calculation encloses a first upward return for every point of both closed three-dimensional regions. The first-coordinate faces cross both targets in opposite orders. The other two output coordinates are strictly inside their common target ranges. These are the continuous-map hypotheses for a two-symbol covering argument. They do not assert a unique orbit for each itinerary or uniform hyperbolicity.

The verifier implements time series and a forward generator matrix in a new C++ solver. It shares the section and exact chart data with the Hendrick proposal, as well as broad Taylor-model and covering ideas with earlier work. The table generator adapts the integer arithmetic of the earlier cubic audit. The optional numerical cross-check adapts the earlier quartic audit. The verifier does not read a previous enclosure, return time, partition or trajectory to generate its bounds. Its arithmetic and analytic arguments below require human review. There is no Lean verification of this ODE calculation.

## Replay

Run `sh replay.sh` here on x86-64 Linux with GCC and Python 3.10 or later. The reference used GCC 14.2 and CPython 3.12.16. No packages or network access are needed. The script uses a temporary build directory and requires a byte-for-byte match for `full.csv` and `full.log`. The floating-point probes can vary with the long-double math library. The solver alone took about 132 CPU seconds on one core. To build just the bound-producing part in a fresh directory containing the source files, use

```sh
set -eu
python3 -I make.py > model.h
python3 -I drive.py
g++ -std=c++17 -O3 -march=native -ffp-contract=off -fno-fast-math full.cpp -o full
./full > result.csv 2> result.log
cat result.log
python3 -I probes.py result.csv --tiling
```

The reference CSV has SHA-256 `17e9f9553ae0732ce7eefb6c058ba60a31a7ac3ed93b96b6b5e97f6342620439`. The final run accepted 217 cells in 226 attempts, counting 126,337 integration steps including rejected attempts. Every accepted cell passes on all four current subintervals. The CSV combines their output bounds by taking coordinatewise extrema.

| Region | Left face cells | Body cells | Right face cells | Outward body return times (ms) | Upper bound on body $\lvert c_3'\rvert$ |
|---|---:|---:|---:|---:|---:|
| A | 8 | 38 | 9 | [15.7316, 16.7987] | $4.31\cdot10^{-7}$ |
| B | 17 | 129 | 16 | [17.3503, 18.8113] | $5.36\cdot10^{-7}$ |

Each CSV line lists region (A = 0, B = 1), face ($-1,+1$ or 0 for body), subdivision depth, midpoints of $(s,\xi,\zeta)$, their three radii, then lower/upper pairs for $(c_1',c_2',c_3',T)$. Primes denote values at return. Cell coordinates are exact dyadics. Output bounds are round-trip decimal representations of binary64 numbers. Recover each with `Fraction.from_float(float(field))` before exact comparisons. The strings themselves may round inward.

`probes.py` checks the dyadic partitions strip by strip and verifies all output inequalities against the stated rational thresholds. At full replay it also compares 2,317 unique trajectories from a separate long-double extrapolation solver against 7,680 corner and 217 center incidences, checking all five current subdivision endpoints at spatial corners. The 83 step-halving checks include the smallest observed margins. These trajectory comparisons are numerical diagnostics only. The checks on the CSV cannot establish the ODE enclosures without the solver and argument below.

## Inputs and conclusions

Use rest-relative voltage $u$, time in ms, and gates in order $m,n,h$. The vector field is

$$
\dot u=J+0.3(10.613)-0.3u-120m^3h(u-115)-36n^4(u+12),\qquad
\dot g=\alpha_g-(\alpha_g+\beta_g)g.
$$

Set $\psi(x)=x/(\exp x-1)$ with $\psi(0)=1$. The six functions used by the solver are the pairs $(\alpha_g,\alpha_g+\beta_g)$ from

$$
\begin{aligned}
\alpha&=\big(\psi((25-u)/10),\,0.1\psi((10-u)/10),\,0.07e^{-u/20}\big),\\
\beta&=\big(4e^{-u/18},\,0.125e^{-u/80},\,1/(1+e^{(30-u)/10})\big).
\end{aligned}
$$

The fourth input coordinate in the solver varies the current about a center, remaining fixed along each solution. `drive.py` checks the compiled constant and linear terms at zero state against exact rational drive intervals. Their endpoints are $7.8575827403+k/10^8$ for $k=-22,-11,0,11,22$, before adding the leak offset.

The section is $u=4.5$ with positive voltage derivative. For each region $i$ take $(s,\xi,\zeta)\in[-1,1]^3$ and gates

$$
A+E c,\qquad
c=\big(z_i(s)+\xi w_i(s),\,0.0028s-0.002,\,10^{-6}\zeta\big).
$$

The exact decimal data $A,E,z_i,w_i$ appear at the top of `make.py`, with polynomials in ascending order. Source data are adapted from [Chase Hendrick's chart](https://github.com/ChaseHendrick/hh-dynamics/blob/7c19e93d2c24bfd289e62b82dcbe0047a17dfe5e/work/chaos/data/horseshoe_Jgo.json). See `NOTICE.txt`. The generator checks $E^{-1}E=I$ over the rationals. To prove $p>0$ on $[-1,1]$ it checks every coefficient of $(1+y)^8p((y-1)/(y+1))$ is positive, including the leading term for the right endpoint. For $L_i=z_i-w_i$, $R_i=z_i+w_i$ this gives

$$
-3.2\cdot10^{-6}<L_A<R_A<L_B<R_B<4.1\cdot10^{-5},\qquad L_B-R_A>3\cdot10^{-6}.
$$

The generator checks physical gate bounds on the enclosing prism. For the outputs `accept` insists on $-0.0048<c_2'<0.0008$ and $|c_3'|<10^{-6}$ everywhere. On A's left face and B's right face $c_1'<-3.2\cdot10^{-6}$, while on the other two faces $c_1'>4.1\cdot10^{-5}$. This places the images strictly beyond both curved target faces for every allowed stable coordinate.

## Rate bounds

`make.py` builds a table for $f(V+16x)$ through degree 35 at $V=-10+k/4$, $0\le k\le128$. All interval endpoints use directed integer arithmetic at scale $2^{512}$. For $|a|\le5$, the Taylor polynomial for $e^a$ through order 160 has error at most $2\cdot5^{161}/161!<2^{-512}$ by the geometric tail bound. The remaining coefficients of $e^{a+bx}$ follow by multiplying the preceding term by $b/j$. Quotient coefficients follow by comparing powers, checking each constant denominator interval omits zero. At the removable singularity the denominator after cancellation is $\sum_{j\ge0} b^jx^j/(j+1)!$. Each emitted hexadecimal binary64 value $h$ is checked to enclose the exact input within $|h|2^{-52}+10^{-95}$. Binomial coefficients through degree 35 are exactly representable.

At the table center or any actual real step-start voltage $U$, all six $f(U+16x)$ are analytic and bounded by 2048 for $|x|\le1.8$. Indeed `prepare` requires $|(U-V)/16|<0.16$, hence $-13\le U\le25$. For the arguments $z$ of $\psi$ or the logistic function, $|\operatorname{Im}z|\le2.88$. Rotation through $-\operatorname{Im}(z)/2$ bounds the real part of $\int_0^1 e^{tz}\,dt$ after rotation below by $\cos(1.44)e^{-4.38}$ for the two $\psi$ arguments. Here $\cos(1.44)>1/8$ by its degree-six alternating lower bound and $e^{4.38}<3^{4.5}<141$. Thus the reciprocal integral has modulus below 1128. The rotated logistic denominator has real part at least $\cos(1.44)$. Each other exponential rate is bounded by $4e^{41.8/18}<108$. Cauchy's estimate now bounds coefficient $j$ by $2048/1.8^j$.

Write $d=(U-V)/16$, with jet norm $g<0.16$. To shift coefficient $j<16$ to $U$, `prepare` sums $\binom{i+j}{j}f_{i+j}d^i$ for $0\le i\le17$, where $f_k$ is the coefficient at $V$. Charge the tail to the jet radius using

$$
4096\binom{18+j}{j}(g/1.8)^{18}.
$$

Successive majorant terms have ratio at most $(34/19)(0.16/1.8)<0.17$ and $1.8^{-j}\le1$.

## Time series and the induction behind the tail test

Write $\tau$ for time relative to the step start in units of $\Delta=1/8$ ms. `integrate` computes the coefficients of state $y$ and physical derivative $v$ below order $P=16$ using $y_{k+1}=\Delta v_k/(k+1)$. The series $D=(u(\tau)-U)/16$ has zero constant term, so the shifted rate coefficients through $k$ suffice for $v_k$. `convolve` and `product` compute ordinary Cauchy products in time and input variables.

For each series store nonnegative bounds $a_i$ on individual coefficients below $P$ and $a_*$ on the absolute sum from $P$ up. `high` bounds a product's high part by

$$
a_* b_* +\sum_{i<P}(a_i b_*+b_i a_*)+
\sum_{\substack{i,j<P\\i+j\ge P}}a_i b_j.
$$

Given proposed state tails $B$, `validate` builds tails of $D^j$ with this rule. The total majorant $d$ for $D$ must be below $1/4$. Each composed rate tail is bounded by

$$
\sum_{1\le j<P}\texttt{sm}_j (D^j)_* + 4096(d/1.8)^P,
$$

where `sm` bounds the shifted coefficients and the last term uses Cauchy at the actual $U$ and a geometric sum. The same product rule propagates these tails through the vector field. Accept only if, componentwise,

$$
\frac{\Delta}{P}\big(|v_{P-1}|_{\rm bound}+v_*\big)<B.
$$

This test can be justified entirely with finite partial sums. Fix an actual input. The state tail through degree $P-1$ is empty. If through degree $n-1$ it is bounded by $B$, the computed majorants bound the derivative tail through degree $n-1$, since those derivative coefficients depend only on the state through that degree. Integrating gives the claimed bound through degree $n$. Induction and monotone convergence yield absolute summability, including for the derivative. On $|\tau|\le1$ the rate compositions converge within their analytic disks. The integrated series solves the real IVP there, and uniqueness identifies it with the trajectory. No convergence assumption about the search for $B$ is required.

## Parameter dependence and accumulated error

A `Jet` is a polynomial of total degree at most four in the four normalized inputs $(s,\xi,\zeta,J)$ local to a cell, plus four linear uncertainty variables and a scalar error of absolute size at most `r`. Every variable ranges in $[-1,1]$. The stored 70 primary polynomial coefficients and four uncertainty coefficients are exact binary64 values. The sum of absolute coefficients plus the radius bounds every evaluation. The generated `addproduct` keeps all primary terms of degree at most four. Only multiplication by a constant preserves a linear uncertainty term. `drop` charges every other product to the radius by degree groups, counting each omitted pair once. For coefficient sums $A,B$ excluding the radii, the remaining input uncertainty in a product is bounded by $A r_b+r_a(B+r_b)$.

The four uncertainty variables are shorthand for correlated errors. At the step start the true state differs from the four primary polynomials by $G\theta$ for some common vector $\|\theta\|_\infty\le1$. Let $R_i$ bound the absolute row sum of $G_i$. The local linear variables stand for $(G_i\theta)/R_i$ with zero used when $R_i=0$. Local nonlinear estimates may let these variables vary independently. At the end, `Noise::row` transforms a scalar output's four coefficients $b_i$ into a row $\sum_i (b_i/R_i)G_i$, covering zero rows conservatively. `push` forms the new matrix from these rows and appends four fresh columns, one for each output radius including roundoff. The initial call uses an empty matrix and inserts the chart errors. Thus by induction the joint enclosure is retained with every past column. `enclose` uses the absolute row sum when a scalar bound is needed. No inverse of a propagated matrix is computed.

### Binary64 error budget

The argument assumes IEEE binary64 round-to-nearest with gradual underflow and strict operation order as in the replay flags. No runtime transcendental evaluation is used by the bound-producing solver. The program checks machine properties, rounding mode and gradual underflow, and rejects successful leaves with invalid, overflow, divide-by-zero or underflow flags. For normal operations use unit roundoff $u=2^{-53}$ and $\gamma_k=ku/(1-ku)$. Error relative to a rounded result is at most $u/(1-u)$.

* `Jet(double)` charges $4\cdot10^{-16}|h|+10^{-80}$, sufficient for the exact-to-hex generator tolerances and ordinary rounded literals. Cell coordinates and subdivisions are exact dyadics. The drive half-width has a separate $10^{-19}$ allowance. `drive.py` checks the actual errors as rationals.
* Each final signed addition charges $2\cdot10^{-16}$ times the absolute rounded result. `axpy` also charges $(2\cdot10^{-15}|a|+10^{-83})(B+r_b)$ for scalar error and the rounded product. Its scalar inputs are exact chosen doubles, rounded literals or divisions, generated coefficients, or a generated rate times an exact binomial below $10^{10}$. Their input errors fit $10^{-15}|a|+10^{-84}$.
* For `product` the constant product has its own $2\cdot10^{-16}$ allowance times the product magnitude. A retained nonconstant coefficient has at most 16 input pairs, at most 16 operations on a path before the final addition, and $\gamma_{16}<2\cdot10^{-15}$. The code charges $4\cdot10^{-15}$ times the absolute mass of all nonconstant product pairs. The extra final addition uses the previous signed-addition bound.
* For `Noise::row` each column uses at most one division, one product and three additions per path. The sum of errors over columns is at most $\gamma_5\sum_i|b_i|$ for nonzero rows, since $\sum_k|G_{ik}|/R_i\le1$. The code charges $2\cdot10^{-15}\sum_i |b_i|$ and the entire $|b_i|$ for a zero row.
* `pad(x)` inflates nonnegative error sums and majorants by a relative $10^{-10}$ and adds $10^{-80}$. Between such inflations the row sums use at most 2048 columns. The grouped polynomial calculations, time products and geometric remainders are shorter. Even 4096 rounded factors or additions on a nonnegative path cost less than $5\cdot10^{-13}$ relative error, including the effect of rounded constants such as 1.8 in 18 repeated divisions. The geometric majorants also have a factor 2 in place of a required factor below 1.21. Final lower and upper endpoints charge $2\cdot10^{-16}$ times the center before padding, covering endpoint rounding together with the inflation on the radius. The acceptance tests for nondyadic output limits have explicit inward slack.

## Why the recorded hit is the first upward return

`minimum` and `maximum` enclose the **whole signed step** by summing magnitudes of nonconstant time coefficients and the tail. On departure the voltage derivative is positive and the forward endpoint is above 4.5. Until a forward endpoint is strictly below section for the cell, each slab is entirely above, strictly descending, or starts above and strictly rises. Any hit during this part after departure is descending. Once the cell is below, slabs must stay below or strictly descend until the first slab possibly containing a nondecreasing hit. From then to the final root check every slab has strictly positive derivative. There can be only one upward hit in that rising segment.

Once, well after departure and entirely above the section, the solver may replace an ordinary step by a shift of $\Delta q$ where $q$ is a polynomial in primary variables chosen to reduce phase spread. The tentative iterations have no proof obligation. Only the final exact stored polynomial matters, with norm checked below 0.8. Both the state and the time are evaluated at this shift. A backward shift stays in the already traversed, above-section part of the orbit by uniqueness and the signed-slab bound. The cumulative time remains positive.

For the final hit, `hit` chooses a trial $q$ that may also involve the four correlated uncertainty variables. Ignore all intermediate guesses and use the final checked polynomial. Write $R=u(\Delta q)-4.5$ and let $m>0$ be the speed lower bound on the signed slab. The code bounds $|R|/m$ by $\epsilon$ using `enclose` and requires $\|q\|+\epsilon/\Delta<1$. The intermediate value theorem and monotonicity give a unique root within physical time $\epsilon$ of the trial. A root in the negative half of this last step belongs to the preceding slab by uniqueness, where a rising root is possible only in the strictly rising segment. Thus an earlier upward return cannot have been skipped. The return is transverse and depends continuously on the initial condition and current by smooth dependence and the implicit function theorem, with the strict departure and intervening crossing checks excluding branch changes.

To project at this root, let $c$ denote one component of $E^{-1}((m,n,h)-A)$. For any fixed binary64 $k$ the function $c+k(u-4.5)$ agrees with $c$ at return. Its value there is enclosed by the trial value $c(\Delta q)+kR$ plus an error bounded by $\epsilon\sup|\dot c+k\dot u|$ over the signed slab. The chosen $k$ reduces the velocity bound, and its accuracy as an approximate ratio never enters the proof.



---

**limit/README.md**

<!-- R5 limit/README.md 3673 1a11702a3069d3eb91ec3e813e9ee813e13b26e1e8b9ab858e97fd8819e7de3a -->
# A verified obstruction just above the proved current interval

The two full regions from [the enclosure calculation](../full/README.md) establish a one-return covering on a band of radius $2.2\cdot10^{-7}$ about $J_0=7.8575827403$. How far could the same argument extend? One vertex of the original B region provides two upper bounds. Both concern this specific proof with its prescribed regions and exit faces. Neither rules out chaos or a different choice of regions at the larger currents.

Take $s=1,\ \xi=-1,\ \zeta=1$ in B. This point lies on the closed left exit face, including its corner. Keep the leak reversal fixed at 10.613 mV. Write primes for the first upward return coordinates in the original affine chart.

1. At $J=7.8575829634$ the bound is $c_1'\le 0.000040976473$. This contradicts the stronger sufficient test $c_1'>0.000041$ on this face. Any centered closed current band using that uniform test must have radius strictly below $2.231\cdot10^{-7}$. The successful radius is more than 98.6% of this upper bound.
2. At $J=7.8575829889$ the **left exit face of B meets the interior of B after one return**. This contradicts the necessary exit-face avoidance for the stated B-to-B covering, even allowing a curved separating boundary. A centered closed band using this covering must have radius strictly below $2.486\cdot10^{-7}$. This conclusion says nothing about dynamics outside the chosen covering scheme.

In the second case the verified outward bounds are

| Quantity | Lower bound | Upper bound |
|---|---:|---:|
| $c_1'$ | 0.000031934739 | 0.000031935643 |
| $c_2'$ | −0.003860804095 | −0.003860801901 |
| $c_3'$ | 0.000000033817 | 0.000000033818 |
| Return time (ms) | 18.435223162774 | 18.435224165331 |

The last two spatial coordinates are strictly interior. For all $s'=(c_2'+0.002)/0.0028$ allowed by the computed binary64 interval, exact rational interval evaluation of the two chart polynomials gives

$$
z_B(s')-w_B(s')\ \le\ 0.000031717889\ <\ c_1'\ <\ 0.000032127534\ \le\ z_B(s')+w_B(s').
$$

In particular the obstruction is a strict interior hit. It does not depend on an endpoint equality or on any graphical interpretation. By continuity, nearby points of the face also hit the interior.

## Replay and scope of trust

Run `python3 -I limit.py` here with the same prerequisites as `../full`. Compare with `limit.log`. The script reads only `../full/make.py` and `../full/full.cpp` as source inputs. It regenerates the table in a temporary directory and builds a specialized copy in memory without changing those files.

The script uses `solve` with the same $s,\xi$ midpoints as specified above and zero spatial radii. It sets the third spatial variable to the constant $+1$ and the drive radius to zero. The drive is the rounded ratio $(110414827403+i)/10^{10}$ with $i=2231$ or $2486$, including the exact leak contribution. The script checks the compiled bias and its rounding error against exact rationals. The ordinary `accept` side inequalities are intentionally omitted since they are precisely the hypotheses under test. The signed-step, transversality, first-return and event projection checks inside `solve` still run, as do the floating-point checks. The same analytical and binary64 assumptions as in `../full/README.md` apply.

The final output uses hexadecimal binary64 values passed to Python as exact fractions. The comparison against curved boundaries uses interval Horner evaluation with rational coefficients and all four endpoint products at every multiplication. Displayed integer bounds are rounded outward in units of $10^{-12}$. Source chart attribution is in `../full/README.md` and `NOTICE.txt`.



---

**entropy/pressure.md**

<!-- R5 entropy/pressure.md 6075 1c6d191332ba193595b1b5518bf9d35c16fc9fcf4321131ed5a2641b691ac132 -->
## A stronger bound for the time-one map

For the actual smooth Hodgkin–Huxley flow, assume the transverse first-return and individual enclosure hypotheses of [#280](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/280) for a fixed current in $|J-7.8575827403|\le10^{-8}$, with time in milliseconds. On the compact lift of the invariant return set, the time-one map has topological entropy **strictly greater than 0.040507 nats**. The earlier lower bound was 0.038549. This improvement depends on the same quartic flight calculation. It does not assume a hyperbolic full shift, unique realizations or chaos for typical points.

**Reproduction.** The files `Trace.lean` and `Geometry.lean` from [the note at commit f4d7429](https://github.com/bigdog69-lab/left-to-solve-biology/blob/f4d7429498601454c2150c9ea460d5772d80e1b8/notes/hodgkin-huxley-fold-of-cycles/bigdog69-lab-4.md) are included here under `formal`. Run `python3 -I entropy/pressure.py formal` from the replay root. The script checks both input digests and uses only standard Python integers and fractions. Decimal units in its output are exact. The script checks a consequence of the table and does not integrate the ODE.

**Geometry filter.** Use the 696 body leaves. Join leaf $i$ to $j$ whenever the returned $c_2$ interval from $i$ meets the input interval of $j$ and the returned $c_1$ interval can meet the corresponding horizontal range. To bound $10^{12}c_1$ in $j$ take both endpoints of $\xi$ and the degree-eight Bernstein hull in $s$, first on the entire leaf and then restricted by that $c_2$ intersection. For coefficients $a_k$ after linear reparametrization onto $[0,1]$, the hull uses $b_j=\sum_{k=0}^j a_k\binom jk/\binom 8k$. This follows by inserting $(t+1-t)^{8-k}$ into each monomial. Outward integer rounding and inclusive tests retain every possible transition. Ignore $c_3$, which is unrestricted on input within its common range. Recursively delete leaves with no remaining predecessor or successor. This preserves all bi-infinite orbits and reduces 696 vertices and 6,588 edges to 78 and 643. These are possible transitions only.

**Seven-letter times.** For each word $w$ of length seven (indices 0 through 6), bound the average of the flights at indices 3, 4 and 5. Compute leaves reachable at 3 along the first four letters and leaves from which the last two letters can be read starting at 5. For each admissible leaf at 4 take the largest recorded incoming and outgoing upper times at 3 and 5 from those lists. Add the middle upper time and maximize over the middle leaf, divide by three and round up in units of $10^{-12}$ ms. The resulting $C_w$ bounds that average on every true realization. Every word still has a path. There are 86 distinct costs, each between 15 and 19. This upper-bound calculation uses existence of all words only from the covering proof, never from the filtered graph.

**An exact growth test.** Use six-letter contexts, with the two edges from each context obtained by appending one letter then dropping the oldest. The seven letters before dropping give the edge cost $C_w$. Weight the edge by $e^{-rC_w}$ for $r=0.040507$. Form $M$ by replacing each weight by the Taylor polynomial of degree 13 in $-r C_w$ rounded down to units of $10^{-15}$. The omitted Taylor remainder is positive. A strictly positive test vector $v$ results from 18 matrix steps from the ones vector, rounding down at each step on the same grid. Exact arithmetic shows $\min_i(Mv)_i/v_i\ge1.000001419061$. Thus even at some $r'>r$ the exact exponential weights give row ratios above one, by continuity.

**Counting and separation.** Fix the initial six letters at indices $-3$ through $2$. Append letters and stop at the first cumulative cost at least $H>0$. At each step choose outgoing edges with probabilities proportional to $e^{-r'C_w}v_{\rm next}$. Since the normalizer exceeds $v_{\rm current}$, each stopped word has probability at most $(\max v/\min v)e^{-r'H}$ by telescoping. These words are prefix-free, exhaust all paths, and can be extended periodically and realized by the cyclic covering argument of [#275](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/275). Start each realized trajectory at section index zero. If two words first differ on appended edge $m$ (zero-based), their actual symbols first differ at index $m+3$. For each common step $j=0,\dots,m-1$ its cost bounds the average of flights $j,j+1,j+2$. On summing, these bounds cover flights $0,\dots,m+2$ with weights in $[0,1]$ totaling $m$. The missing weights total exactly 3. Each flight takes less than 19 ms and the common cost is below $H$, so both differing section hits occur by $H+57$.

For completeness, uniform transversality and compactness give $0<b<5$ such that in every time window $[-b,b]$ about a hit the voltage rises with a uniform positive speed bound and gates move by less than a third of the separation of the regions. Sufficiently close trajectories throughout $[0,H+57+b]$ then force a unique partner within $b$ for every positive hit through $H+57$, in both directions. The windows cannot overlap because consecutive hits are more than 15 ms apart. The ordered partners of the first $k$ hits have indices increasing from at least one, so if both $k$th hits are in range, each occurs within $b$ of the other. Their gates must then be closer than the separation, a contradiction at the first differing index. Uniform continuity over one unit of time on the compact lift converts this into separation at integer times with a fixed scale. Letting $H$ grow proves the bound.

The same argument gives exponential growth of the number of distinct closed flow orbits up to a duration cutoff. Repeating each stopped word gives a period less than $H+133$ (cost overshoot less than 19, plus six units of missing weight among the length of the whole word). Each closed orbit supplies at most $(H+133)/15$ distinct section starts, each with at most one stopped prefix by prefix-freeness. Division by this linear factor preserves the lower exponential rate.



---

**formal/hit.md**

<!-- R5 formal/hit.md 4236 67cc75ed7bb3ad6b9cf1cc3aec02cef9ad2cd43b0144e951122962a45e456849 -->
# From section tests to chaos in the Hodgkin–Huxley return map

**Start with `HHHit.from_windows` in `ViaWindows.lean`.** It proves a conditional theorem for the explicit four-dimensional, constant-current vector field at 6.3 °C. The map is defined by the first upward return to 4.5 mV of depolarization. For a checked table, the remaining mathematical inputs are

1. `Evolves J X` in `Segment.lean`. The family of solutions in chart coordinates starts at each point in the two input strips, satisfies the physical ODE through 19 ms and has a jointly continuous extension. The equation is required only on the indicated strip of space and time. Derivatives at the two time endpoints are ordinary, two-sided derivatives.
2. `AllTests J X d` in `ViaWindows.lean`. For every point in every body and face cell, including the full third coordinate, a history of earlier voltage or slope bounds and one set of final event estimates satisfy `Window` in `Slab.lean`.

The theorem constructs the first-return map and clock. It proves continuity, injectivity on a compact invariant set, realization of every bi-infinite binary itinerary, a continuous factor onto the full shift, and topological entropy at least log 2 **per return**. It makes no claim of unique coding, attraction or clinical implications.

## What the arithmetic replay establishes

`HHReplay.tables_ok` in `Replay.lean` proves complete subdivision coverage and all exit, transverse, and timing inequalities on the supplied output intervals by kernel reduction. It uses no axioms. `HHReplay.certificate` specializes the main theorem to these tables and the stated current band. Its hypotheses still include both inputs above. The trace contains only endpoints, so this check alone cannot establish that the true solutions satisfy those bounds. A successful replay does not formally validate the numerical integrator or establish unconditional chaos.

`Wide` (±0.001 about 7.8575827403 µA/cm²) suffices for **initial departure only**. The band argument to the generator labels the conditional theorem in units of 10⁻⁸. It must match the solver run used for the trace. The generator checks the nearest binary64 parse of each diagnostic using rational comparisons and rounds the output endpoints outwards in units of 10⁻¹². It does not audit how a numerical solver produced each diagnostic.

## How to review the proof

- `Model.lean` removes both apparent rate singularities and proves the vector field is C¹. `Segment.lean` uses Grönwall on the two compact trajectory images to prove backward uniqueness. This derives the backward-flight hypothesis needed for injectivity.
- `Hit.lean` proves that a residual at a proposed time s and a slope floor m > 0 put exactly one zero in the search interval, within ε of s when |v(s)| ≤ m ε. Here v = u − 4.5. The error in g(s) − q v(s) is at most K ε whenever |g′ − q v′| ≤ K throughout that interval. The predictor and q are arbitrary, and the zero can fall on either side of s.
- `Rows.lean` verifies the three rational projections against the exact affine chart from Chase Hendrick's hh-dynamics data. It accounts for the nonzero second-coordinate offset. The original chart attribution and Apache-2.0 notice are in `../full/NOTICE.txt`.
- `Slab.lean` excludes earlier upward or grazing contacts and turns the event tests into enclosures of the actual return. `Overlap.lean` handles recentering backwards and overlapping search intervals. `FinalTube.lean` gives `HHHit.from_tube` for interval tests over a physical enclosure. For the companion residual proof, take `U t y := HHLink.near B p (t-a) (HHLink.pack y)`. Then `HHLink.window_near` is exactly the `Covers` premise for [a, a+B.h], and `HHLink.advance` extends the preceding history.
- `ViaWindows.lean` combines the results with the Round 4 covering and entropy proofs. `HHHit.baseline` retains the original specialization.

## Reproduction

Use `check.sh` in this directory as described in the replay guide. It regenerates `Replay.lean`, compiles all 25 modules with warnings treated as errors, runs `leanchecker`, then checks that six corrupted trees fail. The controls include errors in spatial coverage, exit, timing and transverse bounds.



---

**formal/step.md**

<!-- R5 formal/step.md 8091 2a7a6fe162249b593c8c13f874f58e3d1a91c5d4253c58fa8981e91bdbc1f080 -->
# Validating a Hodgkin–Huxley time step in Lean

For an existing solution, a bound on the integrated residual and a local bound on field differences give an enclosure at **every time in the step**. The first-return code can consume this enclosure without assuming that checking the two endpoints excludes other upward crossings.

## The residual test

Let $x'=F(t,x)$ and let $p$ be the proposed path in a finite number of coordinates. Use physical time $t\in[0,h]$. Supply nonnegative bounds on

* the initial mismatch $|x_i(0)-p_i(0)|\le a_i$,
* the integrated defect $\left|p_i(0)+\int_0^t F_i(s,p(s))\,ds-p_i(t)\right|\le D_i$,
* the local differences $|F_i(t,y)-F_i(t,p(t))|\le\sum_j L_{ij}|y_j-p_j(t)|$ when every $|y_j-p_j(t)|<r_j$.

Choose strictly positive radii $r_i$. With $b_i(t)=a_i+D_i+t\sum_j L_{ij}r_j$, the strict test $b_i(h)<r_i$ gives $|x_i(t)-p_i(t)|\le b_i(t)<r_i$.

The proof subtracts the integrated defect from the path error. The corrected error has derivative $F(t,x)-F(t,p)$ by the fundamental theorem of calculus. If any coordinate first exits the tube at time $t$, the scalar mean value theorem on $[0,t]$ bounds the corrected error in every coordinate. Restoring the defect gives the strict bound at $t$, a contradiction. This avoids differentiating an unknown remainder.

## Source guide

* **HHResidual.lean** proves the comparison theorem. Its general form also permits error $\varepsilon_i$ in the derivative of the corrected approximation. Add $t\varepsilon_i$ to the bound above and measure the initial error against that corrected approximation.
* **HHRates.lean** proves that $\psi(z)=z/(e^z-1)$, with $\psi(0)=1$, is 1-Lipschitz on the real line including the removable singularity. The logistic factor has slope at most $1/4$.
* **HHField.lean** uses the order $(u,m,n,h)$ with depolarization in mV. It proves the field difference inequalities by expanding gate and voltage differences. The voltage row uses $120m^3h+36n^4+0.3$ in its first column, with gate magnitudes replaced by maxima over the two points.
* **HHIntegral.lean** proves `HHResidual.Budget.integrated` and `HHField.integrated_HH`. The latter accepts pointwise slopes for all six rates via `Envelope`. For the analytic majorants from HHField, `envelope_of_majorizes` supplies the conversion. Setting $a=\varepsilon=0$ gives the test $D+h L r<r$.
* **HHLink.lean** proves the physical field equals the one used for the return calculation after repacking the state. The section is $u=4.5$. The theorem `HHLink.window` applies the residual argument starting at any $a\ge0$ with $a+h\le19$ ms under `HHHit.Evolves`.
* **HHAdvance.lean** exposes the closed enclosure on the physical interval via `HHLink.window_near`. The theorem `HHLink.advance` extends `HHHit.Chain` given one of four verified tests on the enclosure. Either voltage stays strictly above the section, voltage stays strictly below, voltage decreases strictly, or it rises at a strictly positive minimum speed and starts at or above the section or ends strictly below. The theorem `HHLink.transfer` moves the endpoint bound to a new approximation with a different center.
* **HHStep.lean** proves a separate Taylor approach. Given coefficient errors $r_{ik}$ at zero and a bound $M_i$ on the normalized derivative of order $n+1$ inside the proposed tube, `HHStep.Box.validated` bounds the error by $\sum_{k=0}^n r_{ik}t^k+M_it^{n+1}$. This uses the Lagrange remainder, smoothness through order $n+1$, and the strict radius test `fits`.

The Lean proofs assume an existing trajectory on the required time interval. They leave the numerical defect, local slopes or majorants, and each concrete section test to be supplied. They do not replay the integer polynomial arithmetic, certify complex parameter derivatives, or prove that a particular orbit returns.

## Reproduce

Use `formal/check.sh` as described in the replay guide. Run the Python tests below from the `tests` directory.

## Independent numerical check of the six rate series

```sh
python3 audit_rates.py ../graph/run.py
```

This command executes the supplied Python file. Use the trusted graph verifier distributed with this proof. Only the standard library is needed. The output starts with the SHA-256 of the exact file executed.

The script runs both graphs and records every voltage and polynomial order sent to `rates`. For each distinct pair it compares every returned coefficient with an outward interval computed independently. It also tests the voltages 10 and 25 and both of their nearest neighbors on the $2^{-118}$ grid. Each coefficient must be within $2\cdot 2^{-118}$ of both endpoints. Repeated calls at a fixed voltage and order are represented once because `rates` is deterministic.

The independent implementation uses directed integer interval arithmetic with at least 384 fractional bits. It computes $e^z$ by Horner evaluation of $e^{z/16}$ and four squarings. The omitted tail for $|z/16|\le1/4$ is at most $2/(4^{n+1}(n+1)!)$, checked against the working precision. Near the two removable singularities the precision increases to compensate for division by a small argument.

For the two activation factors let $z=(c-u)/10$ and $I_k(z)=\int_0^1 t^k e^{zt}\,dt$. Integration by parts gives

$$
z I_0=e^z-1,\qquad z I_k=e^z-k I_{k-1}\quad(k>0).
$$

At zero use $I_k(0)=1/(k+1)$. The coefficients of the reciprocal of $\psi(z-\delta/10)$ are $I_k(z)/(k!(-10)^k)$. Interval triangular division then gives the desired activation series. This computation uses a different recurrence from the verifier's summation over powers of $z$. The same interval division handles the logistic denominator.

This is a separate arithmetic audit outside Lean. It checks the coefficient error allowance used at the actual centers. The verifier supplies the centers. The script does not independently select trajectories, check the Cauchy tail bound for varying voltage, or validate the rest of the graph argument.

## Rate and derivative constants

Run `python3 check_cauchy.py` for the exact rational inequalities in the following argument.

For the complex disk of voltage radius 24, each scaled activation argument satisfies $|\Re z|\le 6.4$ and $|\Im z|\le 2.4$ when the real center satisfies $|z_0|\le 4$. Rotate $\int_0^1 e^{tz}\,dt$ by $-\Im z/2$. Its real part after rotation is at least $e^{-6.4}\cos(1.2)>1/1661$, also proving nonvanishing. Rotating $1+e^z$ the same way gives a lower bound of $\cos(1.2)>1/3$. The remaining exponential rates have magnitude at most $4e^{4+24/18}<829$. All six rates thus extend holomorphically with common bound 2000.

Cauchy's coefficient estimate on this disk bounds the error in a derivative truncated after degree $q$ of the original series. For $r=|\delta|/24\le 1/8$, the derivative tail is at most

$$
\frac{2000}{24}r^q\frac{q+1-qr}{(1-r)^2}
\le \frac{2000\cdot24}{21^2}(q+2)r^q .
$$

For the verifier's internal scale $B=2^{208}$, each term in the exponential recurrence has error less than $55/B$. Indeed, after $j$ further recurrences the effect of a single floor is at most $4^j/(j!B)$. The tail beyond order 84 is bounded by $2\cdot 4^{85}/85!<1/B$. The 85 terms and any extra floors for the integral weights contribute at most $(85\cdot56+1)/B$. Even after multiplying by four and rounding, each direct coefficient has error below $2^{15}/B$.

For a reciprocal, work modulo degree $q+1$ with the coefficient sum norm. Write $d,\tilde d$ for the true and computed denominator, and $Q$ for the computed inverse. The verifier checks $\|Q\|_1\le10$. Triangular division floors leave an error per coefficient at most $\tilde d_0/B<56/B$ in $1-\tilde d Q$. For $q\le64$ this gives

$$
\|1-dQ\|_1 \le s=65(56+10\cdot 2^{15})/B <2^{-183}.
$$

The geometric series in the residual yields $\|d^{-1}-Q\|_1\le10s/(1-s)<2^{-179}$. An optional division by ten costs at most $1/B$, and the final shift at most $2^{-118}$. This establishes the budget of two units in the last place. The exact checks address constants in the argument. The graph-by-graph interval audit above separately tests the implementation.



---

**tests/audit.md**

<!-- R5 tests/audit.md 6973 978e7d01959caf54291d462b013904a4ca1e0be6991901fb02292a848a39f902 -->
# Independent checks on the four-subinterval HH verifier

## Finding

An early four-subinterval implementation had a factor of ten error in its center offsets. This would have left gaps in the asserted current interval. The verifier author corrected the offset and reran the calculation. The version reviewed here has offset numerator `100LL*BAND*(2*i+1-parts)` with denominator `10^10*parts`. At band 22 the five endpoint offsets from 7.8575827403, in units of 10⁻⁸, are −22, −11, 0, 11 and 22. The leak contribution is 0.3 × 10.613. The corrected constants passed the exact endpoint checks below. Discard results using the earlier offsets.

I first read the single-subinterval code at time order 16 and band 10. I then reviewed the corrected four-subinterval source and tested that version. I found no further material error in the parts reviewed. This is a source review and a set of independent checks. It leaves the overall proof dependent on the numerical enclosure argument, the implementation and its floating-point environment. No claim of formal verification is implied.

The reviewed SHA-256 digests are

```text
cb558923d013d4a92917967a22039e0dd9d01857f9e1bb3822252d1eeeb1400a  full.cpp
e888d24a4b107e30f2efcbb3ee6e0adfadfb301c0b26796c40df487ebd48fc9a  make.py
a09c20d6deba1641b120ce2a80167f576105919cbe7f6481aa7a28e9f755e2fb  model.h
17e9f9553ae0732ce7eefb6c058ba60a31a7ac3ed93b96b6b5e97f6342620439  full.csv
```

The last digest identifies the verifier author's completed run with 217 accepted cells. These checks do not rerun the full tiling.

## Reproduction

Use Python 3.10 or later and GCC on an IEEE binary64 host. Keep these three scripts together. Set D to the directory containing the reviewed C++ source and generated header. Inspect both before running the probes, which compile and load that code.

```sh
D=../full
python3 -I rates.py "$D/model.h"
python3 -I jets.py "$D/full.cpp"
python3 -I steps.py "$D/full.cpp"
```

* `rates.py` verified all 27,864 rate coefficients in the header. It uses integer intervals with 640 fractional bits. The Taylor sum through degree 223 for |z| ≤ 5 leaves less than one unit of absolute truncation error at this scale. The code inverts the integral of exp(tz) from t = 0 to 1 via its moments and generates the logistic series using its differential equation. Both methods avoid division by exp(z) − 1, including at the removable singularity. The largest ratio of certified error to the allowed |coefficient| × 2⁻⁵² + 10⁻⁹⁵ was below 0.499.
* `jets.py` checked all four compiled drive intervals and all 5,476 ordered products of basis vectors, including the four error symbols. It used exact rationals on 120 deterministic trials each of polynomial product, scaled addition, addition, range, norm and high-order time convolution. Forty generator-row trials included zero rows and matrices with 2,048 columns. All passed.
* `steps.py` independently computed series at eight dyadic initial voltages, including 10 and grid half-steps, using point gates and each selected current subinterval's center and endpoints. It checked the shifted rate series, all 16 retained coefficients for the four states and the four derivatives, and partial absolute tail sums through order 24 for states and 23 for derivatives. All passed. The finite tests cannot validate the infinite remainder by themselves.

## Source review

The rate bound of 2,048 is conservative. For real voltage centers in [−13, 25] and complex radius 1.8 in voltage divided by 16, the imaginary parts in the two quotient rates and the logistic denominator have magnitude at most 2.88. Rotating the integrand by half the final phase shows that the modulus of the integral of exp(tz) is at least cos(1.44) min(1, exp(Re z)). The same rotation gives a lower bound cos(1.44) (1 + exp(Re z)) for the logistic denominator. Here cos(1.44) > 1/8 and Re z ≥ −4.38 for the quotient rates. Thus each quotient rate is below 1,128 using exp(4.38) < 141, the m backward rate is below 108, and all six rate combinations are below 2,048. The same bounds apply on the grid. The checks on the grid index and shift imply the required real-center range. Cauchy's estimate applies separately at both kinds of center. In the grid shift, the ratio from the first omitted term to the next in the majorant is at most (34/19)(0.16/1.8). In the time-series substitution, the geometric ratio is below 0.25/1.8. The factor 4,096 leaves room for both geometric sums in their respective uses.

For the time tails, the high-order convolution counts lower coefficients summing to degree at least 16, both mixed tail products, and the tail-tail product once. Check the candidate tail by induction on finite truncations of the exact solution. To extend through order n + 1 the recurrence only needs the right-hand side through order n. The step size times the bound on right-hand-side orders 15 and above, divided by 16, bounds the state tail of that extension. Strict inclusion closes the induction. Passing to the limit gives absolute convergence on the signed step. The finite right-hand-side norm also bounds the derivative there.

For the spatial jets the product discards terms above degree four and products of error symbols with nonconstant terms. The absolute products in the drop bound cover those terms. A retained ordinary coefficient uses at most 16 products. For the generator update the sum of absolute weights in each nonzero normalized row is at most one. The ratio and four-term dot products have ample allowance at 2 × 10⁻¹⁵ times the absolute coefficients. A zero row charges the whole coefficient. The assumptions are round-to-nearest binary64, no contraction or unsafe reassociation, and the source's exception checks. The exact probes exercise these bounds on concrete compilations.

The internal signed shift is taken once at most, above the section, after more than ten ordinary steps. A negative shift overlaps the preceding verified slab. A positive shift lies in the already checked above-section slab. The terminal predictor is only a trial value, so discarding its error radius is legitimate once the residual is recomputed at the retained polynomial. A positive lower speed and enough room in the signed slab ensure a unique hit there. For a projected gate G one can add any fixed multiple of u − 4.5 to G before bounding its variation between the predictor and the hit. This explains the residual correction. The slab tests before the final hit admit only an initial positive departure, above-section or decreasing motion through the downward crossing, below-section or decreasing motion before possible ascent, then strictly rising motion. The signed end step can recover an earlier hit on that same rising segment.

The review covers local enclosure mechanics and the section chronology. Deriving an invariant set or an entropy bound from the resulting face and interior inequalities is a separate topological argument.



---

**tests/Trial.md**

<!-- R5 tests/Trial.md 1570 47fa49adf8cabfbe8f54d20e95f240cfbffde12f94f7dcd5c8d0c067a519e67a -->
## Numerical guesses for the mixed shooting problem

A cyclic word with a single excursion was initialized from the 26-return search in #275. I preserved the excursion and added or removed near-fixed-point visits to change its length. For each return I recomputed the section hit with binary128 smoothed modified midpoint integration and Richardson extrapolation through order 20. I used a maximum step of 1/8 ms and Newton corrections within the crossing step. I corrected all gate triples at once by solving the cyclic shooting equations with an approximate derivative from double-precision DOP853 and variational equations. A second diagnostic integrated the rounded centers with order 22 and maximum step 1/10 ms.

Files named cycleN_K use N section visits with the excursion at zero-based index K. The triples are ordered m, n, h on the upward section u = 4.5 mV at J = 7.8575827403 and leak reversal 10.613 mV. The JSON arrays use integer units of 10⁻²⁴, while the .wide arrays use 10⁻³⁰. The .opt arrays use 10⁻²⁴ with a local search over nearby lattice points to reduce the projected residual at the next return. Rotating the rows changes where the self-loop is attached. These residuals are diagnostics for the cycle edges alone. The self-loop incurs a separate displacement.

These guesses have no proof status. A certificate must bound the discrepancies of the actual trial data it uses, with its own arithmetic, for every edge including the extra self-loop. It need not trust the numerical solver, its predicted return times or its Jacobians.



### `full/drive.py`

````python
<!-- R5 full/drive.py 1282 fd6ece551f187b225e91534c86766e9f12b4563a01f490c112a42f3fc4628d21 -->
"""Check the four compiled drive constants, including the drive coordinate in the actual jet."""
from fractions import Fraction as F
import subprocess, tempfile
from pathlib import Path
assert __debug__
probe=r'''
#define main proof_main
#include "full.cpp"
#undef main
int main(){
  for (int i=0;i<parts;i++) {
    Solver s{};
    s.y[0].a[0].c[0]=0;
    s.integrate(step,i);
    Jet &v=s.v[0].a[0];
    printf("%a %a %a %a %a\n",bias(i),halfWidth,v.c[0],v.c[4],v.r);
  }
}
'''
with tempfile.TemporaryDirectory() as work:
    exe=Path(work)/'probe'
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-ffp-contract=off',
                    '-fno-fast-math','-x','c++','-','-o',str(exe)],input=probe,text=True,check=True)
    rows=subprocess.check_output([str(exe)],text=True).splitlines()
assert len(rows)==4
J=F('7.8575827403')
leak=F('.3')*F('10.613')
edges=[J+F('1e-8')*k for k in (-22,-11,0,11,22)]
for i,row in enumerate(rows):
    mid,r,m,v,err=(F(float.fromhex(x)) for x in row.split())
    assert mid==m and r==v
    center=(edges[i]+edges[i+1])/2+leak
    width=(edges[i+1]-edges[i])/2
    assert abs(mid-center)<abs(mid)/2**52 and abs(r-width)<F('1e-20')
    assert abs(m-center)+abs(v-width)<err<F('1e-13')
    print('PASS subinterval',i,edges[i],edges[i+1])

````


### `full/make.py`

````python
<!-- R5 full/make.py 6123 e888d24a4b107e30f2efcbb3ee6e0adfadfb301c0b26796c40df487ebd48fc9a -->
#!/usr/bin/env python3
'''Printed output is the sole generated C++ header for this verifier.
Origin, basis and chart polynomials adapted from Chase Hendrick's
horseshoe_Jgo.json, copyright 2026 Chase Hendrick, Apache 2.0.
Integer interval table arithmetic adapted from the audit of PR 275.
'''
from fractions import Fraction as Q
from math import factorial,comb
from itertools import product
import json
assert __debug__
q=json.loads(r'''{"A":[0.08508337679997968,0.37698374722391487,0.43727280151327774 ],
"E":[[-0.03471111563696471,0.017288667914616557,0.9972341638577219],[-0.19172658145319724,0.12514163129176065,0.06653703415285836],[-0.9808343674726676,0.9919882429138841,-0.03311865820246419] ],
"hsets":[{"name":"N_A","c2_range":[-0.0048,0.0008 ],
"r3":1e-06,"z_coeffs_in_s":[5.835445253503095e-06,-1.645657236275609e-05,1.1784435295728329e-05,-3.0212264358436116e-07,8.133111471922402e-08,-4.327616250486811e-10,-1.4293962429941098e-08,-5.377319542431261e-08,4.269050323074407e-08 ],
"w_coeffs_in_s":[2.5e-06 ],
"s":"(c2 - -0.002)/0.0028"},{"name":"N_B","c2_range":[-0.0048,0.0008 ],
"r3":1e-06,"z_coeffs_in_s":[2.341853944412306e-05,-4.337233511389157e-06,1.2736080237999294e-05,-5.070230774168565e-08,-7.473377941296209e-08,3.1221604187533014e-10,1.4296017451670677e-08,5.3773201025085406e-08,-4.269048964468951e-08 ],
"w_coeffs_in_s":[1.0325612255568681e-07,-9.139630431196906e-08,5.601463354360232e-08,-3.580016461401824e-08,2.324104496720695e-08,-1.084526549273834e-10,-4.2884362077108405e-09,-1.6131986306516422e-08,1.280710817589424e-08 ],
"s":"(c2 - -0.002)/0.0028"}]}''',parse_float=Q)
S=1<<512
P=35
def enc(x):
    return (x*S//1,-(-x*S//1))
def add(x,y):
    return x[0]+y[0],x[1]+y[1]
def sub(x,y):
    return x[0]-y[1],x[1]-y[0]
def mul(x,y):
    r=[a*b for a in x for b in y]
    return min(r)//S,-(-max(r)//S)
def scale(x,t):
    m,n=sorted([i*t for i in x])
    return m//1,-(-n//1)
def div(x,y):
    assert y[0]*y[1]>0
    return min(a*S//b for a in x for b in y),-min(-a*S//b for a in x for b in y)
def expo(x,t):
    assert abs(x)<=5 and 2*5**161*S<factorial(161)
    # Horner evaluation with exact fractional coefficients
    z=Q(1)
    for k in range(160,0,-1):z=1+x*z/k
    a,b=enc(z)
    out=[(a-1,b+1)]
    for j in range(1,P+1): out.append(scale(out[-1],t/j))
    return out
def ratio(a,b):
    v=[]
    for j,x in enumerate(a):
        for k,y in enumerate(v):
            x=sub(x,mul(y,b[j-k]))
        v.append(div(x,b[0]))
    return v
def psi(x):
    s=Q(-8,5)
    if x==0:
        return ratio([enc(1)]+[enc(0)]*P,[enc(s**j/factorial(j+1)) for j in range(P+1)])
    b=expo(x,s)
    b[0]=sub(b[0],enc(1))
    return ratio([enc(x),enc(s)]+[enc(0)]*(P-1),b)
def scalar(x):
    a,b=x
    assert a<=b
    v=float(Q(a+b,2*S))
    h=Q(v)*S
    assert max(abs(h-a),abs(b-h))<=abs(h)/2**52+Q(S,10**95)
    return v.hex()
def vector(x):
    if isinstance(x,list): return '{'+','.join(map(vector,x))+'}'
    return scalar(x)
def lamps(v):
    m=psi((25-v)/10)
    n=[scale(a,Q(1,10)) for a in psi((10-v)/10)]
    h=[scale(a,Q(7,100)) for a in expo(-v/20,Q(-16,20))]
    b=expo((30-v)/10,Q(-8,5));b[0]=add(b[0],enc(1))
    hm=ratio([enc(1)]+[enc(0)]*P,b)
    raw=[]
    for a,s in [(m,[scale(v,4) for v in expo(-v/18,Q(-16,18))]),
                (n,[scale(v,Q(1,8)) for v in expo(-v/80,Q(-16,80))]),(h,hm)]:
        raw += [a,[add(x,y) for x,y in zip(a,s,strict=True)]]
    return [list(c) for c in zip(*raw,strict=True)]
print('constexpr double rate[129][36][6]={')
for i in range(129): print(vector(lamps(Q(i,4)-10))+',')
print('};')
print('constexpr double bc[36][36]='+vector([[enc(comb(i,j)) for j in range(i+1)] for i in range(36)])+';')
A,E=q['A'],q['E']
def cross(x,y):
    return [x[j-2]*y[j-1]-x[j-1]*y[j-2] for j in range(3)]
e=list(zip(*E))
inv=[]
for i in range(3):
    c=cross(e[i-2],e[i-1])
    det=sum(a*b for a,b in zip(c,e[i]))
    inv.append([v/det for v in c])
for i in range(3):
    for j in range(3):
        assert sum(inv[i][k]*E[k][j] for k in range(3))==int(i==j)
def convert(x):
    if isinstance(x,list): return list(map(convert,x))
    return enc(x)
for key,values in [('origin[3]',A),('basis[3][3]',E),('proj[3][3]',inv)]:
    print('constexpr double '+key+'='+vector(convert(values))+';')
ch=q['hsets']
for n in 'zw':
    a=[v[n+'_coeffs_in_s'] for v in ch]
    print('constexpr double '+n+'[2][9]='+vector(convert(a))+';')
# Ordinary multivariate convolution, total degree at most four
ids=[(0,0,0,0),(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)]
for k in range(2,5):
    ids += [v for v in product(range(k+1),repeat=4) if sum(v)==k]
assert len(ids)==70
print('inline void addproduct(double * __restrict__ x,const double *a,const double *b){')
for k,r in enumerate(ids):
    terms=[]
    for i,v in enumerate(ids):
        p=tuple(a-b for a,b in zip(r,v))
        if min(p)>=0:
            terms.append(f'a[{i}]*b[{ids.index(p)}]')
    assert len(terms)<=16
    print('x[%s]+='%k+'+'.join(terms)+';')
print('}')

# Check the chart geometry by writing (1+y)^8 p((y-1)/(y+1)) in ascending powers.
# A strict coefficient sign proves the inequality on [-1,1], endpoints included.
def pos(p):
    out=[Q(0)]*9
    for j,a in enumerate(p):
        for i in range(j+1):
            for k in range(9-j):
                out[i+k]+=a*(-1)**(j-i)*comb(j,i)*comb(8-j,k)
    assert min(out)>0
def combine(p,q,sign,offset=0):
    v=[Q(0)]*9
    v[0]=offset
    for i,c in enumerate(p): v[i]+=c
    for i,c in enumerate(q): v[i]+=sign*c
    return v
L,R=[],[]
for j,v in enumerate(ch):
    assert v['name']==('N_A','N_B')[j]
    assert v['r3']==Q('1e-6') and v['c2_range']==[Q('-.0048'),Q('.0008')]
    z,w=v['z_coeffs_in_s'],v['w_coeffs_in_s']
    pos(w)
    L.append(combine(z,w,-1))
    R.append(combine(z,w,1))
pos(combine(L[1],R[0],-1,Q('-3e-6')))
pos(combine(L[0],[],0,Q('3.2e-6')))
pos(combine([],R[1],-1,Q('4.1e-5')))
box=[(Q('-3.2e-6'),Q('4.1e-5')),(Q('-.0048'),Q('.0008')),(Q('-1e-6'),Q('1e-6'))]
for a,t in zip(A,E,strict=True):
    assert a+sum(min(b*l,b*r) for b,(l,r) in zip(t,box,strict=True))>0
    assert a+sum(max(b*l,b*r) for b,(l,r) in zip(t,box,strict=True))<1

````


### `full/probes.py`

````python
<!-- R5 full/probes.py 5099 54bf09c52f71660499c676f670ba334b35c2342f60bbe2cd1c61c0a7521d4970 -->
#!/usr/bin/env python3
"""Check each logged tiling by exact arithmetic, then probe its interval claims numerically."""
import csv, json, itertools, subprocess, sys
from pathlib import Path
from decimal import Decimal as D, getcontext
from collections import defaultdict
getcontext().prec=4096
assert __debug__
raw=Path('make.py').read_text().split("q=json.loads(r'''")[1].split("'''")[0]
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
        assert a*(b if not f else 1)==D(1)/((8<<s)*(1 if f else 4<<s)*(2**depth))
        # %.17g round-trips each binary64. Store the exact binary value, not its printed approximation.
        bounds=list(map(lambda v:D.from_float(float(v)),line[9:]))
        lo,hi=bounds[::2],bounds[1::2]
        assert len(lo)==len(hi)==4 and all(x<=y for x,y in zip(lo,hi))
        assert D('-.0048')<lo[1] and hi[1]<D('.0008')
        assert D('-1e-6')<lo[2] and hi[2]<D('1e-6')
        assert 15+2*s<lo[3] and hi[3]<17+2*s
        if f:
            if f*(-1 if s else 1)==1:assert lo[0]>D('4.1e-5')
            else:assert hi[0]<D('-3.2e-6')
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
        for corner in itertools.product((eta-a,eta+a),sorted({xi-b,xi+b}),[-1,1],[-22,-11,0,11,22]):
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
    for s in (0,1):
        for f in (-1,0,1):
            chosen=[(lo,hi) for i,g,_,_,_,_,lo,hi in rows if i==s and f==g]
            print('range',s,f,' '.join(str((float(min(a[k] for a,b in chosen)),float(max(b[k] for a,b in chosen)))) for k in range(4)))
    check_tiling(rows)
    print('Exact checks passed',len(rows),'accepted leaves',flush=True)
    if "--tiling" not in sys.argv[2:]:
        test(rows)

````


### `full/full.cpp`

````cpp
<!-- R5 full/full.cpp 13628 cb558923d013d4a92917967a22039e0dd9d01857f9e1bb3822252d1eeeb1400a -->
// Space-clamped HH. Taylor transport with forward generators and rate majorants.
// Build with GCC C++17, -O3 -march=native -ffp-contract=off -fno-fast-math.
#include <algorithm>
#include <array>
#include <cfenv>
#include <cfloat>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include "model.h"
#ifdef __FAST_MATH__
#error unsupported
#endif
using namespace std;
static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53 && FLT_EVAL_METHOD==0);
struct Reject { const char *why; };
inline void check(bool b,const char *s){ if(!b) throw Reject{s}; }
inline double pad(double x){return x*1.0000000001+1.e-80;}
constexpr int bad=FE_INVALID|FE_OVERFLOW|FE_DIVBYZERO|FE_UNDERFLOW;
struct Interval { double l,h; };
constexpr int M=70,L=M+4;
constexpr int off[]={0,1,5,15,35,M};
struct Jet {
  double c[L]={},r=0;
  Jet()=default;
  explicit Jet(double a){c[0]=a;r=abs(a)*4e-16+1e-80;}
  double sum(int i,int j=L)const{
    double s=0;for(;i<j;++i)s+=abs(c[i]);return s;
  }
  double norm()const{return pad(r+sum(0));}
  Interval range()const{
    double q=pad(r+sum(1)+2e-16*abs(c[0]));
    return {c[0]-q,c[0]+q};
  }
  // Add a scalar multiple. The scalar can itself carry relative error 1e-15
  // and absolute error 1e-83 (rounded rational inputs and rate coefficients).
  void axpy(double a,const Jet &u){
    double m=0,b=0;
    for(int i=0;i<L;i++){
      b+=abs(u.c[i]);c[i]+=a*u.c[i];m+=abs(c[i]);
    }
    r=pad(r+abs(a)*u.r+2e-16*m+(2e-15*abs(a)+1e-83)*(b+u.r));
  }
  void plus(const Jet &u){
    double m=0;
    for(int i=0;i<L;i++){c[i]+=u.c[i];m+=abs(c[i]);}
    r=pad(r+u.r+2e-16*m);
  }
  void product(const Jet &a,const Jet &b){
    addproduct(c,a.c,b.c);
    for(int i=M;i<L;++i)c[i]+=a.c[0]*b.c[i]+b.c[0]*a.c[i];
    double aa=a.sum(M),bb=b.sum(M),drop=0;
    for(int i=1;i<=4;i++){
      double g=a.sum(off[i],off[i+1]);
      aa+=g;bb+=b.sum(off[5-i],off[6-i]);drop+=g*bb;
    }
    drop+=a.sum(M)*bb;
    const double ax=abs(a.c[0]),bx=abs(b.c[0]);
    const double e=(ax+aa)*b.r+a.r*(bx+bb+b.r);
    r=pad(r+drop+e+2e-16*(ax*bx+abs(c[0]))+4e-15*(ax*bb+bx*aa+aa*bb)+2e-16*sum(1));
  }
};
Jet operator+(Jet a,const Jet& b){a.plus(b);return a;}
Jet operator*(const Jet&a,const Jet&b){Jet t;t.product(a,b);return t;}
Jet operator*(const Jet&a,double b){Jet t;t.axpy(b,a);return t;}
using X=array<Jet,4>;

// Exact linear uncertainty would propagate as G' = L G. Keep all past columns,
// adding new independent generators for all truncation and rounding errors.
struct Noise {
  double col[4][2048],R[4]={};
  int n=0;
  double row(const Jet &a,double *out) const {
    double fac[4],s=0;
    for(int i=0;i<4;i++) {
      fac[i]=R[i]==0?0:a.c[M+i]/R[i];
      s+=R[i]==0?abs(a.c[M+i]):2e-15*abs(a.c[M+i]);
    }
    for(int k=0;k<n;k++){
      out[k]=fac[0]*col[0][k]+fac[1]*col[1][k]+fac[2]*col[2][k]+fac[3]*col[3][k];
    }
    return pad(a.r+s);
  }
  Jet enclose(Jet a) const {
    double t[2048];
    double s=row(a,t);
    for(int k=0;k<n;k++)s+=abs(t[k]);
    a.r=pad(s);
    for(int j=M;j<L;j++)a.c[j]=0;
    return a;
  }
  void push(X &x){
    check(n+4<=2048,"generators");
    double z[4][2048];
    for(int i=0;i<4;i++){
      double r=row(x[i],z[i]);
      for(int k=0;k<4;k++)z[i][n+k]=(i==k?r:0.);
    }
    n+=4;
    for(int i=0;i<4;i++){
      double s=0;for(int j=0;j<n;j++)s+=abs(z[i][j]);
      memcpy(col[i],z[i],n*sizeof(double));
      R[i]=pad(s);
      check(R[i]<10,"growth");
      for(int k=0;k<4;k++)x[i].c[M+k]=(i==k?R[i]:0.);
      x[i].r=0;
    }
  }
};
#ifndef P
#define P 16
#endif
#ifndef BAND
#define BAND 22
#endif
constexpr int parts=4;
constexpr double halfWidth=double(BAND)/(parts*100000000.);
constexpr double bias(int i){
  // Exact integer numerator and denominator. The compiler rounds their ratio once.
  return double(110414827403LL*parts+100LL*BAND*(2*i+1-parts))/(10000000000LL*parts);
}
constexpr int H=17;
static_assert(P>=12 && P+H<=35 && P<=19 && BAND>=1);
constexpr int PX=P-1;
struct Time {
  Jet a[P];
  double mag[P],tail;
  void set(){for(int k=0;k<P;k++)mag[k]=a[k].norm();}
  Jet end()const{
    Jet v;for(int k=PX;k>=0;k--)v.plus(a[k]);
    v.r=pad(v.r+tail);return v;
  }
  Jet at(const Jet&t)const{
    Jet v;
    for(int i=PX;i>=0;i--)v=a[i]+v*t;
    v.r=pad(v.r+tail);return v;
  }
  double last(int k) const {
    double q=tail;
    for(;k<P;k++)q+=mag[k];
    return pad(q);
  }
  double minimum() const {
    return a[0].c[0]-pad(a[0].sum(1)+a[0].r+last(1)+2e-16*abs(a[0].c[0]));
  }
  double maximum() const {
    return a[0].c[0]+pad(a[0].sum(1)+a[0].r+last(1)+2e-16*abs(a[0].c[0]));
  }
  void convolve(const Time &x,const Time &y,int k,int lo=0,int hi=0){
    for(int i=lo;i<=k-hi;i++)a[k].product(x.a[i],y.a[k-i]);
  }
  double high(const Time &y)const{
    double left=tail,s=0;
    for(int i=0;i<P;i++){
      s+=left*y.mag[i];left+=mag[PX-i];
    }
    return pad(s+left*y.tail);
  }
};
struct Solver {
  Time y[4],v[4],p[P],r[6],m2,m3,m3h,n2,n4,sod,pot;
  Jet table[P][6];
  double sm[P][6];
  void prepare(){
    double u=y[0].a[0].c[0];
    check(abs(u)<25,"voltage");
    int b=lround(u*4)+40; check(b>=0&&b<=128,"table");
    Jet d=(y[0].a[0]+Jet(10.-b*.25))*.0625;
    const double g=d.norm();
    check(g<.16,"shift");
    Jet term[H+1];
    term[0]=Jet(1.);
    for(int i=1;i<=H;i++)term[i]=d*term[i-1];
    double rem=4096;
    for(int i=0;i<=H;i++)rem*=g/1.8;
    for(int j=0;j<P;j++)for(int l=0;l<6;l++){
      auto &a=table[j][l];
      for(int i=0;i<=H;i++)a.axpy(bc[j+i][j]*rate[b][j+i][l],term[i]);
      a.r=pad(a.r+rem*bc[j+H+1][j]);
      sm[j][l]=a.norm();
    }
  }
  void integrate(double dt,int band){
    prepare();
    for(int k=0;k<P;k++){
      if(k) {
        p[1].a[k]=y[0].a[k]*.0625;
        for(int j=2;j<=k;j++)p[j].convolve(p[1],p[j-1],k,1,j-1);
      }
      for(int l=0;l<6;l++){
        if(k==0)r[l].a[0]=table[0][l];
        for(int j=1;j<=k;j++)r[l].a[k].product(table[j][l],p[j].a[k]);
      }
      m2.convolve(y[1],y[1],k);m3.convolve(m2,y[1],k);m3h.convolve(m3,y[3],k);
      n2.convolve(y[2],y[2],k);n4.convolve(n2,n2,k);
      sod.a[k]=y[0].a[k];pot.a[k]=y[0].a[k];
      if(!k){
        sod.a[0].plus(Jet(-115));pot.a[0].plus(Jet(12));
        v[0].a[0]=Jet(bias(band));
        v[0].a[0].c[4]=halfWidth;
        v[0].a[0].r+=1.e-19;
      }
      Jet a,b;
      for(int i=0;i<=k;i++){a.product(sod.a[i],m3h.a[k-i]);b.product(pot.a[i],n4.a[k-i]);}
      v[0].a[k].axpy(-120,a);v[0].a[k].axpy(-36,b);v[0].a[k].axpy(-.3,y[0].a[k]);
      for(int j=0;j<3;j++){
        Jet w;
        for(int i=0;i<=k;i++)w.product(y[j+1].a[i],r[2*j+1].a[k-i]);
        v[j+1].a[k]=r[2*j].a[k];v[j+1].a[k].axpy(-1,w);
      }
      if(k<PX)for(int i=0;i<4;i++)y[i].a[k+1]=v[i].a[k]*(dt/(k+1));
    }
    for(auto &a:y)a.set();
    for(auto &a:v)a.set();
    for(auto &a:p)a.set();
    for(auto &a:r)a.set();
    m2.set();m3.set();m3h.set();n2.set();n4.set();sod.set();pot.set();
    validate(dt);
  }
  void validate(double dt){
    for(auto &a:y)a.tail=1e-22;
    for(int n=0;n<30;n++){
      p[1].tail=pad(y[0].tail/16);
      double d=p[1].last(1);
      check(d<.25,"rate majorant");
      double w=4096;
      for(int j=0;j<P;j++)w*=d/1.8;
      for(int j=2;j<P;j++)p[j].tail=p[1].high(p[j-1]);
      for(int t=0;t<6;t++){
        double b=w;
        for(int j=1;j<P;j++)b+=sm[j][t]*p[j].tail;
        r[t].tail=pad(b);
      }
      m2.tail=y[1].high(y[1]);m3.tail=m2.high(y[1]);m3h.tail=m3.high(y[3]);
      n2.tail=y[2].high(y[2]);n4.tail=n2.high(n2);
      sod.tail=pot.tail=y[0].tail;
      v[0].tail=pad(120*m3h.high(sod)+36*n4.high(pot)+.3*y[0].tail);
      for(int i=0;i<3;i++)v[i+1].tail=pad(r[2*i].tail+y[i+1].high(r[2*i+1]));
      double next[4];bool ok=true;
      for(int i=0;i<4;i++){
        next[i]=pad(dt*v[i].last(PX)/P);
        if(!(next[i]<y[i].tail))ok=false;
      }
      if(ok)return;
      for(int i=0;i<4;i++)y[i].tail=max(y[i].tail,next[i]*1.25);
    }
    throw Reject{"growth in time"};
  }
};
struct Patch {
 int s,f;
 double a,b,da,db;
 X begin() const {
   X out;
   Jet t(a),x(b),e;
   t.c[1]=da;x.c[2]=db;e.c[3]=1;
   auto horner=[&](const double *q){
     Jet fir;
     for(int i=8;i>=0;i--)fir=Jet(q[i])+t*fir;
     return fir;
   };
   Jet c1=horner(z[s])+x*horner(w[s]);
   Jet c2=t*.0028+Jet(-.002),c3=e*1.e-6;
   out[0].c[0]=4.5;
   for(int i=0;i<3;i++){
     out[i+1]=Jet(origin[i]);
     out[i+1].axpy(basis[i][0],c1);out[i+1].axpy(basis[i][1],c2);out[i+1].axpy(basis[i][2],c3);
   }
   return out;
 }
};
using Record=array<Interval,4>;
Record hit(Solver &s,const Noise &n,Jet t,double dt){
   double speed=s.v[0].minimum();
   check(speed>0,"return slope");
   Jet q;
   for(int l=0;l<8;l++){
     Jet residual=s.y[0].at(q)+Jet(-4.5);
     q.axpy(-1/(s.v[0].a[0].c[0]*dt),residual);
     q.r=0;
     check(q.norm()<1.5,"guess");
   }
   check(q.norm()<1.,"predictor");
   Jet residual=s.y[0].at(q)+Jet(-4.5);
   double e=pad(n.enclose(residual).norm()/speed);
   check(pad(q.norm()+e/dt)<1,"hit enclosure");
   Record out;
   Jet time=t+q*dt; time.r=pad(time.r+e);
   out[3]=n.enclose(time).range();
   Jet g[3];for(int j=0;j<3;j++)g[j]=s.y[j+1].at(q)+Jet(-origin[j]);
   for(int i=0;i<3;i++){
      Jet a,vel;
      for(int j=0;j<3;j++){
        a.axpy(proj[i][j],g[j]);
        Jet r=s.v[j+1].a[0];
        r.r=pad(r.r+s.v[j+1].last(1));
        vel.axpy(proj[i][j],r);
      }
      Jet b=s.v[0].a[0];
      b.r=pad(b.r+s.v[0].last(1));
      double c=-vel.c[0]/b.c[0];
      a.axpy(c,residual);vel.axpy(c,b);
      a.r=pad(a.r+e*vel.norm());
      out[i]=n.enclose(a).range();
   }
   return out;
}
constexpr double step=.125;
Record solve(Patch p,int &steps,int band){
   X y=p.begin();
   Noise n; n.push(y);
   bool down=false,up=false;
   Jet time; int shifts=0;
   for(int t=0;t<300;t++){
      Solver s{};
      steps++;
      for(int i=0;i<4;i++)s.y[i].a[0]=y[i];
      s.integrate(step,band);
      for(int i=0;i<4;i++)y[i]=s.y[i].end();
      auto &a=s.y[0],&b=s.v[0];
      if(!down && shifts < 1 && b.a[0].c[0]< -3.5 && a.minimum() > 4.5 && t>10){
         Jet q;
         for(int l=0;l<7;l++){
           Jet r=a.at(q);r.c[0]=0;
           q.axpy(-1/(step*b.a[0].c[0]),r);
           for(int i=M;i<L;i++)q.c[i]=0;
           q.r=0;
           const double norm=q.norm();
           if(norm>.7){q=q*(.7/norm);q.r=0;}
         }
         check(q.norm()<.8,"internal time");
         for(int i=0;i<4;i++)y[i]=s.y[i].at(q);
         time.plus(q*step);
         shifts++;
         n.push(y);
         continue;
      }
      if(!t)check(b.minimum()>0&&y[0].range().l>4.5,"initial");
      else if(!down){
         check(a.minimum()>4.5||b.maximum()<0||(a.a[0].range().l>4.5&&b.minimum()>0),"down-crossing");
         if(y[0].range().h<4.5)down=true;
      }else{
         if(a.maximum()>=4.5&&b.maximum()>=0)up=true;
         if(up){
            check(b.minimum()>0,"up-crossing");
            if(abs(a.a[0].c[0]-4.5)<.56*step*b.a[0].c[0])return hit(s,n,time,step);
            check(a.a[0].c[0]<4.5,"passed section");
         }
      }
      time.plus(Jet(step));
      n.push(y);
   }
   throw Reject{"no hit"};
}
void accept(Record r,Patch p){
   for(auto x:r)check(isfinite(x.l)&&isfinite(x.h)&&x.l<=x.h,"nonfinite");
   check(r[3].l>15+2*p.s&&r[3].h<17+2*p.s,"time");
   check(r[1].l>-.0047999999&&r[1].h<.0007999999,"stable");
   check(r[2].l>-.999999e-6&&r[2].h<.999999e-6,"thin");
   if(p.f*(1-2*p.s)==-1)check(r[0].h< -3.20001e-6,"left");
   if(p.f*(1-2*p.s)==1)check(r[0].l>4.100001e-5,"right");
}
void trace(Record r,Patch p,int d,FILE *f){
 fprintf(f,"%d,%d,%d,%.17g,%.17g,0,%.17g,%.17g,1",p.s,p.f,d,p.a,p.b,p.da,p.db);
 for(auto v:r)fprintf(f,",%.17g,%.17g",v.l,v.h);
 fputc('\n',f);
}
struct Totals{
 int steps=0,leaves=0,fails=0,attempts=0;
 void test(Patch p,int depth){
   attempts++;
   try{
      check(fegetround()==FE_TONEAREST && !feclearexcept(FE_ALL_EXCEPT),"fenv");
      Record r;
      for(int band=0;band<parts;band++){
         const auto v=solve(p,steps,band);
         accept(v,p);
         for(int j=0;j<4;j++){
            if(!band) r[j]=v[j];
            else { r[j].l=min(r[j].l,v[j].l);r[j].h=max(r[j].h,v[j].h); }
         }
      }
      accept(r,p);
      check(!fetestexcept(bad),"float flags");
      leaves++;
      trace(r,p,depth,stdout);
      return;
   }catch(Reject a){
      if(depth>=8||!strcmp(a.why,"float flags")){
        fprintf(stderr,"FAILED %d %d %g %g %g %g %s\n",p.s,p.f,p.a,p.b,p.da,p.db,a.why);
        fails++;
        return;
      }
      bool cut=p.da*2>=p.db;
      double &center=cut?p.a:p.b, &rad=cut?p.da:p.db;
      rad*=.5;center-=rad;test(p,depth+1);center+=rad*2;test(p,depth+1);
   }
 }
};
int main(int argc,char**argv)try{
   check(fegetround()==FE_TONEAREST,"rounding");
   volatile double u=numeric_limits<double>::min();
   check(u*.5>0&&u*.5+u*.5==u,"gradual underflow");
   check(argc==1,"unexpected arguments");
   Totals t;
   int k=0;
   for(int s=0;s<2;s++)for(int f=-1;f<=1;f++){
      int na=8<<s, nb=f?1:na/2;
      for(int i=0;i<na;i++){
       for(int j=0;j<nb;j++){
         Patch p{s,f,(2*i+1.)/na-1,f?double(f):(2*j+1.)/nb-1,1./na,f?0.:1./nb};
         t.test(p,0);
         k++;
         check(!t.fails,"incomplete");
       }
       fflush(stdout);
      }
      fprintf(stderr,"side %d face %d total leaves %d attempts %d steps %d\n",s,f,t.leaves,t.attempts,t.steps);
   }
   check(k==208&&2*t.leaves==t.attempts+k&&!t.fails,"coverage");
   fprintf(stderr,"PASS |J-7.8575827403| <= %d/100000000\n",BAND);
  return 0;
}catch(Reject a){fprintf(stderr,"FAIL %s\n",a.why);return 1;}

````


### `full/shoot.cpp`

````cpp
<!-- R5 full/shoot.cpp 2364 bfb8e2edb1b15bb9321b1b3645571db10c4a0670a8530a5610a5d4e745fb98ad -->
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

````


### `full/replay.sh`

````bash
<!-- R5 full/replay.sh 619 a17e7b85c3b7a16c5c15026c356364ce1aaf82877f53c41e3f18a221fa049ae5 -->
#!/bin/sh
# Run from this directory. The archive files are read-only inputs to comparison.
set -eu
dest=$(mktemp -d)
trap 'rm -rf "$dest"' EXIT
cp make.py full.cpp drive.py shoot.cpp probes.py "$dest/"
(
  cd "$dest"
  python3 -I make.py > model.h
  python3 -I drive.py
  build() {
    g++ -std=c++17 -O3 -march=native -ffp-contract=off -fno-fast-math "$1.cpp" -o "$1"
  }
  build full
  ./full > full.csv 2> full.log || { cat full.log >&2; exit 1; }
  cat full.log
  build shoot
  python3 -I probes.py full.csv
)
cmp "$dest/full.csv" full.csv
cmp "$dest/full.log" full.log
echo "Exact replay of full.csv and full.log"

````


### `full/NOTICE.txt`

````text
<!-- R5 full/NOTICE.txt 11657 e557ebae80939420484e19f5aaeba7860b3a1d2a280c08d084f6d4be5dae5870 -->
The chart constants in make.py are adapted from horseshoe_Jgo.json, with a subset of data embedded and converted to binary64 intervals. The following license applies to this adapted material.

Hopf Bifurcations and Bistability in the Hodgkin-Huxley Equations at the 1952 Parameters:
programs and data.
Copyright 2026 Chase Hendrick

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

````


### `limit/limit.py`

````python
<!-- R5 limit/limit.py 3120 b9b26b67c8725796ec075c6b47fdb0f85115929d80ef1d17432a347fc090cfcb -->
"""Two single-point checks just outside the proved current band. Run from this directory."""
from fractions import Fraction as Q
from pathlib import Path
import json, subprocess, tempfile, sys
assert __debug__
root=Path(__file__).resolve().parent.parent/'full'
src=(root/'full.cpp').read_text()
def replace(old,new):
    global src
    assert src.count(old)==1
    src=src.replace(old,new)
# One initial vertex at zeta=+1. No current uncertainty.
replace('e.c[3]=1','e.c[0]=1')
replace('double(BAND)/(parts*100000000.)','0.')
replace('double(110414827403LL*parts+100LL*BAND*(2*i+1-parts))/(10000000000LL*parts)',
        'double(110414827403LL+i)/10000000000LL')
replace('int main(int argc,char**argv)','int replay_main(int argc,char**argv)')
src+=r"""
int main() {
   if(fegetround()!=FE_TONEAREST) return 2;
   volatile double u=numeric_limits<double>::min();
   if(!(u*.5>0&&u*.5+u*.5==u)) return 2;
   for(int offset:{2231,2486}){
      if(feclearexcept(FE_ALL_EXCEPT)) return 2;
      int steps=0;
      Patch p{1,-1,1,-1,0,0};
      const auto y=solve(p,steps,offset);
      if(fetestexcept(bad))return 3;
      printf("%d %a %a",offset,bias(offset),halfWidth);
      for(auto b:y)printf(" %a %a",b.l,b.h);
      puts("");
   }
}
"""
with tempfile.TemporaryDirectory() as tmp:
    exe=Path(tmp)/'vertex'
    with (Path(tmp)/'model.h').open('wb') as header:
        subprocess.run([sys.executable,'-I',str(root/'make.py')],stdout=header,check=True)
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-ffp-contract=off',
                    '-fno-fast-math','-I',tmp,'-x','c++','-','-o',str(exe)],input=src,text=True,check=True,cwd=tmp)
    out=subprocess.check_output([str(exe)],text=True).splitlines()
chart=json.loads((root/'make.py').read_text().split("q=json.loads(r'''")[1].split("'''")[0],parse_float=Q)
B=chart['hsets'][1]
def evaluate(p,l,h):
    a=b=Q(0)
    for v in reversed(p):
        vals=[v+x*y for x in (a,b) for y in (l,h)]
        a,b=min(vals),max(vals)
    return a,b
def outward(lo,hi):
    return (lo*10**12//1,-(-hi*10**12//1))
for expected,line in zip((2231,2486),out,strict=True):
    offset,*fields=line.split()
    assert int(offset)==expected
    J=Q('7.8575827403')+Q(expected,10**10)
    drive=J+Q('0.3')*Q('10.613')
    bias,w,x,X,y,Y,z,Z,t,T=[Q(float.fromhex(v)) for v in fields]
    assert abs(drive-bias)<=abs(bias)/2**52 and w==0
    assert x<=X<Q('4.1e-5') and Q('-1e-6')<z<=Z<Q('1e-6') and 17<t<=T<19
    l,h=[(c+Q('.002'))/Q('.0028') for c in (y,Y)]
    assert -1<l<=h<1
    a,b=evaluate(B['z_coeffs_in_s'],l,h)
    width,_=evaluate(B['w_coeffs_in_s'],l,h)
    assert width>0
    print('J =',J,'output intervals in multiples of 1e-12')
    for name,lo,hi in [('c1',x,X),('c2',y,Y),('c3',z,Z),('T',t,T)]:
        print(name,*outward(lo,hi))
    if expected==2231:
        print('PASS uniform right separator fails')
    else:
        assert b-width<x and X<a+width
        print('upper bound on left edge',outward(0,b-width)[1])
        print('lower bound on right edge',outward(a+width,0)[0])
        print('PASS left face of B maps a point into the interior of B')

````


### `limit/NOTICE.txt`

````text
<!-- R5 limit/NOTICE.txt 11588 363e59ec6253e0cc1b8aa07a1fe1d5f894fd92a8eb21203236ce5573bb959672 -->
This check reads the adapted chart constants from ../full/make.py. The following license applies to that adapted material.

Hopf Bifurcations and Bistability in the Hodgkin-Huxley Equations at the 1952 Parameters:
programs and data.
Copyright 2026 Chase Hendrick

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

````


### `entropy/extended.py`

````python
<!-- R5 entropy/extended.py 4973 fa99fa23741e699ee5c28d1a9bef4b8f8e65570efd6720c6fdc713a9fadab0c3 -->
"""Reconstruct pressure bound independently from full.csv and make.py.
Usage: python3 -I extended.py <directory with full.csv> <directory with make.py>.
Uses the exact chart and integer polar forms in place of the translated-power formula.
No Lean, C++ or code from the supplied model is executed. Requires the wider-band
first-return enclosures and the dynamical hypotheses in the article.
"""
from pathlib import Path
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
import sys,json,csv,math
assert __debug__ and len(sys.argv)==3
csvfile=Path(sys.argv[1])/'full.csv'
chartfile=Path(sys.argv[2])/'make.py'
assert sha256(csvfile.read_bytes()).hexdigest()=='17e9f9553ae0732ce7eefb6c058ba60a31a7ac3ed93b96b6b5e97f6342620439'
assert sha256(chartfile.read_bytes()).hexdigest()=='e888d24a4b107e30f2efcbb3ee6e0adfadfb301c0b26796c40df487ebd48fc9a'
raw=chartfile.read_text().split("q=json.loads(r'''",1)[1].split("'''",1)[0]
chart=json.loads(raw,parse_float=F)['hsets']
grid=8192
U=10**12
D=math.lcm(grid,2800000000)
def toint(f):
    assert int(f)==f
    return int(f)
def poly(i,x):
    u=chart[i]['z_coeffs_in_s']
    w=chart[i]['w_coeffs_in_s']
    padded=w+[0]*(9-len(w))
    return tuple(toint((z*grid+t*x)*10**27)*D**(8-k)*(280//math.comb(8,k)) for k,(z,t) in enumerate(zip(u,padded,strict=True)))
@cache
def hull(i,x0,x1,a,b):
    # A Bernstein ordinate for degree 8 is the polar form of a polynomial
    # at eight arguments, each an endpoint. For monomial k, use elementary
    # symmetric polynomial k divided by C(8,k), computed from its generating function.
    scale=grid*10**15*D**8*280
    values=[]
    for j in range(9):
        e=[1]
        for point in [a]*j+[b]*(8-j):
            e=[m+n*point for m,n in zip(e+[0],[0]+e,strict=True)]
        for x in (x0,x1):
            values.append(sum(u*v for u,v in zip(e,polys[i,x],strict=True)))
    lb=min(values)//scale
    ub=(max(values)+scale-1)//scale
    return lb,ub
polys={}
vertices=[]
out=[]
labels=[]
times=[]
def recover(s):
    # Each 17-digit decimal denotes the binary64 value that generated it.
    f=float(s)
    q=F(f)
    t=F(s)
    assert all(abs(t-q)<abs(t-F(math.nextafter(f,end))) for end in (-math.inf,math.inf))
    return q
for row in csv.reader(csvfile.open()):
    i=int(row[0])
    if int(row[1]): continue
    s,x,z,ds,dx,dz,*vals=map(recover,row[3:])
    assert z==0 and dz==1 and len(vals)==8
    p,q=toint((x-dx)*grid),toint((x+dx)*grid)
    for a in (p,q):
        polys[i,a]=poly(i,a)
    vertices.append((i,p,q,toint((s-ds)*D),toint((s+ds)*D)))
    a,b,c,d,e,f,g,h=[(math.ceil if k%2 else math.floor)(t*U) for k,t in enumerate(vals)]
    out.append((a,b,(c+2000000000)*(D//2800000000),(d+2000000000)*(D//2800000000)))
    labels.append(i)
    times.append(h)
assert len(vertices)==167
links=[]
for src,(l,h,u,v) in enumerate(out):
    for dst,(i,p,q,a,b) in enumerate(vertices):
        c,d=max(u,a),min(v,b)
        if c>d:continue
        l2,h2=hull(i,p,q,a,b)
        if h2<l or l2>h: continue
        l3,h3=hull(i,p,q,c,d)
        if not (h3<l or l3>h): links.append((src,dst))
print('edges',len(links))
# Remove sources/sinks by repeated full paths of increasing length.
def trim(side):
    cur=set(range(len(vertices)))
    for k in range(len(vertices)):
        new={edge[side] for edge in links if edge[1-side] in cur}
        if cur==new:break
        cur=new
    return cur
alive=trim(0)&trim(1)
edges=[(i,j) for i,j in links if i in alive and j in alive]
print('vertices and edges after trimming',len(alive),len(edges))
# For each prefix store greatest three-flight sum per endpoint. The fourth
# letter marks the first charged position. Charge indices 3,4,5.
states={i:{labels[i]:0} for i in alive}
for step in range(1,7):
    updated={i:{} for i in alive}
    for i,j in edges:
        for bits,t in states[i].items():
            word=bits*2+labels[j]
            val=t+(times[j] if 3<=step<=5 else 0)
            updated[j][word]=max(val,updated[j].get(word,0))
    states=updated
cost=[(max(d.get(w,0) for d in states.values())+2)//3 for w in range(128)]
print('distinct costs',len(set(cost)))
assert min(cost)>15*U and max(cost)<19*U
print('symbol ranges',[(min(cost[k] for k in range(128) if k&8==mask),max(cost[k] for k in range(128) if k&8==mask)) for mask in (0,8)])
def growth(r):
    # Exact odd-degree Taylor lower estimate (common denominator).
    N=15
    den=math.factorial(N)*(U*r.denominator)**N
    def coeff(t):
        z=F(-t,U)*r
        return toint(den*sum(z**j/math.factorial(j) for j in range(N+1)))
    a=[coeff(t) for t in cost]
    assert min(a)>0
    def apply(v):
        return [a[2*i]*v[2*i%64]+a[2*i+1]*v[(2*i+1)%64] for i in range(64)]
    v=[1]*64
    for k in range(20):
        v=apply(v)
    bound=min((10**12*w)//(den*u) for u,w in zip(v,apply(v),strict=True))
    print('r',r,'minimum ratio at least',bound,'times 1e-12')
    assert bound>10**12
growth(F(40252,1000000))
print('PASS')

````


### `entropy/pressure.py`

````python
<!-- R5 entropy/pressure.py 6032 1292418b862cece7ed821547b69fb6909e9f79243036e3144bb47c72f217933f -->
"""Exact postprocessing of the published first-return bounds.

Run with Python 3.12 and the directory containing #280's Trace.lean and
Geometry.lean as the only argument. This program trusts the pointwise
enclosures in the table. It does not integrate an equation or invoke Lean.
"""
from pathlib import Path
from fractions import Fraction as Q
from math import comb, floor, ceil
from functools import cache
from hashlib import sha256
from itertools import product
import re, sys

D, U = 8192, 10**12
def need(p):
    if not p:
        raise ValueError('certificate failed')
def read(name, digest):
    source = (Path(sys.argv[1]) / (name+'.lean')).read_bytes()
    need(sha256(source).hexdigest() == digest)
    return source.decode()
geometry = read('Geometry','96096fd522f0bd30e262f42ad72227a366a835480a034e28a45f5a49eb275d23')
trace = read('Trace','740879e91b290805e791099ced2bf84cd2dbd74b91ad6de5197bce0f8263acbe')
def polynomial(name):
    text = geometry.split('def '+name+' ',1)[1].split(':=',1)[1].split('\n\n',1)[0]
    values = []
    for i,row in enumerate(text.strip().splitlines()):
        suffix = '' if i==0 else '*s' if i==1 else '*s^'+str(i)
        word = row.replace(' ','')
        need(word.endswith(suffix))
        values.append(int(word.removesuffix(suffix)))
    need(1 <= len(values) <= 9)
    return values + [0]*(9-len(values))
poly = {c:(polynomial('z'+c.lower()),polynomial('w'+c.lower())) for c in 'AB'}

def read_boxes():
    for c, n in [('A',159), ('B',537)]:
        text = trace.split('def '+c+'body : Tree :=',1)[1].split('theorem',1)[0]
        rows = re.findall(r'\(\.leaf ⟨([0-9,-]+)⟩ ⟨([0-9,-]+)⟩\)', text)
        need(len(rows)==n==text.count('(.leaf '))
        for r,b in rows:
            xl,xh,sl,sh = map(int,r.split(','))
            al,ah,bl,bh,cl,ch,tl,th = map(int,b.split(','))
            need(-D<=xl<xh<=D and -D<=sl<sh<=D)
            need(al<=ah and -4800000000<bl<=bh<800000000 and -1000000<cl<=ch<1000000)
            need(15*U<tl<=th<17*U if c=='A' else 17*U<tl<=th<19*U)
            yield c, xl,xh, Q(sl,D),Q(sh,D), al,ah, Q(bl+2*10**9,28*10**8),Q(bh+2*10**9,28*10**8),th
boxes = list(read_boxes())

@cache
def input_range(c,xl,xh,a,b):
    # Bound 10^12 times first coordinate over a<=s<=b, xl/D<=xi<=xh/D.
    # For each endpoint of xi use the degree-eight Bernstein convex hull.
    # One positive common denominator permits all coefficients to be integral.
    z,w = poly[c]
    denominator = a.denominator*b.denominator
    lo = int(a*denominator)
    width = int((b-a)*denominator)
    scale = D * 10**15 * 280 * denominator**8
    extrema = []
    for x in (xl,xh):
        h = [zi*D+wi*x for zi,wi in zip(z,w,strict=True)]
        mon = [sum(h[j]*comb(j,k)*lo**(j-k)*denominator**(8-j) for j in range(k,9))*width**k
               for k in range(9)]
        extrema.extend(sum(mon[k]*(280//comb(8,k))*comb(j,k) for k in range(j+1))
                       for j in range(9))
    return min(extrema)//scale, -(-max(extrema)//scale)
need(all(280 % comb(8,k)==0 for k in range(9)))

def compatible(i,j):
    _,_,_,_,_,l,h,u,v,_ = boxes[i]
    c,x,y,a,b,*_ = boxes[j]
    if v<a or b<u:
        return False
    for lo,hi in [(a,b), (max(a,u),min(b,v))]:
        left,right = input_range(c,x,y,lo,hi)
        if h<left or right<l:
            return False
    return True
allids = set(range(len(boxes)))
succ = {i:{j for j in allids if compatible(i,j)} for i in allids}
pred = {i:set() for i in allids}
for i in allids:
    for j in succ[i]:
        pred[j].add(i)
active = allids
while True:
    trimmed = {i for i in active if active & succ[i] and active & pred[i]}
    if trimmed == active:
        break
    active = trimmed
print('vertices, edges before and after pruning',len(allids),sum(map(len,succ.values())),len(active),sum(len(active&succ[i]) for i in active))
symbols = {c:{i for i in active if boxes[i][0]==c} for c in 'AB'}
print('symbol maxima in units of 1e-12 ms', [max(boxes[i][-1] for i in symbols[c]) for c in 'AB'])
@cache
def reach(word,reverse):
    if not word:
        return active
    graph = pred if reverse else succ
    return symbols[word[-1]] & set().union(*(graph[i] for i in reach(word[:-1],reverse)))
def costs(k):
    out={}
    for bits in product('AB',repeat=2*k+1):
        w=''.join(bits)
        first = reach(w[:k+1],False)
        middle = symbols[w[k+1]]
        last = reach(w[k+2:][::-1],True)
        sums = []
        for j in middle:
            before = first & pred[j]
            after = last & succ[j]
            if before and after:
                sums.append(max(boxes[i][-1] for i in before) + boxes[j][-1] +
                            max(boxes[i][-1] for i in after))
        need(sums)
        out[w] = (max(sums)+2)//3
    return out

def lower(x):
    # Alternating Taylor polynomial for exp(-x) gives a rational lower bound.
    p = Q(1)
    for j in range(13,0,-1):
        p = 1-x*p/j
    return p
def verify(C,r):
    den = 10**15
    mat={w:floor(den*lower(Q(t,U)*r)) for w,t in C.items()}
    need(min(mat.values())>0)
    vertices = sorted({w[:-1] for w in C})
    v={i:den for i in vertices}
    for _ in range(18):
        v={i:sum(mat[i+c]*v[(i+c)[1:]] for c in 'AB')//den for i in vertices}
    ratios=[Q(sum(mat[i+c]*v[(i+c)[1:]] for c in 'AB'),den*v[i]) for i in vertices]
    return min(ratios), max(ratios),v
C=costs(3)
need(len(allids)==696 and sum(map(len,succ.values()))==6588)
need(len(active)==78 and sum(len(active&succ[i]) for i in active)==643)
need(len(C)==128 and len(set(C.values()))==86)
r=Q(40507,1000000)
lo,hi,v=verify(C,r)
need(min(v.values())>0 and lo > 1)
print('radius 3, contexts',len(v),'costs',len(C),'distinct costs',len(set(C.values())))
for c in 'AB':
    times=[t for w,t in C.items() if w[3]==c]
    print(c,'min and max word costs in units of 1e-12 ms',min(times),max(times))
print('outward bounds on all row ratios, in units of 1e-12', floor(lo*U),ceil(hi*U))
print('PASS time-one entropy >',r,'nats, conditional on the trace and flight hypotheses')

````


### `tests/adjoint.py`

````python
<!-- R5 tests/adjoint.py 4552 e33cfc4d852a7194ae880e03adb9e05c9a37443ccc8bab9ffbfb8adba9056097 -->
"""Sample the graph row certificate by explicit sparse integer multiplication.

Run from the kit root with python3 -I tests/adjoint.py graph/run.py.
This audit reuses the shooting enclosures and trial inverse. It checks the
adjoint algebra and reported worst rows, not the validity of the ODE bounds.
"""
import runpy
import sys


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def sample(g, length, i, j):
    scale = g["S"]
    if length == 18:
        mark, width, divisor, clock, ratio = 5, 165*scale//10**11, 10**11, 440, 3
    else:
        mark, width, divisor, clock, ratio = 7, scale//10**11, 10**13, 500, 4
    g["shooting"].__globals__["dJ"] = 2 + scale//divisor
    box = g["chart"](width)
    trial = g["TRIALS"][length]
    gates = [[g["U"]] + [v*scale//10**24 for v in a[:3]] for a in trial]
    widths = [8500, 88, 18, 30] if i in (mark, mark+1) else [8000, 80, 9, 20]
    radii = [v*width*ratio//4 for v in widths]
    time = trial[i][3]*scale//10**24
    data = g["shooting"](gates[i], gates[j], box, box, time, clock*width, radii, 18, 16)
    return data, box, radii


def assemble(mats, box, clock, radii):
    # Rows of the linear matching equations, endpoint minus propagated start.
    # The unknown columns start with (a_i,b_j,c_j,theta), then interior states.
    # Three extra parameter columns are (b_i,c_i,a_j).
    n = 4*len(mats)
    matrix = []
    for t, mat in enumerate(mats):
        for k, row in enumerate(mat):
            source = range(4*t, 4*t+4) if t else (0, n, n+1)
            check(len(source) == len(row), "step dimension")
            terms = [(c, -v) for c, v in zip(source, row)]
            if t+1 < len(mats):
                terms.append((4*t+4+k, radii[k]))
            else:
                terms.extend(zip((n+2, 1, 2, 3), box[k]+[clock[k]]))
            matrix.append(terms)
    return matrix


def audit(g, length, i, j):
    data, box, radii = sample(g, length, i, j)
    mats, rad, clock, diff = data
    scale = g["S"]
    unit = scale**2
    matrix = assemble(mats, box, clock, radii)
    n = len(matrix)
    errors = [v for r in rad for v in r]
    check(len(errors) == n and min(errors) >= 0, "error radii")
    bias = [0]*(n-4) + diff

    # Generate the same trial preconditioner, but keep its full rows.
    z = [row[0] for row in mats[0]]
    mid = []
    for mat in mats[1:]:
        source = [v*scale//r for v, r in zip(z, radii)]
        mid.extend(source)
        z = [sum(v*a for v, a in zip(row, source))//scale for row in mat]
    inverse = g["inverse"]([[-z[k], box[k][1], box[k][2], clock[k]] for k in range(4)])
    largest = worst = -1
    for ell in range(n):
        h = inverse[ell] if ell < 4 else [v*mid[ell-4]//scale for v in inverse[0]]
        full = [0]*n
        full[-4:] = h
        for t in reversed(range(1, len(mats))):
            h = [(sum(v*a for v, a in zip(h, col)) + unit*(ell == 4*t+k))//radii[k]
                 for k, col in enumerate(zip(*mats[t]))]
            full[4*t-4:4*t] = h

        # Direct product S^2 [I 0] - H D, with no cancellations assumed.
        delta = [0]*(n+3)
        delta[ell] = unit
        for coeff, row in zip(full, matrix):
            for col, v in row:
                delta[col] -= coeff*v
        offset = abs(sum(c*v for c, v in zip(full, bias)))
        error = sum(abs(c)*v for c, v in zip(full, errors))
        loss = sum(map(abs, delta)) + offset + error
        if loss > largest:
            largest, direct_row = loss, ell
        interior = delta[4:n]
        check(all(0 <= v < radii[k % 4] for k, v in enumerate(interior)), "floor defect")
        # Compare using the checker's uniform bound on all interior defects.
        padded = loss + sum(radii)*(len(mats)-1) - sum(interior)
        check(loss <= padded < unit, "row bound")
        if padded > worst:
            worst, padded_row = padded, ell

    def ppm(x):
        return (x*10**6 + unit - 1)//unit

    result = g["verify_edge"](data, box, radii)
    check(result == (ppm(worst), padded_row), "checker disagreement")
    print("PASS length", length, "edge", i, j, "rows", n,
          "direct ppm", ppm(largest), "row", direct_row,
          "checker ppm", result[0], "row", result[1], flush=True)
    return n


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: python3 -I tests/adjoint.py graph/run.py")
    graph = runpy.run_path(sys.argv[1])
    samples = [(18, 0, 0), (18, 7, 8), (26, 7, 8)]
    print("PASS total rows", sum(audit(graph, *edge) for edge in samples))

````


### `tests/audit_rates.py`

````python
<!-- R5 tests/audit_rates.py 4689 71ef6e123bf8abe013bb02b6b1d3c6288e0818ee056f079cef971e82d013c99c -->
"""Run only on the accompanying trusted run.py. Uses only the Python standard library."""
import contextlib
import hashlib
import io
from math import factorial
from pathlib import Path
import sys

def check(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def collect(path):
    code = path.read_bytes()
    print('verifier SHA256', hashlib.sha256(code).hexdigest(), flush=True)
    scope = dict(__name__='graph_test', __file__=str(path))
    exec(compile(code, str(path), 'exec'), scope)
    rate = scope['rates']
    check(scope['S'] == 2**118, 'scale')
    centers = set()
    calls = 0

    def record(u, n):
        nonlocal calls
        centers.add((u, n))
        calls += 1
        return rate(u, n)

    scope['rates'] = record
    for L in [18, 26]:
        log = io.StringIO()
        with contextlib.redirect_stdout(log):
            scope['graph'](L)
        print('graph', L, 'cumulative rate calls', calls, flush=True)
    check(calls >= 11000, 'incomplete graph coverage')
    print('distinct voltage/order pairs', len(centers), flush=True)
    return sorted(centers), rate


# Interval endpoints are integer multiples of 1/C. Intermediate products
# are accumulated as integers before division by the common scale.
S = 2**118

def scaled(v, a, b):
    """Outward interval for v*a/b in the same units as v."""
    if b < 0:
        a, b = -a, -b
    l, r = v if a >= 0 else v[::-1]
    return (l*a//b, -(-r*a//b))


def exponential(a, b, C):
    """Evaluate exp(a/b) by Horner on a/16b and four squarings."""
    check(abs(a) <= 4*b, 'large argument')
    # Geometric upper bound for the omitted terms when |z| <= 1/4.
    n = max(64, (C.bit_length()-1)//6)
    check(2*C < 4**(n+1)*factorial(n+1), 'Horner remainder')
    u, v = C, C
    for j in range(n, 0, -1):
        d = 16*b*j
        if a < 0:
            u, v = v, u
        u, v = C+u*a//d, C-(-v*a//d)
    u, v = u-1, v+1
    check(u > 0, 'exp sign')
    for _ in range(4):
        u, v = u*u//C, -(-v*v//C)
    return u, v


def inverse(d, C, divisor=1):
    """Interval Taylor coefficients for 1 / (divisor * d)."""
    l, r = d[0]
    check(l > 0, 'denominator')
    q = []
    for k in range(len(d)):
        u = v = 0 if k else C*C
        for i, (a,b) in enumerate(q):
            g,h = d[k-i]
            pairs = a*g, a*h, b*g, b*h
            u -= max(pairs)
            v -= min(pairs)
        q.append((u//(l if u<0 else r), -(-v//(l if v>=0 else r))))
    return [scaled(z, 1, divisor) for z in q]


def independent(u, n):
    # Raise precision at voltages close to a removable singularity.
    # The integration by parts recurrence divides by z on every iteration.
    distance = min(abs(k*S-u) or S for k in [10,25])
    bits = 384 + max(0,119-distance.bit_length())*(n+1)
    C = 1 << bits

    def exp_series(c,d,m=1,f=1):
        e = exponential(c*S-u, d*S, C)
        return [scaled(e,m,f*factorial(i)*(-d)**i) for i in range(n+1)]

    def activation(c, divisor):
        # I_k = integral_0^1 t^k exp(zt) dt, z=(c-u)/10.
        # z I_k = exp(z) - k I_(k-1) for k>0.
        a = c*S-u
        b = 10*S
        l,r = exponential(a,b,C)
        d = []
        prev = (C,C)
        for k in range(n+1):
            if a == 0:
                prev = scaled((C,C),1,k+1)
            else:
                m = k or 1
                prev = scaled((l-m*prev[1],r-m*prev[0]),b,a)
            d.append(scaled(prev,1,factorial(k)*(-10)**k))
        return inverse(d,C,divisor)

    logistic = exp_series(30,10)
    logistic[0] = tuple(v+C for v in logistic[0])
    return C, [activation(25,1), exp_series(0,18,4), activation(10,10),
               exp_series(0,80,1,8), exp_series(0,20,7,100), inverse(logistic,C)]


def audit(centers, rate):
    probes = [(c*S+j,18) for c in [10,25] for j in [-1,0,1]]
    for name, points in [('graph',centers), ('singular and adjacent',probes)]:
        count = worst = 0
        for u,n in points:
            C, ref = independent(u,n)
            z = rate(u,n)
            check(len(z) == 6, 'rate count')
            for i,row in enumerate(z):
                check(len(row) == n+1, 'degree')
                for k,x in enumerate(row):
                    lo, hi = ref[i][k]
                    E = max(x*C-lo*S, hi*S-x*C)
                    check(0 <= E <= 2*C, (u,n,i,k,'coefficient outside error budget'))
                    worst = max(worst,-(-E*10**9//C))
                    count += 1
        print('PASS',name,count,'coefficients, max error <=',worst,'/ 10^9 units of 2^-118',flush=True)


if __name__ == '__main__':
    check(len(sys.argv)==2, 'usage: python3 audit_rates.py /path/to/run.py')
    audit(*collect(Path(sys.argv[1])))

````


### `tests/check_cauchy.py`

````python
<!-- R5 tests/check_cauchy.py 1239 4d6f7beb5a1cdaa6f12a87fe6272630a90791d27ffedaa3ee8679cb072a961ed -->
"""Exact rational bounds for the analytic constants of the graph rate tests."""
from fractions import Fraction as F
from math import factorial


def require(test):
    if not test:
        raise ArithmeticError('failed bound')


def exp_upper(x):
    """Geometric majorant starting with the term of order 41."""
    require(0 <= x < 42)
    return sum(x**k/factorial(k) for k in range(41)) + (
        x**41/factorial(41) / (1 - x/42))


# The terms of cos(6/5) decrease in magnitude, so an odd-indexed
# partial sum in the variable x^2 gives a lower bound.
x = F(6,5)
c = sum((-1)**k*x**(2*k)/factorial(2*k) for k in range(8))
require(c > 0)
require(exp_upper(F(32,5))/c < 1661)
require(1/c < 3)
require(4*exp_upper(4+F(24,18)) < 829)
print('PASS radius 24 and |z0| <= 4, common rate bound 2000')

B = 2**208
S = 2**118
require(exp_upper(F(4)) < 55)
require(2*4**85*B < factorial(85))
# Each pre-inversion coefficient has error < 2^15/B.
require(4*(85*56+1)+1 < 2**15)
require(exp_upper(F(4))+1+F(2**15,B) < 56)
s = F(65*(56 + 10*2**15),B)
require(s < F(1,2**183))
require(10*s/(1-s) < F(1,2**179))
require(10*s/(1-s)+F(1,B)+F(1,S) < F(2,S))
require(F(2**15,B)+F(1,S) < F(2,S))
print('PASS coefficient error constants through degree 64')

````


### `tests/check_rates.py`

````python
<!-- R5 tests/check_rates.py 3195 b0d7fd38d6a36c8cbc675c1683f45990d2772a4c7eab349f8600f947ffaf44b1 -->
"""Sample audit of the voltage rate coefficients in the adjacent run.py.

Run with Python 3.12 and assertions enabled: python3 -I check_rates.py run.py
This executes the supplied checker as a Python module. Review it first.
The direct quotient here avoids the integral representation in the checker.
All operations are rational or use outward-rounded integer endpoints.
"""
from fractions import Fraction as Q
from math import factorial as fac
from pathlib import Path
import runpy
import sys

if not __debug__ or len(sys.argv) != 2:
    raise ValueError("Use python3 -I check_rates.py /path/to/run.py")
ref = runpy.run_path(str(Path(sys.argv[1])))
rates = ref['rates']
S = ref['S']
assert S == 1 << 118
D = 18
B = 1 << 2800

def rounded(a):
    x = B*a
    return x//1, -(-x//1)

def add(p,t):
    return p[0]+t[0], p[1]+t[1]

def neg(p):
    return -p[1], -p[0]

def mul(p,t):
    v = [x*y for x in p for y in t]
    return min(v)//B, -(-max(v)//B)

def div(p,t):
    assert t[0] > 0 or t[1] < 0
    return min(x*B//y for x in p for y in t), max(-(-x*B//y) for x in p for y in t)

zero = (0,0)
one = (B,B)

def exp_at(x):
    # 0 <= abs(x)/32 <= 1/8.  All discarded terms sum to less
    # than twice the first one.  Five squarings recover exp(abs(x)).
    assert abs(x) <= 4
    if x == 0:
        return one
    m = 92 if abs(x) > Q(1,1024) else 210
    r = abs(x)/32
    s = Q(1)
    for k in range(m,0,-1):
        s = 1+s*r/k
    p = rounded(s)[0], rounded(s+2*r**(m+1)/fac(m+1))[1]
    for _ in range(5):
        p = mul(p,p)
    return div(one,p) if x < 0 else p

def expjet(c,d,u):
    e = exp_at((c-u)/d)
    return [mul(e,rounded(Q(1,fac(j)*(-d)**j))) for j in range(D+1)]

def quotient(a,b):
    q = []
    for j in range(D+1):
        y = a[j]
        for k in range(j):
            y = add(y,neg(mul(q[k],b[j-k])))
        q.append(div(y,b[0]))
    return q

def factor(c,a):
    return [mul(rounded(c),p) for p in a]

unit = [one]+[zero]*D

def removable(c,u):
    if u == c:
        # At the removable singularity, cancel the common linear factor.
        return quotient(unit, [rounded(Q(1,fac(k+1)*(-10)**k)) for k in range(D+1)])
    den = expjet(c,10,u)
    den[0] = add(den[0],neg(one))
    return quotient([rounded((c-u)/10),rounded(Q(-1,10))]+[zero]*(D-1),den)

def check(k):
    u = Q(k,S)
    b = expjet(30,10,u)
    b[0] = add(b[0],one)
    verified = [
        removable(25,u), factor(4,expjet(0,18,u)),
        factor(Q(1,10),removable(10,u)), factor(Q(1,8),expjet(0,80,u)),
        factor(Q(7,100),expjet(0,20,u)), quotient(unit,b)]
    worst = 0
    for exact,trial in zip(verified,rates(k,D),strict=True):
        for (lo,hi),t in zip(exact,trial,strict=True):
            assert (t-2)*B <= lo*S <= hi*S <= (t+2)*B, (k,t)
            worst = max(worst,hi*S-t*B,t*B-lo*S)
    return worst

points = set(k*S//2 for k in range(-20,101))
for c in (10,25):
    for j in (1,8,16,24,30,60,90,118):
        for sg in (-1,1):
            points.add(c*S+sg*(S>>j))
max_error = max(check(k) for k in sorted(points))
print('PASS voltage centers',len(points),'coefficients',len(points)*6*(D+1))
print('max error in 2^-118 units at most', -(-max_error*10**6//B),'times 10^-6')

````


### `tests/controls.py`

````python
<!-- R5 tests/controls.py 953 033d79170b717e981f66389db8556e45add80f3d18d2aeda5140109bab74b099 -->
"""Exercise the graph verifier's rejection paths on copies of the trial inputs."""
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import runpy
def test(action,expected):
    g=runpy.run_path(str(Path(__file__).resolve().parents[1]/"graph"/"run.py"))
    action(g)
    try:
        with redirect_stdout(StringIO()):
            g['graph'](18)
    except ArithmeticError as e:
        if str(e)!=expected:
            raise
        print('PASS rejected',action.__name__, 'at',expected)
    else:
        raise AssertionError('corruption accepted')
def remove_marker(g):
    g['TRIALS'][18][5][2]=g['TRIALS'][18][0][2]
def collapse_chart(g):
    g['E3'][1][:]=g['E3'][0]
def short_duration(g):
    g['TRIALS'][18][0][3]=14*10**24
def perturb_clock(g):
    g['TRIALS'][18][0][3]+=10**19
test(remove_marker,'marker')
test(collapse_chart,'singular')
test(short_duration,'return time')
test(perturb_clock,'row bound')


````


### `tests/jets.py`

````python
<!-- R5 tests/jets.py 6200 f499a1382b0b9da9c6f086d97af5d3ef9cee4d29eb6827852ada599fa6e675ad -->
"""Compile probes of the actual C++ implementation for exact arithmetic tests.
Run python3 -I jets.py full.cpp, with adjacent model.h. Use only trusted sources.
"""
from fractions import Fraction as Q
from pathlib import Path
from tempfile import TemporaryDirectory
from random import Random
from collections import Counter
from itertools import product
import ctypes as C
import subprocess, shutil, hashlib, sys
assert __debug__
harness=r'''
#define main original_main
#include "subject.cpp"
#undef main
static Jet load(const double *x){
    Jet a; std::copy(x,x+L,a.c); a.r=x[L];return a;
}
static void store(double *x,const Jet &a){
    std::copy(a.c,a.c+L,x); x[L]=a.r;
}
extern "C" int constants(double *out){
    out[0]=BAND;out[1]=parts;out[2]=halfWidth;
    for(int i=0;i<parts;i++)out[3+i]=bias(i);
    return P;
}
extern "C" void operation(int op,double scalar,double *a,double *b,double *c,double *out){
    Jet v=load(c),x=load(a),y=load(b);
    switch(op){
        case 0:v.product(x,y);break;
        case 1:v.axpy(scalar,x);break;
        case 2:v.plus(x);break;
        case 3:{auto z=x.range();out[0]=z.l;out[1]=z.h;out[2]=x.norm();return;}
    }
    store(out,v);
}
extern "C" int row(int N,double *A,double *G,double *result){
    Noise n;
    n.n=N;
    for(int i=0;i<4;i++){
        double z=0;
        for(int j=0;j<N;j++)z+=abs(n.col[i][j]=G[i*N+j]);
        n.R[i]=z==0?0:pad(z);
        result[i]=n.R[i];
    }
    auto a=load(A);
    result[4]=n.row(a,result+6);
    result[5]=n.enclose(a).r;
    return 0;
}
extern "C" double high(double *a,double *b){
    Time x{},y{};
    for(int i=0;i<P;i++){x.mag[i]=a[i];y.mag[i]=b[i];}
    x.tail=a[P];y.tail=b[P];
    return x.high(y);
}
'''
ids=[(0,0,0,0),(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)]
for n in range(2,5):ids.extend(t for t in product(range(n+1),repeat=4) if sum(t)==n)
# Key output by independent powers, adding new symbols for the last four generators.
ids=[u+(0,)*4 for u in ids]+[tuple(int(k==i+4) for k in range(8))for i in range(4)]
assert len(set(ids))==74
def key(s,t):return tuple(a+b for a,b in zip(s,t))
mapping=[[key(s,t)for t in ids]for s in ids]
def qarr(x):return [Q(t) for t in x]
def l1(x):return sum(abs(t)for t in x)
def dvec(x):return (C.c_double*len(x))(*x)
rng=Random(937214)
def number():return rng.uniform(-1,1)*2.0**rng.randint(-91,94)
def trial(n=74):
    return [number() if rng.random()<.55 else 0. for _ in range(n)]+[abs(number())*2.**-60]
def check(src,tmp):
    print('Input digest',hashlib.sha256(src.read_bytes()).hexdigest())
    shutil.copyfile(src,tmp/'subject.cpp')
    shutil.copyfile(src.with_name('model.h'),tmp/'model.h')
    (tmp/'probe.cpp').write_text(harness)
    subprocess.run('g++ -std=c++17 -O3 -march=native -ffp-contract=off -fno-fast-math -fPIC -shared probe.cpp -o probe.so'.split(),cwd=tmp,check=True)
    m=C.CDLL(str(tmp/'probe.so'))
    m.high.restype=C.c_double
    buf=(C.c_double*1024)()
    p=m.constants(buf)
    band,n,h=map(Q,buf[:3])
    assert p==16 and n==4 and band==22
    # These are the exact shifts we need, sampled from desired endpoint pairs.
    target=Q(78575827403,10**10)+Q(3,10)*Q(10613,1000)
    width=band/10**8
    assert abs(h-width/n)<Q(1,10**19)
    for i in range(int(n)):
        center=Q(buf[3+i]);rad=Q(float(abs(buf[3+i])*4e-16+1e-80)+1e-19)
        for sign in (-1,1):
            endpoint=target-width+(2*i+1+sign)*width/n
            assert abs(center+sign*h-endpoint)<=rad
    print('PASS compiled subband endpoint coefficients')
    impulse=[dvec([float(j==i) for j in range(75)])for i in range(74)]
    null=dvec([0.]*75)
    for i,x in enumerate(impulse):
        for j,y in enumerate(impulse):
            m.operation(0,C.c_double(0),x,y,null,buf)
            if mapping[i][j] in ids:
                k=ids.index(mapping[i][j])
                assert buf[:74]==impulse[k][:74] and 0<=buf[74]<1e-13
            else:assert buf[:74]==null[:74] and 1<=buf[74]<1.001
    print("PASS all 5476 ordered basis products")
    T=120
    for trialid in range(T):
        a,b,c=trial(),trial(),trial()
        qa,qb,qc=map(qarr,(a,b,c))
        s=number()
        for op in range(4):
            m.operation(op,C.c_double(s),dvec(a),dvec(b),dvec(c),buf)
            if op==3:
                assert Q(buf[0])<=qa[0]-l1(qa[1:]) and Q(buf[1])>=qa[0]+l1(qa[1:]) and Q(buf[2])>=l1(qa)
                continue
            z=qarr(buf[:75])
            r=qc[-1]
            v=Counter(dict(zip(ids,[x-y for x,y in zip(qc[:-1],z[:-1])],strict=True)))
            if op==0:
                for i,x in enumerate(qa[:-1]):
                    if x:
                        for j,y in enumerate(qb[:-1]):
                            if y:v[mapping[i][j]]+=x*y
                r+=l1(qa)*qb[-1]+l1(qb[:-1])*qa[-1]
            else:
                fac=Q(s) if op==1 else Q(1)
                for j,x in enumerate(qa[:-1]):v[ids[j]]+=fac*x
                r+=abs(fac)*qa[-1]
                if op==1:r+=l1(qa)*(Q('1e-15')*abs(fac)+Q('1e-83'))
            r+=l1(v.values())
            assert r<=z[-1],(trialid,op,r,z[-1])
        x=[abs(number())for _ in range(p+1)]
        y=[abs(number())for _ in range(p+1)]
        high=Q(m.high(dvec(x),dvec(y)))
        assert high>=sum(Q(q)*Q(t)for i,q in enumerate(x)for j,t in enumerate(y)if i+j>=p)
    print('PASS',T,'trials each of jet product, axpy, sum, range, norm and high-order tail')
    for i in range(40):
        N=[1,2,10,100,1300,2048][i%6]
        a=trial();qa=qarr(a)
        G=[[0. if i%7==j else number()*2.**-110 for _ in range(N)]for j in range(4)]
        res=(C.c_double*(6+N))()
        m.row(N,dvec(a),dvec(sum(G,[])),res)
        qG=list(map(qarr,G))
        z=qarr(res)
        r=qa[-1]
        for j,row in enumerate(qG):
            assert l1(row)<=z[j]
            if not z[j]:r+=abs(qa[70+j])
        expected=[sum(qa[70+j]*qG[j][k]/z[j] for j in range(4) if z[j]) for k in range(N)]
        r+=l1([a-b for a,b in zip(z[6:],expected,strict=True)])
        assert z[4]>=r
        assert z[5]>=r+l1(z[6:])
    print('PASS 40 generator rows including zero rows and 2048 columns')
if __name__=='__main__':
    with TemporaryDirectory() as tmp:check(Path(sys.argv[1]),Path(tmp))

````


### `tests/rates.py`

````python
<!-- R5 tests/rates.py 3320 003087b285ffd4210f5ecec2faf3ef24925148261403a733feda198e9e54ef98 -->
"""Check the actual rate constants in the generated header without running its generator.
All 129 x 36 x 6 enclosures use integer intervals. Run python3 -I rates.py model.h.
"""
from fractions import Fraction as Q
from pathlib import Path
from math import factorial
import re, sys, hashlib
assert __debug__
B=1<<640
N=35
M=223
assert 2*5**(M+1)*B<factorial(M+1)
def down(p,q):
    return p//q
def up(p,q):
    return -(-p//q)
def mul(x,y):
    p=[u*v for u in x for v in y]
    return min(p)//B,up(max(p),B)
def add(x,y):
    return x[0]+y[0],x[1]+y[1]
def neg(x):
    return -x[1],-x[0]
def scl(x,a):
    p,q=a.numerator,a.denominator
    l,h=x if p>=0 else reversed(x)
    return l*p//q,up(h*p,q)
def invert(x):
    assert x[0]>0
    return B*B//x[1],up(B*B,x[0])
def terms(z):
    # Bound exponential by recurrence. At |z| <= 5 all omitted terms beyond M
    # have total magnitude less than one unit at this fixed-point scale.
    assert abs(z)<=5
    a=(B,B)
    out=[a]
    for j in range(1,M+1):
        a=scl(a,z/j)
        out.append(a)
    return out
def exp(z):
    tr=terms(z)
    return sum(a for a,b in tr)-1,sum(b for a,b in tr)+1
def series(z,h):
    out=[exp(z)]
    for j in range(1,N+1):out.append(scl(out[-1],h/j))
    return out
def exprel_inverse(z):
    # Coefficients of the reciprocal of the integral from 0 to 1 of exp(t*(z-1.6w)).
    # The same calculation works at z=0. No division by exp(z)-1.
    tr=terms(z)
    coeff=[]
    inv=[]
    for i in range(N+1):
        l=sum(a//(i+j+1) for j,(a,b) in enumerate(tr))-1
        h=sum(up(b,i+j+1) for j,(a,b) in enumerate(tr))+1
        coeff.append(scl((l,h),Q(-8,5)**i/factorial(i)))
        y=(B,B) if i==0 else (0,0)
        for j in range(i): y=add(y,neg(mul(inv[j],coeff[i-j])))
        inv.append(mul(y,invert(coeff[0])))
    return inv
def sigmoid(z):
    # y'=1.6 y(1-y)
    y=[invert(add((B,B),exp(z)))]
    for i in range(N):
        v=y[i]
        for j in range(i+1):v=add(v,neg(mul(y[j],y[i-j])))
        y.append(scl(v,Q(8,5*(i+1))))
    return y
def rates(v):
    for left,right,aa,bb in [
        (exprel_inverse((25-v)/10),series(-v/18,Q(-16,18)),1,4),
        (exprel_inverse((10-v)/10),series(-v/80,Q(-1,5)),Q(1,10),Q(1,8)),
        (series(-v/20,Q(-4,5)),sigmoid((30-v)/10),Q(7,100),1)]:
        yield [scl(q,aa) for q in left]
        yield [add(scl(z,aa),scl(w,bb)) for z,w in zip(left,right,strict=True)]
def test(file):
    p=Path(file).read_bytes()
    s=p.decode().split('rate[129][36][6]=')[1].split(';')[0]
    data=[Q(float.fromhex(m)) for m in re.findall(r'-?0x[0-9.a-f]+p[-+]\d+',s)]
    print('header digest',hashlib.sha256(p).hexdigest())
    assert len(data)==129*36*6
    count=0
    worst=0
    for i in range(129):
        v=Q(i,4)-10
        for j,row in enumerate(zip(*rates(v),strict=True)):
            for k,(a,b) in enumerate(row):
                t=data[count]
                count+=1
                gap=max(abs(t-Q(a,B)),abs(t-Q(b,B)))
                allowance=abs(t)/2**52+Q(1,10**95)
                assert gap<=allowance,(v,j,k,gap,t)
                if gap/allowance>worst:
                    worst=gap/allowance;where=(i,j,k)
    print('PASS',count,'rate coefficients. Largest bound-to-allowance ratio',float(worst),'at grid, order, column',where)
if __name__=='__main__':test(sys.argv[1])

````


### `tests/steps.py`

````python
<!-- R5 tests/steps.py 4747 da53c030b37fd1391a37e98d965233d894ff24bf5cba7d0bbb6b9b30c81833d5 -->
"""Compare C++ time steps at rational point inputs to integer interval recurrences.
Run python3 -I steps.py full.cpp in the presence of rates.py, with model.h by full.cpp.
Compile and run only trusted sources.
"""
from pathlib import Path
from fractions import Fraction as Q
from tempfile import TemporaryDirectory
import sys, ctypes as C, hashlib, subprocess, shutil, runpy
assert __debug__
ref=runpy.run_path(str(Path(__file__).with_name('rates.py')))
B,add,neg,mul,scl,rates=[ref[t]for t in ('B','add','neg','mul','scl','rates')]
harness=r'''
#define main original_main
#include "subject.cpp"
#undef main
extern "C" int solvepoint(int band,double *seed,double *results){
    static_assert(P==16 && parts==4 && BAND==22);
    Solver s{};
    for(int i=0;i<4;++i)s.y[i].a[0].c[0]=seed[i];
    try{s.integrate(step,band);}
    catch(Reject e){fprintf(stderr,"unsuccessful step: %s\n",e.why);return 1;}
    auto dump=[&](const Jet &v){
        for(double u:v.c)*results++=u;
        *results++=v.r;
    };
    for(int l=0;l<6;l++)for(int k=0;k<P;k++)dump(s.table[k][l]);
    for(auto *row:{s.y,s.v})for(int l=0;l<4;l++){
        for(int k=0;k<P;k++)dump(row[l].a[k]);
        *results++=row[l].tail;
    }
    return 0;
}'''
zero=(0,0)
one=(B,B)
def const(a):return scl(one,Q(a))
def sm(iterable):
    p=zero
    for v in iterable:p=add(p,v)
    return p
def conv(x,y,k):return sm(mul(x[i],y[k-i]) for i in range(k+1))
def validate(F,band,initial):
    results=(C.c_double*18000)()
    assert F(band,(C.c_double*4)(*initial),results)==0
    initial=list(map(Q,initial))
    # Output 74 coefficients followed by the uniform residual radius.
    offset=0
    table=list(rates(initial[0]))
    def check(truth,tag):
        nonlocal offset
        row=list(map(Q,results[offset:offset+75]));offset+=75
        assert all(t==0 for i,t in enumerate(row[1:-1],1)if i not in (4,5,15,35))
        for j,target in enumerate(truth):
            val=sum(row[i]*Q(j-1)**k for k,i in enumerate([0,4,5,15,35]))
            assert max(abs(Q(t,B)-val)for t in target)<=row[-1],(initial,tag,target,float(val),float(row[-1]))
    for t in table:
        for k in range(16):check([t[k]]*3,'voltage series')
    def solve(lam):
        # Power series in time scaled by 1/8. Evaluate rate powers using the convolution
        # rule on the voltage increment. The HH current follows the inward form.
        current=Q('7.8575827403')+Q(22,10**8)*Q(2*band-3+lam,4)
        y=[[const(t)]for t in initial]
        v=[[] for _ in y]
        u,m,n,h=y
        def chain(a,*factors):
            r=[const(a)]+[zero]*k
            for x in factors:r=[conv(r,x,l)for l in range(k+1)]
            return r[k]
        def offset(a,sign):
            return [add(const(a),scl(u[0],sign))]+[scl(q,sign)for q in u[1:]]
        # Multiplication by (u(t)-u(0))/16 has no constant part.
        powers=[[one]]
        for k in range(24):
            if k:
                powers[0].append(zero)
                powers.append([zero]*k)
                for j in range(1,k+1):
                    powers[j].append(scl(sm(mul(u[l],powers[j-1][k-l])for l in range(1,k+1)),Q(1,16)))
            def compose(t):return sm(mul(x[k],z) for x,z in zip(powers,t))
            if not k:rate=[[] for _ in table]
            for i,t in enumerate(table):rate[i].append(compose(t))
            v[0].append(sm([const(current) if not k else zero,
                chain(120,m,m,m,h,offset(115,-1)),chain(-36,n,n,n,n,offset(12,1)),
                scl(offset(Q('10.613'),-1)[k],Q(3,10))]))
            for i,q in enumerate((m,n,h)):v[i+1].append(add(rate[2*i][k],neg(conv(q,rate[2*i+1],k))))
            for i in range(4):y[i].append(scl(v[i][k],Q(1,8*(k+1))))
        return y+v
    refs=[solve(lam) for lam in (-1,0,1)]
    for i in range(8):
        for k in range(16):check([s[i][k]for s in refs],(i,k))
        tail=Q(results[offset]);offset+=1
        for s in refs:
            assert sum(max(abs(Q(j,B)) for j in t)for t in s[i][16:])<=tail,(initial,i)
def main(src,tmp):
    print('Input digest',hashlib.sha256(src.read_bytes()).hexdigest(),flush=True)
    shutil.copyfile(src,tmp/'subject.cpp')
    shutil.copyfile(src.with_name('model.h'),tmp/'model.h')
    (tmp/'probe.cpp').write_text(harness)
    subprocess.run('g++ -std=c++17 -O3 -march=native -ffp-contract=off -fno-fast-math -fPIC -shared probe.cpp -o probe.so'.split(),cwd=tmp,check=True)
    m=C.CDLL(str(tmp/'probe.so'))
    for i,v in enumerate((-9.75,-9.875,-2.125,4.5,9.875,10,10.125,21.875)):
        q=[v, .0850833768, .3769837472, .4372728015]
        validate(m.solvepoint,i%4,q)
        print('PASS at u =',v,'band',i%4,flush=True)
if __name__=='__main__':
    with TemporaryDirectory() as tmp:main(Path(sys.argv[1]),Path(tmp))

````


### `formal/Cover.lean`

````lean
<!-- R5 formal/Cover.lean 10872 b1c65555c93f5f2a437ce63bf75019a4eee2762bbc7c5b71b351edd2e45f8b91 -->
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

````


### `formal/Entropy.lean`

````lean
<!-- R5 formal/Entropy.lean 5020 c1c560589748978b560e1ef1af188b7a5632e8620851d7961b352907161b5f20 -->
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

````


### `formal/Factor.lean`

````lean
<!-- R5 formal/Factor.lean 3489 6897792fda53e87643f4b349d2b08dd94c56b0007f079da840387c630fa289ef -->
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

````


### `formal/FinalTube.lean`

````lean
<!-- R5 formal/FinalTube.lean 2963 872a0b2232063e757968d587b777b39c7f3271448ce0415fb6d7e82ef61de53f -->
import Overlap

/-!
# Closing the event tests using bounds on a tube in physical coordinates

A tube can depend on the input and need not be a product of intervals.
This permits the voltage and gate samples to retain their correlations.
All residual and projection tests below quantify over the tube, which can
be computed without knowing the exact path.
-/
noncomputable section
namespace HHHit
open Set HHSection HHTiles HHGeometry

abbrev Tube := ℝ → State → Prop

variable {J l r s ε m b : ℝ} {X : Obs} {x : Y} {e : Bounds} {U : Tube}

def Covers (U : Tube) (X : Obs) (x : Y) (l r : ℝ) :=
  ∀ u ∈ Icc l r, U u (orbit X x u)

/-- Test one physical gate projection, with arbitrary compensation q. -/
def TubeRow (J : ℝ) (U : Tube) (l r s ε : ℝ) (c : Triple ℝ)
    (offset : ℝ) (lo hi : Int) :=
  ∃ q K : ℝ,
    (∀ u ∈ Icc l r, ∀ y, U u y → |linear c (field J y) - q * (field J y).1| ≤ K) ∧
    ∀ y, U s y →
      let center := linear c y - linear c (physical 0) - offset - q * (y.1 - 9/2)
      lo ≤ center - K * ε ∧ center + K * ε ≤ hi

theorem TubeRow.apply {c : Triple ℝ} {off : ℝ} {lo hi : Int}
    (test : TubeRow J U l r s ε c off lo hi) (cov : Covers U X x l r)
    (hs : s ∈ Icc l r) : RowTest J X x l r s ε c off lo hi := by
  obtain ⟨q,K,vel,obs⟩ := test
  refine ⟨q,K,fun u hu => vel u hu _ (cov u hu),?_⟩
  have eq : (orbit X x s).1 - 9/2 = V X (x,s) := add_sub_cancel_right _ _
  rw [← eq]
  exact obs _ (cov s hs)

/-- The raw field is only evaluated on the proposed final tube. Earlier
rising slabs can end at l, and the history can also overlap the tube. -/
theorem from_tube (sol : Evolves J X) (hx : x ∈ HH.unionBox D)
    (prior : Chain (fun u => V X (x,u)) (fun u => W J X (x,u)) b)
    (stop : b ≤ 19) (join : l ≤ b ∨ Rising (fun u => W J X (x,u)) b l)
    (hl : 0 ≤ l) (hr : r ≤ 19) (cov : Covers U X x l r)
    (pos : 0 < m) (speed : ∀ u ∈ Icc l r, ∀ y, U u y → m ≤ (field J y).1)
    (err : 0 ≤ ε) (left : l < s - ε) (right : s + ε < r)
    (res : ∀ y, U s y → |y.1 - 9/2| ≤ m * ε)
    (lo : e.tl ≤ 1000000000000 * (s - ε)) (hi : 1000000000000 * (s + ε) ≤ e.th)
    (a : TubeRow J U l r s ε rowA 0 e.al e.ah)
    (d : TubeRow J U l r s ε rowB 2000000000 e.bl e.bh)
    (c : TubeRow J U l r s ε rowC 0 e.cl e.ch) : Window J X x e := by
  have hs : s ∈ Icc l r := ⟨by linarith,by linarith⟩
  have eq : (orbit X x s).1 - 9/2 = V X (x,s) := add_sub_cancel_right _ _
  have residual : |V X (x,s)| ≤ m * ε := eq ▸ res _ (cov s hs)
  have rise : ∀ u ∈ Icc l r, m ≤ W J X (x,u) := fun u hu => speed u hu _ (cov u hu)
  have past := prior.align (fun u hu => sol.dV hx ⟨hu.1,hu.2.trans (max_le stop hr)⟩)
    hl join pos rise err left right residual
  exact ⟨l,r,s,ε,m,past,hr,pos,rise,err,left,right,residual,lo,hi,
    a.apply cov hs,d.apply cov hs,c.apply cov hs⟩

end HHHit
#print axioms HHHit.from_tube

````


### `formal/Geometry.lean`

````lean
<!-- R5 formal/Geometry.lean 22635 96096fd522f0bd30e262f42ad72227a366a835480a034e28a45f5a49eb275d23 -->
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

````


### `formal/HHAdvance.lean`

````lean
<!-- R5 formal/HHAdvance.lean 5010 22f50b955e431d01c1741dfc8d58d9d4cc4b801c5de0818c408375f721cc3c35 -->
import HHLink
import Slab

/-!
# Advance a section-exclusion proof by an entire residual-certified step

The premises on a candidate arc depend only on its proposed path, tube,
parameters and bounds. The only trajectory data needed at the interface
are the initial box, a solution on the time strip and earlier exclusions.
-/

noncomputable section
namespace HHLink
open HHSection HHResidual HHField Set

variable {B : Budget (Fin 4)} {J a : ℝ} {X : HHHit.Obs}
  {z : Y} {p : ℝ → HHField.State}

/-- The closed output box used at time t. -/
def near (B : Budget (Fin 4)) (p : ℝ → HHField.State) (t : ℝ) (y : HHField.State) :=
  ∀ i, |y i - p t i| ≤ B.bound i t

def over (B : Budget (Fin 4)) (p : ℝ → HHField.State) (P : HHField.State → Prop) :=
  ∀ t ∈ Icc 0 B.h, ∀ y, near B p t y → P y

/-- The final alternative combines a positive velocity margin with
an endpoint test, allowing an initial departure on the section itself. -/
def Classify (J : ℝ) (B : Budget (Fin 4)) (p : ℝ → HHField.State) :=
  over B p (fun y => 9/2 < y 0) ∨
  over B p (fun y => y 0 < 9/2) ∨
  over B p (fun y => HHField.field J y 0 < 0) ∨
  ∃ m, 0 < m ∧ over B p (fun y => m ≤ HHField.field J y 0) ∧
    ((∀ y, near B p 0 y → 9/2 ≤ y 0) ∨ (∀ y, near B p B.h y → y 0 < 9/2))

def raw (X : HHHit.Obs) (z : Y) (t : ℝ) := pack (HHHit.orbit X z t)

theorem raw_voltage (X : HHHit.Obs) (z : Y) (t : ℝ) :
    HHHit.V X (z,t) = raw X z t 0 - 9/2 := by
  change (X (z,t)).1 = (X (z,t)).1 + 9/2 - 9/2
  rw [add_sub_cancel_right]

theorem raw_speed (J : ℝ) (X : HHHit.Obs) (z : Y) (t : ℝ) :
    HHHit.W J X (z,t) = HHField.field J (raw X z t) 0 := by
  rw [raw, ← field_eq]
  rfl

def history (J : ℝ) (X : HHHit.Obs) (z : Y) (a : ℝ) :=
  HHHit.Chain (fun t => HHHit.V X (z,t)) (fun t => HHHit.W J X (z,t)) a

theorem window_near (sol : HHHit.Evolves J X) (hz : z ∈ HH.unionBox D)
    (ha : 0 ≤ a) (stop : a+B.h ≤ 19)
    (g : B.Good) (env : Envelope B p) (pc : Continuous p)
    (init : ∀ i, |raw X z a i - p 0 i| ≤ B.a i)
    (defect : ∀ t ∈ Icc 0 B.h, ∀ i,
      |Budget.correction (fun _ => HHField.field J) p t i| ≤ B.D i)
   
    : ∀ t ∈ Icc a (a+B.h), near B p (t-a) (pack (HHHit.orbit X z t)) := by
  have start : ∀ i, |path X z a 0 i - p 0 i| ≤ B.a i := by
    simpa only [path,raw,add_zero] using init
  have e := window sol hz ha stop g env pc start defect
  intro s hs i
  have h : s-a ∈ Icc 0 B.h := ⟨sub_nonneg.mpr hs.1, by linarith [hs.2]⟩
  simpa only [path,add_sub_cancel] using (e (s-a) h i).1

theorem advance (sol : HHHit.Evolves J X) (hz : z ∈ HH.unionBox D)
    (prior : history J X z a) (stop : a+B.h ≤ 19)
    (g : B.Good) (env : Envelope B p) (pc : Continuous p)
    (init : ∀ i, |raw X z a i - p 0 i| ≤ B.a i)
    (defect : ∀ t ∈ Icc 0 B.h, ∀ i,
      |Budget.correction (fun _ => HHField.field J) p t i| ≤ B.D i)
    (test : Classify J B p) :
    history J X z (a+B.h) ∧ near B p B.h (raw X z (a+B.h)) := by
  have past : HHHit.Chain (fun s => HHHit.V X (z,s)) (fun s => HHHit.W J X (z,s)) a := prior
  have bound (s : ℝ) (hs : s ∈ Icc a (a+B.h)) : near B p (s-a) (raw X z s) :=
    window_near sol hz past.nonneg stop g env pc init defect s hs
  have at0 : near B p 0 (raw X z a) := by
    simpa only [sub_self] using bound a ⟨le_rfl,le_add_of_nonneg_right g.1⟩
  have finish : near B p B.h (raw X z (a+B.h)) :=
    by simpa only [add_sub_cancel_left] using
      bound (a+B.h) ⟨le_add_of_nonneg_right g.1, le_rfl⟩
  have applyAll {P : HHField.State → Prop} (h : over B p P) :
      ∀ s ∈ Icc a (a+B.h), P (raw X z s) :=
    fun s hs => h (s-a) ⟨sub_nonneg.mpr hs.1, by linarith [hs.2]⟩ _ (bound s hs)
  refine ⟨HHHit.Chain.step past (le_add_of_nonneg_right g.1) ?_, finish⟩
  simp only [HHHit.Piece]
  rcases test with above|below|down|⟨m,pos,rise,ends⟩
  · exact Or.inl fun s hs => (raw_voltage X z s).symm ▸ sub_pos.mpr (applyAll above s hs)
  · exact Or.inr (Or.inl fun s hs => (raw_voltage X z s).symm ▸ sub_neg.mpr (applyAll below s hs))
  · exact Or.inr (Or.inr (Or.inl fun s hs => (raw_speed J X z s).symm ▸ applyAll down s hs))
  · refine Or.inr (Or.inr (Or.inr ⟨m,pos,?_,?_⟩))
    · exact fun s hs => (raw_speed J X z s).symm ▸ applyAll rise s hs
    · rcases ends with left|right
      · exact Or.inl ((raw_voltage X z a).symm ▸ sub_nonneg.mpr (left _ at0))
      · exact Or.inr ((raw_voltage X z (a+B.h)).symm ▸ sub_neg.mpr (right _ finish))

/-- Transfer between steps with different approximation centers. -/
theorem transfer {C : Budget (Fin 4)} {q : ℝ → HHField.State}
    (endbox : near B p B.h (raw X z a))
    (join : ∀ i, B.bound i B.h + |p B.h i - q 0 i| ≤ C.a i) :
    ∀ i, |raw X z a i - q 0 i| ≤ C.a i := fun i =>
  (abs_sub_le _ (p B.h i) _).trans ((add_le_add_left (endbox i) _).trans (join i))

end HHLink
#print axioms HHLink.window_near
#print axioms HHLink.advance
#print axioms HHLink.transfer

````


### `formal/HHField.lean`

````lean
<!-- R5 formal/HHField.lean 8259 3ce3f6162ee97dfb036951abe6d59f07b87c79e750fc75a52a135ad0cf404e70 -->
import HHResidual
import HHRates
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.NormNum

/-!
# The four-dimensional field in section-relative units

The coordinate order is u,m,n,h. An entrywise nonnegative majorant of
the matrix below on the trial tube suffices to apply Budget.validate.
-/

noncomputable section
namespace HHField

open Real HHRates HHResidual Set

abbrev State := Fin 4 → ℝ

def am (u : ℝ) := ψ ((25-u)/10)
def bm (u : ℝ) := 4 * exp (-u/18)
def an (u : ℝ) := ψ ((10-u)/10) / 10
def bn (u : ℝ) := exp (-u/80) / 8
def ah (u : ℝ) := 7/100 * exp (-u/20)
def bh (u : ℝ) := logistic ((30-u)/10)

def gate (a b g : ℝ) := a * (1-g) - b*g

def voltage (J : ℝ) (x : State) :=
  J + 120 * (x 1 ^ 3 * x 3 * (115 - x 0)) - 36 * (x 2 ^ 4 * (x 0 + 12))
    + (3/10) * (10613/1000 - x 0)

def field (J : ℝ) (x : State) : State :=
  ![voltage J x, gate (am (x 0)) (bm (x 0)) (x 1),
    gate (an (x 0)) (bn (x 0)) (x 2), gate (ah (x 0)) (bh (x 0)) (x 3)]

def peak (x y : ℝ) := max |x| |y|

theorem peak_left (x y : ℝ) : |x| ≤ peak x y := le_max_left _ _
theorem peak_right (x y : ℝ) : |y| ≤ peak x y := le_max_right _ _
theorem peak_nn (x y : ℝ) : 0 ≤ peak x y := (abs_nonneg x).trans (peak_left x y)

/-- Factorization differences with explicit bounds on the right anchor. -/
theorem product {x y u v X V D E : ℝ} (hx : |x| ≤ X) (hv : |v| ≤ V)
    (d : |x-y| ≤ D) (e : |u-v| ≤ E) : |x*u - y*v| ≤ X*E + V*D := by
  rw [show x*u - y*v = x*(u-v)+v*(x-y) by ring]
  refine (abs_add_le _ _).trans ?_
  rw [abs_mul,abs_mul]
  exact add_le_add (mul_le_mul hx e (abs_nonneg _) ((abs_nonneg x).trans hx))
    (mul_le_mul hv d (abs_nonneg _) ((abs_nonneg v).trans hv))

theorem power (x y : ℝ) (k : ℕ) :
    |x^(k+1) - y^(k+1)| ≤ ((k:ℝ)+1) * peak x y^k * |x-y| := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [pow_succ x (k+1),pow_succ y (k+1)]
    have b : |x^(k+1)| ≤ peak x y^(k+1) := by
      rw [abs_pow]; exact pow_le_pow_left₀ (abs_nonneg _) (peak_left _ _) _
    refine (product b (peak_right x y) ih (le_refl _)).trans ?_
    push_cast
    exact le_of_eq (by ring)

theorem am_lip (u v : ℝ) : |am u - am v| ≤ (1/10) * |u-v| := by
  refine (psi_lip _ _).trans ?_
  rw [show (25-u)/10 - (25-v)/10 = -(u-v)/10 by ring,abs_div,abs_neg]
  norm_num
  exact le_of_eq (by ring)

theorem an_lip (u v : ℝ) : |an u - an v| ≤ (1/100) * |u-v| := by
  rw [an,an,← sub_div,abs_div]
  refine (div_le_div_of_nonneg_right (psi_lip _ _) (abs_nonneg _)).trans ?_
  rw [show (10-u)/10 - (10-v)/10 = -(u-v)/10 by ring,abs_div,abs_neg]
  norm_num
  exact le_of_eq (by ring)

theorem bh_lip (u v : ℝ) : |bh u - bh v| ≤ (1/40) * |u-v| := by
  refine (logistic_lip _ _).trans ?_
  rw [show (30-u)/10 - (30-v)/10 = -(u-v)/10 by ring,abs_div,abs_neg]
  norm_num
  exact le_of_eq (by ring)

theorem decay (u v : ℝ) {c a : ℝ} (hc : 0 < c) (ha : 0 < a) :
    |c * exp (-u/a) - c * exp (-v/a)| ≤
      peak (c * exp (-u/a)) (c * exp (-v/a)) / a * |u-v| := by
  let E := peak (c * exp (-u/a)) (c * exp (-v/a))
  have hu : exp (-u/a) ≤ E/c := (le_div_iff₀ hc).mpr
    (by rw [mul_comm]; exact (le_abs_self _).trans (peak_left _ _))
  have hv : exp (-v/a) ≤ E/c := (le_div_iff₀ hc).mpr
    (by rw [mul_comm]; exact (le_abs_self _).trans (peak_right _ _))
  rw [← mul_sub,abs_mul,abs_of_pos hc]
  refine (mul_le_mul_of_nonneg_left (exp_lip hu hv) hc.le).trans ?_
  rw [show -u/a - -v/a = -(u-v)/a by ring, abs_div,abs_neg,abs_of_pos ha]
  change c * (E/c * (|u-v|/a)) ≤ E/a * |u-v|
  exact le_of_eq (by field_simp)

theorem bm_lip (u v : ℝ) : |bm u - bm v| ≤ peak (bm u) (bm v) / 18 * |u-v| :=
  decay u v (by norm_num) (by norm_num)

theorem bn_lip (u v : ℝ) : |bn u - bn v| ≤ peak (bn u) (bn v) / 80 * |u-v| := by
  rw [bn,bn,show exp (-u/80) / 8 = (1/8) * exp (-u/80) by ring,
    show exp (-v/80) / 8 = (1/8) * exp (-v/80) by ring]
  exact decay u v (by norm_num) (by norm_num)

theorem ah_lip (u v : ℝ) : |ah u - ah v| ≤ peak (ah u) (ah v) / 20 * |u-v| :=
  decay u v (by norm_num) (by norm_num)

/-- Entrywise bounds for one gate equation. No positivity premise on the
gate or clipping to its physical range is required. -/
theorem gate_lip {a b c d A B u v : ℝ} (g k : ℝ) (ha : |a-c| ≤ A * |u-v|)
    (hb : |b-d| ≤ B * |u-v|) :
    |gate a b g - gate c d k| ≤
    (A * |1-k| + B * |k|) * |u-v| + |a+b| * |g-k| := by
  rw [show gate a b g - gate c d k =
    (a-c)*(1-k) - (b-d)*k - (a+b)*(g-k) by unfold gate; ring]
  refine (abs_sub _ _).trans ((add_le_add_left (abs_sub _ _) _).trans ?_)
  rw [abs_mul,abs_mul,abs_mul]
  refine (add_le_add_left (add_le_add (mul_le_mul_of_nonneg_right ha (abs_nonneg _))
    (mul_le_mul_of_nonneg_right hb (abs_nonneg _))) _).trans ?_
  exact le_of_eq (by ring)

end HHField

namespace HHField
open Real HHRates HHResidual Set

def row (x y : State) : State :=
  let m := peak (x 1) (y 1)
  let n := peak (x 2) (y 2)
  let h := peak (x 3) (y 3)
  ![120 * m^3 * h + 36 * n^4 + 3/10,
    360 * m^2 * h * |115-y 0|, 144 * n^3 * |y 0+12|, 120 * m^3 * |115-y 0|]

def matrix (x y : State) : Fin 4 → State :=
  let u := x 0
  let v := y 0
  ![row x y,
    ![(1/10)*|1-y 1| + peak (bm u) (bm v)/18 * |y 1|, |am u + bm u|, 0, 0],
    ![(1/100)*|1-y 2| + peak (bn u) (bn v)/80 * |y 2|, 0, |an u + bn u|, 0],
    ![peak (ah u) (ah v)/20 * |1-y 3| + (1/40)*|y 3|, 0, 0, |ah u + bh u|]]

theorem voltage_lip (J : ℝ) (x y : State) :
    |voltage J x - voltage J y| ≤ ∑ j, row x y j * |x j - y j| := by
  let M := peak (x 1) (y 1)
  let N := peak (x 2) (y 2)
  let H := peak (x 3) (y 3)
  have m3 : |x 1 ^ 3| ≤ M^3 := by
    rw [abs_pow]; exact pow_le_pow_left₀ (abs_nonneg _) (peak_left _ _) _
  have n4 : |x 2 ^ 4| ≤ N^4 := by
    rw [abs_pow]; exact pow_le_pow_left₀ (abs_nonneg _) (peak_left _ _) _
  have cond : |x 1 ^ 3 * x 3| ≤ M^3 * H := by
    rw [abs_mul]
    exact mul_le_mul m3 (peak_left _ _) (abs_nonneg _) ((abs_nonneg _).trans m3)
  have da := product m3 (peak_right (x 3) (y 3)) (power (x 1) (y 1) 2)
    (le_refl |x 3-y 3|)
  have du : |115-x 0-(115-y 0)| ≤ |x 0-y 0| := by rw [sub_sub_sub_cancel_left,abs_sub_comm]
  have dv : |x 0+12-(y 0+12)| ≤ |x 0-y 0| := by rw [add_sub_add_right_eq_sub]
  have na := product cond (le_refl |115-y 0|) da du
  have ka := product n4 (le_refl |y 0+12|) (power (x 2) (y 2) 3) dv
  let A := fun z : State => z 1 ^ 3 * z 3 * (115-z 0)
  let K := fun z : State => z 2 ^ 4 * (z 0+12)
  have eq : voltage J x - voltage J y =
      (120 * (A x-A y) - 36 * (K x-K y)) - (3/10) * (x 0-y 0) := by
    unfold A K voltage
    ring
  rw [eq,Fin.sum_univ_four]
  refine (abs_sub _ _).trans ((add_le_add_left (abs_sub _ _) _).trans ?_)
  rw [abs_mul,abs_mul,abs_mul,abs_of_pos (show (0:ℝ)<120 by norm_num),
    abs_of_pos (show (0:ℝ)<36 by norm_num),abs_of_pos (show (0:ℝ)<3/10 by norm_num)]
  refine (add_le_add_left (add_le_add (mul_le_mul_of_nonneg_left na (by norm_num))
    (mul_le_mul_of_nonneg_left ka (by norm_num))) _).trans ?_
  simp [row,M,N,H]
  exact le_of_eq (by ring)

theorem lipschitz (J : ℝ) (x y : State) (i : Fin 4) :
    |field J x i - field J y i| ≤ ∑ j, matrix x y i j * |x j - y j| := by
  fin_cases i
  · exact voltage_lip J x y
  · rw [Fin.sum_univ_four]
    simpa [field,matrix] using gate_lip (x 1) (y 1) (am_lip (x 0) (y 0)) (bm_lip (x 0) (y 0))
  · rw [Fin.sum_univ_four]
    simpa [field,matrix] using gate_lip (x 2) (y 2) (an_lip (x 0) (y 0)) (bn_lip (x 0) (y 0))
  · rw [Fin.sum_univ_four]
    simpa [field,matrix] using gate_lip (x 3) (y 3) (ah_lip (x 0) (y 0)) (bh_lip (x 0) (y 0))

/-- A bound over the tube used to discharge the comparison hypothesis.
If a scaled time variable is used, scale the field and matrix together. -/
def Majorizes (B : Budget (Fin 4)) (p : ℝ → State) :=
  ∀ t ∈ Ioo 0 B.h, ∀ y, B.tube y (p t) → ∀ i j, matrix y (p t) i j ≤ B.L i j

theorem local_bound {B : Budget (Fin 4)} {p : ℝ → State} (J : ℝ) (maj : Majorizes B p) :
    B.Local (fun _ => field J) p := by
  intro t ht y hy i
  exact (lipschitz J y (p t) i).trans (Finset.sum_le_sum fun j _ =>
    mul_le_mul_of_nonneg_right (maj t ht y hy i j) (abs_nonneg _))

end HHField
#print axioms HHField.local_bound

````


### `formal/HHIntegral.lean`

````lean
<!-- R5 formal/HHIntegral.lean 5129 a1f6a850aab822f9df3379cd36df9c876245384ec8101818029adcb09cf10c37 -->
import HHField
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus

/-!
# From an integrated polynomial defect to a validated Hodgkin–Huxley step

The path need only be continuous. No differentiation of numerical
remainder bounds occurs. A position-dependent rate envelope is allowed.
-/

noncomputable section
open Set
namespace HHResidual.Budget

variable {ι : Type*} [Fintype ι] {B : Budget ι} {x p : ℝ → ι → ℝ}
  {F : ℝ → (ι → ℝ) → ι → ℝ}

/-- In the integrated case use zero derivative defect and a bound on this
correction, which is the negative of the integrated residual. -/
def correction (F : ℝ → (ι → ℝ) → ι → ℝ) (p : ℝ → ι → ℝ) (t : ℝ) (i : ι) :=
  (p 0 i + ∫ s in (0:ℝ)..t, F s (p s) i) - p t i

theorem integrated (g : B.Good) (localF : B.Local F p)
    (xc : ∀ i, ContinuousOn (fun t => x t i) (Icc 0 B.h))
    (pc : ∀ i, ContinuousOn (fun t => p t i) (Icc 0 B.h))
    (fc : ∀ i, Continuous (fun t => F t (p t) i))
    (ode : ∀ t ∈ Ioo 0 B.h, ∀ i, HasDerivAt (fun s => x s i) (F t (x t) i) t)
    (init : ∀ i, |x 0 i - p 0 i| ≤ B.a i)
    (defect : ∀ t ∈ Icc 0 B.h, ∀ i, |correction F p t i| ≤ B.D i) :
    ∀ t ∈ Icc 0 B.h, ∀ i, |x t i - p t i| ≤ B.bound i t ∧ B.bound i t < B.r i := by
  have h (i : ι) (t : ℝ) :
      HasDerivAt (fun v => p 0 i + ∫ s in (0:ℝ)..v, F s (p s) i) (F t (p t) i) t :=
    (intervalIntegral.integral_hasDerivAt_right ((fc i).intervalIntegrable 0 t)
      ((fc i).stronglyMeasurableAtFilter _ _) (fc i).continuousAt).const_add _
  refine validate g localF (q := fun t => F t (p t)) xc pc ?_ ode ?_ ?_ defect ?_
  · intro i
    exact (show ContinuousOn (fun v => p 0 i + ∫ s in (0:ℝ)..v, F s (p s) i)
      (Icc 0 B.h) from fun t _ => (h i t).continuousAt.continuousWithinAt).sub (pc i)
  · intro t _ i
    exact (h i t).congr_of_eventuallyEq
      (Filter.Eventually.of_forall fun u => add_sub_cancel (p u i) _)
  · intro i
    simpa [correction] using init i
  · intro t _ i
    simpa using (g.2 i).2.2.1

end HHResidual.Budget

namespace HHField
open HHResidual

/-- Separate slopes for the six rates. These can be smaller on a short
voltage interval than the global activation and logistic estimates. -/
structure Slopes where
  ma : ℝ
  mb : ℝ
  na : ℝ
  nb : ℝ
  ha : ℝ
  hb : ℝ

def Slopes.Covers (s : Slopes) (u v : ℝ) :=
  |am u - am v| ≤ s.ma * |u-v| ∧ |bm u - bm v| ≤ s.mb * |u-v| ∧
  |an u - an v| ≤ s.na * |u-v| ∧ |bn u - bn v| ≤ s.nb * |u-v| ∧
  |ah u - ah v| ≤ s.ha * |u-v| ∧ |bh u - bh v| ≤ s.hb * |u-v|

def Slopes.rows (s : Slopes) (x y : State) : Fin 4 → State :=
  let u := x 0
  ![row x y,
    ![s.ma * |1-y 1| + s.mb * |y 1|, |am u + bm u|, 0, 0],
    ![s.na * |1-y 2| + s.nb * |y 2|, 0, |an u + bn u|, 0],
    ![s.ha * |1-y 3| + s.hb * |y 3|, 0, 0, |ah u + bh u|]]

theorem lip_of_slopes (J : ℝ) (x y : State) (i : Fin 4) {s : Slopes}
    (h : s.Covers (x 0) (y 0)) :
    |field J x i - field J y i| ≤ ∑ j, s.rows x y i j * |x j - y j| := by
  obtain ⟨a,b,c,d,e,f⟩ := h
  fin_cases i
  · exact voltage_lip J x y
  · rw [Fin.sum_univ_four]
    simpa [field,Slopes.rows] using gate_lip (x 1) (y 1) a b
  · rw [Fin.sum_univ_four]
    simpa [field,Slopes.rows] using gate_lip (x 2) (y 2) c d
  · rw [Fin.sum_univ_four]
    simpa [field,Slopes.rows] using gate_lip (x 3) (y 3) e f

def Envelope (B : Budget (Fin 4)) (p : ℝ → State) :=
  ∀ t ∈ Ioo 0 B.h, ∀ y, B.tube y (p t) →
    ∃ s : Slopes, s.Covers (y 0) (p t 0) ∧ ∀ i j, s.rows y (p t) i j ≤ B.L i j

variable {B : Budget (Fin 4)} {x p : ℝ → State} {J : ℝ}

theorem envelope_of_majorizes (maj : Majorizes B p) : Envelope B p := by
  intro t ht y hy
  let u := y 0
  let v := p t 0
  exact ⟨⟨1/10, peak (bm u) (bm v) / 18, 1/100, peak (bn u) (bn v) / 80,
    peak (ah u) (ah v) / 20, 1/40⟩,
    ⟨am_lip u v, bm_lip u v, an_lip u v, bn_lip u v, ah_lip u v, bh_lip u v⟩,
    maj t ht y hy⟩

theorem local_of_envelope (J : ℝ) (env : Envelope B p) : B.Local (fun _ => field J) p := by
  intro t ht y hy i
  obtain ⟨s,h,sup⟩ := env t ht y hy
  exact (lip_of_slopes J y (p t) i h).trans (Finset.sum_le_sum fun j _ =>
    mul_le_mul_of_nonneg_right (sup i j) (abs_nonneg _))

/-- The final statement uses physical time, in ms. -/
theorem integrated_HH (g : B.Good) (env : Envelope B p)
    (xc : ∀ i, ContinuousOn (fun t => x t i) (Icc 0 B.h))
    (pc : ∀ i, ContinuousOn (fun t => p t i) (Icc 0 B.h))
    (fc : ∀ i, Continuous (fun t => field J (p t) i))
    (ode : ∀ t ∈ Ioo 0 B.h, ∀ i, HasDerivAt (fun s => x s i) (field J (x t) i) t)
    (init : ∀ i, |x 0 i - p 0 i| ≤ B.a i)
    (defect : ∀ t ∈ Icc 0 B.h, ∀ i, |Budget.correction (fun _ => field J) p t i| ≤ B.D i) :
    ∀ t ∈ Icc 0 B.h, ∀ i, |x t i - p t i| ≤ B.bound i t ∧ B.bound i t < B.r i :=
  Budget.integrated g (local_of_envelope J env) xc pc fc ode init defect

end HHField
#print axioms HHResidual.Budget.integrated
#print axioms HHField.envelope_of_majorizes
#print axioms HHField.integrated_HH

````


### `formal/HHLink.lean`

````lean
<!-- R5 formal/HHLink.lean 3501 51c47791cc427a3fdcfd3e74cf67ea3922472fdeddb80e33a3a5bf0e8845a123 -->
import HHIntegral
import Segment

/-!
# Reconcile the two coordinate representations and apply the residual
criterion on a shifted time window to the physical solution in Segment.
-/

noncomputable section
namespace HHLink
open Set HHSection HHResidual HHField

def pack (z : HHHit.State) : HHField.State := ![z.1, z.2.1, z.2.2.1, z.2.2.2]

def unpack (y : HHField.State) : HHHit.State := (y 0, y 1, y 2, y 3)

theorem pack_unpack (y : HHField.State) : pack (unpack y) = y := by
  funext i
  fin_cases i <;> rfl

theorem unpack_pack (z : HHHit.State) : unpack (pack z) = z := rfl

theorem field_eq (J : ℝ) (z : HHHit.State) :
    pack (HHHit.field J z) = HHField.field J (pack z) := by
  funext i
  fin_cases i <;>
    simp [pack,HHHit.field,HHHit.drive,HHField.field,voltage,gate,am,an,ah,bm,bn,bh,
      HHRates.logistic,HHHit.psi,HHRates.ψ,div_eq_mul_inv] <;> ring

theorem components {f : ℝ → HHHit.State} {u : HHHit.State} {t : ℝ}
    (d : HasDerivAt f u t) (i : Fin 4) :
    HasDerivAt (fun s => pack (f s) i) (pack u i) t := by
  fin_cases i
  · simpa [pack] using d.hasFDerivAt.fst.hasDerivAt
  · simpa [pack] using d.hasFDerivAt.snd.fst.hasDerivAt
  · simpa [pack] using d.hasFDerivAt.snd.snd.fst.hasDerivAt
  · simpa [pack] using d.hasFDerivAt.snd.snd.snd.hasDerivAt

theorem continuous_force (J : ℝ) {p : ℝ → HHField.State} (pc : Continuous p) (i : Fin 4) :
    Continuous (fun t => HHField.field J (p t) i) := by
  have unpackC : Continuous (fun t => unpack (p t)) :=
    ((continuous_apply 0).comp pc).prodMk (((continuous_apply 1).comp pc).prodMk
      (((continuous_apply 2).comp pc).prodMk ((continuous_apply 3).comp pc)))
  have obs := (HHHit.field_C1 J).continuous.comp unpackC
  have pk : Continuous (fun t => pack (HHHit.field J (unpack (p t))) i) := by
    fin_cases i
    · exact obs.fst
    · exact obs.snd.fst
    · exact obs.snd.snd.fst
    · exact obs.snd.snd.snd
  simpa only [field_eq,pack_unpack] using pk

def path (X : HHHit.Obs) (z : Y) (a t : ℝ) := pack (HHHit.orbit X z (a+t))

variable {B : Budget (Fin 4)} {J a : ℝ} {X : HHHit.Obs}
  {z : Y} {p : ℝ → HHField.State}

/-- At any time origin a, the output of the residual test concerns the
same physical trajectory used by the first-return argument. The solution,
local rate majorants and the arithmetic evaluation of the residual are inputs. -/
theorem window (sol : HHHit.Evolves J X) (hz : z ∈ HH.unionBox D)
    (ha : 0 ≤ a) (stop : a+B.h ≤ 19)
    (g : B.Good) (env : Envelope B p) (pc : Continuous p)
    (init : ∀ i, |path X z a 0 i - p 0 i| ≤ B.a i)
    (defect : ∀ t ∈ Icc 0 B.h, ∀ i,
      |Budget.correction (fun _ => HHField.field J) p t i| ≤ B.D i) :
    ∀ t ∈ Icc 0 B.h, ∀ i,
      |path X z a t i - p t i| ≤ B.bound i t ∧ B.bound i t < B.r i := by
  have ode (t : ℝ) (ht : t ∈ Icc 0 B.h) (i : Fin 4) :
      HasDerivAt (fun s => path X z a s i) (HHField.field J (path X z a t) i) t := by
    have hd := components (sol.solves z hz (a+t)
      ⟨add_nonneg ha ht.1, (add_le_add_right ht.2 a).trans stop⟩) i
    have der := hd.comp t ((hasDerivAt_id' t).const_add a)
    simpa only [field_eq,mul_one,Function.comp_def,path] using der
  exact integrated_HH g env
    (fun i t ht => (ode t ht i).continuousAt.continuousWithinAt)
    (fun i => ((continuous_apply i).comp pc).continuousOn)
    (continuous_force J pc) (fun t ht => ode t ⟨ht.1.le,ht.2.le⟩) init defect

end HHLink
#print axioms HHLink.field_eq
#print axioms HHLink.window

````


### `formal/HHRates.lean`

````lean
<!-- R5 formal/HHRates.lean 4984 41a0b825b839ba4fe855a4877c14d883ef4abe3038bb6bea05c0116cc618dfb6 -->
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Scalar bounds for the Hodgkin–Huxley rates

The removable singularities are handled globally, including intervals
straddling zero. Only elementary real inequalities are used for ψ.
-/

noncomputable section
namespace HHRates
open Real Set

def ψ (x : ℝ) : ℝ := if x = 0 then 1 else x / (exp x - 1)

theorem tangent (x y : ℝ) : (x-y+1)*exp y ≤ exp x :=
  (le_div_iff₀ (exp_pos y)).mp (by rw [← exp_sub]; exact add_one_le_exp _)

theorem psi_pos (x : ℝ) : 0 < ψ x := by
  rcases lt_trichotomy x 0 with h | h | h
  · rw [ψ,if_neg h.ne]
    exact div_pos_of_neg_of_neg h (sub_neg.mpr (exp_lt_one_iff.mpr h))
  · rw [h,ψ,if_pos rfl]; exact one_pos
  · rw [ψ,if_neg h.ne']
    exact div_pos h (sub_pos.mpr (one_lt_exp_iff.mpr h))

theorem psi_ne {x : ℝ} (hx : x ≠ 0) : ψ x = x / (exp x - 1) := if_neg hx

theorem psi_anti : Antitone ψ := by
  intro x y h
  rcases lt_trichotomy x 0 with hx | hx | hx
  · have hx' := sub_neg.mpr (exp_lt_one_iff.mpr hx)
    rw [psi_ne hx.ne]
    rcases lt_trichotomy y 0 with hy | hy | hy
    · have hy' := sub_neg.mpr (exp_lt_one_iff.mpr hy)
      rw [psi_ne hy.ne,div_le_iff_of_neg hy',div_mul_eq_mul_div,div_le_iff_of_neg hx']
      have a := mul_le_mul_of_nonpos_left (tangent x y) hy.le
      have b := mul_le_mul_of_nonneg_left (tangent 0 y) (sub_nonneg.mpr h)
      rw [exp_zero] at b
      linarith only [a,b]
    · rw [hy,ψ,if_pos rfl,le_div_iff_of_neg hx']
      linarith [add_one_le_exp x]
    · refine le_trans (b := 1) ?_ ?_
      · rw [ψ,if_neg hy.ne',div_le_iff₀ (sub_pos.mpr (one_lt_exp_iff.mpr hy))]
        linarith [add_one_le_exp y]
      · rw [le_div_iff_of_neg hx']; linarith [add_one_le_exp x]
  · subst x
    rcases h.eq_or_lt with hy | hy
    · exact le_of_eq (congrArg ψ hy.symm)
    · rw [show ψ 0 = 1 from if_pos rfl,psi_ne hy.ne',div_le_iff₀ (sub_pos.mpr (one_lt_exp_iff.mpr hy))]
      linarith [add_one_le_exp y]
  · have hy := hx.trans_le h
    have hx' := sub_pos.mpr (one_lt_exp_iff.mpr hx)
    have hy' := sub_pos.mpr (one_lt_exp_iff.mpr hy)
    rw [psi_ne hx.ne',psi_ne hy.ne',div_le_iff₀ hy',div_mul_eq_mul_div,le_div_iff₀ hx']
    have a := mul_le_mul_of_nonneg_left (tangent y x) hx.le
    have b := mul_le_mul_of_nonneg_left (tangent 0 x) (sub_nonneg.mpr h)
    rw [exp_zero] at b
    linarith only [a,b]

theorem psi_flip (x : ℝ) : ψ (-x) = ψ x + x := by
  by_cases h : x = 0
  · simp [h]
  have nx : exp x - 1 ≠ 0 := sub_ne_zero.mpr (by
    intro e
    exact h (exp_injective (e.trans exp_zero.symm)))
  have ex := (exp_pos x).ne'
  rw [ψ,if_neg (neg_ne_zero.mpr h),ψ,if_neg h,exp_neg,
    show (exp x)⁻¹ - 1 = -(exp x - 1) / exp x by field_simp; ring]
  field_simp
  ring

theorem psi_lip (x y : ℝ) : |ψ x - ψ y| ≤ |x-y| := by
  have order (u v : ℝ) (huv : u ≤ v) : |ψ u - ψ v| ≤ |u-v| := by
    have b := psi_anti (neg_le_neg huv)
    rw [psi_flip,psi_flip] at b
    rw [abs_of_nonneg (sub_nonneg.mpr (psi_anti huv)),abs_of_nonpos (sub_nonpos.mpr huv)]
    linarith
  rcases le_total x y with h|h
  · exact order x y h
  · rw [abs_sub_comm,abs_sub_comm x y]
    exact order y x h

theorem exp_lip {x y E : ℝ} (hx : exp x ≤ E) (hy : exp y ≤ E) :
    |exp x - exp y| ≤ E * |x-y| := by
  have a := mul_le_mul_of_nonneg_left (le_abs_self (x-y)) (exp_pos x).le
  have b := mul_le_mul_of_nonneg_left (neg_le_abs (x-y)) (exp_pos y).le
  have c := mul_le_mul_of_nonneg_right hx (abs_nonneg (x-y))
  have d := mul_le_mul_of_nonneg_right hy (abs_nonneg (x-y))
  exact abs_sub_le_iff.mpr ⟨by linarith [tangent y x],by linarith [tangent x y]⟩

def logistic (x : ℝ) := (1 + exp x)⁻¹

theorem logistic_lip (x y : ℝ) : |logistic x - logistic y| ≤ (1/4) * |x-y| := by
  let g := fun z : ℝ => -(exp z) / (1 + exp z)^2
  have d (z : ℝ) : HasDerivAt logistic (g z) z :=
    ((hasDerivAt_exp z).const_add 1).inv (by dsimp; positivity)
  have c : Continuous logistic := continuous_iff_continuousAt.mpr fun z => (d z).continuousAt
  have order (u v : ℝ) (lt : u < v) : |logistic v - logistic u| ≤ (1/4) * |v-u| := by
    obtain ⟨z,_,e⟩ := exists_hasDerivAt_eq_slope logistic g lt c.continuousOn (fun z _ => d z)
    have b : |g z| ≤ 1/4 := by
      unfold g
      rw [abs_div,abs_neg,abs_of_pos (exp_pos z),abs_of_pos (by positivity),
        div_le_iff₀ (by positivity)]
      linarith [sq_nonneg (exp z - 1)]
    rw [eq_div_iff (sub_pos.mpr lt).ne'] at e
    rw [← e,abs_mul]
    exact mul_le_mul_of_nonneg_right b (abs_nonneg _)
  rcases lt_trichotomy x y with h|h|h
  · rw [abs_sub_comm,abs_sub_comm x y]; exact order x y h
  · simp [h]
  · exact order y x h

end HHRates
#print axioms HHRates.psi_lip
#print axioms HHRates.logistic_lip

````


### `formal/HHResidual.lean`

````lean
<!-- R5 formal/HHResidual.lean 6123 773068868965270131ee76d23465237b59bc5cdecfa459d99e73839b556c57fb -->
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Tactic.Linarith

/-!
# A posteriori validation with independent coordinate budgets

The approximate path can carry a bounded correction d. If p + d has
derivative F(t,p) exactly, then d is an integrated residual. Taking d = 0
instead gives the usual derivative residual. Both errors may coexist.
-/

noncomputable section
namespace HHResidual
open Set

variable {ι : Type*} [Fintype ι]

/-- All times in the calculation run from zero to h. A change of variables
can put the physical derivative factor into F. -/
structure Budget (ι : Type*) where
  h : ℝ
  a : ι → ℝ
  D : ι → ℝ
  ε : ι → ℝ
  L : ι → ι → ℝ
  r : ι → ℝ

namespace Budget

variable {B : Budget ι} {x p d : ℝ → ι → ℝ} {F : ℝ → (ι → ℝ) → ι → ℝ}

def drift (B : Budget ι) (i : ι) := B.ε i + ∑ j, B.L i j * B.r j

def bound (B : Budget ι) (i : ι) (t : ℝ) := B.a i + B.D i + t * B.drift i

def Good (B : Budget ι) : Prop :=
  0 ≤ B.h ∧ ∀ i, 0 ≤ B.a i ∧ 0 ≤ B.D i ∧ 0 ≤ B.ε i ∧ 0 < B.r i ∧
    (∀ j, 0 ≤ B.L i j) ∧ B.bound i B.h < B.r i

def tube (B : Budget ι) (y z : ι → ℝ) := ∀ j, |y j - z j| < B.r j

/-- Only comparisons with the reference path are required. -/
def Local (B : Budget ι) (F : ℝ → (ι → ℝ) → ι → ℝ) (p : ℝ → ι → ℝ) :=
  ∀ t ∈ Ioo 0 B.h, ∀ y, B.tube y (p t) → ∀ i,
    |F t y i - F t (p t) i| ≤ ∑ j, B.L i j * |y j - p t j|

theorem drift_nonneg (g : B.Good) (i : ι) : 0 ≤ B.drift i := by
  exact add_nonneg (g.2 i).2.2.1 (Finset.sum_nonneg fun j _ =>
    mul_nonneg ((g.2 i).2.2.2.2.1 j) (g.2 j).2.2.2.1.le)

theorem in_budget (g : B.Good) (i : ι) {t : ℝ} (ht : t ∈ Icc 0 B.h) :
    B.bound i t < B.r i := by
  exact lt_of_le_of_lt (add_le_add_right (mul_le_mul_of_nonneg_right ht.2
    (drift_nonneg g i)) _) (g.2 i).2.2.2.2.2

/-- First exit for the corrected path error z. Its initial discrepancy is
bounded by a, the uncorrected error differs by at most D, and the
derivative bound is needed only up to the first possible exit. -/
theorem comparison (g : B.Good) {z z' : ℝ → ι → ℝ}
    (ec : ∀ i, ContinuousOn (fun t => x t i - p t i) (Icc 0 B.h))
    (zc : ∀ i, ContinuousOn (fun t => z t i) (Icc 0 B.h))
    (zd : ∀ t ∈ Ioo 0 B.h, ∀ i, HasDerivAt (fun s => z s i) (z' t i) t)
    (init : ∀ i, |z 0 i| ≤ B.a i)
    (close : ∀ t ∈ Icc 0 B.h, ∀ i, |(x t i - p t i) - z t i| ≤ B.D i)
    (slope : ∀ s ∈ Ioo 0 B.h, B.tube (x s) (p s) → ∀ i, |z' s i| ≤ B.drift i) :
    ∀ t ∈ Icc 0 B.h, ∀ i, |x t i - p t i| ≤ B.bound i t ∧ B.bound i t < B.r i := by
  have before (t : ℝ) (ht : t ∈ Icc 0 B.h)
      (prior : ∀ s ∈ Ioo 0 t, B.tube (x s) (p s)) (i : ι) :
      |x t i - p t i| ≤ B.bound i t := by
    have change : |z t i - z 0 i| ≤ t * B.drift i := by
      rcases lt_or_eq_of_le ht.1 with pos | eq
      · obtain ⟨s,hs,der⟩ := exists_hasDerivAt_eq_slope (fun w => z w i)
          (fun w => z' w i) pos ((zc i).mono (Icc_subset_Icc_right ht.2))
          (fun w hw => zd w ⟨hw.1,hw.2.trans_le ht.2⟩ i)
        rw [sub_zero,eq_div_iff pos.ne'] at der
        rw [← der,abs_mul,abs_of_pos pos,mul_comm]
        exact mul_le_mul_of_nonneg_left
          (slope s ⟨hs.1,hs.2.trans_le ht.2⟩ (prior s hs) i) pos.le
      · rw [← eq]; simp
    have h := abs_sub_le (x t i - p t i) (z t i) 0
    have k := abs_sub_le (z t i) (z 0 i) 0
    rw [sub_zero,sub_zero] at h k
    unfold bound
    linarith [init i, close t ht i]
  let bad := ⋃ i, {s : ℝ | s ∈ Icc 0 B.h ∧ B.r i ≤ |x s i - p s i|}
  have compact : IsCompact bad := by
    apply isCompact_Icc.of_isClosed_subset
      (isClosed_iUnion_of_finite fun i => isClosed_Icc.isClosed_le continuousOn_const (ec i).abs)
    intro s hs
    obtain ⟨_,hs'⟩ := mem_iUnion.mp hs
    exact hs'.1
  have safe (s : ℝ) (hs : s ∈ Icc 0 B.h) : B.tube (x s) (p s) := by
    intro i
    by_contra! e
    obtain ⟨t,least⟩ := compact.exists_isLeast ⟨s,mem_iUnion.mpr ⟨i,hs,e⟩⟩
    obtain ⟨j,ht,hj⟩ := mem_iUnion.mp least.1
    have prior : ∀ u ∈ Ioo 0 t, B.tube (x u) (p u) := by
      intro u hu k
      by_contra! he
      exact hu.2.not_ge (least.2 (mem_iUnion.mpr ⟨k,⟨hu.1.le,hu.2.le.trans ht.2⟩,he⟩))
    exact (in_budget g j ht).not_ge (hj.trans (before t ht prior j))
  exact fun t ht i => ⟨before t ht (fun s hs => safe s ⟨hs.1.le,hs.2.le.trans ht.2⟩) i,
    in_budget g i ht⟩

/-- Soundness of the componentwise residual test. The true solution is
required to exist and solve the equation on the interior of the step. -/
theorem validate (g : B.Good) (localF : B.Local F p) {q : ℝ → ι → ℝ}
    (xc : ∀ i, ContinuousOn (fun t => x t i) (Icc 0 B.h))
    (pc : ∀ i, ContinuousOn (fun t => p t i) (Icc 0 B.h))
    (dc : ∀ i, ContinuousOn (fun t => d t i) (Icc 0 B.h))
    (ode : ∀ t ∈ Ioo 0 B.h, ∀ i, HasDerivAt (fun s => x s i) (F t (x t) i) t)
    (approx : ∀ t ∈ Ioo 0 B.h, ∀ i, HasDerivAt (fun s => p s i + d s i) (q t i) t)
    (init : ∀ i, |x 0 i - (p 0 i + d 0 i)| ≤ B.a i)
    (correction : ∀ t ∈ Icc 0 B.h, ∀ i, |d t i| ≤ B.D i)
    (defect : ∀ t ∈ Ioo 0 B.h, ∀ i, |F t (p t) i - q t i| ≤ B.ε i) :
    ∀ t ∈ Icc 0 B.h, ∀ i, |x t i - p t i| ≤ B.bound i t ∧ B.bound i t < B.r i := by
  refine comparison (x := x) (p := p) g
    (z := fun t i => x t i - (p t i + d t i)) (z' := fun t i => F t (x t) i - q t i)
    (fun i => (xc i).sub (pc i)) (fun i => (xc i).sub ((pc i).add (dc i)))
    (fun t ht i => (ode t ht i).sub (approx t ht i)) init ?_ ?_
  · intro t ht i
    rw [sub_sub_sub_cancel_left,add_sub_cancel_left]
    exact correction t ht i
  · intro t ht near i
    refine (abs_sub_le _ (F t (p t) i) _).trans ?_
    rw [drift,add_comm (B.ε i)]
    refine add_le_add ((localF t ht (x t) near i).trans ?_) (defect t ht i)
    exact Finset.sum_le_sum fun j _ => mul_le_mul_of_nonneg_left (near j).le ((g.2 i).2.2.2.2.1 j)

end Budget
end HHResidual
#print axioms HHResidual.Budget.validate

````


### `formal/HHStep.lean`

````lean
<!-- R5 formal/HHStep.lean 7465 35373fbf419d70979481542ac95cf5e54b9c2b9f5ae267513264154ad153ea23 -->
import Mathlib.Analysis.Calculus.Taylor
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
# A finite-dimensional Taylor step with a self-validating tube

Each coordinate has its own polynomial, coefficient errors and remainder
allowance. The derivative bound only needs to hold while all coordinates
are inside the proposed open tube. The first-exit argument proves the tube
and the polynomial approximation on every intermediate time, including
both endpoints. Smoothness on the step and correctness of the supplied
derivative and coefficient bounds are assumptions.
-/

noncomputable section
namespace HHStep
open Set
open scoped Nat Interval

def series (p : ℕ → ℝ) (n : ℕ) (t : ℝ) : ℝ :=
  ∑ k ∈ Finset.range (n+1), p k * t^k

def coeff (f : ℝ → ℝ) (s : ℝ) (k : ℕ) : ℝ :=
  iteratedDeriv k f s / (k ! : ℝ)

def base (c : ℝ) (k : ℕ) : ℝ := if k = 0 then c else 0

theorem series_base (c t : ℝ) (n : ℕ) : series (base c) n t = c := by
  simp [series,base]

theorem series_zero (p : ℕ → ℝ) (n : ℕ) : series p n 0 = p 0 := by
  rw [series, Finset.sum_range_succ']
  simp

theorem initial_jet {t : ℝ} {n : ℕ} {f : ℝ → ℝ} (ht : 0 < t)
    (hs : ContDiffAt ℝ (n + 1) f 0) :
    taylorWithinEval f n (uIcc 0 t) 0 t = series (coeff f 0) n t := by
  rw [taylor_within_apply,series]
  apply Finset.sum_congr rfl
  intro k hk
  have le : k ≤ n + 1 := (Finset.mem_range.mp hk).le
  have sm : ContDiffAt ℝ k f 0 := hs.of_le (by exact_mod_cast le)
  rw [iteratedDerivWithin_eq_iteratedDeriv (uniqueDiffOn_uIcc ht.ne) sm left_mem_uIcc,
    smul_eq_mul,sub_zero,coeff]
  ring

/-- The error caused by intervals on the Taylor coefficients. -/
theorem series_error {p q r : ℕ → ℝ} {n : ℕ} {t h : ℝ} (ht : t ∈ Icc 0 h)
    (b : ∀ k ≤ n, |p k - q k| ≤ r k) :
    |series p n t - series q n t| ≤ series r n h := by
  rw [series,series,← Finset.sum_sub_distrib,series]
  refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun k hk => ?_)
  have b' := b k (Nat.le_of_lt_succ (Finset.mem_range.mp hk))
  rw [← sub_mul, abs_mul, abs_of_nonneg (pow_nonneg ht.1 k)]
  exact mul_le_mul b' (pow_le_pow_left₀ ht.1 ht.2 k) (pow_nonneg ht.1 k)
    ((abs_nonneg _).trans b')

theorem series_mono {p : ℕ → ℝ} {n : ℕ} {t h : ℝ} (ht : t ∈ Icc 0 h)
    (b : ∀ k ≤ n, 0 ≤ p k) : series p n t ≤ series p n h := by
  exact Finset.sum_le_sum fun k hk => mul_le_mul_of_nonneg_left
    (pow_le_pow_left₀ ht.1 ht.2 k) (b k (Nat.le_of_lt_succ (Finset.mem_range.mp hk)))

/-- Lagrange's formula only needs the last derivative bound on the
open time interval. This is what permits a noncircular first-exit argument. -/
theorem scalar {f : ℝ → ℝ} {n : ℕ} {t h M : ℝ} {p r : ℕ → ℝ}
    (sm : ∀ s ∈ Icc 0 h, ContDiffAt ℝ (n + 1) f s)
    (b : ∀ k ≤ n, |coeff f 0 k - p k| ≤ r k) (ht : t ∈ Icc 0 h)
    (last : ∀ s ∈ Ioo 0 t, |coeff f s (n+1)| ≤ M) :
    |f t - series p n t| ≤ series r n t + M * t^(n+1) := by
  have rem : |f t - series (coeff f 0) n t| ≤ M * t^(n+1) := by
    rcases lt_or_eq_of_le ht.1 with pos | eq
    · have hf : ContDiffOn ℝ (n+1) f (uIcc 0 t) := by
        rw [uIcc_of_le ht.1]
        exact fun s hs => (sm s ⟨hs.1,hs.2.trans ht.2⟩).contDiffWithinAt
      obtain ⟨s,hs,eq⟩ := taylor_mean_remainder_lagrange_iteratedDeriv pos.ne hf
      rw [uIoo_of_lt pos] at hs
      rw [initial_jet pos (sm 0 ⟨le_rfl,ht.1.trans ht.2⟩), sub_zero] at eq
      rw [eq,mul_div_right_comm,abs_mul,abs_of_nonneg (pow_nonneg ht.1 _)]
      exact mul_le_mul_of_nonneg_right (last s hs) (pow_nonneg ht.1 _)
    · rw [← eq,series_zero]
      simp [coeff]
  refine (abs_sub_le _ (series (coeff f 0) n t) _).trans ?_
  rw [add_comm (series r n t)]
  exact add_le_add rem (series_error ⟨ht.1,le_rfl⟩ b)

variable {ι : Type*} [Finite ι]

/-- The data for a single step, with coordinate and degree dependent bounds. -/
structure Box (ι : Type*) where
  n : ℕ
  h : ℝ
  center : ι → ℝ
  rad : ι → ℝ
  p : ι → ℕ → ℝ
  r : ι → ℕ → ℝ
  M : ι → ℝ

namespace Box
variable {B : Box ι} {x : ι → ℝ → ℝ}

def inside (B : Box ι) (x : ι → ℝ → ℝ) (t : ℝ) :=
  ∀ i, |x i t - B.center i| < B.rad i

def err (B : Box ι) (i : ι) (t : ℝ) := series (B.r i) B.n t + B.M i * t^(B.n+1)

def swing (B : Box ι) (i : ι) :=
  series (fun k => |B.p i k - base (B.center i) k|) B.n B.h

/-- The strict radius test involves only the supplied data. -/
def fits (B : Box ι) :=
  0 ≤ B.h ∧ ∀ i, 0 ≤ B.M i ∧ B.err i B.h + B.swing i < B.rad i

/-- Only the final derivative bound is evaluated on the tube. -/
structure Valid (B : Box ι) (x : ι → ℝ → ℝ) : Prop where
  smooth : ∀ i, ∀ s ∈ Icc 0 B.h, ContDiffAt ℝ (B.n + 1) (x i) s
  initial : ∀ i, ∀ k ≤ B.n, |coeff (x i) 0 k - B.p i k| ≤ B.r i k
  last : ∀ s ∈ Ioo 0 B.h, B.inside x s → ∀ i, |coeff (x i) s (B.n+1)| ≤ B.M i

omit [Finite ι] in
theorem before (a : B.fits) (v : B.Valid x) {t : ℝ} (ht : t ∈ Icc 0 B.h)
    (prior : ∀ s ∈ Ioo 0 t, B.inside x s) :
    B.inside x t ∧ ∀ i, |x i t - series (B.p i) B.n t| ≤ B.err i t := by
  have bound (i : ι) : |x i t - series (B.p i) B.n t| ≤ B.err i t :=
    scalar (v.smooth i) (v.initial i) ht fun s hs =>
      v.last s ⟨hs.1,hs.2.trans_le ht.2⟩ (prior s hs) i
  refine ⟨fun i => ?_,bound⟩
  have small : B.err i t ≤ B.err i B.h :=
    add_le_add (series_mono ht fun k hk => (abs_nonneg _).trans (v.initial i k hk))
      (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ ht.1 ht.2 _) (a.2 i).1)
  have shift : |series (B.p i) B.n t - B.center i| ≤ B.swing i := by
    have h := series_error (p := B.p i) (q := base (B.center i)) (n := B.n)
      (r := fun k => |B.p i k - base (B.center i) k|) ht (fun _ _ => le_rfl)
    rw [series_base] at h
    exact h
  exact lt_of_le_of_lt ((abs_sub_le _ _ _).trans (add_le_add ((bound i).trans small) shift))
    (a.2 i).2

/-- No coordinate can be the first to reach its boundary. Thus the
approximation and its error enclosure apply at every intermediate time. -/
theorem validated (a : B.fits) (v : B.Valid x) :
    ∀ t ∈ Icc 0 B.h, B.inside x t ∧
      ∀ i, |x i t - series (B.p i) B.n t| ≤ B.err i t := by
  let bad := ⋃ i, {s : ℝ | s ∈ Icc 0 B.h ∧ B.rad i ≤ |x i s - B.center i|}
  have compact : IsCompact bad := by
    have c (i : ι) : ContinuousOn (x i) (Icc 0 B.h) :=
      fun s hs => (v.smooth i s hs).continuousAt.continuousWithinAt
    apply isCompact_Icc.of_isClosed_subset
      (isClosed_iUnion_of_finite fun i =>
        isClosed_Icc.isClosed_le continuousOn_const ((c i).sub continuousOn_const).abs)
    intro s hs
    obtain ⟨_,hs'⟩ := mem_iUnion.mp hs
    exact hs'.1
  have safe (s : ℝ) (hs : s ∈ Icc 0 B.h) : B.inside x s := by
    intro i
    by_contra! e
    obtain ⟨t,least⟩ := compact.exists_isLeast ⟨s,mem_iUnion.mpr ⟨i,hs,e⟩⟩
    obtain ⟨j,ht,hj⟩ := mem_iUnion.mp least.1
    have prior : ∀ r ∈ Ioo 0 t, B.inside x r := by
      intro r hr k
      by_contra! he
      exact hr.2.not_ge (least.2 (mem_iUnion.mpr
        ⟨k,⟨hr.1.le,hr.2.le.trans ht.2⟩,he⟩))
    exact ((before a v ht prior).1 j).not_ge hj
  exact fun t ht => before a v ht fun s hs => safe s ⟨hs.1.le,hs.2.le.trans ht.2⟩

end Box
end HHStep
#print axioms HHStep.Box.validated

````


### `formal/Hit.lean`

````lean
<!-- R5 formal/Hit.lean 6288 a03fee48db6d07c0c77278e6a7cfd9f44c4fb5334e870e6f7f62e5015e9949d8 -->
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Slope
import Mathlib.Tactic.Linarith

/-!
# A certified scalar event and signed correction of observed coordinates

All times below are physical times. The predictor s may be on either
side of the true zero. The slope estimate is for the corrected observable,
so a large derivative of the uncorrected observable need not enter.
-/
namespace HHHit
open Set Filter
open scoped Topology

variable {v w g z : ℝ → ℝ} {l r s a b m ε : ℝ}

/-- An ordinary scalar mean-value bound on a subinterval. -/
theorem slope_lb (dv : ∀ t ∈ Icc l r, HasDerivAt v (w t) t)
    (speed : ∀ t ∈ Icc l r, m ≤ w t) (al : l ≤ a) (br : b ≤ r) (ab : a ≤ b) :
    m * (b - a) ≤ v b - v a := by
  rcases ab.eq_or_lt with h|h
  · simp [h]
  have sub : Icc a b ⊆ Icc l r := Icc_subset_Icc al br
  have cont : ContinuousOn v (Icc a b) :=
    fun t ht => (dv t (sub ht)).continuousAt.continuousWithinAt
  obtain ⟨t,ht,eq⟩ := exists_hasDerivAt_eq_slope v w h cont
    (fun t ht => dv t (sub (Ioo_subset_Icc_self ht)))
  have low := speed t (sub (Ioo_subset_Icc_self ht))
  rw [eq] at low
  exact (le_div_iff₀ (sub_pos.mpr h)).mp low

theorem strictly_up (dv : ∀ t ∈ Icc l r, HasDerivAt v (w t) t)
    (pos : 0 < m) (speed : ∀ t ∈ Icc l r, m ≤ w t) : StrictMonoOn v (Icc l r) := by
  intro x hx y hy h
  exact sub_pos.mp ((mul_pos pos (sub_pos.mpr h)).trans_le (slope_lb dv speed hx.1 hy.2 h.le))

/-- A predictor needs only a residual bound. There is no assumption on its
accuracy, how it was produced or the sign of its error. -/
theorem root (dv : ∀ t ∈ Icc l r, HasDerivAt v (w t) t)
    (pos : 0 < m) (speed : ∀ t ∈ Icc l r, m ≤ w t)
    (err : 0 ≤ ε) (left : l < s - ε) (right : s + ε < r)
    (res : |v s| ≤ m * ε) :
    ∃ t ∈ Ioo l r, |t - s| ≤ ε ∧ v t = 0 ∧ 0 < w t ∧
      ∀ u ∈ Icc l r, v u = 0 → u = t := by
  have hs : s ∈ Icc l r := ⟨by linarith, by linarith⟩
  have lo := slope_lb dv speed left.le hs.2 (sub_le_self s err)
  have hi := slope_lb dv speed hs.1 right.le (le_add_of_nonneg_right err)
  rw [sub_sub_cancel] at lo
  rw [add_sub_cancel_left] at hi
  obtain ⟨vmin,vmax⟩ := abs_le.mp res
  have hz : (0 : ℝ) ∈ Icc (v (s - ε)) (v (s + ε)) := ⟨by linarith,by linarith⟩
  have sub : Icc (s - ε) (s + ε) ⊆ Icc l r := Icc_subset_Icc left.le right.le
  have cont : ContinuousOn v (Icc (s - ε) (s + ε)) :=
    fun t ht => (dv t (sub ht)).continuousAt.continuousWithinAt
  obtain ⟨t,ht,hzero⟩ := intermediate_value_Icc (by linarith) cont hz
  refine ⟨t,⟨left.trans_le ht.1,ht.2.trans_lt right⟩,
    abs_le.mpr ⟨by linarith [ht.1], by linarith [ht.2]⟩,hzero,
    pos.trans_le (speed t (sub ht)),?_⟩
  intro u hu hu0
  exact (strictly_up dv pos speed).injOn hu (sub ht) (hu0.trans hzero.symm)

/-- Restricting the speed of a corrected observable is enough for a tight
error estimate, even if the crossing lies before the predictor. -/
theorem two_sided {K : ℝ}
    (dg : ∀ t ∈ Icc l r, HasDerivAt g (z t) t)
    (bound : ∀ t ∈ Icc l r, |z t| ≤ K) (ha : a ∈ Icc l r) (hb : b ∈ Icc l r) :
    |g b - g a| ≤ K * |b - a| := by
  have aux : ∀ x ∈ Icc l r, ∀ y ∈ Icc l r, x ≤ y → |g y - g x| ≤ K * |y - x| := by
    intro x hx y hy xy
    rw [abs_of_nonneg (sub_nonneg.mpr xy),abs_le]
    have lo := slope_lb dg (m := -K)
      (fun t ht => (abs_le.mp (bound t ht)).1) hx.1 hy.2 xy
    have hi := slope_lb (v := -g) (w := -z) (m := -K) (l := l) (r := r)
      (fun t ht => (dg t ht).neg)
      (fun t ht => neg_le_neg (abs_le.mp (bound t ht)).2) hx.1 hy.2 xy
    simp only [Pi.neg_apply] at hi
    constructor <;> linarith
  rcases le_total a b with le|le
  · exact aux a ha b hb le
  · rw [abs_sub_comm,abs_sub_comm b]
    exact aux b hb a ha le

/-- The projection uses any real q, not an exactly represented quotient.
In the notation of the verifier, v is u minus 4.5 and g is a chart coordinate. -/
theorem projection {q K t : ℝ}
    (dv : ∀ u ∈ Icc l r, HasDerivAt v (w u) u)
    (dg : ∀ u ∈ Icc l r, HasDerivAt g (z u) u)
    (bound : ∀ u ∈ Icc l r, |z u - q * w u| ≤ K)
    (hs : s ∈ Icc l r) (ht : t ∈ Icc l r) (hit : v t = 0)
    (near : |t - s| ≤ ε) : |g t - (g s - q * v s)| ≤ K * ε := by
  have hc : ∀ u ∈ Icc l r, HasDerivAt (fun x => g x - q * v x) (z u - q * w u) u :=
    fun u hu => (dg u hu).sub ((dv u hu).const_mul q)
  have h := two_sided hc bound hs ht
  simp only [hit, mul_zero, sub_zero] at h
  exact h.trans (mul_le_mul_of_nonneg_left near ((abs_nonneg _).trans (bound s hs)))

/-- If every earlier contact has negative derivative, no negative-to-positive
pair is possible before T. Use the earliest zero between the two samples. -/
theorem no_rebound {T : ℝ}
    (cv : Continuous v) (down : ∀ t, 0 < t → t < T → v t = 0 →
      HasDerivAt v (w t) t ∧ w t < 0)
    (p q : ℝ) (hp : 0 < p) (pq : p < q) (hq : q < T)
    (vp : v p < 0) : v q ≤ 0 := by
  by_contra! vq
  obtain ⟨b,hb,hb0⟩ := intermediate_value_Icc pq.le cv.continuousOn
    (show (0:ℝ) ∈ Icc (v p) (v q) from ⟨vp.le,vq.le⟩)
  have compact : IsCompact (Icc p q ∩ v ⁻¹' ({0} : Set ℝ)) :=
    isCompact_Icc.inter_right (isClosed_singleton.preimage cv)
  obtain ⟨c,⟨hc,hc0⟩,first⟩ := compact.exists_isLeast ⟨b,hb,hb0⟩
  change v c = 0 at hc0
  have pc : p < c := hc.1.lt_of_ne (fun e => vp.ne (e.symm ▸ hc0))
  obtain ⟨der,neg⟩ := down c (hp.trans pc) (hc.2.trans_lt hq) hc0
  have negSlope := (hasDerivAt_iff_tendsto_slope_left_right.mp der).1.eventually
    (gt_mem_nhds neg)
  have interval : ∀ᶠ y in 𝓝[<] c, y ∈ Ioo p c := Ioo_mem_nhdsLT pc
  obtain ⟨y,hy,dy⟩ := (interval.and negSlope).exists
  rw [slope_def_field,hc0,sub_zero] at dy
  have vy := ((div_neg_iff.mp dy).resolve_right
    (fun h => (sub_neg.mpr hy.2).not_gt h.2)).1
  obtain ⟨a,ha,ha0⟩ := intermediate_value_Icc hy.1.le cv.continuousOn
    (show (0:ℝ) ∈ Icc (v p) (v y) from ⟨vp.le,vy.le⟩)
  have ca : c ≤ a := first ⟨⟨ha.1,ha.2.trans (hy.2.le.trans hc.2)⟩,ha0⟩
  exact hy.2.not_ge (ca.trans ha.2)

end HHHit
#print axioms HHHit.root
#print axioms HHHit.projection
#print axioms HHHit.no_rebound

````


### `formal/Marker.lean`

````lean
<!-- R5 formal/Marker.lean 17705 5cc1342a011df09370bd0109c564d4212ec0a4b809157ce70bf989c8fca900a9 -->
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

````


### `formal/Model.lean`

````lean
<!-- R5 formal/Model.lean 4282 10d38437b26f336bb9d5271924102e884ddf9a150edc3afa7d9406669048c2e3 -->
import Hit
import Verified
import Mathlib.Analysis.Analytic.Order
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.Calculus.Deriv.Shift
import Mathlib.Analysis.ODE.Gronwall
import Mathlib.Analysis.Calculus.ContDiff.RCLike

/-!
# Physical 1952 Hodgkin–Huxley equations

Coordinates are (u,m,n,h). The input x is in the common normalized chart
(c₁,s,ζ) from Returns.lean. The voltage u is depolarization in millivolts.
Time uses milliseconds. J is the constant current density in µA/cm².
-/
noncomputable section
namespace HHHit
open Set HHSection HHGeometry Real

abbrev State := ℝ × Y

/-- Removable singularity for the two activation rates. -/
def psi (x : ℝ) := if x = 0 then 1 else x / (exp x - 1)

theorem psi_analytic (x : ℝ) : AnalyticAt ℝ psi x := by
  by_cases hx : x = 0
  · subst x
    obtain ⟨f,hf,eq⟩ := (analyticAt_rexp (x := 0)).exists_eq_sum_add_pow_mul 2
    have expansions (y : ℝ) : exp y = 1 + y + y ^ 2 * f y := by
      simpa [Finset.sum_range_succ, smul_eq_mul, Real.deriv_exp] using eq y
    have smooth : AnalyticAt ℝ (fun y => 1/(1 + y * f y)) 0 :=
      analyticAt_const.div (analyticAt_const.add (analyticAt_id.mul hf)) (by simp)
    refine smooth.congr (Filter.Eventually.of_forall fun y => ?_)
    by_cases hy : y = 0
    · simp [psi,hy]
    simp only [psi,if_neg hy,expansions]
    have alg : 1 + y + y^2 * f y - 1 = y * (1 + y*f y) := by ring
    rw [alg, ← mul_div_mul_left 1 (1 + y * f y) hy, mul_one]
  · have h : exp x - 1 ≠ 0 := sub_ne_zero.mpr (fun h => hx (Real.exp_injective (h.trans Real.exp_zero.symm)))
    have smooth : AnalyticAt ℝ (fun y => y / (exp y - 1)) x :=
      analyticAt_id.div (analyticAt_rexp.sub analyticAt_const) h
    apply smooth.congr
    filter_upwards [isOpen_ne.mem_nhds hx] with y hy
    simp [psi,hy]

/-- Voltage derivative with E_L = 10.613 mV. -/
def drive (J u m n h : ℝ) :=
  J + 120 * m^3 * h * (115 - u) - 36 * n^4 * (u + 12) + (3/10)*(10613/1000 - u)

/-- Autonomously driven, space-clamped vector field at 6.3°C. -/
def field (J : ℝ) (z : State) : State :=
  let u := z.1
  let m := z.2.1
  let n := z.2.2.1
  let h := z.2.2.2
  (drive J u m n h,
   psi ((25-u)/10) * (1-m) - 4 * exp (-u/18) * m,
   psi ((10-u)/10)/10 * (1-n) - exp (-u/80) * n / 8,
   (7/100) * exp (-u/20) * (1-h) - h / (1 + exp ((30-u)/10)))

theorem psi_C1 : ContDiff ℝ 1 psi := contDiff_iff_contDiffAt.mpr (fun x => (psi_analytic x).contDiffAt)

set_option maxHeartbeats 1000000 in
theorem field_C1 (J : ℝ) : ContDiff ℝ 1 (field J) := by
  have hp := psi_C1
  unfold field drive
  fun_prop (disch := intro z; positivity)

/-- The chart inverse is not rounded in this model. -/
def raw (y : Y) : Triple ℝ := ⟨y.1,(-20 + 28*y.2.1)/10^4,y.2.2/10^6⟩
def physical (z : State) : State :=
  let g := gates (raw z.2)
  (z.1 + 9/2,g.x,g.y,g.z)

theorem physical_cont : Continuous physical := by
  unfold physical
  dsimp only [gates,raw,dot,origin,basis]
  fun_prop

theorem physical_inj : Function.Injective physical := by
  rintro ⟨u,a,b,c⟩ ⟨w,d,e,f⟩ h
  have he : gates (raw (a,b,c)) = gates (raw (d,e,f)) := by
    simp only [physical,Prod.mk.injEq] at h
    suffices ∀ x y : Triple ℝ, x.x = y.x → x.y = y.y → x.z = y.z → x = y from
      this _ _ h.2.1 h.2.2.1 h.2.2.2
    rintro ⟨i,j,k⟩ ⟨l,m,n⟩
    simp
    tauto
  have hc := gates_injective he
  simp only [raw,Triple.mk.injEq] at hc
  have hu : u + 9/2 = w + 9/2 := congrArg Prod.fst h
  simp only [Prod.mk.injEq]
  exact ⟨by linarith,hc.1,by linarith [hc.2.1],by linarith [hc.2.2]⟩

theorem starts_up {J : ℝ} (hj : InBand J) {x : Y} (hx : x ∈ HH.unionBox D) :
    0 < (field J (physical (0,x))).1 := by
  have localUp (i : Bool) : ∀ y ∈ D i, 0 < (field J (physical (0,y))).1 := by
    rintro _ ⟨p,hp,rfl⟩
    have h := initial_upward (label i) (p := ⟨p.1,p.2.1,p.2.2⟩) hp hj
    let g := gates (raw (strip i p))
    change 0 < drive J (0+9/2) g.x g.y g.z
    have iden : drive J (0+9/2) g.x g.y g.z = voltage_rate J g := by
      unfold drive voltage_rate
      ring
    rw [iden]
    exact lt_trans (by norm_num : (0:ℝ) < 1203/1000) h.2.1
  exact hx.elim (localUp false x) (localUp true x)

end HHHit
#print axioms HHHit.field_C1
#print axioms HHHit.starts_up

````


### `formal/Overlap.lean`

````lean
<!-- R5 formal/Overlap.lean 3430 a8279edd013ed2df70d6487771c2b53674ae3200f8e808d0b821565855547464 -->
import Slab

/-!
# Slab bookkeeping for off-centre samples

A solver may recenter a step or search both sides of a sample time. It may
also use several rising slabs before the local root correction. These lemmas
make the hypothesis on the preceding history in Window convenient in both
cases. Neither the speed used for the correction nor the bounds on corrected
gate velocities need to hold throughout the preceding rising slabs.
-/
namespace HHHit
open Set

variable {v w : ℝ → ℝ} {a b t l r s ε m : ℝ}

/-- A backwards shift may truncate a previous step. -/
theorem Chain.truncate (h : Chain v w b)
    (dv : ∀ u ∈ Icc 0 b, HasDerivAt v (w u) u) (ht : t ∈ Icc 0 b) : Chain v w t := by
  induction h with
  | start =>
    have eq : t = 0 := ht.2.antisymm ht.1
    exact eq.symm ▸ .start
  | @step a b prior ab piece ih =>
    rcases le_total t a with ta|at'
    · exact ih (fun u hu => dv u ⟨hu.1,hu.2.trans ab⟩) ⟨ht.1,ta⟩
    apply Chain.step prior at'
    have sub : Icc a t ⊆ Icc a b := Icc_subset_Icc le_rfl ht.2
    rcases piece with above|below|fall|⟨d,pos,speed,endpt⟩
    · exact Or.inl (fun u hu => above u (sub hu))
    · exact Or.inr (Or.inl (fun u hu => below u (sub hu)))
    · exact Or.inr (Or.inr (Or.inl (fun u hu => fall u (sub hu))))
    refine Or.inr (Or.inr (Or.inr ⟨d,pos,fun u hu => speed u (sub hu),?_⟩))
    have rise := strictly_up (v := v) (w := w) (l := a) (r := b)
      (fun u hu => dv u ⟨prior.nonneg.trans hu.1,hu.2⟩) pos speed
    exact endpt.imp_right (fun hneg =>
      (rise.monotoneOn ⟨at',ht.2⟩ ⟨ab,le_rfl⟩ ht.2).trans_lt hneg)

/-- A positive speed estimate throughout a chain of consecutive steps. -/
def Rising (w : ℝ → ℝ) (a b : ℝ) : Prop :=
  a ≤ b ∧ ∃ d, 0 < d ∧ ∀ u ∈ Icc a b, d ≤ w u

theorem Rising.join (ab : Rising w a b) (bt : Rising w b t) : Rising w a t := by
  obtain ⟨u,d,h,m1⟩ := ab
  obtain ⟨v',e,k,m2⟩ := bt
  refine ⟨u.trans v',min d e,lt_min h k,?_⟩
  intro x hx
  rcases le_total x b with left|right
  · exact (min_le_left _ _).trans (m1 _ ⟨hx.1,left⟩)
  · exact (min_le_right _ _).trans (m2 _ ⟨right,hx.2⟩)

/-- Convert a chain terminating beyond the left edge of the search slab,
or a chain followed by a rising interval, into the exact history required
by Window. The sign at the left edge follows from the residual test. -/
theorem Chain.align (h : Chain v w b)
    (dv : ∀ u ∈ Icc 0 (max b r), HasDerivAt v (w u) u)
    (left0 : 0 ≤ l) (join : l ≤ b ∨ Rising w b l)
    (pos : 0 < m) (speed : ∀ u ∈ Icc l r, m ≤ w u)
    (err : 0 ≤ ε) (left : l < s - ε) (right : s + ε < r)
    (res : |v s| ≤ m * ε) : Chain v w l := by
  rcases join with overlap|⟨bl,d,dpos,rise⟩
  · exact h.truncate (fun u hu => dv u ⟨hu.1,hu.2.trans (le_max_left _ _)⟩) ⟨left0,overlap⟩
  have der : ∀ u ∈ Icc l r, HasDerivAt v (w u) u :=
    fun u hu => dv u ⟨left0.trans hu.1,hu.2.trans (le_max_right _ _)⟩
  have ls : l ≤ s := by linarith
  have sr : s ≤ r := by linarith
  have slope := slope_lb der speed le_rfl sr ls
  have small : v s < m * (s-l) := (abs_le.mp res).2.trans_lt
    (mul_lt_mul_of_pos_left (by linarith) pos)
  have neg : v l < 0 := by linarith
  exact h.step bl (Or.inr (Or.inr (Or.inr ⟨d,dpos,rise,Or.inr neg⟩)))

end HHHit
#print axioms HHHit.Chain.truncate
#print axioms HHHit.Rising.join
#print axioms HHHit.Chain.align

````


### `formal/Returns.lean`

````lean
<!-- R5 formal/Returns.lean 7960 aab3a9bf4985d7c94e44c5eceb1a74e852009c22aabff6230ed0b0701c367abb -->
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

````


### `formal/Rows.lean`

````lean
<!-- R5 formal/Rows.lean 3329 e71753e5a3f05c501eec9b7d403e83c47a2efb2ea4293d6830ac6b4586a4071a -->
import Segment

/-!
# Exact projection onto the return chart

The three rows are the inverse of Hendrick's affine basis scaled by 10^12.
They are rational trial data. Each row is verified below against the
exact matrix and the normalized chart, for every state. The adapted
chart data from Chase Hendrick are subject to the original Apache 2.0 notice.
-/
noncomputable section
namespace HHHit
open Set HHSection HHTiles HHGeometry

def linear (c : Triple ℝ) (z : State) := c.x * z.2.1 + c.y * z.2.2.1 + c.z * z.2.2.2
def output (c : Triple ℝ) (z : State) := linear c (physical z) - linear c (physical 0)
def rate (c : Triple ℝ) (J : ℝ) (z : State) := linear c (field J (physical z))

def rowA : Triple ℝ :=
  ⟨116914130852742799308050030720332500000000000000000000000000000/110106483048738050895718746784712910244831989266227,
   -4949085717311790135650994215026919150000000000000000000000000000/330319449146214152687156240354138730734495967798681,
   206075288929229983309449173552280800000000000000000000000000000/110106483048738050895718746784712910244831989266227⟩

theorem rowA_ok (z : State) : output rowA z = 1000000000000 * z.2.1 := by
  simp [rowA,output,linear,physical,gates,raw,dot,origin,basis]
  ring

def rowB : Triple ℝ :=
  ⟨119352561543835767381503727113286000000000000000000000000000000/110106483048738050895718746784712910244831989266227,
   -4896355629520650305085835130045874500000000000000000000000000000/330319449146214152687156240354138730734495967798681,
   314811204096930040422907161365134000000000000000000000000000000/110106483048738050895718746784712910244831989266227⟩

theorem rowB_ok (z : State) : output rowB z - 2000000000 = (28 * z.2.2.1 - 20) * 100000000 := by
  simp [rowB,output,linear,physical,gates,raw,dot,origin,basis]
  ring

def rowC : Triple ℝ :=
  ⟨112412169805151609572106625983240000000000000000000000000000000/110106483048738050895718746784712910244831989266227,
   -29126164919692226099350014687763000000000000000000000000000000/110106483048738050895718746784712910244831989266227,
   1715180729362827295876002543264700000000000000000000000000000/110106483048738050895718746784712910244831989266227⟩

theorem rowC_ok (z : State) : output rowC z = 1000000 * z.2.2.2 := by
  simp [rowC,output,linear,physical,gates,raw,dot,origin,basis]
  ring

theorem deriv_linear {f : ℝ → State} {t : ℝ} {y : State} (c : Triple ℝ)
    (h : HasDerivAt f y t) : HasDerivAt (fun u => linear c (f u)) (linear c y) t := by
  have ha : HasDerivAt (fun u => (f u).2.1) y.2.1 t := by
    simpa using h.hasFDerivAt.snd.fst.hasDerivAt
  have hb : HasDerivAt (fun u => (f u).2.2.1) y.2.2.1 t := by
    simpa using h.hasFDerivAt.snd.snd.fst.hasDerivAt
  have hc : HasDerivAt (fun u => (f u).2.2.2) y.2.2.2 t := by
    simpa using h.hasFDerivAt.snd.snd.snd.hasDerivAt
  exact ((ha.const_mul c.x).add (hb.const_mul c.y)).add (hc.const_mul c.z)

theorem deriv_output {J : ℝ} {X : Obs} {x : Y} {t : ℝ} (h : Evolves J X)
    (hx : x ∈ HH.unionBox D) (ht : t ∈ Icc (0:ℝ) 19) (c : Triple ℝ) :
    HasDerivAt (fun u => output c (X (x,u))) (rate c J (X (x,t))) t :=
  (deriv_linear c (h.solves x hx t ht)).sub_const (linear c (physical 0))

end HHHit
#print axioms HHHit.rowA_ok
#print axioms HHHit.rowB_ok
#print axioms HHHit.rowC_ok
#print axioms HHHit.deriv_output

````


### `formal/Segment.lean`

````lean
<!-- R5 formal/Segment.lean 7983 3e211bae0e88235fe843283c7c97a262d9342af18f81cd89cd56b9ea1484493c -->
import Model

/-!
# Backward uniqueness and a first upward section

The solution family X is expressed in coordinates (u - 4.5, c₁, s, ζ).
Its differential equation is imposed in physical coordinates. Only the
solution on the closed time strip 0 through 19 ms is used. The observations
are extended continuously elsewhere for the Round 4 interface.
-/
noncomputable section
namespace HHHit
open Set HHSection HHGeometry

/-- If trajectories arrive at the same state, they agree over the shared
past. Reverse only the given finite trajectories. No global reverse flow
is assumed or constructed. -/
theorem shared_past {f g : ℝ → State} {J a b : ℝ} (b0 : 0 ≤ b) (ab : b ≤ a)
    (df : ∀ t ∈ Icc 0 a, HasDerivAt f (field J (f t)) t)
    (dg : ∀ t ∈ Icc 0 b, HasDerivAt g (field J (g t)) t)
    (hit : f a = g b) : f (a - b) = g 0 := by
  have cf : ContinuousOn f (Icc 0 a) := fun t ht => (df t ht).continuousAt.continuousWithinAt
  have cg : ContinuousOn g (Icc 0 b) := fun t ht => (dg t ht).continuousAt.continuousWithinAt
  have hc := (isCompact_Icc.image_of_continuousOn cf).union
    (isCompact_Icc.image_of_continuousOn cg)
  obtain ⟨K,bound⟩ := LocallyLipschitzOn.exists_lipschitzOnWith_of_compact hc
    (field_C1 J).locallyLipschitz.locallyLipschitzOn
  let d := fun t => f (a-t) - g (b-t)
  let e := fun t => -field J (f (a-t)) - -field J (g (b-t))
  have times (t : ℝ) (ht : t ∈ Icc 0 b) : a-t ∈ Icc 0 a ∧ b-t ∈ Icc 0 b := by
    constructor <;> constructor <;> linarith [ht.1,ht.2]
  have de : ∀ t ∈ Icc 0 b, HasDerivAt d (e t) t := by
    intro t ht
    obtain ⟨ht1,ht2⟩ := times t ht
    exact ((df _ ht1).comp_const_sub a t).sub ((dg _ ht2).comp_const_sub b t)
  have small : ∀ t ∈ Ico 0 b, ‖e t‖ ≤ (K:ℝ) * ‖d t‖ := by
    intro t ht
    obtain ⟨ht1,ht2⟩ := times t (Ico_subset_Icc_self ht)
    have h := bound.dist_le_mul _ (Or.inl ⟨_,ht1,rfl⟩) _ (Or.inr ⟨_,ht2,rfl⟩)
    simpa only [d,e,neg_sub_neg,dist_eq_norm,norm_sub_rev (field J (f (a-t)))] using h
  have result := eq_zero_of_abs_deriv_le_mul_abs_self_of_eq_zero_right
    (f := d) (f' := e) (fun t ht => (de t ht).continuousAt.continuousWithinAt)
    (fun t ht => (de t (Ico_subset_Icc_self ht)).hasDerivWithinAt)
    (by simp [d,hit]) small b ⟨b0,le_rfl⟩
  simpa [d,sub_eq_zero] using result

abbrev Obs := Y × ℝ → State

def V (X : Obs) (p : Y × ℝ) : ℝ := (X p).1
def W (J : ℝ) (X : Obs) (p : Y × ℝ) : ℝ := (field J (physical (X p))).1
def G (X : Obs) (p : Y × ℝ) : Y := (X p).2
def orbit (X : Obs) (x : Y) (t : ℝ) := physical (X (x,t))

structure Evolves (J : ℝ) (X : Obs) : Prop where
  joint : Continuous X
  start : ∀ x ∈ HH.unionBox D, X (x,0) = (0,x)
  solves : ∀ x ∈ HH.unionBox D, ∀ t ∈ Icc (0:ℝ) 19,
    HasDerivAt (orbit X x) (field J (orbit X x t)) t

variable {J : ℝ} {X : Obs} {x : Y} {t : ℝ}

theorem Evolves.dV (h : Evolves J X) (hx : x ∈ HH.unionBox D) (ht : t ∈ Icc (0:ℝ) 19) :
    HasDerivAt (fun u => V X (x,u)) (W J X (x,t)) t := by
  have hv : HasDerivAt (fun u => (orbit X x u).1) (W J X (x,t)) t := by
    simpa [orbit,W] using (h.solves x hx t ht).hasFDerivAt.fst.hasDerivAt
  simpa [orbit,physical,V] using hv.sub_const (9/2)

/-- All tested bands fit inside this wider departure margin. The result
uses linearity in the current and the chart proof at the central drive. -/
def Wide (J : ℝ) : Prop := |J - 78575827403 / 10^10| ≤ 1/1000

theorem starts_wide (hj : Wide J) (hx : x ∈ HH.unionBox D) :
    0 < (field J (physical (0,x))).1 := by
  let J₀ : ℝ := 78575827403 / 10^10
  have hj₀ : InBand J₀ := by norm_num [InBand,Near,J₀]
  have step : J₀ - 1/1000 ≤ J := by
    have lo := (abs_le.mp hj).1
    dsimp [J₀]
    linarith
  have aux (i : Bool) : ∀ y ∈ D i, 0 < (field J (physical (0,y))).1 := by
    rintro _ ⟨p,hp,rfl⟩
    let g := gates (raw (strip i p))
    have lo : 1203/1000 < voltage_rate J₀ g :=
      (initial_upward (label i) (p := ⟨p.1,p.2.1,p.2.2⟩) hp hj₀).2.1
    change 0 < drive J (0+9/2) g.x g.y g.z
    have iden : drive J (0+9/2) g.x g.y g.z = voltage_rate J₀ g + (J-J₀) := by
      unfold drive voltage_rate
      ring
    rw [iden]
    have ds : -(1/1000:ℝ) ≤ J - J₀ := by linarith only [step]
    exact lt_trans (by norm_num : (0:ℝ) < 1203/1000 + -(1/1000)) (add_lt_add_of_lt_of_le lo ds)
  exact hx.elim (aux false x) (aux true x)

theorem backward {F : Y → Y} {T : Y → ℝ}
    (hJ : Wide J) (h : Evolves J X)
    (times : ∀ x ∈ HH.unionBox D, T x ∈ Icc (15:ℝ) 19)
    (hit : ∀ x ∈ HH.unionBox D, V X (x,T x) = 0 ∧ G X (x,T x) = F x) :
    HHFlow.Backward F T (V X) (W J X) := by
  intro x hx y hy hf lt
  have eq : X (x,T x) = X (y,T y) :=
    Prod.ext ((hit x hx).1.trans (hit y hy).1.symm)
      ((hit x hx).2.trans (hf.trans (hit y hy).2.symm))
  have same := shared_past (J := J) (f := orbit X x) (g := orbit X y)
    (by linarith [(times y hy).1] : 0 ≤ T y) lt
    (fun t ht => h.solves x hx t ⟨ht.1,ht.2.trans (times x hx).2⟩)
    (fun t ht => h.solves y hy t ⟨ht.1,ht.2.trans (times y hy).2⟩)
    (congrArg physical eq)
  have past : X (x,T x - T y) = (0,y) := (physical_inj same).trans (h.start y hy)
  refine ⟨congrArg Prod.fst past, ?_, ?_⟩
  · unfold W
    rw [past]
    exact starts_wide hJ hy
  · intro et
    rw [et,sub_self,h.start x hx] at past
    exact congrArg Prod.snd past

/-- This is an upward crossing with no earlier non-downward contact. -/
structure First (J : ℝ) (X : Obs) (x : Y) (t : ℝ) : Prop where
  pos : 0 < t
  hit : V X (x,t) = 0
  up : 0 < W J X (x,t)
  earlier : ∀ u, 0 < u → u < t → V X (x,u) = 0 → W J X (x,u) < 0

theorem First.unique {u : ℝ} (a : First J X x t) (b : First J X x u) : t = u := by
  rcases lt_trichotomy t u with lt | eq | gt
  · exact (a.up.not_ge (b.earlier t a.pos lt a.hit).le).elim
  · exact eq
  · exact (b.up.not_ge (a.earlier u b.pos gt b.hit).le).elim

open Classical in
def clock (J : ℝ) (X : Obs) (x : Y) : ℝ :=
  if h : ∃ t, First J X x t then h.choose else 0

def returnMap (J : ℝ) (X : Obs) (x : Y) : Y := G X (x,clock J X x)

theorem First.clock_eq (a : First J X x t) : clock J X x = t := by
  have ex : ∃ u, First J X x u := ⟨t,a⟩
  rw [clock,dif_pos ex]
  exact ex.choose_spec.unique a

theorem flight (h : Evolves J X)
    (times : ∀ x ∈ HH.unionBox D, clock J X x ∈ Icc (15:ℝ) 19)
    (first : ∀ x ∈ HH.unionBox D, First J X x (clock J X x)) :
    HHFlow.Flight (returnMap J X) (clock J X) (V X) (W J X) (G X) where
  cv := h.joint.fst
  cw := ((field_C1 J).continuous.comp (physical_cont.comp h.joint)).fst
  cg := h.joint.snd
  hit x hx := ⟨(first x hx).hit, (first x hx).up,rfl⟩
  down x hx := (first x hx).earlier
  order x hx := no_rebound (v := fun t => V X (x,t)) (w := fun t => W J X (x,t))
    (h.joint.fst.comp (continuous_const.prodMk continuous_id))
    (fun t pos lt hv => ⟨h.dV hx ⟨pos.le,lt.le.trans (times x hx).2⟩,
      (first x hx).earlier t pos lt hv⟩)
  rising := by
    intro x hx t ht _
    let u := clock J X x
    have hu : First J X x u := first x hx
    have dv := h.dV hx ⟨hu.pos.le,(times x hx).2⟩
    obtain ⟨L,R⟩ := hasDerivAt_iff_tendsto_slope_left_right.mp dv
    have il : ∀ᶠ y in nhdsWithin u (Iio u), y ∈ Ioo 0 u := Ioo_mem_nhdsLT hu.pos
    have ir : ∀ᶠ y in nhdsWithin u (Ioi u), y ∈ Ioo u t := Ioo_mem_nhdsGT ht
    obtain ⟨p,hp,lp⟩ := (il.and (L.eventually (lt_mem_nhds hu.up))).exists
    obtain ⟨q,hq,rq⟩ := (ir.and (R.eventually (lt_mem_nhds hu.up))).exists
    rw [slope_def_field,hu.hit,sub_zero] at lp rq
    refine ⟨p,q,hp.1,hp.2.trans hq.1,hq.2,?_,?_⟩
    · exact ((div_pos_iff.mp lp).resolve_left (fun h => (sub_neg.mpr hp.2).not_gt h.2)).1
    · exact ((div_pos_iff.mp rq).resolve_right (fun h => (sub_pos.mpr hq.1).not_ge h.2.le)).1

end HHHit
#print axioms HHHit.shared_past
#print axioms HHHit.backward
#print axioms HHHit.flight

````


### `formal/Slab.lean`

````lean
<!-- R5 formal/Slab.lean 5561 5cd44ca630717f9db087fb3eeb228ff6dd7e7ff5dfddb6254a8bbe7d76179ab5 -->
import Rows

/-!
# From interval inequalities to the actual section hit

There is no unknown hit time or return state in the inputs of Window.
All tests are on the path on specified intervals or at a proposed sample.
The scalar projection tests use chart outputs in units of 10⁻¹².
-/
noncomputable section
namespace HHHit
open Set HHSection HHTiles HHGeometry

/-- On an ascending interval it suffices to bound one endpoint.
The left endpoint of each interval belongs to the preceding interval. -/
def Piece (v w : ℝ → ℝ) (a b : ℝ) : Prop :=
  (∀ u ∈ Icc a b, 0 < v u) ∨
  (∀ u ∈ Icc a b, v u < 0) ∨
  (∀ u ∈ Icc a b, w u < 0) ∨
  (∃ m, 0 < m ∧ (∀ u ∈ Icc a b, m ≤ w u) ∧ (0 ≤ v a ∨ v b < 0))

/-- A finite chain of slabs with consecutive endpoints, starting at zero. -/
inductive Chain (v w : ℝ → ℝ) : ℝ → Prop
  | start : Chain v w 0
  | step {a b : ℝ} : Chain v w a → a ≤ b → Piece v w a b → Chain v w b

variable {v w : ℝ → ℝ} {a b t s l r ε : ℝ}

theorem Chain.nonneg (h : Chain v w a) : 0 ≤ a := by
  induction h with
  | start => exact le_rfl
  | step _ ab _ ih => exact ih.trans ab

theorem Chain.down (h : Chain v w b) (der : ∀ u ∈ Icc 0 b, HasDerivAt v (w u) u)
    (ht : t ∈ Ioc 0 b) (hz : v t = 0) : w t < 0 := by
  induction h with
  | start => exact (ht.1.not_ge ht.2).elim
  | @step a b prior ab piece ih =>
    rcases le_or_gt t a with ta|ta
    · exact ih (fun u hu => der u ⟨hu.1,hu.2.trans ab⟩) ⟨ht.1,ta⟩
    have hab : t ∈ Icc a b := ⟨ta.le,ht.2⟩
    rcases piece with above|below|fall|⟨m,pos,speed,left|right⟩
    · exact ((above t hab).ne' hz).elim
    · exact ((below t hab).ne hz).elim
    · exact fall t hab
    · have rise := strictly_up (v := v) (w := w) (l := a) (r := b)
        (fun u hu => der u ⟨prior.nonneg.trans hu.1,hu.2⟩) pos speed
      exact ((left.trans_lt (rise ⟨le_rfl,ab⟩ hab ta)).ne' hz).elim
    · have rise := strictly_up (v := v) (w := w) (l := a) (r := b)
        (fun u hu => der u ⟨prior.nonneg.trans hu.1,hu.2⟩) pos speed
      exact (((rise.monotoneOn hab ⟨ab,le_rfl⟩ ht.2).trans_lt right).ne hz).elim

variable {J : ℝ} {X : Obs} {x : Y} {e : Bounds}

/-- Predictor plus the derivative of the compensated coordinate along
the physical solution. The offset on row B accounts for the nonzero
raw c₂ coordinate of the normalized chart origin. -/
def RowTest (J : ℝ) (X : Obs) (x : Y) (l r s ε : ℝ) (c : Triple ℝ)
    (offset : ℝ) (lo hi : Int) : Prop :=
  ∃ q K : ℝ,
    (∀ t ∈ Icc l r, |rate c J (X (x,t)) - q * W J X (x,t)| ≤ K) ∧
    lo ≤ output c (X (x,s)) - offset - q * V X (x,s) - K * ε ∧
    output c (X (x,s)) - offset - q * V X (x,s) + K * ε ≤ hi

theorem RowTest.sound {c : Triple ℝ} {off : ℝ} {lo hi : Int}
    (test : RowTest J X x l r s ε c off lo hi) (h : Evolves J X)
    (hx : x ∈ HH.unionBox D) (hl : 0 ≤ l) (hr : r ≤ 19)
    (hs : s ∈ Icc l r) (ht : t ∈ Icc l r) (hit : V X (x,t) = 0)
    (near : |t-s| ≤ ε) :
    lo ≤ output c (X (x,t)) - off ∧ output c (X (x,t)) - off ≤ hi := by
  obtain ⟨q,K,bound,low,high⟩ := test
  have sub : Icc l r ⊆ Icc (0:ℝ) 19 := Icc_subset_Icc hl hr
  have dist := projection (v := fun u => V X (x,u)) (w := fun u => W J X (x,u))
    (g := fun u => output c (X (x,u))) (z := fun u => rate c J (X (x,u)))
    (q := q) (K := K) (fun _ hu => h.dV hx (sub hu))
    (fun _ hu => deriv_output h hx (sub hu) c) bound hs ht hit near
  obtain ⟨a₁,a₂⟩ := abs_le.mp dist
  constructor <;> linarith

def Window (J : ℝ) (X : Obs) (x : Y) (e : Bounds) : Prop :=
  ∃ l r s ε m : ℝ,
    Chain (fun u => V X (x,u)) (fun u => W J X (x,u)) l ∧ r ≤ 19 ∧
    0 < m ∧ (∀ u ∈ Icc l r, m ≤ W J X (x,u)) ∧
    0 ≤ ε ∧ l < s - ε ∧ s + ε < r ∧ |V X (x,s)| ≤ m * ε ∧
    e.tl ≤ 1000000000000 * (s - ε) ∧ 1000000000000 * (s + ε) ≤ e.th ∧
    RowTest J X x l r s ε rowA 0 e.al e.ah ∧
    RowTest J X x l r s ε rowB 2000000000 e.bl e.bh ∧
    RowTest J X x l r s ε rowC 0 e.cl e.ch

theorem Window.sound (test : Window J X x e) (h : Evolves J X)
    (hx : x ∈ HH.unionBox D) :
    First J X x (clock J X x) ∧ e.contains (returnMap J X x) (clock J X x) := by
  obtain ⟨l,r,s,δ,m,chain,hr,pos,speed,err,left,right,res,tlo,thi,a,b,c⟩ := test
  have hl := chain.nonneg
  have hs : s ∈ Icc l r := ⟨by linarith,by linarith⟩
  have sub : Icc l r ⊆ Icc (0:ℝ) 19 := Icc_subset_Icc hl hr
  obtain ⟨t,ht,near,hit,up,unique⟩ := root (v := fun u => V X (x,u))
    (w := fun u => W J X (x,u)) (fun _ hu => h.dV hx (sub hu))
    pos speed err left right res
  have f : First J X x t := by
    refine ⟨hl.trans_lt ht.1,hit,up,?_⟩
    intro u hu ut hz
    rcases le_or_gt u l with ul|lu
    · have l19 : l ≤ 19 := (ht.1.trans ht.2).le.trans hr
      exact chain.down (fun _ hv => h.dV hx ⟨hv.1,hv.2.trans l19⟩) ⟨hu,ul⟩ hz
    · exact (ut.ne (unique u ⟨lu.le,(ut.trans ht.2).le⟩ hz)).elim
  have subT := Ioo_subset_Icc_self ht
  have ha := a.sound h hx hl hr hs subT hit near
  have hb := b.sound h hx hl hr hs subT hit near
  have hc := c.sound h hx hl hr hs subT hit near
  rw [sub_zero,rowA_ok] at ha
  rw [rowB_ok] at hb
  rw [sub_zero,rowC_ok] at hc
  unfold returnMap
  rw [f.clock_eq]
  obtain ⟨nearL,nearH⟩ := abs_le.mp near
  exact ⟨f,ha.1,ha.2,hb.1,hb.2,hc.1,hc.2,by linarith,by linarith⟩

end HHHit
#print axioms HHHit.Chain.down
#print axioms HHHit.RowTest.sound
#print axioms HHHit.Window.sound

````


### `formal/Tiles.lean`

````lean
<!-- R5 formal/Tiles.lean 6847 b7f17d2a429a61e1cbdd14d1998fee644d033e7abc32cc3aa9915e1a09b422e6 -->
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

````


### `formal/Trace.lean`

````lean
<!-- R5 formal/Trace.lean 141120 740879e91b290805e791099ced2bf84cd2dbd74b91ad6de5197bce0f8263acbe -->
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

````


### `formal/Verified.lean`

````lean
<!-- R5 formal/Verified.lean 10054 13169c5540faf0aba661bb92674ee2f52eb6724fd636ed0f5e88afee16315113 -->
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

````


### `formal/ViaWindows.lean`

````lean
<!-- R5 formal/ViaWindows.lean 7040 92714c432c30123b72b9fec535b7ac1e12ccf4e1cc473bc5a06d0f81547e4928 -->
import Slab

/-!
# From event tests on HH solution segments to a binary shift factor

This is a conditional theorem. The hypotheses requiring new computations
are precisely the solution family and the window estimates on all cells.
The checks on the Round 4 partition use the previous closed proof data_ok.
No first-return map, hit times, box membership of hits, continuity of the
returns, injectivity of the returns or uniqueness of the ODE is assumed.
-/
noncomputable section
namespace HHHit
open Set HHSection HHTiles HHGeometry

abbrev Tables := Bool → Part → Tree

def Tests (J : ℝ) (X : Obs) (i : Bool) : Tree → Prop
  | .leaf r e => ∀ p ∈ cube, r.has p → Window J X (strip i p) e
  | .xcut _ a b => Tests J X i a ∧ Tests J X i b
  | .scut _ a b => Tests J X i a ∧ Tests J X i b

def AllTests (J : ℝ) (X : Obs) (d : Tables) : Prop := ∀ i k, Tests J X i (d i k)

variable {J : ℝ} {X : Obs} {i : Bool} {k : Part} {d : Tables}

theorem Tests.enclosed (h : Evolves J X) {tree : Tree} (test : Tests J X i tree) :
    tree.encloses (returnMap J X) (clock J X) i := by
  induction tree with
  | leaf r e =>
    intro p hp mem
    exact ((test p hp mem).sound h (HH.boxSub i ⟨p,hp,rfl⟩)).2
  | xcut _ _ _ ih jh | scut _ _ _ ih jh =>
    exact ⟨ih test.1,jh test.2⟩

theorem Tests.locate {tree : Tree} {r : Rect}
    (test : Tests J X i tree) (ok : tree.check i k r = true)
    {p : Y} (hp : p ∈ cube) (mem : r.has p) :
    ∃ e : Bounds, e.pass i k = true ∧ Window J X (strip i p) e := by
  induction tree generalizing r with
  | leaf box e =>
    simp only [Tree.check,Bool.and_eq_true,decide_eq_true_eq] at ok
    obtain ⟨rfl,pass⟩ := ok
    exact ⟨e,pass,test p hp mem⟩
  | xcut m a b ia ib =>
    simp only [Tree.check,Bool.and_eq_true] at ok
    rcases le_total (8192 * p.1) (m : ℝ) with left|right
    · exact ia test.1 ok.1.2 ⟨mem.1,left,mem.2.2⟩
    · exact ib test.2 ok.2 ⟨right,mem.2⟩
  | scut m a b ia ib =>
    simp only [Tree.check,Bool.and_eq_true] at ok
    rcases le_total (8192 * p.2.1) (m : ℝ) with left|right
    · exact ia test.1 ok.1.2 ⟨mem.1,mem.2.1,mem.2.2.1,left⟩
    · exact ib test.2 ok.2 ⟨mem.1,mem.2.1,right,mem.2.2.2⟩

theorem AllTests.first (h : Evolves J X) (ok : Checked d) (tests : AllTests J X d) :
    ∀ x ∈ HH.unionBox D, First J X x (clock J X x) ∧ clock J X x ∈ Icc (15:ℝ) 19 := by
  have one (j : Bool) : ∀ x ∈ D j,
      First J X x (clock J X x) ∧ clock J X x ∈ Icc (15:ℝ) 19 := by
    rintro _ ⟨p,hp,rfl⟩
    have hm : (HHTiles.root j .body).has p := by
      norm_num [Rect.has,HHTiles.root]
      exact ⟨by linarith [hp.1.1],by linarith [hp.1.2],
        by linarith [hp.2.1.1],by linarith [hp.2.1.2]⟩
    obtain ⟨e,he,w⟩ := Tests.locate (tests j .body) (ok j .body) hp hm
    obtain ⟨first,bound⟩ := w.sound h (HH.boxSub j ⟨p,hp,rfl⟩)
    refine ⟨first,?_⟩
    have ht := (Bounds.interpret he bound).2.1
    cases j <;> simp [timing] at ht <;> constructor <;> linarith
  intro x hx
  exact hx.elim (one false x) (one true x)

/-- The map actually comes from the first upward hit. Only the existence of
every code is asserted, with no claim that the code selects a unique orbit. -/
def Result (J : ℝ) (X : Obs) : Prop :=
  let T := clock J X
  let F := returnMap J X
  (∀ x ∈ HH.unionBox D, First J X x (T x)) ∧
  ContinuousOn T (HH.unionBox D) ∧ (∀ i, ContinuousOn F (D i)) ∧
  InjOn F (Λ F) ∧ IsCompact (Λ F) ∧ F '' Λ F = Λ F ∧
  (Real.log 2 : EReal) ≤ Dynamics.coverEntropy F (Λ F) ∧
  (∀ w : ℤ → Bool, ∃ x : ℤ → Y, ∀ k : ℤ, x k ∈ Λ F ∧ F (x k) = x (k+1) ∧
    x k ∈ D (w k) ∧ timing (w k) (T (x k))) ∧
  (∃ c : Λ F → ℤ → Bool, Continuous c ∧ Function.Surjective c ∧
    ∀ x : Λ F, ∀ hx : F x.val ∈ Λ F, ∀ j, c ⟨F x.val,hx⟩ j = c x (j+1))

/-! A generalization of the Round 4 compact graph argument. Substituting
an arbitrary clock range makes the theorem independent of one trace. -/
section
open HHFlow
variable {F : Y → Y} {T : Y → ℝ} {v w : Y × ℝ → ℝ} {g : Y × ℝ → Y}
theorem continuous_time (times : ∀ x ∈ HH.unionBox D, T x ∈ Icc (15:ℝ) 19) (a : Flight F T v w g) :
    ContinuousOn T (HH.unionBox D) := by
  let C := (HH.unionBox D ×ˢ Icc (15:ℝ) 19) ∩ candidates v w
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
    have ht := times x hx
    exact ⟨⟨(x,T x), ⟨⟨⟨hx,ht⟩,(characterized a hx ht).mpr rfl⟩,hb⟩,rfl⟩,hx⟩
  · rintro ⟨⟨⟨x,t⟩,⟨⟨⟨hx,ht⟩,h⟩,hb⟩,rfl⟩,_⟩
    have e : t = T x := (characterized a hx ht).mp h
    exact ⟨show T x ∈ B from e ▸ (show t ∈ B from hb), hx⟩

theorem continuous_return (times : ∀ x ∈ HH.unionBox D, T x ∈ Icc (15:ℝ) 19) (a : Flight F T v w g) :
    ∀ i, ContinuousOn F (D i) := by
  have h : ContinuousOn F (HH.unionBox D) :=
    (a.cg.comp_continuousOn (continuousOn_id.prodMk (continuous_time times a))).congr
      (fun x hx => (a.hit x hx).2.2.symm)
  intro i
  exact h.mono (HH.boxSub i)

end

/-- Main theorem for any binary tree of boxes passing the exact coverage
and output tests. AllTests still requires analytic justification. -/
theorem from_windows (hj : Wide J) (h : Evolves J X) (ok : Checked d)
    (tests : AllTests J X d) : Result J X := by
  have event := tests.first h ok
  have first := fun x hx => (event x hx).1
  have time := fun x hx => (event x hx).2
  have history := flight h time first
  have earlier := backward (F := returnMap J X) hj h time
    (fun x hx => ⟨(first x hx).hit,rfl⟩)
  have enc : Enclosed d (returnMap J X) (clock J X) :=
    fun i k => Tests.enclosed h (tests i k)
  have cont := continuous_return time history
  have pos := fun x hx => (first x hx).pos
  have inj := HHFlow.return_injective pos history.down earlier
  obtain ⟨r,timing⟩ := criteria ok enc cont
  obtain ⟨comp,inv,words,entropy⟩ := entropy_from_returns r
  refine ⟨first,continuous_time time history,cont,inj,comp,inv,entropy,?_,full_factor r inj⟩
  intro word
  obtain ⟨x,hx,hstep,hcode⟩ := words word
  exact ⟨x, fun n => ⟨hx n,hstep n,hcode n,timing _ _ (hcode n)⟩⟩

/-- Original data. Apply the small-band premise separately to avoid
confusing the departure margin with the width addressed by the trace. -/
theorem baseline (hj : InBand J) (h : Evolves J X) (tests : AllTests J X data) :
    Result J X := by
  have wider : Wide J := by
    unfold Wide
    apply abs_le.mpr
    unfold InBand Near at hj
    constructor <;> linarith [hj.1,hj.2]
  exact from_windows wider h data_ok tests

end HHHit
#print axioms HHHit.from_windows
#print axioms HHHit.baseline

````


### `formal/controls_hit.py`

````python
<!-- R5 formal/controls_hit.py 1335 3420b988963bbabf4480636b9010cef125d0ed4828a3e6c2a3d85d40139d6aad -->
"""Corrupt six leaves independently. Run with the formal modules on LEAN_PATH."""
from pathlib import Path
import re,subprocess
src=Path('Replay.lean').read_text()
head=src[:src.index('def Abody : Tree')]
changes=[
    ('Abody',0,1,'leave a gap in xi'),
    ('Alow',5,0,'break the left exit'),
    ('Ahigh',9,1000001,'exceed the zeta limit'),
    ('Bbody',2,1,'leave a gap in s'),
    ('Blow',10,17000000000000,'touch the 17 ms boundary'),
    ('Bhigh',4,41000000,'touch the strict right exit threshold on the opposite face'),
]
out=[head]
for name,idx,n,why in changes:
    part=src[src.index('def '+name+' : Tree'):]
    part=part[:part.index('decide +kernel')+len('decide +kernel')]
    m=re.search(r'\(\.leaf ⟨([^⟩]*)⟩ ⟨([^⟩]*)⟩\)',part)
    fields=(m[1]+','+m[2]).split(',')
    fields[idx]=str(int(fields[idx])+1 if idx in (0,2) else n)
    repl='(.leaf ⟨'+','.join(fields[:4])+'⟩ ⟨'+','.join(fields[4:])+'⟩)'
    part=part[:m.start()]+repl+part[m.end():]
    part=part.replace('= true := by','= false := by')
    out.append(part)
    print(name,why,flush=True)
out.append('end\nend HHReplay\n')
source='\n'.join(out)
result=subprocess.run(['lean','-s65536','-DwarningAsError=true','--stdin'],text=True,input=source)
result.check_returncode()
print('PASS Lean proved check = false for all six altered trees')

````


### `formal/emit_windows.py`

````python
<!-- R5 formal/emit_windows.py 4207 718a3ac96f672e356d23ff0c2dcfd9c0fb64e60914d2a2ad692597a96f7648ce -->
"""Generate Lean data from the 17-digit round-tripping %g diagnostics.
All division, directed rounding and grid conversion after parsing are exact.
No numerical inequalities or successful root coverage are assumed by Lean.
"""
from fractions import Fraction
from pathlib import Path
import csv, hashlib, math, sys

if len(sys.argv) != 3:
    raise SystemExit("Usage: python3 -I emit_windows.py trace.csv band")
trace = Path(sys.argv[1])
band = int(sys.argv[2])
if not 1 <= band <= 100000:
    raise ValueError('expect a positive integer band in units of 1e-8, at most 100000')

def recover(v):
    # Verify strict nearest rounding to binary64 with exact rationals.
    d = Fraction(v)
    x = float(v)
    f = Fraction(x)
    if any(abs(d-f) >= abs(d-Fraction(math.nextafter(x, y))) for y in (-math.inf, math.inf)):
        raise ValueError('non-unique nearest binary64 value: ' + v)
    return f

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
        s,x,z,rs,rx,rz,*rest = [recover(v) for v in fields[3:]]
        if i not in (0,1) or depth < 0 or z != 0 or rz != 1 or len(rest)!=8 or face not in (-1,0,1):
            raise ValueError(fields)
        if rs <= 0 or (face == 0 and rx <= 0) or (face != 0 and (rx != 0 or x != face)):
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
    if not rows:
        raise ValueError("missing body or face")
    cuts=[]
    for dim in (0,2):
        for m in sorted({r[dim+1] for r,b in rows}):
            left=[a for a in rows if a[0][dim+1]<=m]
            right=[a for a in rows if a[0][dim]>=m]
            if left and right and len(left)+len(right)==len(rows):
                cuts.append((abs(len(left)-len(right)),dim,m,left,right))
    if not cuts:
        raise ValueError("partition is not a binary tree of grid cuts")
    _,dim,m,left,right=min(cuts)
    op='xcut' if dim==0 else 'scut'
    return indent+'(.'+op+' ('+str(m)+')\n'+tree(left,indent+'  ')+'\n'+tree(right,indent+'  ')+')'

print('''import ViaWindows
/-!
Outward bounds from a traced verifier, formatted by emit_windows.py.
Trace SHA-256: '''+hashlib.sha256(trace.read_bytes()).hexdigest()+'''
Each record contains four exact domain endpoints (ξ then s), followed
by eight outward-rounded return endpoints (c₁, c₂, c₃, milliseconds).
-/
namespace HHReplay
open HHTiles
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
print('''def tables : Bool → Part → Tree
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
    (hj : |J - 78575827403 / 10^10| ≤ BAND / 10^8)
    (h : HHHit.Evolves J X) (tests : HHHit.AllTests J X tables) : HHHit.Result J X :=
  HHHit.from_windows (hj.trans (by norm_num : (BAND:ℝ) / 10^8 ≤ 1/1000)) h tables_ok tests
end HHReplay
#print axioms HHReplay.tables_ok
#print axioms HHReplay.certificate'''.replace("BAND",str(band)))

````


### `formal/check.sh`

````bash
<!-- R5 formal/check.sh 627 e67156e02ca4ba9cc9bf588be13f471883a5cda2824b988a2a3c87d8570df627 -->
#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export LEAN_PATH="$PWD:${LEAN_PATH:-}" LEAN_NUM_THREADS=2
lean --version
python3 -I emit_windows.py ../full/full.csv 22 > Replay.lean
mods=(Geometry Cover Entropy Factor Marker Returns Tiles Trace Verified Hit Model Segment Rows Slab Overlap FinalTube ViaWindows Replay HHStep HHResidual HHRates HHField HHIntegral HHLink HHAdvance)
for mod in "${mods[@]}"; do
  echo "Checking $mod"
  lean -s65536 -DwarningAsError=true -o "$mod.olean" "$mod.lean"
done
leanchecker -v "${mods[@]}"
python3 -I controls_hit.py
echo "PASS all 25 modules, kernel replay and six controls"

````


### `formal/imports.txt`

````text
<!-- R5 formal/imports.txt 800 441d99e2d34056d63a2a82730b611e6005d5a2dea44439c708ce5480b3d93449 -->
import Mathlib.Analysis.Analytic.Order
import Mathlib.Analysis.Calculus.ContDiff.RCLike
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Shift
import Mathlib.Analysis.Calculus.Deriv.Slope
import Mathlib.Analysis.Calculus.Taylor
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
