# Research note: from the fold of cycles to the whole bistable range of the 1952 Hodgkin-Huxley equations

This note goes with `evidence/hodgkin-huxley-fold-of-cycles/AkiRA-COM-FP-1/`. The proof is in the README there. Here are the comparison with
separate numerical computations, the relation to prior work, the design choices that keep the run short, consequences for other values of the leak
potential, and open points.

## 1. Results at `E_l = 10.613 mV`

| Quantity | Proved enclosure |
|---|---|
| Fold current `J_LPC` (uA/cm^2) | [6.260321274513722572174476265528493568277810, 6.260321274513722572174476265528493568281342] |
| Period `T*` at the fold (ms) | [19.895240712521930625449793236361020267767110, 19.895240712521930625449793236361020267818595] |
| First Hopf current `J_H1` (uA/cm^2) | [9.7754379953931263325136, 9.7754379953931263325137] |

* Near the fold there is a curve of periodic orbits over `h0 in [0.34974288..., 0.35191249...]` with exactly two orbits for `J_LPC < J <= 6.2604`, one at `J_LPC` and none
  below. One branch is stable, the other has a single multiplier outside the unit circle, which is real and greater than 1.
* The stable branch continues without a further fold to `J = 9.81` and is stable all the way.
* The equilibrium is unique and stable for all `0 < J < J_H1`.
* So rest and repetitive firing coexist for **every** `J` in `(J_LPC, J_H1)`, an interval of length about 3.515 uA/cm^2.

The counts refer to the certified curve. Other periodic orbits elsewhere in phase space are not excluded.

## 2. Comparison with non-rigorous baselines

Before the proof, the fold was computed without error bounds by a Taylor integrator with a Newton iteration on the fold system, in 75-digit and 110-digit
decimal arithmetic, and by a double-precision shooting code for the normal form. The branch up to `J = 9.8` was followed in double precision. None of these values
is used as evidence. Every one that can be compared agrees with the proved enclosure.

| Quantity | Baseline | Proved enclosure |
|---|---|---|
| `J_LPC` | 6.2603212745137225721744762655284935682795 (decimal) | ends ...8277810 and ...8281342 at 42 decimals |
| `T*` (ms) | 19.895240712521930625449793236361020267792 (decimal) | ends ...0267767110 and ...0267818595 at 42 decimals |
| `tr A - 1 = mu2 + mu3` at the fold | 7.2211998799768e-12 (decimal) | [-0.0168, 0.0168] |
| `det A` at the fold | 4.09933312e-75 (decimal) | (0, 0.0026) |
| `a` (section `u = 20`, `(v0)_h = 1`) | -39.747017693 (double) | [-45.75, -33.74] |
| `b` (same normalization) | 0.418991614 (double) | [0.3725, 0.4655] |
| `J''` at the fold, `-2a/b` | 189.73 (double) | at least 145.007 |
| `h0` at `J = 8` | 0.3923 (double) | [0.39231037641663, 0.39231037641670] |
| `T` at `J = 8` (ms) | 16.008 (double) | [16.007712803836, 16.007712803839] |

Remarks.

* The enclosures of `a`, `b` and `tr A - 1` are wide on purpose. They hold for all orbits in a box that is large enough to contain the branch over a window of
  radius `1e-8` in `h0`, not only for the fold itself. The first version of this work, which treated the fold alone, gave
  `a in [-39.74710831, -39.74692707]` and `b in [0.4189904635, 0.4189927638]` in a smaller box.
* The orbit is extremely contracting: the integral of the divergence over one period is about -171.28.

The branch in double precision, for orientation:

| `J` | `h0` | `T` (ms) | largest multiplier `mu1` | `max u` (mV) |
|---|---|---|---|---|
| 6.2603 (fold) | 0.35083 | 19.895 | 1.000 | 91.5 |
| 6.262 | 0.3553 | 19.690 | 0.703 | 92.0 |
| 6.301 | 0.3673 | 19.082 | 0.292 | 93.4 |
| 6.50 | 0.3811 | 18.164 | 0.124 | 94.8 |
| 7.25 | 0.3914 | 16.800 | 0.076 | 95.8 |
| 8.00 | 0.3923 | 16.008 | 0.071 | 96.0 |
| 9.80 | 0.3867 | 14.747 | 0.073 | 95.5 |

`h0` has a maximum near `J = 7.8`, so `h0` cannot parametrize the whole branch, and `J` cannot parametrize it at the fold. This is why the proof uses `h0` up to
`J_b = 6.3000001907...` and `J` from there on.

## 3. Relation to prior work

Hendrick (2026, preprint, doi:10.5281/zenodo.23096223) proves the Hopf points `J_H1 in [9.775437995393, 9.775437995394]` and `J_H2` near 154.5224, and bistability at
`J = 8`. The fold of cycles is listed there as open, with the numerical values `J` near 6.260321 and period near 19.8952 ms.

* **`J_H1`.** The enclosure here lies inside Hendrick's. It is obtained independently, by a Routh-Hurwitz determinant in integer arithmetic. The transversal crossing of one
  simple pair is proved, the first Lyapunov coefficient is not computed.
* **The fold.** The proved interval agrees with the numerical value given there.
* **`J = 8`.** The values quoted to us for Hendrick's stable orbit are `m ~ 0.240529`, `n ~ 0.424905`, `h ~ 0.392310`, `T ~ 16.007713 ms`, with largest multiplier near 0.0709. They agree with
  the enclosures here in all quoted digits, and with the baseline value 0.071 of the multiplier. This is an agreement of numbers. It becomes an identification of the two orbits
  once Hendrick's certified enclosure is shown to lie in the uniqueness box of README section 9.3; the box is given there with exact numbers, and `transport` in `run.py`
  does this kind of test. The enclosure itself was not available to us.
* **What is added to the results described in the problem file.** The fold with a proof; the size of the neighbourhood in which the two branches are controlled; the connection of the stable orbit born at the fold
  with the orbit at `J = 8` and beyond `J_H1`; and bistability on the whole open interval `(J_LPC, J_H1)` instead of one value of `J`.

Guckenheimer and Oliva (2002) studied chaos near `J = 7.86` numerically. Nothing here contradicts it: this work follows one stable branch and makes no statement about other invariant sets.

Source of the statements about Hendrick's results: the problem file in this repository, and for `J = 8` the values quoted to us. The preprint and its code could not be retrieved
while this note was written, so nothing is said here about their internal methods, and their runs were not repeated.

**Elapsed time.** The problem file gives about 53 minutes on two cores for Hendrick's bistability check at `J = 8`, and warns that the run for this problem must stay small. The present run takes
about 195 s on one core. These are different proofs on different machines, so the ratio is not a like-for-like measurement of two methods. It shows that the whole interval
fits the time limit.

## 4. What keeps the run short

1. **Multiple shooting instead of covering a trapping region.** Each box travels for a fraction of a millisecond only, so the wrapping effect stays small without coordinate changes. The coupling
   between the 97 to 99 arcs is handled by linear algebra.
2. **First-order Taylor models in the parameter.** A ball that covers a parameter interval of half-width `tau` has a residual of size `tau`. With a predictor and residual linear in the
   parameter it is of size `tau^2`. This allows half-widths up to 0.073 in `J`, and 64 patches cover `[6.3, 9.81]`.
3. **Two numbers in one integer.** The pair `(a, b)` of a Taylor model `a + b t +- r` is stored as `a + b 2^240`. One multiplication of Python integers gives all three
   coefficients of the product, and a convolution is one `sum(map(mul, ...))`. The interpreter overhead per arithmetic operation, which dominates in pure Python, is paid once
   instead of several times. The condition under which the digits cannot overlap is proved once and checked for every factor.
4. **The second exterior power.** `c2` is the trace of `Lambda^2 A`. Propagating 2 x 2 minors through the arcs avoids the cancellation in `((tr A)^2 - tr A^2)/2`, so `1 + c1 + c2 + d` and
   `1 - d^2 - |c2 - c1 d|` keep large margins at first order, also where the return map is far from normal.
5. **`p(1) = det(B) J'(h0)` at the fold.** The condition `p(1) > 0` degenerates at the fold, so no enclosure of `A` alone can decide it there. The identity replaces it by the sign of
   `J'`, which is decided up to the fold by `J'' > 0` on a window of radius `1e-8`. No interval remains undecided.
6. **Different precisions for different purposes.** The residual at the fold uses 192 bits and order 34, the derivatives there 128 bits, the patches 64 bits. The 39 digits of `J_LPC` cost about
   25 s, because only the residual needs the high precision.
7. **Determinant from Liouville's formula.** The determinant at the fold is of order 1e-75. `0 < d <= exp(-0.3 T)` is enough for all stability conditions and needs no computation with `A`.
8. **No dependencies.** All proof quantities are integers of the standard library. There is no compiled code and no dependence on the rounding mode of the processor.

## 5. Other values of the leak potential

`J` and `E_l` enter the equations only through `J + (3/10) E_l`. So for another `E_l` every orbit, period, multiplier and equilibrium is the same, and every critical current moves by

    J(E_l) = J(10.613) + (3/10)(10.613 - E_l).

This is exact, and no further computation is needed.

| `E_l` (mV) | Shift | `J_LPC(E_l)` |
|---|---|---|
| 10.613 | 0 | [6.260321274513722572174476265528493568277810, 6.260321274513722572174476265528493568281342] |
| 10.599 | 21/5000 = 0.0042 | [6.264521274513722572174476265528493568277810, 6.264521274513722572174476265528493568281342] |
| `E_l*` = 10.59892096939167852219887852940657980... | 0.00422370918249644334033644117802605... | [6.264544983696219015514812706706519627445249, 6.264544983696219015514812706706519627448781] |

Here `E_l*` is the leak potential for which `u = 0` is an exact equilibrium at `J = 0`:

    E_l* = (432 n_inf(0)^4 - 13800 m_inf(0)^3 h_inf(0)) / (3/10).

`J_H1`, `J_edge` and the end 9.81 of the stable branch move by the same shift, so the length of the bistable interval does not depend on `E_l`. The stability of the equilibrium for all positive currents below
`J_H1` also holds for the other two values, because the cover starts at `u = -12`, where all three ionic currents are at most 0 for every `E_l >= -12`.

The values for `E_l*` were computed with the interval kernel of the verifier at 192 bits, but outside `run.py`. The claim of this submission is for `E_l = 10.613` only. Published critical currents that
use different leak potentials can be compared only after this correction.

## 6. Open points

* **The unstable branch.** The proof follows it only to `h0 = 0.34974288...`. How it continues, whether it has further folds, and whether it ends at `J_H1` is not addressed.
* **Criticality of `J_H1`.** The first Lyapunov coefficient is not computed here.
* **Uniqueness.** Whether other periodic orbits exist for `J < J_LPC`, or in the bistable range, is not addressed.
* **The stable branch above `J = 9.81`.**
* **Identification with Hendrick's orbit at `J = 8`**, as described in section 3.

## 7. Status

* The verifier passes on Python 3.12.13 and 3.14.10 under Windows, with identical output. It was not run in the Docker image of the continuous integration, because Docker was not available on that machine.
* The program and the notes were written with an AI coding agent. A second AI model audited the complete version and reported nine findings, one of them critical; all nine are corrected. The corrected file as a whole
  has not been audited again, and no human expert has reviewed it line by line. See section 15 of the README.
