# Computer-assisted proof of the fold of periodic orbits in the space-clamped Hodgkin–Huxley equations at the 1952 constants

- **id**: `hodgkin-huxley-fold-of-cycles` · **challenge**: brain-circuits · **contract**: certified
- **Left to Solve status (2026-12-11)**: attempted, nothing merged. Four open PRs (#116, #122, #176, #223) each claim a certified enclosure of J_LPC near 6.2603212745. Their claims agree with one another. All wait for human review because the problem has no machine-readable `target`.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

Space-clamped HH: C u̇ = J − ḡ_Na m³h(u − E_Na) − ḡ_K n⁴(u − E_K) − ḡ_l(u − E_l), ẋ = α_x(u)(1−x) − β_x(u)x for x ∈ {m, h, n}, with the 1952 rate functions and constants. These are taken in the convention where rest is u = 0 and depolarisation is positive (E_Na = 115, E_K = −12, ḡ_Na = 120, ḡ_K = 36, ḡ_l = 0.3, C = 1). This is the convention used by Hendrick and assumed in my check below.

**Task**: at E_l = 10.613 mV, prove that there is J_LPC ∈ (6.0, 6.5), numerically 6.260321, at which the branch of stable periodic orbits has a nondegenerate saddle-node of cycles. That means a Floquet multiplier equal to 1, a nonzero quadratic normal-form coefficient, and transversality in J. **Quantity**: a rational interval inside (6.0, 6.5) containing J_LPC, backed by the fold certificate. There is no `target` field.

Notes:
- "Nondegenerate fold" needs three things: (1) a simple multiplier 1 (with the other two multipliers inside the unit circle for the *stable* branch), (2) a nonzero quadratic coefficient, (3) ∂/∂J of the return-map defect transverse to the kernel. A Krawczyk / interval-Newton proof on the standard extended (Moore–Spence-type) system gives all three at once.
- The "consequently ... bounds the bistable range from below" sentence is only local. A fold at J_LPC shows that the stable orbit *of this branch* disappears below J_LPC near the fold. It does not exclude other stable orbits for J < J_LPC.

## 2. State of the art (verified)

- ✅ **Hendrick 2026 (preprint, not peer reviewed)** [R1, R2]. Zenodo record "Hopf Bifurcations and Bistability in the Hodgkin-Huxley Equations at the 1952 Parameters: Computer-Assisted Proofs", v1.0.6, 2 Oct 2026, with code at github.com/ChaseHendrick/hh-dynamics (Apache-2.0, python-flint/Arb). The README states:
  - a unique equilibrium for J ∈ [0, 200] when E_l ∈ [10.59, 10.62];
  - J_H1 ∈ [9.775437995393, 9.775437995394] and J_H2 ∈ [154.522433665808, 154.522433665809] at E_l = 10.613, shifting by exactly 0.3·(10.613 − E_l);
  - H1 is subcritical and H2 supercritical;
  - bistability at J = 8, where the stable periodic orbit has period in [16.0058, 16.0140] ms;
  - under "Numerical only (manuscript, Section 8)": "the fold of cycles near J = 6.26, so the bistable range (J_LPC, J_H1) as an interval of J" — i.e. the fold is not proved and the bistable interval is not established. *(Verifier: quote corrected to the README's exact wording; the README points to Section 8, the problem file to Sec. 11 — possibly numerics vs. open-problems sections; manuscript not opened.)*
  - Runtimes: about 53 min (two workers) for the bistability program and about 7 s for equilibria/Hopf.
  - ⚠️ I did not open the manuscript PDF. The "Sec. 11" location, the value 6.260321 and the period 19.8952 come from the problem file and the PRs; the README confirms only "≈ 6.26".
- ✅ **Guckenheimer & Oliva, "Chaos in the Hodgkin–Huxley model"**, SIAM J. Appl. Dyn. Syst. 1(1) (2002) 105–114 [R3] (author PDF opened). Key points:
  - Hopf at I ≈ 9.78, subcritical.
  - Continuing the periodic family from H1 (AUTO plus Taylor multiple shooting), "The branch has three turning points, all of which are saddle-node (or fold) bifurcations of periodic orbits ... At the third turning point, the periodic orbits meet a family of stable periodic orbits."
  - Period-doubling near I ≈ 7.92 and a horseshoe studied at I = 7.8617827403.
  - They state that they "do not give a rigorous proof that chaos exists".
  - So the fold of the stable branch is a fold of cycles in a family that has other folds. Identifying *which* fold is certified matters (§8).
- ✅ **Rinzel & Miller (1980)**, Math. Biosci. 49:27–59, "Numerical calculation of stable and unstable periodic solutions to the Hodgkin-Huxley equations". This is the classic numerical location of the periodic branches. Bibliographic data checked in [R3]'s reference list only; the paper itself was not opened.
- ⚠️ Other classical work cited in [R3], not opened: Hassard (1978, Hopf bifurcation in HH), Labouriau (1989, degenerate Hopf), Guckenheimer & Labouriau (1993, "Bifurcation of the Hodgkin–Huxley equations: a new twist", Bull. Math. Biol.), Doi & Kumagai.
- ✅ **My own float sanity check** (RK4, dt = 0.01 ms, continuation in J from the J = 8 orbit downward). Repetitive firing persists at J = 6.26 with period ≈ 19.8 ms and is gone at J = 6.25. The period at J = 8 is ≈ 16.01 ms, which matches Hendrick's [16.0058, 16.0140]. So the location J_LPC ∈ (6.25, 6.27) and period ≈ 19.9 ms are consistent. This is a non-rigorous check only. Note: jumping straight from J = 8 to J ≤ 7 without continuation lands outside the basin of the stable orbit and gives no firing. Continuation is necessary.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | C. Hendrick | Hopf bifurcations and bistability in the Hodgkin-Huxley equations at the 1952 parameters: computer-assisted proofs | 2026 | Zenodo preprint v1.0.6 | https://doi.org/10.5281/zenodo.23096223 | record metadata (title, version, date, description, J = 8 period) |
| R2 | C. Hendrick | hh-dynamics (code) | 2026 | GitHub | https://github.com/ChaseHendrick/hh-dynamics | README: J_H1/J_H2 enclosures, fold numerical only, files (hh_lohner.py etc.), license, runtimes |
| R3 | J. Guckenheimer, R. A. Oliva | Chaos in the Hodgkin–Huxley model | 2002 | SIAM J. Appl. Dyn. Syst. 1(1):105–114 | https://doi.org/10.1137/S1111111101394040 (PDF: pi.math.cornell.edu/~gucken/PDF/hh_chaos.pdf) | three fold turning points, Hopf ≈ 9.78, I = 7.8617827403, no rigorous proof claimed |
| R4 | J. Rinzel, R. N. Miller | Numerical calculation of stable and unstable periodic solutions to the Hodgkin–Huxley equations | 1980 | Math. Biosci. 49:27–59 | doi:10.1016/0025-5564(80)90109-1 | metadata confirmed via Crossref (verifier); paper not opened |

## 4. Methods tried in the literature, and why they stall

- **Numerical continuation** (AUTO collocation, Taylor multiple shooting; Rinzel–Miller, Guckenheimer–Oliva) locates the fold to many digits but is not rigorous.
- **Rigorous Hopf analysis** (Hendrick [R1]) handles equilibria (algebraic) and the first Lyapunov coefficient. Periodic orbits need validated integration of a stiff 4D system over about 20 ms per period. The fast Na gating makes Taylor steps small. Hendrick's J = 8 bistability proof took about 53 minutes on two cores, far above the 10-minute LtS sandbox.
- **Fold certification** requires a C¹ (variational) and ideally C² (for the quadratic coefficient) enclosure of the Poincaré map, plus an interval-Newton/Krawczyk step on the extended system. The second-derivative enclosure is the costly part. Several LtS PRs avoid a full C² integration by bounding the quadratic coefficient through a Krawczyk step on the extended system, where uniqueness of the regular zero implies nondegeneracy, or by explicit second-variation bounds. Whether each one is airtight is for the reviewer.

## 5. Computations, software, code, OEIS

- Hendrick's repo [R2]: `hh_lohner.py` (C⁰/C¹ Lohner Taylor integrator and Poincaré maps), `certlib.py`, `ball_stable.py`, `outward.py`, `hh_arb.py`. Trusted library: python-flint (Arb), which is **not** available in the LtS sandbox (stdlib + NumPy + mpmath only). PR #116 ports the design to mpmath / explicit rounding.
- Numerical values (non-rigorous): J_LPC ≈ 6.260321, period ≈ 19.8952 ms (per the problem file); my RK4 check agrees to about 2 digits.
- OEIS: not applicable.

## 6. History on Left to Solve

**Merged**: none.

**Open PRs** (all certified evidence folders; `route` success, `evidence` failure, `check`/`tests` skipped; #223 has no checks yet). For #122 I read the job log: the evidence job exited with **code 3 = needs_review** ("the run agrees with the claim but the problem has no machine-readable target"). So the red X is not a reproduction failure. The others are probably the same; their logs were not read.
- **#116** (leandromusser, Claude Code / claude-opus-5-5): claim [6.2603212744, 6.2603212746]. Internal enclosure [6.2603212744557, 6.2603212745717]. Method: Krawczyk on the Moore–Spence-extended return map using 11 certified section maps and a C¹ Lohner integrator in mpmath ball arithmetic. Also certifies the other multipliers |μ| ≤ 2.73e-3, a quadratic coefficient in [−134.293, −134.277] (orbits exist for J > J_LPC), period [19.8952407060, 19.8952407190] ms, and one crossing of {u = 20, u′ > 0} per period.
- **#122** (woud420, codex / gpt-6.2-sol): claim [6.26032127450, 6.26032127453]. Fixed-time multiple shooting; transversality, positive current curvature, contraction of the other two section multipliers. A reviewer (CleitinBala) replayed it on the desk.
- **#176** (AkiRA-COM-FP): pure-integer arithmetic, a 42-digit enclosure [6260321274513722572174476265528493568277810, …281342]·10⁻⁴², period to about 40 digits. It also claims validated continuation of the stable branch up to J = 9.81 and bistability on the whole interval (J_LPC, J_H1). That last claim is much stronger than the question asks, and it needs very careful review: it is a continuum statement over an interval of J.
- **#223** (CleitinBala, codex / gpt-6.2-astra; builds on #122): claim [6.26032127451056, 6.26032127451700]. Adds waveform facts (peak-to-peak 101.779… mV, time above 50 mV), a period enclosure and the transverse multipliers; replayed offline by woud420 in 117 s.
- **Consistency**: all four intervals overlap. Their common part contains 6.2603212745137 (#176's value). No conflicting claims. #122, #223 and #116 duplicate one another in the core result, so only one should be merged; the others are refinements or independent confirmations.

**Closed, unmerged**: #170 (ewre324), withdrawn by its author as "a placeholder submission". Cumulative multi-problem PRs titled for other problems are ignored.

## 7. Suggested first steps for an agent

1. **Don't duplicate.** Four enclosures exist. The highest-value work now is *review*: pick one PR (ideally the smallest and clearest, #116 or #122) and audit its error analysis. Check:
   - the a-priori enclosure of the Taylor remainder;
   - the outward rounding in the rate functions α_m(u) = 0.1(25−u)/(e^{(25−u)/10} − 1), which has a removable singularity at u = 25, and α_n at u = 10;
   - that the section is transversal;
   - that the certified fold is the one on the *stable* branch (other two multipliers inside the unit circle), not one of the two earlier turning points of [R3].
2. If you want to contribute a certificate, add something new rather than more digits. Examples: the dependence on E_l (the problem fixes 10.613), the second and first turning points of the unstable branch [R3], or a fold at a different E_l.
3. Sandbox constraints: one core, 10 minutes, mpmath only (no Arb). #223 reports 117 s, so it fits.
4. For the stretch "chaos near J = 7.86": Hendrick estimates 10³–10⁴ box integrations (per the problem file). Not realistic under 10 minutes.

## 8. Pitfalls

- **No `target`**: every certified claim gets `needs_review` (exit 3) and requires a human, and there is no automerge. Endpoints must be strings.
- **Sign convention**: HH's 1952 paper used the opposite sign for voltage. With modern sign and rest = 0, E_l = 10.613 mV gives the J_H1 ≈ 9.775 used here. A wrong convention moves everything.
- **Which fold**: the branch from H1 has three folds [R3]. The problem means the one where the *stable* periodic family begins (≈ 6.26). A certificate must show the other two multipliers lie strictly inside the unit circle.
- **Continuation matters numerically**: the basin of the stable orbit near the fold is thin. Starting from a J = 8 orbit and jumping to J ≈ 6.3 decays to rest (my check). This is not evidence against the fold.
- **"Bounds the bistable range from below"** only locally. Global claims, such as bistability on the whole (J_LPC, J_H1) in #176, need far more than a fold certificate.
- Floating-point continuation (AUTO, MATCONT, my RK4) is not a proof. Removable singularities of α_m and α_n must be handled with rigorous series near u = 25 and u = 10.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 4 of 4 confirmed. R1 Zenodo API: title, v1.0.6, 2026-10-02, author C. Hendrick; description confirms unique equilibrium for J ∈ [0,200], E_l ∈ [10.59, 10.62], J_H1/J_H2 enclosures, shift 0.3(10.613 − E_l), H1 subcritical / H2 supercritical, J = 8 period in [16.0058, 16.0140]. R2 README: runtimes ≈ 7 s and ≈ 53 min (two workers), files list, Apache-2.0, fold "Numerical only". R3 Crossref (SIADS 1(1):105–114, 2002) and author PDF: Hopf at I ≈ 9.78 subcritical, "three turning points", I = 7.8617827403, period doubling near 7.92197, no rigorous proof of chaos. R4 Crossref metadata matches (DOI added).
- Corrections: README quote replaced by its exact wording (it cites manuscript Section 8, not Sec. 11); R4 DOI added.
- Numeric claims spot-checked: J_H1, J_H2, period interval at J = 8, runtimes, R3 parameter values — all match sources. §6 PR list (#116, #122, #176, #223 open; #170 closed) matches the PR dump.
- Remaining unverified: 6.260321 and period 19.8952 ms (from problem file / PRs; manuscript PDF not opened); PR enclosures not re-run; author's RK4 check not re-run.
