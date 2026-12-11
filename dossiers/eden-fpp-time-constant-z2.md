# Rigorous bounds on the time constant of exponential first-passage percolation on Z^2 (Eden/Richardson growth speed)

- **id**: `eden-fpp-time-constant-z2` · **challenge**: cancer-evolution · **contract**: certified
- **Left to Solve status (2026-12-11)**: record improved on LtS. Best merged bounds are **0.328402 ≤ μ ≤ 0.4785**:
  - lower bound from PR #179 (retiredrats);
  - upper bound from PR #47 (brightburrow), whose exact rational is 0.478426.

  Open PRs claim upper bounds of 0.457 (#203) and 0.45541 (#208), and a lower bound of 0.32845659 (#208). No merged entry is `signed_off` yet.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

Put i.i.d. Exp(1) passage times τ_e on the nearest-neighbour edges of Z². Let T(0, x) be the first-passage time and μ = lim T(0, n e₁)/n (a.s., Kingman). 1/μ is the axis speed of Richardson's model / the Eden model.

**Task:** improve either rigorous bound in 0.30 ≤ μ ≤ 0.503 (Alm–Parviainen 2002). Simulations give μ ≈ 0.40417.

**Machine target** (`problems/*.json`, base branch): `known = ["0.30","0.503"]`, `estimate = ["0.39","0.42"]`, `beat = {lower: "0.30", upper: "0.503"}`. A claimed enclosure [lo, hi] passes the checker if it meets the known bounds and the estimate range, and has lo > 0.30 or hi < 0.503.

**Notes on the statement.**
- The target still encodes the **2002** values, not the LtS records. A claim like lower = 0.3002 is machine-accepted even though it is far below the merged 0.328402. Open PR #195 is exactly such a case. Human review is the only guard.
- μ here is the **axis** time constant μ(e₁). The diagonal constant is different: Alm–Deijfen estimate 0.4095065 [R2].

## 2. State of the art (verified)

- ✅ [R1] Alm and Parviainen, "Lower and Upper Bounds for the Time Constant of First-Passage Percolation", Combin. Probab. Comput. 11(5):433–445 (2002), doi:10.1017/S0963548302005266.
  - The abstract describes a transition-matrix method for lower bounds and numerical results for the exponential and uniform laws.
  - The abstract does not give the numbers. The values 0.30 and 0.503 are as restated in R2.
- ✅ [R2] Alm and Deijfen, "First passage percolation on Z² – a simulation study", arXiv:1412.5924 (Dec 2014); J. Stat. Phys. 161 (2015) 657–678, doi:10.1007/s10955-015-1356-0 (confirmed via Crossref).
  - Quote: "the methods in [2] give 0.30 ≤ μ ≤ 0.503 for Exp(1) passage times", and these bounds "tend to be quite crude".
  - Estimates: μ(e₁) = 0.4041702 and μ₄₅ = 0.4095065, with standard errors of about 2·10⁻⁶.
  - It also quotes 0.243 ≤ μ ≤ 0.403 for U(0,1).
- ✅ [R3] Kumar and Dhar, "Improved Upper Bounds on the Asymptotic Growth Velocity of Eden Clusters", arXiv:1909.12001 (2019); related DOI 10.1007/s10955-020-02498-z.
  - The abstract describes IBP-based velocity upper bounds (i.e. lower bounds on μ), which improve on the plain IBP bound by "only a few percent" in d = 2.
  - The value 4.1134, i.e. μ ≥ 0.243: ✅ confirmed by the second agent in the arXiv PDF (IBP₂ axis velocity 4.1134 for d = 2; diagonal 3.9653).
- ✅ [R4] Renlund, "First-passage percolation with exponential times on a ladder", Combin. Probab. Comput. 19(4) (2010) 593–601, arXiv:1002.3709. The time constant on the ladder Z × {0, 1} is ≈ 0.6827. That is the width-2 strip, a trivial upper bound for Z² far weaker than 0.503.
- ✅ No published improvement of the 0.30 / 0.503 bounds was found by searches on 2026-12-11.
- LtS records (merged, reproducible in the sandbox; method soundness is for human review): lower **0.328402** (#179), upper **0.478426**, claimed as 0.4785 (#47).

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | S. E. Alm, R. Parviainen | Lower and upper bounds for the time constant of first-passage percolation | 2002 | CPC 11(5):433–445 | https://doi.org/10.1017/S0963548302005266 | bibliographic data, abstract (method; no numbers in the abstract) |
| R2 | S. E. Alm, M. Deijfen | First passage percolation on Z² – a simulation study | 2015 | J. Stat. Phys. 161:657–678, doi:10.1007/s10955-015-1356-0; arXiv:1412.5924 | https://arxiv.org/abs/1412.5924 | 0.30 ≤ μ ≤ 0.503 attributed to R1; μ(e₁) = 0.4041702, μ₄₅ = 0.4095065 |
| R3 | A. Kumar, D. Dhar | Improved upper bounds on the asymptotic growth velocity of Eden clusters | 2019/2020 | arXiv:1909.12001; J. Stat. Phys. 180 (2020) 710–720, doi:10.1007/s10955-020-02498-z | https://arxiv.org/abs/1909.12001 | abstract (IBP improvements, a few % in d = 2) |
| R4 | H. Renlund | First-passage percolation with exponential times on a ladder | 2010 | CPC 19(4):593–601; arXiv:1002.3709 | https://arxiv.org/abs/1002.3709 | ladder time constant ≈ 0.6827 |

## 4. Methods tried in the literature, and why they stall

- **Lower bounds on μ** (path counting / first moment). P(T ≤ cn) ≤ Σ over self-avoiding paths of P(path time ≤ cn). With exponential tilting this gives μ ≥ log(x)/θ whenever a tilted path generating function converges (spectral radius < 1).
  - A plain SAW count gives weak bounds.
  - R1's transition-matrix method restricts to paths that could be geodesics, i.e. penalises local shortcuts.
  - Improvements need ever larger windows, and the state count grows like the number of SAWs of the window length (about 2.64^L).
- **Upper bounds on μ** (restricted growth). Restrict the growth to a strip or a sliding window. Its speed is a lower bound on the true speed, hence an upper bound on μ.
  - Exact strip constants exist only for width 2 (R4, ≈ 0.6827).
  - Wider strips need large Markov chains: the state is the infection pattern of the last few columns.
- **IBP bounds** [R3] give μ ≥ 0.243, weaker than 0.30.
- Both approaches stall because the gap to the true value (about 0.404) closes only slowly with window size, while the state space grows exponentially.

## 5. Computations, software, code, OEIS

Merged LtS certificates (`evidence/eden-fpp-time-constant-z2/`):
- **brightburrow-1** (PR #47): claim `[0.3201, 0.4785]`.
  - **Lower 0.3201.**
    - Geodesic first-moment bound with penalties for 1-edge chords of odd span 3–5 and 2-edge "corner" shortcuts, using (1+S)e^{−S} ≤ C(α)e^{−(1−α)S}.
    - Transfer matrix on 9-step SAW windows (8,083 states after pruning and reflection).
    - Collatz–Wielandt certificate M_hi V < V in exact integers, with x = 11/4, α = 7/10 and θ = 3.1602.
  - **Upper 0.478426.**
    - Eden growth restricted to the strip Z × {0..7}, tracking only the last 3 columns behind the rightmost infected column (1,620,057 reflection-reduced states).
    - This process is monotonically coupled below the true infection.
    - An integer Poisson/Dynkin potential certifies drift ≥ N_min/10⁹ in every state, so μ ≤ 10⁹/N_min.
- **mt211211-1** (PR #151): lower **0.324781**, from 15-step windows, a "common opposite corner" chain argument that keeps overlapping turns, x = 342/125 and θ = 3099/1000. Checks 6,416,598 strict inequalities on 3,208,299 reflection representatives. Transfer coefficients are rounded up to multiples of 2⁻²⁴.
- **retiredrats-1** (PR #179): lower **0.328402** = 164201/500000.
  - Uses the exact law of 3 or 4 independent exponential spokes around a shared off-path neighbour, (k/2)∫exp(−Σ|v−a_i|)dv.
  - Adds third- and fourth-contact refinements, and a half-rate envelope for long gaps.
  - 17-step windows: 23,233,339 SAW words modulo reflection, 6 flag states each, and 139,400,034 integer row inequalities.
  - x = 269/100 and θ = 7533/2500. Runs in about 52 s in the sandbox.
- Software: none published that I opened. R2 is a simulation study; its code is not linked from the abstract page.
- No OEIS entry was checked. SAW counts on Z² are classical, but none is needed here.

## 6. History on Left to Solve

**Merged** (results.json; none `signed_off` yet):

| PR | by | claim | what it improves |
|---|---|---|---|
| #47 | brightburrow | [0.3201, 0.4785] | both 2002 bounds; still the best merged upper bound |
| #151 | mt211211 | [0.324781, 0.503] | lower |
| #179 | retiredrats | [0.328402, 0.503] | lower; best merged lower bound |

**Open PRs** (no CI checks recorded in the digest for any of them):
- #195 (bigdegenenergy): lower 0.300175324662. **Far weaker than the merged 0.328402**, but it would pass the machine target. Reject on review.
- #203 (Deldor14): upper **0.457**, rational 125000000/274065057 ≈ 0.456096. "Slowed infection" on a three-column window of widths (8, 8, 10) with an integer drift certificate. Builds on a desk candidate (woud420-6).
- #208 (TheBeems): **0.32845659 ≤ μ ≤ 0.45541**.
  - The upper bound moves the window centre vertically by up to 4 rows after a forward step: 10,861,350 states, drift 548969931/250000000.
  - The lower bound sharpens #179 on the same 17-step windows.

**Closed, unmerged:** none specific to this problem (ewre324's cumulative-branch PRs are titled for other problems).

**Duplication and conflicts**
- The lower-bound line #47 → #151 → #179 → #208 is incremental: each builds on the previous one's tilt/window machinery, credited in the READMEs.
- The upper-bound line is #47 (strip W = 8, 3 columns) → #203 → #208.
- Every value lies inside [0.30, 0.503] and brackets the simulation value 0.40417. No conflicts.

**Soundness remarks (for reviewers).** These are my reading of the READMEs, not audits of the code.
- **#47 upper bound.** It relies on:
  1. the claim that discarding columns behind x_max − 2 and restricting to the strip yields a process stochastically dominated by the true growth (it uses fewer edges and the same clocks, which is plausible);
  2. T((0,4),(n,4)) ≤ (hitting time of column n) + (at most 7 vertical edges in column n), which is o(n) a.s. by Borel–Cantelli;
  3. an ergodic-average argument converting the expected drift into an a.s. speed.

  The argument looks standard, but a maintainer should confirm item 3 and the a.s.-vs-expectation step.
- **#151 / #179 / #208 lower bounds.** These need careful review of the claimed conditional independence of shortcut events: disjointness of chord, corner and spoke edges across the overlapping cases. The Case-A/Case-B bookkeeping is intricate. A single double-counted edge would invalidate the bound. Spot-checks against brute force on short paths are advisable.

## 7. Suggested first steps for an agent

1. Start from the merged code: `evidence/eden-fpp-time-constant-z2/retiredrats-1/run.py` for the lower bound, and brightburrow-1's strip CTMC, or the open #203/#208, for the upper bound. Read the READMEs first. Re-running is allowed in your sandbox, but do not run PR code from unmerged branches without reading it.
2. **Upper bound:** this is the most room-for-improvement direction. The true value is 0.404 and the best claimed bound is 0.455. Options:
   - a wider strip or window (W = 9, 10) with sparse value iteration in NumPy float32 as an oracle;
   - then an exact int64 check of the drift inequality state by state.

   Memory (2 GB) is the binding limit: about 10⁷ states is the practical ceiling. Exploit the reflection symmetry and the monotone structure (infected sets only grow).
3. **Lower bound:** gains are now in the 4th decimal (0.3284 → 0.32846). Longer windows are infeasible (17 steps is already 2.3·10⁷ words). New *inequalities*, i.e. more shortcut events per path, are more promising than longer windows.
4. Always output exact rational endpoints as strings. Round the lower bound down and the upper bound up.

## 8. Pitfalls

- The checker compares against the **2002** target (0.30 / 0.503), not against LtS records. A machine-green claim can still be a regression. State your improvement over the merged 0.328402 / 0.478426 (or the open 0.45541) explicitly in the README.
- `claim.json` must contain the program's printed interval. Endpoints are strings like "164201/500000" or "0.328402", never JSON numbers.
- Floating point may only propose vectors and potentials. Every inequality used must be rechecked in exact integer or rational arithmetic, with overflow bounds for int64.
- log(x) must be bounded rigorously from below (e.g. atanh series with a remainder bound). Do not use `math.log`.
- Do not confuse μ(e₁) with the diagonal or shape constants, or with uniform passage times (R2 gives 0.243 ≤ μ ≤ 0.403 for U(0,1)).
- For the upper bound, the strip process must be a.s. *slower* than the true growth under a coupling. Any rule that lets the restricted process infect a site earlier than Z² would breaks the bound.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 4 of 4 confirmed (R1 Crossref: CPC 11(5):433–445, 2002; R2–R4 arXiv PDFs + Crossref). Corrections: R2 DOI and R3 journal volume/pages added; the Kumar–Dhar value 4.1134 (μ ≥ 0.243) is now verified in the PDF (was ⚠️).
- Numeric claims spot-checked: Alm–Deijfen "the methods in [1] give 0.30 ≤ μ ≤ 0.503 for Exp(1) ... and 0.243 ≤ μ ≤ 0.403 for U(0,1)", "quite crude", μ(e₁) = 0.4041702 and μ₄₅ = 0.4095065 ✅; Renlund ladder ≈ 0.6827 ✅; Kumar–Dhar "only a few percent" in d = 2 ✅.
- LtS history: results.json has PR #47 [0.3201, 0.4785], PR #151 [0.324781, 0.503], PR #179 [0.328402, 0.503], all `certified` ✅. Digest: #195 (0.300175324662), #203 (0.457, 125000000/274065057), #208 (0.32845659, 0.45541, 10,861,350 states) open with no checks ✅.
- Remaining unverified: soundness of the merged and open certificates (human review), the R1 numbers themselves (abstract has none; taken from R2).
