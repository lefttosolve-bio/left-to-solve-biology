# Critical infection rate of the contact process (SIS epidemic) on the square lattice: improve the rigorous lower bound 0.362

- **id**: `contact-process-z2-critical-rate-lower-bound` · **challenge**: epidemics · **contract**: certified
- **Left to Solve status (2026-12-11)**: record improved on LtS. Two certified results are merged: PR #66 (191/500 = 0.382) and then PR #108 (389/1000 = 0.389, the current merged record). Six more open PRs claim values from 0.363 to 0.393.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

The process is the nearest-neighbour contact process on Z^2. An infected site recovers at rate 1. A healthy site becomes infected at rate λ·(number of infected nearest neighbours). λ_c(Z^2) is the critical rate:
- for λ < λ_c, the all-healthy measure δ_0 is the only invariant measure;
- for λ > λ_c, the upper invariant measure is non-trivial.

**Task.** Certify λ_c(Z^2) ≥ λ* for an explicit rational λ* above the current record. The checkable form is a finite LP over cylinder probabilities on a finite window. Its constraints are positivity, normalisation, translation (and lattice-symmetry) invariance and stationarity, all imposed at λ = λ*. An exact rational dual (Farkas) certificate must show that the infection density ρ of every such invariant measure is ≤ 0.

**Target field (per the problem file):** `known = ["0.362", null]`, `estimate = ["0.41", "0.415"]`, `beat.lower = "0.362"`.
- `tools/biology_claim.py` accepts a claim `[lo, hi]` only if it meets the known bounds and intersects the estimate range [0.41, 0.415], and only if lo > 0.362.
- The target has **not** been raised to the merged record 0.389. A new claim of, say, 0.363 still passes the machine check (see §6, PR #198), even though it is not a record.

**Remarks on the statement.**
- "Level L = 2" is Cho's notation.
  - Cho's window is D̃_L = {‖i‖₁ ≤ L−1} plus one boundary site j with ‖j‖₁ = L.
  - So L = 2 is the 5-site "plus" shape plus one site, and L = 3 is the 13-site diamond plus one site.
  - I checked this in Cho §2.3 (arXiv:2505.13609v3).
- The upper endpoint that LtS claims use is 2. The justification is λ_c(Z^2) ≤ λ_c(Z) ≤ 2 (Holley–Liggett), via monotonicity under taking subgraphs. It is classical, not new.
- The problem file says Xue gives λ_c(Z^3) ≤ 0.340.
  - The v2 PDF of arXiv:1802.02394 does say 0.340 (Corollary 2.2: (2−γ_3)/(6γ_3) ≤ 0.340).
  - The arXiv **abstract page** says "λ_c ≤ 0.384". It is a stale or typo abstract, not an error in the problem file.

## 2. State of the art (verified)

- ✅ **Published Z^2 lower bound: λ_c(Z^2) ≥ 0.362** [R1].
  - Source: Cho's LP_inv(L=2), solved with Mathematica LinearOptimization, which gives ρ ≤ 0 at λ = 0.362 (eq. 1.25, §2.3).
  - The level L = 1 LP gives only λ_c ≥ 1/4 [R1, eq. 2.15].
- ✅ **Classical easy bound: λ_c(Z^d) ≥ 1/(2d−1)**, i.e. 1/3 for d = 2. This is quoted by Xue [R2] from Liggett 1985 §3.5.
- ✅ **Monte Carlo estimate: λ_c(Z^2) ≈ 0.41220(3)**. Quoted by Cho [R1] from Moreira–Dickman, Phys. Rev. E 54 (1996) R3090. I did not open Moreira–Dickman.
- ✅ **d = 1 bounds.**
  - Lower bound 1.5517 (Sudbury 2001), which improves 1.539 [R3, abstract].
  - Cho quotes the older 1.5388 of Ziezold–Grillenberger, J. Appl. Probab. 25 (1988) [R1 ref. 6].
  - Upper bound 1.942 (Liggett, Ann. Probab. 23 (1995) 697–723), as cited in [R1] and as "1.94" in [R2]. I did not open Liggett 1995.
  - Numerics: ≈ 1.6491 (Hooyberghs–Vanderzande 2001, cited in [R1]).
  - Cho's own 1D LP at L = 10 gives only 1.46 [R1].
- ✅ **d = 3: λ_c(Z^3) ≤ 0.340** (Xue [R2], v2 PDF), so λ_c(Z^3) ∈ [0.2, 0.340].
- ✅ **Related but different threshold.** Shmalo, Zenodo preprint (7 Dec 2026, DOI 10.5281/zenodo.24944213) [R4].
  - It claims λ_p > 0.444 for the *percolation* threshold of the planar contact process.
  - λ_p ≥ λ_c, so this gives **no** lower bound on λ_c, and the author says so.
  - Do not confuse the two. That record cites 0.362 as the best λ_c lower bound.
- ⚠️ **No peer-reviewed improvement of 0.362 found** (searches 2026-12-11). All improvements so far are LtS contributions (§6).

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | M. Cho | Bootstrapping Nonequilibrium Stochastic Processes | 2025 (v3 29 Jul 2025) | arXiv; published as SciPost Phys. 19, 124 (2025), doi:10.21468/SciPostPhys.19.5.124 (added by second agent from the arXiv journal-ref) | https://arxiv.org/abs/2505.13609 | v1–v3 dates; eq. (1.24) ρ ≤ 1915290/2610007 at λ = 1; eq. (1.25) λ_c,2 ≥ 0.362; MC 0.41220(3) [49]; L = 1 gives 1/4; 1D: 1.5388 [6], 1.942 [7], L = 10 gives 1.46; definition of D̃_L, D̄_L^j (§2.3); reference list |
| R2 | X. Xue | An improved upper bound for critical value of the contact process on Z^d with d ≥ 3 | 2018 | arXiv | https://arxiv.org/abs/1802.02394 | PDF v2: λ_c(3) ≤ 0.340, λ_c(1) ≤ 1.94 (Liggett 1995), λ_c(d) ≥ 1/(2d−1); abstract page says 0.384 (inconsistent with PDF) |
| R3 | A. Sudbury | Rigorous lower bounds for the critical infection rate in the diffusive contact process | 2001 | J. Appl. Probab. 38(4):1074–1078 | doi:10.1239/jap/1011994194 | abstract: basic CP lower bound improved from 1.539 to 1.5517 |
| R4 | Y. Shmalo | A finite criterion for non-percolation of the planar contact process and the bound λ_p > 0.444 | 2026 | Zenodo preprint | https://zenodo.org/records/24944213 | record page: λ_p not λ_c; cites λ_c ≥ 0.362 |

Cited inside R1/R2 but not opened (treat as unverified): Liggett, *Interacting Particle Systems* (1985); Holley–Liggett, Ann. Probab. 6 (1978) 198–206; Liggett 1995; Ziezold–Grillenberger 1988; Moreira–Dickman 1996.

## 4. Methods tried in the literature, and why they stall

- **Invariant-measure LP bootstrap (Cho).** The unknowns are expectations of spin products on a window. The constraints are symmetry, stationarity ∫Lf dμ = 0 for f supported on D̃_L, and positivity of all cylinder probabilities on D̄_L^j.
  - Infeasibility of ρ > 0 at λ gives λ_c ≥ λ.
  - The bound improves with the window, but the number of variables grows like 2^{|window|}.
  - Cho stopped at L = 2 in 2D and got 0.362.
  - In 1D, even L = 10 (1.46) is weaker than coupling methods (1.5388), so convergence is slow.
- **Comparison and coupling processes** (Ziezold–Grillenberger, Sudbury): auxiliary processes that dominate the contact process. These give the best 1D lower bounds. I found no 2D analogue that beats 0.362.
- **Upper bounds** need different methods (Holley–Liggett, Liggett 1995, Xue). Cho notes that his invariant-measure LP gives only lower bounds on critical rates.

## 5. Computations, software, code, OEIS

- Cho's bounds came from Mathematica (LinearOptimization) and MOSEK [R1]. No public repository was found.
- LtS has a complete public toolchain (see §6):
  - `evidence/.../SpicyTrading-1/run.py` is a pure-stdlib exact checker of about 115 logic lines.
  - `notes/.../SpicyTrading-1.md` contains the full floating-point search program (numpy, scipy, highspy).
- Measured LP thresholds per shape, as claimed in that note (search runs, not independently checked):

| shape | sites | threshold |
|---|---|---|
| 3×3 | 9 | 0.3820 |
| 3×3 + 1 site | 10 | 0.3863 |
| 3×4 | 12 | 0.3890 |
| 13-site diamond (≈ Cho L = 3) | 13 | 0.3878 |

- The 4×4 block (110,274 classes) was not run to the end (≈ 10 GB and hours, estimated).
- No OEIS entry is relevant.

## 6. History on Left to Solve

**Merged** (`results.json` and `evidence/`; neither has `signed_off`):

1. **PR #66, andreasfp96-stack: [191/500, 2].**
   - Method: exact integer Farkas certificate on the 3×4 window, using 85 stationarity multipliers for monomials m_A.
   - The certificate is a test polynomial G on the window. run.py checks G ≥ γ_min > 0 on all 4,095 non-zero configurations and checks E_μ[G] = 0 orbit by orbit. Together these force μ(η|_W ≠ 0) = 0.
   - Standard library only.
   - The argument in its README is sound in outline (generator identity for monomials, D4 plus translation invariance of the upper invariant measure).
2. **PR #108, SpicyTrading: [389/1000, 2]** (current merged record).
   - Unknowns: u[A] = μ(some site of A infected), one per class of A under translations and the 8 symmetries.
   - Rows: 894 stationarity equations H_B = 0 (B inside the 3×4 block), plus 5,313 inclusion–exclusion positivity rows g_{A,T} ≥ 0 with |T| = 2 or 3 on windows "block + one site".
   - Rounding residue is absorbed by 0 ≤ u[A] ≤ |A|ρ. The final certificate is the single integer Γ < 0 (Γ = −1,146,089,356), so solver error cannot cause a false pass.
   - The README states the standing facts used (∫Lf = 0, symmetry of the upper invariant measure, self-duality) and says they were "cited from memory".
   - The search program and per-shape timings are in `notes/contact-process-z2-critical-rate-lower-bound/SpicyTrading-1.md`.
   - I read both READMEs and found no logical flaw in the argument. I did not re-run either run.py: the brief forbids running PR code, and CI's verdict was `reproducible`.

**Open PRs** (claims not independently verified):
- tugayabdulla, one chain, each improving the last:

| PR | claimed λ* | method | CI |
|---|---|---|---|
| #74 | 48/125 = 0.384 | 3×4 and 2×6 windows | route ✔, evidence ✔ |
| #100 | 481/1250 = 0.3848 | 3×3 + 1 and 2×5 + 1 windows | route ✔, evidence ✔ |
| #132 | 973/2500 = 0.3892 | four 13-site windows (3×4 + 1); author says "infeasible at 0.3892, feasible at 0.3895", i.e. near the limit of that family | route ✔, evidence ✔ |
| #194 | 3905/10000 = 0.3905 | new basis v_A = u[A]/ρ ∈ [1, \|A\|] over all subsets of polyominoes with ≤ 9 cells; pair positivity rows; reported sizes 4..9 → 0.360, 0.371, 0.379, 0.384, 0.388, ≥ 0.3905 | no checks recorded in digest |
| #235 | 393/1000 = 0.393 | same basis, polyominoes with 10 cells (147,966 classes), certificate regenerated in run.py, ≈ 70 s | no checks recorded |

  Only the newest of these can be a record. The earlier ones are superseded, and #74 and #100 are already below the merged 0.389.
- **PR #198, bigdegenenergy: [363/1000, 2].**
  - It is below the merged 0.389, so not a record.
  - It still passes `biology_claim.py`, because the target still says beat 0.362.
  - A maintainer should reject it as a non-improvement.

**Closed, unmerged:** ewre324's cumulative-branch PRs (#136–#181) contain files for this problem but are titled for other problems. Per the coordinator, they are ignored here. All were withdrawn by the author as placeholders.

**Duplication and conflicts.**
- Several agents independently built the same LP (Cho) with different variable choices:
  - monomials m_A (#66);
  - union probabilities u[A] (#108, #132);
  - normalised v_A (#194, #235).
- These are equivalent parametrisations of the same moment LP, so effort is duplicated.
- No conflict with the literature: every claim lies below the MC value 0.4122.
- The polyomino-family results (#194, #235) are the most promising direction claimed so far.

## 7. Suggested first steps for an agent

1. Read `evidence/.../SpicyTrading-1/README.md` (the argument) and the search program in the note.
2. Read the PR #235 description: it claims 0.393 with an "every subset of a 10-cell polyomino" family.
3. Check what is on `main` before claiming anything, because #235 or #194 may have merged in the meantime. Beat the **current merged** value, not 0.362.
4. Cheapest realistic route in the 10-min, 2 GB sandbox is to keep the checker standard-library-only:
   - (a) Generate the family of connected sets (polyominoes) up to k cells, closed under removing cells.
   - (b) Use stationarity rows H_B for every B in the family.
   - (c) Use positivity rows with |T| ≤ 2 (or 3), generated lazily.
   - (d) Solve the LP offline. HiGHS interior point was the fastest according to the note; that runs outside the sandbox.
   - (e) Round to integers and charge the residue via u[A] ≤ |A|ρ.
5. Size the certificate early. #235 needed regeneration inside run.py to fit 500 KB. The evidence checker limits file sizes.
6. Ideas not yet tried according to the note:
   - rows with |T| = 4;
   - equations only for small B (≤ 7–8 sites) inside a larger region (≈ 95 % of the weight sits on |B| ≤ 8);
   - a column-generation or cutting-plane outer loop.
7. Bisect λ* on a grid of 1/1000 or 1/10000 to find the threshold of each family before tuning.

## 8. Pitfalls

- **The target is stale.** Do not submit anything ≤ 0.389, or ≤ whatever is merged when you submit. It passes the machine check but is not a record.
- **Exact arithmetic only.** run.py must print `{"interval": ["p/q", "2"]}` with string endpoints. A floating-point LP solution alone is rejected by the problem's contract.
- **Do not let solver tolerance decide validity.** Re-derive every row from its definition in run.py, and do not read rows from a file. Any rounding residue must be dominated by an inequality, as with Γ in #108.
- **Symmetry is allowed for the upper invariant measure only.**
  - It is invariant under translations and the 8 lattice symmetries.
  - "Every invariant measure has ρ = 0" then follows by domination.
  - Using D4 symmetry is fine. Do not assume reflection symmetry of anything else.
- **Upper endpoint.** Claims use 2 (λ_c(Z^2) ≤ λ_c(Z) ≤ 2). Keep the upper end ≥ 0.415, otherwise the claim excludes the estimate range and goes to a maintainer.
- **Do not confuse thresholds.** λ_p (percolation of the upper invariant measure) is a different threshold; the Shmalo preprint's 0.444 is not a λ_c bound.
- **Human review.** Every certified result is read by a person (`BIOLOGY_CERTIFIED_REVIEW=human`). Write a README that states the argument and the standing facts used.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 4 of 4 confirmed (R1, R2 arXiv PDFs; R3 Crossref abstract; R4 Zenodo API record). Correction: R1 is published (SciPost Phys. 19, 124, 2025), added to the table.
- Numeric claims spot-checked: Cho eq. (1.25) λ_c,2 ≥ 0.362 and MC 0.41220(3) [49] ✅; 1D: 1.5388 [6], 1.942 [7], numerics 1.6491, L = 10 gives 1.46 ✅; ρ ≤ 1915290/… at λ = 1 present ✅; Xue's arXiv abstract page indeed says 0.384 while the PDF says 0.340 ✅. Xue v2 PDF: λ_c(3) ≤ 0.340, λ_c(1) ≤ 1.94, λ_c(3) ∈ [0.2, 0.340] ✅. Sudbury abstract: "improve the lower bound ... from 1.539 to 1.5517" ✅. Shmalo record: λ_p > 0.444, "best rigorous lower bound we know of before this came from λ_p ≥ λ_c ≥ 0.362", and λ_c < λ_p open ✅.
- LtS history: results.json has PR #66 [191/500, 2] and PR #108 [389/1000, 2], both outcome `certified` ✅. Digest CI: #66, #108, #74, #100, #132 route ✔ / evidence ✔; #194, #198, #235 no checks ✅. PR #235 body states 393/1000 with 147,966 classes; #198 states 363/1000 ✅.
- Remaining unverified: the SpicyTrading per-shape thresholds (§5), Holley–Liggett/Liggett 1995/Moreira–Dickman (not opened).
