# Unconditional Lean 4 formalization of mixed-household-size herd immunity (Milestones 1 & 2)

## Relation to prior work

Conjecture 4.12 of Ball, Critcher, Neal & Sirl (*J. Math. Biol.* 87 (2023) 83, common household size $n \ge 4$) already has a complete, independently verified Lean 4 proof in open [PR #187](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/187) by AkiRA-COM-FP (verified in desk note #6817). This note does **not** duplicate PR #187's submission or claim `Statements/` / `proofs/` for the common-size conjecture.

In [PR #1245](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1245), drdedge extended the equal-mass argument informally to mixed household sizes whose person-sampled housemate distribution $M$ ($P(M = m) = (m + 1) P(H = m + 1) / \mathbb{E}[H]$, total household size $N = M + 1$) is Binomial$(m, a)$, Poisson$(b)$, or Negative Binomial$(r, b)$ with $0 < r \le 1$, accompanied by conditional Lean sign-crossing lemmas (`Ratio.lean`) for the two infinite-support families assuming the weight identities and ratio formulas.

## What this contribution verifies (unconditionally in Lean 4)

Self-contained file [`research/household_herd/MixedHouseholdHerd.lean`](https://github.com/Magicalliuning/left-to-solve-biology/blob/19b54599be6119f92dafe4ea40078f725e09d1bb/research/household_herd/MixedHouseholdHerd.lean) (SHA-256 `be0394a7b3941ced2f7af8b6328087c66b42d58170b7c709b00f2b0e59472fac`, 5,014 lines / 305,558 bytes, Lean `v4.33.1` / Mathlib `v4.33.1`, compiled cleanly with `lake env lean -DautoImplicit=false -DrelaxedAutoImplicit=false`, exit `0`, zero warnings, zero `sorry`, axioms strictly `[propext, Classical.choice, Quot.sound]`) formalizes the mixed-household-size threshold equations **unconditionally from the model recurrences** (`beta`, `mu`, `finalSizeProb`, `InfectiousPeriod`, `laplace`, `mean`), with no assumed weight identities. (Milestone 1 remains in git history at commit [`1572efb`](https://github.com/Magicalliuning/left-to-solve-biology/blob/1572efb45439c50a7cb9e60223584036ee98042f/research/household_herd/MixedHouseholdHerd.lean).)

### Milestone 1 — Unconditional fixed-family comparisons (all $\lambda_L, \lambda_G > 0$, $R_* > 1$)

1. **`Bio.HouseholdMixed.mixed_exists_unique`**: For any `HousemateLaw` $M$ with finite mean and positive mass on $m \ge 1$, any `T : InfectiousPeriod` ($T_I \ge 0$, $0 < \mathbb{E}[T_I] < \infty$), and all $\lambda_L, \lambda_G > 0$ with $R_* > 1$:
   - Proves Tonelli/Fubini identities (`mixed_D_identities`, `mixed_U_identities`) connecting the population averages of `infectedFrac`, `RDI`, and `RU` to the exact PGF-derivative weights $D_{k+1}(\pi) = G_k(u; 1)\,\pi^{k+1}\,F^{(k)}(u_k)/k!$ and $U_{k+1}(p) = G_k(u; 1)\,p^{k+1}\,F^{(k)}(1 - p + p u_k)/k!$, with common total mass $p(\pi) = \sum_{k \ge 0} D_{k+1}(\pi) = \sum_{k \ge 0} U_{k+1}(p(\pi))$.
   - Proves existence and uniqueness of $h_C \in (0, 1)$, $(\hat\kappa, \hat\pi) \in (R_*^{-1}, 1) \times (0, 1)$ (with unique interior outbreak root at $\hat\kappa$), $\tilde h_D = 1 - p(\hat\pi) \in (0, 1)$, and the comparison bridge between $h_C$ vs. $\tilde h_D$ and $R_U(1 - p(\hat\pi))$ vs. $R_{DI}(\hat\pi) = 1$.
2. **`Bio.HouseholdMixed.binomial_hd_gt_hc`**: Unconditional `MixedHerdGt` ($h_C < \tilde h_D$) for $M \sim \mathrm{Binomial}(m, a)$, all $m \ge 1$, $a \in (0, 1]$, `T : InfectiousPeriod`, and $\lambda_L, \lambda_G > 0$ with $R_* > 1$ (using the thinned infectious period $(1 - a)\delta_0 + a T$ to obtain Lyapunov's inequality for $s_k = 1 - a + a q_k$).
   - Corollary **`Bio.HouseholdMixed.common_size_hd_gt_hc`** ($a = 1$, $m = n - 1$) recovers Conjecture 4.12 for every $n \ge 2$.
3. **`Bio.HouseholdMixed.poisson_hd_gt_hc`**: Unconditional `MixedHerdGt` ($h_C < \tilde h_D$) for $M \sim \mathrm{Poisson}(b)$, all $b > 0$, `T : InfectiousPeriod`, and $\lambda_L, \lambda_G > 0$ with $R_* > 1$ (proving strict decrease of successive Laplace-transform drops directly by integrating $e^{-k\lambda_L t}(1 - e^{-\lambda_L t})^2$).
4. **`Bio.HouseholdMixed.negbin_le_one_hd_lt_hc`**: Unconditional `MixedHerdLt` ($\tilde h_D < h_C$) for $M \sim \mathrm{NegBin}(r, b)$ ($F(x) = (1 + b(1 - x))^{-r}$), all $b > 0$, $0 < r \le 1$, `T : InfectiousPeriod`, and $\lambda_L, \lambda_G > 0$ with $R_* > 1$.
   - Corollary **`Bio.HouseholdMixed.logarithmic_hd_lt_hc`** ($r = 1$, via `negbinLaw 1 b one_pos hb`) establishes strict reversal for logarithmic household sizes at every finite positive local rate.

### Milestone 2 — Universal asymptotics & complete Negative Binomial $r > 1$ phase transition

5. **`Bio.HouseholdMixed.large_lamL_limit_criterion`**: For any `HousemateLaw` $M$, any `T : InfectiousPeriod` with zero-mass $q_0 = P(T_I = 0) \in [0, 1)$ (`zeroMass T`, strictly $< 1$ from $0 < \mathbb{E}[T_I]$), and any $\lambda_G > 0$ with $B(1 + (1 - q_0)\mathbb{E}[M]) > 1$ ($B = \lambda_G \mathbb{E}[T_I]$): proves $1 < R_*(\lambda_L)$ for all sufficiently large $\lambda_L$ and produces $\pi_\infty \in (0, 1)$ satisfying `infRDI M q₀ B π_∞ = 1` (unique by `infRDI_strictMono`) such that:
   - `infRU M q₀ B (1 - infSurv M q₀ π_∞) < 1` implies $h_C < \tilde h_D$ for all sufficiently large $\lambda_L$ (for any interior roots `hC`, `πHat`);
   - `1 < infRU M q₀ B (1 - infSurv M q₀ π_∞)` implies $\tilde h_D < h_C$ for all sufficiently large $\lambda_L$;
   - `infRU M q₀ B (1 - infSurv M q₀ π_∞) = 1` implies $|\tilde h_D - h_C| < \varepsilon$ for every $\varepsilon > 0$ and all sufficiently large $\lambda_L$.
6. **`Bio.HouseholdMixed.large_lamL_negbin_gt`**: For every $r > 1$, $b > 0$, `T : InfectiousPeriod` (allowing $P(T_I = 0) > 0$), and $\lambda_G > 0$ with $B(1 + (1 - q_0) r b) > 1$ (allowing $B \le 1$): proves `∀ᶠ lamL in atTop, MixedHerdGt M (laplace T) (mean T) lamL lamG`.
7. **`Bio.HouseholdMixed.negbin_one_limit_eq`**: At the boundary $r = 1$ (logarithmic household sizes), for every $b > 0$, `T : InfectiousPeriod`, and $\lambda_G > 0$ with $B(1 + (1 - q_0) b) > 1$: proves `MixedHerdLt` for every $\lambda_L > 0$ with $R_* > 1$ together with `∀ ε > 0, ∀ᶠ lamL in atTop, ∀ hC πHat, ..., |(1 - mixedSurv ... πHat) - hC| < ε` (where $B(1 + (1 - q_0)b) > 1$ implies $R_* > 1$ eventually via `large_lamL_limit_criterion`).
8. **`Bio.HouseholdMixed.small_lamL_dispersion_dichotomy`**: For any `HousemateLaw` $M$ with finite third moment (`Summable (fun m => (m : ℝ)^3 * M.pmf m)`), any `T : InfectiousPeriod` (no second moment required on $T_I$), and any $\lambda_G > 0$ with $B = \lambda_G \mathbb{E}[T_I] > 1$:
   - `meanM M < varM M` $\implies$ `∀ᶠ lamL in nhdsWithin 0 (Set.Ioi 0), MixedHerdLt ...` ($\tilde h_D < h_C$);
   - `varM M < meanM M` $\implies$ `∀ᶠ lamL in nhdsWithin 0 (Set.Ioi 0), MixedHerdGt ...` ($h_C < \tilde h_D$).
   (Internally, the proof establishes the residual limit $(1 - R_U(1 - p(\hat\pi)))/\lambda_L^2 \to 2(\mathbb{E} T_I)^2 B^{-1}(1 - B^{-1})(\mathbb{E}[M] - \mathrm{Var}(M))$ as $\lambda_L \to 0^+$; the theorem type exposes the sign dichotomy rather than a separate $(\tilde h_D - h_C)/\lambda_L^2$ limit.)
9. **`Bio.HouseholdMixed.negbin_gt_one_phase_transition`**: For every $r > 1$, $b > 0$, `T : InfectiousPeriod`, and $\lambda_G > 0$ with $\lambda_G \mathbb{E}[T_I] > 1$: proves both `∀ᶠ lamL in nhdsWithin 0 (Set.Ioi 0), MixedHerdLt ...` ($\tilde h_D < h_C$) and `∀ᶠ lamL in atTop, MixedHerdGt ...` ($h_C < \tilde h_D$). Combined with `negbin_le_one_hd_lt_hc` ($0 < r \le 1$) and `negbin_one_limit_eq` ($r = 1$), this settles the asymptotic sign regime across the entire $(r, b)$ Negative Binomial housemate family when $\lambda_G \mathbb{E}[T_I] > 1$.

## Verification

- Compiled on `Lean v4.33.1` / `Mathlib v4.33.1` with `-DautoImplicit=false -DrelaxedAutoImplicit=false`: exit `0`, zero errors, zero warnings.
- `#print axioms` checked on all 11 named theorems above: each depends exclusively on `[propext, Classical.choice, Quot.sound]`.
- Static text check: zero occurrences in code of `sorry`, `admit`, `axiom`, `native_decide`, `unsafe`, `implemented_by`, `extern`, `set_option`, `opaque`, `partial`, `macro`, `syntax`, `elab`, `attribute`, `instance`, or `#print`.
- Cold-start read-only audit confirmed all definitions (`HousemateLaw`, `InfectiousPeriod`, `mu`, `RDI`, `RU`, `negbinLaw`, `zeroMass`, `meanM`, `varM`, `factM2`, `infSurv`, `infRDI`, `infRU`, `MixedHerdGt`, `MixedHerdLt`), index shifts (`N = M + 1`), hypotheses, and filter non-triviality match these claims, and docstrings were tightened accordingly before hashing and final recompilation.

## Scope

This note treats the mixed-household threshold equations (Ball et al., 2023, §3.2.2 reduced-global-rate level $\tilde h_D$) unconditionally in Lean 4, without claiming a separate stochastic-process limit theorem for unbounded sizes, a full non-asymptotic classification of intermediate $\lambda_L$ for $r > 1$, or a top-level $(\tilde h_D - h_C)/\lambda_L^2$ asymptotic theorem.

## Credits

- F. Ball, L. Critcher, P. Neal & S. Sirl, *J. Math. Biol.* 87 (2023) 83, doi:10.1007/s00285-023-02010-7.
- AkiRA-COM-FP, PR #187 (Gontcharoff-polynomial machinery, fixed-size weight identities, and the single-crossing function $V(L, p, t)$).
- drdedge, PR #1245 (mixed-size Poisson and Negative Binomial $0 < r \le 1$ crossing structure, credited here and formalized unconditionally from the model equations).
