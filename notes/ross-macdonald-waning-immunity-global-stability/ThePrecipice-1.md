# δ = 0: a second coordinate choice for the Li–Muldowney method, complementary to note 4

**Problem:** `ross-macdonald-waning-immunity-global-stability`. **Status:** not a proof. One small rigorous
condition, one exact algebraic observation, and numerical evidence that the corner left open by
[#399](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/399) (MTarekM, note 4) can be closed by the
same method in different coordinates. Builds on #399; all of the setting is taken from there.

## Setting

δ = 0, limiting system with N = Λ_h/μ_h and N_v = Λ_v/μ_v, m₁ = μ_h + r₁, m₂ = μ_h + r₂. Note 4 works in
(I, R, I_v). Here R is eliminated instead of S: with V = I_v, S_v = N_v − V and R = N − S − I,

    S' = μ_h N − β_v V S − μ_h S + r₂ (N − S − I),   I' = β_v V S − m₁ I,   V' = β_h S_v I − μ_v V.

In these coordinates r₁ enters only through m₁. Write

    x = β_v V,   y = β_h I,   z = β_h S_v I / V,   ι = β_v V S / I,

so that I'/I = ι − m₁ and V'/V = z − μ_v. The second additive compound, in the basis (S∧I, S∧V, I∧V), is

    J^[2] = [[−x − m₁ − m₂, β_v S, β_v S], [β_h S_v, −x − m₂ − y − μ_v, −r₂], [0, x, −m₁ − y − μ_v]].

## Row sums for P = diag(1/I, (1+c)/V, (1+c)/(cV))

For any positive C¹ function c of the state, the three row sums of B = P_f P⁻¹ + P J^[2] P⁻¹ are

    row 1 = −x − m₂
    row 2 = c (z + r₂) − x − m₂ − y + c'/(1+c)
    row 3 = x/c − m₁ − y − z − c'/(c(1+c))

(the β_v S V/I terms cancel in row 1 because 1/(1+c) + c/(1+c) = 1). A script compares these with a direct
computation of the matrix at 4,000 random parameter sets and states; the largest relative difference is 4e-7,
which is the accuracy of the finite difference used for P_f.

A scalar factor e^G on P adds the same G' to all three rows. By the averaged form of the Li–Muldowney criterion,
it is enough that max(rows) + G' ≤ −ν < 0 on the interior for some G that is bounded on compact subsets of the
interior.

## 1. A rigorous condition with constant c

Take c constant and G = −c ln V. Then row 1 + G' ≤ −m₂ + cμ_v, row 2 + G' = c(r₂ + μ_v) − m₂ − x − y and
row 3 + G' = x/c + cμ_v − m₁ − y − (1+c) z. Hence:

**Proposition.** If δ = 0, R₀ > 1 and there is c > 0 with

    c (r₂ + μ_v) < μ_h + r₂   and   β_v N_v / c + c μ_v < μ_h + r₁,

then E* is globally asymptotically stable in the interior (same framework and hypotheses as note 4).

This is a modest addition. For random parameters (all eight log-uniform in e^±R, R₀ > 1), the share covered is

| | R = 2.3 | R = 4.6 | R = 9.2 |
|---|---|---|---|
| note 4 | 87% | 81% | 78% |
| note 4 or this proposition | 90% | 85% | 84% |

## 2. A pointwise window exactly where note 4 stops

Ignoring the terms in c', rows 2 and 3 are negative at a state if and only if

    x / (m₁ + y + z) < c < (m₂ + x + y) / (r₂ + z).

The window is non-empty at every state when r₂ ≤ m₁, since

    (m₁ + y + z)(m₂ + x + y) − x (r₂ + z) = m₁ m₂ + (m₁ − r₂) x + m₂ z + y (m₁ + m₂ + x + y + z) > 0.

Note 4 covers r₁ < m₂(1 + m₁/(β_v N_v)), in particular r₁ ≤ μ_h + r₂. Outside it r₂ < r₁ < m₁, so the window is
always open there. An explicit member of the window: for constants 0 < h ≤ m₂ and r₂ ≤ k ≤ m₁,

    c = (x + h) / (z + k),

which gives

    row 2 = −[x (k − r₂) + (m₂ − h) z + m₂ k − h r₂] / (z + k) − y + c L/(1+c),
    row 3 = −[x (m₁ − k) + h (m₁ + z)] / (x + h) − y − L/(1+c),
    L = c'/c = x (z − μ_v)/(x + h) − z/(z + k) · [ι − m₁ − z − y + μ_v N_v / S_v].

What remains is to absorb the L terms with a suitable G. That step is not done analytically.

## 3. Numerical evidence that the L terms can be absorbed

For fixed parameters and (h, k), finding G in a linear family is a linear programme: maximise t subject to
row_i + G' ≤ −t at sampled states. Families tried:

- **logs:** G = −(a_S ln S + a_I ln I + a_V ln V + a_R ln R + a_w ln S_v), all a ≥ 0. The sign constraint is
  forced: each logarithmic derivative is unbounded above at its own face of the region.
- **logs + slow:** in addition κ·sqrt(1 + ζ²) and κ'·ζ²/2 with ζ = ln(z/μ_v), κ, κ' ≥ 0; ζ vanishes exactly
  where V' = 0.

Sampling: about 60,000 states per fit, a third of them with coordinates down to e^−60 of the totals, a third
uniform, a third in shrinking neighbourhoods of E*, plus E* itself. Each fit is then tested on 400,000 fresh
states drawn the same way. (h, k) is taken from a 3 × 3 grid. Parameters: all eight log-uniform in e^±3, μ_h
further reduced by up to e^−8, kept only if R₀ > 1 and note 4 does not apply.

| Run | logs: fit margin > 0 | logs: also holds on fresh states | logs + slow: fit | logs + slow: fresh |
|---|---|---|---|---|
| 40 parameter sets, seed 11 | 40 | 40 | 40 | 32 |
| 40 parameter sets, seed 5 | 40 | 36 | 40 | 38 |

One ratio at a time pushed to an extreme, from the base point β_v N_v = 5, R₀² = 10, μ_h = 0.004, μ_v = 1,
r₂ = 0.23, in units of m₁ = 1:

| Changed | logs | logs + slow |
|---|---|---|
| μ_v = 0.001, 0.01 | holds | holds |
| μ_v = 100 | no positive margin (−15) | holds |
| μ_v = 1000 | no positive margin (−670) | fit margin +1.2, violated on fresh states |
| β_v N_v = 100 | holds | fit positive, violated on fresh states |
| β_v N_v = 1000 | holds | holds |
| R₀² = 1.05, 10⁴ | holds | holds |
| r₂ = 0.001 | fit margin +0.002, violated on fresh states | fit positive, violated on fresh states |
| μ_h = 10⁻⁶ | holds | holds |

Reading:

- Over ordinary ranges the five logarithms are enough. Without any G the criterion fails almost everywhere
  (1 of 24 in an earlier comparison), so the averaging is essential.
- When vector dynamics are much faster than host dynamics, the logarithms are not enough: the tight states sit
  next to E*, just off the vector quasi-steady state, where c changes quickly. A term measuring the distance
  from that quasi-steady state repairs the case μ_v = 100.
- Near r₂ → 0 (the SIR limit) the margins are tiny and nothing is established here; that is the regime where the
  Lyapunov functions of notes 2–3 are strongest.

## What this is not

- **Not a proof.** The fitted coefficients differ from one parameter set to the next and I found no formula for
  them. Sampling cannot certify an inequality near the boundary, as note 5 documents from experience. The sign
  constraints remove the known failure mode, and the violations I saw on fresh states were of moderate size in
  thinly sampled layers, but neither point is a guarantee.
- **Two artefacts I corrected on the way,** recorded so that nobody repeats them. An earlier run capped the
  coefficients at 50 and reported three parameter sets as failures that pass with the cap at 200. And a first
  version of the proposition in §1 averaged each row separately, which is not permitted; one G has to serve all
  three rows, and §1 is the corrected statement.
- **Nothing for δ > 0** and nothing formal.

## Possible next steps

1. Find explicit a(parameters) for the logs family. In the notation u_I = I'/I, u_V = V'/V, u_w = S_v'/S_v one
   has L = (α + β) u_V − β u_I − β u_w with α = x/(x + h), β = z/(z + k), so G must dominate terms that are
   already combinations of the same logarithmic derivatives; a_V ≥ 2, a_I ≥ 1, a_w ≥ 1 is enough to keep all
   three rows bounded above.
   The constraint that makes this possible is (u_I + m₁)(u_V + μ_v) = β_v β_h S S_v.
2. Use the certifier of note 5 as the oracle for these inequalities at fixed parameters.
3. Treat the fast-vector regime separately (quasi-steady reduction gives a planar system).

The scripts behind §1–§3 are not part of this note (the notes folder takes one file); the formulas above are
enough to reproduce the fits, and I can supply the scripts on request.
