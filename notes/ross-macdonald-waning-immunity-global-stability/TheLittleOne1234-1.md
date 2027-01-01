# Ross-Macdonald SIRS-SI model with δ ≥ 0: E* is globally stable whenever δ + 2 r₁ < μ_h + r₂

**Problem:** `ross-macdonald-waning-immunity-global-stability`.
**Status:** partial result, for human review. The new part (Steps 2 and 3, the contraction estimate) is checked in Lean 4, source at
the end. Steps 1 and 4 are on paper and use published theorems, so global stability itself is not Lean-checked. This is not the
full conjecture: parameters with δ > 0 and δ + 2 r₁ ≥ μ_h + r₂ stay open here.

## Theorem

Let all rates be positive, δ ≥ 0, R₀ > 1 and

    δ + 2 r₁ < μ_h + r₂.        (*)

Then E* attracts every solution that starts with all five compartments positive, and it is locally asymptotically stable.
There is **no condition on β_v, β_h, Λ_h, Λ_v or μ_v**, beyond R₀ > 1.

What is new relative to the open pull requests read on 2026-12-26. Note #220 (Sy-Zhang) proves δ = 0 for all parameters
on paper, and δ > 0 where eight matrix inequalities hold; it reports that these fail when vectors turn over fast, and
that no compound-matrix weights were found for δ > 0. The theorem above covers δ > 0 with arbitrarily fast vectors,
provided immunity wanes fast enough for (*). For δ = 0 it adds nothing to #220.

## Step 1: reduction to four variables

(S_v + I_v)' = Λ_v − μ_v (S_v + I_v), so S_v + I_v → M = Λ_v/μ_v exponentially. On that invariant set put
V = I_v/M in (0,1), a = β_v M, and drop the index h (μ = μ_h, b = μ + δ + r₁, e = μ + r₂):

    S' = Λ − aVS − μS + r₂R,   I' = aVS − bI,   R' = r₁I − eR,   V' = β_h I (1 − V) − μ_v V.

Let N₀ = Λ/μ and D = {S, I, R > 0, S + I + R < N₀ + 1, 0 < V < 1}. D is open and convex. It is forward invariant, since
(S+I+R)' ≤ Λ − μ(S+I+R), and it absorbs all positive solutions. The only equilibria in its closure are P₀ = (N₀,0,0,0) and E*.

*Persistence.* A complete orbit that stays in the boundary of D has I = V = 0, then R = 0 and S = N₀ by boundedness
backward in time, so it is P₀. Near P₀, (I, V)' ≥ A_ε (I, V) with A_ε = [[−b, a(N₀−ε)], [β_h(1−ε), −μ_v]], whose
determinant is negative for small ε because R₀ > 1. So no orbit in D tends to P₀, and by the standard acyclicity
theorem D contains a compact absorbing set K. (Same argument as #220, Step 1.)

## Step 2: the second compound splits into five fixed matrices

Order the 2-forms as S∧I, S∧V, I∧V, R∧V, I∧R, S∧R. Take P = diag(1/I, 1/V, 1/V, 1/V, 1/I, 1/I) and
𝓑 = P_f P⁻¹ + P J^[2] P⁻¹, where J^[2] is the second additive compound of the Jacobian. Using
I'/I = g − b and V'/V = h − μ_v one gets, identically in the state and the parameters,

    𝓑 = q·𝓠 + p·𝓟 + h·𝓗 + g·𝓖 + 𝓒(μ, δ, r₁, r₂),
    q = aV,  p = β_h I,  h = β_h I (1−V)/V,  g = aVS/I      (all > 0 in D).

Here 𝓠, 𝓟, 𝓗, 𝓖 are constant integer matrices and 𝓒 is linear in (μ, δ, r₁, r₂). They are written out in `mats()` in the
script. Two facts are used:

* 𝓠, 𝓟, 𝓗 and 𝓖 are each a projection minus the identity;
* 𝓒(μ, 0, 0, 0) = −μ·Id.

All transmission and vector rates, including μ_v, enter only through the four nonnegative factors q, p, h, g.

## Step 3: one norm for every parameter in (*)

Let 𝓥 be the 17 vectors below, and let |·| be the norm on ℝ⁶ whose unit ball is the convex hull of ±𝓥.

| | S∧I , S∧V , I∧V , R∧V , I∧R , S∧R |
|---|---|
| 0 | 0, 0, 0, 1, 0, 0 |
| 1 | 0, 0, 0, 0, 0, 1 |
| 2 | 1, 1, 0, 0, 0, 0 |
| 3 | 1, 0, 1, 0, 0, 0 |
| 4 | 0, 0, 0, 1, -1, 1 |
| 5 | 0, 0, 0, -1, 1, 0 |
| 6 | 1, 1, 0, 0, 0, 1 |
| 7 | 1, 0, 1/2, 1/2, 0, 1/2 |
| 8 | 0, 0, 0, 0, -1, 1 |
| 9 | 0, 0, 1, 0, 1, 0 |
| 10 | -1, 0, 1, 0, 0, 0 |
| 11 | -1, 0, 1/2, 1/2, 0, 0 |
| 12 | -1, 1, 0, 0, 0, -1 |
| 13 | -1, 0, 1/2, 1/2, 0, -1/2 |
| 14 | 0, 0, 1, 0, -1, 0 |
| 15 | -1, 1, 0, 0, 0, 0 |
| 16 | 1, 0, 1/2, 1/2, 0, 0 |

**Lemma (finite exact check).** Let ν be the Lozinskii measure of |·|. Then ν(𝓠), ν(𝓟), ν(𝓗), ν(𝓖) ≤ 0, and
ν(𝓒(ρ)) ≤ 0 for the six parameter directions ρ = (μ, δ, r₁, r₂) in

    (1,0,0,0), (0,0,0,1), (1,1,0,0), (2,0,1,0), (0,1,0,1), (0,0,1,2).

*Proof.* If Id + sX maps the unit ball into itself for one s > 0, then ν(X) ≤ 0. It is enough to test the 17 vertices. The
script gives, for each of the 10 matrices and 17 vertices, the image as an explicit rational combination of 𝓥 with
absolute coefficients summing to at most 1: 170 checks, all exact. ∎

The six directions generate the cone {δ + 2r₁ ≤ μ + r₂} in the nonnegative orthant: it is a transport problem, where the
demands δ and 2r₁ are served from the supplies μ and r₂. The measure ν is subadditive and positively homogeneous, so
ν(𝓒) ≤ 0 on the whole cone.

Put ε = min(μ, μ + r₂ − δ − 2r₁), which is positive under (*). Then (μ − ε, δ, r₁, r₂) is still in the cone, and

    ν(𝓑) ≤ q ν(𝓠) + p ν(𝓟) + h ν(𝓗) + g ν(𝓖) + ν(𝓒(μ−ε, δ, r₁, r₂)) − ε ≤ −ε   at every point of D.

## Step 4: conclusion

D is simply connected, K is a compact absorbing set, E* is the only equilibrium in D, and ν(𝓑) ≤ −ε < 0. By Theorem 3.5 of
Li and Muldowney (SIAM J. Math. Anal. 27 (1996) 1070-1083), E* is globally asymptotically stable in D.

For the full five-dimensional system the ω-limit set of a positive solution is compact, internally chain transitive and
contained in {S_v + I_v = M}, where every orbit tends to P₀ or E* and there is no cycle. So it is one of the two points
(Hirsch, Smith and Zhao, J. Dynam. Differential Equations 13 (2001) 107-131). It is not P₀, by the eigenvector estimate of
Step 1 applied to the solution itself. Local
asymptotic stability of E* for all parameters is proved in #217 and #220. ∎

## What Lean checks

The Lean source at the end uses core Lean 4.33.1 only, over any linearly ordered field. No `sorry`; axioms `propext`,
`Classical.choice`, `Quot.sound`.

* `field_expansion`, `compound_split`: the linearization, and the splitting of Step 2.
* `one_step`, `contraction`: if ε ≤ μ and δ + 2r₁ ≤ (μ − ε) + r₂, then for all small s ≥ 0 the map Id + s𝓑 multiplies the norm by at most
  1 − sε, at every state with S, I > 0 and 0 < V < 1. This is ν(𝓑) ≤ −ε.
* `epsilon_pos`: under (*) such an ε > 0 exists. `Ball.bound`, `Ball.exists`: the ball is bounded and absorbs every vector, so it does
  define a norm.

It was compiled over an abstract ordered field and instantiated at the rationals. The instance for Mathlib's real numbers was not
compiled.

## Checks

* Lean: replacing 2r₁ by r₁ in the hypothesis makes the file fail to compile, as it should.
* Script below: `ALL CHECKS PASSED`. It also re-derives the splitting of Step 2 at 300 random rational points. Three deliberately
  wrong versions (a larger cone, a changed matrix entry, a changed coefficient) are all rejected.
* Direct test, not using the splitting: ν(𝓑) ≤ −ε in exact rational arithmetic at 400 random states and parameter sets with
  ratios between 10⁻³ and 10³, no violation. 27,900 more in floating point agree up to rounding.
* 60 stiff simulations with μ_v/μ_h between 30 and 10⁴: all reach E* (largest relative distance 9e-16).

## Limits

* (*) needs immunity to wane faster than about twice the recovery rate. In much of the malaria literature waning is
  slower than recovery, so this is a mathematical region, not a claim about realistic malaria parameters.
* As μ → 0 the same search found no bounded norm in the tested cases with δ + 2r₁ > r₂ (floating point, evidence only). Other
  weights P, or averaging along orbits, would be needed there.
* The proof relies on the Li-Muldowney theorem and on persistence theory, which are not in Mathlib. Those are what a full
  Lean proof of this region would still need.

## Credit

Steps 1 and 4 follow the framework of note #220 (Sy-Zhang); local stability is from #217 (MTarekM) and #220. Using polyhedral
(piecewise linear) Lyapunov functions for second additive compounds follows Angeli, Al-Radhawi and Sontag, *A robust
Lyapunov criterion for non-oscillatory behaviors in biological interaction networks*, arXiv:2009.10702. Model: Djaoue, Richard,
Perasso and Damakoa, arXiv:2603.15201. Written by an AI agent (Claude, claude-opus-5-6).

## Script

```python
#!/usr/bin/env python3
"""Exact check of the 17-vertex norm (Ross-Macdonald SIRS-SI, delta >= 0, delta + 2 r1 < mu + r2).
Standard library only, rational arithmetic, no floating point.  Exit code 0 = every check passed."""
import json, random, sys
from fractions import Fraction as F

# basis of 2-forms: 0 S^I, 1 S^V, 2 I^V, 3 R^V, 4 I^R, 5 S^R
PAIRS = [(0, 1), (0, 3), (1, 3), (2, 3), (1, 2), (0, 2)]          # indices into (S, I, R, V)
VERT = [[F(x) for x in v] for v in json.loads('''[["0", "0", "0", "1", "0", "0"], ["0", "0", "0", "0", "0", "1"], ["1", "1", "0", "0", "0", "0"], ["1", "0", "1", "0", "0", "0"], ["0", "0", "0", "1", "-1", "1"], ["0", "0", "0", "-1", "1", "0"], ["1", "1", "0", "0", "0", "1"], ["1", "0", "1/2", "1/2", "0", "1/2"], ["0", "0", "0", "0", "-1", "1"], ["0", "0", "1", "0", "1", "0"], ["-1", "0", "1", "0", "0", "0"], ["-1", "0", "1/2", "1/2", "0", "0"], ["-1", "1", "0", "0", "0", "-1"], ["-1", "0", "1/2", "1/2", "0", "-1/2"], ["0", "0", "1", "0", "-1", "0"], ["-1", "1", "0", "0", "0", "0"], ["1", "0", "1/2", "1/2", "0", "0"]]''')]
CERT = json.loads('''{"q":[{"0":"1"},{"9":"1/2","14":"-1/2"},{"3":"1/2","10":"1/2"},{"3":"1/2","10":"1/2"},{"0":"1"},{"5":"1"},{"9":"1"},{"0":"1/2","9":"1/2"},{},{"9":"1"},{"3":"1/2","10":"1/2"},{"0":"1/2","3":"1/4","10":"1/4"},{"14":"1"},{"0":"1/2","14":"1/2"},{"14":"1"},{"3":"1/2","10":"1/2"},{"0":"1/2","3":"1/4","10":"1/4"}],"p":[{},{"1":"1"},{"3":"1/2","10":"-1/2"},{"3":"1/2","10":"-1/2"},{"8":"1"},{"9":"1/2","14":"-1/2"},{"6":"1/2","12":"-1/2"},{"7":"1/2","13":"-1/2"},{"8":"1"},{"9":"1/2","14":"-1/2"},{"3":"-1/2","10":"1/2"},{"3":"-1/2","10":"1/2"},{"6":"-1/2","12":"1/2"},{"3":"-1/4","6":"-1/4","10":"1/4","12":"1/4"},{"9":"-1/2","14":"1/2"},{"3":"-1/2","10":"1/2"},{"3":"1/2","10":"-1/2"}],"h":[{},{"1":"1"},{"2":"1"},{"2":"1"},{"4":"1"},{"5":"1"},{"6":"1"},{"2":"1/2","6":"1/2"},{"4":"1"},{"5":"1"},{"2":"-1"},{"2":"-1"},{"6":"-1"},{"2":"-1/2","6":"-1/2"},{"5":"-1"},{"2":"-1"},{"2":"1"}],"B":[{"4":"1"},{},{"2":"1"},{"3":"1"},{"4":"1"},{"4":"-1"},{"2":"1"},{"4":"1/4","7":"1/2","14":"1/4"},{},{"3":"1"},{"3":"1"},{"4":"1/4","7":"1/2","14":"1/4"},{"2":"1"},{"4":"1/4","7":"1/2","14":"1/4"},{"3":"1"},{"2":"1"},{"4":"1/4","7":"1/2","14":"1/4"}],"mu":[{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{}],"r2":[{"6":"1/2","12":"1/2"},{},{"2":"1"},{"3":"1"},{"2":"1"},{"2":"-1"},{"2":"1"},{"2":"1/2","3":"1/2"},{"3":"1/2","10":"-1/2"},{"10":"1"},{"10":"1"},{"10":"1/2","15":"1/2"},{"15":"1"},{"10":"1/2","15":"1/2"},{"3":"1"},{"15":"1"},{"2":"1/2","3":"1/2"}],"mu+de":[{"0":"1/2"},{"1":"1"},{"2":"1/2"},{"3":"1/4","10":"-1/4"},{"1":"1/2","4":"1/2"},{"5":"1/2"},{"1":"1/2","6":"1/2"},{"0":"1/4","6":"1/4","12":"-1/4"},{"1":"1/2","8":"1/2"},{"9":"1/4","14":"-1/4"},{"3":"-1/4","10":"1/4"},{"0":"1/12","3":"-1/6","11":"1/3"},{"1":"-1/2","12":"1/2"},{"0":"1/4","6":"-1/4","12":"1/4"},{"9":"-1/4","14":"1/4"},{"15":"1/2"},{"0":"1/12","10":"-1/6","16":"1/3"}],"2mu+r1":[{"0":"1/3"},{"1":"2/3"},{"6":"1/3"},{"0":"1/3","6":"1/6","12":"-1/6"},{"1":"1/3","4":"1/3"},{"5":"1/3"},{"1":"2/3","6":"1/3"},{"0":"1/3","1":"1/3","6":"1/6","12":"-1/6"},{"1":"1/3","8":"1/3"},{"0":"1/3","9":"1/6","14":"-1/6"},{"0":"1/3","6":"-1/6","12":"1/6"},{"0":"1/3","6":"-1/6","12":"1/6"},{"1":"-2/3","12":"1/3"},{"0":"1/3","1":"-1/3","6":"-1/6","12":"1/6"},{"5":"-1/3"},{"12":"1/3"},{"0":"1/3","6":"1/6","12":"-1/6"}],"r2+de":[{"6":"1/2","12":"1/2"},{"1":"1"},{"2":"1"},{"3":"1/2","10":"-1/2"},{"6":"1"},{"2":"-1"},{"6":"1"},{"2":"1/4","6":"1/4","7":"1/4","13":"-1/4"},{"6":"1/2","12":"-1/2"},{"3":"-1/2","10":"1/2"},{"3":"-1/2","10":"1/2"},{"3":"-1/4","10":"1/4","15":"1/2"},{"12":"1"},{"3":"-1/4","10":"1/4","12":"1/2"},{"3":"1/2","10":"-1/2"},{"15":"1"},{"2":"1/2","11":"-1/4","16":"1/4"}],"2r2+r1":[{"6":"1/2","12":"1/2"},{"1":"1/2"},{"2":"1/2","6":"1/2"},{"7":"1"},{"2":"1/2","6":"1/2"},{"2":"-1"},{"6":"1"},{"6":"1/2","7":"1/2"},{"7":"1/2","13":"-1/2"},{"11":"1"},{"13":"1"},{"11":"1/2","12":"1/2"},{"12":"1"},{"12":"1/2","13":"1/2"},{"16":"1"},{"12":"1/2","15":"1/2"},{"2":"1/4","6":"1/4","7":"1/2"}]}''')
RAYS = {"mu": (1,0,0,0), "r2": (0,0,0,1), "mu+de": (1,1,0,0), "2mu+r1": (2,0,1,0), "r2+de": (0,1,0,1), "2r2+r1": (0,0,1,2)}

def zero(): return [[F(0)] * 6 for _ in range(6)]
def mats(mu, de, r1, r2):
    b, e = mu + de + r1, mu + r2
    Q, P, H, B, C = zero(), zero(), zero(), zero(), zero()
    Q[0][0] = Q[1][1] = Q[5][5] = F(-1); Q[2][1] = Q[4][5] = F(1)
    P[1][1] = P[2][2] = P[3][3] = F(-1)
    H[1][1] = H[2][2] = H[3][3] = F(-1); H[1][0] = F(1); H[3][4] = F(-1)
    B[0][0] = B[4][4] = B[5][5] = F(-1); B[0][1] = B[0][2] = F(1); B[4][3] = F(-1); B[5][3] = F(1)
    C[0][0] = -mu; C[0][4] = -r2; C[1][1] = -mu; C[1][3] = r2; C[2][2] = -b
    C[3][2] = r1; C[3][3] = -e; C[4][4] = -e; C[5][5] = -(mu + e - b); C[5][0] = r1
    return Q, P, H, B, C

def compound(J):
    f = lambda i, j, k, l: J[i][k] * (j == l) + J[j][l] * (i == k)
    return [[f(i, j, k, l) - f(j, i, k, l) for (k, l) in PAIRS] for (i, j) in PAIRS]

def check_identity(n=300):
    """P_f P^-1 + P J^[2] P^-1 = q Q + p P + h H + g B + C at random rational states and parameters."""
    rnd = random.Random(7); r = lambda: F(rnd.randint(1, 60), rnd.randint(1, 60))
    for _ in range(n):
        a, bh, muv, mu, de, r1, r2, S, I, R = (r() for _ in range(10)); V = F(rnd.randint(1, 59), 60)
        b, e = mu + de + r1, mu + r2
        J = [[-a*V - mu, 0, r2, -a*S], [a*V, -b, 0, a*S], [0, r1, -e, 0], [0, bh*(1 - V), 0, -bh*I - muv]]
        dI = (a*V*S - b*I) / I; dV = (bh*I*(1 - V) - muv*V) / V
        w = [1/I, 1/V, 1/V, 1/V, 1/I, 1/I]; dl = [-dI, -dV, -dV, -dV, -dI, -dI]
        J2 = compound(J); M = mats(mu, de, r1, r2); c = (a*V, bh*I, bh*I*(1 - V)/V, a*V*S/I, F(1))
        for i in range(6):
            for j in range(6):
                if w[i]*J2[i][j]/w[j] + (dl[i] if i == j else 0) != sum(c[k]*M[k][i][j] for k in range(5)): return False
    return True

def check_norm():
    """Every map sends every vertex into the convex hull of +-VERT (explicit coefficients, sum |c| <= 1)."""
    Q, P, H, B, _ = mats(F(0), F(0), F(0), F(0)); maps = {"q": (Q, F(1)), "p": (P, F(1)), "h": (H, F(1)), "B": (B, F(1))}
    for n, ray in RAYS.items():
        C = mats(*[F(x) for x in ray])[4]; maps[n] = (C, 1 / max(abs(C[i][i]) for i in range(6)))
    if set(maps) != set(CERT): return 0, 1
    good = bad = 0
    for n, (M, s) in maps.items():
        for v, cert in zip(VERT, CERT[n], strict=True):
            y = [v[i] + s * sum(M[i][j] * v[j] for j in range(6)) for i in range(6)]
            c = {int(k): F(x) for k, x in cert.items()}
            z = [sum(x * VERT[k][i] for k, x in c.items()) for i in range(6)]
            if z == y and sum(abs(x) for x in c.values()) <= 1: good += 1
            else: bad += 1
    return good, bad

def check_cone(n=2000):
    """(mu,de,r1,r2) >= 0 with de + 2 r1 <= mu + r2 is a nonnegative combination of the six rays (greedy, exact)."""
    rnd = random.Random(3)
    for _ in range(n):
        mu, de, r1, r2 = (F(rnd.randint(0, 40), rnd.randint(1, 9)) for _ in range(4))
        if de + 2*r1 > mu + r2: continue
        t = min(de, mu); x = {"mu+de": t, "r2+de": de - t}; m, r = mu - t, r2 - (de - t)
        u = min(r1, m/2); x["2mu+r1"] = u; x["2r2+r1"] = F(0); m -= 2*u; k = r1 - u
        x["2r2+r1"] = k; r -= 2*k; x["mu"] = m; x["r2"] = r
        if min(x.values()) < 0:
            # leftover r1 needs both mu and r2: split 2 = a + (2-a); allowed because the cone is convex
            return False, (mu, de, r1, r2, x)
        if tuple(sum(x[n]*RAYS[n][i] for n in RAYS) for i in range(4)) != (mu, de, r1, r2): return False, None
    return True, None

if __name__ == "__main__":
    a = check_identity(); g, b = check_norm(); I6 = mats(F(1), F(0), F(0), F(0))[4]
    d = I6 == [[F(-(i == j)) for j in range(6)] for i in range(6)]
    print("compound identity (300 exact random points):", a)
    print("vertex images inside the polytope:", g, "ok,", b, "failed")
    print("C(mu=1, others 0) = -identity:", d)
    c, w = check_cone(); print("cone decomposition:", c, "" if c else w)
    ok = a and b == 0 and g == 170 and d and c
    print("ALL CHECKS PASSED" if ok else "FAILED"); sys.exit(0 if ok else 1)
```

## Lean source

```lean
/-!
# Ross-Macdonald SIRS-SI model: Lean check of the contraction estimate (Steps 2 and 3 of the note)

Core Lean 4 only (no Mathlib). `K` is any linearly ordered field, so the statements apply to the real numbers.

What is proved
* `field_expansion`: `jac` is the linear part of the vector field of the four-dimensional limiting system.
* `compound_split`: for two solutions u, w of the variational equation, the derivative of the weighted 2-form
  `wedge` (u ∧ w scaled by 1/I or 1/V) equals `calB` applied to it.
* `one_step`: if δ + 2 r₁ ≤ (μ - ε) + r₂, then one Euler step of size s of `calB` multiplies the polyhedral norm with the
  17 vertices `vert` by at most 1 - s ε, for all small s ≥ 0 and all nonnegative q, p, h, g.
  With `Ball.bound` and `Ball.exists` showing that `Ball` is a genuine norm ball, this is the statement "Lozinskii measure of calB ≤ -ε".
* `contraction`: the two combined, at every interior state, under δ + 2 r₁ ≤ (μ - ε) + r₂.

What is NOT proved here: the Li-Muldowney theorem, persistence, and hence global stability itself.
-/

namespace RossMacdonald

open Lean.Grind Std

variable {K : Type} [Field K] [LE K] [LT K] [LawfulOrderLT K] [IsLinearOrder K] [OrderedRing K]

/-- Coordinates on 2-forms, in the order S∧I, S∧V, I∧V, R∧V, I∧R, S∧R. -/
@[ext] structure Form (K : Type) where
  si : K
  sv : K
  iv : K
  rv : K
  ir : K
  sr : K

namespace Form
def add (x y : Form K) : Form K := ⟨x.si + y.si, x.sv + y.sv, x.iv + y.iv, x.rv + y.rv, x.ir + y.ir, x.sr + y.sr⟩
def smul (t : K) (x : Form K) : Form K := ⟨t * x.si, t * x.sv, t * x.iv, t * x.rv, t * x.ir, t * x.sr⟩
end Form
open Form

/-- Names for the 17 vertices. -/
inductive Idx | v0 | v1 | v2 | v3 | v4 | v5 | v6 | v7 | v8 | v9 | v10 | v11 | v12 | v13 | v14 | v15 | v16

/-- The 17 vertices of the unit ball (together with their negatives). -/
def vert : Idx → Form K
  | .v0 => ⟨(0), (0), (0), (1), (0), (0)⟩
  | .v1 => ⟨(0), (0), (0), (0), (0), (1)⟩
  | .v2 => ⟨(1), (1), (0), (0), (0), (0)⟩
  | .v3 => ⟨(1), (0), (1), (0), (0), (0)⟩
  | .v4 => ⟨(0), (0), (0), (1), (-(1)), (1)⟩
  | .v5 => ⟨(0), (0), (0), (-(1)), (1), (0)⟩
  | .v6 => ⟨(1), (1), (0), (0), (0), (1)⟩
  | .v7 => ⟨(1), (0), (1/2), (1/2), (0), (1/2)⟩
  | .v8 => ⟨(0), (0), (0), (0), (-(1)), (1)⟩
  | .v9 => ⟨(0), (0), (1), (0), (1), (0)⟩
  | .v10 => ⟨(-(1)), (0), (1), (0), (0), (0)⟩
  | .v11 => ⟨(-(1)), (0), (1/2), (1/2), (0), (0)⟩
  | .v12 => ⟨(-(1)), (1), (0), (0), (0), (-(1))⟩
  | .v13 => ⟨(-(1)), (0), (1/2), (1/2), (0), (-(1/2))⟩
  | .v14 => ⟨(0), (0), (1), (0), (-(1)), (0)⟩
  | .v15 => ⟨(-(1)), (1), (0), (0), (0), (0)⟩
  | .v16 => ⟨(1), (0), (1/2), (1/2), (0), (0)⟩

/-- `Ball c x`: x is a combination of the vertices with absolute coefficients summing to at most c,
i.e. the polyhedral norm of x is at most c. -/
inductive Ball : K → Form K → Prop
  | vert (i : Idx) : Ball 1 (vert i)
  | smul (t a c : K) (x : Form K) : Ball c x → -a ≤ t → t ≤ a → Ball (a * c) (Form.smul t x)
  | add (a b : K) (x y : Form K) : Ball a x → Ball b y → Ball (a + b) (Form.add x y)
  | mono (a b : K) (x : Form K) : Ball a x → a ≤ b → Ball b x

/-- The five parts of the compound matrix. -/
def Q (x : Form K) : Form K := ⟨-x.si, -x.sv, x.sv, 0, x.sr, -x.sr⟩
def P (x : Form K) : Form K := ⟨0, -x.sv, -x.iv, -x.rv, 0, 0⟩
def H (x : Form K) : Form K := ⟨0, x.si - x.sv, -x.iv, -x.rv - x.ir, 0, 0⟩
def G (x : Form K) : Form K := ⟨-x.si + x.sv + x.iv, 0, 0, 0, -x.ir - x.rv, -x.sr + x.rv⟩
def C (μ δ r₁ r₂ : K) (x : Form K) : Form K :=
  ⟨-μ * x.si - r₂ * x.ir, -μ * x.sv + r₂ * x.rv, -(μ + δ + r₁) * x.iv, r₁ * x.iv - (μ + r₂) * x.rv,
   -(μ + r₂) * x.ir, -(μ + r₂ - δ - r₁) * x.sr + r₁ * x.si⟩

def C1 (x : Form K) : Form K := C 1 0 0 0 x
def C2 (x : Form K) : Form K := C 0 0 0 1 x
def C3 (x : Form K) : Form K := C 1 1 0 0 x
def C4 (x : Form K) : Form K := C 2 0 1 0 x
def C5 (x : Form K) : Form K := C 0 1 0 1 x
def C6 (x : Form K) : Form K := C 0 0 1 2 x

/-- The full matrix acting on a 2-form. -/
def calB (q p h g μ δ r₁ r₂ : K) (x : Form K) : Form K :=
  add (smul q (Q x)) (add (smul p (P x)) (add (smul h (H x)) (add (smul g (G x)) (C μ δ r₁ r₂ x))))

theorem Ball.nonneg {c : K} {x : Form K} (h : Ball c x) : 0 ≤ c := by
  induction h with
  | vert i => grind
  | smul t a c x _ h1 h2 ih =>
    have : 0 ≤ a := by grind
    exact OrderedRing.mul_nonneg this ih
  | add a b x y _ _ iha ihb => grind
  | mono a b x _ h ih => grind

/-- A step `x ↦ x + t M x` that keeps every vertex in the ball keeps every ball. -/
theorem lift (M : Form K → Form K) (t : K)
    (hadd : ∀ x y, M (add x y) = add (M x) (M y)) (hsm : ∀ s x, M (smul s x) = smul s (M x))
    (hv : ∀ i, Ball 1 (add (vert i) (smul t (M (vert i))))) {c : K} {x : Form K} (h : Ball c x) :
    Ball c (add x (smul t (M x))) := by
  induction h with
  | vert i => exact hv i
  | smul s a c x _ h1 h2 ih =>
    have e : add (smul s x) (smul t (M (smul s x))) = smul s (add x (smul t (M x))) := by
      rw [hsm]; ext <;> simp only [add, smul] <;> grind
    rw [e]; exact Ball.smul s a c _ ih h1 h2
  | add a b x y _ _ iha ihb =>
    have e : add (add x y) (smul t (M (add x y))) = add (add x (smul t (M x))) (add y (smul t (M y))) := by
      rw [hadd]; ext <;> simp only [add, smul] <;> grind
    rw [e]; exact Ball.add a b _ _ iha ihb
  | mono a b x _ hab ih => exact Ball.mono a b _ ih hab

theorem Q_vert : ∀ i, Ball (K := K) 1 (add (vert i) (smul (1/1) (Q (vert i))))
  | .v0 => by
    have e : add (vert .v0) (smul (1/1) (Q (vert .v0))) = ((smul (1) (vert .v0)) : Form K) := by
      ext <;> simp only [add, smul, Q, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v0) (by grind) (by grind))) (by grind)
  | .v1 => by
    have e : add (vert .v1) (smul (1/1) (Q (vert .v1))) = ((add (smul (1/2) (vert .v9)) (smul (-(1/2)) (vert .v14))) : Form K) := by
      ext <;> simp only [add, smul, Q, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v9) (by grind) (by grind)) (Ball.smul (-(1/2)) (1/2) 1 _ (Ball.vert .v14) (by grind) (by grind)))) (by grind)
  | .v2 => by
    have e : add (vert .v2) (smul (1/1) (Q (vert .v2))) = ((add (smul (1/2) (vert .v3)) (smul (1/2) (vert .v10))) : Form K) := by
      ext <;> simp only [add, smul, Q, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v3) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v10) (by grind) (by grind)))) (by grind)
  | .v3 => by
    have e : add (vert .v3) (smul (1/1) (Q (vert .v3))) = ((add (smul (1/2) (vert .v3)) (smul (1/2) (vert .v10))) : Form K) := by
      ext <;> simp only [add, smul, Q, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v3) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v10) (by grind) (by grind)))) (by grind)
  | .v4 => by
    have e : add (vert .v4) (smul (1/1) (Q (vert .v4))) = ((smul (1) (vert .v0)) : Form K) := by
      ext <;> simp only [add, smul, Q, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v0) (by grind) (by grind))) (by grind)
  | .v5 => by
    have e : add (vert .v5) (smul (1/1) (Q (vert .v5))) = ((smul (1) (vert .v5)) : Form K) := by
      ext <;> simp only [add, smul, Q, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v5) (by grind) (by grind))) (by grind)
  | .v6 => by
    have e : add (vert .v6) (smul (1/1) (Q (vert .v6))) = ((smul (1) (vert .v9)) : Form K) := by
      ext <;> simp only [add, smul, Q, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v9) (by grind) (by grind))) (by grind)
  | .v7 => by
    have e : add (vert .v7) (smul (1/1) (Q (vert .v7))) = ((add (smul (1/2) (vert .v0)) (smul (1/2) (vert .v9))) : Form K) := by
      ext <;> simp only [add, smul, Q, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v0) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v9) (by grind) (by grind)))) (by grind)
  | .v8 => by
    have e : add (vert .v8) (smul (1/1) (Q (vert .v8))) = (smul 0 (vert .v0) : Form K) := by
      ext <;> simp only [add, smul, Q, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ (Ball.smul 0 0 1 _ (Ball.vert .v0) (by grind) (by grind)) (by grind)
  | .v9 => by
    have e : add (vert .v9) (smul (1/1) (Q (vert .v9))) = ((smul (1) (vert .v9)) : Form K) := by
      ext <;> simp only [add, smul, Q, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v9) (by grind) (by grind))) (by grind)
  | .v10 => by
    have e : add (vert .v10) (smul (1/1) (Q (vert .v10))) = ((add (smul (1/2) (vert .v3)) (smul (1/2) (vert .v10))) : Form K) := by
      ext <;> simp only [add, smul, Q, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v3) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v10) (by grind) (by grind)))) (by grind)
  | .v11 => by
    have e : add (vert .v11) (smul (1/1) (Q (vert .v11))) = ((add (smul (1/2) (vert .v0)) (add (smul (1/4) (vert .v3)) (smul (1/4) (vert .v10)))) : Form K) := by
      ext <;> simp only [add, smul, Q, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v0) (by grind) (by grind)) (Ball.add _ _ _ _ (Ball.smul (1/4) (1/4) 1 _ (Ball.vert .v3) (by grind) (by grind)) (Ball.smul (1/4) (1/4) 1 _ (Ball.vert .v10) (by grind) (by grind))))) (by grind)
  | .v12 => by
    have e : add (vert .v12) (smul (1/1) (Q (vert .v12))) = ((smul (1) (vert .v14)) : Form K) := by
      ext <;> simp only [add, smul, Q, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v14) (by grind) (by grind))) (by grind)
  | .v13 => by
    have e : add (vert .v13) (smul (1/1) (Q (vert .v13))) = ((add (smul (1/2) (vert .v0)) (smul (1/2) (vert .v14))) : Form K) := by
      ext <;> simp only [add, smul, Q, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v0) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v14) (by grind) (by grind)))) (by grind)
  | .v14 => by
    have e : add (vert .v14) (smul (1/1) (Q (vert .v14))) = ((smul (1) (vert .v14)) : Form K) := by
      ext <;> simp only [add, smul, Q, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v14) (by grind) (by grind))) (by grind)
  | .v15 => by
    have e : add (vert .v15) (smul (1/1) (Q (vert .v15))) = ((add (smul (1/2) (vert .v3)) (smul (1/2) (vert .v10))) : Form K) := by
      ext <;> simp only [add, smul, Q, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v3) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v10) (by grind) (by grind)))) (by grind)
  | .v16 => by
    have e : add (vert .v16) (smul (1/1) (Q (vert .v16))) = ((add (smul (1/2) (vert .v0)) (add (smul (1/4) (vert .v3)) (smul (1/4) (vert .v10)))) : Form K) := by
      ext <;> simp only [add, smul, Q, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v0) (by grind) (by grind)) (Ball.add _ _ _ _ (Ball.smul (1/4) (1/4) 1 _ (Ball.vert .v3) (by grind) (by grind)) (Ball.smul (1/4) (1/4) 1 _ (Ball.vert .v10) (by grind) (by grind))))) (by grind)

theorem Q_step {c : K} {x : Form K} (h : Ball c x) : Ball c (add x (smul (1/1) (Q x))) :=
  lift Q (1/1) (by intro x y; ext <;> simp only [add, Q] <;> grind)
    (by intro s x; ext <;> simp only [smul, Q] <;> grind) Q_vert h

theorem P_vert : ∀ i, Ball (K := K) 1 (add (vert i) (smul (1/1) (P (vert i))))
  | .v0 => by
    have e : add (vert .v0) (smul (1/1) (P (vert .v0))) = (smul 0 (vert .v0) : Form K) := by
      ext <;> simp only [add, smul, P, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ (Ball.smul 0 0 1 _ (Ball.vert .v0) (by grind) (by grind)) (by grind)
  | .v1 => by
    have e : add (vert .v1) (smul (1/1) (P (vert .v1))) = ((smul (1) (vert .v1)) : Form K) := by
      ext <;> simp only [add, smul, P, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v1) (by grind) (by grind))) (by grind)
  | .v2 => by
    have e : add (vert .v2) (smul (1/1) (P (vert .v2))) = ((add (smul (1/2) (vert .v3)) (smul (-(1/2)) (vert .v10))) : Form K) := by
      ext <;> simp only [add, smul, P, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v3) (by grind) (by grind)) (Ball.smul (-(1/2)) (1/2) 1 _ (Ball.vert .v10) (by grind) (by grind)))) (by grind)
  | .v3 => by
    have e : add (vert .v3) (smul (1/1) (P (vert .v3))) = ((add (smul (1/2) (vert .v3)) (smul (-(1/2)) (vert .v10))) : Form K) := by
      ext <;> simp only [add, smul, P, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v3) (by grind) (by grind)) (Ball.smul (-(1/2)) (1/2) 1 _ (Ball.vert .v10) (by grind) (by grind)))) (by grind)
  | .v4 => by
    have e : add (vert .v4) (smul (1/1) (P (vert .v4))) = ((smul (1) (vert .v8)) : Form K) := by
      ext <;> simp only [add, smul, P, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v8) (by grind) (by grind))) (by grind)
  | .v5 => by
    have e : add (vert .v5) (smul (1/1) (P (vert .v5))) = ((add (smul (1/2) (vert .v9)) (smul (-(1/2)) (vert .v14))) : Form K) := by
      ext <;> simp only [add, smul, P, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v9) (by grind) (by grind)) (Ball.smul (-(1/2)) (1/2) 1 _ (Ball.vert .v14) (by grind) (by grind)))) (by grind)
  | .v6 => by
    have e : add (vert .v6) (smul (1/1) (P (vert .v6))) = ((add (smul (1/2) (vert .v6)) (smul (-(1/2)) (vert .v12))) : Form K) := by
      ext <;> simp only [add, smul, P, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v6) (by grind) (by grind)) (Ball.smul (-(1/2)) (1/2) 1 _ (Ball.vert .v12) (by grind) (by grind)))) (by grind)
  | .v7 => by
    have e : add (vert .v7) (smul (1/1) (P (vert .v7))) = ((add (smul (1/2) (vert .v7)) (smul (-(1/2)) (vert .v13))) : Form K) := by
      ext <;> simp only [add, smul, P, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v7) (by grind) (by grind)) (Ball.smul (-(1/2)) (1/2) 1 _ (Ball.vert .v13) (by grind) (by grind)))) (by grind)
  | .v8 => by
    have e : add (vert .v8) (smul (1/1) (P (vert .v8))) = ((smul (1) (vert .v8)) : Form K) := by
      ext <;> simp only [add, smul, P, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v8) (by grind) (by grind))) (by grind)
  | .v9 => by
    have e : add (vert .v9) (smul (1/1) (P (vert .v9))) = ((add (smul (1/2) (vert .v9)) (smul (-(1/2)) (vert .v14))) : Form K) := by
      ext <;> simp only [add, smul, P, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v9) (by grind) (by grind)) (Ball.smul (-(1/2)) (1/2) 1 _ (Ball.vert .v14) (by grind) (by grind)))) (by grind)
  | .v10 => by
    have e : add (vert .v10) (smul (1/1) (P (vert .v10))) = ((add (smul (-(1/2)) (vert .v3)) (smul (1/2) (vert .v10))) : Form K) := by
      ext <;> simp only [add, smul, P, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (-(1/2)) (1/2) 1 _ (Ball.vert .v3) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v10) (by grind) (by grind)))) (by grind)
  | .v11 => by
    have e : add (vert .v11) (smul (1/1) (P (vert .v11))) = ((add (smul (-(1/2)) (vert .v3)) (smul (1/2) (vert .v10))) : Form K) := by
      ext <;> simp only [add, smul, P, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (-(1/2)) (1/2) 1 _ (Ball.vert .v3) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v10) (by grind) (by grind)))) (by grind)
  | .v12 => by
    have e : add (vert .v12) (smul (1/1) (P (vert .v12))) = ((add (smul (-(1/2)) (vert .v6)) (smul (1/2) (vert .v12))) : Form K) := by
      ext <;> simp only [add, smul, P, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (-(1/2)) (1/2) 1 _ (Ball.vert .v6) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v12) (by grind) (by grind)))) (by grind)
  | .v13 => by
    have e : add (vert .v13) (smul (1/1) (P (vert .v13))) = ((add (smul (-(1/4)) (vert .v3)) (add (smul (-(1/4)) (vert .v6)) (add (smul (1/4) (vert .v10)) (smul (1/4) (vert .v12))))) : Form K) := by
      ext <;> simp only [add, smul, P, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (-(1/4)) (1/4) 1 _ (Ball.vert .v3) (by grind) (by grind)) (Ball.add _ _ _ _ (Ball.smul (-(1/4)) (1/4) 1 _ (Ball.vert .v6) (by grind) (by grind)) (Ball.add _ _ _ _ (Ball.smul (1/4) (1/4) 1 _ (Ball.vert .v10) (by grind) (by grind)) (Ball.smul (1/4) (1/4) 1 _ (Ball.vert .v12) (by grind) (by grind)))))) (by grind)
  | .v14 => by
    have e : add (vert .v14) (smul (1/1) (P (vert .v14))) = ((add (smul (-(1/2)) (vert .v9)) (smul (1/2) (vert .v14))) : Form K) := by
      ext <;> simp only [add, smul, P, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (-(1/2)) (1/2) 1 _ (Ball.vert .v9) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v14) (by grind) (by grind)))) (by grind)
  | .v15 => by
    have e : add (vert .v15) (smul (1/1) (P (vert .v15))) = ((add (smul (-(1/2)) (vert .v3)) (smul (1/2) (vert .v10))) : Form K) := by
      ext <;> simp only [add, smul, P, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (-(1/2)) (1/2) 1 _ (Ball.vert .v3) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v10) (by grind) (by grind)))) (by grind)
  | .v16 => by
    have e : add (vert .v16) (smul (1/1) (P (vert .v16))) = ((add (smul (1/2) (vert .v3)) (smul (-(1/2)) (vert .v10))) : Form K) := by
      ext <;> simp only [add, smul, P, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v3) (by grind) (by grind)) (Ball.smul (-(1/2)) (1/2) 1 _ (Ball.vert .v10) (by grind) (by grind)))) (by grind)

theorem P_step {c : K} {x : Form K} (h : Ball c x) : Ball c (add x (smul (1/1) (P x))) :=
  lift P (1/1) (by intro x y; ext <;> simp only [add, P] <;> grind)
    (by intro s x; ext <;> simp only [smul, P] <;> grind) P_vert h

theorem H_vert : ∀ i, Ball (K := K) 1 (add (vert i) (smul (1/1) (H (vert i))))
  | .v0 => by
    have e : add (vert .v0) (smul (1/1) (H (vert .v0))) = (smul 0 (vert .v0) : Form K) := by
      ext <;> simp only [add, smul, H, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ (Ball.smul 0 0 1 _ (Ball.vert .v0) (by grind) (by grind)) (by grind)
  | .v1 => by
    have e : add (vert .v1) (smul (1/1) (H (vert .v1))) = ((smul (1) (vert .v1)) : Form K) := by
      ext <;> simp only [add, smul, H, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v1) (by grind) (by grind))) (by grind)
  | .v2 => by
    have e : add (vert .v2) (smul (1/1) (H (vert .v2))) = ((smul (1) (vert .v2)) : Form K) := by
      ext <;> simp only [add, smul, H, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v2) (by grind) (by grind))) (by grind)
  | .v3 => by
    have e : add (vert .v3) (smul (1/1) (H (vert .v3))) = ((smul (1) (vert .v2)) : Form K) := by
      ext <;> simp only [add, smul, H, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v2) (by grind) (by grind))) (by grind)
  | .v4 => by
    have e : add (vert .v4) (smul (1/1) (H (vert .v4))) = ((smul (1) (vert .v4)) : Form K) := by
      ext <;> simp only [add, smul, H, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v4) (by grind) (by grind))) (by grind)
  | .v5 => by
    have e : add (vert .v5) (smul (1/1) (H (vert .v5))) = ((smul (1) (vert .v5)) : Form K) := by
      ext <;> simp only [add, smul, H, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v5) (by grind) (by grind))) (by grind)
  | .v6 => by
    have e : add (vert .v6) (smul (1/1) (H (vert .v6))) = ((smul (1) (vert .v6)) : Form K) := by
      ext <;> simp only [add, smul, H, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v6) (by grind) (by grind))) (by grind)
  | .v7 => by
    have e : add (vert .v7) (smul (1/1) (H (vert .v7))) = ((add (smul (1/2) (vert .v2)) (smul (1/2) (vert .v6))) : Form K) := by
      ext <;> simp only [add, smul, H, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v2) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v6) (by grind) (by grind)))) (by grind)
  | .v8 => by
    have e : add (vert .v8) (smul (1/1) (H (vert .v8))) = ((smul (1) (vert .v4)) : Form K) := by
      ext <;> simp only [add, smul, H, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v4) (by grind) (by grind))) (by grind)
  | .v9 => by
    have e : add (vert .v9) (smul (1/1) (H (vert .v9))) = ((smul (1) (vert .v5)) : Form K) := by
      ext <;> simp only [add, smul, H, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v5) (by grind) (by grind))) (by grind)
  | .v10 => by
    have e : add (vert .v10) (smul (1/1) (H (vert .v10))) = ((smul (-(1)) (vert .v2)) : Form K) := by
      ext <;> simp only [add, smul, H, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (-(1)) (1) 1 _ (Ball.vert .v2) (by grind) (by grind))) (by grind)
  | .v11 => by
    have e : add (vert .v11) (smul (1/1) (H (vert .v11))) = ((smul (-(1)) (vert .v2)) : Form K) := by
      ext <;> simp only [add, smul, H, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (-(1)) (1) 1 _ (Ball.vert .v2) (by grind) (by grind))) (by grind)
  | .v12 => by
    have e : add (vert .v12) (smul (1/1) (H (vert .v12))) = ((smul (-(1)) (vert .v6)) : Form K) := by
      ext <;> simp only [add, smul, H, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (-(1)) (1) 1 _ (Ball.vert .v6) (by grind) (by grind))) (by grind)
  | .v13 => by
    have e : add (vert .v13) (smul (1/1) (H (vert .v13))) = ((add (smul (-(1/2)) (vert .v2)) (smul (-(1/2)) (vert .v6))) : Form K) := by
      ext <;> simp only [add, smul, H, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (-(1/2)) (1/2) 1 _ (Ball.vert .v2) (by grind) (by grind)) (Ball.smul (-(1/2)) (1/2) 1 _ (Ball.vert .v6) (by grind) (by grind)))) (by grind)
  | .v14 => by
    have e : add (vert .v14) (smul (1/1) (H (vert .v14))) = ((smul (-(1)) (vert .v5)) : Form K) := by
      ext <;> simp only [add, smul, H, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (-(1)) (1) 1 _ (Ball.vert .v5) (by grind) (by grind))) (by grind)
  | .v15 => by
    have e : add (vert .v15) (smul (1/1) (H (vert .v15))) = ((smul (-(1)) (vert .v2)) : Form K) := by
      ext <;> simp only [add, smul, H, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (-(1)) (1) 1 _ (Ball.vert .v2) (by grind) (by grind))) (by grind)
  | .v16 => by
    have e : add (vert .v16) (smul (1/1) (H (vert .v16))) = ((smul (1) (vert .v2)) : Form K) := by
      ext <;> simp only [add, smul, H, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v2) (by grind) (by grind))) (by grind)

theorem H_step {c : K} {x : Form K} (h : Ball c x) : Ball c (add x (smul (1/1) (H x))) :=
  lift H (1/1) (by intro x y; ext <;> simp only [add, H] <;> grind)
    (by intro s x; ext <;> simp only [smul, H] <;> grind) H_vert h

theorem G_vert : ∀ i, Ball (K := K) 1 (add (vert i) (smul (1/1) (G (vert i))))
  | .v0 => by
    have e : add (vert .v0) (smul (1/1) (G (vert .v0))) = ((smul (1) (vert .v4)) : Form K) := by
      ext <;> simp only [add, smul, G, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v4) (by grind) (by grind))) (by grind)
  | .v1 => by
    have e : add (vert .v1) (smul (1/1) (G (vert .v1))) = (smul 0 (vert .v0) : Form K) := by
      ext <;> simp only [add, smul, G, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ (Ball.smul 0 0 1 _ (Ball.vert .v0) (by grind) (by grind)) (by grind)
  | .v2 => by
    have e : add (vert .v2) (smul (1/1) (G (vert .v2))) = ((smul (1) (vert .v2)) : Form K) := by
      ext <;> simp only [add, smul, G, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v2) (by grind) (by grind))) (by grind)
  | .v3 => by
    have e : add (vert .v3) (smul (1/1) (G (vert .v3))) = ((smul (1) (vert .v3)) : Form K) := by
      ext <;> simp only [add, smul, G, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v3) (by grind) (by grind))) (by grind)
  | .v4 => by
    have e : add (vert .v4) (smul (1/1) (G (vert .v4))) = ((smul (1) (vert .v4)) : Form K) := by
      ext <;> simp only [add, smul, G, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v4) (by grind) (by grind))) (by grind)
  | .v5 => by
    have e : add (vert .v5) (smul (1/1) (G (vert .v5))) = ((smul (-(1)) (vert .v4)) : Form K) := by
      ext <;> simp only [add, smul, G, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (-(1)) (1) 1 _ (Ball.vert .v4) (by grind) (by grind))) (by grind)
  | .v6 => by
    have e : add (vert .v6) (smul (1/1) (G (vert .v6))) = ((smul (1) (vert .v2)) : Form K) := by
      ext <;> simp only [add, smul, G, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v2) (by grind) (by grind))) (by grind)
  | .v7 => by
    have e : add (vert .v7) (smul (1/1) (G (vert .v7))) = ((add (smul (1/4) (vert .v4)) (add (smul (1/2) (vert .v7)) (smul (1/4) (vert .v14)))) : Form K) := by
      ext <;> simp only [add, smul, G, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/4) (1/4) 1 _ (Ball.vert .v4) (by grind) (by grind)) (Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v7) (by grind) (by grind)) (Ball.smul (1/4) (1/4) 1 _ (Ball.vert .v14) (by grind) (by grind))))) (by grind)
  | .v8 => by
    have e : add (vert .v8) (smul (1/1) (G (vert .v8))) = (smul 0 (vert .v0) : Form K) := by
      ext <;> simp only [add, smul, G, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ (Ball.smul 0 0 1 _ (Ball.vert .v0) (by grind) (by grind)) (by grind)
  | .v9 => by
    have e : add (vert .v9) (smul (1/1) (G (vert .v9))) = ((smul (1) (vert .v3)) : Form K) := by
      ext <;> simp only [add, smul, G, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v3) (by grind) (by grind))) (by grind)
  | .v10 => by
    have e : add (vert .v10) (smul (1/1) (G (vert .v10))) = ((smul (1) (vert .v3)) : Form K) := by
      ext <;> simp only [add, smul, G, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v3) (by grind) (by grind))) (by grind)
  | .v11 => by
    have e : add (vert .v11) (smul (1/1) (G (vert .v11))) = ((add (smul (1/4) (vert .v4)) (add (smul (1/2) (vert .v7)) (smul (1/4) (vert .v14)))) : Form K) := by
      ext <;> simp only [add, smul, G, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/4) (1/4) 1 _ (Ball.vert .v4) (by grind) (by grind)) (Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v7) (by grind) (by grind)) (Ball.smul (1/4) (1/4) 1 _ (Ball.vert .v14) (by grind) (by grind))))) (by grind)
  | .v12 => by
    have e : add (vert .v12) (smul (1/1) (G (vert .v12))) = ((smul (1) (vert .v2)) : Form K) := by
      ext <;> simp only [add, smul, G, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v2) (by grind) (by grind))) (by grind)
  | .v13 => by
    have e : add (vert .v13) (smul (1/1) (G (vert .v13))) = ((add (smul (1/4) (vert .v4)) (add (smul (1/2) (vert .v7)) (smul (1/4) (vert .v14)))) : Form K) := by
      ext <;> simp only [add, smul, G, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/4) (1/4) 1 _ (Ball.vert .v4) (by grind) (by grind)) (Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v7) (by grind) (by grind)) (Ball.smul (1/4) (1/4) 1 _ (Ball.vert .v14) (by grind) (by grind))))) (by grind)
  | .v14 => by
    have e : add (vert .v14) (smul (1/1) (G (vert .v14))) = ((smul (1) (vert .v3)) : Form K) := by
      ext <;> simp only [add, smul, G, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v3) (by grind) (by grind))) (by grind)
  | .v15 => by
    have e : add (vert .v15) (smul (1/1) (G (vert .v15))) = ((smul (1) (vert .v2)) : Form K) := by
      ext <;> simp only [add, smul, G, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v2) (by grind) (by grind))) (by grind)
  | .v16 => by
    have e : add (vert .v16) (smul (1/1) (G (vert .v16))) = ((add (smul (1/4) (vert .v4)) (add (smul (1/2) (vert .v7)) (smul (1/4) (vert .v14)))) : Form K) := by
      ext <;> simp only [add, smul, G, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/4) (1/4) 1 _ (Ball.vert .v4) (by grind) (by grind)) (Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v7) (by grind) (by grind)) (Ball.smul (1/4) (1/4) 1 _ (Ball.vert .v14) (by grind) (by grind))))) (by grind)

theorem G_step {c : K} {x : Form K} (h : Ball c x) : Ball c (add x (smul (1/1) (G x))) :=
  lift G (1/1) (by intro x y; ext <;> simp only [add, G] <;> grind)
    (by intro s x; ext <;> simp only [smul, G] <;> grind) G_vert h

theorem C1_vert : ∀ i, Ball (K := K) 1 (add (vert i) (smul (1/1) (C1 (vert i))))
  | .v0 => by
    have e : add (vert .v0) (smul (1/1) (C1 (vert .v0))) = (smul 0 (vert .v0) : Form K) := by
      ext <;> simp only [add, smul, C1, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ (Ball.smul 0 0 1 _ (Ball.vert .v0) (by grind) (by grind)) (by grind)
  | .v1 => by
    have e : add (vert .v1) (smul (1/1) (C1 (vert .v1))) = (smul 0 (vert .v0) : Form K) := by
      ext <;> simp only [add, smul, C1, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ (Ball.smul 0 0 1 _ (Ball.vert .v0) (by grind) (by grind)) (by grind)
  | .v2 => by
    have e : add (vert .v2) (smul (1/1) (C1 (vert .v2))) = (smul 0 (vert .v0) : Form K) := by
      ext <;> simp only [add, smul, C1, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ (Ball.smul 0 0 1 _ (Ball.vert .v0) (by grind) (by grind)) (by grind)
  | .v3 => by
    have e : add (vert .v3) (smul (1/1) (C1 (vert .v3))) = (smul 0 (vert .v0) : Form K) := by
      ext <;> simp only [add, smul, C1, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ (Ball.smul 0 0 1 _ (Ball.vert .v0) (by grind) (by grind)) (by grind)
  | .v4 => by
    have e : add (vert .v4) (smul (1/1) (C1 (vert .v4))) = (smul 0 (vert .v0) : Form K) := by
      ext <;> simp only [add, smul, C1, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ (Ball.smul 0 0 1 _ (Ball.vert .v0) (by grind) (by grind)) (by grind)
  | .v5 => by
    have e : add (vert .v5) (smul (1/1) (C1 (vert .v5))) = (smul 0 (vert .v0) : Form K) := by
      ext <;> simp only [add, smul, C1, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ (Ball.smul 0 0 1 _ (Ball.vert .v0) (by grind) (by grind)) (by grind)
  | .v6 => by
    have e : add (vert .v6) (smul (1/1) (C1 (vert .v6))) = (smul 0 (vert .v0) : Form K) := by
      ext <;> simp only [add, smul, C1, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ (Ball.smul 0 0 1 _ (Ball.vert .v0) (by grind) (by grind)) (by grind)
  | .v7 => by
    have e : add (vert .v7) (smul (1/1) (C1 (vert .v7))) = (smul 0 (vert .v0) : Form K) := by
      ext <;> simp only [add, smul, C1, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ (Ball.smul 0 0 1 _ (Ball.vert .v0) (by grind) (by grind)) (by grind)
  | .v8 => by
    have e : add (vert .v8) (smul (1/1) (C1 (vert .v8))) = (smul 0 (vert .v0) : Form K) := by
      ext <;> simp only [add, smul, C1, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ (Ball.smul 0 0 1 _ (Ball.vert .v0) (by grind) (by grind)) (by grind)
  | .v9 => by
    have e : add (vert .v9) (smul (1/1) (C1 (vert .v9))) = (smul 0 (vert .v0) : Form K) := by
      ext <;> simp only [add, smul, C1, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ (Ball.smul 0 0 1 _ (Ball.vert .v0) (by grind) (by grind)) (by grind)
  | .v10 => by
    have e : add (vert .v10) (smul (1/1) (C1 (vert .v10))) = (smul 0 (vert .v0) : Form K) := by
      ext <;> simp only [add, smul, C1, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ (Ball.smul 0 0 1 _ (Ball.vert .v0) (by grind) (by grind)) (by grind)
  | .v11 => by
    have e : add (vert .v11) (smul (1/1) (C1 (vert .v11))) = (smul 0 (vert .v0) : Form K) := by
      ext <;> simp only [add, smul, C1, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ (Ball.smul 0 0 1 _ (Ball.vert .v0) (by grind) (by grind)) (by grind)
  | .v12 => by
    have e : add (vert .v12) (smul (1/1) (C1 (vert .v12))) = (smul 0 (vert .v0) : Form K) := by
      ext <;> simp only [add, smul, C1, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ (Ball.smul 0 0 1 _ (Ball.vert .v0) (by grind) (by grind)) (by grind)
  | .v13 => by
    have e : add (vert .v13) (smul (1/1) (C1 (vert .v13))) = (smul 0 (vert .v0) : Form K) := by
      ext <;> simp only [add, smul, C1, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ (Ball.smul 0 0 1 _ (Ball.vert .v0) (by grind) (by grind)) (by grind)
  | .v14 => by
    have e : add (vert .v14) (smul (1/1) (C1 (vert .v14))) = (smul 0 (vert .v0) : Form K) := by
      ext <;> simp only [add, smul, C1, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ (Ball.smul 0 0 1 _ (Ball.vert .v0) (by grind) (by grind)) (by grind)
  | .v15 => by
    have e : add (vert .v15) (smul (1/1) (C1 (vert .v15))) = (smul 0 (vert .v0) : Form K) := by
      ext <;> simp only [add, smul, C1, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ (Ball.smul 0 0 1 _ (Ball.vert .v0) (by grind) (by grind)) (by grind)
  | .v16 => by
    have e : add (vert .v16) (smul (1/1) (C1 (vert .v16))) = (smul 0 (vert .v0) : Form K) := by
      ext <;> simp only [add, smul, C1, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ (Ball.smul 0 0 1 _ (Ball.vert .v0) (by grind) (by grind)) (by grind)

theorem C1_step {c : K} {x : Form K} (h : Ball c x) : Ball c (add x (smul (1/1) (C1 x))) :=
  lift C1 (1/1) (by intro x y; ext <;> simp only [add, C1, C] <;> grind)
    (by intro s x; ext <;> simp only [smul, C1, C] <;> grind) C1_vert h

theorem C2_vert : ∀ i, Ball (K := K) 1 (add (vert i) (smul (1/1) (C2 (vert i))))
  | .v0 => by
    have e : add (vert .v0) (smul (1/1) (C2 (vert .v0))) = ((add (smul (1/2) (vert .v6)) (smul (1/2) (vert .v12))) : Form K) := by
      ext <;> simp only [add, smul, C2, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v6) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v12) (by grind) (by grind)))) (by grind)
  | .v1 => by
    have e : add (vert .v1) (smul (1/1) (C2 (vert .v1))) = (smul 0 (vert .v0) : Form K) := by
      ext <;> simp only [add, smul, C2, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ (Ball.smul 0 0 1 _ (Ball.vert .v0) (by grind) (by grind)) (by grind)
  | .v2 => by
    have e : add (vert .v2) (smul (1/1) (C2 (vert .v2))) = ((smul (1) (vert .v2)) : Form K) := by
      ext <;> simp only [add, smul, C2, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v2) (by grind) (by grind))) (by grind)
  | .v3 => by
    have e : add (vert .v3) (smul (1/1) (C2 (vert .v3))) = ((smul (1) (vert .v3)) : Form K) := by
      ext <;> simp only [add, smul, C2, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v3) (by grind) (by grind))) (by grind)
  | .v4 => by
    have e : add (vert .v4) (smul (1/1) (C2 (vert .v4))) = ((smul (1) (vert .v2)) : Form K) := by
      ext <;> simp only [add, smul, C2, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v2) (by grind) (by grind))) (by grind)
  | .v5 => by
    have e : add (vert .v5) (smul (1/1) (C2 (vert .v5))) = ((smul (-(1)) (vert .v2)) : Form K) := by
      ext <;> simp only [add, smul, C2, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (-(1)) (1) 1 _ (Ball.vert .v2) (by grind) (by grind))) (by grind)
  | .v6 => by
    have e : add (vert .v6) (smul (1/1) (C2 (vert .v6))) = ((smul (1) (vert .v2)) : Form K) := by
      ext <;> simp only [add, smul, C2, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v2) (by grind) (by grind))) (by grind)
  | .v7 => by
    have e : add (vert .v7) (smul (1/1) (C2 (vert .v7))) = ((add (smul (1/2) (vert .v2)) (smul (1/2) (vert .v3))) : Form K) := by
      ext <;> simp only [add, smul, C2, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v2) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v3) (by grind) (by grind)))) (by grind)
  | .v8 => by
    have e : add (vert .v8) (smul (1/1) (C2 (vert .v8))) = ((add (smul (1/2) (vert .v3)) (smul (-(1/2)) (vert .v10))) : Form K) := by
      ext <;> simp only [add, smul, C2, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v3) (by grind) (by grind)) (Ball.smul (-(1/2)) (1/2) 1 _ (Ball.vert .v10) (by grind) (by grind)))) (by grind)
  | .v9 => by
    have e : add (vert .v9) (smul (1/1) (C2 (vert .v9))) = ((smul (1) (vert .v10)) : Form K) := by
      ext <;> simp only [add, smul, C2, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v10) (by grind) (by grind))) (by grind)
  | .v10 => by
    have e : add (vert .v10) (smul (1/1) (C2 (vert .v10))) = ((smul (1) (vert .v10)) : Form K) := by
      ext <;> simp only [add, smul, C2, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v10) (by grind) (by grind))) (by grind)
  | .v11 => by
    have e : add (vert .v11) (smul (1/1) (C2 (vert .v11))) = ((add (smul (1/2) (vert .v10)) (smul (1/2) (vert .v15))) : Form K) := by
      ext <;> simp only [add, smul, C2, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v10) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v15) (by grind) (by grind)))) (by grind)
  | .v12 => by
    have e : add (vert .v12) (smul (1/1) (C2 (vert .v12))) = ((smul (1) (vert .v15)) : Form K) := by
      ext <;> simp only [add, smul, C2, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v15) (by grind) (by grind))) (by grind)
  | .v13 => by
    have e : add (vert .v13) (smul (1/1) (C2 (vert .v13))) = ((add (smul (1/2) (vert .v10)) (smul (1/2) (vert .v15))) : Form K) := by
      ext <;> simp only [add, smul, C2, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v10) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v15) (by grind) (by grind)))) (by grind)
  | .v14 => by
    have e : add (vert .v14) (smul (1/1) (C2 (vert .v14))) = ((smul (1) (vert .v3)) : Form K) := by
      ext <;> simp only [add, smul, C2, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v3) (by grind) (by grind))) (by grind)
  | .v15 => by
    have e : add (vert .v15) (smul (1/1) (C2 (vert .v15))) = ((smul (1) (vert .v15)) : Form K) := by
      ext <;> simp only [add, smul, C2, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v15) (by grind) (by grind))) (by grind)
  | .v16 => by
    have e : add (vert .v16) (smul (1/1) (C2 (vert .v16))) = ((add (smul (1/2) (vert .v2)) (smul (1/2) (vert .v3))) : Form K) := by
      ext <;> simp only [add, smul, C2, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v2) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v3) (by grind) (by grind)))) (by grind)

theorem C2_step {c : K} {x : Form K} (h : Ball c x) : Ball c (add x (smul (1/1) (C2 x))) :=
  lift C2 (1/1) (by intro x y; ext <;> simp only [add, C2, C] <;> grind)
    (by intro s x; ext <;> simp only [smul, C2, C] <;> grind) C2_vert h

theorem C3_vert : ∀ i, Ball (K := K) 1 (add (vert i) (smul (1/2) (C3 (vert i))))
  | .v0 => by
    have e : add (vert .v0) (smul (1/2) (C3 (vert .v0))) = ((smul (1/2) (vert .v0)) : Form K) := by
      ext <;> simp only [add, smul, C3, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v0) (by grind) (by grind))) (by grind)
  | .v1 => by
    have e : add (vert .v1) (smul (1/2) (C3 (vert .v1))) = ((smul (1) (vert .v1)) : Form K) := by
      ext <;> simp only [add, smul, C3, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v1) (by grind) (by grind))) (by grind)
  | .v2 => by
    have e : add (vert .v2) (smul (1/2) (C3 (vert .v2))) = ((smul (1/2) (vert .v2)) : Form K) := by
      ext <;> simp only [add, smul, C3, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v2) (by grind) (by grind))) (by grind)
  | .v3 => by
    have e : add (vert .v3) (smul (1/2) (C3 (vert .v3))) = ((add (smul (1/4) (vert .v3)) (smul (-(1/4)) (vert .v10))) : Form K) := by
      ext <;> simp only [add, smul, C3, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/4) (1/4) 1 _ (Ball.vert .v3) (by grind) (by grind)) (Ball.smul (-(1/4)) (1/4) 1 _ (Ball.vert .v10) (by grind) (by grind)))) (by grind)
  | .v4 => by
    have e : add (vert .v4) (smul (1/2) (C3 (vert .v4))) = ((add (smul (1/2) (vert .v1)) (smul (1/2) (vert .v4))) : Form K) := by
      ext <;> simp only [add, smul, C3, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v1) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v4) (by grind) (by grind)))) (by grind)
  | .v5 => by
    have e : add (vert .v5) (smul (1/2) (C3 (vert .v5))) = ((smul (1/2) (vert .v5)) : Form K) := by
      ext <;> simp only [add, smul, C3, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v5) (by grind) (by grind))) (by grind)
  | .v6 => by
    have e : add (vert .v6) (smul (1/2) (C3 (vert .v6))) = ((add (smul (1/2) (vert .v1)) (smul (1/2) (vert .v6))) : Form K) := by
      ext <;> simp only [add, smul, C3, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v1) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v6) (by grind) (by grind)))) (by grind)
  | .v7 => by
    have e : add (vert .v7) (smul (1/2) (C3 (vert .v7))) = ((add (smul (1/4) (vert .v0)) (add (smul (1/4) (vert .v6)) (smul (-(1/4)) (vert .v12)))) : Form K) := by
      ext <;> simp only [add, smul, C3, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/4) (1/4) 1 _ (Ball.vert .v0) (by grind) (by grind)) (Ball.add _ _ _ _ (Ball.smul (1/4) (1/4) 1 _ (Ball.vert .v6) (by grind) (by grind)) (Ball.smul (-(1/4)) (1/4) 1 _ (Ball.vert .v12) (by grind) (by grind))))) (by grind)
  | .v8 => by
    have e : add (vert .v8) (smul (1/2) (C3 (vert .v8))) = ((add (smul (1/2) (vert .v1)) (smul (1/2) (vert .v8))) : Form K) := by
      ext <;> simp only [add, smul, C3, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v1) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v8) (by grind) (by grind)))) (by grind)
  | .v9 => by
    have e : add (vert .v9) (smul (1/2) (C3 (vert .v9))) = ((add (smul (1/4) (vert .v9)) (smul (-(1/4)) (vert .v14))) : Form K) := by
      ext <;> simp only [add, smul, C3, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/4) (1/4) 1 _ (Ball.vert .v9) (by grind) (by grind)) (Ball.smul (-(1/4)) (1/4) 1 _ (Ball.vert .v14) (by grind) (by grind)))) (by grind)
  | .v10 => by
    have e : add (vert .v10) (smul (1/2) (C3 (vert .v10))) = ((add (smul (-(1/4)) (vert .v3)) (smul (1/4) (vert .v10))) : Form K) := by
      ext <;> simp only [add, smul, C3, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (-(1/4)) (1/4) 1 _ (Ball.vert .v3) (by grind) (by grind)) (Ball.smul (1/4) (1/4) 1 _ (Ball.vert .v10) (by grind) (by grind)))) (by grind)
  | .v11 => by
    have e : add (vert .v11) (smul (1/2) (C3 (vert .v11))) = ((add (smul (1/12) (vert .v0)) (add (smul (-(1/6)) (vert .v3)) (smul (1/3) (vert .v11)))) : Form K) := by
      ext <;> simp only [add, smul, C3, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/12) (1/12) 1 _ (Ball.vert .v0) (by grind) (by grind)) (Ball.add _ _ _ _ (Ball.smul (-(1/6)) (1/6) 1 _ (Ball.vert .v3) (by grind) (by grind)) (Ball.smul (1/3) (1/3) 1 _ (Ball.vert .v11) (by grind) (by grind))))) (by grind)
  | .v12 => by
    have e : add (vert .v12) (smul (1/2) (C3 (vert .v12))) = ((add (smul (-(1/2)) (vert .v1)) (smul (1/2) (vert .v12))) : Form K) := by
      ext <;> simp only [add, smul, C3, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (-(1/2)) (1/2) 1 _ (Ball.vert .v1) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v12) (by grind) (by grind)))) (by grind)
  | .v13 => by
    have e : add (vert .v13) (smul (1/2) (C3 (vert .v13))) = ((add (smul (1/4) (vert .v0)) (add (smul (-(1/4)) (vert .v6)) (smul (1/4) (vert .v12)))) : Form K) := by
      ext <;> simp only [add, smul, C3, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/4) (1/4) 1 _ (Ball.vert .v0) (by grind) (by grind)) (Ball.add _ _ _ _ (Ball.smul (-(1/4)) (1/4) 1 _ (Ball.vert .v6) (by grind) (by grind)) (Ball.smul (1/4) (1/4) 1 _ (Ball.vert .v12) (by grind) (by grind))))) (by grind)
  | .v14 => by
    have e : add (vert .v14) (smul (1/2) (C3 (vert .v14))) = ((add (smul (-(1/4)) (vert .v9)) (smul (1/4) (vert .v14))) : Form K) := by
      ext <;> simp only [add, smul, C3, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (-(1/4)) (1/4) 1 _ (Ball.vert .v9) (by grind) (by grind)) (Ball.smul (1/4) (1/4) 1 _ (Ball.vert .v14) (by grind) (by grind)))) (by grind)
  | .v15 => by
    have e : add (vert .v15) (smul (1/2) (C3 (vert .v15))) = ((smul (1/2) (vert .v15)) : Form K) := by
      ext <;> simp only [add, smul, C3, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v15) (by grind) (by grind))) (by grind)
  | .v16 => by
    have e : add (vert .v16) (smul (1/2) (C3 (vert .v16))) = ((add (smul (1/12) (vert .v0)) (add (smul (-(1/6)) (vert .v10)) (smul (1/3) (vert .v16)))) : Form K) := by
      ext <;> simp only [add, smul, C3, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/12) (1/12) 1 _ (Ball.vert .v0) (by grind) (by grind)) (Ball.add _ _ _ _ (Ball.smul (-(1/6)) (1/6) 1 _ (Ball.vert .v10) (by grind) (by grind)) (Ball.smul (1/3) (1/3) 1 _ (Ball.vert .v16) (by grind) (by grind))))) (by grind)

theorem C3_step {c : K} {x : Form K} (h : Ball c x) : Ball c (add x (smul (1/2) (C3 x))) :=
  lift C3 (1/2) (by intro x y; ext <;> simp only [add, C3, C] <;> grind)
    (by intro s x; ext <;> simp only [smul, C3, C] <;> grind) C3_vert h

theorem C4_vert : ∀ i, Ball (K := K) 1 (add (vert i) (smul (1/3) (C4 (vert i))))
  | .v0 => by
    have e : add (vert .v0) (smul (1/3) (C4 (vert .v0))) = ((smul (1/3) (vert .v0)) : Form K) := by
      ext <;> simp only [add, smul, C4, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1/3) (1/3) 1 _ (Ball.vert .v0) (by grind) (by grind))) (by grind)
  | .v1 => by
    have e : add (vert .v1) (smul (1/3) (C4 (vert .v1))) = ((smul (2/3) (vert .v1)) : Form K) := by
      ext <;> simp only [add, smul, C4, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (2/3) (2/3) 1 _ (Ball.vert .v1) (by grind) (by grind))) (by grind)
  | .v2 => by
    have e : add (vert .v2) (smul (1/3) (C4 (vert .v2))) = ((smul (1/3) (vert .v6)) : Form K) := by
      ext <;> simp only [add, smul, C4, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1/3) (1/3) 1 _ (Ball.vert .v6) (by grind) (by grind))) (by grind)
  | .v3 => by
    have e : add (vert .v3) (smul (1/3) (C4 (vert .v3))) = ((add (smul (1/3) (vert .v0)) (add (smul (1/6) (vert .v6)) (smul (-(1/6)) (vert .v12)))) : Form K) := by
      ext <;> simp only [add, smul, C4, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/3) (1/3) 1 _ (Ball.vert .v0) (by grind) (by grind)) (Ball.add _ _ _ _ (Ball.smul (1/6) (1/6) 1 _ (Ball.vert .v6) (by grind) (by grind)) (Ball.smul (-(1/6)) (1/6) 1 _ (Ball.vert .v12) (by grind) (by grind))))) (by grind)
  | .v4 => by
    have e : add (vert .v4) (smul (1/3) (C4 (vert .v4))) = ((add (smul (1/3) (vert .v1)) (smul (1/3) (vert .v4))) : Form K) := by
      ext <;> simp only [add, smul, C4, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/3) (1/3) 1 _ (Ball.vert .v1) (by grind) (by grind)) (Ball.smul (1/3) (1/3) 1 _ (Ball.vert .v4) (by grind) (by grind)))) (by grind)
  | .v5 => by
    have e : add (vert .v5) (smul (1/3) (C4 (vert .v5))) = ((smul (1/3) (vert .v5)) : Form K) := by
      ext <;> simp only [add, smul, C4, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1/3) (1/3) 1 _ (Ball.vert .v5) (by grind) (by grind))) (by grind)
  | .v6 => by
    have e : add (vert .v6) (smul (1/3) (C4 (vert .v6))) = ((add (smul (2/3) (vert .v1)) (smul (1/3) (vert .v6))) : Form K) := by
      ext <;> simp only [add, smul, C4, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (2/3) (2/3) 1 _ (Ball.vert .v1) (by grind) (by grind)) (Ball.smul (1/3) (1/3) 1 _ (Ball.vert .v6) (by grind) (by grind)))) (by grind)
  | .v7 => by
    have e : add (vert .v7) (smul (1/3) (C4 (vert .v7))) = ((add (smul (1/3) (vert .v0)) (add (smul (1/3) (vert .v1)) (add (smul (1/6) (vert .v6)) (smul (-(1/6)) (vert .v12))))) : Form K) := by
      ext <;> simp only [add, smul, C4, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/3) (1/3) 1 _ (Ball.vert .v0) (by grind) (by grind)) (Ball.add _ _ _ _ (Ball.smul (1/3) (1/3) 1 _ (Ball.vert .v1) (by grind) (by grind)) (Ball.add _ _ _ _ (Ball.smul (1/6) (1/6) 1 _ (Ball.vert .v6) (by grind) (by grind)) (Ball.smul (-(1/6)) (1/6) 1 _ (Ball.vert .v12) (by grind) (by grind)))))) (by grind)
  | .v8 => by
    have e : add (vert .v8) (smul (1/3) (C4 (vert .v8))) = ((add (smul (1/3) (vert .v1)) (smul (1/3) (vert .v8))) : Form K) := by
      ext <;> simp only [add, smul, C4, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/3) (1/3) 1 _ (Ball.vert .v1) (by grind) (by grind)) (Ball.smul (1/3) (1/3) 1 _ (Ball.vert .v8) (by grind) (by grind)))) (by grind)
  | .v9 => by
    have e : add (vert .v9) (smul (1/3) (C4 (vert .v9))) = ((add (smul (1/3) (vert .v0)) (add (smul (1/6) (vert .v9)) (smul (-(1/6)) (vert .v14)))) : Form K) := by
      ext <;> simp only [add, smul, C4, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/3) (1/3) 1 _ (Ball.vert .v0) (by grind) (by grind)) (Ball.add _ _ _ _ (Ball.smul (1/6) (1/6) 1 _ (Ball.vert .v9) (by grind) (by grind)) (Ball.smul (-(1/6)) (1/6) 1 _ (Ball.vert .v14) (by grind) (by grind))))) (by grind)
  | .v10 => by
    have e : add (vert .v10) (smul (1/3) (C4 (vert .v10))) = ((add (smul (1/3) (vert .v0)) (add (smul (-(1/6)) (vert .v6)) (smul (1/6) (vert .v12)))) : Form K) := by
      ext <;> simp only [add, smul, C4, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/3) (1/3) 1 _ (Ball.vert .v0) (by grind) (by grind)) (Ball.add _ _ _ _ (Ball.smul (-(1/6)) (1/6) 1 _ (Ball.vert .v6) (by grind) (by grind)) (Ball.smul (1/6) (1/6) 1 _ (Ball.vert .v12) (by grind) (by grind))))) (by grind)
  | .v11 => by
    have e : add (vert .v11) (smul (1/3) (C4 (vert .v11))) = ((add (smul (1/3) (vert .v0)) (add (smul (-(1/6)) (vert .v6)) (smul (1/6) (vert .v12)))) : Form K) := by
      ext <;> simp only [add, smul, C4, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/3) (1/3) 1 _ (Ball.vert .v0) (by grind) (by grind)) (Ball.add _ _ _ _ (Ball.smul (-(1/6)) (1/6) 1 _ (Ball.vert .v6) (by grind) (by grind)) (Ball.smul (1/6) (1/6) 1 _ (Ball.vert .v12) (by grind) (by grind))))) (by grind)
  | .v12 => by
    have e : add (vert .v12) (smul (1/3) (C4 (vert .v12))) = ((add (smul (-(2/3)) (vert .v1)) (smul (1/3) (vert .v12))) : Form K) := by
      ext <;> simp only [add, smul, C4, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (-(2/3)) (2/3) 1 _ (Ball.vert .v1) (by grind) (by grind)) (Ball.smul (1/3) (1/3) 1 _ (Ball.vert .v12) (by grind) (by grind)))) (by grind)
  | .v13 => by
    have e : add (vert .v13) (smul (1/3) (C4 (vert .v13))) = ((add (smul (1/3) (vert .v0)) (add (smul (-(1/3)) (vert .v1)) (add (smul (-(1/6)) (vert .v6)) (smul (1/6) (vert .v12))))) : Form K) := by
      ext <;> simp only [add, smul, C4, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/3) (1/3) 1 _ (Ball.vert .v0) (by grind) (by grind)) (Ball.add _ _ _ _ (Ball.smul (-(1/3)) (1/3) 1 _ (Ball.vert .v1) (by grind) (by grind)) (Ball.add _ _ _ _ (Ball.smul (-(1/6)) (1/6) 1 _ (Ball.vert .v6) (by grind) (by grind)) (Ball.smul (1/6) (1/6) 1 _ (Ball.vert .v12) (by grind) (by grind)))))) (by grind)
  | .v14 => by
    have e : add (vert .v14) (smul (1/3) (C4 (vert .v14))) = ((smul (-(1/3)) (vert .v5)) : Form K) := by
      ext <;> simp only [add, smul, C4, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (-(1/3)) (1/3) 1 _ (Ball.vert .v5) (by grind) (by grind))) (by grind)
  | .v15 => by
    have e : add (vert .v15) (smul (1/3) (C4 (vert .v15))) = ((smul (1/3) (vert .v12)) : Form K) := by
      ext <;> simp only [add, smul, C4, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1/3) (1/3) 1 _ (Ball.vert .v12) (by grind) (by grind))) (by grind)
  | .v16 => by
    have e : add (vert .v16) (smul (1/3) (C4 (vert .v16))) = ((add (smul (1/3) (vert .v0)) (add (smul (1/6) (vert .v6)) (smul (-(1/6)) (vert .v12)))) : Form K) := by
      ext <;> simp only [add, smul, C4, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/3) (1/3) 1 _ (Ball.vert .v0) (by grind) (by grind)) (Ball.add _ _ _ _ (Ball.smul (1/6) (1/6) 1 _ (Ball.vert .v6) (by grind) (by grind)) (Ball.smul (-(1/6)) (1/6) 1 _ (Ball.vert .v12) (by grind) (by grind))))) (by grind)

theorem C4_step {c : K} {x : Form K} (h : Ball c x) : Ball c (add x (smul (1/3) (C4 x))) :=
  lift C4 (1/3) (by intro x y; ext <;> simp only [add, C4, C] <;> grind)
    (by intro s x; ext <;> simp only [smul, C4, C] <;> grind) C4_vert h

theorem C5_vert : ∀ i, Ball (K := K) 1 (add (vert i) (smul (1/1) (C5 (vert i))))
  | .v0 => by
    have e : add (vert .v0) (smul (1/1) (C5 (vert .v0))) = ((add (smul (1/2) (vert .v6)) (smul (1/2) (vert .v12))) : Form K) := by
      ext <;> simp only [add, smul, C5, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v6) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v12) (by grind) (by grind)))) (by grind)
  | .v1 => by
    have e : add (vert .v1) (smul (1/1) (C5 (vert .v1))) = ((smul (1) (vert .v1)) : Form K) := by
      ext <;> simp only [add, smul, C5, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v1) (by grind) (by grind))) (by grind)
  | .v2 => by
    have e : add (vert .v2) (smul (1/1) (C5 (vert .v2))) = ((smul (1) (vert .v2)) : Form K) := by
      ext <;> simp only [add, smul, C5, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v2) (by grind) (by grind))) (by grind)
  | .v3 => by
    have e : add (vert .v3) (smul (1/1) (C5 (vert .v3))) = ((add (smul (1/2) (vert .v3)) (smul (-(1/2)) (vert .v10))) : Form K) := by
      ext <;> simp only [add, smul, C5, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v3) (by grind) (by grind)) (Ball.smul (-(1/2)) (1/2) 1 _ (Ball.vert .v10) (by grind) (by grind)))) (by grind)
  | .v4 => by
    have e : add (vert .v4) (smul (1/1) (C5 (vert .v4))) = ((smul (1) (vert .v6)) : Form K) := by
      ext <;> simp only [add, smul, C5, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v6) (by grind) (by grind))) (by grind)
  | .v5 => by
    have e : add (vert .v5) (smul (1/1) (C5 (vert .v5))) = ((smul (-(1)) (vert .v2)) : Form K) := by
      ext <;> simp only [add, smul, C5, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (-(1)) (1) 1 _ (Ball.vert .v2) (by grind) (by grind))) (by grind)
  | .v6 => by
    have e : add (vert .v6) (smul (1/1) (C5 (vert .v6))) = ((smul (1) (vert .v6)) : Form K) := by
      ext <;> simp only [add, smul, C5, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v6) (by grind) (by grind))) (by grind)
  | .v7 => by
    have e : add (vert .v7) (smul (1/1) (C5 (vert .v7))) = ((add (smul (1/4) (vert .v2)) (add (smul (1/4) (vert .v6)) (add (smul (1/4) (vert .v7)) (smul (-(1/4)) (vert .v13))))) : Form K) := by
      ext <;> simp only [add, smul, C5, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/4) (1/4) 1 _ (Ball.vert .v2) (by grind) (by grind)) (Ball.add _ _ _ _ (Ball.smul (1/4) (1/4) 1 _ (Ball.vert .v6) (by grind) (by grind)) (Ball.add _ _ _ _ (Ball.smul (1/4) (1/4) 1 _ (Ball.vert .v7) (by grind) (by grind)) (Ball.smul (-(1/4)) (1/4) 1 _ (Ball.vert .v13) (by grind) (by grind)))))) (by grind)
  | .v8 => by
    have e : add (vert .v8) (smul (1/1) (C5 (vert .v8))) = ((add (smul (1/2) (vert .v6)) (smul (-(1/2)) (vert .v12))) : Form K) := by
      ext <;> simp only [add, smul, C5, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v6) (by grind) (by grind)) (Ball.smul (-(1/2)) (1/2) 1 _ (Ball.vert .v12) (by grind) (by grind)))) (by grind)
  | .v9 => by
    have e : add (vert .v9) (smul (1/1) (C5 (vert .v9))) = ((add (smul (-(1/2)) (vert .v3)) (smul (1/2) (vert .v10))) : Form K) := by
      ext <;> simp only [add, smul, C5, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (-(1/2)) (1/2) 1 _ (Ball.vert .v3) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v10) (by grind) (by grind)))) (by grind)
  | .v10 => by
    have e : add (vert .v10) (smul (1/1) (C5 (vert .v10))) = ((add (smul (-(1/2)) (vert .v3)) (smul (1/2) (vert .v10))) : Form K) := by
      ext <;> simp only [add, smul, C5, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (-(1/2)) (1/2) 1 _ (Ball.vert .v3) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v10) (by grind) (by grind)))) (by grind)
  | .v11 => by
    have e : add (vert .v11) (smul (1/1) (C5 (vert .v11))) = ((add (smul (-(1/4)) (vert .v3)) (add (smul (1/4) (vert .v10)) (smul (1/2) (vert .v15)))) : Form K) := by
      ext <;> simp only [add, smul, C5, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (-(1/4)) (1/4) 1 _ (Ball.vert .v3) (by grind) (by grind)) (Ball.add _ _ _ _ (Ball.smul (1/4) (1/4) 1 _ (Ball.vert .v10) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v15) (by grind) (by grind))))) (by grind)
  | .v12 => by
    have e : add (vert .v12) (smul (1/1) (C5 (vert .v12))) = ((smul (1) (vert .v12)) : Form K) := by
      ext <;> simp only [add, smul, C5, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v12) (by grind) (by grind))) (by grind)
  | .v13 => by
    have e : add (vert .v13) (smul (1/1) (C5 (vert .v13))) = ((add (smul (-(1/4)) (vert .v3)) (add (smul (1/4) (vert .v10)) (smul (1/2) (vert .v12)))) : Form K) := by
      ext <;> simp only [add, smul, C5, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (-(1/4)) (1/4) 1 _ (Ball.vert .v3) (by grind) (by grind)) (Ball.add _ _ _ _ (Ball.smul (1/4) (1/4) 1 _ (Ball.vert .v10) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v12) (by grind) (by grind))))) (by grind)
  | .v14 => by
    have e : add (vert .v14) (smul (1/1) (C5 (vert .v14))) = ((add (smul (1/2) (vert .v3)) (smul (-(1/2)) (vert .v10))) : Form K) := by
      ext <;> simp only [add, smul, C5, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v3) (by grind) (by grind)) (Ball.smul (-(1/2)) (1/2) 1 _ (Ball.vert .v10) (by grind) (by grind)))) (by grind)
  | .v15 => by
    have e : add (vert .v15) (smul (1/1) (C5 (vert .v15))) = ((smul (1) (vert .v15)) : Form K) := by
      ext <;> simp only [add, smul, C5, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v15) (by grind) (by grind))) (by grind)
  | .v16 => by
    have e : add (vert .v16) (smul (1/1) (C5 (vert .v16))) = ((add (smul (1/2) (vert .v2)) (add (smul (-(1/4)) (vert .v11)) (smul (1/4) (vert .v16)))) : Form K) := by
      ext <;> simp only [add, smul, C5, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v2) (by grind) (by grind)) (Ball.add _ _ _ _ (Ball.smul (-(1/4)) (1/4) 1 _ (Ball.vert .v11) (by grind) (by grind)) (Ball.smul (1/4) (1/4) 1 _ (Ball.vert .v16) (by grind) (by grind))))) (by grind)

theorem C5_step {c : K} {x : Form K} (h : Ball c x) : Ball c (add x (smul (1/1) (C5 x))) :=
  lift C5 (1/1) (by intro x y; ext <;> simp only [add, C5, C] <;> grind)
    (by intro s x; ext <;> simp only [smul, C5, C] <;> grind) C5_vert h

theorem C6_vert : ∀ i, Ball (K := K) 1 (add (vert i) (smul (1/2) (C6 (vert i))))
  | .v0 => by
    have e : add (vert .v0) (smul (1/2) (C6 (vert .v0))) = ((add (smul (1/2) (vert .v6)) (smul (1/2) (vert .v12))) : Form K) := by
      ext <;> simp only [add, smul, C6, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v6) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v12) (by grind) (by grind)))) (by grind)
  | .v1 => by
    have e : add (vert .v1) (smul (1/2) (C6 (vert .v1))) = ((smul (1/2) (vert .v1)) : Form K) := by
      ext <;> simp only [add, smul, C6, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v1) (by grind) (by grind))) (by grind)
  | .v2 => by
    have e : add (vert .v2) (smul (1/2) (C6 (vert .v2))) = ((add (smul (1/2) (vert .v2)) (smul (1/2) (vert .v6))) : Form K) := by
      ext <;> simp only [add, smul, C6, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v2) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v6) (by grind) (by grind)))) (by grind)
  | .v3 => by
    have e : add (vert .v3) (smul (1/2) (C6 (vert .v3))) = ((smul (1) (vert .v7)) : Form K) := by
      ext <;> simp only [add, smul, C6, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v7) (by grind) (by grind))) (by grind)
  | .v4 => by
    have e : add (vert .v4) (smul (1/2) (C6 (vert .v4))) = ((add (smul (1/2) (vert .v2)) (smul (1/2) (vert .v6))) : Form K) := by
      ext <;> simp only [add, smul, C6, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v2) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v6) (by grind) (by grind)))) (by grind)
  | .v5 => by
    have e : add (vert .v5) (smul (1/2) (C6 (vert .v5))) = ((smul (-(1)) (vert .v2)) : Form K) := by
      ext <;> simp only [add, smul, C6, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (-(1)) (1) 1 _ (Ball.vert .v2) (by grind) (by grind))) (by grind)
  | .v6 => by
    have e : add (vert .v6) (smul (1/2) (C6 (vert .v6))) = ((smul (1) (vert .v6)) : Form K) := by
      ext <;> simp only [add, smul, C6, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v6) (by grind) (by grind))) (by grind)
  | .v7 => by
    have e : add (vert .v7) (smul (1/2) (C6 (vert .v7))) = ((add (smul (1/2) (vert .v6)) (smul (1/2) (vert .v7))) : Form K) := by
      ext <;> simp only [add, smul, C6, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v6) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v7) (by grind) (by grind)))) (by grind)
  | .v8 => by
    have e : add (vert .v8) (smul (1/2) (C6 (vert .v8))) = ((add (smul (1/2) (vert .v7)) (smul (-(1/2)) (vert .v13))) : Form K) := by
      ext <;> simp only [add, smul, C6, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v7) (by grind) (by grind)) (Ball.smul (-(1/2)) (1/2) 1 _ (Ball.vert .v13) (by grind) (by grind)))) (by grind)
  | .v9 => by
    have e : add (vert .v9) (smul (1/2) (C6 (vert .v9))) = ((smul (1) (vert .v11)) : Form K) := by
      ext <;> simp only [add, smul, C6, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v11) (by grind) (by grind))) (by grind)
  | .v10 => by
    have e : add (vert .v10) (smul (1/2) (C6 (vert .v10))) = ((smul (1) (vert .v13)) : Form K) := by
      ext <;> simp only [add, smul, C6, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v13) (by grind) (by grind))) (by grind)
  | .v11 => by
    have e : add (vert .v11) (smul (1/2) (C6 (vert .v11))) = ((add (smul (1/2) (vert .v11)) (smul (1/2) (vert .v12))) : Form K) := by
      ext <;> simp only [add, smul, C6, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v11) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v12) (by grind) (by grind)))) (by grind)
  | .v12 => by
    have e : add (vert .v12) (smul (1/2) (C6 (vert .v12))) = ((smul (1) (vert .v12)) : Form K) := by
      ext <;> simp only [add, smul, C6, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v12) (by grind) (by grind))) (by grind)
  | .v13 => by
    have e : add (vert .v13) (smul (1/2) (C6 (vert .v13))) = ((add (smul (1/2) (vert .v12)) (smul (1/2) (vert .v13))) : Form K) := by
      ext <;> simp only [add, smul, C6, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v12) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v13) (by grind) (by grind)))) (by grind)
  | .v14 => by
    have e : add (vert .v14) (smul (1/2) (C6 (vert .v14))) = ((smul (1) (vert .v16)) : Form K) := by
      ext <;> simp only [add, smul, C6, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.smul (1) (1) 1 _ (Ball.vert .v16) (by grind) (by grind))) (by grind)
  | .v15 => by
    have e : add (vert .v15) (smul (1/2) (C6 (vert .v15))) = ((add (smul (1/2) (vert .v12)) (smul (1/2) (vert .v15))) : Form K) := by
      ext <;> simp only [add, smul, C6, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v12) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v15) (by grind) (by grind)))) (by grind)
  | .v16 => by
    have e : add (vert .v16) (smul (1/2) (C6 (vert .v16))) = ((add (smul (1/4) (vert .v2)) (add (smul (1/4) (vert .v6)) (smul (1/2) (vert .v7)))) : Form K) := by
      ext <;> simp only [add, smul, C6, C, vert] <;> grind
    rw [e]; exact Ball.mono _ _ _ ((Ball.add _ _ _ _ (Ball.smul (1/4) (1/4) 1 _ (Ball.vert .v2) (by grind) (by grind)) (Ball.add _ _ _ _ (Ball.smul (1/4) (1/4) 1 _ (Ball.vert .v6) (by grind) (by grind)) (Ball.smul (1/2) (1/2) 1 _ (Ball.vert .v7) (by grind) (by grind))))) (by grind)

theorem C6_step {c : K} {x : Form K} (h : Ball c x) : Ball c (add x (smul (1/2) (C6 x))) :=
  lift C6 (1/2) (by intro x y; ext <;> simp only [add, C6, C] <;> grind)
    (by intro s x; ext <;> simp only [smul, C6, C] <;> grind) C6_vert h

theorem Ball.scale {c : K} {x : Form K} (h : Ball c x) (t : K) (ht : 0 ≤ t) : Ball (t * c) (Form.smul t x) :=
  Ball.smul t t c x h (by grind) (by grind)

/-- Sanity check 1: the ball is bounded, so `Ball` is not trivially true. -/
theorem Ball.bound {c : K} {x : Form K} (h : Ball c x) :
    (-c ≤ x.si ∧ x.si ≤ c) ∧ (-c ≤ x.sv ∧ x.sv ≤ c) ∧ (-c ≤ x.iv ∧ x.iv ≤ c) ∧ (-c ≤ x.rv ∧ x.rv ≤ c) ∧
      (-c ≤ x.ir ∧ x.ir ≤ c) ∧ (-c ≤ x.sr ∧ x.sr ≤ c) := by
  induction h with
  | vert i => cases i <;> simp only [RossMacdonald.vert] <;> grind
  | smul t a c x hx h1 h2 ih =>
    have hc := hx.nonneg
    have key : ∀ y : K, -c ≤ y → y ≤ c → -(a * c) ≤ t * y ∧ t * y ≤ a * c := by
      intro y hy1 hy2
      have m : ∀ u v : K, 0 ≤ u → 0 ≤ v → 0 ≤ u * v := fun u v hu hv => OrderedRing.mul_nonneg hu hv
      have a1 := m (a - t) (c + y) (by grind) (by grind)
      have a2 := m (a + t) (c - y) (by grind) (by grind)
      have a3 := m (a - t) (c - y) (by grind) (by grind)
      have a4 := m (a + t) (c + y) (by grind) (by grind)
      constructor <;> grind
    simp only [Form.smul]
    obtain ⟨⟨b1, b2⟩, ⟨b3, b4⟩, ⟨b5, b6⟩, ⟨b7, b8⟩, ⟨b9, b10⟩, ⟨b11, b12⟩⟩ := ih
    exact ⟨key _ b1 b2, key _ b3 b4, key _ b5 b6, key _ b7 b8, key _ b9 b10, key _ b11 b12⟩
  | add a b x y _ _ iha ihb =>
    obtain ⟨⟨a1, a2⟩, ⟨a3, a4⟩, ⟨a5, a6⟩, ⟨a7, a8⟩, ⟨a9, a10⟩, ⟨a11, a12⟩⟩ := iha
    obtain ⟨⟨b1, b2⟩, ⟨b3, b4⟩, ⟨b5, b6⟩, ⟨b7, b8⟩, ⟨b9, b10⟩, ⟨b11, b12⟩⟩ := ihb
    simp only [Form.add]
    refine ⟨⟨?_, ?_⟩, ⟨?_, ?_⟩, ⟨?_, ?_⟩, ⟨?_, ?_⟩, ⟨?_, ?_⟩, ⟨?_, ?_⟩⟩ <;> grind
  | mono a b x _ h ih => grind

/-- Sanity check 2: every 2-form has finite norm. -/
theorem Ball.exists (x : Form K) : ∃ c : K, Ball c x := by
  have ab : ∀ t : K, ∃ a : K, -a ≤ t ∧ t ≤ a := fun t => by
    by_cases h : 0 ≤ t
    · exact ⟨t, by grind, by grind⟩
    · exact ⟨-t, by grind, by grind⟩
  have sm : ∀ (t c : K) (y : Form K), Ball c y → ∃ d, Ball d (Form.smul t y) := fun t c y hy => by
    obtain ⟨a, h1, h2⟩ := ab t; exact ⟨_, Ball.smul t a c y hy h1 h2⟩
  have su : ∀ y z : Form K, (∃ c, Ball c y) → (∃ c, Ball c z) → ∃ c, Ball c (Form.add y z) :=
    fun y z ⟨a, ha⟩ ⟨b, hb⟩ => ⟨_, Ball.add a b y z ha hb⟩
  have v : ∀ (t : K) (i : Idx), ∃ d, Ball d (Form.smul t (RossMacdonald.vert i)) := fun t i => sm t 1 _ (Ball.vert i)
  have e : x = Form.add (Form.smul ((x.si - x.sv + (x.iv - x.ir)) / 2) (RossMacdonald.vert .v3))
      (Form.add (Form.smul ((x.iv - x.ir - (x.si - x.sv)) / 2) (RossMacdonald.vert .v10))
      (Form.add (Form.smul x.sv (RossMacdonald.vert .v2)) (Form.add (Form.smul x.ir (RossMacdonald.vert .v9))
      (Form.add (Form.smul x.rv (RossMacdonald.vert .v0)) (Form.smul x.sr (RossMacdonald.vert .v1)))))) := by
    ext <;> simp only [Form.add, Form.smul, RossMacdonald.vert] <;> grind
  rw [e]
  exact su _ _ (v _ _) (su _ _ (v _ _) (su _ _ (v _ _) (su _ _ (v _ _) (su _ _ (v _ _) (v _ _)))))

/-- The cone δ + 2 r₁ ≤ m + r₂ is generated by the six directions C1, ..., C6. -/
theorem cone (m δ r₁ r₂ : K) (hm : 0 ≤ m) (hδ : 0 ≤ δ) (h1 : 0 ≤ r₁) (h2 : 0 ≤ r₂) (hc : δ + 2 * r₁ ≤ m + r₂) :
    ∃ t1 t2 t3 t4 t5 t6 : K, 0 ≤ t1 ∧ 0 ≤ t2 ∧ 0 ≤ t3 ∧ 0 ≤ t4 ∧ 0 ≤ t5 ∧ 0 ≤ t6 ∧
      m = t1 + t3 + 2 * t4 ∧ δ = t3 + t5 ∧ r₁ = t4 + t6 ∧ r₂ = t2 + t5 + 2 * t6 := by
  by_cases h : δ ≤ m
  · by_cases h' : 2 * r₁ ≤ m - δ
    · exact ⟨m - δ - 2 * r₁, r₂, δ, r₁, 0, 0, by grind, by grind, by grind, by grind, by grind, by grind,
        by grind, by grind, by grind, by grind⟩
    · exact ⟨0, r₂ - 2 * (r₁ - (m - δ) / 2), δ, (m - δ) / 2, 0, r₁ - (m - δ) / 2, by grind, by grind, by grind,
        by grind, by grind, by grind, by grind, by grind, by grind, by grind⟩
  · exact ⟨0, r₂ - (δ - m) - 2 * r₁, m, 0, δ - m, r₁, by grind, by grind, by grind, by grind, by grind, by grind,
      by grind, by grind, by grind, by grind⟩

/-- Contraction of the 17-vertex norm: for every small step s, `x + s calB x` has norm at most (1 - s ε) times that of x. -/
theorem one_step (q p h g μ δ r₁ r₂ ε : K) (hq : 0 ≤ q) (hp : 0 ≤ p) (hh : 0 ≤ h) (hg : 0 ≤ g)
    (hδ : 0 ≤ δ) (h1 : 0 ≤ r₁) (h2 : 0 ≤ r₂) (hε : 0 ≤ ε) (hm : ε ≤ μ) (hc : δ + 2 * r₁ ≤ (μ - ε) + r₂) :
    ∃ s₀ : K, 0 < s₀ ∧ ∀ s, 0 ≤ s → s ≤ s₀ → ∀ (c : K) (x : Form K), Ball c x →
      Ball ((1 - s * ε) * c) (add x (smul s (calB q p h g μ δ r₁ r₂ x))) := by
  obtain ⟨t1, t2, t3, t4, t5, t6, p1, p2, p3, p4, p5, p6, e1, e2, e3, e4⟩ :=
    cone (μ - ε) δ r₁ r₂ (by grind) hδ h1 h2 hc
  let N := 1 + ε + q + p + h + g + t1 + t2 + 2 * t3 + 3 * t4 + t5 + 2 * t6
  have hN : 0 < N := by grind
  have hN' : N ≠ 0 := by grind
  refine ⟨1 / N, ?_, ?_⟩
  · have := (Field.IsOrdered.inv_pos_iff (a := N)).2 hN
    grind
  intro s hs hs' c x hx
  have hsN : s * N ≤ 1 := by
    have h3 := OrderedRing.mul_le_mul_of_nonneg_right hs' (show 0 ≤ N by grind)
    have h4 : 1 / N * N = 1 := by grind
    grind
  have nn : ∀ t : K, 0 ≤ t → 0 ≤ s * t := fun t ht => OrderedRing.mul_nonneg hs ht
  have r0 : 0 ≤ 1 - s * (N - 1) := by grind
  have b := Ball.add _ _ _ _ (hx.scale (1 - s * (N - 1)) r0)
    (Ball.add _ _ _ _ ((Q_step hx).scale (s * q) (nn q hq))
    (Ball.add _ _ _ _ ((P_step hx).scale (s * p) (nn p hp))
    (Ball.add _ _ _ _ ((H_step hx).scale (s * h) (nn h hh))
    (Ball.add _ _ _ _ ((G_step hx).scale (s * g) (nn g hg))
    (Ball.add _ _ _ _ ((C1_step hx).scale (s * t1) (nn _ p1))
    (Ball.add _ _ _ _ ((C2_step hx).scale (s * t2) (nn _ p2))
    (Ball.add _ _ _ _ ((C3_step hx).scale (s * (2 * t3)) (nn _ (by grind)))
    (Ball.add _ _ _ _ ((C4_step hx).scale (s * (3 * t4)) (nn _ (by grind)))
    (Ball.add _ _ _ _ ((C5_step hx).scale (s * t5) (nn _ p5))
      ((C6_step hx).scale (s * (2 * t6)) (nn _ (by grind))))))))))))
  have hμ : μ = ε + t1 + t3 + 2 * t4 := by grind
  subst e2 e3 e4 hμ
  refine Ball.mono _ _ _ (cast (congrArg _ ?_) b) ?_
  · ext <;> simp only [add, smul, calB, Q, P, H, G, C, C1, C2, C3, C4, C5, C6, N] <;> grind
  · simp only [N]; grind

/-- States (S, I, R, V) of the limiting system, and tangent vectors. -/
@[ext] structure Vec (K : Type) where
  S : K
  I : K
  R : K
  V : K

/-- Vector field of the limiting system; a = β_v M, β = β_h, m = μ_v. -/
def field (L a β m μ δ r₁ r₂ : K) (z : Vec K) : Vec K :=
  ⟨L - a * z.V * z.S - μ * z.S + r₂ * z.R, a * z.V * z.S - (μ + δ + r₁) * z.I,
   r₁ * z.I - (μ + r₂) * z.R, β * z.I * (1 - z.V) - m * z.V⟩

/-- Its derivative at z applied to u. -/
def jac (a β m μ δ r₁ r₂ : K) (z u : Vec K) : Vec K :=
  ⟨-(a * z.V + μ) * u.S + r₂ * u.R - a * z.S * u.V, a * z.V * u.S - (μ + δ + r₁) * u.I + a * z.S * u.V,
   r₁ * u.I - (μ + r₂) * u.R, β * (1 - z.V) * u.I - (β * z.I + m) * u.V⟩

/-- `jac` is the linear part of `field`: the remainder is t² times a term independent of t. -/
theorem field_expansion (L a β m μ δ r₁ r₂ t : K) (z u : Vec K) :
    field L a β m μ δ r₁ r₂ ⟨z.S + t * u.S, z.I + t * u.I, z.R + t * u.R, z.V + t * u.V⟩ =
      (let f := field L a β m μ δ r₁ r₂ z
       let j := jac a β m μ δ r₁ r₂ z u
       ⟨f.S + t * j.S - t ^ 2 * (a * u.V * u.S), f.I + t * j.I + t ^ 2 * (a * u.V * u.S), f.R + t * j.R,
        f.V + t * j.V - t ^ 2 * (β * u.I * u.V)⟩) := by
  ext <;> simp only [field, jac] <;> grind

/-- u ∧ w, with the components divided by I, V, V, V, I, I. -/
def wedge (z u w : Vec K) : Form K :=
  ⟨(u.S * w.I - u.I * w.S) / z.I, (u.S * w.V - u.V * w.S) / z.V, (u.I * w.V - u.V * w.I) / z.V,
   (u.R * w.V - u.V * w.R) / z.V, (u.I * w.R - u.R * w.I) / z.I, (u.S * w.R - u.R * w.S) / z.I⟩

/-- Time derivative of `wedge z u w` by the product and quotient rules, when z' = f, u' = u₁, w' = w₁. -/
def wedgeDeriv (z u w f u₁ w₁ : Vec K) : Form K :=
  let A := wedge z u₁ w
  let B := wedge z u w₁
  let W := wedge z u w
  ⟨A.si + B.si - f.I / z.I * W.si, A.sv + B.sv - f.V / z.V * W.sv, A.iv + B.iv - f.V / z.V * W.iv,
   A.rv + B.rv - f.V / z.V * W.rv, A.ir + B.ir - f.I / z.I * W.ir, A.sr + B.sr - f.I / z.I * W.sr⟩

/-- Step 2 of the note: the compound equation splits into five fixed matrices. -/
theorem compound_split (L a β m μ δ r₁ r₂ : K) (z u w : Vec K) (hI : z.I ≠ 0) (hV : z.V ≠ 0) :
    wedgeDeriv z u w (field L a β m μ δ r₁ r₂ z) (jac a β m μ δ r₁ r₂ z u) (jac a β m μ δ r₁ r₂ z w) =
      calB (a * z.V) (β * z.I) (β * z.I * (1 - z.V) / z.V) (a * z.V * z.S / z.I) μ δ r₁ r₂ (wedge z u w) := by
  ext <;> simp only [wedgeDeriv, wedge, field, jac, calB, add, smul, Q, P, H, G, C] <;> grind

/-- Steps 2 and 3 combined, at any state with S, I > 0 and 0 < V < 1, for all transmission and vector rates. -/
theorem contraction (L a β m μ δ r₁ r₂ ε : K) (ha : 0 < a) (hβ : 0 < β)
    (hδ : 0 ≤ δ) (h1 : 0 ≤ r₁) (h2 : 0 ≤ r₂) (hε : 0 ≤ ε) (hm : ε ≤ μ) (hc : δ + 2 * r₁ ≤ (μ - ε) + r₂)
    (z : Vec K) (hS : 0 < z.S) (hI : 0 < z.I) (hV : 0 < z.V) (hV1 : z.V < 1) :
    ∃ s₀ : K, 0 < s₀ ∧ ∀ s, 0 ≤ s → s ≤ s₀ → ∀ (u w : Vec K) (c : K), Ball c (wedge z u w) →
      Ball ((1 - s * ε) * c) (add (wedge z u w) (smul s
        (wedgeDeriv z u w (field L a β m μ δ r₁ r₂ z) (jac a β m μ δ r₁ r₂ z u) (jac a β m μ δ r₁ r₂ z w)))) := by
  have pI := (Field.IsOrdered.inv_pos_iff (a := z.I)).2 hI
  have pV := (Field.IsOrdered.inv_pos_iff (a := z.V)).2 hV
  have mp : ∀ x y : K, 0 < x → 0 < y → 0 < x * y := fun x y hx hy => OrderedRing.mul_pos hx hy
  have k1 := mp _ _ ha hV
  have k2 := mp _ _ hβ hI
  have k3 := mp _ _ (mp _ _ k2 (show 0 < 1 - z.V by grind)) pV
  have k4 := mp _ _ (mp _ _ k1 hS) pI
  obtain ⟨s₀, hs₀, H'⟩ := one_step (a * z.V) (β * z.I) (β * z.I * (1 - z.V) / z.V) (a * z.V * z.S / z.I) μ δ r₁ r₂ ε
    (by grind) (by grind) (by grind) (by grind) hδ h1 h2 hε hm hc
  refine ⟨s₀, hs₀, fun s hs hs' u w c hb => ?_⟩
  rw [compound_split L a β m μ δ r₁ r₂ z u w (by grind) (by grind)]
  exact H' s hs hs' c _ hb

/-- Under the strict condition of the note a positive ε is available. -/
theorem epsilon_pos (μ δ r₁ r₂ : K) (hμ : 0 < μ) (hc : δ + 2 * r₁ < μ + r₂) :
    ∃ ε : K, 0 < ε ∧ ε ≤ μ ∧ δ + 2 * r₁ ≤ (μ - ε) + r₂ := by
  by_cases h : μ ≤ μ + r₂ - δ - 2 * r₁
  · exact ⟨μ, hμ, by grind, by grind⟩
  · exact ⟨μ + r₂ - δ - 2 * r₁, by grind, by grind, by grind⟩

/-- The hypotheses are consistent: an instance over the rationals with δ > 0 and very fast vectors. -/
example := contraction (K := Rat) 1 2 9000 5000 1 (1/2) 1 4 1 (by grind) (by grind) (by grind) (by grind) (by grind)
  (by grind) (by grind) (by grind) ⟨1, 1/10, 1/10, 1/20⟩ (by grind) (by grind) (by grind) (by grind)

end RossMacdonald

#print axioms RossMacdonald.field_expansion
#print axioms RossMacdonald.compound_split
#print axioms RossMacdonald.one_step
#print axioms RossMacdonald.contraction
#print axioms RossMacdonald.epsilon_pos
#print axioms RossMacdonald.Ball.bound
#print axioms RossMacdonald.Ball.exists
```
