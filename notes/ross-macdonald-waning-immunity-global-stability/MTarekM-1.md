# Local asymptotic stability of E* for every r₂ > 0 (and every δ ≥ 0)

**Problem:** `ross-macdonald-waning-immunity-global-stability`.
**Claim (sub-target named in the problem file):** for all positive parameters, with r₂ > 0 and δ ≥ 0, whenever
the endemic equilibrium E* exists (R₀ > 1), every eigenvalue of the Jacobian at E* has negative real part. So E*
is locally asymptotically stable. The source (Djaoue et al. 2026, Thm 8) proves this only for r₂ = 0.

This is a partial result. It does not settle global stability.

## Proof

**1. Parametrize by the equilibrium.** Let (S, I, R, S_v, I_v) be any positive equilibrium. The equilibrium
equations give

- β_v = (μ_h + δ + r₁) I / (I_v S)
- R = r₁ I / (r₂ + μ_h)
- β_h = μ_v I_v / (S_v I)
- Λ_v = μ_v (S_v + I_v)
- Λ_h = (μ_h + δ + r₁) I + μ_h S − r₂ R = I (μ_h + δ + r₁ μ_h/(r₂ + μ_h)) + μ_h S > 0.

Conversely, any S, I, S_v, I_v, μ_h, μ_v, r₁, r₂ > 0 and δ ≥ 0 define, through these formulas, positive parameters
with that point as an endemic equilibrium. So it suffices to prove the claim for every point in this parametrization.

**2. Characteristic polynomial.** With J the 5×5 Jacobian at E*,
det(λ − J) = (λ + μ_v) · q(λ) / (S S_v), where q(λ) = a₀λ⁴ + a₁λ³ + a₂λ² + a₃λ + a₄. Each aₖ is a polynomial in
(S, I, I_v, S_v, μ_h, μ_v, r₁, r₂, δ) with **only positive coefficients** (1, 9, 27, 43 and 28 monomials), and
a₀ = S S_v. So every aₖ > 0.

**3. Liénard–Chipart / Routh–Hurwitz.** A real quartic with all aₖ > 0 has all roots in Re λ < 0 if and only if
H := a₁a₂a₃ − a₀a₃² − a₁²a₄ > 0. Expanding H gives **1053 monomials, all with positive coefficients** (414 when δ = 0).
Every variable except δ is positive, and the δ-free monomials alone are positive, so H > 0. Together with the root
−μ_v, every eigenvalue has negative real part. ∎

## Reproduce (sympy, under a minute)

```python
import sympy as sp
S,I,Iv,Sv,mu,mv,r1,r2,d=sp.symbols('S I Iv Sv mu mv r1 r2 delta',positive=True); lam=sp.Symbol('lam')
bv=(mu+d+r1)*I/(Iv*S); bh=mv*Iv/(Sv*I)
J=sp.Matrix([[-bv*Iv-mu,0,r2,0,-bv*S],[bv*Iv,-(mu+d+r1),0,0,bv*S],[0,r1,-(r2+mu),0,0],
             [0,-bh*Sv,0,-bh*I-mv,0],[0,bh*Sv,0,bh*I,-mv]])
p=sp.factor(J.charpoly(lam).as_expr())
q=sp.Poly(sp.expand(sp.numer(sp.together(sp.cancel(p/(lam+mv))))),lam)
a=[q.coeff_monomial(lam**k) for k in (4,3,2,1,0)]
H=sp.expand(a[1]*a[2]*a[3]-a[0]*a[3]**2-a[1]**2*a[4])
print(all(c>0 for c in sp.Poly(H,S,I,Iv,Sv,mu,mv,r1,r2,d).coeffs()))   # True
```

Numerical sanity check: over 200,000 random log-uniform parameter sets with R₀ > 1 (δ = 0 in 30% of them), the
largest real part of the eigenvalues at E*, relative to the spectral radius, was −8·10⁻¹¹ < 0.

## Remarks toward the full problem
- For δ = 0, the host and vector totals tend to Λ_h/μ_h and Λ_v/μ_v. The limiting system is 3-dimensional in
  (I_h, R_h, I_v), so the Li–Muldowney compound-matrix method or a Volterra-type Lyapunov function are the natural
  routes to global stability.
- Because local stability holds everywhere, a counterexample to the conjecture would need a periodic orbit that
  coexists with a stable E* (a subcritical-type scenario). This agrees with the curator's numerical scan.
