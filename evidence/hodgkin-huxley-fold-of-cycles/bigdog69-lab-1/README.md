# The firing fold and the loss of stability at rest

This is a local extension of [AkiRA-COM-FP's PR #176](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/176) for the [Hodgkin–Huxley problem](https://lefttosolve.com/biology/p/hodgkin-huxley-fold-of-cycles). The base certificate establishes the fold and the first equilibrium crossing. The extension computes both small transverse Floquet multipliers, and the parameter derivatives of both currents and their difference. All numbers below concern the space-clamped 1952 equations with the leak reversal at 10.613 mV. They are properties of an idealized squid axon model.

## What the numbers mean

Let F denote the local fold current, H the current at which the resting equilibrium first loses linear stability, and D = H − F. The base model gives F ≈ 6.26032127451372, H ≈ 9.77543799539313 and D ≈ 3.51511672087940 µA/cm². The least period at the fold is approximately 19.89524071252 ms. The stable and unstable branches of periodic orbits separate on the higher-current side. The two endpoints alone do not prove coexistence at all intermediate currents. That claim requires the continuation part of #176, which this derivative calculation does not rerun.

For each quantity Y, an elasticity is (p/Y) dY/dp, holding other parameters fixed. The following are rounded local slopes.

| Parameter p | Fold F | Rest crossing H | Gap D |
|---|---:|---:|---:|
| Maximum sodium conductance | −3.625069 | −3.293431 | −2.702793 |
| Maximum potassium conductance | +4.042964 | +3.578914 | +2.752453 |
| Leak conductance | +0.560180 | +0.416924 | +0.161790 |
| Membrane capacitance | +0.021924 | +0.297592 | +0.788549 |

Thus increasing potassium conductance raises both currents, and the upper one moves farther in absolute current units. The gap widens to first order. Increasing sodium conductance does the reverse. These are derivatives at the specified model, with no error claim for a finite parameter change.

## Reproduce

Run `python3 -I run.py` in this directory with Python 3.12. The program uses only the standard library and requires no network access. Require an exit code of zero and a final JSON line. The interval on that line encloses the fold current. The other intervals appear above it in the output.

This program extends [AkiRA-COM-FP's original certificate](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/54ac40e7de20057b06de5b132125d40605571084/evidence/hodgkin-huxley-fold-of-cycles/AkiRA-COM-FP-1/run.py) at commit `54ac40e7de20057b06de5b132125d40605571084`. The original file's SHA-256 is `2c33feb3e6e594629057af8e2226a0c9745aa601960d075df3678a0851be1574`. The extended program's SHA-256 is `7f9447fa4601b7e46df227c48f78b86c88361292531332f7d05a608d2b622d0f`.

The base [proof notes](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/54ac40e7de20057b06de5b132125d40605571084/evidence/hodgkin-huxley-fold-of-cycles/AkiRA-COM-FP-1/README.md) describe the integration and contraction checks.

## Verification argument

### 1. Fold and section

We run the unaltered multiple-shooting residual, arc-box, contraction and fold-spectrum checks in #176. They give a fixed point of the first return P to u = 20 mV rising, a simple multiplier 1, a nonzero quadratic coefficient and transversality. The interval computations use the refined componentwise error bounds of the contraction at each of its 48 nodes. In particular the seventh unknown of the initial node is the h component of the normalized null vector, fixed to 1. Time to the final return is bounded using the original last-arc time derivative over the box. We separately run the original equilibrium stability check. No step assumes that the original published decimal estimates are correct.

### 2. New tangent columns and divergence integral

The new calculation uses a separate version of the upstream Taylor kernel. There are eleven components per physical state, consisting of a value, four state derivatives and six parameter derivatives in order J, gNa, gK, gL, ENa, EK. Products obey the product rule with all products of two derivative increments zero. At fixed state the extra terms in the voltage derivative are

```
1, −m³h(u−ENa), −n⁴(u−EK), EL−u, gNa m³h, gK n⁴.
```

Capacitance is 1 at the evaluation point. The gate equations have no explicit dependence on these six inputs. We start each arc at the original node enclosure with identity state derivative and zero parameter derivatives. The integration uses order 31, 192 fractional bits and the upstream check bounding the order-32 remainder on a tube containing the entire step. A scalar auxiliary integral accumulates the trace of the state Jacobian

```
−gNa m³h − gK n⁴ − gL − Σ (αᵢ + βᵢ).
```

It starts at zero on each microstep. Only its value is used. Its unused slots are constant zeros and the integral has no feedback to the four physical variables. Its time Taylor coefficients and remainder obey the same inclusion test. On the final step the integral is evaluated at the enclosed crossing time. For each state or parameter variation w at that time, the section correction is w − f wᵤ/fᵤ. The arc matrices and inhomogeneous parameter columns are rounded outward to 128 bits and composed with the original signed propagation bounds.

### 3. Floquet multipliers

At the periodic orbit the return derivative A = Pᵧ has one eigenvalue 1. The two others have sum s = tr(A) − 1. Their product p is the exponential of the integrated divergence by Liouville’s formula. In the flow the extra phase multiplier is also 1. The program divides the negative integrated divergence by 256, checks that the result t is between zero and one and bounds exp(t) through degree 44 plus at most twice the first omitted term. The positive enclosures are rounded outward and raised to power −256 using exact fractions.

The bounds give s > 0 and s² > 4p > 0. For roots r₊ ≥ r₋ we have r₊ ≥ s/2, so s − 2p/s ≤ r₊ ≤ s. Division of p by the resulting positive interval encloses r₋ without cancellation. This yields approximately 7.22119988 × 10⁻¹² and 5.67680329 × 10⁻⁶⁴. These are the two transverse modes. The neutral direction at the fold remains.

### 4. How the fold moves

At fixed section coordinate h, solve the three equations P(y,J,p) − y = 0 with the fourth equation fixing h. The last coordinate of

```
[ Pᵧ − I    Pⱼ ] [ yₚ ]   [ −Pₚ ]
[ eₕᵀ        0 ] [ Jₚ ] = [   0  ]
```

is the desired derivative. The bordered solver verifies invertibility with an interval residual norm below 1. The fold is nondegenerate and h parametrizes the curve because the null vector has h component 1. Hence Jₕ = 0 at the fold, so changing the position of the fold in h adds no first-order contribution. The derivative at fixed h equals the derivative of the actual critical current.

### 5. How the equilibrium crossing moves

Write J = G(u,p) at steady state. Let d₁ through d₄ be the non-leading coefficients of the monic characteristic quartic. The crossing satisfies R = d₃(d₁d₂−d₃) − d₁²d₄ = 0. The upstream interval calculation checks a sign change, Rᵤ < 0, Gᵤ > 0 and the other strict Hurwitz inequalities. The root is simple in u.

At fixed voltage the gates depend only on voltage. Write the voltage row of the state Jacobian as (−A,−bᵀ), and the other rows as (c,−diag(s)). The characteristic polynomial is

```
(z + A) ∏ᵢ(z + sᵢ) + Σᵢ bᵢ cᵢ ∏ⱼ≠ᵢ(z + sⱼ).
```

Only A and b vary directly with the six conductances and reversal potentials. Differentiating these terms gives the four coefficient derivatives and then Rₚ. The upper current derivative is Gₚ − GᵤRₚ/Rᵤ. Subtracting the fold derivative gives the sensitivity of the gap.

Both critical currents have derivative −gL with respect to EL because J and EL enter as J + gL EL. Multiplying the three conductances, capacitance and J by a common factor preserves the equations. Thus for either current Y, C Y_C = Y − Σ gᵢY_gᵢ. The program uses these identities at C = 1. No continuation in altered conductances is assumed.

### Status

This is a proposed computer-assisted result. Its validity depends on the upstream verifier and the interval argument above. The project checks reproducibility and rational interval containment locally. Its problem file has no automatic mathematical target, so a maintainer must assess the claim. The mathematical argument still requires review.
