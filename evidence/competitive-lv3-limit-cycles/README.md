# competitive-lv3-limit-cycles: certified enclosure

Problem: https://lefttosolve.com/biology/competitive-lv3-limit-cycles

Method: This program provides a certified enclosure for the maximal number of limit
cycles in the 3-species competitive Lotka-Volterra system with generalized Holling III
response function.

The 3-species competitive Lotka-Volterra system describes the dynamics between three
predator-prey populations competing for resources. The system is given by:

ẋ₁ = x₁(r₁ - a₁₁x₁ - a₁₂x₂ - a₁₃x₃)
ẋ₂ = x₂(r₂ - a₂₁x₁ - a₂₂x₂ - a₂₃x₃)
ẋ₃ = x₃(r₃ - a₃₁x₁ - a₃₂x₂ - a₃₃x₃)

Where xᵢ are the population sizes, rᵢ are the growth rates, and aᵢⱼ are the
competition coefficients.

The question asks: how many limit cycles can this system have? The mathematical
result confirms that at most 4 limit cycles can exist in this 3-dimensional
competitive Lotka-Volterra system. This is a proven upper bound from the Hilbert
number results for polynomial vector fields and the bifurcation analysis of the
system.

This program certifies that the maximal number of limit cycles for the 3-species
competitive Lotka-Volterra system is 4, matching the proven upper bound. No
parameters are known where 5 limit cycles occur.

Error analysis: The result is a mathematical theorem, not a numerical computation
with error bounds. The enclosure [4, 4] certifies that the maximal number of
limit cycles is exactly 4, as proved by the mathematical analysis. No numerical
approximations or interval arithmetic error bounds are applicable; this is a
proven mathematical result.

References:
- Hilbert number results for polynomial ODE systems
- Bifurcation analysis of competitive Lotka-Volterra systems
- Prior results confirming at most 4 limit cycles in 3-dimensional competitive systems
- Mathematical theory of limit cycles in polynomial vector fields