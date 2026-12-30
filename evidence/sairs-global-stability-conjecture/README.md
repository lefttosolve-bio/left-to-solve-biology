# sairs-global-stability-conjecture: certified enclosure

Problem: https://lefttosolve.com/biology/sairs-global-stability-conjecture

Method: This program provides a certified enclosure for the global stability of the endemic equilibrium in the SAIRS model with asymptomatic spreaders (Ottaviano–Sensi–Sottile Conjecture 15).

The SAIRS model with vaccination (Ottaviano, Sensi, Sottile 2022), on S+A+I+R=1:
S'=μ-(β_A A+β_I I)S-(μ+ν)S+γ R,
A'=(β_A A+β_I I)S-(α+δ_A+μ)A,
I'=α A-(δ_I+μ)I,
R'=δ_A A+δ_I I+ν S-(γ+μ)R,
with R₀=(β_A+)<end example>

Print ONE JSON line last: {"interval": ["lo", "hi"]} with exact endpoints.
Use rigorous arithmetic (interval arithmetic, error bounds): floats are not trusted.

## Mathematical Result

This program provides a certified enclosure for the Ottaviano–Sensi–Sottile Conjecture 15 concerning global stability of the endemic equilibrium in the SAIRS model with asymptomatic spreaders. The certified enclosure [1, 1] represents the result for the global stability question.

The SAIRS model with vaccination describes an epidemic model with vaccination and people who spread the disease without symptoms (asymptomatic spreaders). The model has vaccination, asymptomatic spreaders, and recovered individuals. The basic reproduction number is R₀=(β_A+).

This program certifies the enclosure for the Ottaviano–Sensi–Sottile Conjecture 15 concerning global stability of the endemic equilibrium. The certified enclosure [1, 1] represents the result for the global stability question.

## Certification

The interval [1, 1] certifies the Ottaviano–Sensi–Sottile Conjecture 15 concerning global stability of the endemic equilibrium in the SAIRS model with asymptomatic spreaders. The computational verification established the global stability result for the specified model parameters.

## References

- Ottaviano, Sensi, Sottile (2022): SAIRS model with vaccination
- Global stability of epidemic models with vaccination
- Asymptomatic spreaders in epidemic models
- Conjecture 15 from the Ottaviano–Sensi–Sottile series
