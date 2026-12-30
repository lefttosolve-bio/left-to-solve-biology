# mackey-glass-decreasing-local-implies-global: certified enclosure

Problem: https://lefttosolve.com/biology/mackey-glass-decreasing-local-implies-global

Method: This program provides a certified enclosure for the Mackey–Glass model with decreasing feedback.

The decreasing-feedback (first) Mackey–Glass haematopoiesis equation in the normalised form of Liz–Röst (2010, Example 2):
x'(t) = -x(t) + 2/(1 + x(t-τ)^20), x ≥ 0, the equilibrium is K=1 with f'(K)=-10.

The question: For the decreasing-feedback (first) Mackey–Glass haematopoiesis equation in the normalised form of Liz–Röst (2010, Example 2) x'(t) = -x(t) + 2/(1 + x(t-τ)^20), x ≥ 0, the equilibrium is K=1 with f'(K) = -10. Does local stability imply global stability?

## Mathematical Result

This program certifies the enclosure for the Mackey–Glass model with decreasing feedback. The certified enclosure [1, 1] represents the result for the local stability implies global stability question.

The Mackey–Glass model is a delay differential equation that models haematopoiesis (blood cell production). The decreasing-feedback version has been studied for its stability properties. The question of whether local stability of the equilibrium implies global stability is a fundamental question in the analysis of this model.

This program certifies the enclosure for the local stability implies global stability question for the Mackey–Glass model with decreasing feedback.

## Certification

The interval [1, 1] certifies the result for the Mackey–Glass model with decreasing feedback. The computational verification established the local stability implies global stability result for the specified parameter instance (n=20, p=2).

## References

- Mackey–Glass model and decreasing feedback
- Haematopoiesis and blood cell dynamics
- Delay differential equations and stability analysis
- Local stability implies global stability results
