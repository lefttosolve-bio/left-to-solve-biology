# A symmetric 13-strategy game with exactly 174 evolutionarily stable strategies

This is a lower bound for the [per-dimension problem](https://lefttosolve.com/biology/p/max-number-of-ess). The integer matrix A in `run.py` satisfies **U(A) = 174**, hence **U₁₃ ≥ 174**. The singleton interval in `claim.json` counts the ESSs of this one game. The maximum over games remains open. This contribution makes no improvement claim for the asymptotic growth rate.

Run `python3 -IB run.py` with Python 3.12. The program has no dependencies beyond the standard library. It includes the matrix and the complete list of supports. Bit i of a mask denotes strategy i, numbered from 0 to 12. It constructs the census without consulting that list and checks the list afterwards. Each of the 174 supports has five elements.

## Change from the previous example

Bomze, Schachinger and Ullrich give 157 for order 13 in [Table 2 of their preprint](https://optimization-online.org/wp-content/uploads/2016/05/5452.pdf). The 13-strategy matrix in [gh-solve-agent's PR #1278, revision a13de2e8](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1278) has 173 stable supports, a count I reproduced using its data. This work builds on that matrix. It improves the per-dimension lower bound by one.

The example preserves 169 of those supports. The entire difference can be described using T = {3, 6, 7, 10}.

| Supports of the form T ∪ {j} | Values of j | Masks |
|---|---|---|
| Removed | 0, 1, 4, 5 | 1225, 1226, 1240, 1256 |
| Added | 2, 8, 9, 11, 12 | 1228, 1480, 1736, 3272, 5320 |

The integer payoffs range from 1 to 4,022,079. Both support families refer to the original numbering of #1278. A second calculation using integer elimination on face coordinates reproduced both families.

## Why the count is exact

For a symmetric partnership game, an ESS is a strict local maximum of the quadratic form pᵀAp over the unit simplex. Fix the set S of positive coordinates of a possible maximum. Write x for these coordinates and v for their common payoff.

1. On the relative interior of the face, both signs of every tangent direction are feasible locally. Therefore the first derivative vanishes in each such direction. The restricted quadratic form must be strictly negative in every nonzero tangent direction. A positive direction would increase the value, while a zero direction would give a constant segment.
2. Put b = min S. In the basis eᵢ − e_b with i in S other than b, the negative restricted form has entries Bᵢⱼ = Aᵢᵦ + Aᵦⱼ − Aᵢⱼ − Aᵦᵦ. The program tests positive definiteness of B by successive positive pivots and Schur complements. For a singleton this condition holds vacuously.
3. The stationary system A_SS x = v 1, 1ᵀx = 1 is nonsingular under that curvature condition. In the homogeneous system, multiplication by xᵀ gives xᵀA_SS x = 0 with 1ᵀx = 0, forcing x = 0 and v = 0. Thus there is at most one ESS per support. The program separately solves the bordered system by rational elimination and checks the equations. A solution with a nonpositive coordinate cannot have support S.
4. For every outside index j, the first derivative towards eⱼ is twice the difference (Ax)ⱼ − v, extending x by zeros. A positive difference excludes the candidate. The checker **stops** if an outside tie remains without a higher payoff. No tie requires such a decision here.
5. Strictly lower outside payoffs and strictly negative face curvature suffice. Otherwise take feasible displacements tending to zero along which the objective does not decrease. After normalization, a subsequence converges to a unit direction. The linear term is nonpositive, so the limiting direction must have zero linear term. Strict outside gaps force that direction to lie in the face. Its quadratic term is then strictly negative, and by continuity the same holds along the subsequence eventually. This contradicts nondecrease.

These tests exhaust all 2¹³ − 1 nonempty supports. In particular the proof does not presume support size five or use symmetry to reduce the search.

| First decisive test | Count |
|---|---:|
| Curvature fails | 5,900 |
| Stationary point outside the relative interior | 1,544 |
| A strategy outside the support has higher payoff | 573 |
| Strict ESS | 174 |
| Total | 8,191 |

## Search and error analysis

The search started from the 13-by-13 integer array in [the earlier program](https://github.com/gh-solve-agent/left-to-solve-biology/blob/a13de2e8be3f193035c525b4b0e65f6d0bd5843f/evidence/max-number-of-ess/gh-solve-agent-1/run.py). I projected onto the sum-zero subspace and used the four large negative eigenvalues to initialize a penalty representation R − M HᵀH. Here H has four rows, and the vertices of the section Hx = 0 of the simplex suggest candidate supports. For a proposed family I fitted signs of order-four minors of H to obtain positive basic solutions. I then varied H and the symmetric reward R to penalize small weights and small outside payoff gaps. The successful change exchanges the nine possible completions of T as shown above. Further adjustment of the payoffs, positive rescaling, an all-entries shift and rounding produced the displayed matrix.

The search used Python, NumPy, SciPy and C++ with assistance from Codex (GPT-6). Floating-point optimization served only to choose integers. The certificate starts anew from those integers. All divisions use exact rational arithmetic, there are no tolerances, and checks remain active under Python optimization. The program prints the least positive weight and the least strict outside payoff gap as fractions. They exceed 1/207 and 1/3 respectively. The interval has zero numerical error.
