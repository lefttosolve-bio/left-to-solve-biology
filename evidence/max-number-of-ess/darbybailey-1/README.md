# A thirteen-strategy symmetric game with at least 166 strict local maxima

For the [dimension-specific question](https://lefttosolve.com/biology/p/max-number-of-ess) we obtain

$$166 \le U_{13} \le \binom{13}{6}=1716.$$

The lower bound improves the catalog's 157 and the 165 in [woud420's candidate 2593](https://github.com/woud420/left-to-solve-biology/tree/fe3f8197256bacc59f941f8ff1c026d3ae68a758/evidence/max-number-of-ess/woud420-5). It leaves the exact maximum open. We make no claim about the asymptotic growth rate.

## Construction and discovery

The new twelve-strategy integer matrix is `BASE` in `run.py`. Its list of 110 supports of size five has 56 containing index 2, with indices starting at zero. Append a copy of strategy 2 as index 12, copying its row and column and keeping its diagonal value. Decrease the two symmetric entries between 2 and 12 by one. Use the 110 original supports and the 56 obtained by replacing 2 with 12.

Why this works can be seen by aggregating the two masses. Relative to the payoff at the aggregated vector the change is $-2x_2 x_{12}$. On a face choosing only one copy, the payoff is unchanged. Against a point using one copy, the other copy earns strictly less by the mass of the active copy. The checker nevertheless verifies all 166 supports against the complete thirteen-strategy matrix.

The starting point was the twelve-strategy row of woud420's candidate 2593 and its simplex-section method. We searched for changes preserving the total support count while increasing how often a single index occurs. In a move we held four indices fixed and exchanged the four allowed fifth choices with the four complementary choices. We perturbed the section near the corresponding singular minor and refitted the section and reward using a numerical penalty on violations of positive mass and strict inactive gaps. The final list keeps 86 original supports and replaces 24. The maximum incidence rises from 52 to 56. The copy operation follows [green87945's PR 272](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/272). The integer matrix and support list below the search stage suffice to verify the result.

## Exact verification

Run `python3 -I run.py`. The input is embedded. In `MASKS`, bit $i$ denotes inclusion of strategy $i$. The program checks symmetry, support sizes and distinctness for both matrices. It uses integers and exact rational numbers throughout. There are no external dependencies, tolerances or assumptions about the numerical search.

For a listed support $S$, put $b=\max S$ and use the matrix $E$ with columns $e_i-e_b$ for $i\in S$ other than $b$. Write $x=e_b+Ey$. The checker forms

$$H=-E^TAE, \qquad f=E^TAe_b.$$

It requires every pivot in exact symmetric elimination of $H$ to be positive. These are the diagonal entries of its $LDL^T$ factorization, so $H$ is positive definite. Thus the stationary system $Hy=f$ has a unique solution. Back substitution gives the corresponding $x$. The checker directly verifies positive coordinates on $S$, unit sum, equal active payoffs $v=(Ax)_b$, and strictly smaller inactive payoffs.

These tests imply strict local maximality on the full simplex. The restriction to the face has strictly negative quadratic part in all nonzero tangent directions. If a nearby point places total mass $t$ outside the face, write it as $(1-t)p+tq$ with $p$ on the face and $q$ supported outside. For $p$ near $x$, the derivative at $t=0$ is $2(q^TAp-p^TAp)$, uniformly negative by strict inactive inequalities and finiteness. The quadratic coefficient is uniformly bounded. Hence small positive $t$ strictly lowers the value from that at $p$, which itself is at most the value at $x$.

Finally, any strict local maximum is strictly concave on its supporting face in the sense that the quadratic form is negative on every nonzero tangent vector. Otherwise a line through the relative interior maximum would be flat or have positive second derivative. Strict concavity rules out another local maximum anywhere on that face. Consequently the supports form an antichain, and Sperner's bound gives the upper endpoint.
