# A four-vertex Birth–death reducer of fixation

Give the two disjoint edges $A_0A_1$ and $B_0B_1$ of $K_4$ weights **3** and **25**, respectively. Give each of the four edges $A_iB_j$ weight **15**. The weights are symmetric, positive integers. The weighted degrees are 33 at each $A$ and 55 at each $B$. With one uniformly placed initial mutant and fitness $r>0$, this graph has smaller fixation probability than the well-mixed graph for every $r\ne1$.

## Exact fixation function

Write $\Phi_G(r)=A(r)/B(r)$. The columns give the coefficients of $r^k$ in ascending order.

| $k$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $A$ | 0 | 0 | 0 | 2689 | 9022 | 13032 | 9010 | 2695 |
| $B$ | 2695 | 11705 | 24779 | 33717 | 33717 | 24779 | 11705 | 2695 |

The program checks the following identity by integer polynomial multiplication, using $\Phi_0(r)=r^3/(1+r+r^2+r^3)$.

$$
\Phi_0(r)-\Phi_G(r)
=\frac{6r^3(r-1)^2(1+7r^2)}{(1+r^2)B(r)}.
$$

Every coefficient of $B$ is positive. For a Bernstein certificate on the whole positive axis, put $t=r/(1+r)$. Multiplying $1+7r^2$ by $(1-t)^2$ gives $(1-t)^2+7t^2$, whose degree-two Bernstein coefficients are $(1,0,7)$. The expression is positive for $0<t<1$. Thus the displayed gap is strictly positive on both required intervals. Its only zero in $r>0$ has order two. At $r=1$ both probabilities are $1/4$ and both first derivatives are $3/8$.

## Reproduction and error analysis

Run `time python3.12 -I run.py` in this folder. The last line `{"interval": ["1", "1"]}` encodes yes for the existence question.

1. Count mutants in the two pairs by $(i,j)$. An $A$ parent replaces its partner with probability $1/11$ and each $B$ with probability $5/11$. A $B$ parent replaces its partner with probability $5/11$ and each $A$ with probability $3/11$. Multiplying each non-holding transition by 11 times the total fitness leaves its absorption equation unchanged. For example, the scaled rate for gaining one $A$ mutant is $r(2-i)(i+3j)$. The program verifies the aggregated rates of every directed replacement in all 16 labeled configurations, including both absorbing states.
2. The seven transient count states give a matrix $M(r)$ and fixation boundary vector $b(r)$ with affine integer entries. Connectedness and positive fitness give a positive-probability path to absorption from every transient state, so the finite system has a unique solution for $r>0$. Cramer's rule gives $\Phi_G=P/(4Q)$, where $Q=\det M$ and $P$ weights the two singleton Cramer determinants by 2 each. All three determinants have degree at most seven. Their values at $0,1,\ldots,7$ determine the polynomials exactly. Integer Bareiss elimination and Newton interpolation give the displayed coefficients after removing their common scalar factor.
3. An independent computation builds the full one-step transition matrix, including holding events, and solves the 14 transient equations with rational arithmetic. It verifies $A/B$ at 23 distinct positive rationals. Clearing the total fitness in each full-chain row gives affine entries, hence full-chain Cramer polynomials of degree at most 14. The cross-multiplied difference with $A/B$ has degree at most 21. The 23 exact agreements therefore also verify the rational function identically.

All certificate calculations use Python integers or exact fractions. Interpolation has a proved degree bound, and the strict inequalities follow from the polynomial identity. The count-state and Cramer construction follows the supplied ℓ-graph draft's method, specialized to this smaller weighted graph.
