# Exact ESS counts for four integer games

For the [partnership game problem](https://lefttosolve.com/biology/p/max-number-of-ess), the four symmetric integer matrices in `run.py` give the following results. In each row the count is exact for that game and a lower bound for the optimum over games of that size.

| Strategies | Strict local maxima | Support size | Representatives | Earlier example |
| ---: | ---: | ---: | ---: | --- |
| 15 | **375** | 7 | 375 | 374 in [PR 896](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/896) |
| 17 | **884** | 7 | 67 | 852 in [PR 891](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/891) |
| 23 | **9,934** | 9 | 89 | 9,620 in [PR 889](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/889) |
| 30 | **168,000** | 12 | 4 | Exceeds the catalog growth threshold |

The interval [168000,168000] is for **U(A30)**. The program also checks the strict integer inequality

$$168000^{24} > 15120^{30}.$$

Thus the last game meets the problem's stated primary benchmark. The first three improve individual orders, including the 360, 784 and 9,060 in [Bomze, Schachinger and Ullrich](https://optimization-online.org/wp-content/uploads/2016/05/5452.pdf). The rate $168000^{1/30}$ is below the stronger growth bounds in [PR 53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53) and [PR 736](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/736). The exact optima and the asymptotic growth rate remain open.

## Reproduction and scope

Run `python3 -I run.py` with Python 3.12. All inputs are in that file. A single core takes about 15 seconds. The checker uses only the standard library and arbitrary-precision integers. It tests necessary conditions on **every nonempty support up to verified permutations**, checks strict sufficient conditions on all survivors, compares their representatives with the supplied lists and counts the labeled supports. This extends the 15-strategy certificate in desk candidate #10509.

| First decisive test | n = 15 | n = 17 | n = 23 | n = 30 |
| --- | ---: | ---: | ---: | ---: |
| Curvature fails | 17,125 | 99,532 | 7,452,745 | 1,044,864,308 |
| Stationary point fails strict positivity | 11,478 | 23,887 | 825,712 | 24,881,580 |
| Some outside payoff exceeds the common payoff | 3,789 | 6,768 | 100,216 | 3,827,935 |
| Strict local maximum | 375 | 884 | 9,934 | 168,000 |
| **Total** | **32,767** | **131,071** | **8,388,607** | **1,073,741,823** |

No undecided outside ties remain. Such a tie after the necessary tests would stop the checker without any claimed interval.

## Matrices and support lists

Bit i refers to zero-based strategy i. For c ordinary columns the low 3c bits encode triples of rows, with strategy $3j+r$ at row r and column j. The remaining bits are individually labeled. The cases n = 15, 17, 23 and 30 use respectively c = 0, 4, 6 and 10. The full integer matrices for the first three games appear directly in the file.

Each `REP` list specifies all supports by taking every distinct permutation of its ordinary columns, leaving the remaining bits fixed. For n = 15 the list is literal with no expansion. The checker verifies the invariance of the matrix under each adjacent column interchange, hence the whole symmetric group. Such a permutation maps the simplex to itself, preserves payoff, and transports the stationarity system, probability signs, outside inequalities and projected definiteness by relabeling.

There is one representative per orbit with its three-bit column values in nondecreasing order. If the eight possible values occur with multiplicities $m_0,\ldots,m_7$, each representative accounts for exactly $c!/\prod_i m_i!$ labeled supports. The checker enumerates all these multisets and all choices of the remaining bits, omits only the empty support, and verifies that the weights sum to $2^n-1$. The computed strict representatives must exactly equal the supplied sorted lists, excluding duplicates.

### The 30-strategy construction

Following the grid approach of jaykobdetar-1 in PR 53, take three rows and ten columns. For cells i and j set

$$A_{ij}=[i=j]-10[\mathrm{row}(i)=\mathrm{row}(j)]-10[\mathrm{col}(i)=\mathrm{col}(j)].$$

There are just two types of maximizing supports up to permuting rows and columns.

* Use one column containing all three rows and three singleton columns for each row. This gives $10!/(3!)^3=16800$ supports.
* Choose a central row, take two singleton columns of that row and three singleton columns of each other row. Add the two distinct pairs joining the central row to the others. This gives $3\cdot10!/(2!3!3!)=151200$ supports.

The four representatives in the code keep all three choices of central row separate. Exhaustion also rules out all other support types.

For completeness, put k copies of A30 on the diagonal of a block matrix with zeros between blocks. Every entry within a block is negative. Choose a strict local maximum in each block, with values $v_i<0$. For fixed positive block masses $t_i$, the chosen normalized strategies strictly maximize locally within the blocks. The remaining payoff $\sum_i v_i t_i^2$ is strictly concave and has its unique maximum at positive masses proportional to $-1/v_i$. Together these give a strict local maximum of the block game. Thus $U_{30k}\ge168000^k$ and $\gamma\ge168000^{1/30}$.

### Discovery of the smaller games

For n = 15 I started from mrcoven94-18 (PR 896), which builds on woud420-5. Toggle the nine seven-element supersets of the six-element mask 8932. The masks 8933, 8934, 8940 and 8948 leave. The masks 9188, 9956, 10980, 13028 and 25316 enter. I then fitted new payoffs.

For n = 17 and 23 I searched for five planar targets, adapting woud420-2 and the constructions in [PR 899](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/899) and [PR 907](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/907). Use c ordinary columns and five special indices. Before normalizing, set the mass of each ordinary column and the total special mass to one. The first two ordinary row sums equal the weighted sum of the five targets with the special masses as weights. In each row below, divide both vectors by the indicated denominator to get the first and second coordinates of the targets.

| c | First coordinates | Second coordinates | Denominator |
| ---: | --- | --- | ---: |
| 4 | 193, 108, 682, −88, 20 | 35, 199, 742, −130, 194 | 100 |
| 6 | 2467, 1358, −2180, 3049, 1801 | 2701, 3410, −2343, 1296, 1344 | 1000 |

The targets are auxiliary coefficients and can have either sign. I searched by varying the points and counting positive basic solutions, with ordinary column permutations grouped together. The rounded targets above reproduce the two starting support lists. After normalization I varied the constraint space and a symmetric reward matrix to fit the payoffs.

In all three searches I used the simplex section method of woud420-5. For each support solve for X with that support, sum one and $G^T X=0$. I penalized small masses and shortfalls in directional payoff gaps for a symmetric reward R. A direction towards another vertex Y gives the gap $(X-Y)^T R X/\|X-Y\|$. Equivalently, on a nondegenerate support one can free each outside coordinate in turn and solve for the compensating changes on the support. I fitted G and R and tried integer roundings of positive multiples of $-J-GG^T+\varepsilon R$, with J all ones. The searches only supplied inputs. The proof uses no floating-point data, auxiliary targets or assumptions about earlier games.

## Exact classification proof

Write $f(x)=x^TAx$. At a local maximum of support S, x is in the relative interior of its face. Choose its last index b and let E have columns $e_i-e_b$ for the remaining indices. In coordinates $x=e_b+Eu$ the face stationarity system is

$$H u=E^T A e_b,\qquad H=-E^T A E.$$

At a strict maximum H must be positive definite. Otherwise a nonzero direction in the face has nonnegative second derivative and, with zero first derivative, the quadratic cannot have a strict maximum. Positive definiteness makes the stationary point unique. The empty system on a singleton face has determinant one.

The program applies fraction-free Bareiss elimination to the augmented system. After eliminating j columns the trailing entries are minors bordered onto the first j rows and columns, by the two-row, two-column determinant identity. In particular the pivots are successive leading principal determinants of H. By Sylvester's criterion the first nonpositive pivot excludes that support. All divisions have positive denominators and checked zero remainder. Once the pivots pass, back substitution scaled by $d=\det H$ gives the integer vector $z=dx$ by Cramer's rule. A nonpositive coordinate in S excludes its relative interior.

The checker verifies that z sums to d and $w=Az$ is constant on S. Thus $(x,v)=(z/d,w_b/d)$ solves the face system uniquely. An outside $w_j>w_b$ gives a feasible positive derivative towards $e_j$. After excluding such points the program requires $w_j<w_b$ for every outside index.

For sufficiency, positive definiteness gives a strict maximum on the face. Write a nearby point with outside mass $t>0$ as $(1-t)p+tq$, where p lies on that face and q on the complementary face. The linear coefficient in t is $2(q^TAp-p^TAp)$, uniformly negative for p near x by the strict outside gaps at x and finiteness of the outside vertices. The quadratic coefficient is uniformly bounded on the product of faces. Small positive t therefore decreases the value from $f(p)\le f(x)$. This proves strict local maximality on the full simplex. Distinct supports give distinct maxima, and the exhaustive necessary tests exclude any others.
