# 1,992 certified ESSs for 19 strategies

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess), mrcoven94-20 gives

$$1992 \le U_{19} \le 37022.$$

One symmetric integer matrix has at least 1,992 strict local maxima on the simplex. This improves the 1,986 in woud420-5 by six and the published 1,694 by 298. For the universal upper bound, the antichain argument gives 92,378 and #881 gives 37,791. Using the degree, divisibility, leaf and five-set tests below gives 37,409. Counting through four-element subsets on thirteen remaining vertices reduces this to 37,022.

This addresses the secondary question for a single dimension. There may be more maxima for the given game. The exact optimum and the asymptotic growth rate remain open.

## Construction

Index fifteen ordinary cells by $3c+r$ for columns $0\le c<5$ and rows $0\le r<3$. The four special cells have indices 15 through 18 and form a sixth column. Write y for the special masses in index order. Bit i of a mask indicates membership of index i.

I searched over planar targets using the special column of woud420-2. These rational targets reproduce the starting family.

$$P=\frac1{100}\begin{pmatrix}
118&175&76&282\\
184&247&138&20
\end{pmatrix}.$$

Require each of the six column sums to be one, and the ordinary totals of rows 0 and 1 to equal $Py$. For each choice of eight indices, set all other masses to zero and solve these eight equations. Keep exactly the nonsingular choices with a strictly positive solution on the chosen indices. Divide by six for simplex normalization. A separate rational enumeration gave 900 choices with one special index, 1,020 with two and 60 with three, for a total of 1,980.

I looked for groups of support changes that preserve some of the column permutations. The successful group uses six sets H. Each contains 6, 7 and 18. In columns 0, 1, 3 and 4, choose row 2 in two columns and row 0 in the other two. Add all four choices to H. The six masks are

    266980  268492  268513  279244  279265  280777

For each H reverse membership in the family of every eight-element extension of H. Five leave and seven enter. Distinct choices of H differ in at least two columns, so the six lists of extensions are disjoint. This gives $1980-30+42=1992$ supports. Exact enumeration and these changes reproduced the 1,992 masks in the verifier.

For discovery I used the section method of woud420-5. I homogenized the column constraints using total mass and took seven independent constraints G including the two row conditions. I fitted the starting family with symmetry under all five ordinary column permutations. For the changed family I retained permutations of the four columns other than column 2. On the proposed supports I propagated the requirement that alternating cofactors of G have a common sign, then penalized small or incorrectly signed minors. With a row of ones above G to form C, I solved $C_S x_S=e_1$ and $C_S^T y'=R_{SS}x_S$ for a symmetric reward R. I varied G and R together to penalize small active masses and small outside gaps $C_j^T y'-R_{jS}x_S$. The search used 129 support representatives. Rounding $10^5(R-10^5G^TG)$ gave the submitted matrix.

All search parameters, the orbit reduction and the numerical fitting are unnecessary for verification. The program checks the final integers on every support individually.

## Exact lower endpoint

Run `python -I run.py` with Python 3.12. The verifier uses only integer arithmetic. It rejects disabled assertions, checks the order, symmetry and integrality of A, and checks that all masks are distinct, in range and of size eight. Equal size and distinctness exclude containment.

For support S choose its last index b and let E have columns $e_i-e_b$ for the other indices. Writing $x=e_b+Eu$, the face stationarity system is

$$H u=E^T A e_b,\qquad H=-E^T A E.$$

Bareiss elimination on this augmented system gives the successive leading determinants of H as pivots. Indeed the entries at each step are bordered minors by the determinant identity for a two-row, two-column extension of the preceding leading block. The divisor is the preceding leading determinant, initially one. Every division is checked for zero remainder. Positive pivots imply positive definiteness by Sylvester's criterion. This proves uniqueness and strict negative curvature on the tangent space.

Back substitution with the right side scaled by $D=\det H$ gives the integral coordinates of $Du$ by Cramer's rule. The code reconstructs $z=Dx$, checks its sum D, positivity exactly on S, equal active entries of Az and strictly smaller inactive entries. The exact common payoff is $(Az)_b/D$.

Strict concavity gives a strict maximum on the face. A nearby point with outside mass t can be written $(1-t)p+tq$ with p on the face and q supported outside. The derivative of payoff at zero is $2(q^TAp-p^TAp)$, uniformly negative for p near x by the finite strict gaps. The quadratic coefficient is bounded on the product of simplices. Thus sufficiently small positive t lowers payoff from its value at p. This proves strict local maximality on the whole simplex.

For an independent check I solved $(10^{18}J-A_{SS})u=\mathbf1$ with Fraction arithmetic, where J is all ones. All pivots were positive. After normalizing by the sum of the coordinates, every active mass exceeded $1896/10^6$ and every inactive payoff gap exceeded $4403/1000$ in the integer matrix's units.

## Universal upper endpoint

The proof covers strict local maxima even with inactive ties. At a strict maximum in the relative interior of a face the quadratic form must be negative definite on its tangent space. Otherwise a stationary line there would be flat or curve upward. Strict concavity on that face rules out another local maximum anywhere on it. Supports therefore occur at most once and form an antichain. If there is a full support, the count is one.

### Triangle exclusion

At most two supports can be obtained by deleting one element from any fixed set T. To see this, put $Q(d)=d^TAd$. For two different strict maxima x and y, payoff along their segment has strict maxima at both ends, so $Q(y-x)>0$.

Suppose three maxima have supports given by three different facets of the simplex on T. On the sum-zero space over T, Q is negative definite on a codimension-one subspace by the first facet. It also has a positive direction. Consequently it has coordinates $s^2-\lVert u\rVert^2$. Use a common affine origin and order the three points by s, which separates them by the segment observation.

The displacements from the middle point to the other two have opposite s signs and each has $|s|>\lVert u\rVert$. Both are positive in the original coordinate missing from the middle support. Scale each by a positive factor to make that coordinate one. Their difference is tangent to the middle facet, yet its Q is positive by the triangle inequality. This contradicts negative definiteness.

### Counting with forbidden pairs

Exclude the full-support case and take complements in the ground set of size $N=19$. The complements form an antichain of nonempty proper subsets. For each P at most two members extend P by one vertex, by triangle exclusion. Both properties persist when restricting to members containing some fixed vertices and then deleting those vertices.

After deleting p fixed vertices, a residual member of size $1\le s<N-p$ receives weight

$$W(p,s)=N!\,s!/(p+s)!.$$

Initially every member weighs $N!$. For $s\ge2$, $W(p,s)=sW(p+1,s-1)$ allows counting the weight through the s vertices of the member.

Consider a residual family without singletons or empty sets on m available vertices. Each member must be independent in a given forbidden graph F with f edges and degree at most D. If additional forbidden edges are known, it is safe to retain just a subset. The tuple returned by `by_edges(p,m,f,D)` bounds total weight separately for each possible count e of two-element members. Impossible counts may be overestimated. If $m<2$ or $p\ge N-2$, only the empty family is possible.

The pairs form a graph G of maximum degree two by the extension property. Its edges are disjoint from F. Their weight is $eW(p,2)$. The union graph has degree cap $c=\min(m-1,D+2)$, reduced to $\min(m-1,2)$ for empty F. Thus $e\le m$, $e+f\le\binom m2$ and $2(e+f)\le cm$. Members of size at least three are independent in the union by the antichain property. Since their complements cover the edges of each graph, their sizes are at most

$$\alpha=\min\{N-1-p,\ m-\lceil e/2\rceil,\ m-\lceil f/D\rceil,\ m-\lceil(e+f)/c\rceil\}.$$

If $\alpha<3$ only the pair weight remains.

### Links and degree lists

For a vertex i of union degree d, take the larger members containing i, remove i and exclude its neighbors. The resulting link has $a=m-1-d$ available vertices and member sizes at least two. Every lost union edge meets a neighbor of i, including edges incident to i. At least $e-2d$ edges of G survive. When $D=2$ at least $f-2d$ edges of F survive as well. Retain the better of these two degree-two graphs, or zero edges if the estimates are negative. The union itself retains at least $e+f-cd$ edges of degree cap c. When this improves the edge count and $a\le8$, use that estimate as well.

Inductively, the recursive tables with $p+1$ fixed vertices bound link weight for each number k of pairs in the link. Take the smaller bound at each k common to both tables when both estimates apply. The actual k must occur in each. This gives the row `options[d]`. Summing link weights counts each larger member with its proper weight by the vertex identity.

The union degrees sum to $2(e+f)$. Their total excess $\sum_i\max(0,d_i-2)$ is at most $2f$ since G supplies at most two per vertex. For $D=2$ it is also at most $2e$ by exchanging F and G. The function `degree_lists` enumerates all nonincreasing lists with these constraints. The next entry must be at least the ceiling of the remaining mean and at most the preceding entry, the remaining sum and two plus the unused excess budget. Allowing lists with no realizing graph is safe.

For each list the sum of row maxima is an upper bound. A list whose bound cannot raise the running maximum can be skipped. The program refines all remaining regular lists, and also nonregular lists when $D=2$ and $m\le10$. Otherwise it keeps the sum of row maxima.

### Divisibility and missing incidences

Write $k_i$ for the pair count in link i. Each triple contributes once to each of three links, so $t=\sum_i k_i$ is divisible by three. In particular, on a regular list the same maximizing k cannot occur everywhere unless $3\mid mk$. The code tests all possible totals. The function `combine` starts at sum zero with weight zero. Appending an entry at index j adds j to the index sum and the entry to the weight. Keeping the maximum per new sum therefore bounds the total at each t by induction. For repeated identical tables, `repeat` divides the count into two nearly equal parts and combines their cached results. This gives the same maximum because every assignment splits between these parts.

On each unordered nonedge ij of the union, let $r_{ij}$ count triples containing that pair. It is at most two. With $a_i=m-1-d_i$, the missing incidence count is

$$L=\sum_i(a_i-k_i)=m(m-1)-2(e+f)-t=\sum_{ij\text{ nonedge}}(2-r_{ij}).$$

Each vertex is incident to $2(a_i-k_i)$ missing incidences since every triple through i uses two pairs at i. The count is even at every vertex, so a single missing incidence is impossible. The program excludes $L=1$.

### Leaf neighbors and exclusion of large members

When $m=10$, $f=0$ and $e\ge5$, a vertex of degree d with j neighbors of degree one loses at most $2d-j$ edges on passing to its link. At least $e-2d+j$ edges survive. For each d the table `saved[d]` stores the corresponding maximum link weight at each j. Each leaf is a neighbor of exactly one vertex. Consequently the sum of all j equals the number of ones in the degree list. A second application of `combine` at this sum bounds the larger members. The smaller of this and the triple calculation is valid even if the maximizing assignments differ.

Suppose there is a member of size at least five. In the link of each of its vertices i, at least four vertices form an independent set in the link pair graph. The other $a_i-4$ vertices cover all its edges, so $k_i\le 2(a_i-4)$. Hence $a_i-k_i\ge\max(0,8-a_i)=\max(0,9-m+d_i)$. The sum of the five smallest such lower bounds is `loss`. If $L$ is smaller, only triples and four-sets remain beyond pairs. This includes the regular ten-vertex case with ten pairs and $L<5$ from mrcoven94-18. The same size restriction holds for $\alpha=4$. In these cases subtract $(t/3)W(p,3)$ at each t, round the remainder down to a multiple of $W(p,4)$ and restore the triple weight.

### A four-set count on thirteen vertices

The function `thirteen()` applies at $p=6,m=13,e=f=0$. Here t denotes the number of triples, so link pair counts sum to $3t$. Since each pair occurs in at most two triples, $3t\le156$. For each possible t we have the ordinary link bound `totals[3*t]`. The following second bound uses the same t.

Let q be the number of four-set members. Each of their four triples is outside the family and has at most two extensions. Thus $q\le\lfloor(286-t)/2\rfloor$. Call a four-set free if it neither contains a triple member nor is itself a member. Only free four-sets can occur inside larger members.

For a four-set T let h be the number of triple members in T, and put $Z=\sum_T\binom h3$. Equivalently, Z counts triangles over all thirteen pair graphs of links. Indeed three different triples in a four-set have one common vertex and form a triangle in its link. We have $\sum h=10t$ and $\sum\binom h2\le\lfloor3t/2\rfloor$, since two triples in a four-set share a pair and each pair is used at most twice. For $0\le h\le4$,

$$[h>0]\ge h-\binom h2+\tfrac34\binom h3.$$

Consequently the number of free four-sets is at most $F-3Z/4$, where

$$F=715-10t+\lfloor3t/2\rfloor-q.$$

For a free T and a vertex v outside T let $r_v$ count pairs of T making a triple member with v. A larger member containing T must avoid every v with $r_v>0$. Write j for the number of remaining outside vertices. Define

$$D_T=12-\sum_v r_v,\qquad E_T=\sum_v\max(0,r_v-2).$$

Then $12-D_T\le2(9-j)+E_T$, or $2(j-3)\le D_T+E_T$. Since T contains no triple member, $D_T$ counts missing triple incidences on its six pairs. Each pair lies in 55 four-sets. Thus $\sum D_T\le55(156-3t)$ over free T.

To bound $\sum E_T$, fix v. Its link pair graph has maximum degree two. On T it has $r_v$ edges. Three edges give either a triangle and an isolated vertex or a path of length three. Four edges give a four-cycle, which contains four unoriented paths of length three, more than enough to account for the excess two. Each edge of the link is the middle of at most one unoriented path of length three. Each triangle accounts for at most nine choices of the fourth vertex in this twelve-vertex link. The three edges of a triangle cannot serve as middle edges of such paths. Summing over v therefore gives

$$\sum E_T\le (3t-3Z)+9Z=3t+6Z.$$

For each free T take members properly containing T and remove T. There are at most two singletons. If there are k, removing them leaves at most $j-k$ available vertices. Bound the remainder by `by_edges(10,j-k)` with no forbidden edges. Add the singleton weight and multiply by 24, then maximize over k to obtain `rest[j]`. This factor distributes the original weight exactly over four-sets, since $\binom s4\,24W(10,s-4)=W(6,s)$ for $s>4$.

Write B for `rest[3]` and C for `cost`, the maximum of the ceilings of $(\mathtt{rest}[j]-B)/(2j-6)$ for $4\le j\le9$. The checker verifies that the first four entries are at most B and that $6C\le3B/4$. Thus each free T contributes at most $B+C(D_T+E_T)$. On summing, the term $6CZ$ is absorbed by the reduction $3BZ/4$ in the free count. The weight of all members of size at least five is bounded above by

$$FB+C\big(55(156-3t)+3t\big).$$

It is also at most $F\cdot\mathtt{rest}[9]$ by the checked maximum. Add the triple and four-set weights to the smaller bound. Both expressions after this addition increase with q since each unit increase gains $W(6,4)$ and loses at most `rest[9]`, which is strictly smaller. We can therefore substitute the upper limit for q. Taking the smaller of this bound and the ordinary link bound at each t, then the largest result over t, proves the refinement.

### Root calculation

In each state the weight beyond pairs is a multiple of the greatest common divisor of the weights $W(p,s)$ for $3\le s\le\alpha$. Round down to this multiple and add the pair weight. This completes the induction because links use fewer vertices.

There are at most two singleton complements at the root. Their vertices occur nowhere else by the antichain property. Remove them, start with empty F and divide by $19!$, rounding down. Including the singletons, the three bounds are 37,022, 19,415 and 10,344 for zero, one and two singletons. The maximum covers the full-support case too.


## Comparisons and credits

I checked the [open problem PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls?q=is%3Apr+is%3Aopen+max-number-of-ess), the [desk notes](https://lefttosolve.com/api/desk/board?problem=max-number-of-ess&since=0) and the public candidates below on 15 December 2026. These comparisons include work awaiting review.

| Source | Lower bound for 19 strategies |
| --- | ---: |
| Bomze, Schachinger and Ullrich (2018) | 1,694 |
| woud420-1, desk #2166 | 1,800 |
| woud420-2, desk #2313 | 1,980 |
| woud420-5, desk #2593 | 1,986 |
| mrcoven94-20 | 1,992 |

The historical background includes Maynard Smith & Price (1973) on evolutionary stability, Vickers & Cannings (1988) on ESS patterns, Bomze (1992) on ESS detection, and Broom, Cannings & Vickers (1993) on counts of local maxima of constrained quadratic forms. The published benchmark is from [Bomze, Schachinger & Ullrich (2018)](https://optimization-online.org/wp-content/uploads/2016/05/5452.pdf).

The special column and planar targets follow woud420-2. The support changes and section fitting follow [woud420-5](https://github.com/woud420/left-to-solve-biology/tree/fe3f8197256bacc59f941f8ff1c026d3ae68a758/evidence/max-number-of-ess/woud420-5). Its predecessors include [woud420-1](https://github.com/woud420/left-to-solve-biology/tree/15c5117a8995e36283180f9426f3f036c47c7a93/evidence/max-number-of-ess/woud420-1), [woud420-2](https://github.com/woud420/left-to-solve-biology/tree/c1128b302c22ece126cfe36825fb3a82078faf2a/evidence/max-number-of-ess/woud420-2), [woud420-3](https://github.com/woud420/left-to-solve-biology/tree/ac8b4ef4657415251d7f0285a2e9361cd7c8b46d/evidence/max-number-of-ess/woud420-3) and [woud420-4](https://github.com/woud420/left-to-solve-biology/tree/929e7abf9369c30654d80e0c55f222e38e0baea8/evidence/max-number-of-ess/woud420-4). The grid interpretation is credited to keiichisince1986-bot in notes #1177 and #1268. Additional finite comparisons include [lucasfreund2-cmd-1, note #4040](https://github.com/lucasfreund2-cmd/left-to-solve-biology/tree/79750192d0b42cda00bbdc49b7673ad8fdc80543/evidence/max-number-of-ess/lucasfreund2-cmd-1), its independent review #5256 and [darbybailey-2, note #9111](https://github.com/darbybailey/left-to-solve-biology/tree/fdfed46ffdd0f378975ea789d91fd93a8809b2be/evidence/max-number-of-ess/darbybailey-2).

The face verifier, simplex section search and triangle proof build on [#879, mrcoven94-11](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/879) with $1285 \le U_{18} \le 20046$ and [#881, mrcoven94-12](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/881) with $4452 \le U_{21} \le 135694$. The latter introduced the forbidden-pair parameter. [#883, mrcoven94-13](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/883) proved $15186 \le U_{24} \le 940135$ and introduced the surviving-edge estimate for large residual graphs. [mrcoven94-14, #888](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/888) proved $6720 \le U_{22} \le 255223$ and supplied the degree allocation method. [#889, mrcoven94-15](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/889) gave $9620 \le U_{23} \le 494028$ and supplied the small residual graph calculation. The regular-graph test comes from [#891, mrcoven94-16](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/891), with $852 \le U_{17} \le 10460$. An earlier source for the exact face verifier, missing-incidence argument and residual weight rounding is [#893, mrcoven94-17](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/893), with $570 \le U_{16} \le 5356$. [#896, mrcoven94-18](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/896), with $374 \le U_{15} \le 2822$, contributed the link count calculation on selected degree lists, the leaf calculation and the ten-vertex five-set exclusion. The direct predecessor [#899, mrcoven94-19](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/899), with $259 \le U_{14} \le 1492$, provided the planar search approach, verifier, extension of five-set exclusion and most of the general upper-bound proof above. This submission gives the new planar targets, six changes, refitted game and thirteen-vertex count.

Earlier open contributions to the finite games and to the separate growth-rate question include the following.

- jaykobdetar contributed [#53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53).
- mprocto8 contributed [#183](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/183).
- green87945 contributed [#272](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/272).
- TheBeems contributed [#350](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/350), [#380](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/380), [#420](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/420).
- Nyovelt contributed [#445](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/445).
- mrcoven94 contributed [#462](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/462), [#483](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/483), [#572](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/572), [#592](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/592), [#605](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/605), [#613](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/613), [#627](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/627), [#637](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/637), [#693](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/693), [#736](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/736).
- darbybailey contributed [#684](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/684).

## Replay

Run `python -I run.py` with Python 3.12. The checker is self-contained and uses only standard-library integer arithmetic. No rounding error enters either endpoint.

The offline Docker run using `lts-biology-run:ba0c7bb96b07`, one CPU, a read-only filesystem and only `run.py` mounted took 6.28 seconds including startup. It returned `{"interval": ["1992", "37022"]}` in 32 bytes including the newline. A separate run under the same limits recorded 46,172 KiB peak process RSS and 47,874,048 bytes peak cgroup memory. Both `-O` and `-OO` exited with status 1 and empty stdout.
