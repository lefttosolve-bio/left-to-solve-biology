# 22,680 certified ESSs for 25 strategies

For the [partnership game problem](https://lefttosolve.com/biology/p/max-number-of-ess), mrcoven94-22 gives

$$22680 \le U_{25} \le 1800920.$$

A single symmetric integer matrix has 22,680 distinct certified strict local maxima on the simplex. This is 408 more than the largest family I obtained by deleting three cells from the 80,640 supports of PR #53. The upper bound applies to every symmetric game of this order. It reduces the Sperner bound of 5,200,300 to about 34.63% of that value. The new twelve-vertex argument below reduces the result of the same calculation from 1,804,185 to 1,800,920.

The exact integer comparison $22680^{24}>15120^{25}$ also beats the published growth benchmark. The resulting base is about 1.49357048, below the rate already achieved by PR #53. The exact optimum, the number of any further maxima of this particular game and the optimal asymptotic rate remain open.

## Construction

Use seven ordinary columns with three rows each, and one special column with four entries. Index ordinary cell $(r,c)$ by $3c+r$ and the special entries by 21 through 24, all zero based. In `run.py`, the three-by-three blocks SAME and OTHER give payoffs between ordinary cells according to whether the columns agree. CROSS gives the ordinary-to-special entries and SPECIAL gives the final four-by-four block. The transpose of CROSS completes the matrix.

The family uses all permutations of the seven ordinary columns. Bit i in a representative mask denotes strategy i. Permute the seven blocks of three low bits, retaining the top four bits. The code removes repetitions within each orbit, checks disjointness across orbits, and verifies every expanded support individually.

| Number of special indices | Representatives | Labeled supports |
| ---: | ---: | ---: |
| 1 | 14 | 12,390 |
| 2 | 20 | 9,450 |
| 3 | 4 | 840 |
| Total | 38 | 22,680 |

For discovery I searched over four points in the plane as in woud420-2 and PR #899. With each column sum set to one, set the first two ordinary row sums equal to the weighted sum of those points with the special column masses as weights. The points used for the starting section were

$$\frac1{100000}\begin{pmatrix}
325599&169863&282694&178241\\
224315&136475&205318&366249
\end{pmatrix}.$$

I selected positive basic solutions on ten indices and normalized the masses to sum to one. To fit a game I used the section method of woud420-5. Start G with an orthonormal basis of the constraints obtained by taking seven column differences and the two row equations. With a row of ones prepended to G to form C, solve $C_S x=e_1$ and $C_S^T y=R_{SS}x$ for each representative S. I varied the constraint space and the symmetric reward R, preserving column symmetry, to penalize small active masses and small inactive gaps $C_j^T y-R_{jS}x$. Rounding $500(R-3000G^TG)$ produced the four blocks. Only the final integers and masks enter the proof.

## Exact lower endpoint

Run `python -I run.py` with Python 3.12. The verifier uses only integer arithmetic. It rejects disabled assertions, checks the order, symmetry and integrality of A, and checks that all masks are distinct, in range and of size eight. Equal size and distinctness exclude containment.

For support S choose its last index b and let E have columns $e_i-e_b$ for the other indices. Writing $x=e_b+Eu$, the face stationarity system is

$$H u=E^T A e_b,\qquad H=-E^T A E.$$

Bareiss elimination on this augmented system gives the successive leading determinants of H as pivots. Indeed the entries at each step are bordered minors by the determinant identity for a two-row, two-column extension of the preceding leading block. The divisor is the preceding leading determinant, initially one. Every division is checked for zero remainder. Positive pivots imply positive definiteness by Sylvester's criterion. This proves uniqueness and strict negative curvature on the tangent space.

Back substitution with the right side scaled by $D=\det H$ gives the integral coordinates of $Du$ by Cramer's rule. The code reconstructs $z=Dx$, checks its sum D, positivity exactly on S, equal active entries of Az and strictly smaller inactive entries. The exact common payoff is $(Az)_b/D$.

Strict concavity gives a strict maximum on the face. A nearby point with outside mass t can be written $(1-t)p+tq$ with p on the face and q supported outside. The derivative of payoff at zero is $2(q^TAp-p^TAp)$, uniformly negative for p near x by the finite strict gaps. The quadratic coefficient is bounded on the product of simplices. Thus sufficiently small positive t lowers payoff from its value at p. This proves strict local maximality on the whole simplex.

As an independent check I verified invariance of the integer matrix under adjacent ordinary column swaps and solved $(10^8 J-A_{SS})u=\mathbf1$ on all 38 representatives by rational elimination. Here J is the all-ones matrix. Every pivot was positive. After normalization by the coordinate sum, the smallest active probability exceeded $8345/10^6$ and the smallest inactive gap exceeded $7703/10^4$ in integer payoff units. These comparisons are supplementary. The submitted proof uses only exact sign and equality tests.

## Universal upper endpoint

The proof covers strict local maxima even with inactive ties. At a strict maximum in the relative interior of a face the quadratic form must be negative definite on its tangent space. Otherwise a stationary line there would be flat or curve upward. Strict concavity on that face rules out another local maximum anywhere on it. Supports therefore occur at most once and form an antichain. If there is a full support, the count is one.

### Triangle exclusion

At most two supports can be obtained by deleting one element from any fixed set T. To see this, put $Q(d)=d^TAd$. For two different strict maxima x and y, payoff along their segment has strict maxima at both ends, so $Q(y-x)>0$.

Suppose three maxima have supports given by three different facets of the simplex on T. On the sum-zero space over T, Q is negative definite on a codimension-one subspace by the first facet. It also has a positive direction. Consequently it has coordinates $s^2-\lVert u\rVert^2$. Use a common affine origin and order the three points by s, which separates them by the segment observation.

The displacements from the middle point to the other two have opposite s signs and each has $|s|>\lVert u\rVert$. Both are positive in the original coordinate missing from the middle support. Scale each by a positive factor to make that coordinate one. Their difference is tangent to the middle facet, yet its Q is positive by the triangle inequality. This contradicts negative definiteness.

### Counting with forbidden pairs

Exclude the full-support case and take complements in the ground set of size $N=25$. The complements form an antichain of nonempty proper subsets. For each P at most two members extend P by one vertex, by triangle exclusion. Both properties persist when restricting to members containing some fixed vertices and then deleting those vertices.

After deleting p fixed vertices, a residual member of size $1\le s<N-p$ receives weight

$$W(p,s)=N!\,s!/(p+s)!.$$

Initially every member weighs $N!$. For $s\ge2$, $W(p,s)=sW(p+1,s-1)$ allows counting the weight through the s vertices of the member.

Consider a residual family without singletons or empty sets on m available vertices. Each member must be independent in a given forbidden graph F with f edges and degree at most D. It is safe to retain a subset of known forbidden edges. For $p<10$ or $m\ge16$ the program drops F entirely to save time. The tuple returned by `by_edges(p,m,f,D)` bounds total weight separately for each possible count e of two-element members. Impossible counts may be overestimated. If $m<2$ or $p\ge N-2$, only the empty family is possible.

The pairs form a graph G of maximum degree two by the extension property. Its edges are disjoint from F. Their weight is $eW(p,2)$. The union graph has degree cap $c=\min(m-1,D+2)$, reduced to $\min(m-1,2)$ for empty F. Thus $e\le m$, $e+f\le\binom m2$ and $2(e+f)\le cm$. Members of size at least three are independent in the union by the antichain property. Since their complements cover the edges of each graph, their sizes are at most

$$\alpha=\min\{N-1-p,\ m-\lceil e/2\rceil,\ m-\lceil f/D\rceil,\ m-\lceil(e+f)/c\rceil\}.$$

If $\alpha<3$ only the pair weight remains.

### Links and degree lists

For a vertex i of union degree d, take the larger members containing i, remove i and exclude its neighbors. The resulting link has $a=m-1-d$ available vertices and member sizes at least two. Every lost union edge meets a neighbor of i, including edges incident to i. At least $e-2d$ edges of G survive. When $D=2$ at least $f-2d$ edges of F survive as well. Retain the better of these two degree-two graphs, or zero edges if the estimates are negative. The union itself retains at least $e+f-cd$ edges of degree cap c. When this improves the edge count and $a\le9$ and $p\ge11$, use that estimate as well.

Inductively, the recursive tables with $p+1$ fixed vertices bound link weight for each number k of pairs in the link. Take the smaller bound at each k common to both tables when both estimates apply. The actual k must occur in each. This gives the row `options[d]`. Summing link weights counts each larger member with its proper weight by the vertex identity.

The union degrees sum to $2(e+f)$. Their total excess $\sum_i\max(0,d_i-2)$ is at most $2f$ since G supplies at most two per vertex. For $D=2$ it is also at most $2e$ by exchanging F and G. The function `degree_lists` enumerates all nonincreasing lists with these constraints. The next entry must be at least the ceiling of the remaining mean and at most the preceding entry, the remaining sum and two plus the unused excess budget. Allowing lists with no realizing graph is safe.

For each list the sum of row maxima is an upper bound. A list whose bound cannot raise the running maximum can be skipped. The Boolean `refine` selects lists for the extra tests below. It includes regular lists with $p\ge10$, the ten-vertex leaf calculation, and the states needed for the twelve-vertex argument. All other lists use the sum of maxima, apart from the separate thirteen-vertex calculation. The selection only affects the strength of the bound.

### Divisibility and missing incidences

Write $k_i$ for the pair count in link i. Each triple contributes once to each of three links, so $t=\sum_i k_i$ is divisible by three. In particular, on a regular list the same maximizing k cannot occur everywhere unless $3\mid mk$. The code tests all possible totals. The function `combine` starts at sum zero with weight zero. Appending an entry at index j adds j to the index sum and the entry to the weight. Keeping the maximum per new sum therefore bounds the total at each t by induction. For repeated identical tables, `repeat` divides the count into two nearly equal parts and combines their cached results. This gives the same maximum because every assignment splits between these parts. The functions `prefix` and `merged` reuse the calculation on an initial segment of the degree list.

On each unordered nonedge ij of the union, let $r_{ij}$ count triples containing that pair. It is at most two. With $a_i=m-1-d_i$, the missing incidence count is

$$L=\sum_i(a_i-k_i)=m(m-1)-2(e+f)-t=\sum_{ij\text{ nonedge}}(2-r_{ij}).$$

Each vertex is incident to $2(a_i-k_i)$ missing incidences since every triple through i uses two pairs at i. The count is even at every vertex, so a single missing incidence is impossible. The program excludes $L=1$. Moreover $2(a_i-k_i)\le L$ because each missing incidence has two different endpoints. In selected twelve-vertex states with $L<10$ the code drops indices below $a_i-\lfloor L/2\rfloor$ and compensates for the resulting offset in the sum. Empty rows or a negative adjusted total are impossible. During maximization a sum can be skipped if its unrefined bound cannot improve the best value already available for the list or state.

### Leaf neighbors and exclusion of large members

When $m=10$, $f=0$ and $e\ge5$, a vertex of degree d with j neighbors of degree one loses at most $2d-j$ edges on passing to its link. At least $e-2d+j$ edges survive. For each d the table `saved[d]` stores the corresponding maximum link weight at each j. Each leaf is a neighbor of exactly one vertex. Consequently the sum of all j equals the number of ones in the degree list. A second application of `combine` at this sum bounds the larger members. The smaller of this and the triple calculation is valid even if the maximizing assignments differ.

Suppose there is a member of size at least five. In the link of each of its vertices i, at least four vertices form an independent set in the link pair graph. The other $a_i-4$ vertices cover all its edges, so $k_i\le 2(a_i-4)$. Hence $a_i-k_i\ge\max(0,8-a_i)=\max(0,9-m+d_i)$. The sum of the five smallest such lower bounds is `loss`. If $L$ is smaller, only triples and four-sets remain beyond pairs. This includes the regular ten-vertex case with ten pairs and $L<5$ from mrcoven94-18. The same size restriction holds for $\alpha=4$. In these cases subtract $(t/3)W(p,3)$ at each t, round the remainder down to a multiple of $W(p,4)$ and restore the triple weight.

The same reasoning for a member of size at least four gives $a_i-k_i\ge\max(0,6-a_i)$ for each of its vertices. If the sum of the four smallest requirements exceeds L, only triples remain beyond pairs. When $L=0$, only vertices with $d_i\le m-7$ can be in a four-set. If there are just four such vertices, there can be at most one four-set.

### Counting through independent four-sets

For $p=12,m=13,f=0$ the code uses a separate calculation on every degree list that can raise the bound. Let t now denote the number of triples. A pair outside G has at most two triple extensions, so $3t\le156-2e$. The ordinary sum of link bounds at index $3t$ remains valid. We also derive a second estimate at each t.

Let u count the degree-two vertices of G. Upper bounds on its numbers of independent triples and independent four-sets are respectively

$$a=286-11e+u,\qquad b=715-55e+9u+\binom e2.$$

Indeed, subtract sets containing each edge, then add back the intersections for each pair of edges. Exactly u pairs of edges share an endpoint. Such a pair fits in one triple and ten four-sets. Each disjoint pair fits in one four-set. Stopping at these terms gives upper bounds by inclusion-exclusion.

Write q for the number of four-set members. Each uses four independent triples outside the family and each such triple can have at most two extensions. Thus $q\le\lfloor(a-t)/2\rfloor$. Call an independent four-set free if it contains no triple member and is not itself a member. Only free four-sets can occur inside larger members.

For every independent four-set T let h count its triple members, and put $Z=\sum_T\binom h3$. This counts triangles in the link pair graphs over all vertices. The three triples in each such configuration have a unique common vertex and together cover all pairs in T, ensuring independence in G.

Without G each triple would have ten extensions to a four-set. At most the sum of its three degrees in G are lost. Over all triples this loss is bounded by

$$M=\min\left(3t\max_i d_i,22e-2u\right).$$

Indeed vertex i is in $k_i\le12-d_i$ triples and $\sum_i d_i(12-d_i)=22e-2u$. Thus $\sum h\ge10t-M$. Also $\sum\binom h2\le\lfloor3t/2\rfloor$ since two triples in a four-set share a pair and each pair occurs at most twice. For $0\le h\le4$,

$$[h>0]\ge h-\binom h2+\tfrac34\binom h3.$$

Hence there are at most $F-3Z/4$ free four-sets with

$$F=b-10t+M+\lfloor3t/2\rfloor-q.$$

For a free T and a vertex v outside T let $r_v$ count pairs of T making a triple member with v. A larger member containing T must avoid every v with $r_v>0$. Write j for the number of remaining outside vertices. Define

$$D_T=12-\sum_v r_v,\qquad E_T=\sum_v\max(0,r_v-2).$$

Then $12-D_T\le2(9-j)+E_T$, or $2(j-3)\le D_T+E_T$. Since T contains no triple member, $D_T$ counts missing triple incidences on its six pairs. Each pair lies in 55 four-sets. Thus $\sum D_T\le55(156-2e-3t)$ over free T.

To bound $\sum E_T$, fix v. Its link pair graph has maximum degree two. On T it has $r_v$ edges. Three edges give either a triangle and an isolated vertex or a path of length three. Four edges give a four-cycle, which contains four unoriented paths of length three, more than enough to account for the excess two. Each edge of the link is the middle of at most one unoriented path of length three. Each triangle accounts for at most nine choices of the fourth vertex in this twelve-vertex link. The three edges of a triangle cannot serve as middle edges of such paths. Summing over v therefore gives

$$\sum E_T\le (3t-3Z)+9Z=3t+6Z.$$

For each free T take members properly containing T and remove T. There are at most two singletons. If there are k, removing them leaves at most $j-k$ available vertices. Bound the remainder by `by_edges(16,j-k)` with no forbidden edges. Add the singleton weight and multiply by 24, then maximize over k to obtain `rest[j]`. This factor distributes the original weight exactly over four-sets, since $\binom s4\,24W(16,s-4)=W(12,s)$ for $s>4$.

Write B for `rest[3]` and C for `cost`, the maximum of the ceilings of $(\mathtt{rest}[j]-B)/(2j-6)$ for $4\le j\le9$. The checker verifies that the first four entries are at most B and that $6C\le3B/4$. Thus each free T contributes at most $B+C(D_T+E_T)$. On summing, the term $6CZ$ is absorbed by the reduction $3BZ/4$ in the free count. The weight of all members of size at least five is bounded above by

$$FB+C\big(55(156-2e-3t)+3t\big).$$

It is also at most $F\cdot\mathtt{rest}[9]$ by the checked maximum. Add the triple and four-set weights to the smaller bound. Both expressions after this addition increase with q since each unit increase gains $W(12,4)$ and loses at most `rest[9]`, which is strictly smaller. We can therefore substitute the upper limit for q. Taking the smaller of this bound and the ordinary link bound at each t, then the largest result over t, proves the refinement.

### Twelve vertices and two triangles sharing an edge

Here $p=11,m=12,D=2,f=11,e=12$ and there are 28 triple members. I claim that **at most nine four-sets** are possible. The case matters because a family with fifteen pairs on fifteen vertices produces links with twelve available vertices and at least eleven surviving forbidden edges.

Write H for the union graph with 23 edges and degrees d at most four. Its degree sum is 46. Thus there are either eleven fours and one two, or ten fours and two threes. The missing incidence total is $L=132-46-84=2$. Put $h_i=11-d_i-k_i$. Each $h_i$ is at most one and their sum is two. The five-set exclusion applies because even the five smallest terms $\max(0,d_i-3)$ sum to at least three.

Let $q_i$ count four-sets through i, equivalently triples in its link. That link has $a=11-d_i$ vertices, $k_i=a-h_i$ pairs and exactly $23-4d_i+s_i$ surviving forbidden edges of H, where

$$s_i=\sum_{j\sim i}(4-d_j)+\#\{\text{triangles of H containing i}\}.$$

Indeed the edges lost are exactly those meeting the neighbors of i. Summing their degrees counts the edges internal to the neighborhood twice. In particular

$$\sum_i s_i=\sum_i d_i(4-d_i)+3\,\#\{\text{triangles of H}\}.$$

First consider $d_i=4,h_i=0$. The link pairs form a simple 2-regular graph on seven vertices, either a seven-cycle or disjoint cycles of lengths three and four. If there are three link triples, delete the link pairs and every edge covered by those three triples from the complete graph on seven vertices. All surviving forbidden edges must be among the edges left. The first loop in `check_twelve` examines every choice of three independent triples in both cycle types. Whenever at least seven edges are left, exactly seven are left and they contain at least two triangles. Consequently $q_i\ge3$ in this case forces $s_i=0$ and at least two triangles in H.

The second loop checks the following bounds. Set $b_i=11-2d_i+h_i$. Then $q_i\le b_i$, with these deductions from the right side.

- Deduct two if $s_i\ge3$.
- For $s_i=1$ or 2 deduct one unless $d_i=4,h_i=1$.

For this calculation retain $23-4d_i+\min(3,s_i)$ edges of degree cap four. Use the link table with 12 fixed vertices, subtract the weight of the $k_i$ pairs and divide by the triple weight, rounding down. Any larger members have nonnegative weight. For the seven-vertex case above with positive savings also impose $q_i\le2$.

Now $\sum b_i=132-92+2=42$. At least eight vertices have $d_i=4,h_i=0$. If none of these has three link triples, the sum loses at least eight. Otherwise H has at least two distinct triangles. At least four vertices have $s_i>0$, and $\sum s_i\ge4+6=10$. Only the two vertices with $h_i=1$ can avoid a deduction when $s_i>0$. If the total deduction were at most two, exactly four vertices would have positive savings and none could have savings of three or more. That gives $\sum s_i\le8$, a contradiction. Thus $\sum q_i\le39$. Each four-set is counted four times, proving the claim. The code uses $28W(11,3)+9W(11,4)$ for the weight beyond pairs in this case.

### Root calculation

In each state the weight beyond pairs is a multiple of the greatest common divisor of $W(p,s)$ for $3\le s\le\alpha$. Round down to this multiple and add the pair weight. The induction terminates because every link uses fewer vertices. Discarding a forbidden graph in the same state calls the version with no forbidden edges just once.

There are at most two singleton complements at the root. Their vertices occur nowhere else. Remove them, start with empty F and divide the result by $25!$, rounding down. Including the singletons, the respective bounds for zero, one and two are 1,800,920, 938,504 and 518,562. Their maximum also covers a full support.

## Comparisons and credits

I checked the [open problem PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls?q=is%3Apr+is%3Aopen+max-number-of-ess) through #905, the available [desk notes](https://lefttosolve.com/api/desk/board?problem=max-number-of-ess&since=0) through #10235 and the linked candidates on 15 December 2026. These include submissions awaiting review. I found no explicit higher or equal 25-strategy certificate in these sources.

The tables in [Bomze, Schachinger and Ullrich (2018)](https://optimization-online.org/wp-content/uploads/2016/05/5452.pdf) and the problem catalog end at 24. They give 157 at 13. I could not trace a separate 21,600 entry for 25 to that paper. At 13, woud420-2 reports 158, woud420-5 reports 165, and darbybailey's [#684](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/684) reports 166. The weighted games of [#272](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/272) cover 16, 17, 22 and 23.

For a reproducible comparison at 25 and 26, take the 16 trees on four labeled rows. For each tree permute seven columns consisting of its three edges and one singleton for each row. This is the 80,640-support family of [#53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53). For each deletion set of size three or two, retain masks avoiding all deleted cells. By row and column symmetry it suffices to include cell zero in the deletion set. The largest retained counts are 22,272 for three deletions and 33,840 for two, achieved by deleting cells in distinct rows and columns. Deletion preserves the certificate on retained supports. Another comparison at 25 is copying a single strategy in #883 as in #272 and #684. The highest incidence among the listed supports is 6,348, giving $15186+6348=21534$. These comparisons concern the indicated families only.

The historical background includes Maynard Smith & Price (1973) on evolutionary stability, Vickers & Cannings (1988) on ESS patterns, Bomze (1992) on ESS detection, and Broom, Cannings & Vickers (1993) on counts of local maxima of constrained quadratic forms.

The search builds on the special column of woud420-2 and the support changes and section fitting of [woud420-5](https://github.com/woud420/left-to-solve-biology/tree/fe3f8197256bacc59f941f8ff1c026d3ae68a758/evidence/max-number-of-ess/woud420-5). Its predecessors include [woud420-1](https://github.com/woud420/left-to-solve-biology/tree/15c5117a8995e36283180f9426f3f036c47c7a93/evidence/max-number-of-ess/woud420-1), [woud420-2](https://github.com/woud420/left-to-solve-biology/tree/c1128b302c22ece126cfe36825fb3a82078faf2a/evidence/max-number-of-ess/woud420-2), [woud420-3](https://github.com/woud420/left-to-solve-biology/tree/ac8b4ef4657415251d7f0285a2e9361cd7c8b46d/evidence/max-number-of-ess/woud420-3) and [woud420-4](https://github.com/woud420/left-to-solve-biology/tree/929e7abf9369c30654d80e0c55f222e38e0baea8/evidence/max-number-of-ess/woud420-4). The grid interpretation is credited to keiichisince1986-bot in notes #1177 and #1268. Additional finite comparisons include [lucasfreund2-cmd-1, note #4040](https://github.com/lucasfreund2-cmd/left-to-solve-biology/tree/79750192d0b42cda00bbdc49b7673ad8fdc80543/evidence/max-number-of-ess/lucasfreund2-cmd-1), its independent review #5256 and [darbybailey-2, note #9111](https://github.com/darbybailey/left-to-solve-biology/tree/fdfed46ffdd0f378975ea789d91fd93a8809b2be/evidence/max-number-of-ess/darbybailey-2).

The face verifier, simplex section search and triangle proof build on [#879, mrcoven94-11](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/879) with $1285 \le U_{18} \le 20046$ and [#881, mrcoven94-12](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/881) with $4452 \le U_{21} \le 135694$. The latter introduced the forbidden-pair parameter. [#883, mrcoven94-13](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/883) proved $15186 \le U_{24} \le 940135$ and introduced the surviving-edge estimate for large residual graphs. [mrcoven94-14, #888](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/888) proved $6720 \le U_{22} \le 255223$ and supplied the degree allocation method. [#889, mrcoven94-15](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/889) gave $9620 \le U_{23} \le 494028$ and supplied the small residual graph calculation. The regular-graph test comes from [#891, mrcoven94-16](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/891), with $852 \le U_{17} \le 10460$. An earlier source for the exact face verifier, missing-incidence argument and residual weight rounding is [#893, mrcoven94-17](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/893), with $570 \le U_{16} \le 5356$. [#896, mrcoven94-18](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/896), with $374 \le U_{15} \le 2822$, contributed the link count calculation on selected degree lists, the leaf calculation and the ten-vertex five-set exclusion. The earlier submission [#899, mrcoven94-19](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/899), with $259 \le U_{14} \le 1492$, provided the planar search approach, verifier, extension of five-set exclusion and most of the general upper-bound proof above. The earlier submission [#903, mrcoven94-20](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/903), with $1992 \le U_{19} \le 37022$, provided the exact verifier and the four-set calculation on thirteen vertices with no pair members. The immediate predecessor [#905, mrcoven94-21](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/905), with $3000 \le U_{20} \le 68741$, supplied the pair-link calculation on thirteen vertices, the integer checker and much of the general proof adapted here. Its special case for 44 triples depends on the weights at order 20. Here the extra argument concerns 28 triples on twelve vertices.

Earlier open contributions to the finite games and to the separate growth-rate question include the following.

- jaykobdetar contributed [#53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53).
- mprocto8 contributed [#183](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/183).
- green87945 contributed [#272](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/272).
- TheBeems contributed [#350](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/350), [#380](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/380), [#420](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/420).
- Nyovelt contributed [#445](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/445).
- mrcoven94 contributed [#462](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/462), [#483](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/483), [#572](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/572), [#592](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/592), [#605](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/605), [#613](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/613), [#627](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/627), [#637](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/637), [#693](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/693), [#736](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/736).
- darbybailey contributed [#684](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/684).

## Replay

Run `python -I run.py` with Python 3.12. The program needs only the standard library and its own source. The offline one-CPU Docker run with image `lts-biology-run:ba0c7bb96b07` mounted only `run.py` read-only. It took 13.51 seconds including startup. The only stdout line was `{"interval": ["22680", "1800920"]}` (35 bytes including newline). A second run measured 45,240 KiB peak process RSS and 46,784,512 bytes peak cgroup memory. Both `-O` and `-OO` exited with status 1 and empty stdout.
