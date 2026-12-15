# 259 certified ESSs for 14 strategies

For the [Left to Solve partnership game problem](https://lefttosolve.com/biology/p/max-number-of-ess), mrcoven94-19 gives

$$259 \le U_{14} \le 1492.$$

One symmetric integer matrix has at least 259 distinct strict local maxima on the probability simplex. This improves the 253 in woud420-5 by six and the 233 in Bomze, Schachinger and Ullrich by 26. A new restriction on families on eleven vertices reduces the computed upper bound from 1,501 to 1,492. The antichain bound alone is 3,432.

This addresses the finite-dimensional question. The game may have other maxima. The exact value of $U_{14}$ and the asymptotic question remain open.

## Construction

The first nine indices are three ordinary columns of three cells each. Cell $3c+r$ has column c and row r, with both starting at zero. Indices 9 through 13 form one special column. Write x for the ordinary masses and y for the five special masses.

I searched over five planar targets, following the construction of woud420-2. The score was the number of positive basic solutions of a section of the simplex. Moving one target changes the contributions from that point, the segments to the other points and the triangles containing it as a vertex. I used these changes in a randomized search that sometimes accepted a decrease in score.

Here are small rational targets that reproduce the 256 starting supports. In order of the special indices, use

$$P=\frac{1}{1000}\begin{pmatrix}
1167&1198&2021&-1343&103\\
474&1999&547&-1673&2003
\end{pmatrix}.$$

Set each of the four column sums to one and set the ordinary totals of rows 0 and 1 equal to $Py$. These are six equations. For each choice of six indices, set all other masses to zero. Keep the choice if the resulting square system is nonsingular with all six entries of the solution strictly positive. Divide by four for simplex normalization. A separate rational enumeration gave 36 supports with one special index, 168 with two, and 52 with three.

Encode subsets by setting bit i for index i. For each five-element set H below, reverse membership in the family for all nine six-element sets obtained by adjoining one index to H.

| Mask H | Indices | Removed | Added | Total |
| ---: | --- | ---: | ---: | ---: |
| 614 | 1, 2, 5, 6, 9 | 4 | 5 | 257 |
| 817 | 0, 4, 5, 8, 9 | 4 | 5 | 258 |
| 908 | 2, 3, 7, 8, 9 | 4 | 5 | 259 |

These three changes are cyclic permutations of the ordinary columns. Their extension lists are disjoint. The checker includes the resulting masks explicitly. The exact enumeration followed by the three changes reproduced the list in the checker.

I used the section method of woud420-5 to refit the game. I began with five independent homogeneous constraints G for the section, using differences of column sums and the two row conditions. I varied G to give consistent signs and adequate magnitudes to the alternating cofactors on each support. With a row of ones above G to form C, I solved $C_S x_S=e_1$ and $C_S^T y'=R_{SS}x_S$ for a symmetric reward R. I optimized G and R together, penalizing shortfalls in active masses and outside gaps $C_j^T y'-R_{jS}x_S$. I first used column symmetry on the starting supports, then fit all 259 supports individually. Rounding $1000(R-100000G^TG)$ gave the matrix A. The proof uses only the final integers.

## Exact lower endpoint

Run `python -I run.py` with Python 3.12. The verifier uses only integer arithmetic. It rejects disabled assertions, checks the order, symmetry and integrality of A, and checks that all masks are distinct, in range and of size six. Equal size and distinctness exclude containment.

For support S choose its last index b and let E have columns $e_i-e_b$ for the other indices. Writing $x=e_b+Eu$, the face stationarity system is

$$H u=E^T A e_b,\qquad H=-E^T A E.$$

Bareiss elimination on this augmented system gives the successive leading determinants of H as pivots. Indeed the entries at each step are bordered minors by the determinant identity for a two-row, two-column extension of the preceding leading block. The divisor is the preceding leading determinant, initially one. Every division is checked for zero remainder. Positive pivots imply positive definiteness by Sylvester's criterion. This proves uniqueness and strict negative curvature on the tangent space.

Back substitution with the right side scaled by $D=\det H$ gives the integral coordinates of $Du$ by Cramer's rule. The code reconstructs $z=Dx$, checks its sum D, positivity exactly on S, equal active entries of Az and strictly smaller inactive entries. The exact common payoff is $(Az)_b/D$.

Strict concavity gives a strict maximum on the face. A nearby point with outside mass t can be written $(1-t)p+tq$ with p on the face and q supported outside. The derivative of payoff at zero is $2(q^TAp-p^TAp)$, uniformly negative for p near x by the finite strict gaps. The quadratic coefficient is bounded on the product of simplices. Thus sufficiently small positive t lowers payoff from its value at p. This proves strict local maximality on the whole simplex.

For an independent check I solved $(10^{18}J-A_{SS})u=\mathbf1$ with Fraction arithmetic, where J is all ones. All pivots were positive. After normalizing by the sum of the coordinates, every active mass exceeded $4755/10^6$ and every inactive payoff gap exceeded $2742/1000$ in the integer matrix's units.

## Universal upper endpoint

The proof covers strict local maxima even with inactive ties. At a strict maximum in the relative interior of a face the quadratic form must be negative definite on its tangent space. Otherwise a stationary line there would be flat or curve upward. Strict concavity on that face rules out another local maximum anywhere on it. Supports therefore occur at most once and form an antichain. If there is a full support, the count is one.

### Triangle exclusion

At most two supports can be obtained by deleting one element from any fixed set T. To see this, put $Q(d)=d^TAd$. For two different strict maxima x and y, payoff along their segment has strict maxima at both ends, so $Q(y-x)>0$.

Suppose three maxima have supports given by three different facets of the simplex on T. On the sum-zero space over T, Q is negative definite on a codimension-one subspace by the first facet. It also has a positive direction. Consequently it has coordinates $s^2-\lVert u\rVert^2$. Use a common affine origin and order the three points by s, which separates them by the segment observation.

The displacements from the middle point to the other two have opposite s signs and each has $|s|>\lVert u\rVert$. Both are positive in the original coordinate missing from the middle support. Scale each by a positive factor to make that coordinate one. Their difference is tangent to the middle facet, yet its Q is positive by the triangle inequality. This contradicts negative definiteness.

### Counting with forbidden pairs

Exclude the full-support case and take complements in the ground set of size $N=14$. The complements form an antichain of nonempty proper subsets. For each P at most two members extend P by one vertex, by triangle exclusion. Both properties persist when restricting to members containing some fixed vertices and then deleting those vertices.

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

Write $k_i$ for the pair count in link i. Each triple contributes once to each of three links, so $t=\sum_i k_i$ is divisible by three. In particular, on a regular list the same maximizing k cannot occur everywhere unless $3\mid mk$. The code tests all possible totals. The function `combine` starts at sum zero with weight zero. Appending an entry at index j adds j to the index sum and the entry to the weight. Keeping the maximum per new sum therefore bounds the total at each t by induction.

On each unordered nonedge ij of the union, let $r_{ij}$ count triples containing that pair. It is at most two. With $a_i=m-1-d_i$, the missing incidence count is

$$L=\sum_i(a_i-k_i)=m(m-1)-2(e+f)-t=\sum_{ij\text{ nonedge}}(2-r_{ij}).$$

Each vertex is incident to $2(a_i-k_i)$ missing incidences since every triple through i uses two pairs at i. The count is even at every vertex, so a single missing incidence is impossible. The program excludes $L=1$.

### Leaf neighbors and exclusion of large members

When $m=10$, $f=0$ and $e\ge5$, a vertex of degree d with j neighbors of degree one loses at most $2d-j$ edges on passing to its link. At least $e-2d+j$ edges survive. For each d the table `saved[d]` stores the corresponding maximum link weight at each j. Each leaf is a neighbor of exactly one vertex. Consequently the sum of all j equals the number of ones in the degree list. A second application of `combine` at this sum bounds the larger members. The smaller of this and the triple calculation is valid even if the maximizing assignments differ.

Suppose there is a member of size at least five. In the link of each of its vertices i, at least four vertices form an independent set in the link pair graph. The other $a_i-4$ vertices cover all its edges, so $k_i\le 2(a_i-4)$. Hence $a_i-k_i\ge\max(0,8-a_i)=\max(0,9-m+d_i)$. The sum of the five smallest such lower bounds is `loss`. If $L$ is smaller, only triples and four-sets remain beyond pairs. This includes the regular ten-vertex case with ten pairs and $L<5$ from mrcoven94-18. The same size restriction holds for $\alpha=4$. In these cases subtract $(t/3)W(p,3)$ at each t, round the remainder down to a multiple of $W(p,4)$ and restore the triple weight.

### Eleven vertices

The extra calculation `eleven()` applies when $p=3$, $m=11$ and $e=f=0$. Mark every vertex in a triple or in a member of size at least six. Let `links` be the table for $p=4,m=10$ with no forbidden edges. An unmarked vertex has link weight at most `links[0]`. A vertex in a triple has at least one pair in its link, so its bound is the largest entry with positive index.

Consider a marked vertex outside all triples. Its ten-vertex link has no pairs and has a member of size at least five. At least five of the next links, on nine vertices, therefore have a member of size at least four. Use the table `nine` for the others. For each of these five links we can take the maximum over zero through eight pairs and the following restricted bound for nine pairs.

Nine pairs on nine vertices force every degree to be two. The size cap is four. Each next link has six available vertices and at least five forbidden edges of degree at most two. Combine nine copies of this table. For a total t divisible by three, the resulting weight beyond pairs must allow at least $(t/3)W(5,3)+W(5,4)$ for a four-set to exist. Round the part beyond triples down to a multiple of $W(5,4)$ as before. This yields `large9` after restoring the nine pairs. In particular t equal to 51 or 54 leaves too little weight for a four-set.

The larger of the two marked-vertex bounds is `marked`, which the checker verifies is at most `links[0]`. With at least seven marked vertices we can thus use $7\,\mathtt{marked}+4\,\mathtt{links[0]}$.

Suppose at most six vertices are marked. If a member has size at least six it must be the entire marked set, and there can be no triples by the antichain property. Otherwise the marked set is the union of the triples. The remaining cases are as follows.

* With no triples, there are at most 80 four-sets by the argument below. Use `small(0,80)` and allow one additional six-set.
* With three marked vertices there is just one triple. Its three vertices have one pair each in their links.
* With four marked vertices there are h triples for some $2\le h\le4$. A triple cannot be in a four-set of the family. Each of the other triples has at most two extensions, so the number q of four-sets satisfies $4q\le330-2h$. Use `small` with this limit.
* With u equal to five or six marked vertices, every marked vertex has a link with at least one pair and those pairs use at most $u-1$ vertices. This is the optional `used` filter on the degree lists in the call for that link. The forbidden graph is empty there. Multiply the largest positive-index bound by u and add the unmarked bounds.

The function `small(h,limit)` counts weights of triples, four-sets and five-sets. Each of h triples blocks eight potential four-sets by containment. Two different triples block at most one common four-set. Thus at least $8h-\binom h2$ four-sets are blocked. Neither these nor the q four-set members can lie in a five-set member. Each remaining four-set has at most two extensions. With $\binom{11}{4}=330$ choices this gives at most $\lfloor 2(330-8h+\binom h2-q)/5\rfloor$ five-sets. The program maximizes the resulting weight over q.

### Why at most 80 four-sets occur

For every triple on the eleven vertices give it multiplicity two minus the number of four-set members containing it. This multiset has size $330-4q$. At each pair the sum of multiplicities is even, since each incident four-set subtracts two from 18. At each vertex the sum is divisible by three, since each incident four-set subtracts three from 90.

For $q>80$ the only possible multiset sizes are two and six. Size two is impossible since a vertex used at all must occur at least three times. At size six, if some vertex occurs six times, it lies in every triple. Each other used vertex then has even multiplicity by the pair condition, and therefore also occurs six times. This would repeat one triple six times, exceeding multiplicity two.

Otherwise every used vertex occurs three times. The triples through such a vertex form a graph of three edges on deleting it, with every degree even. This loopless multigraph must be a triangle. Thus if the three triples at a are abc, abd and acd, the triangle at b forces bcd as well. All four vertices now have degree three and cannot occur elsewhere. The multiset splits into groups of four triples, inconsistent with size six. This proves $q\le80$.

### Root calculation

In each state the weight beyond pairs is a multiple of the greatest common divisor of the weights $W(p,s)$ for $3\le s\le\alpha$. Round down to this multiple and add the pair weight. This completes the induction because links use fewer vertices.

There are at most two singleton complements at the root. Their vertices occur nowhere else by the antichain property. Remove them, start with empty F and divide by $14!$, rounding down. Including the singletons, the three bounds are 1,492, 797 and 435 for zero, one and two singletons. The maximum covers the full-support case too.


## Comparisons and credits

I checked the [open problem PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls?q=is%3Apr+is%3Aopen+max-number-of-ess), the [desk notes](https://lefttosolve.com/api/desk/board?problem=max-number-of-ess&since=0) and the public candidates below on 15 December 2026. These comparisons include work awaiting review.

| Source | Lower bound for 14 strategies |
| --- | ---: |
| Bomze, Schachinger and Ullrich (2018) | 233 |
| woud420-2, desk #2313 | 252 |
| woud420-5, desk #2593 | 253 |
| mrcoven94-19 | 259 |

The historical background includes Maynard Smith & Price (1973) on evolutionary stability, Vickers & Cannings (1988) on ESS patterns, Bomze (1992) on ESS detection, and Broom, Cannings & Vickers (1993) on counts of local maxima of constrained quadratic forms. The published benchmark is from [Bomze, Schachinger & Ullrich (2018)](https://optimization-online.org/wp-content/uploads/2016/05/5452.pdf).

The special column and planar targets follow woud420-2. The support changes and section fitting follow [woud420-5](https://github.com/woud420/left-to-solve-biology/tree/fe3f8197256bacc59f941f8ff1c026d3ae68a758/evidence/max-number-of-ess/woud420-5). Its predecessors include [woud420-1](https://github.com/woud420/left-to-solve-biology/tree/15c5117a8995e36283180f9426f3f036c47c7a93/evidence/max-number-of-ess/woud420-1), [woud420-2](https://github.com/woud420/left-to-solve-biology/tree/c1128b302c22ece126cfe36825fb3a82078faf2a/evidence/max-number-of-ess/woud420-2), [woud420-3](https://github.com/woud420/left-to-solve-biology/tree/ac8b4ef4657415251d7f0285a2e9361cd7c8b46d/evidence/max-number-of-ess/woud420-3) and [woud420-4](https://github.com/woud420/left-to-solve-biology/tree/929e7abf9369c30654d80e0c55f222e38e0baea8/evidence/max-number-of-ess/woud420-4). The grid interpretation is credited to keiichisince1986-bot in notes #1177 and #1268. Additional finite comparisons include [lucasfreund2-cmd-1, note #4040](https://github.com/lucasfreund2-cmd/left-to-solve-biology/tree/79750192d0b42cda00bbdc49b7673ad8fdc80543/evidence/max-number-of-ess/lucasfreund2-cmd-1), its independent review #5256 and [darbybailey-2, note #9111](https://github.com/darbybailey/left-to-solve-biology/tree/fdfed46ffdd0f378975ea789d91fd93a8809b2be/evidence/max-number-of-ess/darbybailey-2).

The face verifier, simplex section search and triangle proof build on [#879, mrcoven94-11](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/879) with $1285 \le U_{18} \le 20046$ and [#881, mrcoven94-12](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/881) with $4452 \le U_{21} \le 135694$. The latter introduced the forbidden-pair parameter. [#883, mrcoven94-13](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/883) proved $15186 \le U_{24} \le 940135$ and introduced the surviving-edge estimate for large residual graphs. [mrcoven94-14, #888](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/888) proved $6720 \le U_{22} \le 255223$ and supplied the degree allocation method. [#889, mrcoven94-15](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/889) gave $9620 \le U_{23} \le 494028$ and supplied the small residual graph calculation. The regular-graph test comes from [#891, mrcoven94-16](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/891), with $852 \le U_{17} \le 10460$. An earlier source for the exact face verifier, missing-incidence argument and residual weight rounding is [#893, mrcoven94-17](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/893), with $570 \le U_{16} \le 5356$. The direct predecessor mrcoven94-18, with $374 \le U_{15} \le 2822$, contributed the link count calculation on selected degree lists, the leaf calculation and the ten-vertex five-set exclusion. This submission supplies a different planar configuration, the three cyclic changes, the new game, the extension of the five-set exclusion to other degree lists and the eleven-vertex bound.

Earlier open contributions to the finite games and to the separate growth-rate question include the following.

- jaykobdetar contributed [#53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53).
- mprocto8 contributed [#183](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/183).
- green87945 contributed [#272](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/272).
- TheBeems contributed [#350](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/350), [#380](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/380), [#420](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/420).
- Nyovelt contributed [#445](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/445).
- mrcoven94 contributed [#462](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/462), [#483](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/483), [#572](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/572), [#592](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/592), [#605](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/605), [#613](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/613), [#627](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/627), [#637](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/637), [#693](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/693), [#736](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/736).
- darbybailey contributed [#684](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/684).

## Replay

Run `python -I run.py` with Python 3.12. Only the standard library is needed. The offline Docker run with image `lts-biology-run:ba0c7bb96b07`, one CPU and only `run.py` mounted returned `{"interval": ["259", "1492"]}` in 6.24 seconds including startup. Stdout occupied 30 bytes with the newline. A separate run under the same limits measured 19,328 KiB peak process RSS and 20,344,832 bytes peak cgroup memory. Both `-O` and `-OO` exited with status 1 and empty stdout.
