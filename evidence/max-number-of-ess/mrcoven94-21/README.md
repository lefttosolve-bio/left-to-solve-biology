# Bounds for 20 strategies

For the [partnership game problem](https://lefttosolve.com/biology/p/max-number-of-ess) the certified interval is

$$3000 \le U_{20} \le 68741.$$

The contribution is the universal upper bound. Sperner gives 184,756. Applying the thirteen-vertex count only to residual families without pairs gave 69,649 in my calculation. The refinement below handles families with pairs as well. In particular, it accounts for an isolated vertex that survives in certain links.

The lower endpoint reproduces woud420-1. I did not find a certified improvement. A search over simplex sections gave candidate families of more than 3,000 vertices, but fitting the symmetric reward left violations of strict outside payoff inequalities. None of those candidates enter the count. The exact optimum and asymptotic growth rate remain open.

## Signed grid

Use index $4j+i$ for row $0\le i<4$ and column $0\le j<5$. Write $s=(1,1,1,1,-1)$ and $d=(2,2,2,2,3)$. The integer matrix from woud420-1 has entries

$$A_{4j+i,4b+a}=d_j[i=a][j=b]-20\big(4[j=b]+s_js_b(4[i=a]-1)\big).$$

To find supports, impose column sums one and signed row sums $3/4$. Choose eight indices, set the rest to zero, and solve the five column and first three row equations. Keep nonsingular choices with positive masses. Dividing by five gives simplex coordinates for the section. The actual stationary probabilities for the game are computed separately below. The verifier embeds all 3,000 proposed masks with bit i for index i, so it needs no discovery code.

## Exact lower endpoint

Run `python -I run.py` with Python 3.12. The verifier uses only integer arithmetic. It rejects disabled assertions, checks the order, symmetry and integrality of A, and checks that all masks are distinct, in range and of size eight. Equal size and distinctness exclude containment.

For support S choose its last index b and let E have columns $e_i-e_b$ for the other indices. Writing $x=e_b+Eu$, the face stationarity system is

$$H u=E^T A e_b,\qquad H=-E^T A E.$$

Bareiss elimination on this augmented system gives the successive leading determinants of H as pivots. Indeed the entries at each step are bordered minors by the determinant identity for a two-row, two-column extension of the preceding leading block. The divisor is the preceding leading determinant, initially one. Every division is checked for zero remainder. Positive pivots imply positive definiteness by Sylvester's criterion. This proves uniqueness and strict negative curvature on the tangent space.

Back substitution with the right side scaled by $D=\det H$ gives the integral coordinates of $Du$ by Cramer's rule. The code reconstructs $z=Dx$, checks its sum D, positivity exactly on S, equal active entries of Az and strictly smaller inactive entries. The exact common payoff is $(Az)_b/D$.

Strict concavity gives a strict maximum on the face. A nearby point with outside mass t can be written $(1-t)p+tq$ with p on the face and q supported outside. The derivative of payoff at zero is $2(q^TAp-p^TAp)$, uniformly negative for p near x by the finite strict gaps. The quadratic coefficient is bounded on the product of simplices. Thus sufficiently small positive t lowers payoff from its value at p. This proves strict local maximality on the whole simplex.

For an independent check I solved $(10^{18}J-A_{SS})u=\mathbf1$ with Fraction arithmetic, where J is all ones. All pivots were positive. After normalizing by the sum of the coordinates, every active mass exceeded $43103/10^6$ and every inactive payoff gap exceeded $72/1000$ in the integer matrix's units.

## Universal upper endpoint

The proof covers strict local maxima even with inactive ties. At a strict maximum in the relative interior of a face the quadratic form must be negative definite on its tangent space. Otherwise a stationary line there would be flat or curve upward. Strict concavity on that face rules out another local maximum anywhere on it. Supports therefore occur at most once and form an antichain. If there is a full support, the count is one.

### Triangle exclusion

At most two supports can be obtained by deleting one element from any fixed set T. To see this, put $Q(d)=d^TAd$. For two different strict maxima x and y, payoff along their segment has strict maxima at both ends, so $Q(y-x)>0$.

Suppose three maxima have supports given by three different facets of the simplex on T. On the sum-zero space over T, Q is negative definite on a codimension-one subspace by the first facet. It also has a positive direction. Consequently it has coordinates $s^2-\lVert u\rVert^2$. Use a common affine origin and order the three points by s, which separates them by the segment observation.

The displacements from the middle point to the other two have opposite s signs and each has $|s|>\lVert u\rVert$. Both are positive in the original coordinate missing from the middle support. Scale each by a positive factor to make that coordinate one. Their difference is tangent to the middle facet, yet its Q is positive by the triangle inequality. This contradicts negative definiteness.

### Counting with forbidden pairs

Exclude the full-support case and take complements in the ground set of size $N=20$. The complements form an antichain of nonempty proper subsets. For each P at most two members extend P by one vertex, by triangle exclusion. Both properties persist when restricting to members containing some fixed vertices and then deleting those vertices.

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

For each list the sum of row maxima is an upper bound. A list whose bound cannot raise the running maximum can be skipped. The program refines all remaining regular lists, and also nonregular lists when $D=2$ and $m\le10$. Otherwise it keeps the sum of row maxima, except for the separate thirteen-vertex calculation below.

### Divisibility and missing incidences

Write $k_i$ for the pair count in link i. Each triple contributes once to each of three links, so $t=\sum_i k_i$ is divisible by three. In particular, on a regular list the same maximizing k cannot occur everywhere unless $3\mid mk$. The code tests all possible totals. The function `combine` starts at sum zero with weight zero. Appending an entry at index j adds j to the index sum and the entry to the weight. Keeping the maximum per new sum therefore bounds the total at each t by induction. For repeated identical tables, `repeat` divides the count into two nearly equal parts and combines their cached results. This gives the same maximum because every assignment splits between these parts. The functions `prefix` and `merged` reuse the calculation on an initial segment of the degree list.

On each unordered nonedge ij of the union, let $r_{ij}$ count triples containing that pair. It is at most two. With $a_i=m-1-d_i$, the missing incidence count is

$$L=\sum_i(a_i-k_i)=m(m-1)-2(e+f)-t=\sum_{ij\text{ nonedge}}(2-r_{ij}).$$

Each vertex is incident to $2(a_i-k_i)$ missing incidences since every triple through i uses two pairs at i. The count is even at every vertex, so a single missing incidence is impossible. The program excludes $L=1$.

### Leaf neighbors and exclusion of large members

When $m=10$, $f=0$ and $e\ge5$, a vertex of degree d with j neighbors of degree one loses at most $2d-j$ edges on passing to its link. At least $e-2d+j$ edges survive. For each d the table `saved[d]` stores the corresponding maximum link weight at each j. Each leaf is a neighbor of exactly one vertex. Consequently the sum of all j equals the number of ones in the degree list. A second application of `combine` at this sum bounds the larger members. The smaller of this and the triple calculation is valid even if the maximizing assignments differ.

Suppose there is a member of size at least five. In the link of each of its vertices i, at least four vertices form an independent set in the link pair graph. The other $a_i-4$ vertices cover all its edges, so $k_i\le 2(a_i-4)$. Hence $a_i-k_i\ge\max(0,8-a_i)=\max(0,9-m+d_i)$. The sum of the five smallest such lower bounds is `loss`. If $L$ is smaller, only triples and four-sets remain beyond pairs. This includes the regular ten-vertex case with ten pairs and $L<5$ from mrcoven94-18. The same size restriction holds for $\alpha=4$. In these cases subtract $(t/3)W(p,3)$ at each t, round the remainder down to a multiple of $W(p,4)$ and restore the triple weight.

The same reasoning for a member of size at least four gives $a_i-k_i\ge\max(0,6-a_i)$ for each of its vertices. If the sum of the four smallest requirements exceeds L, only triples remain beyond pairs. When $L=0$, only vertices with $d_i\le m-7$ can be in a four-set. If there are just four such vertices, there can be at most one four-set.

### Counting through independent four-sets

For $p=7,m=13,f=0$ the code uses a separate calculation on every degree list that can raise the bound. Let t now denote the number of triples. A pair outside G has at most two triple extensions, so $3t\le156-2e$. The ordinary sum of link bounds at index $3t$ remains valid. We also derive a second estimate at each t.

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

For each free T take members properly containing T and remove T. There are at most two singletons. If there are k, removing them leaves at most $j-k$ available vertices. Bound the remainder by `by_edges(11,j-k)` with no forbidden edges. Add the singleton weight and multiply by 24, then maximize over k to obtain `rest[j]`. This factor distributes the original weight exactly over four-sets, since $\binom s4\,24W(11,s-4)=W(7,s)$ for $s>4$.

Write B for `rest[3]` and C for `cost`, the maximum of the ceilings of $(\mathtt{rest}[j]-B)/(2j-6)$ for $4\le j\le9$. The checker verifies that the first four entries are at most B and that $6C\le3B/4$. Thus each free T contributes at most $B+C(D_T+E_T)$. On summing, the term $6CZ$ is absorbed by the reduction $3BZ/4$ in the free count. The weight of all members of size at least five is bounded above by

$$FB+C\big(55(156-2e-3t)+3t\big).$$

It is also at most $F\cdot\mathtt{rest}[9]$ by the checked maximum. Add the triple and four-set weights to the smaller bound. Both expressions after this addition increase with q since each unit increase gains $W(7,4)$ and loses at most `rest[9]`, which is strictly smaller. We can therefore substitute the upper limit for q. Taking the smaller of this bound and the ordinary link bound at each t, then the largest result over t, proves the refinement.

### Twelve pairs and 44 triples

The routine `saturated` treats $e=12,t=44$. Every nonedge has two triple extensions since $3t=156-2e$. Each link at a vertex of degree d therefore has $12-d$ available vertices and $12-d$ pairs. Measure link weight beyond these pairs in units of $B'=W(8,3)$. Summing those weights counts all members beyond triples exactly. Add $44W(7,3)$ for the triples. The calling function adds the original pairs.

For degree d and j leaf neighbors, `link(d,j)` in the code bounds the weight beyond link pairs, in the original units, using the $12-2d+j$ surviving edges as before. Write $H(d,j)$ for this bound divided by $B'$.

Consider a degree-two vertex i. In its link the ten pairs form a 2-regular graph. Retain eight forbidden edges from G. The forbidden graph has maximum degree two and degree sum 16. Its possible counts of vertices of degree two, one and zero are $(8,0,2),(7,2,1),(6,4,0)$. These become the counts of degrees four, three and two in the union. Its 18 edges leave 27 nonedges, so the number $q_i$ of link triples is at most 18.

For $q_i<18$ the code verifies a weight bound beyond pairs of $18-(18-q_i)/12$ units. It sums the next links at index $3q_i$ for each degree list. At union degree d the next link has $9-d$ available vertices and at least $10-2d$ surviving edges from the 2-regular graph.

If $q_i=18$, the deficit in this link is zero. By four-set exclusion only vertices of union degree at most three can occur in any member of size at least four. There are at most four such vertices, so at most one four-set and no larger member. Its weight is $W(8,4)=B'/3$. Call the case with $q_i=18$ and a four-set exceptional. The bound is $J=18+1/3$ for an exceptional link and at most 18 otherwise.

The original degree sum 24 on thirteen vertices leaves two possibilities.

1. **One isolate and twelve vertices of degree two.** The isolate survives in every degree-two link, so that the eight forbidden edges there have an isolate. At most three vertices have union degree below four. No link at a degree-two vertex is exceptional. If the sum of $18-q_i$ over these twelve links is at least six, their combined weight beyond pairs is at most $216-1/2$. Use $H(0,0)$ for the isolate. Otherwise their weight is at most 216 and the part of it beyond link triples is at most five units. Every original member of size at least five through the isolate occurs through at least four other vertices with identical link weight per occurrence. Hence at most $5/4$ units beyond triples occur in the isolate's link. That link has twelve forbidden edges and twelve pairs, so at most $2(66-24)/3=28$ triples.
2. **Two leaves and eleven vertices of degree two.** If the leaves are adjacent, both survive in every degree-two link. They have degree at most one in its retained forbidden graph. Any exceptional four-set must then contain both, which contradicts their original edge. Use $11\cdot18+2H(1,1)$. If the leaves have distinct degree-two neighbors use $9J+2H(2,1)+2H(1,0)$. If they share a neighbor, use $H(2,2)$ for that neighbor and $2H(1,0)$ for the leaves. Of the remaining ten vertices, at most nine can be exceptional. Indeed both leaves survive in each of their links, so the unique four-set in an exceptional link must contain both leaves. Its original five-set cannot contain their common neighbor. If all ten were exceptional, each would belong to exactly one five-set, with both leaves and two other vertices among the ten. This would partition ten into triples. Thus $9J+18$ bounds the contribution of these ten vertices.

Taking the largest of the five bounds covers every case. The units in this argument are used for explanation only. The code checks the estimates by integer arithmetic.

### Root calculation

In each state the weight beyond pairs is a multiple of the greatest common divisor of the weights $W(p,s)$ for $3\le s\le\alpha$. Round down to this multiple and add the pair weight. This completes the induction because links use fewer vertices.

There are at most two singleton complements at the root. Their vertices occur nowhere else by the antichain property. Remove them, start with empty F and divide by $20!$, rounding down. Including the singletons, the three bounds are 68,741, 37,410 and 19,416 for zero, one and two singletons. The maximum covers the full-support case too.


## Comparisons and credits

I checked the [open problem PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls?q=is%3Apr+is%3Aopen+max-number-of-ess), the [desk notes](https://lefttosolve.com/api/desk/board?problem=max-number-of-ess&since=0) and the public candidates below on 15 December 2026. These comparisons include work awaiting review.

For 20 strategies the published benchmark is 2,560. PR #272 uses a 2,700-support intermediate game. The strongest public lower bound I found is 3,000 by woud420-1, desk #2166. The table in woud420-5, desk #2593, omits dimension 20.

The historical background includes Maynard Smith & Price (1973) on evolutionary stability, Vickers & Cannings (1988) on ESS patterns, Bomze (1992) on ESS detection, and Broom, Cannings & Vickers (1993) on counts of local maxima of constrained quadratic forms. The published benchmark is from [Bomze, Schachinger & Ullrich (2018)](https://optimization-online.org/wp-content/uploads/2016/05/5452.pdf).

The exploratory searches used the special column of woud420-2 and the support changes and section fitting of [woud420-5](https://github.com/woud420/left-to-solve-biology/tree/fe3f8197256bacc59f941f8ff1c026d3ae68a758/evidence/max-number-of-ess/woud420-5). Its predecessors include [woud420-1](https://github.com/woud420/left-to-solve-biology/tree/15c5117a8995e36283180f9426f3f036c47c7a93/evidence/max-number-of-ess/woud420-1), [woud420-2](https://github.com/woud420/left-to-solve-biology/tree/c1128b302c22ece126cfe36825fb3a82078faf2a/evidence/max-number-of-ess/woud420-2), [woud420-3](https://github.com/woud420/left-to-solve-biology/tree/ac8b4ef4657415251d7f0285a2e9361cd7c8b46d/evidence/max-number-of-ess/woud420-3) and [woud420-4](https://github.com/woud420/left-to-solve-biology/tree/929e7abf9369c30654d80e0c55f222e38e0baea8/evidence/max-number-of-ess/woud420-4). The grid interpretation is credited to keiichisince1986-bot in notes #1177 and #1268. Additional finite comparisons include [lucasfreund2-cmd-1, note #4040](https://github.com/lucasfreund2-cmd/left-to-solve-biology/tree/79750192d0b42cda00bbdc49b7673ad8fdc80543/evidence/max-number-of-ess/lucasfreund2-cmd-1), its independent review #5256 and [darbybailey-2, note #9111](https://github.com/darbybailey/left-to-solve-biology/tree/fdfed46ffdd0f378975ea789d91fd93a8809b2be/evidence/max-number-of-ess/darbybailey-2).

The face verifier, simplex section search and triangle proof build on [#879, mrcoven94-11](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/879) with $1285 \le U_{18} \le 20046$ and [#881, mrcoven94-12](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/881) with $4452 \le U_{21} \le 135694$. The latter introduced the forbidden-pair parameter. [#883, mrcoven94-13](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/883) proved $15186 \le U_{24} \le 940135$ and introduced the surviving-edge estimate for large residual graphs. [mrcoven94-14, #888](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/888) proved $6720 \le U_{22} \le 255223$ and supplied the degree allocation method. [#889, mrcoven94-15](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/889) gave $9620 \le U_{23} \le 494028$ and supplied the small residual graph calculation. The regular-graph test comes from [#891, mrcoven94-16](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/891), with $852 \le U_{17} \le 10460$. An earlier source for the exact face verifier, missing-incidence argument and residual weight rounding is [#893, mrcoven94-17](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/893), with $570 \le U_{16} \le 5356$. [#896, mrcoven94-18](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/896), with $374 \le U_{15} \le 2822$, contributed the link count calculation on selected degree lists, the leaf calculation and the ten-vertex five-set exclusion. The direct predecessor [#899, mrcoven94-19](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/899), with $259 \le U_{14} \le 1492$, provided the planar search approach, verifier, extension of five-set exclusion and most of the general upper-bound proof above. The direct predecessor [#903, mrcoven94-20](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/903), with $1992 \le U_{19} \le 37022$, provided the exact verifier and the four-set calculation on thirteen vertices with no pair members. The present extension permits pair members and adds the isolate test.

Earlier open contributions to the finite games and to the separate growth-rate question include the following.

- jaykobdetar contributed [#53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53).
- mprocto8 contributed [#183](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/183).
- green87945 contributed [#272](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/272).
- TheBeems contributed [#350](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/350), [#380](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/380), [#420](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/420).
- Nyovelt contributed [#445](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/445).
- mrcoven94 contributed [#462](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/462), [#483](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/483), [#572](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/572), [#592](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/592), [#605](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/605), [#613](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/613), [#627](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/627), [#637](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/637), [#693](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/693), [#736](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/736).
- darbybailey contributed [#684](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/684).

## Replay

Run `python -I run.py` with Python 3.12. The offline run in `lts-biology-run:ba0c7bb96b07` mounted only `run.py` and used one CPU. It took 9.32 seconds including startup and returned `{"interval": ["3000", "68741"]}` in 32 bytes including the newline. A second run measured 66,748 KiB peak process RSS and 68,968,448 bytes peak cgroup memory. Both `-O` and `-OO` exited with status 1 and empty stdout.
