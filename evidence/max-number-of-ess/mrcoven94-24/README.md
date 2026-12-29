# 112 certified ESSs for twelve strategies

For the [partnership game problem](https://lefttosolve.com/biology/p/max-number-of-ess), mrcoven94-24 gives

$$112 \le U_{12} \le 418.$$

A single symmetric integer game has 112 certified strict local maxima. This adds two to the 110 in woud420-5 and the twelve-strategy base of PR #684. The upper endpoint holds for every symmetric game on twelve strategies, including games with inactive payoff ties. It improves the bound of 452 in PR #881 and the support antichain bound of 924. The exact optimum remains open. This certificate makes no claim about the asymptotic rate.

## Construction

I started with the 110 masks in darbybailey's [PR #684](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/684), before the copy operation. A set uses bit i for strategy i, starting at zero. For each four-element mask H below, toggle the eight five-element extensions of H. The table gives one way to reproduce the final support list from that base.

| H | Indices | Removed | Added |
| ---: | --- | ---: | ---: |
| 1297 | 0, 4, 8, 10 | 4 | 4 |
| 2115 | 0, 1, 6, 11 | 4 | 4 |
| 1164 | 2, 3, 7, 10 | 4 | 4 |
| 586 | 1, 3, 6, 9 | 4 | 4 |
| 1608 | 3, 6, 9, 10 | 3 | 5 |

The first four moves keep the count at 110. In the last move the fifth indices 0, 1 and 2 are replaced by 4, 5, 7, 8 and 11. The new family retains 92 masks of the original 110. All matrix entries were fitted anew. The complete integer matrix and final masks are embedded in the verifier.

For discovery I initialized a four-row matrix G with the most negative eigendirections of the base game. I used a scaled copy of the remaining spectral part for a symmetric reward R. I searched through changes preserving the count, then looked for a four-set with just three extensions using the three indices of a set meeting every support. I fitted the signs of the four-column minors of G to give consistent alternating cofactors on the proposed supports. With a row of ones prepended to G to form C, I solved $C_S x_S=e_1$ and $C_S^T y=(Rx)_S$ on each support S with zero mass off S. Following woud420-5 and PR #909 I optimized G and R jointly to penalize shortfalls in active masses and inactive gaps $C_j^T y-(Rx)_j$. Rounding $10^5(R-10^6G^TG)$ gave the integer matrix. These numerical steps are only a search method. Each sign and equality needed for the certificate is proved anew in integer arithmetic.

## Exact lower endpoint

Run `python -I run.py` with Python 3.12. The verifier uses only integer arithmetic. It rejects disabled assertions, checks the order, symmetry and integrality of A, and checks that all masks are distinct, in range and of size five. Equal size and distinctness exclude containment.

For support S choose its last index b and let E have columns $e_i-e_b$ for the other indices. Writing $x=e_b+Eu$, the face stationarity system is

$$H u=E^T A e_b,\qquad H=-E^T A E.$$

Bareiss elimination on this augmented system gives the successive leading determinants of H as pivots. Indeed the entries at each step are bordered minors by the determinant identity for a two-row, two-column extension of the preceding leading block. The divisor is the preceding leading determinant, initially one. Every division is checked for zero remainder. Positive pivots imply positive definiteness by Sylvester's criterion. This proves uniqueness and strict negative curvature on the tangent space.

Back substitution with the right side scaled by $D=\det H$ gives the integral coordinates of $Du$ by Cramer's rule. The code reconstructs $z=Dx$, checks its sum D, positivity exactly on S, equal active entries of Az and strictly smaller inactive entries. The exact common payoff is $(Az)_b/D$.

Strict concavity gives a strict maximum on the face. A nearby point with outside mass t can be written $(1-t)p+tq$ with p on the face and q supported outside. The derivative of payoff at zero is $2(q^TAp-p^TAp)$, uniformly negative for p near x by the finite strict gaps. The quadratic coefficient is bounded on the product of simplices. Thus sufficiently small positive t lowers payoff from its value at p. This proves strict local maximality on the whole simplex.

An independent rational elimination on $(10^{14}J-A_{SS})u=\mathbf1$ with J the all-ones matrix gave positive pivots for all 112 supports. After normalizing u, the minimum positive mass exceeded $1064/10^6$ and the smallest outside payoff gap exceeded $908089/10^4$ in the integer matrix units. This supplementary check is separate from the submitted proof.

## Universal upper endpoint

The proof covers strict local maxima even with inactive ties. At a strict maximum in the relative interior of a face the quadratic form must be negative definite on its tangent space. Otherwise a stationary line there would be flat or curve upward. Strict concavity on that face rules out another local maximum anywhere on it. Supports therefore occur at most once and form an antichain. If there is a full support, the count is one.

### Triangle exclusion

At most two supports can be obtained by deleting one element from any fixed set T. To see this, put $Q(d)=d^TAd$. For two different strict maxima x and y, payoff along their segment has strict maxima at both ends, so $Q(y-x)>0$.

Suppose three maxima have supports given by three different facets of the simplex on T. On the sum-zero space over T, Q is negative definite on a codimension-one subspace by the first facet. It also has a positive direction. Consequently it has coordinates $s^2-\lVert u\rVert^2$. Use a common affine origin and order the three points by s, which separates them by the segment observation.

The displacements from the middle point to the other two have opposite s signs and each has $|s|>\lVert u\rVert$. Both are positive in the original coordinate missing from the middle support. Scale each by a positive factor to make that coordinate one. Their difference is tangent to the middle facet, yet its Q is positive by the triangle inequality. This contradicts negative definiteness.

### Counting with forbidden pairs

Exclude the full-support case and take complements in the ground set of size $N=12$. The complements form an antichain of nonempty proper subsets. For each P at most two members extend P by one vertex, by triangle exclusion. Both properties persist when restricting to members containing some fixed vertices and then deleting those vertices.

After deleting p fixed vertices, a residual member of size $1\le s<N-p$ receives weight

$$W(p,s)=N!\,s!/(p+s)!.$$

Initially every member weighs $N!$. For $s\ge2$, $W(p,s)=sW(p+1,s-1)$ allows counting the weight through the s vertices of the member.

Consider a residual family without singletons or empty sets on m available vertices. Each member must be independent in a given forbidden graph F with f edges and degree at most D. If additional forbidden edges are known, it is safe to retain just a subset. The code drops F entirely for $p<3$ or $m\ge9$. The tuple returned by `by_edges(p,m,f,D)` bounds total weight separately for each possible count e of two-element members. Impossible counts may be overestimated. If $m<2$ or $p\ge N-2$, only the empty family is possible.

The pairs form a graph G of maximum degree two by the extension property. Its edges are disjoint from F. Their weight is $eW(p,2)$. The union graph has degree cap $c=\min(m-1,D+2)$, reduced to $\min(m-1,2)$ for empty F. Thus $e\le m$, $e+f\le\binom m2$ and $2(e+f)\le cm$. Members of size at least three are independent in the union by the antichain property. Since their complements cover the edges of each graph, their sizes are at most

$$\alpha=\min\{N-1-p,\ m-\lceil e/2\rceil,\ m-\lceil f/D\rceil,\ m-\lceil(e+f)/c\rceil\}.$$

If $\alpha<3$ only the pair weight remains.

### Links and degree lists

For a vertex i of union degree d, take the larger members containing i, remove i and exclude its neighbors. The resulting link has $a=m-1-d$ available vertices and member sizes at least two. Every lost union edge meets a neighbor of i, including edges incident to i. At least $e-2d$ edges of G survive. When $D=2$ at least $f-2d$ edges of F survive as well. Retain the better of these two degree-two graphs, or zero edges if the estimates are negative. The union itself retains at least $e+f-cd$ edges of degree cap c. When this improves the edge count and $a\le5$ and $D=2$, use that estimate as well.

Inductively, the recursive tables with $p+1$ fixed vertices bound link weight for each number k of pairs in the link. Take the smaller bound at each k common to both tables when both estimates apply. The actual k must occur in each. This gives the row `options[d]`. Summing link weights counts each larger member with its proper weight by the vertex identity.

The union degrees sum to $2(e+f)$. Their total excess $\sum_i\max(0,d_i-2)$ is at most $2f$ since G supplies at most two per vertex. For $D=2$ it is also at most $2e$ by exchanging F and G. The function `degree_lists` enumerates all nonincreasing lists with these constraints. The next entry must be at least the ceiling of the remaining mean and at most the preceding entry, the remaining sum and two plus the unused excess budget. Allowing lists with no realizing graph is safe.

For each list the sum of row maxima is an upper bound. A list whose bound cannot raise the running maximum can be skipped. The largest degree cannot exceed the number of edges, and the nonisolated vertices must span enough possible edges. The program refines lists at $(p,m)=(3,9)$ and when $p=4,f=0,m\le8$. Otherwise it keeps the sum of row maxima. In a state with forbidden edges it also takes the minimum with the corresponding bound ignoring those edges, separately for each e.

### Divisibility and missing incidences

Write $k_i$ for the pair count in link i. Each triple contributes once to each of three links, so $t=\sum_i k_i$ is divisible by three. In particular, on a regular list the same maximizing k cannot occur everywhere unless $3\mid mk$. The code tests multiples of three, skipping totals whose unrefined bound cannot improve the current maximum. The function `combine` starts at sum zero with weight zero. Appending an entry at index j adds j to the index sum and the entry to the weight. Keeping the maximum per new sum therefore bounds the total at each t by induction.

On each unordered nonedge ij of the union, let $r_{ij}$ count triples containing that pair. It is at most two. With $a_i=m-1-d_i$, the missing incidence count is

$$L=\sum_i(a_i-k_i)=m(m-1)-2(e+f)-t=\sum_{ij\text{ nonedge}}(2-r_{ij}).$$

Each vertex is incident to $2(a_i-k_i)$ missing incidences since every triple through i uses two pairs at i. The count is even at every vertex, so a single missing incidence is impossible. The program excludes $L=1$. Also $2(a_i-k_i)\le L$ since every missing incidence has distinct endpoints.

### Leaf neighbors and exclusion of large members

When $m=9$, $f=0$ and $e\ge5$, a vertex of degree d with j neighbors of degree one loses at most $2d-j$ edges on passing to its link. At least $e-2d+j$ edges survive. For each d the table `saved[d]` stores the corresponding maximum link weight at each j. Each leaf is a neighbor of exactly one vertex. Consequently the sum of all j equals the number of ones in the degree list. A second application of `combine` at this sum bounds the larger members. The smaller of this and the triple calculation is valid even if the maximizing assignments differ.

Suppose there is a member of size at least five. In the link of each of its vertices i, at least four vertices form an independent set in the link pair graph. The other $a_i-4$ vertices cover all its edges, so $k_i\le 2(a_i-4)$. Hence $a_i-k_i\ge\max(0,8-a_i)=\max(0,9-m+d_i)$. The sum of the five smallest such lower bounds is `loss`. If $L$ is smaller, only triples and four-sets remain beyond pairs. This includes the regular ten-vertex case with ten pairs and $L<5$ from mrcoven94-18. The same size restriction holds for $\alpha=4$. In these cases subtract $(t/3)W(p,3)$ at each t, round the remainder down to a multiple of $W(p,4)$ and restore the triple weight.

For a member of size at least four the same argument requires $a_i-k_i\ge\max(0,6-a_i)$ at each of its vertices. If the four smallest requirements sum to more than L, or if $\alpha=3$, we can bound the weight beyond pairs by the triple weight alone.

### Four-set incidences on nine vertices

The function `four_sets` applies with $p=3,m=9,f=0$, six to eight pairs and no members of size above four. For vertex i with degree d and link pair count k, subtract $kW(4,2)$ from the link bound and divide by $W(4,3)$, rounding down. This bounds the number of four-sets through i. At total index t, `combine` gives a bound on their incidence sum. Divide by four to bound the number of four-sets.

We also count incidences only at degree-two vertices, assigning zero to the other $l$ vertices. Write B for the resulting bound. For each $1\le j\le4$, a four-set with i degree-two vertices falls short of j incidences by at most $\max(0,j-i)$. Thus for q four-sets,

$$jq\le B+\sum_{i=0}^{j-1}(j-i)\binom l{4-i}\binom{9-l}i.$$

Finally, for eight pairs and deficit two, suppose we can choose four four-sets. Each vertex lies in at most four chosen sets. Each also has $a_i-k_i\le1$ by the missing-incidence calculation. Clip incidence limits to four and replace entries with $k_i<7-d_i$ by zero since they cannot occur. A sum below 16 at index t rules out that choice, so at most three four-sets exist.

### Counting available four-sets

In the rest of the nine-vertex argument $p=3,m=9,f=0$. Write $h=t/3$ for the number of triple members, u for the number of degree-two vertices of G, and q for the number of four-set members. An available four-set contains neither a pair member nor a triple member. It may itself be a member.

Put $c_3=1$ if $e=u=3$ and zero otherwise. In that case G consists of a triangle and isolated vertices. The numbers of independent triples and independent four-sets in G are bounded above by

$$84-7e+u-c_3,\qquad 126-21e+5u+\binom e2-6c_3.$$

Indeed, subtract the sets containing each edge and add back the intersections for each pair of edges. The u intersecting pairs of edges each fit in one triple and six four-sets. A disjoint pair fits in just one four-set. The triangle correction subtracts the terms counted three times when G has just the three edges of a triangle. Omitting any further corrections gives upper bounds by inclusion-exclusion.

Each four-set member uses four independent triples that are not members, and each such triple has at most two extensions. Thus

$$q\le\left\lfloor(84-7e+u-c_3-h)/2\right\rfloor.$$

To bound the available four-sets, subtract the independent four-sets containing triple members. Each triple has six choices for a fourth point before excluding neighbors in G. Over all triple members, at most

$$M=\min\{3h\max_i d_i,14e-2u\}$$

choices are lost, by summing the three degrees of each triple and using $k_i\le 8-d_i$. Two triple members in one four-set have a common pair. The number of such overlaps is at most the number of pairs in exactly two triple members. This is at most $\lfloor 3h/2\rfloor-(h\bmod 2)$. Indeed the pairs in exactly one triple form a graph of even degrees. When h is odd there must be at least three such pairs. Consequently an upper bound on the number available is

$$F=126-21e+5u+\binom e2-6c_3-6h+M+\lfloor 3h/2\rfloor-(h\bmod 2).$$

Two corrections apply when $e=4$. For $u=3$ the graph on its nonisolated vertices is a path on five vertices or a triangle and an edge. The latter gives a further deduction of six in the independent four-set count. For $u=4$ the graph is a four-cycle, so subtract three from that count by including the four three-edge intersections and the one four-edge intersection.

For the path and the cycle, M also overcounts losses. Here $3h\max_i d_i$ may be smaller than $14e-2u$, so we explain how the correction is applied. For each vertex with two neighbors a and b, the degree sum counts the same forbidden fourth vertex twice in each of the $r_{ab}$ triples containing a and b. In the bound $14e-2u$, the slack from replacing $k_i$ by $8-d_i$ is

$$\sum_i d_i(8-d_i-k_i)=\sum_{ij\text{ nonedge}}(d_i+d_j)(2-r_{ij})/2.$$

On the path, each of the three neighbor pairs is distinct and has degree sum at least two. On the cycle, each of the two opposite pairs occurs twice and has degree sum four. This slack therefore pays for $2-r_{ab}$ at each occurrence. The improved bound on losses is $14e-2u-2u$. In addition, the loss is at most $6h$. For small h one must take the minimum after the correction.

For the triangle plus a disjoint edge the same numerical deduction of six comes from the independent four-set count. Moving it inside the minimum only weakens that deduction. This explains the common code for $e=4,u=3$.

### When nearly all triple extensions are used

A usable triple is independent in G and is not a member. Give it two slots and use one for each four-set member containing it. Let $q_i$ count four-set members through i. If i lies in $b_i$ usable triples, it has $2b_i-3q_i$ unused slots counted with incidence at i. At a pair the number of unused slots is even, since each four-set containing the pair uses two slots there.

Two small graph tests are implemented in `check_links`. On eight vertices, block a graph of seven edges of maximum degree two. The remaining edges can be covered exactly twice by distinct triangles only when the blocked graph is a seven-cycle with an isolated vertex. Indeed the graph has one path component, possibly a single vertex, and all other components are cycles. The loop enumerates every possible list of cycle lengths. For the second test block a 2-regular graph and two additional edges meeting each other. A double cover by distinct triangles is impossible. The cycle lengths are 8, 3 and 5, or 4 and 4. The test tries every center and pair of additional edges. Relabeling removes the need to permute each cycle. For both tests `double_cover` picks an edge with remaining demand d, tries all d-element subsets of its remaining triangles, subtracts their incidences and removes all triangles using an exhausted edge. A negative demand is impossible. Each branch exhausts at least one edge, and every solution takes one of these branches.

**No pairs and twenty triples.** Suppose $q=32$. All 128 slots are used. Then $3q_i=2(28-k_i)$, so every $k_i$ is 1, 4 or 7. They sum to 60, forcing eight sevens and one four. At each seven the triple members through i give a graph of seven blocked edges on the other eight vertices. Its remaining edges must be covered twice by the triangles from four-set members through i. By the first graph test its blocked edges form a seven-cycle. Thus i meets one other vertex in zero triples and every other vertex in two.

Let v be the vertex with $k_v=4$. Call two vertices zero partners if no triple member contains both. Write A for its four zero partners and B for the other four vertices. The link graph of v is a four-cycle on B. Within B the zero partnerships form a matching, since each vertex of A has v as its unique zero partner. At any vertex in B the seven-cycle therefore includes v, two other vertices of B and all four of A. The neighbors of v are exactly those two other vertices of B. Removing those three consecutive vertices leaves a path on A. Every three vertices of A contain an edge of this path.

There are no triple members inside A. To see this, the four B-pairs outside the matching occur eight times in total. Four uses are with v, and a triple in B would contain a matching pair. The other four uses are with A. The sixteen cross pairs between A and B have 32 uses, eight in triples with two vertices of B. Thus twelve triples use two vertices of A and one of B, exhausting all twelve uses of A-pairs.

Every opposite pair of the cycle on B together with v requires two four-set extensions, necessarily with A. This gives four members of type vABB. Every triple of type vAB is usable. Its 32 extension slots in total require twelve members of type vAAB after the eight uses in vABB. These exhaust $q_v=16$, leaving no vAAA. A triple in A can therefore be extended only within A, since each vertex of B blocks an internal pair of that triple by the path observation. One choice cannot fill two slots. Hence $q\le31$.

**Two adjacent pairs and twenty triples.** There are 51 usable triples. If $q=25$, exactly two slots are unused. By evenness at every pair, both belong to the same triple. Consider one of the six vertices outside the two pairs. Here $b_i=26-k_i$. If $k_i=8$, then $2b_i=36$ and no slot through i is unused by divisibility by three. Its link blocks a 2-regular graph plus the two adjacent pairs. The second graph test precludes the required double cover. Thus $k_i\le7$. At the vertices missing no slots, $26-k_i$ must be divisible by three, giving $k_i\le5$. At most three vertices miss slots. Adding the bounds for the three vertices of G of positive degree gives $\sum k_i\le3\cdot7+3\cdot5+7+7+6=56$, below 60. Hence $q\le24$.

**No pairs and twenty-one triples.** Here $F=30$. If $q=30$, every available four-set is a member. Equality requires exactly three pairs occurring once, forming a triangle on a set A, and exactly three pairs occurring zero times. For a zero pair xy and any third vertex z, the usable triple xyz has six possible fourth vertices. At most $r_{xz}+r_{yz}$ choices are blocked. Since at most two extensions are allowed, both counts must be two. Thus the zero pairs form a matching on the six vertices outside A. A itself must be a triple member, since otherwise at most three choices of a fourth vertex are blocked.

No four-set contains three or more triple members, since then the two-term inclusion-exclusion bound for their union would be strict. Thus every link graph of triples is triangle-free. Write B for the six vertices outside A. Each a in A has a link consisting of the edge on the other two vertices of A and a six-cycle on B. Indeed every vertex in B has degree two in this link and triangles are excluded. Matched vertices are opposite in this six-cycle. They cannot be adjacent, and a shared neighbor would leave at least three extensions of their triple with a.

The links at A account for the triple A and eighteen triples having one vertex in A. Take one of the two remaining triples T in B. It selects one vertex from each matched pair. In each six-cycle it therefore spans zero or two edges, as is seen by choosing one vertex from each opposite pair. But each pair of T occurs twice, once in T and once elsewhere. The other triple in B cannot share a pair with T. Indeed each vertex in B occurs in seven triples, six of them with a vertex of A. Thus the three cycles together must induce exactly three edges on T, contradicting parity. This proves $q\le29$.

### Members of size five and above

Let z count the distinct four-sets contained in members of size at least five. They are available and cannot be members themselves, so $q\le F-z$. For each such four-set take the link obtained by fixing those four vertices. At most two singleton members occur. If there are k, the remaining family uses at most $5-k$ vertices. The last check in `check_links` bounds

$$24\big(kW(7,1)+\max\mathtt{by\_edges}(7,5-k)\big)\le W(3,4)/3.$$

The factor 24 distributes weight exactly, since $24\binom s4 W(7,s-4)=W(3,s)$ for every $s\ge5$. Thus all members of size at least five together weigh at most $zW(3,4)/3$.

If $0<z<14$, only five-sets can contribute, as a six-set contains fifteen four-sets. Two distinct five-sets share at most one four-set. The first one, two, three or four five-sets therefore require at least 5, 9, 12 or 14 distinct four-sets respectively. This gives the smaller-case bound in `nine`. When z is zero the weight after triples is a multiple of $W(3,4)$. For $z<14$ only the first value of each range can maximize the bound. For $z\ge14$, writing Q for the upper bound on q, the expression $\min(F-z,Q)+z/3$ increases up to $F-Q$ and decreases thereafter. This gives the one additional candidate $\max(14,F-Q)$ if it is at most F. At these candidates the code adds the allowed weight for larger members to the four-set weight, maximizes over z, and retains the stronger of this estimate and the earlier bound.

### Root calculation

After maximizing over degree lists, the weight beyond pairs is rounded down to a multiple of the greatest common divisor of $W(p,s)$ for $3\le s\le\alpha$. The pair weight is added back. This proves the recursive bounds by induction since links have fewer vertices, and a call ignoring the forbidden graph at the same level does not call back into that state.

At the root there are at most two singletons, and their vertices cannot occur elsewhere. Remove them, divide the remaining weight bound by $12!$ and round down. Including the singleton counts, the bounds are 418, 242 and 134 for zero, one and two singletons respectively. The maximum also covers the case of full support.

## Comparisons and credits

On 15 December 2026 I checked the [31 open problem PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls?q=is%3Apr+is%3Aopen+max-number-of-ess) through #909, the [available desk feed](https://lefttosolve.com/api/desk/board?problem=max-number-of-ess&since=0) through #10262 and the public problem branches of woud420, darbybailey and lucasfreund2-cmd. The desk endpoint returned the latest 30 notes. Earlier snapshots brought the total checked to 45 distinct notes. For older candidates I used the linked branch versions and PRs. I found no matching or better twelve-strategy endpoint in these sources. This comparison includes work still under review.

| Source | Lower bound at 12 |
| --- | ---: |
| [Bomze, Schachinger and Ullrich (2018), Table 1](https://optimization-online.org/wp-content/uploads/2016/05/5452.pdf) | 105 |
| woud420-2 | 108 |
| woud420-5 | 110 |
| darbybailey-1, base of PR #684 | 110 |
| mrcoven94-24 | 112 |

A single copy of a strategy in the eleven-strategy list of woud420-5 gives at most $73+35=108$ by counting incidences. For products of smaller examples, use the component counts $1,2,3,4,6,9,14,20,30,50,73$ for sizes one through eleven. Maximizing over all partitions of twelve into at least two parts gives 100 at ten plus two. These comparisons apply to the indicated families.

The published finite table ends at 24. For comparison at 26 and 27, deleting two cells or one cell from the supports of [PR #53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53) leaves at best 33,840 or 51,840 respectively. In its family of 80,640 supports each cell occurs 28,800 times, and the largest two-cell incidence is 10,800 for different rows and columns, as discussed in PR #909. The largest single-index incidence in PR #907 is 9,600, giving 32,280 by copying one strategy. This submission certifies only the twelve-strategy dimension.

The historical background includes Maynard Smith & Price (1973) on evolutionary stability, Vickers & Cannings (1988) on ESS patterns, Bomze (1992) on ESS detection, and Broom, Cannings & Vickers (1993) on counts of local maxima of constrained quadratic forms.

The search builds on the base in #684, the special column of woud420-2 and the support changes and section fitting of [woud420-5](https://github.com/woud420/left-to-solve-biology/tree/fe3f8197256bacc59f941f8ff1c026d3ae68a758/evidence/max-number-of-ess/woud420-5). Its predecessors include [woud420-1](https://github.com/woud420/left-to-solve-biology/tree/15c5117a8995e36283180f9426f3f036c47c7a93/evidence/max-number-of-ess/woud420-1), [woud420-2](https://github.com/woud420/left-to-solve-biology/tree/c1128b302c22ece126cfe36825fb3a82078faf2a/evidence/max-number-of-ess/woud420-2), [woud420-3](https://github.com/woud420/left-to-solve-biology/tree/ac8b4ef4657415251d7f0285a2e9361cd7c8b46d/evidence/max-number-of-ess/woud420-3) and [woud420-4](https://github.com/woud420/left-to-solve-biology/tree/929e7abf9369c30654d80e0c55f222e38e0baea8/evidence/max-number-of-ess/woud420-4). The grid interpretation is credited to keiichisince1986-bot in notes #1177 and #1268. Additional finite comparisons include [lucasfreund2-cmd-1, note #4040](https://github.com/lucasfreund2-cmd/left-to-solve-biology/tree/79750192d0b42cda00bbdc49b7673ad8fdc80543/evidence/max-number-of-ess/lucasfreund2-cmd-1), its independent review #5256 and [darbybailey-2, note #9111](https://github.com/darbybailey/left-to-solve-biology/tree/fdfed46ffdd0f378975ea789d91fd93a8809b2be/evidence/max-number-of-ess/darbybailey-2).

The face verifier, simplex section search and triangle proof build on [#879, mrcoven94-11](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/879) with $1285 \le U_{18} \le 20046$ and [#881, mrcoven94-12](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/881) with $4452 \le U_{21} \le 135694$. The latter introduced the forbidden-pair parameter. [#883, mrcoven94-13](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/883) proved $15186 \le U_{24} \le 940135$ and introduced the surviving-edge estimate for large residual graphs. [mrcoven94-14, #888](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/888) proved $6720 \le U_{22} \le 255223$ and supplied the degree allocation method. [#889, mrcoven94-15](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/889) gave $9620 \le U_{23} \le 494028$ and supplied the small residual graph calculation. The regular-graph test comes from [#891, mrcoven94-16](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/891), with $852 \le U_{17} \le 10460$. An earlier source for the exact face verifier, missing-incidence argument and residual weight rounding is [#893, mrcoven94-17](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/893), with $570 \le U_{16} \le 5356$. [#896, mrcoven94-18](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/896), with $374 \le U_{15} \le 2822$, contributed the link count calculation on selected degree lists, the leaf calculation and the ten-vertex five-set exclusion. The earlier submission [#899, mrcoven94-19](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/899), with $259 \le U_{14} \le 1492$, provided the planar search approach, verifier, extension of five-set exclusion and most of the general upper-bound proof above. The earlier submission [#903, mrcoven94-20](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/903), with $1992 \le U_{19} \le 37022$, provided the exact verifier and the four-set calculation on thirteen vertices with no pair members. The earlier submission [#905, mrcoven94-21](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/905), with $3000 \le U_{20} \le 68741$, supplied the pair-link calculation on thirteen vertices, the integer checker and much of the general proof adapted here. Its special case for 44 triples depends on the weights at order 20. [#907, mrcoven94-22](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/907), with $22680 \le U_{25} \le 1800920$, supplied the exact verifier and the missing-incidence refinement from the 28-triple argument. [#909, mrcoven94-23](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/909), with $167 \le U_{13} \le 790$, supplied the search method, face verifier, four-set incidence calculation and much of the general upper-bound proof. Here the new restrictions count available four-sets on nine vertices and exclude three cases close to saturation.

Earlier open contributions to the finite games and to the separate growth-rate question include the following.

- jaykobdetar contributed [#53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53).
- mprocto8 contributed [#183](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/183).
- green87945 contributed [#272](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/272).
- TheBeems contributed [#350](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/350), [#380](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/380), [#420](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/420).
- Nyovelt contributed [#445](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/445).
- mrcoven94 contributed [#462](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/462), [#483](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/483), [#572](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/572), [#592](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/592), [#605](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/605), [#613](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/613), [#627](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/627), [#637](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/637), [#693](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/693), [#736](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/736).
- darbybailey contributed [#684](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/684).

## Replay

Run `python -I run.py` with Python 3.12. The official image `lts-biology-run:ba0c7bb96b07` ran with one CPU, 2 GiB, no network, a read-only filesystem and only `run.py` mounted. Its sole stdout line was `{"interval": ["112", "418"]}` (29 bytes including newline), matching `claim.json`. Three direct Docker launches took 1.392, 1.306 and 0.867 seconds including startup. In a separate timing run inside the same image, three fresh isolated Python 3.12.16 processes took 0.230, 0.207 and 0.195 seconds. Peak child RSS was 11,392 KiB and peak cgroup memory was 12,300,288 bytes including the measuring process. Both `-O` and `-OO` exited with status 1 and empty stdout.
