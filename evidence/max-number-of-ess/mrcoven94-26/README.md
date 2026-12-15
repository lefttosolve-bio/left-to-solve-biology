# At most 116 ESSs for ten strategies

For the finite [partnership game problem](https://lefttosolve.com/biology/p/max-number-of-ess), mrcoven94-26 certifies

$$50 \le U_{10} \le 116.$$

The improvement is the universal upper endpoint. The earlier comparison in [PR #881](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/881) was 132 and the antichain bound is 252. A geometric restriction on cycles of missing pairs gives the reduction. It also limits how often smaller members of the complement family can block every extension of a four-set.

The lower endpoint reproduces the game in [Bomze, Schachinger and Ullrich, Table 1](https://optimization-online.org/wp-content/uploads/2016/05/5452.pdf), published in Mathematics of Operations Research 43 (2018), 651–674. The optimum remains open. There is no claim of a new lower bound or a change to the asymptotic growth rate.

## The cyclic game

Arrange the strategies on a ten-cycle. At cyclic distances zero through five the payoffs are respectively 0, 13, 19, 25, 7 and 5. The verifier checks symmetry and integrality, tests all 1,023 nonempty supports and finds exactly 50 strict local maxima, all on four strategies.

For support S choose its last index b and let E have columns $e_i-e_b$ for the other indices. Writing $x=e_b+Eu$, the face stationarity system is

$$H u=E^T A e_b,\qquad H=-E^T A E.$$

Bareiss elimination on this augmented system gives the successive leading determinants of H as pivots. Indeed the entries at each step are bordered minors by the determinant identity for a two-row, two-column extension of the preceding leading block. The divisor is the preceding leading determinant, initially one. Every division is checked for zero remainder. Positive pivots imply positive definiteness by Sylvester's criterion. This proves uniqueness and strict negative curvature on the tangent space.

Back substitution with the right side scaled by $D=\det H$ gives the integral coordinates of $Du$ by Cramer's rule. The code reconstructs $z=Dx$, checks its sum D, positivity exactly on S, equal active entries of Az and strictly smaller inactive entries. The exact common payoff is $(Az)_b/D$.

Strict concavity gives a strict maximum on the face. A nearby point with outside mass t can be written $(1-t)p+tq$ with p on the face and q supported outside. The derivative of payoff at zero is $2(q^TAp-p^TAp)$, uniformly negative for p near x by the finite strict gaps. The quadratic coefficient is bounded on the product of simplices. Thus sufficiently small positive t lowers payoff from its value at p. This proves strict local maximality on the whole simplex.

The scan is exhaustive. At a strict local maximum in the relative interior of its supporting face, stationarity is necessary and any tangent line must have strictly negative curvature. A nonpositive pivot therefore rules out that support. For a singleton the empty determinant is one. With all pivots positive there is only one stationary point on the affine hull. A nonpositive active coordinate rules out that exact support. A strictly greater outside payoff supplies an improving direction. After these rejections, the verifier asserts strict outside gaps on every remaining candidate, so no unresolved tie is counted or silently discarded.

As a separate check, rational elimination of $(100J-A_{SS})u=\mathbf1$, with J all ones, had positive pivots on each of these 50 supports. Normalizing u gave minimum active mass $119/4612$ and minimum inactive gap $3/140$ in matrix units.

## Universal upper endpoint

The proof covers strict local maxima even with inactive ties. At a strict maximum in the relative interior of a face the quadratic form must be negative definite on its tangent space. Otherwise a stationary line there would be flat or curve upward. Strict concavity on that face rules out another local maximum anywhere on it. Supports therefore occur at most once and form an antichain. If there is a full support, the count is one.

### Triangle exclusion

At most two supports can be obtained by deleting one element from any fixed set T. To see this, put $Q(d)=d^TAd$. For two different strict maxima x and y, payoff along their segment has strict maxima at both ends, so $Q(y-x)>0$.

Suppose three maxima have supports given by three different facets of the simplex on T. On the sum-zero space over T, Q is negative definite on a codimension-one subspace by the first facet. It also has a positive direction. Consequently it has coordinates $s^2-\lVert u\rVert^2$. Use a common affine origin and order the three points by s, which separates them by the segment observation.

The displacements from the middle point to the other two have opposite s signs and each has $|s|>\lVert u\rVert$. Both are positive in the original coordinate missing from the middle support. Scale each by a positive factor to make that coordinate one. Their difference is tangent to the middle facet, yet its Q is positive by the triangle inequality. This contradicts negative definiteness.

### A singleton forces a forest

Use the complements of the supports. A link at P retains members containing P and removes P from them. The corresponding points remain strict maxima on the simplex excluding P. The antichain and the bound of two one-element extensions therefore hold in every link. In particular its pair members form a graph of maximum degree two.

**Lemma.** If a link has a singleton, its pair graph has no cycle. This also holds for any subfamily retaining the singleton.

Let x be the point missing just coordinate b on this restricted simplex. Every pair member avoids b. If any exists, the segment observation gives a positive direction for Q. On the tangent space with coordinate b zero the form is negative definite. Completing the square gives $Q=s^2-\|u\|^2$ with s a positive multiple of displacement in coordinate b. Thus displacements between distinct maxima have $|s|>\|u\|$, and x comes first in the strict ordering by coordinate b.

Suppose a cycle exists. Choose its earliest edge ij in that ordering of points and write y for its maximum. Its two neighbors on the cycle give later points missing i but containing j, and missing j but containing i. The displacements to them from y both satisfy $s>\|u\|$. In coordinates i,j one has entries $(0,+)$ and the other $(+,0)$. A positive combination D of them can therefore match the i,j entries of $x-y$ exactly. The triangle inequality gives $s(D)>\|u(D)\|$. Also $y-x$ satisfies the same strict inequality. Consequently $Q(D+y-x)>0$, yet that vector is tangent to the face of y since its i,j entries vanish. This contradiction proves the lemma.

In particular, if at least one pair member contains v, the triples containing v give a forest after removing v. The pair members containing v supply the singletons for this application. We may then discard those singletons while retaining the forest bound.

### Bounding families containing small members

We work with complements of the supports in the ten-element ground set, excluding the full-support case. This gives an antichain of nonempty proper subsets. Each set P has at most two one-element extensions in the family by triangle exclusion. The two properties persist in any link, obtained by retaining members containing a fixed set and removing that set from them.

Write $N=10$. After fixing p vertices give a residual member of size s the weight

$$W(p,s)=N!s!/(p+s)!.$$

At the root every member weighs $N!$. For $s\ge2$ the identity $W(p,s)=sW(p+1,s-1)$ lets us count its weight by summing over vertex links.

On m available vertices suppose there are no empty or singleton members, and every member avoids containing any edge of a forbidden graph with f edges and maximum degree at most two. For each possible count e of two-element members, the entry at index e of `by_edges(p,m,f)` bounds total weight. Impossible cases may be overestimated. With fewer than two available vertices or $p\ge N-2$ there is no room for a member. We may discard the forbidden graph for a weaker bound, as done for $m\ge9$ or $p<2$. Elsewhere the code also takes the minimum with the corresponding bound ignoring this graph, separately at every index.

The pair members form another graph of maximum degree at most two by the extension property. Its edges are disjoint from the forbidden graph. Their union has degree cap $D=\min(m-1,4)$, reduced to $\min(m-1,2)$ if $f=0$. Thus $e\le m$ and $e+f\le\min(\binom m2,\lfloor Dm/2\rfloor)$. The pairs weigh $eW(p,2)$. By incomparability every larger member is independent in the union. Its complement among available vertices covers each graph and the union, so its size is at most

$$\alpha=\min(N-1-p,m-\lceil e/2\rceil,m-\lceil f/2\rceil,m-\lceil(e+f)/D\rceil).$$

If $\alpha<3$ we are finished with this state. Otherwise take the link of the larger members at a vertex of union degree d, deleting its neighbors as well. It has $m-1-d$ available vertices and no singleton. Every edge lost meets a neighbor, so at most $2d$ edges are lost from either graph. Keep $\max(0,e-2d,f-2d)$ edges of whichever supplies more. The recursive table now bounds link weight at each possible link pair count.

The union degrees sum to $2(e+f)$. The sum of their excesses above two is at most $2\min(e,f)$ since either graph contributes at most two per vertex. The recursion `degree_lists` tries all nonincreasing lists with these constraints. Each next degree is at least the ceiling of the remaining average and at most the previous degree, remaining sum and two plus the remaining excess budget. Reject lists where the maximum exceeds the edge count or the nonisolated vertices cannot span that many edges. For every other list, summing the link maxima bounds the weight beyond pairs. Lists unable to increase the best value can be skipped.

When f is zero and d is positive, the vertex belongs to an actual pair member. The lemma bounds the pair count of its link by $\max(0,m-2-d)$. Truncating the row at that index preserves every realizable case. No truncation is made on the strength of forbidden edges alone.

When $f=0$ and $m\ge6$ we refine this sum. The function `combine` computes the best sum of entries for each sum t of indices, starting at zero and adding one table at a time. Each triple contributes three link pairs, so only multiples of three matter. Every nonedge has two slots for triple extensions. At a vertex i of degree d with k triples, exactly $2(m-1-d-k)$ incident slots are unused. A single unused slot globally would give two vertices with odd unused counts, so $m(m-1)-2(e+f)-t=1$ is impossible. When $\alpha=4$, subtract $(t/3)W(p,3)$, round down to a multiple of $W(p,4)$ and restore the triple weight. This completes the induction on the link tables.

The root has at most two singleton members. Remove any singletons and their vertices before applying the table. Without singletons use positive indices of the root table to handle at least one pair. In the remaining cases, for c triple members the ten vertex links have a total of $3c$ pairs. For $c\ge5$ combine ten copies of the row for $(p,m,f)=(1,9,0)$ and use multiples of three starting at 15. For three or four triples, use all nonincreasing lists with sum $3c$ and entries at most c. The two largest entries sum to at most $c+2$ since at most two triples contain both vertices. Divide the resulting weight bounds by $10!$ and round down.

| Case | Upper bound |
| --- | ---: |
| A singleton | 67 |
| No singleton, at least one pair | 115 |
| No smaller members, three triples | 116 |
| No smaller members, four triples | 115 |
| No smaller members, at least five triples | 116 |

## The remaining cases

Let c, a, t and q count members of sizes three through six, respectively. There are no smaller members, $0\le c\le2$ and r members have size at least seven. The extension limit gives $4a\le2\binom{10}{3}$ and $5t\le2\binom{10}{4}$, so $a\le60$ and $t\le84$.

### How many subsets are unavailable?

Call a four-set or five-set blocked if it contains a member of size three or four, including equality. Write D and B for the two blocked counts. Each triple blocks seven four-sets and two distinct triples overlap on at most one four-set. Thus

$$D\ge D_0=a+7c-\binom c2.$$

The four-set members alone block at least $4a$ five-sets. Each has six extensions and shares a triple with at most four others. Subtracting at most $2a$ overlapping pairs proves the estimate. We now count additional five-sets containing triples and no four-set member.

One triple C lies in 21 five-sets. For each pair in C, the four-set members containing that pair give a forest on the seven vertices outside C, by the singleton supplied by C in the pair link. Thus at most 18 four-set members meet C in two vertices. Each blocks just one of these 21 five-sets. This gives at least $\max(3,21-a)$ additional sets.

For two triples there are at least 36 five-sets containing one or both, since their overlap is at most six. If the triples share at most one vertex there are at least 41, of which at most 36 can contain four-set members by the preceding argument. If they share a pair, the link there has two singletons and at most five edges on the other six vertices. The four other pairs in the triples each give at most six edges. Hence there are at most $2\cdot5+4\cdot6=34$ incidences of a triple and a four-set member meeting it in two vertices. This leaves at least two additional sets.

Also at most nine four-set members can meet both triples in two vertices each. For disjoint triples the nine choices come from one pair in each. For intersection one, either the four-set omits the common vertex and is forced, or it contains that vertex and one of two others on each side. Each of these four three-element choices has at most two extensions. For intersection two, write the triples as 123 and 124. At most five four-set members contain 12. Otherwise they must contain 134 or 234, giving at most four more. Thus at most $a+9$ five-sets containing a triple can contain four-set members.

We need one further refinement. Let l count triples in exactly one four-set member. The overlap deduction for the four-set members is at most $(4a-l)/2$, so their five-set extensions number at least $4a+l/2$. For every pair in a triple member, the forest above, if it has an edge, has at least two leaves. Each leaf gives a triple counted by l, and one such triple can occur for at most three pairs. For one triple member, if all three forests have edges, $l\ge2$, adding one to the three extra blocked sets already proved. If any forest has no edge, at most twelve four-set members meet the triple in two vertices, leaving at least nine additional blocked sets. For two triple members sharing a pair, all five forests having edges gives $3l\ge10$, so $l/2\ge2$ in addition to the two extra sets. Any empty forest decreases the incidence bound of 34 by at least six. The other intersection cases already give at least five additional sets. Hence

$$B\ge B_0=4a+\begin{cases}0&c=0,\\ \max(4,21-a)&c=1,\\ \max(4,27-a)&c=2.\end{cases}$$

### Counting members of size at least seven

Write Z for the number of distinct six-subsets of the r larger members. The five-set members forbid at least $5t-(5t-u)/2$ six-sets, where u counts four-sets in exactly one five-set member. This follows by subtracting all overlaps, one for each four-set in two five-set members. Neither the Z sets nor the q six-set members can contain a five-set member. These two classes are disjoint by incomparability. Thus

$$q+Z\le K=210-(5t+u)/2.$$

There are $252-B-t$ five-sets that are neither blocked nor members. For each such P let k count its one-element extensions to six-set members, so $0\le k\le2$. Their sum is $6q$. In its link retain only members coming from the r larger members. Let m be the number of vertices used by these residual members. These are precisely the vertices extending P to one of the Z sets. Hence $\sum m=6Z$ and $m\le5-k$.

Let L be the residual weight at P multiplied by $5!/10!$. These L sum to r by $\binom s5 5!W(5,s-5)=10!$. The program checks $21L\le m$ using the table for five fixed vertices. If k is positive, the original link has a singleton, so its pair graph has at most $m-1$ edges for positive m. On these truncated rows for $m\le4$ the program checks $28L\le m$. Both bounds are automatic for $m<2$. In particular $21L\le5,3,2$ for $k=0,1,2$ respectively, hence $21L\le5-3k/2$.

Let w count only the five-sets with $k=0$ and $m>0$. For these, $28L\le4m/3\le m+5/3$. Summation gives

$$21r\le6Z,\qquad 28r\le6Z+5w/3,\qquad 21r\le5(252-B-t)-9q.$$

In particular $q+r\le K$. A five-subset of a larger member can also occur in a six-set member. Only the w sets with no such extension will be discarded below.

### Forests at four-sets

For each four-set P let h be its number of extensions to five-set members. Let u count the four-sets with $h=1$. Then $h\le2$, exactly $(5t+u)/2$ have positive h, and this is at most $210-D$. In particular $u\equiv t\pmod 2$ and $0\le u\le5t$.

Consider the graph at P whose edges extend P to six-set members. Among the six potential vertices discard extensions to blocked five-sets, five-set members and the w five-sets. The first two classes are unusable by incomparability and the last by the definition of w. On the remaining vertices the graph has degree at most two. For positive h the singleton lemma makes it a forest, saving one edge whenever at least one vertex remains. Let z count exceptions with positive h and no vertices left. Summing over P counts every six-set member fifteen times. Each discarded five-set is counted at its five four-subsets. We obtain

$$15q\le1260-5(t+B+w)-(5t+u)/2+z.$$

Each exception discards at least four extensions beyond its h members. The D blocked four-sets are never exceptions, and their six extensions are all blocked. Hence $4z\le5(B+w)-6D$.

For another estimate, set aside at most u exceptions with $h=1$. Each remaining exception has four discarded extensions beyond its two members. At most $5w$ of these incidences come from larger members. Count the extensions containing a four-set member next. Such a four-set member and P share a triple H. Fix H and let j be its number of extensions to four-set members. Only $j=1,2$ matter. In the link at H the five-set members give a forest on $7-j$ vertices. The degree at vertex v is precisely h for $P=H\cup\{v\}$. A forest with an edge and maximum degree two has at least two degree-one vertices and at most $5-j$ degree-two vertices. There are at most $2u$ such nonempty forests with positive j, because each degree-one occurrence belongs to a four-set counted by u and each such four-set has just four triples. Each forest accounts for at most $j(5-j)\le6$ incidences with $h=2$, giving at most $12u$ altogether.

Finally the blocked five-sets containing no four-set member number at most $B-4a$. Each contains a triple, so at least two of its four-subsets are blocked. It contributes at most three incidences at exceptions. Consequently

$$4(z-u)\le 5w+12u+3(B-4a).$$

### Finite exclusion

Substitute both estimates for z in the inequality for $15q$ and multiply by four. The coefficient of w is then $-20+5=-15$. The right side decreases with B and does not increase with D, so we can use $B_0$ and $D_0$. This gives

$$60q+15w\le M=4(1260-5(t+B_0))-10t-2u+
\min(5B_0-6D_0,16u+3(B_0-4a)).$$

Write $F=252-B_0-t$. From $28r\le6(K-q)+5w/3$ we have $14(q+r)\le11q+3K+5w/6$. Substitution of the bound on q leaves a nonpositive coefficient of w. Also $21(q+r)\le12q+5F$. Therefore

$$840(q+r)\le11M+180K,\qquad 1260(q+r)\le12M+300F.$$

To reach 117 we would need $q+r\ge117-c-a-t$, called `left` in the code. The loop in `upper` checks every c, a and t in range. In each case $F\ge0$ is necessary. The variable `k` now denotes $420-5t$, so $2K=k-u$. The limits $u\le5t$, $(5t+u)/2\le210-D_0$ and $K\ge\mathtt{left}$ give the first three terms in `cap`.

The minimum in M gives two branches, both necessary for each inequality. On the first branch the right sides decrease by 112 and 24 respectively per unit increase in u. This gives the last two terms in `cap`. On the second branch M increases by 14 per unit, so both right sides increase. It suffices to check this branch at the largest nonnegative u of the right parity within the cap. At least one inequality fails in every remaining case. This proves the upper endpoint.

## Comparisons and credits

I checked 829 open PR titles and descriptions on 15 December 2026, with [33 problem matches through #914](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls?q=is%3Apr+is%3Aopen+max-number-of-ess), and compared the candidate writeups. I also checked the [desk feed](https://lefttosolve.com/api/desk/board?problem=max-number-of-ess&since=0) and available earlier snapshots, 47 distinct notes through #10289, and the listed branches of woud420, darbybailey and lucasfreund2-cmd. The feed is limited to 30 recent notes per response. I found no smaller ten-strategy upper bound in these sources. This is a comparison against identifiable results, including candidates awaiting review.

The published tables end at 24. PR #684 addresses 13 strategies. For comparison at 26 and 27, deleting two cells or one cell from the support family of #53 leaves at most 33,840 or 51,840 respectively, as discussed in #907 and #909. I did not certify a strict improvement on those counts. The new result here concerns only ten strategies.

The immediate predecessor [#914, mrcoven94-25](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/914) gave $74\le U_{11}\le217$. Its exact face verifier, geometric argument for the triangle exclusion, weighted link tables and counting of blocked extensions are adapted here. Its saturated nine-vertex argument motivated the use of local incidence deficits. The new forest lemma uses the positions of the maxima as well as their supports.

Related lower-bound searches use the special column of woud420-2 and the support changes and section fitting of [woud420-5](https://github.com/woud420/left-to-solve-biology/tree/fe3f8197256bacc59f941f8ff1c026d3ae68a758/evidence/max-number-of-ess/woud420-5). Its predecessors include [woud420-1](https://github.com/woud420/left-to-solve-biology/tree/15c5117a8995e36283180f9426f3f036c47c7a93/evidence/max-number-of-ess/woud420-1), [woud420-2](https://github.com/woud420/left-to-solve-biology/tree/c1128b302c22ece126cfe36825fb3a82078faf2a/evidence/max-number-of-ess/woud420-2), [woud420-3](https://github.com/woud420/left-to-solve-biology/tree/ac8b4ef4657415251d7f0285a2e9361cd7c8b46d/evidence/max-number-of-ess/woud420-3) and [woud420-4](https://github.com/woud420/left-to-solve-biology/tree/929e7abf9369c30654d80e0c55f222e38e0baea8/evidence/max-number-of-ess/woud420-4). The grid interpretation is credited to keiichisince1986-bot in notes #1177 and #1268. Additional finite comparisons include [lucasfreund2-cmd-1, note #4040](https://github.com/lucasfreund2-cmd/left-to-solve-biology/tree/79750192d0b42cda00bbdc49b7673ad8fdc80543/evidence/max-number-of-ess/lucasfreund2-cmd-1), its independent review #5256 and [darbybailey-2, note #9111](https://github.com/darbybailey/left-to-solve-biology/tree/fdfed46ffdd0f378975ea789d91fd93a8809b2be/evidence/max-number-of-ess/darbybailey-2).

The earlier sequence of face verifiers, simplex section searches and triangle arguments builds on [#879, mrcoven94-11](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/879) with $1285 \le U_{18} \le 20046$ and [#881, mrcoven94-12](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/881) with $4452 \le U_{21} \le 135694$. The latter introduced the forbidden-pair parameter. [#883, mrcoven94-13](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/883) proved $15186 \le U_{24} \le 940135$ and introduced the surviving-edge estimate for large residual graphs. [mrcoven94-14, #888](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/888) proved $6720 \le U_{22} \le 255223$ and supplied the degree allocation method. [#889, mrcoven94-15](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/889) gave $9620 \le U_{23} \le 494028$ and supplied the small residual graph calculation. The regular-graph test comes from [#891, mrcoven94-16](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/891), with $852 \le U_{17} \le 10460$. An earlier source for the exact face verifier, missing-incidence argument and residual weight rounding is [#893, mrcoven94-17](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/893), with $570 \le U_{16} \le 5356$. [#896, mrcoven94-18](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/896), with $374 \le U_{15} \le 2822$, contributed the link count calculation on selected degree lists, the leaf calculation and the ten-vertex five-set exclusion. The earlier submission [#899, mrcoven94-19](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/899), with $259 \le U_{14} \le 1492$, provided the planar search approach, verifier, extension of five-set exclusion and most of the general upper-bound proof above. The earlier submission [#903, mrcoven94-20](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/903), with $1992 \le U_{19} \le 37022$, provided the exact verifier and the four-set calculation on thirteen vertices with no pair members. The earlier submission [#905, mrcoven94-21](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/905), with $3000 \le U_{20} \le 68741$, supplied the pair-link calculation on thirteen vertices, the integer checker and much of the general proof adapted here. Its special case for 44 triples depends on the weights at order 20. [#907, mrcoven94-22](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/907), with $22680 \le U_{25} \le 1800920$, supplied the exact verifier and the missing-incidence refinement from the 28-triple argument. [#909, mrcoven94-23](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/909), with $167 \le U_{13} \le 790$, supplied the search method, face verifier, four-set incidence calculation and much of the general upper-bound proof. The earlier submission [#911, mrcoven94-24](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/911), with $112 \le U_{12} \le 418$, supplied the implementation of the exact face test, degree tables, seven-cycle test, the saturated twenty-triple exclusion and portions of the exposition.

Earlier open contributions to the finite games and to the separate growth-rate question include the following.

- jaykobdetar contributed [#53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53).
- mprocto8 contributed [#183](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/183).
- green87945 contributed [#272](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/272).
- TheBeems contributed [#350](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/350), [#380](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/380), [#420](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/420).
- Nyovelt contributed [#445](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/445).
- mrcoven94 contributed [#462](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/462), [#483](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/483), [#572](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/572), [#592](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/592), [#605](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/605), [#613](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/613), [#627](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/627), [#637](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/637), [#693](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/693), [#736](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/736).
- darbybailey contributed [#684](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/684).

## Replay

Run `python -I run.py` with Python 3.12. The verifier reads no input files and uses integer arithmetic throughout. In the offline image `lts-biology-run:ba0c7bb96b07` with one CPU, a read-only filesystem, no network and only `run.py` mounted, the final ordinary replay took 0.74 seconds including launch. The single stdout line was `{"interval": ["50", "116"]}` (28 bytes with newline). A separate replay measured 10,624 KiB peak process RSS and 11,317,248 bytes peak cgroup memory. Both `-O` and `-OO` exited with code 1 and empty stdout.
