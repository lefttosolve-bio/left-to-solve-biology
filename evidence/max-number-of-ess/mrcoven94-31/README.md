# Bounds for 29 strategies

Let $U_{29}$ be the maximum number of strict local maxima of $x^TAx$ on the probability simplex for a symmetric matrix of order 29, as in the [finite ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess). The certificate gives

$$109{,}440 \le U_{29}\le 18{,}021{,}006.$$

An explicit integer game has exactly 109,440 maxima. The upper bound holds for every real symmetric matrix, including games with ties at inactive strategies. It cuts the Sperner bound $\binom{29}{14}=77{,}558{,}760$ by 76.76 percent. The unrestricted optimum and the asymptotic growth rate remain open.

The lower construction splits one strategy of the four by seven grid. For the upper bound we count the first and last appearances of subsets in an ordered family. A separation argument makes those counts pay for the full weight of each member. On seventeen vertices we also use how often each pair occurs in triples.

## A game with a repeated cell

Number the cells of a four by seven grid by $4c+r$ from zero, and put strategy 28 at the same cell $(3,6)$ as strategy 27. For $M=10^6$, set

$$A_{ij}=[i=j]-M([r_i=r_j]+[c_i=c_j]),$$

where brackets are indicators. The diagonal indicator tests strategy indices. For masses $x$ with row totals $R$ and column totals $C$, the objective is

$$x^TAx=\|x\|^2-M(\|R\|^2+\|C\|^2).$$

At a local maximum, take the feasible derivative toward $y$ uniform on indices 0 through 27 and zero at 28. Since $(y-x)^TAx\le0$,

$$M\left(\sum_r(R_r-1/4)^2+\sum_c(C_c-1/7)^2\right)
\le \|x\|^2-y^Tx\le1.$$

Each margin is within $1/1000$ of its uniform value. Draw an edge between the row and column of each active strategy. Both copies cannot be active, since transferring mass between them preserves all margins and has strictly positive curvature. Likewise a cycle is impossible, using alternating signs around the cycle. Each such direction is feasible for small steps of either sign.

All vertices are used. Any connected component with $a$ rows and $b$ columns has equal total mass on both sides, so $|a/4-b/7|\le 11/1000<1/28$. Hence $7a=4b$ and the component is the whole graph. The support is a tree with ten edges. At least four columns have degree one. Two such columns on the same row would need $2(1/7-1/1000)>1/4+1/1000$ mass there. Thus each row has one singleton column and the other three columns each have degree two. Contracting these three columns after removing the singleton leaves gives a tree on four rows.

The verifier chooses three distinct row pairs covering all four rows. This gives all 16 trees, since a triangle would leave one row uncovered. The seven column masks are the three pairs and the four singletons. Pick one mask for the final column, and if it includes bit 3 also allow replacing that bit by bit 4 for the extra strategy. This gives 112 original and 40 additional representatives. All six remaining masks are different. The adjacent transpositions of these six columns generate their permutations and the code checks they preserve every matrix entry. They transport stationary points, inactive inequalities and tangent forms together. The verifier expands the orbits into distinct masks with ten set bits and checks the count

$$112\cdot6!+40\cdot6!=80{,}640+28{,}800=109{,}440.$$

### Exact face verification

On each representative support $S$, choose the last active index $b$ and let $E$ have columns $e_i-e_b$ for the other active indices. A stationary point $x=e_b+Eu$ satisfies

$$Hu=E^TAe_b,\qquad H=-E^TAE.$$

Bareiss elimination on the augmented matrix gives the successive leading determinants of $H$ as pivots. This follows by the bordered minor identity, which expresses each updated entry as a two by two determinant divided by the preceding leading minor, initially one. By symmetry only the upper triangle and the extra column need updating. Every division checks the remainder. All pivots are positive, so Sylvester's criterion implies strict concavity on the face and uniqueness of the stationary point.

Back substitution recovers $z=(\det H)x$ in integers. The code checks the sum, exact positive support, equality of active entries of $Az$ and strict inequality below them at all inactive entries. For sufficiency write a nearby point with outside mass $t$ as $(1-t)p+tq$ with $p$ on the face near $x$ and $q$ supported outside. The derivative at zero is $2(q^TAp-p^TAp)$, uniformly negative for $p$ near $x$ by the strict gaps. The quadratic coefficient is uniformly bounded. Small positive $t$ lowers payoff relative to $p$, and strict concavity handles the face itself. Together with the support classification, this proves equality for the displayed game.

## Geometry for the upper bound

Now $A$ is arbitrary and symmetric. Write $Q(v)=v^TAv$. On the support face of a strict local maximum the first derivative in every tangent direction is zero and $Q$ is negative definite on that tangent space. Otherwise there is a flat or upward curving line. Strict concavity on the face precludes any other local maximum there, even on its boundary. Thus supports are unique and incomparable. For distinct maxima $x,y$ we also have $Q(y-x)>0$, since a quadratic with strict local maxima at both ends of a segment must curve upward.

Use the complements of supports as members of an antichain. A link at $P$ keeps members containing $P$ and removes $P$ from each. The points are still strict maxima on the simplex with the coordinates of $P$ fixed to zero. Taking subfamilies is always allowed. Restricting the available vertices for missing sets does not require any more coordinates to be fixed to zero.

### Ordering and separation

Call a family ordered if the points can be ordered so every nonempty positive combination of forward displacements has positive $Q$. This property passes to subfamilies and links since the same displacements are used. A singleton member makes the family ordered. Indeed, if there is another point, $Q$ on the sum-zero space has a positive direction and is negative definite on the codimension-one subspace tangent to that singleton's facet. Completing the square gives coordinates $Q=s^2-\|u\|^2$. Use a common origin and order by $s$. For every forward difference $s>\|u\|$, a condition preserved by positive combinations. Families of size at most one need no comparison.

Fix an interior point $y$ in the order, with missing set $S$. Every other point $x$ has positive total mass on $S$ by incomparability. Restrict $x-y$ to $S$ and divide by that mass to get a probability vector. The convex hull of the earlier vectors is disjoint from that of the later vectors. Otherwise subtract the earlier convex combination of the full normalized displacements from the later one. The result has positive $Q$ by the order, yet vanishes on $S$ and is tangent at $y$.

Strictly separate the two compact convex hulls, for example by the perpendicular bisector of a shortest segment joining them. Since the vectors have sum one, absorb the threshold into the linear functional. It is positive on earlier vectors and negative on later ones. Partition $S$ into $B,C$ by putting positive coefficients in $B$, negative coefficients in $C$ and assigning zeros arbitrarily. Both parts are nonempty. No earlier member contains $B$ and no later member contains $C$. At the first point take $B$ empty, $C=S$, and at the last take the reverse, using incomparability.

In particular singletons must be endpoints. Every link has at most two singleton members, so linking at one vertex shows the graph of pair members has maximum degree two. An interior pair has one vertex entering, absent from all earlier members, and one leaving, absent from all later members. If there is a singleton, reverse the order if necessary to put it first. The earliest edge of a hypothetical cycle is interior, but a later adjacent edge uses its leaving vertex. Thus the pair graph is a forest in that case.

## Counting by weight

Put $N=29$. At depth $p=|P|$ assign each residual member of size $s$ the integer weight

$$W(p,s)=\frac{N!\,s!}{(p+s)!},\qquad 1\le s<N-p.$$

Initially every member has weight $N!$. The identity $sW(p+1,s-1)=W(p,s)$ counts its weight by summing over all its vertex links. Similarly $2\binom{s}{2}W(p+2,s-2)=W(p,s)$ for $s\ge3$.

The tables count members of size at least two on $m$ available vertices. Entry $e$ bounds total weight given exactly $e$ pair members. Only realizable cases need to be covered. For $m<2$ or $p\ge N-2$ the weight is zero. Otherwise we include $eW(p,2)$ directly. All recursive links increase $p$ and decrease $m$.

### The ordered table and first and last occurrences

In `ordered(p,m,b)` we have an order as above and $b$ singleton witnesses on separate vertices outside the $m$ available ones. The witnesses participate in the order but are uncounted. The pair graph has at most $m$ edges, or $m-1$ with a witness. At most $2-b$ pairs occupy endpoints. Select $h=\max(0,e+b-2)$ interior pairs.

Start with the $k=m-h$ vertices that do not enter at a selected pair. Process selected pairs in order, replacing the leaving vertex by the entering one. No vertex enters twice or leaves twice, and if it does both it enters first. Thus every replacement is possible. Every member of size at least three is contained in the current set of $k$ vertices at its position. It cannot contain a future entering vertex or a past leaving vertex. Its size is at most $L=\min(k,N-p-1)$.

For each $r$-subset record its first and its last occurrence as a subset of a member in the order. For $r\ge2$ the number of distinct subsets that can occur within larger members is bounded by

$$D_r=\binom{k}{r}+h\binom{k-1}{r-1}.$$

The first term counts the initial possibilities, and each exchange adds only subsets containing its entering vertex. This bounds both first and last occurrences available to larger members. For $r=1$ use $D_1=m-h=k$, since the selected pairs already use $h$ distinct first occurrences and $h$ distinct last occurrences.

Consider a member of size $s\ge3$ with partition $B,C$ from separation. All its $r$-subsets containing $B$ occur for the first time here. All containing $C$ occur for the last time here. If $a=\min(|B|,|C|)$ this accounts for

$$U(s,a,r)=\binom{s-a}{r-a}+\binom{a}{r-(s-a)}$$

occurrences, with out-of-range coefficients zero. First and last are counted separately even if they coincide.

For $1\le r\le\lfloor L/2\rfloor$ the program constructs nonnegative integer prices $t_r$. It explicitly checks, for every $3\le s\le L$ and $0\le a\le\lfloor s/2\rfloor$,

$$\sum_r t_r U(s,a,r)\ge 2W(p,s).$$

Descending in $r$, it covers any remaining deficits for sizes $2r$ and $2r+1$ by ceiling division. Since each kind of occurrence is used at most once per subset, the total beyond pairs is at most $\sum_r D_rt_r$. The two occurrence types cancel the factor two in the checked inequalities. This pays the full weight of each member even if only one of its vertices entered at an exchange.

The ordered table also applies a vertex bound. At a vertex of pair degree $g$, the link of larger members avoids the $g$ neighbors. The incident pairs supply $g$ singleton witnesses. The order passes down even if $g=0$, so the score is the maximum entry of `ordered(p+1,m-1-g,g)`. Sum these scores by the degree calculation below, taking the smaller of this bound and the occurrence bound.

### Forbidden edges and joint degrees

The table `general(p,m,f)` assumes no order. A graph $F$ of $f$ forbidden edges has maximum degree two. No member contains such an edge. We may forget $F$ and do so outside $p=13,14$. The actual pairs form a graph $G$ disjoint from $F$, so $e\le\min(m,\binom m2-f)$. If $m<3$, or $m=3$ with any edge of either graph, or $p=N-3$, no larger member is possible.

For a vertex with degrees $g$ in $G$ and $j$ in $F$, take the link of the larger members. Delete its neighbors in both graphs from the available list, leaving $m-1-g-j$ vertices. For $g>0$ use the ordered table with $g$ witnesses. For $g=0$ at least $e-2j$ edges of $G$ and $f-2j$ edges of $F$ survive, since every removed edge meets one of the $j$ neighbors. Surviving actual pairs are forbidden by incomparability. Use the general table retaining $\max(0,e-2j,f-2j)$ forbidden edges from the better graph. Maximize each child table over its pair count to get the score $B_{gj}$.

If $u$ vertices have actual degree two then the numbers of vertices of degrees zero, one and two are $m-2e+u$, $2e-2u$ and $u$. We have $\max(0,2e-m)\le u\le e$. A nonempty forest has at least two leaves, reducing the upper endpoint to $e-1$. The same reduction applies to any simple graph with one or two edges.

For integers $r,d$ with $d>0$ put $H_g=\max_j(dB_{gj}-rj)$ over the allowed range $0\le j\le\min(f,2,m-1-g)$. Since the forbidden degrees sum to $2f$, the weight beyond pairs is bounded by

$$\left\lfloor\frac{(m-2e)H_0+2eH_1+u(H_0-2H_1+H_2)+2fr}{d}\right\rfloor.$$

Take the larger endpoint value in $u$. The function `allocation` tries zero and every chord slope within each score row for $r/d$ and takes the smallest bound. Each choice is valid separately. The ordered table uses $f=0$ and the same degree calculation.

## Two refinements at depth 12 on seventeen vertices

Write $w_s=W(12,s)$. Here $w_3=w_2/5$ and $w_4=w_2/20$. Both extreme pair counts admit total weight at most $158w_2/5$.

### Seventeen pair members

With $e=17$ every vertex has degree two. Its larger members give an ordered link on 14 vertices with two witnesses. Let $X$ be this table at depth 13. If a vertex belongs to a member of size at least four, its link contains a member of size at least three. The exchange size bound $14-e'\ge3$ then restricts the link pair count $e'$ to at most 11, instead of 13.

With no such vertices there are at most $\lfloor17\cdot13/3\rfloor=73$ triples. With exactly four such vertices at most one four-set is possible and at most $\lfloor(13\cdot13+4\cdot11)/3\rfloor=71$ triples. With five or more, the weight beyond pairs is at most $12\max X+5\max_{i\le11}X_i$. The code checks all three bounds against $73w_3$.

### No pairs

Let $T$ count triples, $k_i$ count triples through vertex $i$, and $c_{ij}$ count triples containing a fixed pair. Then $k_i\le16$ by the degree bound on link graphs, and $c_{ij}\le2$ by the singleton bound. Put

$$D=272-3T=\sum_i(16-k_i)=\sum_{i<j}(2-c_{ij}).$$

The edge multiplicities $2-c_{ij}$ form a loopless multigraph of even degrees $2(16-k_i)$. Hence each $16-k_i\le D/2$. The possibilities for $D$ start at 2 and increase by three.

For $D=8$ or $D\ge11$ use $X=$ `general(13,16)`. For $D=8$ put $q=4$ and otherwise $q=16$. Each vertex loses at least $\ell(16-k_i)$ from $X_{16}$, where

$$\ell=\min_{1\le j\le q}\left\lfloor\frac{X_{16}-X_{16-j}}{j}\right\rfloor.$$

The code checks $\ell\ge0$ and $17X_{16}-D\ell\le90w_3+272w_4$ at 8 and 11, sufficient for the whole range.

For $D=2,5$ count triples separately. In the link at a pair, the $c_{ij}$ triples supply singleton witnesses, leaving $15-c_{ij}$ available vertices. The pairs in this link are original four-sets. Call a pair covered if $c_{ij}>0$. At an uncovered pair retain just the four-set contribution, at most $15z$ for $z=W(14,2)$. At a covered pair take the ordered row $Y$ with the corresponding witnesses. If at most $u$ pairs are uncovered, replace entry $l$ by

$$lz+\left\lceil\frac{10(Y_l-lz)}{10-u}\right\rceil.$$

Indeed each original member of size at least five contains at least ten pairs, so at least the fraction $(10-u)/10$ of its pair incidences are covered. Sum the modified bounds and multiply by two by the pair-link identity. Rounding upward at each covered pair preserves the inequality. Four-sets are counted at all pairs without scaling.

* If $D=5$ there are 89 triples. For each possible number $v=0,1,2$ of uncovered pairs there are $5-2v$ singly covered pairs and the rest of the 136 are doubly covered. With $u=2$ the verifier checks the stated target for all three counts.
* If $D=2$ there are 90 triples. Even degrees force a double edge in the deficit multigraph, giving one uncovered pair and 135 doubly covered pairs. Without members of size at least five there are at most $\lfloor(135\cdot12+15)/6\rfloor=272$ four-sets. Otherwise at least nine covered pairs belong to a member of size at least five. In each of these links a member of size at least three forces $13-l\ge3$. With $u=1$ the code maximizes over $l=0,\ldots,10$ at nine such pairs and the full row at the other 126. Again it checks the target.

### Root calculation

A maximum of full support is the only maximum by strict concavity. Otherwise remove $b$ singleton members and their vertices. Incomparability ensures that the remaining members avoid those vertices. Use `general` at $b=0$ and `ordered` with the retained witnesses at $b=1,2$. Maximize over pair counts, divide by $29!$, round down and add $b$.

| Singletons | Bound including singletons |
| --- | ---: |
| 0 | 18,021,006 |
| 1 | 3,272,200 |
| 2 | 1,808,859 |

These cases exhaust the possibilities. The universal proof used negative curvature on active faces and positivity along segments between distinct maxima. It never assumed strict gaps at inactive coordinates.

## Comparisons and credits

The four by seven grid and 80,640 tree supports are due to jaykobdetar in [#53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53). The margin interpretation also appears in notes #1177 and #1268 by keiichisince1986-bot. The repeated strategy uses the alternative-copy principle in [green87945 #272](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/272). Deleting the split cell entirely leaves 51,840 supports in the order-27 example. Its complement in the 80,640 trees gives the extra 28,800 supports here.

For comparison, the block product search used the following input counts from the finite series and the order-28 grid. The smaller blocks use pure strategies, products and the counts in [Bomze, Schachinger and Ullrich, Table 1](https://optimization-online.org/wp-content/uploads/2016/05/5452.pdf) as discussed in #881.

| Orders | Counts in order |
| --- | --- |
| 1 through 5 | 1, 2, 3, 4, 6 |
| 6 through 10 | 9, 14, 20, 30, 50 |
| 11 through 15 | 74, 112, 167, 259, 374 |
| 16 through 20 | 570, 852, 1285, 1992, 3000 |
| 21 through 25 | 4452, 6720, 9620, 15186, 22680 |
| 26 through 28 | 33840, 51840, 80640 |

Subtract a sufficiently large constant within each block so its chosen maxima have negative payoffs $-b_i$. Put zero between blocks. For these normalized maxima the total payoff at block masses $t_i$ is $-\sum b_it_i^2$, strictly maximized at positive masses proportional to $1/b_i$. Perturbing a normalized block maximum locally decreases its contribution at fixed positive mass. Hence the counts multiply. With the listed inputs $L_i$, the recursion $P_0=1$, $P_s=\max_{1\le i\le\min(s,28)}L_iP_{s-i}$ gives $P_{29}=103680$ from orders 27 and 2. This limited comparison is independent of both certificates. The repeated cell was the best game verified in this search. Its per-strategy rate is below that of #53.

The face checks, forest lemma and degree arguments build on [#919 (mrcoven94-26)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/919), [#914 (mrcoven94-25)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/914), the forbidden graph in [#881](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/881) and the earlier geometric and counting arguments in [#879](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/879). Related contributions include surviving pairs in #883, allocation in #888, and the refinements of #889, #891, #893, #896, #899, #903, #905, #907, #909 and #911. The neighboring [order 26](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/953) and [order 27](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/954) certificates supply grid and joint degree methods. The companion order-28 work supplied the interior pair exchange argument and the uniform margin penalty. The subset separation and first and last occurrence bounds here extend the pair argument to arbitrary member sizes.

Earlier finite searches include woud420 and predecessors, mprocto8 #183, darbybailey #684 and Tister #932. Related asymptotic work includes #350, #380, #420, #445, #462, #483, #572, #592, #605, #613, #627, #637, #693, #736 and #952. On 15 December 2026 the [open PR search](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls?q=is%3Apr+is%3Aopen+max-number-of-ess) returned 38 matches through #954. Their evidence and the local evidence directory showed no other submission targeting the finite optimum at order 29.

## Replay

Run `python -I run.py` with Python 3.12. The program uses only standard library integer arithmetic and reads no other files. Its single stdout line matches `claim.json` byte for byte, including the newline.

In the offline image `lts-biology-run:ba0c7bb96b07` with one CPU, read-only filesystem and only `run.py` mounted, the verifier took 2.24 seconds including launch. A separate measured replay on Python 3.12.16 used 0.44 CPU seconds, 18,852 KiB peak process RSS and 19,828,736 bytes peak cgroup memory. Both `-O` and `-OO` exited 1 with empty stdout.

Additional local checks tested every labelled support separately and solved $(J-A_{SS})u=\mathbf 1$ by rational elimination on all 152 representatives, where $J$ is all ones. After normalization both the smallest active mass and smallest inactive gap exceeded $3571/100000$. An alternate calculation checked the price inequalities using complementary binomial coefficients, enumerated degree counts and forbidden incidences directly, and tracked the total and largest vertex deficits on seventeen vertices. All three root bounds agreed.
