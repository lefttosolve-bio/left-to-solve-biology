# Finite ESS bounds for 55 strategies

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess), let $U_{55}$ be the largest number of evolutionarily stable strategies of a rational symmetric payoff matrix of order 55. We prove

$$4{,}307{,}639{,}728\le U_{55}\le 447{,}992{,}124{,}679{,}108.$$

The lower endpoint counts all ESSs of the integer matrix below and satisfies $4{,}307{,}639{,}728^{24}>15{,}120^{55}$. The upper endpoint is **88.286 percent below** $\binom{55}{27}=3{,}824{,}345{,}300{,}380{,}220$, rounded to three decimal places. It applies to all real symmetric payoff matrices, including those with inactive payoff ties. The exact optimum remains open.

The construction retains 55 cells in an array of five rows and eighteen columns. Exact payoff comparisons on 125 representatives exclude 292,902,192 of the 4,600,541,920 candidate supports. For the upper bound we count four-element missing sets through two successive vertex links. We transfer part of their weight to ordered links, where the number of remaining slots limits how many such sets can occur. The transfer is applied at two consecutive depths.

For a symmetric payoff matrix, strict local maximality is equivalent to evolutionary stability, including at ties. In a feasible unit direction $v$ from $x$, the payoff change is $2t v^TAx+t^2v^TAv$. The ESS comparison with mutants on the ray requires $v^TAx\le0$ and, in case of equality, $v^TAv<0$. These conditions are necessary for a strict maximum. They also suffice uniformly in $v$. The feasible unit directions form a compact set, defined in the unit sphere by zero coordinate sum and nonnegative entries off the support. Near the directions of equality the quadratic coefficient stays negative. On the compact remainder the linear coefficient is bounded away from zero on the negative side, and the quadratic coefficient is bounded above.

## An integer game with exactly 4,307,639,728 ESSs

Index the rows by $0,\ldots,4$ and the columns by $0,\ldots,17$. For column $c$, retain row $r$ when bit $2^r$ is set in mask $L_c$ in this list, in order.

$$ (7,7,13,13,14,14,21,21,22,22,25,25,26,26,26,26,27,28). $$

Order the 55 retained cells by $5c+r$. Define

$$L=10^6,\qquad M=18L\cdot10^9,\qquad q=(2,3,3,3,3),\qquad d=(25,30,-51,-1,-3).$$

Let $h$ be symmetric, with entries above the diagonal in lexicographic pair order $(0,1),(0,2),\ldots,(3,4)$ given by

$$(11,-66,-11,-11,-64,-4,5,274,47,-25).$$

Put $P_{rr}=0$ and $P_{rs}=L+5h_{rs}$ for distinct rows. Write $u_r=M(Lq_r-4d_r)/(18L)$. With brackets denoting indicators, the matrix is

$$A_{(r,c),(s,j)}=u_r+u_s-M[r=s]-(M+P_{rs})[c=j].$$

The verifier constructs this matrix and the extension to all 90 cells, checks symmetry and verifies the restriction entry by entry.

### Why every maximum has a tree support

For a distribution $x$ on the retained cells let $R,C$ be its row and column margins. Set $T_r=(Lq_r+4L/5-4d_r)/(18L)$, let $D$ be uniform on the columns and put $B_{(r,c),(s,j)}=P_{rs}[c=j]$. Both targets sum to one. Because $MT_r-u_r$ is constant, on the simplex we have

$$x^TAx=\text{constant}-M(\|R-T\|^2+\|C-D\|^2)-x^TBx.$$

For a comparison distribution $y$, place mass $1/18$ in each column at the following row, in column order.

$$(0,0,2,2,1,1,2,2,1,4,3,4,3,3,3,4,1,4).$$

In columns 2, 10, 11 and 16 keep $T_r-q_r/18$ at the indicated row $r$ and transfer the remainder to row 0. The verifier checks nonnegativity, containment in the retained cells and exact margins $T,D$ in units of $1/(18L)$.

At a local maximum the one-sided derivative toward $y$ is nonpositive. Since every entry of $B$ is between zero and $2L$, this gives

$$ M(\|R-T\|^2+\|C-D\|^2)\le x^TBy-x^TBx\le 2L. $$

Thus each margin differs from its target by at most $1/20000$. Each $T_r$ differs from $(5q_r+4)/90$ by at most another $1/20000$. All 23 vertices of the bipartite support graph occur. A cycle would admit a two-sided motion with alternating signs on its edges and both margins fixed. Each column on the cycle contributes $2P_{rs}>0$ to the quadratic coefficient of that motion, where $r,s$ are its two cycle rows. This contradicts local maximality.

For a connected component with row set $I$ and $b$ columns the masses on both sides are equal. Hence

$$\left|\sum_{r\in I}(5q_r+4)/90-b/18\right|\le 2\cdot23/20000<1/90.$$

The expression in absolute value is a multiple of $1/90$, so it vanishes. Reducing the numerator modulo five forces $5$ to divide $|I|$. Thus all rows are in one component and the graph is a tree with 22 edges.

At least 14 columns must be leaves, since only four edges are available beyond one per column. Row $r$ can have at most $q_r$ leaf columns, by the checked inequality

$$(q_r+1)(1/18-1/20000)>(5q_r+4)/90+2/20000.$$

As $\sum q_r=14$, each row attains its quota. The other four columns have degree two. Contract each to a pair of rows. These four distinct pairs form a tree on five rows. The routine `trees` enumerates every four-edge subset of the ten row pairs and tests reachability from row zero, finding 125 trees.

### Representative checks and the effect of deletions

Use the full 90-cell game. For each row tree take $q_r$ singleton columns at each row $r$ in increasing row order, followed by its four pair columns. Every candidate support can be obtained from one of these representatives by permuting columns. The verifier checks invariance of the full matrix under each adjacent column swap. These swaps generate every permutation, so they transport the face form, stationary distribution and payoff comparisons together. No symmetry of the retained game is needed.

For each representative, compress its 22 active cells into 13 groups. The singleton columns of row $r$ give a group of size $q_r$. Each of the eight cells in split columns forms a group by itself. On the active principal matrix $A_{SS}$ the verifier checks

$$A_{SS}(e_i-e_j)=-M(e_i-e_j)$$

for differences from the first cell of each group to all others in that group. These span the nine-dimensional space of within-group contrasts. Its orthogonal complement consists of vectors constant on groups. Symmetry gives zero cross terms between the two spaces, and every contrast has sum zero.

Let $F$ have one column per group $g$, equal to $6/|g|$ on that group and zero elsewhere. The compressed matrix is $A'=F^T A_{SS}F$. Each group size divides six. For a group distribution $y$ the corresponding distribution on the face is $Fy/6$, with objective $y^TA'y/36$. Let $b$ be the last group and $E$ have columns $e_i-e_b$ for the other groups. Stationarity at $y=e_b+Ev$ requires

$$ Hv=E^TA'e_b,\qquad H=-E^TA'E. $$

The routine `verify` uses Bareiss elimination on the augmented matrix. The bordered minor identity gives each updated entry as a two by two determinant divided by the previous leading minor, initially one. Thus the diagonal pivots are the successive leading minors of $H$. Only the upper triangle and augmented column need updating by symmetry. All divisions check the remainder. Positive pivots prove positive definiteness by Sylvester's criterion, giving strict negative curvature in all twelve group tangent directions. Together with the contrast calculation this proves strict concavity on the entire support face, hence uniqueness of its stationary point.

Back substitution gives $(\det H)y$ in integers. Expanding by $F$ and inserting zeros off the support gives $z=6(\det H)x$ on the full grid. The code checks its sum, its exact positive support and equality of the active entries of $Az$. No inactive entry ties the active value. For each column it records a mask of the inactive rows whose payoff is higher. A representative may fail on the full grid. After a column permutation and restriction it gives an ESS exactly when all active cells survive and every higher-paying cell is deleted.

Indeed a surviving higher payoff gives a positive inward derivative. When all surviving inactive payoffs are lower, write a nearby distribution of outside mass $t>0$ as $(1-t)p+tq'$ with $p$ on the face near $x$ and $q'$ supported outside. The derivative at zero is $2((q')^TAp-p^TAp)$, uniformly negative for $p$ near $x$ by the strict gaps. The quadratic coefficient is uniformly bounded. Small positive $t$ therefore lowers payoff relative to $p$, and strict concavity handles the face itself.

### Counting placements

No singleton column has a higher-paying row. The routine `singleton_table` groups the 18 labeled columns by their masks. A state lists how many columns of each type remain. Initially there is one way to leave all columns free. For each row $r$, choose an unordered set of $q_r$ free eligible columns, subtract their type counts and add the old weight for each choice. In `combinations` equal types occupy distinct positions. Thus the transitions retain the multiplicities for labeled columns. Every partial assignment giving a particular state has the same number of choices for each next state.

For a final state $k$ with four free columns and initial counts $n$, the number of labeled free sets represented is $\prod_i\binom{n_i}{k_i}$. Permutations within each mask type act transitively on these sets and preserve eligibility. Divide the state's count by this product to recover the number of completions for any one labeled free set. The code checks exact division and positivity for all $\binom{18}{4}=3060$ keys, stored as 18-bit masks.

For each pair column of a representative, list the labeled columns whose masks contain the pair and avoid its higher-paying rows. For every choice of one column from each list, add the table entry for the union, using zero for missing keys. A collision produces fewer than four bits and contributes zero. Each assignment identifies the distinct tree edges and the singleton rows uniquely. Conversely the classification and payoff checks give one such assignment for every local maximum. Equal singletons introduce no factorial multiplier.

| Higher-paying cells on the full grid | Row trees | Candidate supports | Certified supports |
| ---: | ---: | ---: | ---: |
| 0 | 86 | 3,567,782,816 | 3,567,782,816 |
| 1 | 39 | 1,032,759,104 | 739,856,912 |
| Total | 125 | 4,600,541,920 | 4,307,639,728 |

The candidate column counts all placements with the higher-payoff masks ignored. The verifier checks the tree split and all four subtotals. This establishes the exact count for the displayed matrix.

## Geometry for the upper bound

Now $A$ is arbitrary and symmetric. Write $Q(v)=v^TAv$. On the support face of a strict local maximum the first derivative in every tangent direction is zero and $Q$ is negative definite on that tangent space. Otherwise there is a flat or upward curving line. Strict concavity on the face precludes any other local maximum there, even on its boundary. Thus supports are unique and incomparable. For distinct maxima $x,y$ we also have $Q(y-x)>0$, since a quadratic with strict local maxima at both ends of a segment must curve upward.

Use the complements of supports as members of an antichain. A link at $P$ keeps members containing $P$ and removes $P$ from each. The points are still strict maxima on the simplex with the coordinates of $P$ fixed to zero. Taking subfamilies is always allowed. Restricting the available vertices for missing sets does not require any more coordinates to be fixed to zero.

### Ordering and separation

Call a family ordered if the points can be ordered so every nonempty positive combination of forward displacements has positive $Q$. This property passes to subfamilies and links since the same displacements are used. A singleton member makes the family ordered. Indeed, if there is another point, $Q$ on the sum-zero space has a positive direction and is negative definite on the codimension-one subspace tangent to that singleton's facet. Completing the square gives coordinates $Q=s^2-\|u\|^2$. Use a common origin and order by $s$. For every forward difference $s>\|u\|$, a condition preserved by positive combinations. Families of size at most one need no comparison.

Fix an interior point $y$ in the order, with missing set $S$. Every other point $x$ has positive total mass on $S$ by incomparability. Restrict $x-y$ to $S$ and divide by that mass to get a probability vector. The convex hull of the earlier vectors is disjoint from that of the later vectors. Otherwise subtract the earlier convex combination of the full normalized displacements from the later one. The result has positive $Q$ by the order, yet vanishes on $S$ and is tangent at $y$.

Strictly separate the two compact convex hulls, for example by the perpendicular bisector of a shortest segment joining them. Since the vectors have sum one, absorb the threshold into the linear functional. It is positive on earlier vectors and negative on later ones. Partition $S$ into $B,C$ by putting positive coefficients in $B$, negative coefficients in $C$ and assigning zeros arbitrarily. Both parts are nonempty. No earlier member contains $B$ and no later member contains $C$. At the first point take $B$ empty, $C=S$, and at the last take the reverse, using incomparability.

In particular singletons must be endpoints. Every link has at most two singleton members, so linking at one vertex shows the graph of pair members has maximum degree two. An interior pair has one vertex entering, absent from all earlier members, and one leaving, absent from all later members. If there is a singleton, reverse the order if necessary to put it first. The earliest edge of a hypothetical cycle is interior because a singleton precedes it and the rest of the cycle follows it. The other cycle edge at its leaving vertex would then occur later, a contradiction. Thus the pair graph is a forest in that case.

## Counting by weight

Put $N=55$. At depth $p=|P|$ assign each residual member of size $s$ the integer weight

$$W(p,s)=\frac{N!\,s!}{(p+s)!},\qquad 1\le s<N-p.$$

Initially every member has weight $N!$. For $s\ge2$ the identity $sW(p+1,s-1)=W(p,s)$ counts its weight by summing over all its vertex links.

The tables count members of size at least two on $m$ available vertices. The ordered table bounds total weight for each pair count $e$. The general table maximizes over $e$ after the triple deduction defined below, which vanishes at the root. Only realizable cases need to be covered. For $m<2$ or $p\ge N-2$ the weight is zero. Otherwise we include $eW(p,2)$ directly. All recursive links increase $p$ and decrease $m$.

### The ordered table and first and last occurrences

In `ordered(p,m,b)` we have an order as above and $b$ singleton witnesses on separate vertices outside the $m$ available ones. The witnesses participate in the order but are uncounted. The pair graph has at most $m$ edges, or $m-1$ with a witness. At most $2-b$ pairs occupy endpoints. Select $h=\max(0,e+b-2)$ interior pairs.

Start with the $k=m-h$ vertices that do not enter at a selected pair. Process selected pairs in order, replacing the leaving vertex by the entering one. No vertex enters twice or leaves twice, and if it does both it enters first. Thus every replacement is possible. Every member of size at least three is contained in the current set of $k$ vertices at its position. It cannot contain a future entering vertex or a past leaving vertex. Its size is at most $L=\min(k,N-p-1)$.

For each $r$-subset record its first and its last occurrence as a subset of a member in the order. For $r\ge2$ the number of distinct subsets that can occur within larger members is bounded by

$$D_r=\binom{k}{r}+h\binom{k-1}{r-1}.$$

The first term counts the initial possibilities, and each exchange adds only subsets containing its entering vertex. This bounds both first and last occurrences available to larger members. For $r=1$ use $D_1=m-h=k$, since the selected pairs already use $h$ distinct first occurrences and $h$ distinct last occurrences.

Consider a member of size $s\ge3$ with partition $B,C$ from separation. All its $r$-subsets containing $B$ occur for the first time here. All containing $C$ occur for the last time here. If $a=\min(|B|,|C|)$ this accounts for

$$U(s,a,r)=\binom{s-a}{r-a}+\binom{a}{r-(s-a)}$$

occurrences, with out-of-range coefficients zero. First and last are counted separately even if they coincide.

Use the common size limit $L_0=N-p-1$ for pricing, even when the actual limit $L$ is smaller. For $1\le r\le\lfloor L_0/2\rfloor$ the program constructs nonnegative integer prices $t_r$. It explicitly checks, for every $3\le s\le L_0$ and $0\le a\le\lfloor s/2\rfloor$,

$$\sum_r t_r U(s,a,r)\ge 2W(p,s).$$

Descending in $r$, it covers any remaining deficits for sizes $2r$ and $2r+1$ by ceiling division. Since each kind of occurrence is used at most once per subset, the total beyond pairs is at most $\sum_r D_rt_r$. The two occurrence types cancel the factor two in the checked inequalities. This pays the full weight of each member even if only one of its vertices entered at an exchange.

### Charging the first and last large members

Call members of size at least three large. The first large member can use the full first-occurrence count for every subset size. The last large member can likewise use the full last-occurrence count. For $r\ge2$ we can simply record occurrences among large members only. The original first and last claims remain valid, and an entire large member occurs only once by incomparability.

For $r=1$ the budget is only $k$, so we need a separate argument. Give each of the $k$ initial vertices its own slot, and let the entering vertex inherit the slot of the leaving vertex at each selected exchange. Use first and last occurrences of slots among large members. A vertex claimed as first by separation cannot have entered at a preceding selected pair, since that pair would already contain it. Thus it is the original occupant of its slot, and this is the first large member using that slot. Reversing the exchanges proves the last claim. At the first large member all its slots are new, even if some have already changed occupants. At the last large member all its slots are used for the last time.

For the first large member of size $s$, this gives at least $U(s,0,r)$ charges for each $r$, including the last occurrence of the whole set when $r=s$. Reverse first and last at the other end. In doubled weight units the surplus at each end is therefore at least

$$E=\min_{3\le s\le L_0}\left(\sum_r t_r U(s,0,r)-2W(p,s)\right)\ge0.$$

With at least two large members the surplus is at least $2E$, so their total weight is at most $\sum_r D_rt_r-E$. With at most one, use $W(p,3)$ because $W(p,s)$ is nonincreasing in $s$. We refine the multiple-member case below. When $L<3$ the contribution from large members is zero.

### Extra pair occurrences lost at exchanges

There is further slack in $D_2$ when there are at least two large members. Call a first occurrence charged if it is one of the required first occurrences in the calculation above. At the first large member charge every pair as first. At interior large members charge the pairs containing $B$ as first and those containing $C$ as last. At the last large member charge every pair as last. Whole-set charges at the opposite end have size at least three and do not affect this argument.

Consider the $D_2$ pairs available initially or created at one of the $h$ exchanges. A pair containing a new entering vertex has never been available before. When a vertex leaves, it never returns. We show that at least $h$ different possible pairs have no charged first occurrence. Assume there are at least two large members, so $k\ge3$.

1. At every exchange before the first large member choose one of the $k-1$ pairs destroyed by that exchange. These pairs never occur in large members and are distinct by their destruction times.
2. Among later exchanges whose entering vertex occurs in a large member, group the exchanges by the first such member $S$. In each group list the entering vertices $v_1,\ldots,v_d$ in order of entry. For each $j<d$ choose the pair of $v_j$ with the vertex leaving when $v_{j+1}$ enters. This pair is available just before that exchange because $v_j$ must survive through $S$. It could not appear in a previous large member, by the choice of $S$, and is destroyed before $S$. All these choices have distinct destruction times, also distinct from those in step 1.
3. For the remaining one choice per group use a pair in $S$ through $v_d$. Every such pair has its first large occurrence here. If $S$ is the last large member, none is charged as first. Otherwise it is interior among large members. If $|B|=1$, its unique vertex cannot be $v_d$ since the entering exchange already contained $v_d$. At most one pair through $v_d$ then contains $B$. If $|B|\ge2$ at most one does as well. There are at least two pairs through $v_d$ in $S$, so one can be taken uncharged. Different groups have different first large occurrences, and these pairs actually occur, unlike the choices in steps 1 and 2.
4. Finally consider a later exchange whose entering vertex $v$ never occurs in a large member. Choose a pair among the $k-1$ newly created with $v$. Such pairs are distinct across exchanges by their creation times. None was destroyed in step 1 or used in step 3. A collision in step 2 is possible only if $v$ is the leaving vertex there, since the other vertex occurs in a large member. This happens at most once and step 2 takes only one pair at that time. At least one choice remains because $k-1\ge2$.

This accounts for every selected exchange. Reversing the order gives the same saving on last occurrences. The two savings together subtract $h t_2$ in ordinary weight units, taking $t_2=0$ when absent. This strengthens the earlier $\lceil h/2\rceil$ count by recording pairs destroyed between successive entries in a group. For $L\ge3$ the bound beyond pairs is

$$\max\left(W(p,3),\ \sum_r D_rt_r-E-h t_2\right).$$

For $k=L=4$ we additionally use $4W(p,3)+hW(p,4)$. There are at most four triples, since every interior triple consumes a singleton occurrence and at most two such occurrences remain after the endpoints. At most one quadruple is possible in each of the $h+1$ successive slot configurations. If there is any triple, its configuration cannot have a quadruple by incomparability. With no triple the one additional quadruple is covered by $W(p,3)$.

More generally, the number of triples in any such ordered table is at most $\max(0,2k-4)$. For $k<3$ no triple fits. For $k\ge3$ and at least two large members, at most two triples can be the first or last large member, and each other triple consumes a first or last slot occurrence by separation. There are at most $2k-6$ remaining after the two ends. This bound also covers the case of at most one large member.

The ordered table also applies a vertex bound. At a vertex of pair degree $g$, the link of larger members avoids the $g$ neighbors. The incident pairs supply $g$ singleton witnesses. The order passes down even if $g=0$, so the score is the maximum entry of `ordered(p+1,m-1-g,g)`. Sum these scores by the degree calculation below, taking the smaller of this bound and the occurrence bound at depths $p\ge18$. At shallower depths we use just the vertex bound to save time.

### Keeping the previous graph in a link

In `general(p,f)` use all $m=N-p$ vertices of the current simplex. Let $G$ be the pair graph, with $e$ edges. At depths 25 through 28 we also retain the previous pair graph $F$ with $f$ edges. At other depths we take $F$ empty. Its maximum degree is at most two, no current member contains an edge of $F$, and each endpoint of $F$ has an ordered vertex link. We justify these properties below. Thus $G,F$ are disjoint and $e\le\min(m,\binom m2-f)$. At $m=3$ only pairs can contribute.

At each vertex $v$ write $g_v,j_v$ for its degrees in $G,F$. Write $g,j$ when the vertex is understood. We have $0\le j\le J=\min(2,f)$, and `width` is $J+1$. To count members larger than pairs consider their vertex links.

* If $g>0$ the incident pairs become singleton witnesses. If $j>0$ the link is ordered by inheritance. In either case the larger members in the link avoid the $g+j$ neighbors. For fixed child pair count $k$ the ordinary bound is entry $k$ of `ordered(p+1,m-1-g-j,g)`. The number $k$ counts exactly the triples through $v$ at depth $p$.
* If $g=j=0$ we can use `general(p+1,e)`, called `free`. Every edge of $G$ survives on the remaining vertices. It cannot occur inside a linked member by incomparability. Its endpoints had ordered links due to singleton witnesses there. Linking at an endpoint commutes with linking at $v$, and orders pass to subfamilies and links. This proves the claimed properties of the next forbidden graph. We forget the old $F$ and keep only $G$ when the next depth is in range. Otherwise we forget both.

### Transferring weight on four-element members

Set $\rho_{24}=6/40$, $\rho_{25}=10/40$ and $\rho_p=0$ elsewhere. The precise quantity bounded by `general(p,f)` is the usual weight **less**

$$\rho_{p-1} W(p+1,2)\sum_{S:\,|S|=3}\sum_{v\in S} j_v.$$

This deduction is zero at the root. It is nonnegative at every depth, so an ordinary bound for the whole family always suffices. The deduction concerns triples only. Current pairs still count at full weight.

In an ordered vertex link with $k$ pairs subtract $\rho_{p-1}j k W(p+1,2)$ from the ordinary bound. This implements the displayed deduction directly, since vertices using `free` have $j=0$. We must also account for the deduction inside each `free` call. For a four-element member $S$ and a vertex $x\in S$ using `free`, the child triple $S\setminus\{x\}$ incurs a deduction of

$$\rho_p W(p+2,2)\sum_{v\in S\setminus\{x\}} g_v.$$

Indeed the new forbidden graph is $G$ whenever $\rho_p$ is positive. For each $v$ with $g_v>0$ the number of such $x$ in $S$ is at most $\ell=\min(3,m-e)$. There are only three other vertices, and $G$ has at least $e$ nonisolates because its maximum degree is two. Thus for each triple in the ordered link at $v$, adding

$$\rho_p g_v\ell W(p+2,2)=\rho_p g_v\ell W(p+1,3)/3$$

covers the share due to $v$ for every possible choice of $x$. Summing first over these $v$ and then over four-element members compensates all child deductions. A child using an ordinary ordered bound needs no compensation from its siblings. Overcounting is harmless.

Specifically, at a vertex of degrees $g,j$ with $k$ child pairs, the ordered child has

$$K=m-1-g-j-\max(0,k+g-2)$$

slots. Its triple count is at most $\max(0,2K-4)$ by the slot argument above. Denote its ordinary table entry by $O_{gj}(k)$. The routine `adjusted` therefore uses

$$R_{gj}(k)=O_{gj}(k)-\rho_{p-1}j k W(p+1,2)
+\rho_p g\ell\,\frac{W(p+1,3)}3\max(0,2K-4).$$

Terms with zero coefficient are omitted. Both divisions are checked exactly. At depth 25 the deduction and addition coexist. The former counts triples and the latter covers four-element members, so the two arguments apply simultaneously. These identities prove the recursion by induction from larger depths. Every use of a child bound below is for this adjusted sum. In particular, the sum over the vertices, plus the direct pair weight, bounds the required quantity even if some vertices of degrees $0,0$ use an ordered bound instead of `free`.

### Degree calculation

Write $B_{gj}=\max_k R_{gj}(k)$ for $g+j>0$ and $B_{00}=\mathrm{free}$. The ordinary ordered recursion also uses the degree calculation with $f=0$, ordinary scores throughout and an ordered child even at degree zero.

If $u$ vertices have actual degree two then the numbers of vertices of degrees zero, one and two are $m-2e+u$, $2e-2u$ and $u$. We have $\max(0,2e-m)\le u\le e$. A nonempty forest has at least two leaves, reducing the upper endpoint to $e-1$. The same reduction applies to any simple graph with one or two edges.

For integers $r,d$ with $d>0$ put $H_g=\max_j(dB_{gj}-rj)$ over the allowed range $0\le j\le J$. Since the forbidden degrees sum to $2f$, the weight beyond pairs is bounded by

$$\left\lfloor\frac{(m-2e)H_0+2eH_1+u(H_0-2H_1+H_2)+2fr}{d}\right\rfloor.$$

Take the larger endpoint value in $u$. The function `allocation` tries zero and the slope between the two endpoints of each score row for $r/d$ and takes the smallest bound. Each choice is valid separately. The ordered table uses $f=0$ and the same degree calculation.

## A sign restriction on triples

The additional bound in `sharp` is used at depths 24 through 29 with $m=N-p$ and $e\ge3$. We work in the current simplex after linking, so a pair or triple means a residual missing set. Call vertices incident to the pair graph $G$ nonisolates. Only the counted members are needed here.

A pair member gives a negative definite tangent space of codimension two in the sum-zero space $V$. Thus $Q$ has at most two positive eigenvalues there. With at most one positive eigenvalue the family is ordered. Indeed, if there are two or more points, diagonalize to $s^2-\|u\|^2$ with possible extra null coordinates and order by $s$ as before. The routine includes the ordinary ordered bound for this case, which also bounds the weight after the nonnegative deduction.

Suppose there are two positive eigenvalues. The negative space already has dimension at least $\dim V-2$, so the form on $V$ is nonsingular. The quadratic objective on the affine hull has a unique stationary point $o$, which can lie outside the simplex.

### Dual coordinates

Let $D$ be the symmetric bilinear form on $V$ with $D(v,v)=Q(v)$. For each coordinate functional $v\mapsto v_i$ on $V$, let $n_i$ be its representative under $D$, so $D(n_i,v)=v_i$. Put $B_{ij}=D(n_i,n_j)$. For any missing set $S$ of a maximum, the face tangent space $K=\{v\in V:v_S=0\}$ is negative definite. Its orthogonal complement is spanned by the $n_i$ for $i\in S$. These are independent because $S$ is proper and its coordinate functionals on $V$ are independent. Thus $B_{SS}$ is nonsingular, with two positive eigenvalues and $|S|-2$ negative ones.

In particular, $B_{ii}>0$ at every nonisolate. Rescale every coordinate with $B_{ii}>0$ by dividing its functional and its affine coordinate by $\sqrt{B_{ii}}$. Rescale the representatives accordingly and henceforth use $B$ for their new Gram matrix. This makes every positive diagonal entry one. Write $q_i$ for the correspondingly scaled coordinate of $o$. This normalization is only in the proof.

At a maximum $x$ missing $S$, stationarity along the face and the nonpositive inward derivatives give

$$o-x=\sum_{i\in S}\lambda_i n_i,\qquad \lambda_i\ge0,\qquad q_S=B_{SS}\lambda.$$

Indeed the derivative on $v$ is $2D(x-o,v)$. It vanishes on $K$, and one may increase each missing coordinate separately at the expense of a positive coordinate. For a pair $ij$, $B_{SS}$ is positive definite with unit diagonal. Hence $q_i+q_j=(1+B_{ij})(\lambda_i+\lambda_j)>0$. Both multipliers cannot vanish, since then an inward direction in $K^\perp$ increasing one missing coordinate with the other fixed would have zero derivative and positive curvature.

Whenever $B_{ii}>0$, the restriction to $v_i=0$ has exactly one positive eigenvalue, by splitting off $n_i$. Fix a corresponding order of the whole vertex link at $i$. Call a triple exceptional if at some such vertex it occupies an endpoint in that order. A degree-two vertex has both endpoints occupied by singleton witnesses. A degree-one vertex can account for at most one exceptional triple. An isolate with positive diagonal can account for at most two.

### Nonexceptional triples

**Claim.** If a nonexceptional triple $S=\{i,j,k\}$ contains two nonisolates $i,j$, then $q_i+q_j<0$.

Write $C=(B_{SS})^{-1}$. This matrix represents $Q$ on $K^\perp$ in the scaled coordinates on $S$. Indeed a prescribed coordinate vector $y$ lifts to the linear combination of representatives with coefficients $Cy$. Projecting a displacement onto $K^\perp$ preserves these coordinates and can only increase $Q$ because $K$ is negative definite.

In the vertex link at $i$, the point missing $S$ is interior in the order. Take displacements from it to an earlier and a later point. They have positive $Q$ and lie in opposite components of $Q>0$ on $v_i=0$. Their projections still do, since continuously shrinking the $K$ component keeps $Q$ positive and $v_i=0$. Their $(j,k)$ coordinates are nonnegative. The two by two restriction of $C$ to these coordinates therefore has

$$C_{jj},C_{kk}>0,\qquad C_{jk}<-\sqrt{C_{jj}C_{kk}}.$$

To see this, the two projected rays in the nonnegative quadrant are distinct and lie in opposite positive cones of a form with one positive and one negative eigenvalue. In increasing angular order call their vectors $u,v$. The first coordinate axis is a positive multiple of $u$ minus a nonnegative multiple of $v$, and the second is a positive multiple of $v$ minus a nonnegative multiple of $u$. They too are in opposite cones by convexity. Their bilinear product is negative, and the negative determinant gives the strict inequality.

The link at $j$ similarly gives $C_{ii}>0$ and $C_{ik}<-\sqrt{C_{ii}C_{kk}}$. Inverting by cofactors gives

$$B_{ij}=\frac{C_{ik}C_{jk}-C_{ij}C_{kk}}{\det C}<0.$$

In fact $\det C<0$. If $B_{kk}>0$, the link at $k$ gives $C_{ij}<0$. Otherwise $B_{kk}=(C_{ii}C_{jj}-C_{ij}^2)/\det C\le0$, so $C_{ij}\le\sqrt{C_{ii}C_{jj}}$. Either way the numerator is positive. Also $1-B_{ij}^2=C_{kk}/\det C<0$, so $B_{ij}<-1$.

Finally, adding the two cofactor identities for $C_{ik},C_{jk}$ gives

$$(C_{ik}+C_{jk})\det B_{SS}=(B_{ij}-1)(B_{ik}+B_{jk}).$$

The left side is positive, so $B_{ik}+B_{jk}<0$. Thus every coefficient in the sum of rows $i,j$ of $B_{SS}$ is strictly negative. The multipliers cannot all vanish since an inward lift along the $i$ axis has positive curvature $C_{ii}$. This proves the claim, allowing individual zero multipliers.

### From signs to incidence counts

Let $a,b,c$ count vertices of degree one, two and zero in $G$. The routine `sharp` enumerates $b$ as in the degree calculation, with $a=2(e-b)$ and $c=m-a-b$.

First suppose $a>0$. Among nonisolates, let $h$ have $q_i<0$ and let $P=a+b-h$ have $q_i\ge0$. Every edge has a positive sum, so the latter vertices meet every edge. Their total degree is at most $\min(2P,P+b)$, which must therefore be at least $e$.

Rank the negatives by decreasing absolute value and the nonnegatives by decreasing value. Break ties arbitrarily. Let $d$ of the $h$ negatives be leaves. Then $\max(0,h-b)\le d\le\min(a,h)$, and $H=b-(h-d)$ nonnegatives have degree two.

For the first $l$ negatives, the sum of degrees is at least $E_l=l+\max(0,l-d)$. Each neighbor must have value strictly above the absolute value of negative number $l$. If $l>d$, some negative in this prefix has two distinct neighbors. Each neighbor serves at most two edges, and only $H$ of the possible neighbors can serve a second edge. Consequently at least

$$n_l=\max\left(1+[l>d],\left\lceil E_l/2\right\rceil,E_l-H\right)$$

nonnegatives exceed this threshold. These lower bounds are nondecreasing, so checking $n_h\le P$ suffices when $h>0$.

By the claim, in nonexceptional triples the possible partners of negative number $l$ are limited to the other negatives, the last $P-n_l$ nonnegatives and the isolates. Nonnegative number $r$ can use only negatives with $n_l<r$ and the isolates. The code forms these respective bounds on partner counts,

$$h-1+P-n_l+c,\qquad |\{l:n_l<r\}|+c.$$

For each nonisolate, the triples through it give edges in a forest in its link because it has a singleton witness. Restricting to nonexceptional triples preserves the forest. With at most $z$ partners this gives at most $\max(0,z-1)$ edges. The routine `leaf_caps` thus gives the caps $r_v=\max(0,z-1)$ on nonexceptional triple counts in each of the two rank lists.

### Separate incidence limits when there are no leaves

Suppose $a=0$. The $e$ nonisolates all have degree two and form disjoint cycles. Put $c=m-e$. With the same ranks as above, the $h$ negatives have $2h$ edges to $P=e-h$ nonnegatives. Hence $h\le\lfloor e/2\rfloor$.

Let $D_l$ be the number of distinct neighbors of the first $l$ negatives in $G$. We have $D_l\ge l$. If $D_l=l$, their $2l$ edges exhaust both degrees of every one of these neighbors. Call this equality a saturation at $l$. The following restrictions suffice.

* There is no saturation at 1 because the two neighbors must be distinct.
* After a saturation at $l<h$, the next negative needs two fresh neighbors. Thus $D_{l+1}\ge l+2$, excluding consecutive saturations.
* There is no saturation at $P-1$. That would leave just one nonnegative outside the saturated neighbors. Any remaining negative needs two distinct neighbors, and if there are no remaining negatives the lone nonnegative has no possible neighbors.

For any subset of $\{2,\ldots,h\}$ satisfying the exclusions, use $n_l=l$ on the subset and $n_l=l+1$ elsewhere. Discard patterns with a requirement exceeding $P$. In particular if $h=P$, saturation at $h$ is mandatory. The real saturation pattern occurs among the retained cases, with $D_l\ge n_l$. Every one of those $D_l$ neighbors has value greater than the absolute value of negative number $l$.

Apply the partner count and forest argument separately at each nonisolate. The resulting caps on nonexceptional triple counts are

$$r_l=m-2-n_l\quad\text{for negative rank }l,\qquad
r'_u=\max(0,c-1+|\{l:n_l<u\}|)\quad\text{for nonnegative rank }u.$$

Indeed the negative has at most $m-1-n_l$ partners. The nonnegative has at most $c+|\{l:n_l<u\}|$. The recurrence below optimizes over the patterns without listing them.

### Pricing the individual limits with and without leaves

Use $r_v$ for each nonisolate's cap on nonexceptional triples and $k_v$ for the total number of triples through it. Let $D$ be the number of isolates with positive diagonal. The exceptional triples imply

$$\sum_{v\text{ nonisolated}}\max(0,k_v-r_v)\le 3a+4D.$$

Indeed each leaf can account for one exceptional triple contributing at most three incidences. Each positive-diagonal isolate accounts for at most two, each with at most two nonisolated vertices. Degree-two vertices cannot have exceptional triples at their own endpoints.

Put $Z=W(p+1,2)$. Choose $t=Z$ when $a=0$ and $t=\lfloor 3Z/4\rfloor$ otherwise. For $f=0$ use $w=0$. Otherwise try $w=\lfloor iZ/20\rfloor$ for $i=20,30,40,\ldots,200$ at depths 25 and 26, and for $i=10,11,12,13,14,15$ at depths 27 and 28. Any one choice works independently.

For $g=1,2$ and $0\le j\le J$, use the adjusted scores $R_{gj}(k)$ above. The index $k$ counts child pairs, exactly the triples at that vertex. The routine `ranked` computes

$$V_g(r)=\max_{j,k}\big(R_{gj}(k)+wj-t\max(0,k-r)\big)$$

over available indices. For each $k$ a maximum over $j$ is followed by a backward pass subtracting $t$ per step and a prefix maximum. The backward pass covers $k$ at or above the cap and the prefix maximum includes smaller $k$ at no penalty. With no leaves, `cycle_charge` maximizes $\sum_v V_2(r_v)$ over all permitted patterns. Fix $h$ and first use the baseline $n_l=l+1$ at every rank, even if a final saturation will be mandatory. The negative cap at $l$ is $m-3-l$, and the nonnegative cap at $u$ is

$$\max(0,c-1+\min(h,\max(0,u-2))).$$

A saturation at $l$ raises the negative cap at $l$ by one. If $l<P$ it also raises the nonnegative cap at $u=l+1$ from $c+l-2$ to $c+l-1$, since exactly one more $n_l$ is strictly below $u$. Here $l\ge2$, so clipping does not interfere. All other caps stay fixed. Different saturations affect distinct entries. Let $g_l$ be the sum of the corresponding changes in $V_2$.

Start with $F_{-1}=F_0=0$. The best gain through rank $l$ is $F_l=\max(F_{l-1},F_{l-2}+g_l)$, because taking $l$ excludes $l-1$. At a forbidden rank use only the first term, and at $l=P$ use only the second. The two preceding values are `prev` and `curr` in the loop. Add $F_h$ to the baseline sum and maximize over $h$.

With leaves, use the two lists from `leaf_caps` for each feasible $h,d$. For a list with $l$ leaves, start with the sum of $V_2$ and add the $l$ largest differences $V_1(r)-V_2(r)$ in the list, even when some are negative. Indeed these are the best possible changes when assigning $l$ ranks to leaves. Use $l=d$ on the negatives and $l=a-d$ on the nonnegatives. This permits every actual assignment. Maximize the combined sum over $h,d$. Call the resulting nonisolate bound $H$.

An isolate with $j>0$ has an ordered link by inheritance. An isolate with positive diagonal also has an ordered link, even when $j=0$. For these use the ordered score plus $4t$ to cover possible exceptions. All other isolates have $j=0$ and can use the unrestricted score. Thus a common isolate bound is

$$I=\max\left(\mathrm{free},\max_{0\le j\le J}\left(4t+wj+\max_k R_{0j}(k)\right)\right).$$

On summing, the forbidden degrees contributed $2fw$. The subtractions at nonisolates are at most $t(3a+4D)$, and the $D$ positive-diagonal isolates already supplied $4tD$. Hence the bound beyond pairs is

$$H+3at+cI-2fw.$$

For each degree count take the minimum of the price bounds from `charge_at` and the coarse bound below. The code may stop trying prices once the value including pairs is at most the running maximum, since further minimization cannot change that maximum. Add the pair weight, maximize over degree counts and include the ordered case with at most one positive eigenvalue. The routine `sharp` can skip a degree count if the sum of pair weight and $a\max_j B_{1j}+b\max_j B_{2j}+c\max_j B_{0j}$ is already covered by its running maximum. This coarse bound allows every vertex its best forbidden degree independently.

The routine `general` combines the degree and sign bounds. For each pair count it takes the smaller valid bound, then maximizes over pair counts. The pair counts are visited in order of distance from a starting guess. The sign calculation can be skipped when the degree bound is already covered. Passing the running maximum into `sharp` as a floor has the same effect inside that calculation. The value returned by `sharp` can therefore include the floor without affecting the final maximum. After discarding any out-of-range forbidden graph, every recursive link increases depth. The ordinary ordered tables are independent of this recursion.

## Root calculation

If a maximum has full support, strict concavity implies uniqueness. Otherwise there are $b=0,1,2$ singleton missing sets. With none, use `general(0)`. With one or two, the family is ordered. Remove those vertices, which all other members avoid, and retain the singletons as witnesses in `ordered(0,55-b,b)`. Divide the resulting bound by $55!$, round down and add $b$.

| Singletons | Bound including singletons |
| ---: | ---: |
| 0 | 447,992,124,679,108 |
| 1 | 29,973,550,078,498 |
| 2 | 19,510,565,138,167 |

For zero singletons the unrounded ratio is $7{,}749{,}656{,}727{,}619{,}645{,}285{,}058/17{,}298{,}645$. These cases exhaust all possibilities. The argument allows inactive payoff ties throughout.

## Credits for max-number-of-ess

The grid construction follows [jaykobdetar #53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53). The margin estimate, tree classification, face checks and ordered exchange use [#957](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/957). The separation, subset prices and joint degree method build on [#958](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/958) and [#960](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/960). The incomplete grids use [#962](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/962) and [#964](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/964). The sign restriction comes from [#963](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/963), the first and last large member calculation from [#967](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/967) and the degree split from [#968](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/968).

The proof and verifier adapt the order 38 certificate [#970](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/970), the row reward and exchange savings of [#969](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/969), and the cycle profiles of [#972](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/972). The order-40 proof and verifier [#973](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/973) are a basis of the upper bound, including inherited orders, accumulated forbidden edges and leaf assignments by rank. Order 41 is treated in [#974](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/974). The order-42 certificate [#975](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/975), order-43 certificate [#977](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/977) and order-44 certificate [#978](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/978) precede the supplied order-45 proof and verifier [#980](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/980), which are used in the subsequent orders. The related order-46 result [#981](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/981) also counts supports via row components. The upper proof and code also use the order-47 certificate [#982](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/982). The order-48 certificate [#983](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/983) also uses unequal leaf quotas. Order 50 is treated in [#986](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/986). The supplied order-49 proof and verifier [#985](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/985) are among the predecessors of both bounds. This calculation adapts the ordered exchange and incidence proof and code from the order-51 certificate [#988](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/988). The full grid representatives, compression and placement count follow the order-52 and order-53 certificates [#987](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/987) and [#990](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/990). The search uses the tree tests and row parameters from the parallel order-54 calculation. Its redistribution of weights between links inspired the four-element calculation here. The present verifier uses a different retained grid and transfers weight in proportion to pair degrees at two successive depths.

The proof builds on the grid and joint degree work in [#954](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/954) and [#953](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/953), the singleton forest argument in [#919](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/919), and the earlier link bounds in [#914](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/914). The finite series includes #879 for geometric exclusions, #881 for forbidden pairs, #883 for surviving edges, #888 for degree allocation and refinements in #889, #891, #893, #896, #899, #903, #905, #907, #909 and #911. Other finite constructions include #183, #272, #684 and #932. Related growth work includes #350, #380, #420, #445, #462, #483, #572, #592, #605, #613, #627, #637, #693, #736 and [#952](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/952).

## Replay and cross-checks

Run `python -I run.py` with Python 3.12. The verifier uses standard library integer arithmetic, reads no external files and rejects disabled assertions. The complete output matches `claim.json`.

```json
{"interval": ["4307639728", "447992124679108"]}
```

A separate calculation enumerated the trees by Prüfer words, solved the uncompressed active systems with rational back substitution and counted placements by processing labeled columns one at a time. It reproduced both accepted subtotals. For the upper bound a second run enumerated the saturation patterns directly, maximized over all available $j,k$ for each cap and visited pair counts in reverse numerical order. It reproduced the unrounded root value and all three integer bounds.

The offline replay in `lts-biology-run:ba0c7bb96b07` used one CPU and only `run.py` mounted read-only. It took 4.98 seconds including launch. In a separate instrumented run with the same limits, Python 3.12.16 used 3.281 CPU seconds and 31,616 KiB peak process RSS. Through the lower bound it used 0.341 CPU seconds and 13,056 KiB peak RSS. Both `-O` and `-OO` exited with status 1 and empty stdout.
